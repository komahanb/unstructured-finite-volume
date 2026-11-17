!=====================================================================!
! Module that states two-grid multigrid: a minimizer that changes
! resolution within one iteration.
!
! One family, one iteration structure, and this member's policy is the
! coarse correction. A smoother removes the high-frequency part of the
! error at low cost; the smooth remainder, which it reduces slowly on
! the fine graph, is reduced in few operations one level down, so the
! residual is restricted to the blocks, solved there, and the
! correction is prolonged back:
!
!      smooth . restrict . solve coarse . prolong . correct . smooth
!
!   fine     smooth                                    correct, smooth
!               \                                      ^
!                r = rhs - A x                        /  e = P ec
!                 \                                  /
!   coarse         rc = R r  -->  solve A_c ec = rc
!
! Governance, twice. The smoother is a stored minimizer sweeping the
! fine statement; the coarse correction is a stored minimizer solving
! the block statement. Multigrid does not iterate on its own: it
! schedules the two minimizers it governs.
!
! The Galerkin construction. The coarse operator is not re-derived: it
! is the fine stencil operator read through the aggregates. Each
! dependency (row, column, weight) becomes (block of row, block of
! column, weight), and the dependencies mapped to one block pair are
! combined into one entry (combine_triples), so that the coarse matrix
! has one entry per pair. That is R A P with summing restriction and
! injected prolongation, and it satisfies the commutation identity the
! test suite checks:
!
!      solve_coarse( R(A(P e)) ) = e        the coarsened statement
!                                           returns what the fine one
!                                           would, on any vector the
!                                           blocks can express
!
! The explicit path is required: state a stencil operator. The
! interpreted path would re-derive per level; that is a different
! member, not implemented.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module operation_multigrid

  use iso_fortran_env     , only : int64
  use util_precision      , only : dp
  use view_directed       , only : directed_graph
  use view_directed_stored, only : stored_directed_graph
  use operation_stencil   , only : stencil, combine_triples
  use operation_minimizer , only : minimizer, state, restrict, compact_labels, solve_result, SOLVE_INNER_FAILED
  use operation_minimizer , only : saturated_sum
  use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
  use operation_action    , only : operation
  use graph_fractal       , only : graph
  use field_stored        , only : stored_field
  use util_tally          , only : linear_solves, tally
  use transform_structure , only : decompose_values, assemble_values
  use relation_correspondence, only : many_to_one
  use field_calculus      , only : ADDITIVITY_INTENSIVE, ADDITIVITY_EXTENSIVE

  implicit none

  private

  public :: multigrid

  !-------------------------------------------------------------------!
  ! Type that models two-grid multigrid: the smoother and the coarse
  ! minimizer it governs, and the aggregates that map the fine
  ! unknowns onto the blocks
  !-------------------------------------------------------------------!

  type, extends(minimizer) :: multigrid

     class(minimizer), allocatable :: smoother
     class(minimizer), allocatable :: coarse

     integer, allocatable :: aggregates(:)
     integer              :: nblocks = 0

     ! The number of coarse statements this object has made: the
     ! version of the k-th is k, compared only by this object's coarse
     ! minimizer, so the sequence is the object's and not the module's
     integer :: num_statements = 0

   contains

     procedure :: name            => multigrid_name
     procedure :: setup
     procedure :: state           => multigrid_state
     procedure :: restrict        => multigrid_restrict
     procedure :: bind_account    => multigrid_bind_account
     procedure :: storage_entries => multigrid_storage_entries
     procedure :: solve

  end type multigrid

contains

  !===================================================================!
  ! Returns the name of the iteration
  !===================================================================!

  pure function multigrid_name(this) result(name)

    class(multigrid), intent(in)  :: this
    character(len=:), allocatable :: name

    ! Names this, which the name does not read, to keep the compiler
    ! from warning that the argument is unused
    associate (u1 => this); end associate

    name = 'two-grid multigrid'

  end function multigrid_name

  !===================================================================!
  ! States the operator and, where aggregates are already stored, sets
  ! the two levels up at once: a governing minimizer that re-states its
  ! inner minimizer at every iteration need not reference the coarse
  ! level.
  !===================================================================!

  subroutine multigrid_state(this, action, context, unknown_domain, num_unknowns, &
       & num_components, coupling, stored_inputs)

    class(multigrid)     , intent(inout)        :: this
    class(operation)     , intent(in)           :: action
    class(directed_graph), intent(in)           :: context
    type(graph)          , intent(in)           :: unknown_domain
    integer              , intent(in)           :: num_unknowns
    integer              , intent(in), optional :: num_components
    class(directed_graph), intent(in), optional :: coupling
    type(stored_field)   , intent(in), optional :: stored_inputs(:)

    integer, allocatable :: aggregate_labels(:)

    call state(this, action, context, unknown_domain, num_unknowns, &
         & num_components, coupling, stored_inputs)

    if (allocated(this % aggregates)) then
       aggregate_labels = this % aggregates
       call this % setup(aggregate_labels)
    end if

  end subroutine multigrid_state

  !===================================================================!
  ! Restricts the solve to the selected unknowns: their aggregates,
  ! relabelled compactly in order of first appearance. The smoother is
  ! over the fine domain and is restricted by the selection itself;
  ! the coarse minimizer is over the blocks and is restricted by the
  ! blocks the selection meets, in that same order.
  !===================================================================!

  subroutine multigrid_restrict(this, selected)

    class(multigrid), intent(inout) :: this
    integer         , intent(in)    :: selected(:)

    integer, allocatable :: labels(:), blocks(:)
    character(len=250)   :: message

    call restrict(this, selected)
    if (allocated(this % aggregates)) then
       if (any(selected > size(this % aggregates))) then
          write(message,'(a,i0,a,i0)') 'multigrid: a restriction must select unknowns of the &
               &stated aggregates; maxval(selected) = ', maxval(selected), &
               & ', size(aggregates) = ', size(this % aggregates)
          error stop trim(message)
       end if
       call compact_labels(this % aggregates(selected), labels, blocks)
       this % aggregates = labels
       this % nblocks    = size(blocks)
       if (allocated(this % coarse)) call this % coarse % restrict(blocks)
    end if
    if (allocated(this % smoother)) call this % smoother % restrict(selected)

  end subroutine multigrid_restrict

  !===================================================================!
  ! Returns the entries stored: the smoother's over the fine unknowns,
  ! and the coarse minimizer's over the aggregates, where aggregates
  ! are stored
  !===================================================================!

  pure integer(int64) function multigrid_storage_entries(this, num_unknowns) result(entries)

    class(multigrid), intent(in) :: this
    integer         , intent(in) :: num_unknowns

    integer :: num_aggregates

    entries = 0_int64
    if (allocated(this % smoother)) entries = this % smoother % storage_entries(num_unknowns)
    if (allocated(this % coarse) .and. allocated(this % aggregates)) then
       num_aggregates = 0
       if (size(this % aggregates) > 0) num_aggregates = maxval(this % aggregates)
       entries = saturated_sum(entries, this % coarse % storage_entries(num_aggregates))
    end if

  end function multigrid_storage_entries

  !===================================================================!
  ! Sets the two levels up on the aggregates: reads the fine stencil
  ! through them and passes the governed pair their statements. The
  ! smoother sweeps the fine one; the coarse minimizer solves the block
  ! one.
  !===================================================================!

  subroutine setup(this, aggregates)

    class(multigrid), intent(inout) :: this
    integer         , intent(in)    :: aggregates(:)

    type(stencil)         :: block_statement
    integer , allocatable :: rows(:), columns(:)
    real(dp), allocatable :: weights(:), zeros(:)

    this % aggregates = aggregates
    this % nblocks    = maxval(aggregates)

    ! The Galerkin construction: every dependency mapped to a block
    ! pair, the dependencies of one pair summed into one entry
    call through_map(this % action, aggregates, this % nblocks, rows, columns, weights)

    allocate(zeros(this % nblocks))
    zeros = 0.0_dp

    block_statement = stencil(rows, columns, weights, zeros, label='block statement')
    ! Versioned, so that a direct coarse solver factorises it once and
    ! not once per cycle
    this % num_statements = this % num_statements + 1
    call block_statement % versioned(this % num_statements)

    ! The smoother is a structured one, Jacobi or Gauss-Seidel, so it is
    ! passed the dependent-variable coupling explicitly. On this path
    ! the mesh the action executes over is the coupling of its unknowns,
    ! and stating so here makes that a caller's statement rather than
    ! the minimizer's assumption. The smoother sweeps a block at a time
    ! where the unknowns come in blocks, and colours the coupling
    ! between blocks: the fine pattern read through the blocks, one
    ! vertex each.
    this % smoother % block_width = this % block_width
    if (this % block_width > 1) then
       call this % smoother % state(this % action, this % graph, &
            & this % unknown_domain, this % num_unknowns, &
            & coupling = read_through(this % action, this % num_unknowns * this % num_components, &
            &                        this % block_width))
    else
       call this % smoother % state(this % action, this % graph, &
            & this % unknown_domain, this % num_unknowns, coupling = this % graph)
    end if

    ! The coarse statement stores its own stencil, and that stencil is
    ! exactly the coupling of the coarse unknowns
    call this % coarse % state(block_statement, block_statement % pattern, &
         & block_statement % pattern % vertex_set(), &
         & block_statement % pattern % num_vertices(), &
         & coupling = block_statement % pattern)

  end subroutine setup

  !===================================================================!
  ! Returns a stencil's dependencies read through a map of its vertices
  ! onto nb blocks: (row, column, weight) becomes (block of row, block
  ! of column, weight), and the dependencies of one block pair are
  ! summed into one entry, in the order combine_triples defines,
  !
  !   A_c(I, J) = the sum over the rows i of I and the columns j of J
  !               of A(i, j)
  !
  ! A row is an edge's head and a column its tail. An action that is
  ! not a stencil stops the program.
  !===================================================================!

  subroutine through_map(fine, block_of, nb, rows, columns, weights)

    class(operation)     , intent(in)  :: fine
    integer              , intent(in)  :: block_of(:), nb
    integer , allocatable, intent(out) :: rows(:), columns(:)
    real(dp), allocatable, intent(out) :: weights(:)

    integer , allocatable :: r(:), c(:)
    real(dp), allocatable :: w(:)
    integer               :: e, ne

    select type (fine)
    type is (stencil)
       ne = fine % pattern % num_edges()
       allocate(r(ne), c(ne))
       call fine % weights % real_vector(w)
       do e = 1, ne
          r(e) = block_of(fine % pattern % edge_head(e))
          c(e) = block_of(fine % pattern % edge_tail(e))
       end do
       call combine_triples(nb, nb, r, c, w, rows, columns, weights)
    class default
       error stop 'multigrid: fine''s dynamic type is not type(stencil); through_map requires &
            &an explicit stencil operator'
    end select

  end subroutine through_map

  !===================================================================!
  ! Returns a stencil's pattern read through blocks of consecutive
  ! unknowns: the graph over the blocks with an edge where any unknown
  ! of one reads any unknown of the other, self-edges removed. This is
  ! the coupling a block smoother colours. num_vertices is the
  ! stencil's vertex count, the extent of the affine part evaluated
  ! from it when the minimizer was stated.
  !
  !   unknowns   1 2 3 | 4 5 6 | 7 8 9        width = 3
  !   blocks       1   |   2   |   3
  !===================================================================!

  function read_through(action, num_vertices, width) result(coupling)

    class(operation), intent(in) :: action
    integer         , intent(in) :: num_vertices, width
    type(stored_directed_graph)  :: coupling

    integer , allocatable :: crows(:), ccolumns(:)
    real(dp), allocatable :: cweights(:)
    logical , allocatable :: off_diagonal(:)
    integer               :: v, nb

    nb = num_vertices / width
    call through_map(action, [((v - 1) / width + 1, v = 1, num_vertices)], nb, &
         & crows, ccolumns, cweights)
    off_diagonal = crows /= ccolumns
    coupling = stored_directed_graph(nb, tails=pack(ccolumns, off_diagonal), heads=pack(crows, off_diagonal))

  end function read_through

  !===================================================================!
  ! Solves A x = rhs by cycles, and returns the norm of the residual
  ! achieved. The cycle: smooth, restrict the residual, solve on the
  ! blocks, prolong the correction, smooth again. A failed or
  ! non-finite inner solve ends the iteration as an inner failure.
  !===================================================================!

  subroutine solve(this, rhs, x, achieved)

    class(multigrid), intent(inout) :: this
    real(dp)        , intent(in)    :: rhs(:)
    real(dp)        , intent(inout) :: x(:)
    real(dp)        , intent(out)   :: achieved

    real(dp), allocatable :: r(:), rc(:), ec(:), e(:)
    real(dp)              :: smoothed, coarse_residual
    integer               :: it
    type(solve_result)    :: outcome

    call this % record_event(linear_solves)

    allocate(ec(this % nblocks))

    call this % initialize_residual_history()
    call this % imbalance(rhs, x, r)
    achieved = this % norm(r)
    if (this % terminated(achieved, 0)) return

    do it = 1, this % max_iterations

       ! Smooth
       call this % smoother % solve(rhs, x, smoothed)

       call this % imbalance(rhs, x, r)
       outcome = this % smoother % result()
       if (outcome % failed() .or. .not. ieee_is_finite(smoothed)) then
          achieved = this % norm(r)
          call this % record_result(achieved, it - 1, SOLVE_INNER_FAILED)
          return
       end if

       ! Restriction: the residual, extensive, assembled onto the blocks
       ! by the sum; prolongation: the correction computed there,
       ! intensive, decomposed onto the unknowns by copying, the
       ! transpose of the sum
       call assemble_values(many_to_one(of=this % aggregates, from=size(this % aggregates), to=this % nblocks), &
            & ADDITIVITY_EXTENSIVE, 1, r, rc)
       ec = 0.0_dp
       call this % coarse % solve(rc, ec, coarse_residual)
       outcome = this % coarse % result()
       if (outcome % failed() .or. .not. ieee_is_finite(coarse_residual)) then
          achieved = this % norm(r)
          call this % record_result(achieved, it - 1, SOLVE_INNER_FAILED)
          return
       end if
       call decompose_values(many_to_one(of=this % aggregates, from=size(this % aggregates), to=this % nblocks), &
            & ADDITIVITY_INTENSIVE, 1, ec, e)
       x = x + e

       ! Smooth again
       call this % smoother % solve(rhs, x, smoothed)

       call this % imbalance(rhs, x, r)
       achieved = this % norm(r)
       outcome = this % smoother % result()
       if (outcome % failed() .or. .not. ieee_is_finite(smoothed)) then
          call this % record_result(achieved, it - 1, SOLVE_INNER_FAILED)
          return
       end if
       if (this % terminated(achieved, it)) return

    end do

  end subroutine solve

  !===================================================================!
  ! Binds the account of this minimizer and of its children
  !===================================================================!

  subroutine multigrid_bind_account(this, account)

    class(multigrid)    , intent(inout) :: this
    type(tally), pointer, intent(in)    :: account

    this % account => account
    if (allocated(this % smoother)) call this % smoother % bind_account(account)
    if (allocated(this % coarse)) call this % coarse % bind_account(account)

  end subroutine multigrid_bind_account

end module operation_multigrid
