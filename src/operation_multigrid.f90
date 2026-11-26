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
! The coarse space. A correction is prolonged from the coarse unknowns
! by a sparse matrix P and a residual restricted by its transpose. The
! aggregates are the coarse space of one unit weight a row; a caller
! may state any other (spanned), as a march states the derivatives of
! a predictor's prolongation, so that the coarse level is the
! predictor's and the cycle corrects the block along the motions the
! predictor resolves.
!
! The Galerkin construction. The coarse operator is not re-derived: it
! is the fine stencil operator read through the coarse space, P^T A P.
! Of aggregates, each dependency (row, column, weight) becomes (block
! of row, block of column, weight), and the dependencies mapped to one
! block pair are combined into one entry (combine_triples), so that the
! coarse matrix has one entry per pair. That is R A P with summing
! restriction and injected prolongation, and it satisfies the
! commutation identity the test suite checks:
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
  use operation_minimizer , only : minimizer, state, restrict, solve_result, SOLVE_INNER_FAILED, coarse_space
  use relation_correspondence, only : compact_labels
  use operation_minimizer , only : saturated_sum
  use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
  use operation_action    , only : operation
  use graph_fractal       , only : graph
  use field_stored        , only : stored_field
  use util_tally          , only : linear_solves, tally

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

     ! The coarse space a correction is prolonged from, stated by the
     ! caller (spanned): a predictor's, the derivatives of its
     ! prolongation. Where none is stated, the aggregates', one unit
     ! weight a row.
     type(coarse_space), allocatable :: space

     ! The coarse space of the last statement, along which each cycle
     ! restricts and prolongs
     type(coarse_space), private :: levels

     ! The number of coarse statements this object has made: the
     ! version of the k-th is k, compared only by this object's coarse
     ! minimizer, so the sequence is the object's and not the module's
     integer :: num_statements = 0

   contains

     procedure :: name            => multigrid_name
     procedure :: setup
     procedure, private :: levels_set
     procedure :: state           => multigrid_state
     procedure :: restrict        => multigrid_restrict
     procedure :: spanned         => multigrid_spanned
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

    if (allocated(this % space)) then
       call this % levels_set(this % space)
    else if (allocated(this % aggregates)) then
       aggregate_labels = this % aggregates
       call this % setup(aggregate_labels)
    end if

  end subroutine multigrid_state

  !===================================================================!
  ! States the coarse space a correction is prolonged from, in place of
  ! the aggregates'. Set up at the next statement.
  !===================================================================!

  subroutine multigrid_spanned(this, by)

    class(multigrid)  , intent(inout) :: this
    type(coarse_space), intent(in)    :: by

    this % space = by

  end subroutine multigrid_spanned

  !===================================================================!
  ! Returns the coarse space of aggregates: each unknown's correction
  ! its block's, one unit weight a row
  !
  !      aggregates  1 1 2 2 3     P = [1 0 0; 1 0 0; 0 1 0; 0 1 0; 0 0 1]
  !===================================================================!

  pure function aggregated(aggregates) result(space)

    integer, intent(in) :: aggregates(:)
    type(coarse_space)  :: space

    integer :: i

    ! the blocks' own numbering, which the aggregates state compact
    space % rows       = [(i, i = 1, size(aggregates))]
    space % columns    = aggregates
    space % weights    = spread(1.0_dp, 1, size(aggregates))
    space % num_coarse = 0
    if (size(aggregates) > 0) space % num_coarse = maxval(aggregates)

  end function aggregated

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
    if (allocated(this % space)) this % space = this % space % retained(selected)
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
    if (allocated(this % coarse) .and. allocated(this % space)) then
       entries = saturated_sum(entries, this % coarse % storage_entries(this % space % num_coarse))
    else if (allocated(this % coarse) .and. allocated(this % aggregates)) then
       num_aggregates = 0
       if (size(this % aggregates) > 0) num_aggregates = maxval(this % aggregates)
       entries = saturated_sum(entries, this % coarse % storage_entries(num_aggregates))
    end if

  end function multigrid_storage_entries

  !===================================================================!
  ! Sets the two levels up on the aggregates (levels_set), their coarse
  ! space one unit weight a row
  !===================================================================!

  subroutine setup(this, aggregates)

    class(multigrid), intent(inout) :: this
    integer         , intent(in)    :: aggregates(:)

    this % aggregates = aggregates
    call this % levels_set(aggregated(aggregates))

  end subroutine setup

  !===================================================================!
  ! Sets the two levels up on a coarse space: reads the fine stencil
  ! through it, P^T A P, and passes the governed pair their statements.
  ! The smoother sweeps the fine one; the coarse minimizer solves the
  ! coarse one.
  !===================================================================!

  subroutine levels_set(this, space)

    class(multigrid)  , intent(inout) :: this
    type(coarse_space), intent(in)    :: space

    type(stencil)         :: block_statement
    integer , allocatable :: rows(:), columns(:)
    real(dp), allocatable :: weights(:), zeros(:)

    this % levels  = space
    this % nblocks = space % num_coarse

    ! The Galerkin construction: every dependency read through the
    ! coarse space, the dependencies of one coarse pair summed into one
    ! entry
    call galerkin(this % action, space, rows, columns, weights)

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

  end subroutine levels_set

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
       call fine % weights % real_vector(w)
       r = block_of([(fine % pattern % edge_head(e), e = 1, ne)])
       c = block_of([(fine % pattern % edge_tail(e), e = 1, ne)])
       call combine_triples(nb, nb, r, c, w, rows, columns, weights)
    class default
       error stop 'multigrid: fine''s dynamic type is not type(stencil); through_map requires &
            &an explicit stencil operator'
    end select

  end subroutine through_map

  !===================================================================!
  ! Returns a stencil read through a coarse space, P^T A P: each
  ! dependency (i, j, a) of A becomes (I, J, p a q) for every entry p of
  ! P in row i, column I, and q in row j, column J, and the
  ! dependencies of one coarse pair are summed into one entry, in the
  ! order combine_triples defines. Of aggregates, one unit weight a
  ! row, the dependency is mapped to its block pair, as through_map
  ! maps it. A row is an edge's head and a column its tail. An action
  ! that is not a stencil stops the program.
  !
  !   A_c(I, J) = sum over i, j of P(i, I) A(i, j) P(j, J)
  !===================================================================!

  subroutine galerkin(fine, space, rows, columns, weights)

    class(operation)     , intent(in)  :: fine
    type(coarse_space)   , intent(in)  :: space
    integer , allocatable, intent(out) :: rows(:), columns(:)
    real(dp), allocatable, intent(out) :: weights(:)

    integer , allocatable :: r(:), c(:), first(:), by_row(:), filled(:)
    real(dp), allocatable :: w(:), a(:)
    integer               :: e, ne, i, j, p, q, n, m, nrows

    select type (fine)
    type is (stencil)
       ne = fine % pattern % num_edges()
       call fine % weights % real_vector(a)
       ! the entries of P by row
       nrows = fine % pattern % num_vertices()
       if (size(space % rows) > 0) nrows = max(nrows, maxval(space % rows))
       allocate(first(nrows + 1), source=0, filled(nrows), by_row(size(space % rows)))
       do p = 1, size(space % rows)
          first(space % rows(p) + 1) = first(space % rows(p) + 1) + 1
       end do
       first(1) = 1
       do i = 1, nrows
          first(i + 1) = first(i + 1) + first(i)
       end do
       filled = first(1:nrows)
       do p = 1, size(space % rows)
          by_row(filled(space % rows(p))) = p
          filled(space % rows(p)) = filled(space % rows(p)) + 1
       end do
       ! the products, counted and then formed
       n = 0
       do e = 1, ne
          i = fine % pattern % edge_head(e)
          j = fine % pattern % edge_tail(e)
          n = n + (first(i + 1) - first(i)) * (first(j + 1) - first(j))
       end do
       allocate(r(n), c(n), w(n))
       m = 0
       do e = 1, ne
          i = fine % pattern % edge_head(e)
          j = fine % pattern % edge_tail(e)
          do p = first(i), first(i + 1) - 1
             do q = first(j), first(j + 1) - 1
                m = m + 1
                r(m) = space % columns(by_row(p))
                c(m) = space % columns(by_row(q))
                w(m) = space % weights(by_row(p)) * a(e) * space % weights(by_row(q))
             end do
          end do
       end do
       call combine_triples(space % num_coarse, space % num_coarse, r, c, w, rows, columns, weights)
    class default
       error stop 'multigrid: fine''s dynamic type is not type(stencil); galerkin requires &
            &an explicit stencil operator'
    end select

  end subroutine galerkin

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

    real(dp), allocatable :: r(:), rc(:), ec(:)
    real(dp)              :: smoothed, coarse_residual
    integer               :: it
    type(solve_result)    :: outcome

    call this % record_event(linear_solves)

    allocate(ec(this % nblocks), rc(this % nblocks))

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

       ! Restriction: the residual, extensive, assembled onto the coarse
       ! unknowns by P^T, of aggregates the sum; prolongation: the
       ! correction computed there, intensive, decomposed onto the
       ! unknowns by P, of aggregates the copy, and added to them
       rc = this % levels % restricted(r)
       ec = 0.0_dp
       call this % coarse % solve(rc, ec, coarse_residual)
       outcome = this % coarse % result()
       if (outcome % failed() .or. .not. ieee_is_finite(coarse_residual)) then
          achieved = this % norm(r)
          call this % record_result(achieved, it - 1, SOLVE_INNER_FAILED)
          return
       end if
       x = x + this % levels % prolonged(ec, size(x))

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
