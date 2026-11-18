!=====================================================================!
! Module that states the substructured solve: a linear system whose
! rows are cut into parts over the images, each part's interior
! eliminated by a direct solve of its own, the interface between the
! parts solved whole on every image, and each interior then substituted
! from it. It is the domain decomposition of a linear system by its
! Schur complement on the interface, the primal substructuring of
! Przemieniecki (1963).
!
! The parts. An image forms the rows it owns (operation_exchange), over
! its owned unknowns and its halo. Its owned unknowns are of two kinds:
! the interface B_p, those a neighbour's rows read or whose own row
! reads the halo, a summed row it owns among them; and the interior
! I_p, the rest, which only this image's rows read and which read only
! this image's unknowns.
!
!      | A_II(1)                    A_IB(1) |  | x_I(1) |   | r_I(1) |
!      |           A_II(2)          A_IB(2) |  | x_I(2) | = | r_I(2) |
!      |                    ...       ...   |  |  ...   |   |  ...   |
!      | A_BI(1)   A_BI(2)  ...     A_BB    |  | x_B    |   | r_B    |
!
! The interface. With every interior eliminated, the interface's
! complement and its right side remain,
!
!      S = A_BB - sum over p of A_BI(p) A_II(p)^-1 A_IB(p)
!      g = r_B  - sum over p of A_BI(p) A_II(p)^-1 r_I(p),
!
! each image forming the terms of its own interior from the entries it
! states, its owned rows and the terms of the summed rows it adds; one
! sum over the images assembles S and g on every image, and each image
! solves S x_B = g. Its interior follows,
!
!      x_I(p) = A_II(p)^-1 (r_I(p) - A_IB(p) x_B).
!
! One direct solve. The interior of each part and the interface are
! solved by copies of one minimizer, the inner one stated, so that the
! method of the program (its scaling, its block triangular form) is the
! method of every part. The interior is factorised once for a
! statement, and every right side is substituted against its factors:
! the complement's columns, then the right side and the interior of
! each solve.
!
! The two limits. An interior that is empty, every owned unknown on the
! interface, is the replicated solve, S = A assembled whole on every
! image. On the whole, one image's (replicated), the interior is every
! unknown and the interface empty: the inner solve alone. The direct
! solve of rows over an exchange (direct_over) is the inner solve
! itself on the whole, and substructured where the rows are cut.
!
! Every image reaches each sum and each decision together: a failure
! of an interior solve on one image is agreed over the images before
! any image acts on it.
!
! The solution is refined as an elimination refines it: a residual
! above the tolerance is corrected by the same factors while it falls,
! three times at most.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module operation_substructured

  use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
  use iso_fortran_env     , only : int64
  use util_precision      , only : dp
  use graph_fractal       , only : graph
  use view_directed       , only : directed_graph
  use view_directed_stored, only : stored_directed_graph
  use operation_action    , only : operation
  use operation_minimizer , only : minimizer, state, solve_result, SOLVE_INNER_FAILED, SOLVE_EXHAUSTED, &
       &                           SOLVE_CONTINUE
  use operation_stencil   , only : stencil
  use relation_correspondence, only : many_to_one
  use operation_exchange  , only : exchange
  use map_set_representation, only : listed_set_representation
  use field_stored        , only : stored_field

  implicit none

  private

  public :: substructured, direct_over

  !-------------------------------------------------------------------!
  ! Type that models the substructured solve: the direct solve of the
  ! interiors and its copy for the interface, the unknowns of each kind
  ! and the coupling blocks of the interior
  !-------------------------------------------------------------------!

  type, extends(minimizer) :: substructured

     ! The direct solve of this image's interior, and its copy that
     ! solves the interface
     class(minimizer), allocatable :: inner
     class(minimizer), allocatable, private :: across

     ! The local unknowns of the interior, and those of the interface
     ! this image owns
     integer, allocatable, private :: interior_at(:), bound_at(:)

     ! The place on the interface of every local unknown, zero for one
     ! off it; the interface's order over every image, and the place
     ! before this image's first
     integer, allocatable, private :: place(:)
     integer             , private :: num_bound = 0, first_bound = 0

     ! A_IB by its pairs onto their rows in the interior and their
     ! columns on the interface; A_BI by its pairs onto their rows on the
     ! interface and their columns in the interior; and their weights
     type(many_to_one)    , private :: ib_rows, ib_columns, bi_rows, bi_columns
     real(dp), allocatable, private :: ib_weight(:), bi_weight(:)

   contains

     procedure :: name            => substructured_name
     procedure :: state           => substructured_state
     procedure :: storage_entries => substructured_storage_entries
     procedure :: solve           => substructured_solve

  end type substructured

  ! A substructured solve stated by the direct solve of its parts
  interface substructured
     module procedure substructured_of
  end interface substructured

  ! The statements numbered, so that the interior's factors and the
  ! interface's serve every right side of one statement, whatever the
  ! version of the rows stated
  integer :: statements = 0

contains

  !===================================================================!
  ! Returns the name: the parts and the interface, by the inner solve
  !===================================================================!

  pure function substructured_name(this) result(name)

    class(substructured), intent(in)  :: this
    character(len=:)    , allocatable :: name

    if (allocated(this % inner)) then
       name = 'substructured, each part and the interface by ' // this % inner % name()
    else
       name = 'substructured'
    end if

  end function substructured_name

  !===================================================================!
  ! Returns the entries stored for a system of the order given: at most
  ! those of the inner solve over the whole of it, the interior and the
  ! interface together being no larger
  !===================================================================!

  pure integer(int64) function substructured_storage_entries(this, num_unknowns) result(entries)

    class(substructured), intent(in) :: this
    integer             , intent(in) :: num_unknowns

    entries = int(num_unknowns, int64) * int(num_unknowns, int64)
    if (allocated(this % inner)) entries = this % inner % storage_entries(num_unknowns)

  end function substructured_storage_entries

  !===================================================================!
  ! States the system: its entries split by the interior and the
  ! interface of this image, the interior stated on the inner solve,
  ! and the complement on the interface formed and summed over the
  ! images, then stated on its copy
  !
  !      the entries --split--> A_II, A_IB, A_BI, A_BB (and summed terms)
  !                  --inner % state--> the interior's factors
  !                  --columns of A_IB solved--> S, this image's terms
  !                  --sum over the images--> S on every image
  !                  --across % state--> the interface's factors
  !===================================================================!

  subroutine substructured_state(this, action, context, unknown_domain, num_unknowns, &
       & num_components, coupling, stored_inputs)

    class(substructured) , intent(inout)        :: this
    class(operation)     , intent(in)           :: action
    class(directed_graph), intent(in)           :: context
    type(graph)          , intent(in)           :: unknown_domain
    integer              , intent(in)           :: num_unknowns
    integer              , intent(in), optional :: num_components
    class(directed_graph), intent(in), optional :: coupling
    type(stored_field)   , intent(in), optional :: stored_inputs(:)

    type(stencil)               :: interior, complement
    type(stored_directed_graph) :: unknowns
    integer , allocatable       :: rows(:), columns(:), index_of(:), count_of(:), whole(:)
    integer , allocatable       :: local_whole(:), ii_row(:), ii_column(:), solved(:), block(:)
    integer , allocatable       :: term_place(:), term_column(:), bi_row(:), bi_column(:)
    type(listed_set_representation) :: interface_members
    real(dp), allocatable       :: weights(:), s(:,:), column(:), y(:), ii_weight(:), term_weight(:)
    real(dp), allocatable       :: unit(:)
    logical , allocatable       :: owned(:), bound(:), nonzero(:,:), inward(:)
    real(dp)                    :: achieved
    integer                     :: n, e, i, k, ni, nb
    character(len=250)          :: message

    call state(this, action, context, unknown_domain, num_unknowns, num_components, coupling, stored_inputs)
    select type (action)
    type is (stencil)
       call action % entries(rows, columns, weights)
    class default
       error stop 'substructured: the parts eliminate their interiors from the entries of a stencil, and the &
            &rows state no explicit jacobian'
    end select

    n = this % num_unknowns * this % num_components
    associate (part => this % distribution)
    owned = part % is_owned

    ! The interface of this image: the owned unknowns whose rows read
    ! the halo, those a neighbour reads, and the summed rows it owns
    allocate(bound(n), source=.false.)
    do e = 1, size(rows)
       if (owned(rows(e)) .and. .not. owned(columns(e))) bound(rows(e)) = .true.
    end do
    bound(part % copied_entries()) = .true.
    if (allocated(part % summed_row)) then
       do e = 1, size(part % summed_row)
          if (part % summed_row(e) > 0) bound(part % summed_row(e)) = .true.
       end do
    end if
    bound            = bound .and. owned
    this % bound_at    = pack([(i, i = 1, n)], bound)
    this % interior_at = pack([(i, i = 1, n)], owned .and. .not. bound)
    ni = size(this % interior_at)

    ! The interface's places over every image: the images' interfaces
    ! in the order of the images, each by its whole unknowns
    allocate(count_of(part % images), source=0)
    count_of(part % image) = size(this % bound_at)
    call part % summed(count_of)
    this % num_bound   = sum(count_of)
    this % first_bound = sum(count_of(1:part % image - 1))
    local_whole = part % whole_index
    allocate(whole(this % num_bound), source=0)
    whole(this % first_bound + 1:this % first_bound + size(this % bound_at)) = local_whole(this % bound_at)
    call part % summed(whole)
    interface_members = listed_set_representation(whole)
    this % place = [(interface_members % local_index(local_whole(k)), k = 1, size(local_whole))]
    allocate(index_of(n), source=0)
    index_of(this % interior_at) = [(k, k = 1, ni)]

    ! The entries by block, each entry's block 1 to 4: A_II, A_IB,
    ! A_BI, and A_BB, added into S; the halo's rows, which this image
    ! does not state, none
    nb = this % num_bound
    allocate(s(nb, nb), source=0.0_dp)
    allocate(block(size(rows)), source=0)
    do e = 1, size(rows)
       if (.not. owned(rows(e))) cycle
       if (index_of(rows(e)) > 0) then
          block(e) = merge(1, 2, index_of(columns(e)) > 0)
       else if (index_of(columns(e)) > 0) then
          block(e) = 3
       else
          block(e) = 4
          if (this % place(columns(e)) == 0) then
             write(message,'(a,i0,a)') 'substructured: an owned row reads the unknown ', local_whole(columns(e)), &
                  & ' of the halo, which its owner does not place on the interface: the coupling of the &
                  &points is not symmetric'
             error stop trim(message)
          end if
          s(this % place(rows(e)), this % place(columns(e))) = s(this % place(rows(e)), this % place(columns(e))) &
               & + weights(e)
       end if
    end do
    ii_row           = index_of(pack(rows, block == 1))
    ii_column        = index_of(pack(columns, block == 1))
    ii_weight        = pack(weights, block == 1)
    this % ib_rows    = many_to_one(of=index_of(pack(rows, block == 2)), from=count(block == 2), to=ni)
    this % ib_columns = many_to_one(of=this % place(pack(columns, block == 2)), from=count(block == 2), to=nb)
    this % ib_weight  = pack(weights, block == 2)
    bi_row            = this % place(pack(rows, block == 3))
    bi_column         = index_of(pack(columns, block == 3))
    this % bi_weight  = pack(weights, block == 3)
    ! The terms this image adds to the summed rows other images own, in
    ! its owned columns: those of an interior column in A_BI, the
    ! others in S
    if (allocated(part % term_row)) then
       term_place  = [(interface_members % local_index(part % summed_whole(part % term_row(k))), k = 1, size(part % term_row))]
       term_column = part % term_column
       term_weight = part % term_weight
       inward      = index_of(term_column) > 0
       bi_row           = [bi_row, pack(term_place, inward)]
       bi_column        = [bi_column, index_of(pack(term_column, inward))]
       this % bi_weight = [this % bi_weight, pack(term_weight, inward)]
       do e = 1, size(term_place)
          if (inward(e)) cycle
          s(term_place(e), this % place(term_column(e))) = s(term_place(e), this % place(term_column(e))) &
               & + term_weight(e)
       end do
    end if
    this % bi_rows    = many_to_one(of=bi_row, from=size(bi_row), to=nb)
    this % bi_columns = many_to_one(of=bi_column, from=size(bi_column), to=ni)

    ! The interior, factorised by the inner solve at its first right
    ! side: the columns of A_IB, each solved, form this image's terms
    ! of the complement, -A_BI A_II^-1 A_IB
    statements = statements + 1
    if (ni > 0) then
       interior = stencil(ii_row, ii_column, ii_weight, spread(0.0_dp, 1, ni), 'interior of a part')
       call interior % versioned(statements)
       unknowns = stored_directed_graph(ni, tails=[integer ::], heads=[integer ::])
       call this % inner % state(interior, interior % pattern, unknowns % vertex_set(), ni, &
            & num_components = 1, coupling = interior % pattern)
       ! the columns A_IB reads, each its product with a unit vector,
       ! solved, and its product with A_BI subtracted from its column of S
       solved = pack([(k, k = 1, nb)], [(this % ib_columns % multiplicity(k) > 0, k = 1, nb)])
       allocate(unit(nb), y(ni), column(ni))
       do k = 1, size(solved)
          unit = 0.0_dp
          unit(solved(k)) = 1.0_dp
          call this % ib_rows % product(along=this % ib_columns, weights=this % ib_weight, x=unit, into=column)
          y = 0.0_dp
          call this % inner % solve(column, y, achieved)
          call this % bi_rows % product(along=this % bi_columns, weights=-this % bi_weight, x=y, into=s(:, solved(k)), &
               & adding=.true.)
       end do
    end if

    ! The complement on every image, stated on the interface's solve
    call part % summed(s)
    end associate
    if (nb > 0) then
       nonzero    = s /= 0.0_dp
       complement = stencil(pack(spread([(i, i = 1, nb)], 2, nb), nonzero), &
            & pack(spread([(i, i = 1, nb)], 1, nb), nonzero), pack(s, nonzero), spread(0.0_dp, 1, nb), &
            & 'interface complement')
       call complement % versioned(statements)
       unknowns = stored_directed_graph(nb, tails=[integer ::], heads=[integer ::])
       call this % across % state(complement, complement % pattern, unknowns % vertex_set(), nb, &
            & num_components = 1, coupling = complement % pattern)
    end if

  end subroutine substructured_state

  !===================================================================!
  ! Solves the system stated, x = A^-1 rhs by its parts and refined, and
  ! returns the norm of the residual achieved, over the images
  !===================================================================!

  subroutine substructured_solve(this, rhs, x, achieved)

    class(substructured), intent(inout) :: this
    real(dp)            , intent(in)    :: rhs(:)
    real(dp)            , intent(inout) :: x(:)
    real(dp)            , intent(out)   :: achieved

    real(dp), allocatable :: r(:), correction(:), refined(:)
    integer               :: refinement
    logical               :: failed
    type(solve_result)    :: own
    character(len=250)    :: message

    if (size(x) /= size(rhs)) then
       write(message,'(a,i0,a,i0)') 'substructured: the solution must have the size of the right side; &
            &size(x) = ', size(x), ', size(rhs) = ', size(rhs)
       error stop trim(message)
    end if

    call this % initialize_residual_history()
    call this % imbalance(rhs, x, r)
    achieved = this % norm(r)
    call this % record_residual_norm(achieved)
    if (achieved == 0.0_dp) then
       call this % record_result(achieved, 0)
       return
    end if

    x = 0.0_dp
    call by_parts(rhs, x, failed)
    if (failed) then
       call this % record_result(achieved, 0, SOLVE_INNER_FAILED)
       return
    end if
    call this % imbalance(rhs, x, r)
    achieved = this % norm(r)

    ! Refined by the same factors while the residual falls
    do refinement = 1, 3
       call this % record_result(achieved, refinement)
       own = this % result()
       if (own % reason /= SOLVE_CONTINUE) exit
       correction = 0.0_dp * x
       call by_parts(r, correction, failed)
       if (failed) exit
       call this % imbalance(rhs, x + correction, refined)
       if (.not. this % norm(refined) < achieved) exit
       x        = x + correction
       r        = refined
       achieved = this % norm(r)
    end do
    call this % record_result(achieved, refinement)
    own = this % result()
    if (own % reason == SOLVE_CONTINUE) call this % record_result(achieved, refinement, SOLVE_EXHAUSTED)

  contains

    ! y solving the system for b by the parts: the interior's right
    ! side eliminated into the interface's, the interface solved on
    ! every image, the interior substituted; failed, agreed over the
    ! images, where a solve is singular or overflows
    subroutine by_parts(b, y, failed)

      real(dp), intent(in)    :: b(:)
      real(dp), intent(inout) :: y(:)
      logical , intent(out)   :: failed

      real(dp), allocatable :: interior(:), g(:), bound(:), reduced(:)
      real(dp)              :: inner_achieved
      integer               :: i

      failed = .false.
      allocate(interior(size(this % interior_at)), source=0.0_dp)
      allocate(g(this % num_bound), source=0.0_dp)
      ! the interior's right side eliminated into the interface's, where
      ! there is an interface
      if (size(this % interior_at) > 0 .and. this % num_bound > 0) then
         call this % inner % solve(b(this % interior_at), interior, inner_achieved)
         failed = .not. succeeded(this % inner, inner_achieved)
      end if
      g(this % first_bound + 1:this % first_bound + size(this % bound_at)) = b(this % bound_at)
      call this % bi_rows % product(along=this % bi_columns, weights=-this % bi_weight, x=interior, into=g, adding=.true.)
      call this % distribution % summed(g)
      failed = this % distribution % maximum(merge(1.0_dp, 0.0_dp, failed)) > 0.0_dp
      if (failed) return

      ! the interface, the same on every image
      allocate(bound(this % num_bound), source=0.0_dp)
      if (this % num_bound > 0) then
         call this % across % solve(g, bound, inner_achieved)
         failed = .not. succeeded(this % across, inner_achieved)
         if (failed) return
      end if

      ! the interior from the interface
      if (size(this % interior_at) > 0) then
         reduced = b(this % interior_at)
         call this % ib_rows % product(along=this % ib_columns, weights=-this % ib_weight, x=bound, into=reduced, &
              & adding=.true.)
         interior = 0.0_dp
         call this % inner % solve(reduced, interior, inner_achieved)
         failed = .not. succeeded(this % inner, inner_achieved)
      end if
      failed = this % distribution % maximum(merge(1.0_dp, 0.0_dp, failed)) > 0.0_dp
      if (failed) return
      y(this % interior_at) = interior
      do i = 1, size(y)
         if (this % place(i) > 0) y(i) = bound(this % place(i))
      end do

    end subroutine by_parts

  end subroutine substructured_solve

  !===================================================================!
  ! Returns whether a solve of a minimizer completed: its achieved
  ! residual finite and below the value a failed solve reports, and its
  ! result no failure
  !===================================================================!

  logical function succeeded(solver, achieved)
    class(minimizer), intent(in) :: solver
    real(dp)        , intent(in) :: achieved
    type(solve_result)           :: outcome
    outcome   = solver % result()
    succeeded = ieee_is_finite(achieved) .and. achieved <= huge(1.0_dp) / 2.0_dp .and. .not. outcome % failed()
  end function succeeded

  !===================================================================!
  ! Returns the direct solve of rows over an exchange: the direct solve
  ! itself where the part is the whole, and elsewhere its substructured
  ! form, each part's interior eliminated by it and the interface solved
  ! by it on every image
  !===================================================================!

  function direct_over(direct, part) result(solve)
    class(minimizer), intent(in)  :: direct
    type(exchange)  , intent(in)  :: part
    class(minimizer), allocatable :: solve
    if (part % identity) then
       allocate(solve, source=direct)
    else
       allocate(solve, source=substructured(direct))
    end if
  end function direct_over

  !===================================================================!
  ! Creates a substructured solve whose parts and interface are solved
  ! by copies of the minimizer given
  !===================================================================!

  function substructured_of(inner) result(this)
    class(minimizer), intent(in) :: inner
    type(substructured)          :: this
    allocate(this % inner, source=inner)
    allocate(this % across, source=inner)
  end function substructured_of

end module operation_substructured
