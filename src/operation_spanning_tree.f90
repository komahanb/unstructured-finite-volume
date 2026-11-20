!=====================================================================!
! Module that states the spanning-tree relaxation: the operator split
! into a tree and the rest, and the tree solved exactly.
!
! Jacobi keeps the diagonal of A and Gauss-Seidel its lower triangle;
! this relaxation keeps a spanning tree of A's graph, the couplings of
! largest magnitude that close no loop. A tree has an exact inverse at
! the cost of one pass, since every unknown but the last of its
! component has one neighbour left when it is eliminated, as each leg
! of a stool takes its load from balance alone:
!
!      x  <-  x + T^-1 (rhs - A x)
!
!       A, its graph            the tree T          the couplings dropped
!
!      1 --- 2 --- 3           1 --- 2 --- 3                 .
!       \         /                       |               .     .
!        5 ----- 4             5 ----- 4                1 ------- 5
!
! A coupling dropped is a spring removed: its magnitude leaves the
! diagonals of its two rows, so that each row of T keeps the margin
! of its row of A, the diagonal less the off-diagonals,
!
!      T_ii  =  A_ii - sign(A_ii) (sum over couplings dropped of |A_ij|)
!
! For a symmetric operator that is a stiffness, diagonally dominant
! with couplings of the opposite sign to the diagonal (springs, a
! Laplacian, diffusion by finite volumes), T is then below A, and A
! below (1 + sigma) T, where sigma bounds how far a dropped coupling
! reaches along the tree: the iterations of a Krylov method
! preconditioned by T do not grow with the number of unknowns. Where
! the removal leaves a pivot of the wrong sign, A is not of that kind,
! and T takes A's own diagonal instead. Where that pivot is wrong too,
! every solve on the operator reports the operator singular.
!
! The elimination, formed once for each operator stated, leaves before
! roots; its two substitutions are the template's sweep along the
! correspondence of the children to their parents and along its
! converse (relation_correspondence):
!
!      v a child, u its parent:  p_u = T_uu - sum over children of A_uv A_vu / p_v
!      forward, leaves first:    y_u = y_u  - sum over children of A_uv y_v / p_v
!      scaled:                   y_v = y_v / p_v
!      back, roots first:        y_v = y_v  - A_vu y_u / p_v
!
! Over several images the tree joins only unknowns this image owns, so
! that the relaxation exchanges nothing, and the whole on one image is
! the one-part case. Each unknown is a node of the tree, whatever the
! width of the blocks it belongs to.
!
! The entries are read from the operator: a stencil's from its edges,
! any other operation's from its columns, one evaluation each.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module operation_spanning_tree

  use iso_fortran_env        , only : int64
  use util_precision         , only : dp, spacing_at_one
  use operation_minimizer    , only : minimizer, SOLVE_SINGULAR
  use operation_stencil      , only : compile_entries_from_action, compile_matrix_from_action
  use relation_correspondence, only : correspondence, many_to_many, many_to_one, distinct, fibre_sum
  use util_tally             , only : linear_solves, factorisations

  implicit none

  private

  public :: spanning_tree

  !-------------------------------------------------------------------!
  ! Type that models the spanning-tree relaxation, a member of the
  ! minimizer hierarchy, and its elimination for the operator stated:
  !
  !      order     the unknowns in the order of elimination, leaves
  !                before their parents
  !      parents   the correspondence of each child to its parent, one
  !                pair a child; children, its converse
  !      upward    a pair's weight in the forward sweep, -A_uv / p_v
  !      downward  its weight in the back sweep, -A_vu / p_v
  !      pivot     p_v
  !-------------------------------------------------------------------!

  type, extends(minimizer) :: spanning_tree

     integer              , allocatable, private :: order(:)
     type(many_to_many)                , private :: parents
     class(correspondence), allocatable, private :: children
     real(dp)             , allocatable, private :: upward(:), downward(:), pivot(:)
     logical                           , private :: singular = .false.

   contains

     procedure :: name            => spanning_tree_name
     procedure :: storage_entries => spanning_tree_storage_entries
     procedure :: solve

     procedure, private, non_overridable :: factorise_tree
     procedure, private, non_overridable :: substitute_tree

  end type spanning_tree

  ! A spanning-tree relaxation stated by the sweeps it takes
  interface spanning_tree
     module procedure spanning_tree_of
  end interface spanning_tree

contains

  !===================================================================!
  ! Returns the name of the relaxation
  !===================================================================!

  pure function spanning_tree_name(this) result(name)

    class(spanning_tree), intent(in)  :: this
    character(len=:)    , allocatable :: name

    ! Names this, which the name does not read, to keep the compiler
    ! from warning that the argument is unused
    associate (u1 => this)
    end associate

    name = 'spanning tree'

  end function spanning_tree_name

  !===================================================================!
  ! Returns the entries stored: the order, the pivot and the two
  ! weights of every unknown, and the pairs of the correspondence and
  ! of its converse
  !===================================================================!

  pure integer(int64) function spanning_tree_storage_entries(this, num_unknowns) result(entries)

    class(spanning_tree), intent(in) :: this
    integer             , intent(in) :: num_unknowns

    associate (u1 => this)
    end associate
    entries = 8_int64 * int(num_unknowns, int64)

  end function spanning_tree_storage_entries

  !===================================================================!
  ! Solves A x = rhs by sweeps x <- x + T^-1 (rhs - A x), and returns
  ! the norm of the residual achieved. The elimination is formed at the
  ! first solve on an operator and read by every solve after it; from
  ! the zero state the first residual is the right-hand side itself.
  !===================================================================!

  subroutine solve(this, rhs, x, achieved)

    class(spanning_tree), intent(inout) :: this
    real(dp)            , intent(in)    :: rhs(:)
    real(dp)            , intent(inout) :: x(:)
    real(dp)            , intent(out)   :: achieved

    real(dp), allocatable :: r(:)
    logical               :: zero_start
    integer               :: it

    call this % record_event(linear_solves)

    ! The residual at the zero state is the right-hand side itself, the
    ! same branch on every image
    call this % initialize_residual_history()
    zero_start = all(x == 0.0_dp)
    zero_start = this % distribution % maximum(merge(0.0_dp, 1.0_dp, zero_start)) == 0.0_dp
    if (zero_start) then
       r = rhs
    else
       call this % imbalance(rhs, x, r)
    end if
    achieved = this % norm(r)
    if (this % terminated(achieved, 0)) return

    ! The elimination of the operator's tree, once for the operator
    if (.not. this % diagonal_valid) then
       call this % factorise_tree(size(x))
       this % diagonal_valid = .true.
    end if
    if (this % singular) then
       call this % record_result(achieved, 0, SOLVE_SINGULAR)
       return
    end if

    do it = 1, this % max_iterations

       ! The tree's correction, in place of the residual
       call this % substitute_tree(r)
       x = x + r

       call this % imbalance(rhs, x, r)
       achieved = this % norm(r)
       if (this % terminated(achieved, it)) return

    end do

  end subroutine solve

  !===================================================================!
  ! Forms the elimination of the operator's tree over n unknowns:
  !
  !   the entries of A: the diagonal, and the couplings of two owned
  !   unknowns, each entry summed onto its distinct pair
  !        |
  !   the couplings by magnitude, largest first, each joined to the
  !   tree unless its ends are joined already (Kruskal)
  !        |
  !   leaves before their parents, each unknown's tree couplings its
  !   fibre in the correspondence of the couplings to their ends
  !        |
  !   the pivots, each the fibre sum of its children's, with the
  !   couplings dropped removed from the diagonal; a pivot of the wrong
  !   sign: again with A's own diagonal, and then singular
  !===================================================================!

  subroutine factorise_tree(this, n)

    class(spanning_tree), intent(inout) :: this
    integer             , intent(in)    :: n

    type(many_to_many)    :: listed, unique, ends
    type(many_to_one)     :: onto
    integer , allocatable :: rows(:), columns(:), lower(:), higher(:), ranked(:), root(:), tree(:)
    integer , allocatable :: degree(:), touching(:), child(:), parent(:)
    real(dp), allocatable :: weights(:), a(:,:), constant(:), diagonal(:), forward(:), backward(:)
    real(dp), allocatable :: reduced(:), dropped(:), passed(:), up_of(:), down_of(:)
    logical , allocatable :: owned(:), off(:), joined(:), eliminated(:)
    logical               :: stated
    integer               :: e, i, j, k, m, v, u, head, tail, c, attempt

    call this % record_event(factorisations)

    ! The entries of A: a stencil's from its edges, any other
    ! operation's from its columns
    call compile_entries_from_action(this % action, n, rows, columns, weights, stated)
    if (.not. stated) then
       call compile_matrix_from_action(this % action, this % graph, this % unknown_domain, &
            & this % num_unknowns, n, this % num_components, a, constant, stored=this % stored)
       rows    = [((i, i = 1, n), j = 1, n)]
       columns = [((j, i = 1, n), j = 1, n)]
       weights = reshape(a, [n * n])
    end if

    ! The unknowns this image owns; the tree joins no other
    if (allocated(this % distribution % is_owned)) then
       owned = this % distribution % is_owned
    else
       allocate(owned(n), source=.true.)
    end if

    ! The diagonal; and the couplings of two owned unknowns, each entry
    ! listed on its pair (lower, higher) and summed onto the distinct
    ! pair, forward the lower row's entry and backward the higher's
    allocate(diagonal(n), source=0.0_dp)
    do e = 1, size(rows)
       if (rows(e) == columns(e)) diagonal(rows(e)) = diagonal(rows(e)) + weights(e)
    end do
    allocate(off(size(rows)))
    do e = 1, size(rows)
       off(e) = rows(e) /= columns(e) .and. weights(e) /= 0.0_dp
       if (off(e)) off(e) = owned(rows(e)) .and. owned(columns(e))
    end do
    lower    = pack(min(rows, columns), off)
    higher   = pack(max(rows, columns), off)
    forward  = pack(merge(weights, 0.0_dp, rows < columns), off)
    backward = pack(merge(weights, 0.0_dp, rows > columns), off)
    listed   = many_to_many(of=reshape([lower, higher], [2, size(lower)], order=[2, 1]), from=n, to=n)
    call distinct(listed, unique, onto)
    forward  = onto % sum(forward)
    backward = onto % sum(backward)
    lower    = unique % pair_sources()
    higher   = unique % pair_targets()
    m        = unique % count()

    ! Kruskal: the couplings by magnitude, largest first, each joined
    ! unless its two ends are in one tree already
    ranked = descending_order(abs(forward) + abs(backward))
    root   = [(i, i = 1, n)]
    allocate(joined(m), source=.false.)
    do k = 1, m
       e = ranked(k)
       i = component_of(root, lower(e))
       j = component_of(root, higher(e))
       if (i == j) cycle
       root(max(i, j)) = min(i, j)
       joined(e) = .true.
    end do

    ! The correspondence of the tree's couplings to their two ends: the
    ! fibre of an unknown its couplings, their number its degree
    tree   = pack([(e, e = 1, m)], joined)
    ends   = many_to_many(of=reshape([tree, tree, lower(tree), higher(tree)], [2, 2 * size(tree)], order=[2, 1]), &
         & from=m, to=n)
    degree = [(ends % multiplicity(i), i = 1, n)]

    ! The magnitude each row loses with its couplings dropped
    allocate(dropped(n), source=0.0_dp)
    do e = 1, m
       if (joined(e)) cycle
       dropped(lower(e))  = dropped(lower(e))  + abs(forward(e))
       dropped(higher(e)) = dropped(higher(e)) + abs(backward(e))
    end do

    ! Leaves before their parents: an unknown of one coupling left is
    ! eliminated, and that coupling's other end is its parent, A_uv its
    ! parent's row reading it and A_vu its row reading the parent; the
    ! last of each component, of none left, is its root
    if (allocated(this % order)) deallocate(this % order)
    allocate(this % order(n), eliminated(n), child(n), parent(n))
    allocate(up_of(n), down_of(n), source=0.0_dp)
    eliminated = .false.
    tail = 0
    do i = 1, n
       if (degree(i) <= 1) then
          tail = tail + 1
          this % order(tail) = i
       end if
    end do
    head = 0
    c = 0
    do while (head < tail)
       head = head + 1
       v = this % order(head)
       eliminated(v) = .true.
       touching = ends % preimage(v)
       do k = 1, size(touching)
          e = touching(k)
          u = merge(higher(e), lower(e), lower(e) == v)
          if (eliminated(u)) cycle
          c = c + 1
          child(c)  = v
          parent(c) = u
          up_of(v)   = merge(backward(e), forward(e), lower(e) == v)
          down_of(v) = merge(forward(e), backward(e), lower(e) == v)
          degree(u) = degree(u) - 1
          if (degree(u) == 1) then
             tail = tail + 1
             this % order(tail) = u
          end if
       end do
    end do
    this % parents = many_to_many(of=reshape([child(1:c), parent(1:c)], [2, c], order=[2, 1]), from=n, to=n)
    if (allocated(this % children)) deallocate(this % children)
    allocate(this % children, source=this % parents % converse())

    ! The pivots, leaves first, each its diagonal less the fibre sum of
    ! what its children pass: with the couplings dropped removed from
    ! the diagonal, and where a pivot's sign is wrong, with A's own
    if (allocated(this % pivot)) deallocate(this % pivot)
    allocate(this % pivot(n), passed(n))
    do attempt = 1, 2
       reduced = diagonal
       if (attempt == 1) reduced = diagonal - sign(dropped, diagonal)
       passed = 0.0_dp
       this % singular = .false.
       do k = 1, n
          v = this % order(k)
          ! an unknown another image owns is no row of this image's
          if (.not. owned(v)) then
             this % pivot(v) = 1.0_dp
             cycle
          end if
          this % pivot(v) = reduced(v) - fibre_sum(passed, this % parents % preimage(v))
          if (.not. this % pivot(v) * diagonal(v) > spacing_at_one * diagonal(v)**2) then
             this % singular = .true.
             exit
          end if
          passed(v) = up_of(v) * down_of(v) / this % pivot(v)
       end do
       if (.not. this % singular) exit
    end do

    ! The weights of the two sweeps, one a pair, each pair its child's,
    ! where every pivot was formed
    if (this % singular) return
    this % upward   = -up_of(child(1:c)) / this % pivot(child(1:c))
    this % downward = -down_of(child(1:c)) / this % pivot(child(1:c))

  end subroutine factorise_tree

  !===================================================================!
  ! Replaces y by T^-1 y: the forward sweep, leaves first, each parent
  ! adding its children's values; scaled by the pivots; the back sweep,
  ! roots first, each child adding its parent's. An unknown another
  ! image owns is left at zero.
  !===================================================================!

  subroutine substitute_tree(this, y)

    class(spanning_tree), intent(in)    :: this
    real(dp)            , intent(inout) :: y(:)

    call this % parents % sweep(this % upward, y, this % order)
    y = y / this % pivot
    call this % children % sweep(this % downward, y, this % order(size(this % order):1:-1))
    if (allocated(this % distribution % is_owned)) where (.not. this % distribution % is_owned) y = 0.0_dp

  end subroutine substitute_tree

  !===================================================================!
  ! Returns the component of an unknown, the root its links reach,
  ! halving the path on the way
  !===================================================================!

  integer function component_of(root, i) result(c)

    integer, intent(inout) :: root(:)
    integer, intent(in)    :: i

    c = i
    do while (root(c) /= c)
       root(c) = root(root(c))
       c = root(c)
    end do

  end function component_of

  !===================================================================!
  ! Returns the indices of the keys from the largest to the smallest,
  ! by a partially ordered binary tree: O(m log m), ties in no
  ! particular order
  !===================================================================!

  pure function descending_order(keys) result(ranked)

    real(dp), intent(in)  :: keys(:)
    integer , allocatable :: ranked(:)

    integer :: i, last

    ranked = [(i, i = 1, size(keys))]

    ! A binary tree of the indices, each parent's key at most its
    ! children's; each removal puts the smallest left at the end, so that
    ! the order read from the front descends
    do i = size(keys) / 2, 1, -1
       call sink(i, size(keys))
    end do
    do last = size(keys), 2, -1
       ranked([1, last]) = ranked([last, 1])
       call sink(1, last - 1)
    end do

  contains

    pure subroutine sink(top, filled)
      integer, intent(in) :: top, filled
      integer :: at, child
      at = top
      do
         child = 2 * at
         if (child > filled) exit
         if (child < filled) then
            if (keys(ranked(child + 1)) < keys(ranked(child))) child = child + 1
         end if
         if (keys(ranked(at)) <= keys(ranked(child))) exit
         ranked([at, child]) = ranked([child, at])
         at = child
      end do
    end subroutine sink

  end function descending_order

  !===================================================================!
  ! Creates a spanning-tree relaxation stated by the sweeps it takes:
  ! one as a preconditioner
  !===================================================================!

  function spanning_tree_of(sweeps) result(this)
    integer, intent(in) :: sweeps
    type(spanning_tree) :: this
    this % max_iterations = sweeps
  end function spanning_tree_of

end module operation_spanning_tree
