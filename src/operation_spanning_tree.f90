!=====================================================================!
! Module that states the spanning-tree relaxation: the operator split
! into a tree and the rest, and the tree solved exactly.
!
! Jacobi keeps the diagonal blocks of A and Gauss-Seidel its lower
! triangle; this relaxation keeps a spanning tree of A's graph of
! blocks, the couplings of largest magnitude that close no loop. A
! block is the components of one point, as the sweeps take it
! (operation_minimization): a body of the mechanism, joined to its
! neighbours by springs of several components. A tree has an exact
! inverse at the cost of one pass, since every block but the last of
! its component has one neighbour left when it is eliminated, as each
! leg of a stool takes its load from balance alone:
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
! diagonal of each row it reads, so that each row of T keeps the
! margin of its row of A, the diagonal less the off-diagonals,
!
!      T_ii  =  A_ii - sign(A_ii) (sum over couplings dropped of |A_ij|)
!
! where A_ii is not zero. For a symmetric operator that is a stiffness,
! diagonally dominant with couplings of the opposite sign to the
! diagonal (springs, a Laplacian, diffusion by finite volumes), T is
! then below A, and A below (1 + sigma) T, where sigma bounds how far a
! dropped coupling reaches along the tree: the iterations of a Krylov
! method preconditioned by T do not grow with the number of unknowns.
! Where the removal leaves a pivot singular, or a diagonal of the wrong
! sign, A is not of that kind, and T takes A's own diagonal blocks
! instead. Where a pivot is singular then too, every solve on the
! operator reports the operator singular.
!
! The elimination, formed once for each operator stated, leaves before
! roots; its two substitutions are the template's sweep along the
! correspondence of the children to their parents and along its
! converse (relation_correspondence), each pair's weight a block:
!
!      C a child, V its parent:  P_V = T_VV - sum over children of A_VC P_C^-1 A_CV
!      forward, leaves first:    y_V = y_V  - sum over children of A_VC P_C^-1 y_C
!      scaled:                   y_V = P_V^-1 y_V
!      back, roots first:        y_C = y_C  - P_C^-1 A_CV y_V
!
! Over several images the tree joins only blocks this image owns, so
! that the relaxation exchanges nothing, and the whole on one image is
! the one-part case.
!
! The entries are read from the operator: a stencil's from its edges,
! any other operation's from its columns, one evaluation each.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module operation_spanning_tree

  use iso_fortran_env        , only : int64
  use util_precision         , only : dp
  use operation_minimizer    , only : minimizer, SOLVE_SINGULAR
  use operation_stencil      , only : compile_entries_from_action, compile_matrix_from_action
  use relation_correspondence, only : correspondence, many_to_many, many_to_one, distinct
  use util_factorisation     , only : dense_factorisation
  use util_tally             , only : linear_solves, factorisations

  implicit none

  private

  public :: spanning_tree

  !-------------------------------------------------------------------!
  ! Type that models the spanning-tree relaxation, a member of the
  ! minimizer hierarchy, and its elimination for the operator stated:
  !
  !      order     the blocks in the order of elimination, leaves
  !                before their parents
  !      parents   the correspondence of each child to its parent, one
  !                pair a child; children, its converse
  !      upward    a pair's block in the forward sweep, -A_VC P_C^-1
  !      downward  its block in the back sweep, -P_C^-1 A_CV
  !      inverse   P_V^-1
  !-------------------------------------------------------------------!

  type, extends(minimizer) :: spanning_tree

     integer              , allocatable, private :: order(:)
     type(many_to_many)                , private :: parents
     class(correspondence), allocatable, private :: children
     real(dp)             , allocatable, private :: upward(:,:,:), downward(:,:,:), inverse(:,:,:)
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
  ! Returns the entries stored: three square blocks of the width a
  ! block, its two weights and its inverse pivot, and its order and the
  ! pairs of the correspondence and of its converse
  !===================================================================!

  pure integer(int64) function spanning_tree_storage_entries(this, num_unknowns) result(entries)

    class(spanning_tree), intent(in) :: this
    integer             , intent(in) :: num_unknowns

    entries = int(num_unknowns, int64) * (3_int64 * int(max(this % block_width, 1), int64) + 5_int64)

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
  ! Forms the elimination of the operator's tree over n unknowns in
  ! blocks of the width stated:
  !
  !   the entries of A: the diagonal blocks, and the couplings of two
  !   owned blocks, each entry placed in its distinct pair's block
  !        |
  !   the couplings by magnitude, largest first, each joined to the
  !   tree unless its ends are joined already (Kruskal)
  !        |
  !   leaves before their parents, each block's tree couplings its
  !   fibre in the correspondence of the couplings to their ends
  !        |
  !   the pivots, each its diagonal block less what its children pass,
  !   with the couplings dropped removed from the diagonal; a pivot
  !   singular or a diagonal of the wrong sign: again with A's own
  !   diagonal blocks, and then singular
  !===================================================================!

  subroutine factorise_tree(this, n)

    class(spanning_tree), intent(inout) :: this
    integer             , intent(in)    :: n

    type(many_to_many)        :: listed, unique, ends
    type(many_to_one)         :: onto
    type(dense_factorisation) :: factor
    integer , allocatable :: rows(:), columns(:), row_block(:), column_block(:), ranked(:), root(:), tree(:)
    integer , allocatable :: lower(:), higher(:), degree(:), touching(:), child(:), parent(:), coupling(:), place(:)
    integer , allocatable :: pair_of(:)
    real(dp), allocatable :: weights(:), a(:,:), constant(:), diagonal(:,:,:), forward(:,:,:), backward(:,:,:)
    real(dp), allocatable :: reduced(:,:,:), dropped(:,:), passed(:,:,:), pivot(:,:), column(:)
    logical , allocatable :: owned(:), off(:), joined(:), eliminated(:), child_is_lower(:), relaxed(:)
    integer , allocatable :: place_of_reaction(:)
    logical               :: stated, same_signs
    integer               :: w, nb, e, i, j, k, m, v, u, head, tail, c, p, attempt

    call this % record_event(factorisations)

    ! The width of a block, one where it does not divide the unknowns
    w = max(this % block_width, 1)
    if (mod(n, w) /= 0) w = 1
    nb = n / w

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
    row_block    = (rows - 1) / w + 1
    column_block = (columns - 1) / w + 1

    ! The blocks this image owns, by their first unknown; the tree joins
    ! no other
    allocate(owned(nb), source=.true.)
    if (allocated(this % distribution % is_owned)) owned = this % distribution % is_owned([((i - 1) * w + 1, i = 1, nb)])

    ! The unknowns the blocks relax: all but the reactions of an
    ! integral over the region, each of which is its own identity, its
    ! row and column out of the tree, as Gauss-Seidel takes them
    allocate(relaxed(n), source=.true.)
    place_of_reaction = this % reaction_places()
    do j = 1, size(place_of_reaction)
       if (place_of_reaction(j) > 0) relaxed(place_of_reaction(j)) = .false.
    end do

    ! The diagonal blocks, each entry of a block's rows reading its own
    ! components placed in the block
    allocate(diagonal(w, w, nb), source=0.0_dp)
    allocate(off(size(rows)))
    do e = 1, size(rows)
       i = rows(e) - (row_block(e) - 1) * w
       j = columns(e) - (column_block(e) - 1) * w
       off(e) = relaxed(rows(e)) .and. relaxed(columns(e))
       if (off(e) .and. row_block(e) == column_block(e)) diagonal(i, j, row_block(e)) = diagonal(i, j, row_block(e)) + weights(e)
       off(e) = off(e) .and. row_block(e) /= column_block(e) .and. weights(e) /= 0.0_dp
       if (off(e)) off(e) = owned(row_block(e)) .and. owned(column_block(e))
    end do
    do i = 1, n
       if (.not. relaxed(i)) diagonal(i - ((i - 1) / w) * w, i - ((i - 1) / w) * w, (i - 1) / w + 1) = 1.0_dp
    end do

    ! The couplings of two owned blocks: each entry listed on its pair
    ! of blocks (lower, higher), and placed in the block of the distinct
    ! pair it falls onto, forward the lower block's rows reading the
    ! higher, backward the higher's reading the lower
    place  = pack([(e, e = 1, size(rows))], off)
    listed = many_to_many(of=reshape([min(row_block(place), column_block(place)), &
         &                            max(row_block(place), column_block(place))], [2, size(place)], order=[2, 1]), &
         &                from=nb, to=nb)
    call distinct(listed, unique, onto)
    lower  = unique % pair_sources()
    higher = unique % pair_targets()
    m      = unique % count()
    allocate(forward(w, w, m), backward(w, w, m), source=0.0_dp)
    do k = 1, size(place)
       e = place(k)
       p = onto % image(k)
       i = rows(e) - (row_block(e) - 1) * w
       j = columns(e) - (column_block(e) - 1) * w
       if (row_block(e) < column_block(e)) then
          forward(i, j, p) = forward(i, j, p) + weights(e)
       else
          backward(i, j, p) = backward(i, j, p) + weights(e)
       end if
    end do

    ! Kruskal: the couplings by magnitude, largest first, each joined
    ! unless its two ends are in one tree already
    ranked = descending_order([(norm2(forward(:, :, p)) + norm2(backward(:, :, p)), p = 1, m)])
    root   = [(i, i = 1, nb)]
    allocate(joined(m), source=.false.)
    do k = 1, m
       p = ranked(k)
       i = component_of(root, lower(p))
       j = component_of(root, higher(p))
       if (i == j) cycle
       root(max(i, j)) = min(i, j)
       joined(p) = .true.
    end do

    ! The correspondence of the tree's couplings to their two ends: the
    ! fibre of a block its couplings, their number its degree
    tree   = pack([(p, p = 1, m)], joined)
    ends   = many_to_many(of=reshape([tree, tree, lower(tree), higher(tree)], [2, 2 * size(tree)], order=[2, 1]), &
         & from=m, to=nb)
    degree = [(ends % multiplicity(i), i = 1, nb)]

    ! The magnitude each row loses with its couplings dropped
    allocate(dropped(w, nb), source=0.0_dp)
    do p = 1, m
       if (joined(p)) cycle
       dropped(:, lower(p))  = dropped(:, lower(p))  + sum(abs(forward(:, :, p)), dim=2)
       dropped(:, higher(p)) = dropped(:, higher(p)) + sum(abs(backward(:, :, p)), dim=2)
    end do

    ! Leaves before their parents: a block of one coupling left is
    ! eliminated, and that coupling's other end is its parent; the last
    ! of each component, of none left, is its root
    if (allocated(this % order)) deallocate(this % order)
    allocate(this % order(nb), eliminated(nb), child(nb), parent(nb), coupling(nb), child_is_lower(nb))
    allocate(pair_of(nb), source=0)
    eliminated = .false.
    tail = 0
    do i = 1, nb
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
          p = touching(k)
          u = merge(higher(p), lower(p), lower(p) == v)
          if (eliminated(u)) cycle
          c = c + 1
          child(c)          = v
          parent(c)         = u
          coupling(c)       = p
          child_is_lower(c) = lower(p) == v
          pair_of(v)        = c
          degree(u) = degree(u) - 1
          if (degree(u) == 1) then
             tail = tail + 1
             this % order(tail) = u
          end if
       end do
    end do
    this % parents = many_to_many(of=reshape([child(1:c), parent(1:c)], [2, c], order=[2, 1]), from=nb, to=nb)
    if (allocated(this % children)) deallocate(this % children)
    allocate(this % children, source=this % parents % converse())

    ! The pivots, leaves first, each its diagonal block less what its
    ! children pass, each child's A_VC P_C^-1 A_CV: with the couplings
    ! dropped removed from the diagonal, and where a pivot is singular
    ! or a diagonal turns its sign, with A's own diagonal blocks
    if (allocated(this % inverse)) deallocate(this % inverse)
    allocate(this % inverse(w, w, nb), passed(w, w, nb), pivot(w, w))
    if (allocated(this % upward)) deallocate(this % upward, this % downward)
    allocate(this % upward(w, w, c), this % downward(w, w, c))
    do attempt = 1, 2
       reduced = diagonal
       if (attempt == 1) then
          do v = 1, nb
             do i = 1, w
                if (diagonal(i, i, v) /= 0.0_dp) reduced(i, i, v) = diagonal(i, i, v) - sign(dropped(i, v), diagonal(i, i, v))
             end do
          end do
       end if
       this % singular = .false.
       same_signs = .true.
       do k = 1, nb
          v = this % order(k)
          this % inverse(:, :, v) = identity_of(w)

          ! a block another image owns is no row of this image's
          if (.not. owned(v)) cycle

          ! the pivot: the diagonal block less what the children pass
          pivot = reduced(:, :, v)
          touching = this % parents % preimage(v)
          do j = 1, size(touching)
             pivot = pivot - passed(:, :, touching(j))
          end do
          do i = 1, w
             if (diagonal(i, i, v) /= 0.0_dp) same_signs = same_signs .and. pivot(i, i) * diagonal(i, i, v) > 0.0_dp
          end do
          call factor % factorise(pivot, tiny(1.0_dp))
          this % singular = factor % singular() .or. (attempt == 1 .and. .not. same_signs)
          if (this % singular) exit
          do j = 1, w
             call factor % substitute(identity_column(w, j), column, transposed=.false.)
             this % inverse(:, j, v) = column
          end do

          ! what this block passes to its parent, and the blocks of its
          ! pair in the two sweeps; a root passes nothing
          if (pair_of(v) > 0) call place_child(pair_of(v))
       end do
       if (.not. this % singular) exit
    end do

  contains

    ! The blocks of the k-th pair, of a child C and its parent V: A_VC its
    ! parent's rows reading it, A_CV its rows reading the parent; the
    ! parent's pivot reads what it passes, A_VC P_C^-1 A_CV
    subroutine place_child(k)
      integer, intent(in) :: k
      real(dp) :: parent_reads(w, w), child_reads(w, w)
      if (child_is_lower(k)) then
         parent_reads = backward(:, :, coupling(k))
         child_reads  = forward(:, :, coupling(k))
      else
         parent_reads = forward(:, :, coupling(k))
         child_reads  = backward(:, :, coupling(k))
      end if
      this % upward(:, :, k)   = -matmul(parent_reads, this % inverse(:, :, child(k)))
      this % downward(:, :, k) = -matmul(this % inverse(:, :, child(k)), child_reads)
      passed(:, :, child(k))   = -matmul(this % upward(:, :, k), child_reads)
    end subroutine place_child

  end subroutine factorise_tree

  !===================================================================!
  ! Replaces y by T^-1 y: the forward sweep, leaves first, each parent
  ! adding its children's values; scaled by the inverse pivots; the
  ! back sweep, roots first, each child adding its parent's. A block
  ! another image owns is left at zero.
  !===================================================================!

  subroutine substitute_tree(this, y)

    class(spanning_tree), intent(in)    :: this
    real(dp)            , intent(inout) :: y(:)

    integer :: w, v

    w = size(this % inverse, 1)
    call this % parents % sweep(this % upward, y, this % order)
    do v = 1, size(this % inverse, 3)
       y((v - 1) * w + 1 : v * w) = matmul(this % inverse(:, :, v), y((v - 1) * w + 1 : v * w))
    end do
    call this % children % sweep(this % downward, y, this % order(size(this % order):1:-1))
    if (allocated(this % distribution % is_owned)) where (.not. this % distribution % is_owned) y = 0.0_dp

  end subroutine substitute_tree

  !===================================================================!
  ! Returns the identity of order w, and its column j
  !===================================================================!

  pure function identity_of(w) result(one)

    integer, intent(in) :: w
    real(dp)            :: one(w, w)

    integer :: i

    one = 0.0_dp
    do i = 1, w
       one(i, i) = 1.0_dp
    end do

  end function identity_of

  pure function identity_column(w, j) result(unit)

    integer, intent(in) :: w, j
    real(dp)            :: unit(w)

    unit = 0.0_dp
    unit(j) = 1.0_dp

  end function identity_column

  !===================================================================!
  ! Returns the component of a block, the root its links reach, halving
  ! the path on the way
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
