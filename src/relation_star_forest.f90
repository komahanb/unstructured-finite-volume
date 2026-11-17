!=====================================================================!
! Module that states the star forest: the incidence of a many-to-one
! map, pi : leaves -> roots.
!
! Every leaf has exactly one root; a root has any number of leaves,
! its fibre. Each root and its fibre form a star, and the stars are
! disjoint, so the incidence is a forest of stars:
!
!         roots        1             2           3
!                    / | \           |          / \
!         leaves    1  2  3          4         5   6
!
!         pi = [1, 1, 1, 2, 3, 3]     fibre(1) = [1, 2, 3]
!
! One structure states every pattern of the copies it replaces, read
! from it and never set:
!
!      many-to-one     read from the leaves to their roots
!      one-to-many     read from a root to its fibre
!      one-to-one      every fibre of one leaf: the serial case
!
! The direction is the side read, the multiplicity the size of each
! fibre. A many-to-many incidence is two star forests sharing their
! leaves, the pairs it relates.
!
! What is here: the map and its fibres, stored once and read both
! ways. What is not: values. The shares on the leaves, and the data
! moved along the map, are fields; the transfer reads them.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module relation_star_forest

  implicit none

  private

  public :: star_forest

  !-------------------------------------------------------------------!
  ! Type that models the star forest: the root of every leaf, and the
  ! leaves of every root, the same incidence read from either side
  !-------------------------------------------------------------------!

  type :: star_forest

     ! pi, read from the leaves: the root of each leaf
     integer, allocatable, private :: root_of(:)

     ! pi, read from the roots: the leaves of root r are
     ! leaf_at(fibre_start(r) : fibre_start(r + 1) - 1)
     integer, allocatable, private :: fibre_start(:)
     integer, allocatable, private :: leaf_at(:)

   contains

     procedure :: num_leaves
     procedure :: num_roots
     procedure :: root
     procedure :: fibre
     procedure :: multiplicity

  end type star_forest

  interface star_forest
     module procedure create
  end interface star_forest

contains

  !===================================================================!
  ! Creates the star forest of a map: the root of each leaf, among
  ! num_roots roots. A root may have no leaf; a leaf without a root in
  ! 1..num_roots stops the program.
  !===================================================================!

  pure type(star_forest) function create(root_of, num_roots) result(this)

    integer, intent(in) :: root_of(:)
    integer, intent(in) :: num_roots

    integer :: leaf, r
    integer, allocatable :: next(:)

    ! Every leaf has one root among the roots
    if (num_roots < 0) error stop 'star_forest: the number of roots is negative'
    if (size(root_of) > 0) then
       if (any(root_of < 1) .or. any(root_of > num_roots)) then
          error stop 'star_forest: a leaf has no root among 1..num_roots'
       end if
    end if
    this % root_of = root_of

    ! The size of each fibre, accumulated into its start
    allocate(this % fibre_start(num_roots + 1), source=0)
    do leaf = 1, size(root_of)
       this % fibre_start(root_of(leaf) + 1) = this % fibre_start(root_of(leaf) + 1) + 1
    end do
    this % fibre_start(1) = 1
    do r = 1, num_roots
       this % fibre_start(r + 1) = this % fibre_start(r + 1) + this % fibre_start(r)
    end do

    ! The leaves of each fibre, in the order of the leaves
    allocate(this % leaf_at(size(root_of)), next(num_roots))
    next = this % fibre_start(1:num_roots)
    do leaf = 1, size(root_of)
       this % leaf_at(next(root_of(leaf))) = leaf
       next(root_of(leaf)) = next(root_of(leaf)) + 1
    end do

  end function create

  !===================================================================!
  ! Returns the number of leaves
  !===================================================================!

  pure integer function num_leaves(this)

    class(star_forest), intent(in) :: this

    num_leaves = 0
    if (allocated(this % root_of)) num_leaves = size(this % root_of)

  end function num_leaves

  !===================================================================!
  ! Returns the number of roots
  !===================================================================!

  pure integer function num_roots(this)

    class(star_forest), intent(in) :: this

    num_roots = 0
    if (allocated(this % fibre_start)) num_roots = size(this % fibre_start) - 1

  end function num_roots

  !===================================================================!
  ! Returns the root of a leaf: pi read many-to-one
  !===================================================================!

  pure integer function root(this, leaf)

    class(star_forest), intent(in) :: this
    integer           , intent(in) :: leaf

    root = this % root_of(leaf)

  end function root

  !===================================================================!
  ! Returns the leaves of a root, its fibre: pi read one-to-many
  !===================================================================!

  pure function fibre(this, r) result(leaves)

    class(star_forest), intent(in) :: this
    integer           , intent(in) :: r
    integer, allocatable           :: leaves(:)

    leaves = this % leaf_at(this % fibre_start(r) : this % fibre_start(r + 1) - 1)

  end function fibre

  !===================================================================!
  ! Returns the number of leaves of a root, the size of its fibre: one
  ! for every root in the one-to-one case
  !===================================================================!

  pure integer function multiplicity(this, r)

    class(star_forest), intent(in) :: this
    integer           , intent(in) :: r

    multiplicity = this % fibre_start(r + 1) - this % fibre_start(r)

  end function multiplicity

end module relation_star_forest
