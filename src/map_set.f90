!=====================================================================!
! Module that states the set map: which representation describes
! which set. It is keyed on graph identity, and stored outside the
! graph and outside the representation:
!
!     set graph  ->  set representation
!
!   rows                    extents
!   at 1   id(S1)   ---->   S1's representation, how its members are stored
!   at 2   id(S2)   ---->   S2's representation
!   ...
!
! A graph identifies which set; a representation specifies how its
! members are stored. This map is the association between them, and
! it is the only module where the two are combined.
!
! The map returns no references, so its storage is simple. Every query
! is returned by value. No caller receives a pointer into this map's
! storage, so:
!
!     rows may store their representation as an ALLOCATABLE component
!     the row array may grow by move_alloc and relocate freely
!     intrinsic assignment deep-copies, so no defined assignment
!     nothing is freed twice, so no finalizer
!
! relational_binding needs all of that because it returns pointers
! into its rows; this map needs none of it because it returns none.
! Returning no reference is what removes the lifetime problem.
!
! If a caller needs a non-owning representation, that is a new
! lifetime check to be written and measured first, not an accessor to
! be added without one.
!
! And the map references nothing either. Returning no reference
! outward was only half the law. This map once keyed its rows on
!
!     type(graph), pointer :: element
!
! which references the caller's graph inward, in order to identify it
! later. Then the map outlived its own key: with the binder's graph
! deallocated, every lookup scanned freed storage, and the native
! allocator returned correct values, with 170 invalid reads under
! valgrind, in every lookup and so in all six queries and in bind
! itself. A value that is correct because the page has not been reused
! yet is not a valid result.
!
! A row now stores a copy of the identity:
!
!     an identity map owns its keys by value;
!     it references no graph object in order to identify it.
!
! A token is all that identification needs: matches is the one
! comparison, and it reads nothing outside this map. So bind no longer
! requires TARGET, and a map may outlive every graph variable that
! built it, which is what an association stored outside both objects
! means.
!
! The token is infrastructure and stays here: nothing in the set view
! takes or returns one. A caller names a set with a type(graph), as
! before. A copy of a graph stores its token, so a copy is the same
! set, and that is exactly why the key may be copied.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module map_set

  use graph_fractal         , only : graph
  use map_token_rows        , only : identity_rows
  use map_set_representation, only : set_representation

  implicit none

  private

  public :: set_map
  public :: finite_set

  !-------------------------------------------------------------------!
  ! Type that models a finite set: its identity and its number of
  ! members, together. It is stated here, beside the set map, the one
  ! module where an identity and what describes its members meet, so
  ! that a set can be named whole where a sentence needs it:
  !
  !      many_to_one(of=owner, from=cells, to=processors)
  !
  ! The count is a snapshot taken when the set is named, as a field
  ! takes the count of its domain.
  !-------------------------------------------------------------------!

  type :: finite_set
     type(graph), private :: set_identity
     integer    , private :: count = 0
   contains
     procedure :: identity
     procedure :: num_members
  end type finite_set

  interface finite_set
     module procedure create_finite_set
  end interface finite_set

  !-------------------------------------------------------------------!
  ! Type that models the extent of one set: how its members are
  ! stored. The extents run parallel to the table's keys, and each
  ! stores its own kind of representation.
  !-------------------------------------------------------------------!

  type :: extent
     class(set_representation), allocatable :: representation
  end type extent

  !-------------------------------------------------------------------!
  ! Type that models the set map: rows keyed on identity, an extent per
  ! row
  !-------------------------------------------------------------------!

  type :: set_map

     type(identity_rows)      , private :: rows
     type(extent), allocatable, private :: extents(:)

   contains

     procedure :: bind

     !----------------------------------------------------------------!
     ! The dispatched queries. Each finds the row by identity and calls
     ! the representation, returning a value.
     !----------------------------------------------------------------!

     procedure :: describes
     procedure :: num_members_of
     procedure :: member_of
     procedure :: members_of
     procedure :: has
     procedure :: index_in

     !----------------------------------------------------------------!
     ! The extent itself, copied. This is how a compiled
     ! representation, a CSR relation's row numbering, takes the
     ! coordinates it will need for its whole lifetime, at the one
     ! point where a map is in scope.
     !
     ! It is not the non-owning accessor the header describes: the
     ! result is a newly allocated copy, so the caller owns it and the
     ! map may grow, relocate or be deallocated without affecting it.
     ! Returning a reference is what would need a lifetime check.
     ! Copying needs only a reason, and compiling one is the reason.
     !----------------------------------------------------------------!

     procedure :: extent_of

  end type set_map

contains

  !===================================================================!
  ! Names a finite set: its identity and its number of members
  !===================================================================!

  type(finite_set) function create_finite_set(identity, num_members) result(this)

    type(graph), intent(in) :: identity
    integer    , intent(in) :: num_members

    if (num_members < 0) error stop 'finite_set: the number of members is negative'
    this % set_identity = identity
    this % count        = num_members

  end function create_finite_set

  !===================================================================!
  ! Returns the set's identity
  !===================================================================!

  function identity(this)

    class(finite_set), intent(in) :: this
    type(graph)                   :: identity

    identity = this % set_identity

  end function identity

  !===================================================================!
  ! Returns the set's number of members
  !===================================================================!

  pure integer function num_members(this)

    class(finite_set), intent(in) :: this

    num_members = this % count

  end function num_members

  !===================================================================!
  ! Binds a representation to a set. A set is described once: a second
  ! binding would leave two representations for one key.
  !===================================================================!

  subroutine bind(this, element, representation)

    class(set_map)           , intent(inout) :: this
    type(graph)              , intent(in)    :: element
    class(set_representation), intent(in)    :: representation

    type(extent), allocatable :: extended_extents(:)
    integer                   :: n, at

    at = this % rows % append(element % id(), &
         & 'map_set: a set map is keyed on assigned identity', &
         & 'map_set: a set is described once')

    ! The extents double their capacity, so a bind costs amortised
    ! constant time rather than a copy of every representation
    if (.not. allocated(this % extents)) allocate(this % extents(max(at, 8)))
    if (at > size(this % extents)) then
       n = size(this % extents)
       allocate(extended_extents(2 * n))
       extended_extents(1:n) = this % extents(1:n)
       call move_alloc(extended_extents, this % extents)
    end if
    allocate(this % extents(at) % representation, source=representation)

  end subroutine bind

  !===================================================================!
  ! Returns whether a representation describes the set
  !===================================================================!

  pure logical function describes(this, element)

    class(set_map), intent(in) :: this
    type(graph)   , intent(in) :: element

    describes = this % rows % position(element % id()) /= 0

  end function describes

  !===================================================================!
  ! Returns the number of the set's members.
  !
  ! In this and every query below, a set with no representation is not
  ! a set this map can evaluate, and the program stops rather than
  ! fabricating an extent.
  !===================================================================!

  integer function num_members_of(this, element)

    class(set_map), intent(in) :: this
    type(graph)   , intent(in) :: element

    integer :: at

    at = this % rows % row(element % id(), 'map_set: no representation describes that set')

    num_members_of = this % extents(at) % representation % num_members()

  end function num_members_of

  !===================================================================!
  ! Returns the member at a position of the set
  !===================================================================!

  integer function member_of(this, element, position)

    class(set_map), intent(in) :: this
    type(graph)   , intent(in) :: element
    integer       , intent(in) :: position

    integer :: at

    at = this % rows % row(element % id(), 'map_set: no representation describes that set')

    member_of = this % extents(at) % representation % member(position)

  end function member_of

  !===================================================================!
  ! Returns every member of the set, in its order
  !===================================================================!

  subroutine members_of(this, element, values)

    class(set_map)      , intent(in)  :: this
    type(graph)         , intent(in)  :: element
    integer, allocatable, intent(out) :: values(:)

    integer :: at

    at = this % rows % row(element % id(), 'map_set: no representation describes that set')

    call this % extents(at) % representation % members(values)

  end subroutine members_of

  !===================================================================!
  ! Returns whether the set has a value as a member
  !===================================================================!

  logical function has(this, element, value)

    class(set_map), intent(in) :: this
    type(graph)   , intent(in) :: element
    integer       , intent(in) :: value

    integer :: at

    at = this % rows % row(element % id(), 'map_set: no representation describes that set')

    has = this % extents(at) % representation % has(value)

  end function has

  !===================================================================!
  ! Returns a copy of the set's representation, owned by the caller
  !===================================================================!

  subroutine extent_of(this, element, extent)

    class(set_map)                        , intent(in)  :: this
    type(graph)                           , intent(in)  :: element
    class(set_representation), allocatable, intent(out) :: extent

    integer :: at

    at = this % rows % row(element % id(), 'map_set: no representation describes that set')

    allocate(extent, source=this % extents(at) % representation)

  end subroutine extent_of

  !===================================================================!
  ! Returns the position of a value within the set, as its
  ! representation numbers it
  !===================================================================!

  integer function index_in(this, element, value)

    class(set_map), intent(in) :: this
    type(graph)   , intent(in) :: element
    integer       , intent(in) :: value

    integer :: at

    at = this % rows % row(element % id(), 'map_set: no representation describes that set')

    index_in = this % extents(at) % representation % local_index(value)

  end function index_in

end module map_set
