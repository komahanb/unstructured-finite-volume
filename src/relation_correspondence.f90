!=====================================================================!
! Module that states the correspondence: a source set, a target set,
! and the pairs between them, read as
!
!      the correspondence of the pairs, from the sources, to the targets
!
! A correspondence is of one of four kinds, by whether each side has
! one pair or many:
!
!                       to one target     to many targets
!      from one source  one_to_one        one_to_many
!      from many        many_to_one       many_to_many
!
! The converse reverses every pair. many_to_one and one_to_many are
! each other's converse; one_to_one and many_to_many are
! self-converse. Every correspondence is a span of two many_to_one
! correspondences sharing its pairs, so many_to_one is the one kind
! the others are built from.
!
! many_to_one: every source has exactly one image, and a target the
! sources that map onto it, its preimage:
!
!         targets         1             2           3
!                       / | \           |          / \
!         sources      1  2  3          4         5   6
!
!         image = [1, 1, 1, 2, 3, 3]     preimage(1) = [1, 2, 3]
!
! The multiplicity of a target is the size of its preimage, read from
! the structure and never set: one for every target in the serial
! case, where many_to_one is one_to_one.
!
! The two sets are named by their identities, as a field names its
! domain: domain() is the set of the sources and codomain() the set of
! the targets, each with its count as a snapshot. A correspondence made
! from counts alone, between sets that have no identity of their own,
! names neither.
!
! What is here: the pairs, stored once and read from either side. What
! is not: values. The shares of the sources, and the data moved along
! the correspondence, are fields; the transfer reads them.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module relation_correspondence

  use graph_fractal, only : graph

  implicit none

  private

  public :: correspondence, many_to_one

  !-------------------------------------------------------------------!
  ! Type that models the correspondence: the counts of its two sets and
  ! the preimage of a target, read by every kind
  !-------------------------------------------------------------------!

  type, abstract :: correspondence
   contains
     procedure(count_interface)   , deferred :: num_sources
     procedure(count_interface)   , deferred :: num_targets
     procedure(members_interface) , deferred :: preimage
     procedure(member_count)      , deferred :: multiplicity
  end type correspondence

  abstract interface

     pure integer function count_interface(this)
       import :: correspondence
       class(correspondence), intent(in) :: this
     end function count_interface

     pure function members_interface(this, member) result(members)
       import :: correspondence
       class(correspondence), intent(in) :: this
       integer              , intent(in) :: member
       integer, allocatable              :: members(:)
     end function members_interface

     pure integer function member_count(this, member)
       import :: correspondence
       class(correspondence), intent(in) :: this
       integer              , intent(in) :: member
     end function member_count

  end interface

  !-------------------------------------------------------------------!
  ! Type that models the many-to-one correspondence: the image of every
  ! source, and the preimage of every target, the same pairs read from
  ! either side
  !-------------------------------------------------------------------!

  type, extends(correspondence) :: many_to_one

     ! The image of each source
     integer, allocatable, private :: image_of(:)

     ! The preimage of target t is
     ! source_at(preimage_start(t) : preimage_start(t + 1) - 1)
     integer, allocatable, private :: preimage_start(:)
     integer, allocatable, private :: source_at(:)

     ! The identities of the two sets, where they have one
     type(graph), private :: source_set
     type(graph), private :: target_set
     logical    , private :: identified = .false.

   contains

     procedure :: num_sources  => many_to_one_num_sources
     procedure :: num_targets  => many_to_one_num_targets
     procedure :: image
     procedure :: preimage     => many_to_one_preimage
     procedure :: multiplicity => many_to_one_multiplicity
     procedure :: domain
     procedure :: codomain
     procedure :: has_sets

  end type many_to_one

  interface many_to_one
     module procedure create
     module procedure create_between
  end interface many_to_one

contains

  !===================================================================!
  ! Creates the many-to-one correspondence of an image map, from its
  ! sources, to its targets: of(s) is the image of source s, from is
  ! the number of sources and to the number of targets. A target may
  ! have no source; a source without an image among 1..to stops the
  ! program.
  !===================================================================!

  pure type(many_to_one) function create(of, from, to) result(this)

    integer, intent(in) :: of(:)
    integer, intent(in) :: from
    integer, intent(in) :: to

    integer              :: source, t
    integer, allocatable :: next(:)

    ! Every source has one image among the targets
    if (from /= size(of)) error stop 'many_to_one: the image map is not of every source'
    if (to < 0) error stop 'many_to_one: the number of targets is negative'
    if (from > 0) then
       if (any(of < 1) .or. any(of > to)) then
          error stop 'many_to_one: a source has no image among 1..to'
       end if
    end if
    this % image_of = of

    ! The size of each preimage, accumulated into its start
    allocate(this % preimage_start(to + 1), source=0)
    do source = 1, from
       this % preimage_start(of(source) + 1) = this % preimage_start(of(source) + 1) + 1
    end do
    this % preimage_start(1) = 1
    do t = 1, to
       this % preimage_start(t + 1) = this % preimage_start(t + 1) + this % preimage_start(t)
    end do

    ! The sources of each preimage, in the order of the sources
    allocate(this % source_at(from), next(to))
    next = this % preimage_start(1:to)
    do source = 1, from
       this % source_at(next(of(source))) = source
       next(of(source)) = next(of(source)) + 1
    end do

  end function create

  !===================================================================!
  ! Creates the many-to-one correspondence of an image map between two
  ! named sets: of(s) is the image of source s, from the set of the
  ! sources, to the set of the targets, which has num_targets members
  !===================================================================!

  type(many_to_one) function create_between(of, from, to, num_targets) result(this)

    integer    , intent(in) :: of(:)
    type(graph), intent(in) :: from
    type(graph), intent(in) :: to
    integer    , intent(in) :: num_targets

    ! The pairs, as from counts
    this = create(of, size(of), num_targets)

    ! The sets they relate, by identity
    this % source_set = from
    this % target_set = to
    this % identified = .true.

  end function create_between

  !===================================================================!
  ! Returns whether the two sets are named by identities
  !===================================================================!

  pure logical function has_sets(this)

    class(many_to_one), intent(in) :: this

    has_sets = this % identified

  end function has_sets

  !===================================================================!
  ! Returns the set of the sources, by identity; a correspondence made
  ! from counts alone has none, and stops the program
  !===================================================================!

  function domain(this) result(set)

    class(many_to_one), intent(in) :: this
    type(graph)                    :: set

    if (.not. this % identified) error stop 'many_to_one: made from counts alone, it names no domain'
    set = this % source_set

  end function domain

  !===================================================================!
  ! Returns the set of the targets, by identity; a correspondence made
  ! from counts alone has none, and stops the program
  !===================================================================!

  function codomain(this) result(set)

    class(many_to_one), intent(in) :: this
    type(graph)                    :: set

    if (.not. this % identified) error stop 'many_to_one: made from counts alone, it names no codomain'
    set = this % target_set

  end function codomain

  !===================================================================!
  ! Returns the number of sources
  !===================================================================!

  pure integer function many_to_one_num_sources(this) result(num_sources)

    class(many_to_one), intent(in) :: this

    num_sources = 0
    if (allocated(this % image_of)) num_sources = size(this % image_of)

  end function many_to_one_num_sources

  !===================================================================!
  ! Returns the number of targets
  !===================================================================!

  pure integer function many_to_one_num_targets(this) result(num_targets)

    class(many_to_one), intent(in) :: this

    num_targets = 0
    if (allocated(this % preimage_start)) num_targets = size(this % preimage_start) - 1

  end function many_to_one_num_targets

  !===================================================================!
  ! Returns the image of a source: its one target
  !===================================================================!

  pure integer function image(this, source)

    class(many_to_one), intent(in) :: this
    integer           , intent(in) :: source

    image = this % image_of(source)

  end function image

  !===================================================================!
  ! Returns the preimage of a target: the sources that map onto it
  !===================================================================!

  pure function many_to_one_preimage(this, member) result(members)

    class(many_to_one), intent(in) :: this
    integer           , intent(in) :: member
    integer, allocatable           :: members(:)

    members = this % source_at(this % preimage_start(member) : this % preimage_start(member + 1) - 1)

  end function many_to_one_preimage

  !===================================================================!
  ! Returns the multiplicity of a target, the size of its preimage: one
  ! for every target in the serial case
  !===================================================================!

  pure integer function many_to_one_multiplicity(this, member) result(multiplicity)

    class(many_to_one), intent(in) :: this
    integer           , intent(in) :: member

    multiplicity = this % preimage_start(member + 1) - this % preimage_start(member)

  end function many_to_one_multiplicity

end module relation_correspondence
