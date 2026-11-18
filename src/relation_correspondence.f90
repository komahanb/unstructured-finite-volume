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
! What every kind has in common is its pairs: their count, and the
! source and the target of each, read once as two arrays. A transfer
! that reads only these reads every kind alike, so that any kind may be
! passed where a correspondence is expected. Each kind stores its pairs
! with the least storage it can: a permutation, an image of every source, the
! converse of that, or the two arrays.
!
! The converse reverses every pair: many_to_one and one_to_many are
! each other's converse; one_to_one and many_to_many are self-converse,
! the converse of a one_to_one its inverse.
!
!         targets         1             2           3
!                       / | \           |          / \
!         sources      1  2  3          4         5   6
!
!         many_to_one: image = [1, 1, 1, 2, 3, 3], preimage(1) = [1, 2, 3]
!
! The two sets are named whole, each a finite set, its identity and its
! number of members: domain() is the set of the sources and codomain()
! the set of the targets. A many_to_one made from counts alone, between
! sets that have no identity of their own, names neither.
!
! What is here: the pairs, stored once and read from either side. What
! is not: values. The proportions on the pairs, and the data moved in
! accordance with the correspondence, are fields; the transfer reads
! them.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module relation_correspondence

  use map_set, only : finite_set

  implicit none

  private

  public :: correspondence
  public :: one_to_one, many_to_one, one_to_many, many_to_many

  !-------------------------------------------------------------------!
  ! Type that models the correspondence: its pairs, read by every kind,
  ! and its two sets
  !-------------------------------------------------------------------!

  type, abstract :: correspondence

     ! The two sets, where they are named, and their counts
     type(finite_set), private :: source_set
     type(finite_set), private :: target_set
     logical         , private :: identified = .false.
     integer         , private :: sources    = 0
     integer         , private :: targets    = 0

   contains

     ! The pairs, as every kind states them
     procedure(count_interface)   , deferred :: count
     procedure(members_interface) , deferred :: pair_sources
     procedure(members_interface) , deferred :: pair_targets
     procedure(converse_interface), deferred :: converse

     ! The two sets, and the partners of a target, read from the pairs
     procedure :: num_sources
     procedure :: num_targets
     procedure :: domain
     procedure :: codomain
     procedure :: has_sets
     procedure :: preimage
     procedure :: multiplicity

  end type correspondence

  abstract interface

     ! the number of pairs
     pure integer function count_interface(this)
       import :: correspondence
       class(correspondence), intent(in) :: this
     end function count_interface

     ! one member a pair, in the order of the pairs
     pure function members_interface(this) result(members)
       import :: correspondence
       class(correspondence), intent(in) :: this
       integer, allocatable              :: members(:)
     end function members_interface

     ! the same pairs, read the other way
     function converse_interface(this) result(dual)
       import :: correspondence
       class(correspondence), intent(in)  :: this
       class(correspondence), allocatable :: dual
     end function converse_interface

  end interface

  !-------------------------------------------------------------------!
  ! Type that models the one-to-one correspondence: a permutation, each
  ! source its one target and each target its one source
  !-------------------------------------------------------------------!

  type, extends(correspondence) :: one_to_one
     integer, allocatable, private :: target_of(:)
   contains
     procedure :: count        => one_to_one_count
     procedure :: pair_sources => one_to_one_pair_sources
     procedure :: pair_targets => one_to_one_pair_targets
     procedure :: converse     => one_to_one_converse
  end type one_to_one

  !-------------------------------------------------------------------!
  ! Type that models the many-to-one correspondence: the image of every
  ! source, and the preimage of every target, the same pairs read from
  ! either side; each source is its own pair
  !-------------------------------------------------------------------!

  type, extends(correspondence) :: many_to_one

     ! The image of each source
     integer, allocatable, private :: image_of(:)

     ! The preimage of target t is
     ! source_at(preimage_start(t) : preimage_start(t + 1) - 1)
     integer, allocatable, private :: preimage_start(:)
     integer, allocatable, private :: source_at(:)

   contains

     procedure :: count        => many_to_one_count
     procedure :: pair_sources => many_to_one_pair_sources
     procedure :: pair_targets => many_to_one_pair_targets
     procedure :: converse     => many_to_one_converse
     procedure :: image
     procedure :: preimage     => many_to_one_preimage
     procedure :: multiplicity => many_to_one_multiplicity

  end type many_to_one

  !-------------------------------------------------------------------!
  ! Type that models the one-to-many correspondence: the converse of a
  ! many-to-one, each target its one source, stated by that many-to-one
  ! read the other way
  !-------------------------------------------------------------------!

  type, extends(correspondence) :: one_to_many
     type(many_to_one), private :: reversed
   contains
     procedure :: count        => one_to_many_count
     procedure :: pair_sources => one_to_many_pair_sources
     procedure :: pair_targets => one_to_many_pair_targets
     procedure :: converse     => one_to_many_converse
  end type one_to_many

  !-------------------------------------------------------------------!
  ! Type that models the many-to-many correspondence: its pairs, the
  ! source and the target of each
  !-------------------------------------------------------------------!

  type, extends(correspondence) :: many_to_many
     integer, allocatable, private :: source_of(:)
     integer, allocatable, private :: target_of(:)
   contains
     procedure :: count        => many_to_many_count
     procedure :: pair_sources => many_to_many_pair_sources
     procedure :: pair_targets => many_to_many_pair_targets
     procedure :: converse     => many_to_many_converse
  end type many_to_many

  interface one_to_one
     module procedure create_one_to_one
     module procedure create_one_to_one_counted
  end interface one_to_one

  interface many_to_one
     module procedure create
     module procedure create_between
  end interface many_to_one

  interface one_to_many
     module procedure create_one_to_many
  end interface one_to_many

  interface many_to_many
     module procedure create_many_to_many
  end interface many_to_many

contains

  !===================================================================!
  ! Names the two sets of a correspondence and their counts
  !===================================================================!

  subroutine name_sets(this, from, to)

    class(correspondence), intent(inout) :: this
    type(finite_set)     , intent(in)    :: from
    type(finite_set)     , intent(in)    :: to

    this % source_set = from
    this % target_set = to
    this % sources    = from % num_members()
    this % targets    = to % num_members()
    this % identified = .true.

  end subroutine name_sets

  !===================================================================!
  ! Returns the number of sources
  !===================================================================!

  pure integer function num_sources(this)

    class(correspondence), intent(in) :: this

    num_sources = this % sources

  end function num_sources

  !===================================================================!
  ! Returns the number of targets
  !===================================================================!

  pure integer function num_targets(this)

    class(correspondence), intent(in) :: this

    num_targets = this % targets

  end function num_targets

  !===================================================================!
  ! Returns whether the two sets are named
  !===================================================================!

  pure logical function has_sets(this)

    class(correspondence), intent(in) :: this

    has_sets = this % identified

  end function has_sets

  !===================================================================!
  ! Returns the set of the sources; a correspondence made from counts
  ! alone has none, and stops the program
  !===================================================================!

  function domain(this) result(set)

    class(correspondence), intent(in) :: this
    type(finite_set)                  :: set

    if (.not. this % identified) error stop 'correspondence: made from counts alone, it names no domain'
    set = this % source_set

  end function domain

  !===================================================================!
  ! Returns the set of the targets; a correspondence made from counts
  ! alone has none, and stops the program
  !===================================================================!

  function codomain(this) result(set)

    class(correspondence), intent(in) :: this
    type(finite_set)                  :: set

    if (.not. this % identified) error stop 'correspondence: made from counts alone, it names no codomain'
    set = this % target_set

  end function codomain

  !===================================================================!
  ! Returns the preimage of a target: the sources of its pairs
  !===================================================================!

  pure function preimage(this, member) result(members)

    class(correspondence), intent(in) :: this
    integer              , intent(in) :: member
    integer, allocatable              :: members(:)

    members = pack(this % pair_sources(), this % pair_targets() == member)

  end function preimage

  !===================================================================!
  ! Returns the multiplicity of a target, the number of its pairs
  !===================================================================!

  pure integer function multiplicity(this, member)

    class(correspondence), intent(in) :: this
    integer              , intent(in) :: member

    multiplicity = size(this % preimage(member))

  end function multiplicity

  !===================================================================!
  ! Creates the one-to-one correspondence of a permutation: of(s) is
  ! the target of source s, every target the image of exactly one
  ! source, from one finite set to another of the same count
  !===================================================================!

  type(one_to_one) function create_one_to_one(of, from, to) result(this)

    integer         , intent(in) :: of(:)
    type(finite_set), intent(in) :: from
    type(finite_set), intent(in) :: to

    integer, allocatable :: times(:)
    integer              :: s

    ! A permutation: as many targets as sources, each reached once
    if (size(of) /= from % num_members() .or. from % num_members() /= to % num_members()) then
       error stop 'one_to_one: the sources and the targets are not of one count'
    end if
    allocate(times(to % num_members()), source=0)
    do s = 1, size(of)
       if (of(s) < 1 .or. of(s) > to % num_members()) error stop 'one_to_one: a source has no target'
       times(of(s)) = times(of(s)) + 1
    end do
    if (any(times /= 1)) error stop 'one_to_one: a target is not the image of exactly one source'

    this % target_of = of
    call name_sets(this, from, to)

  end function create_one_to_one

  !===================================================================!
  ! Creates the one-to-one correspondence of a permutation between two
  ! sets that have no identity of their own, from their counts
  !===================================================================!

  pure type(one_to_one) function create_one_to_one_counted(of, from, to) result(this)

    integer, intent(in) :: of(:)
    integer, intent(in) :: from
    integer, intent(in) :: to

    integer, allocatable :: times(:)
    integer              :: s

    ! A permutation: as many targets as sources, each reached once
    if (size(of) /= from .or. from /= to) error stop 'one_to_one: the sources and the targets are not of one count'
    allocate(times(to), source=0)
    do s = 1, size(of)
       if (of(s) < 1 .or. of(s) > to) error stop 'one_to_one: a source has no target'
       times(of(s)) = times(of(s)) + 1
    end do
    if (any(times /= 1)) error stop 'one_to_one: a target is not the image of exactly one source'

    this % target_of = of
    this % sources   = from
    this % targets   = to

  end function create_one_to_one_counted

  !===================================================================!
  ! Returns the number of pairs of a one-to-one, one a source
  !===================================================================!

  pure integer function one_to_one_count(this) result(pairs)

    class(one_to_one), intent(in) :: this

    pairs = this % sources

  end function one_to_one_count

  !===================================================================!
  ! Returns the source of every pair of a one-to-one, the sources in
  ! order
  !===================================================================!

  pure function one_to_one_pair_sources(this) result(members)

    class(one_to_one), intent(in) :: this
    integer, allocatable          :: members(:)

    integer :: s

    members = [(s, s = 1, this % sources)]

  end function one_to_one_pair_sources

  !===================================================================!
  ! Returns the target of every pair of a one-to-one
  !===================================================================!

  pure function one_to_one_pair_targets(this) result(members)

    class(one_to_one), intent(in) :: this
    integer, allocatable          :: members(:)

    members = this % target_of

  end function one_to_one_pair_targets

  !===================================================================!
  ! Returns the converse of a one-to-one: its inverse
  !===================================================================!

  function one_to_one_converse(this) result(dual)

    class(one_to_one), intent(in)      :: this
    class(correspondence), allocatable :: dual

    integer :: s

    ! The inverse permutation, from the targets to the sources
    allocate(one_to_one :: dual)
    select type (dual)
    type is (one_to_one)
       allocate(dual % target_of(this % sources))
       do s = 1, this % sources
          dual % target_of(this % target_of(s)) = s
       end do
       dual % source_set = this % target_set
       dual % target_set = this % source_set
       dual % sources    = this % targets
       dual % targets    = this % sources
       dual % identified = this % identified
    end select

  end function one_to_one_converse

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
    this % sources  = from
    this % targets  = to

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
  ! finite sets: of(s) is the image of source s, from the set of the
  ! sources, to the set of the targets
  !===================================================================!

  type(many_to_one) function create_between(of, from, to) result(this)

    integer         , intent(in) :: of(:)
    type(finite_set), intent(in) :: from
    type(finite_set), intent(in) :: to

    ! The pairs, as from the counts of the two sets
    this = create(of, from % num_members(), to % num_members())

    ! The sets they relate
    call name_sets(this, from, to)

  end function create_between

  !===================================================================!
  ! Returns the number of pairs of a many-to-one, one a source
  !===================================================================!

  pure integer function many_to_one_count(this) result(pairs)

    class(many_to_one), intent(in) :: this

    pairs = this % sources

  end function many_to_one_count

  !===================================================================!
  ! Returns the source of every pair of a many-to-one, the sources in
  ! order
  !===================================================================!

  pure function many_to_one_pair_sources(this) result(members)

    class(many_to_one), intent(in) :: this
    integer, allocatable           :: members(:)

    integer :: s

    members = [(s, s = 1, this % sources)]

  end function many_to_one_pair_sources

  !===================================================================!
  ! Returns the target of every pair of a many-to-one, the image of
  ! every source
  !===================================================================!

  pure function many_to_one_pair_targets(this) result(members)

    class(many_to_one), intent(in) :: this
    integer, allocatable           :: members(:)

    members = this % image_of

  end function many_to_one_pair_targets

  !===================================================================!
  ! Returns the converse of a many-to-one: the one-to-many that reads
  ! it the other way
  !===================================================================!

  function many_to_one_converse(this) result(dual)

    class(many_to_one), intent(in)     :: this
    class(correspondence), allocatable :: dual

    allocate(one_to_many :: dual)
    select type (dual)
    type is (one_to_many)
       dual % reversed   = this
       dual % source_set = this % target_set
       dual % target_set = this % source_set
       dual % sources    = this % targets
       dual % targets    = this % sources
       dual % identified = this % identified
    end select

  end function many_to_one_converse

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

  !===================================================================!
  ! Creates the one-to-many correspondence in which of(t) is the one
  ! source of target t, from the set of the sources, to the set of the
  ! targets: the converse of the many-to-one of the same map
  !===================================================================!

  type(one_to_many) function create_one_to_many(of, from, to) result(this)

    integer         , intent(in) :: of(:)
    type(finite_set), intent(in) :: from
    type(finite_set), intent(in) :: to

    this % reversed = create_between(of, to, from)
    call name_sets(this, from, to)

  end function create_one_to_many

  !===================================================================!
  ! Returns the number of pairs of a one-to-many, one a target
  !===================================================================!

  pure integer function one_to_many_count(this) result(pairs)

    class(one_to_many), intent(in) :: this

    pairs = this % reversed % count()

  end function one_to_many_count

  !===================================================================!
  ! Returns the source of every pair of a one-to-many: the many-to-one's
  ! targets
  !===================================================================!

  pure function one_to_many_pair_sources(this) result(members)

    class(one_to_many), intent(in) :: this
    integer, allocatable           :: members(:)

    members = this % reversed % pair_targets()

  end function one_to_many_pair_sources

  !===================================================================!
  ! Returns the target of every pair of a one-to-many: the many-to-one's
  ! sources
  !===================================================================!

  pure function one_to_many_pair_targets(this) result(members)

    class(one_to_many), intent(in) :: this
    integer, allocatable           :: members(:)

    members = this % reversed % pair_sources()

  end function one_to_many_pair_targets

  !===================================================================!
  ! Returns the converse of a one-to-many: the many-to-one it reads
  !===================================================================!

  function one_to_many_converse(this) result(dual)

    class(one_to_many), intent(in)     :: this
    class(correspondence), allocatable :: dual

    allocate(dual, source=this % reversed)

  end function one_to_many_converse

  !===================================================================!
  ! Creates the many-to-many correspondence of its pairs: of(1, p) is
  ! the source and of(2, p) the target of pair p, from one finite set
  ! to another
  !===================================================================!

  type(many_to_many) function create_many_to_many(of, from, to) result(this)

    integer         , intent(in) :: of(:, :)
    type(finite_set), intent(in) :: from
    type(finite_set), intent(in) :: to

    ! Every pair joins a source to a target
    if (size(of, 1) /= 2) error stop 'many_to_many: each pair is a source and a target'
    if (size(of, 2) > 0) then
       if (any(of(1, :) < 1) .or. any(of(1, :) > from % num_members())) &
            & error stop 'many_to_many: a pair has no source among the sources'
       if (any(of(2, :) < 1) .or. any(of(2, :) > to % num_members())) &
            & error stop 'many_to_many: a pair has no target among the targets'
    end if

    this % source_of = of(1, :)
    this % target_of = of(2, :)
    call name_sets(this, from, to)

  end function create_many_to_many

  !===================================================================!
  ! Returns the number of pairs of a many-to-many
  !===================================================================!

  pure integer function many_to_many_count(this) result(pairs)

    class(many_to_many), intent(in) :: this

    pairs = 0
    if (allocated(this % source_of)) pairs = size(this % source_of)

  end function many_to_many_count

  !===================================================================!
  ! Returns the source of every pair of a many-to-many
  !===================================================================!

  pure function many_to_many_pair_sources(this) result(members)

    class(many_to_many), intent(in) :: this
    integer, allocatable            :: members(:)

    members = this % source_of

  end function many_to_many_pair_sources

  !===================================================================!
  ! Returns the target of every pair of a many-to-many
  !===================================================================!

  pure function many_to_many_pair_targets(this) result(members)

    class(many_to_many), intent(in) :: this
    integer, allocatable            :: members(:)

    members = this % target_of

  end function many_to_many_pair_targets

  !===================================================================!
  ! Returns the converse of a many-to-many: the same pairs, each source
  ! and target exchanged
  !===================================================================!

  function many_to_many_converse(this) result(dual)

    class(many_to_many), intent(in)    :: this
    class(correspondence), allocatable :: dual

    allocate(many_to_many :: dual)
    select type (dual)
    type is (many_to_many)
       dual % source_of  = this % target_of
       dual % target_of  = this % source_of
       dual % source_set = this % target_set
       dual % target_set = this % source_set
       dual % sources    = this % targets
       dual % targets    = this % sources
       dual % identified = this % identified
    end select

  end function many_to_many_converse

end module relation_correspondence
