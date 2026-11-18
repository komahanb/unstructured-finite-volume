!=====================================================================!
! Module that states the transfer along a correspondence, read as the
! user's two sentences:
!
!      disassemble the whole into parts, in accordance with the
!      specified connectivity and proportions
!
!      assemble the parts into the whole, in accordance with the
!      specified connectivity and proportions
!
!      call disassemble % apply(whole, into=parts, connectivity=ownership, proportions=p)
!      call assemble    % apply(parts, into=whole, connectivity=ownership, proportions=p)
!
! apply takes a field, which states its additivity, and so chooses the
! map; the maps are also named, each a delegate of the one movement of
! a field, so that there is one implementation:
!
!      disassembly   copy, intensive        split, extensive
!      assembly      mean, intensive        sum, extensive
!
! Copy and sum are each other's transpose, split and mean too; copy is
! undone by mean and split by sum. A field is read once, its values
! moved in arrays, and written back once; real values are moved, and a
! field of another kind is refused until its kernel is stated.
!
! The connectivity is a correspondence of any kind, one-to-one,
! many-to-one, one-to-many or many-to-many, from the parts to the
! whole; it is the pattern of the transfer, its pairs. The proportions,
! one a pair, are the measure of the parallel axis: how much of each
! whole a copy on an image counts, all one in a serial run. The values
! of an operator, a stencil's or a balance's, are not proportions: they
! are a field on the pairs of a correspondence of their own, the
! operator applied as a disassembly onto its pairs, their product with
! that field, and an assembly onto its rows. The direction belongs to the transfer, never to the
! connectivity, so that it is stated in one place only.
!
!      disassembly   each part its whole's value, copied, or split by
!                    its proportion
!      assembly      each whole its parts' values, by the weighted mean,
!                    or by the sum
!
! The field states its additivity, and the weights follow from it and
! the proportions (transform_structure). The proportions of all the
! copies of a whole, on every processing image, sum to one, so that the
! assembly is the sum over the images of each image's weighted sum, for
! every connectivity: a part on one image, a halo copy of
! proportion zero, a value repeated on every image of proportion one
! over their number. On more than one image the proportions are
! therefore required.
!
! The converse of a disassembly is an assembly, and the converse of
! that is the disassembly again: on an intensive field the assembly
! inverts the disassembly; on an extensive field it is its transpose.
!
! The whole is spread in two ways. A whole on every image (a
! set named without owners) is assembled by one sum over the images;
! it serves a set of few members, a norm or a total, a sum onto one
! member. A whole spread in shares (a set named with each member's whole
! member and owner) ends each image's connectivity at its own members,
! owned and copied, and its traffic passes between neighbours alone:
! the copies' partial values to their owners, and the owners' values
! back to the copies. So that the matrix-vector product and the norm,
! all that linear algebra needs, are one transfer each, and no image
! stores or sums anything the size of the whole.
!
!      assembly onto a share      the parts' values on each image,
!                                 the copies' to their owners, summed,
!                                 and the owners' back to the copies
!      disassembly from a share   the owners' values to the copies,
!                                 then each part its whole's value
!
! The traffic of a share is formed by its first transfer, by every
! image at once, and serves every later one: the neighbours, the
! entries each one sends and receives, where they sit in each
! neighbour's box. A transfer on a share is a collective of the images
! that hold it, every one of them calling it with the same share.
!
! A transfer runs in two halves, start and finish, so that the work
! that reads no neighbour proceeds between them; apply is the two. One
! transfer is between its start and its finish at a time on a share,
! and into, allocated on the destination, receives the values in place.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module transform_correspondence

  use util_precision         , only : dp
  use iso_fortran_env        , only : atomic_int_kind, int64
  use graph_fractal          , only : graph
  use field_calculus         , only : field, ADDITIVITY_INTENSIVE, ADDITIVITY_EXTENSIVE, FIELD_REAL
  use field_stored           , only : stored_field
  use relation_correspondence, only : correspondence
  use map_set                , only : finite_set
  use map_set_representation , only : listed_set_representation
  use transform_structure    , only : decompose_values, assemble_values

  implicit none

  private

  public :: correspondence_transfer, disassembly, assembly

  !-------------------------------------------------------------------!
  ! Type that models the transfer along a correspondence: one act,
  ! apply, on a field, in two halves, start and finish, and its
  ! converse, the same transfer read the other way
  !-------------------------------------------------------------------!

  type, abstract :: correspondence_transfer
   contains
     procedure                                       :: apply
     procedure                                       :: start
     procedure                                       :: finish
     procedure(converse_interface)       , deferred :: converse
     procedure, private                              :: moved
     procedure(values_interface)         , deferred, private :: values_started
     procedure(values_interface)         , deferred, private :: values_finished
     procedure(destination_interface)    , deferred, private :: destination
  end type correspondence_transfer

  abstract interface

     ! the same transfer, read the other way
     function converse_interface(this) result(dual)
       import :: correspondence_transfer
       class(correspondence_transfer), intent(in)  :: this
       class(correspondence_transfer), allocatable :: dual
     end function converse_interface

     ! a half of the transfer on values: the source's values, and the
     ! destination's values, written by the half that computes them
     subroutine values_interface(this, source, into, connectivity, additivity, width, proportions)
       import :: correspondence_transfer, correspondence, dp
       class(correspondence_transfer), intent(in)           :: this
       real(dp)                      , intent(inout)        :: source(:)
       real(dp), allocatable         , intent(inout)        :: into(:)
       class(correspondence)         , intent(in)           :: connectivity
       integer                       , intent(in)           :: additivity, width
       real(dp)                      , intent(in), optional :: proportions(:)
     end subroutine values_interface

     ! the set the transfer writes on: the parts' or the whole's
     function destination_interface(this, connectivity) result(set)
       import :: correspondence_transfer, correspondence, finite_set
       class(correspondence_transfer), intent(in) :: this
       class(correspondence)         , intent(in) :: connectivity
       type(finite_set)                           :: set
     end function destination_interface

  end interface

  !-------------------------------------------------------------------!
  ! Type that models the disassembly: the whole into its parts, a copy
  ! of an intensive field and a split of an extensive one
  !-------------------------------------------------------------------!

  type, extends(correspondence_transfer) :: disassembly
   contains
     procedure          :: converse        => disassembly_converse
     procedure          :: copy
     procedure          :: split
     procedure, private :: values_started  => disassembly_started
     procedure, private :: values_finished => disassembly_finished
     procedure, private :: destination     => disassembly_destination
  end type disassembly

  !-------------------------------------------------------------------!
  ! Type that models the assembly: the parts into their whole, the
  ! weighted mean of an intensive field and the sum of an extensive
  ! one, and then the sum over the images
  !-------------------------------------------------------------------!

  type, extends(correspondence_transfer) :: assembly
   contains
     procedure          :: converse        => assembly_converse
     procedure          :: mean
     procedure          :: sum             => assembly_sum
     procedure, private :: values_started  => assembly_started
     procedure, private :: values_finished => assembly_finished
     procedure, private :: destination     => assembly_destination
  end type assembly

  !-------------------------------------------------------------------!
  ! Type that models the traffic of a share: its neighbours, ascending;
  ! the entries this image owns of which neighbour k has copies, at
  ! owned_first(k):owned_first(k + 1) - 1 of owned_at, and the entries
  ! it has as copies of neighbour k's, at copy_first(k):... of
  ! copy_at, in the order this image named them to their owner; where
  ! neighbour k's segments for this image begin in its box; this
  ! share's region of the box, two buffers of length entries from base,
  ! the buffer alternated by every round
  !-------------------------------------------------------------------!

  type :: traffic
     type(graph)          :: set
     integer              :: members = 0, width = 1
     integer(int64)       :: signature = 0
     integer, allocatable :: neighbours(:)
     integer, allocatable :: owned_at(:), owned_first(:), copy_at(:), copy_first(:)
     integer, allocatable :: remote_owned_first(:), remote_copy_first(:)
     integer              :: base = 0, length = 0, round = 0
  end type traffic

  ! The traffic of every share transferred on this image
  type(traffic), allocatable, save :: plans(:)

  ! The box: every share's region, two buffers each, written by its
  ! owner image and read by its neighbours. Its length is the same on
  ! every image, every share's region at the same base.
  real(dp), allocatable :: box(:)[:]
  integer, save         :: box_length = 0

  ! The requests a share's first transfer passes to the owners of its
  ! copies: where each image's begin, reserved atomically, and the
  ! requests, the requesting image, the count and the whole members
  integer(atomic_int_kind), save :: incoming[*]
  integer, allocatable           :: requests(:)[:]

contains

  !===================================================================!
  ! Applies the transfer to a field, the map chosen by its additivity:
  ! its start and its finish
  !===================================================================!

  subroutine apply(this, source, into, connectivity, proportions)

    class(correspondence_transfer), intent(in)           :: this
    class(field)                  , intent(in)           :: source
    class(field), allocatable     , intent(inout)        :: into
    class(correspondence)         , intent(in)           :: connectivity
    class(field)                  , intent(in), optional :: proportions

    call this % moved(source, into, connectivity, source % additivity(), .true., .true., proportions)

  end subroutine apply

  !===================================================================!
  ! Starts the transfer of a field: what reads no neighbour, and the
  ! values the neighbours read, posted
  !===================================================================!

  subroutine start(this, source, into, connectivity, proportions)

    class(correspondence_transfer), intent(in)           :: this
    class(field)                  , intent(in)           :: source
    class(field), allocatable     , intent(inout)        :: into
    class(correspondence)         , intent(in)           :: connectivity
    class(field)                  , intent(in), optional :: proportions

    call this % moved(source, into, connectivity, source % additivity(), .true., .false., proportions)

  end subroutine start

  !===================================================================!
  ! Finishes the transfer of a field started with the same arguments:
  ! the neighbours' values read, and the rest computed
  !===================================================================!

  subroutine finish(this, source, into, connectivity, proportions)

    class(correspondence_transfer), intent(in)           :: this
    class(field)                  , intent(in)           :: source
    class(field), allocatable     , intent(inout)        :: into
    class(correspondence)         , intent(in)           :: connectivity
    class(field)                  , intent(in), optional :: proportions

    call this % moved(source, into, connectivity, source % additivity(), .false., .true., proportions)

  end subroutine finish

  !===================================================================!
  ! Moves a field by the map of the additivity given, its start, its
  ! finish or both: its values read once, moved in arrays, and written
  ! into a field on the destination, named and measured as the source,
  ! in place when into is already a field of its entries
  !===================================================================!

  subroutine moved(this, source, into, connectivity, additivity, starts, finishes, proportions)

    class(correspondence_transfer), intent(in)           :: this
    class(field)                  , intent(in)           :: source
    class(field), allocatable     , intent(inout)        :: into
    class(correspondence)         , intent(in)           :: connectivity
    integer                       , intent(in)           :: additivity
    logical                       , intent(in)           :: starts, finishes
    class(field)                  , intent(in), optional :: proportions

    type(stored_field)    :: out
    type(finite_set)      :: set
    real(dp), allocatable :: values(:), result_values(:), weights(:)
    integer               :: width

    ! Real values are moved; another kind waits for its kernel
    if (source % value_kind() /= FIELD_REAL) then
       error stop 'correspondence_transfer: only a field of real values is moved'
    end if
    select type (source)
    class is (stored_field)
    class default
       error stop 'correspondence_transfer: the field is not a stored_field'
    end select

    ! The destination's field: the one given when it is the source's
    ! field on the destination, of its entries, name and additivity
    set   = this % destination(connectivity)
    width = source % num_components()
    if (allocated(into)) then
       if (into % num_entries() /= set % num_members() .or. into % num_components() /= width .or. &
            & into % additivity() /= source % additivity() .or. into % name() /= source % name()) deallocate(into)
    end if
    if (.not. allocated(into)) then
       out = stored_field(source % name(), set % identity(), set % num_members(), &
            & num_components=width, unit_name=source % units(), additivity=source % additivity())
       allocate(into, source=out)
    end if

    ! Read once, moved in arrays
    call source % real_vector(values)
    call into % real_vector(result_values)
    if (present(proportions)) call proportions % real_vector(weights)
    if (starts) then
       if (present(proportions)) then
          call this % values_started(values, result_values, connectivity, additivity, width, weights)
       else
          call this % values_started(values, result_values, connectivity, additivity, width)
       end if
    end if
    if (finishes) then
       if (present(proportions)) then
          call this % values_finished(values, result_values, connectivity, additivity, width, weights)
       else
          call this % values_finished(values, result_values, connectivity, additivity, width)
       end if
    end if

    ! Written back once
    select type (into)
    class is (stored_field)
       call into % set_real_vector(result_values)
    class default
       error stop 'correspondence_transfer: the destination is not a stored_field'
    end select

  end subroutine moved

  !===================================================================!
  ! Starts a disassembly: of a share, the owners' values posted to the
  ! copies; of a whole on every image, the whole of it
  !===================================================================!

  subroutine disassembly_started(this, source, into, connectivity, additivity, width, proportions)

    class(disassembly)    , intent(in)           :: this
    real(dp)              , intent(inout)        :: source(:)
    real(dp), allocatable , intent(inout)        :: into(:)
    class(correspondence) , intent(in)           :: connectivity
    integer               , intent(in)           :: additivity, width
    real(dp)              , intent(in), optional :: proportions(:)

    type(finite_set) :: whole
    integer          :: at

    associate (u1 => this); end associate
    if (size(source) /= connectivity % num_targets() * width) then
       error stop 'disassembly: the field is not on the whole of the connectivity'
    end if
    whole = connectivity % codomain()
    if (whole % is_shared() .and. num_images() > 1) then
       at = plan_of(whole, width)
       call posted(plans(at), source, owned=.true.)
       return
    end if
    if (present(proportions)) then
       call decompose_values(connectivity, additivity, width, source, into, proportions)
    else
       call decompose_values(connectivity, additivity, width, source, into)
    end if

  end subroutine disassembly_started

  !===================================================================!
  ! Finishes a disassembly: of a share, the copies' values read from
  ! their owners, and each part its whole's value, copied for an
  ! intensive value and split by its proportion for an extensive one
  !===================================================================!

  subroutine disassembly_finished(this, source, into, connectivity, additivity, width, proportions)

    class(disassembly)    , intent(in)           :: this
    real(dp)              , intent(inout)        :: source(:)
    real(dp), allocatable , intent(inout)        :: into(:)
    class(correspondence) , intent(in)           :: connectivity
    integer               , intent(in)           :: additivity, width
    real(dp)              , intent(in), optional :: proportions(:)

    type(finite_set) :: whole
    integer          :: at

    associate (u1 => this); end associate
    whole = connectivity % codomain()
    if (.not. (whole % is_shared() .and. num_images() > 1)) return
    at = plan_of(whole, width)
    call taken(plans(at), source, owned=.true., adds=.false.)
    if (present(proportions)) then
       call decompose_values(connectivity, additivity, width, source, into, proportions)
    else
       call decompose_values(connectivity, additivity, width, source, into)
    end if

  end subroutine disassembly_finished

  !===================================================================!
  ! Copies a field on the whole into its parts, as intensive
  !===================================================================!

  subroutine copy(this, source, into, connectivity, proportions)

    class(disassembly)       , intent(in)           :: this
    class(field)             , intent(in)           :: source
    class(field), allocatable, intent(inout)        :: into
    class(correspondence)    , intent(in)           :: connectivity
    class(field)             , intent(in), optional :: proportions

    call this % moved(source, into, connectivity, ADDITIVITY_INTENSIVE, .true., .true., proportions)

  end subroutine copy

  !===================================================================!
  ! Splits a field on the whole among its parts, as extensive
  !===================================================================!

  subroutine split(this, source, into, connectivity, proportions)

    class(disassembly)       , intent(in)           :: this
    class(field)             , intent(in)           :: source
    class(field), allocatable, intent(inout)        :: into
    class(correspondence)    , intent(in)           :: connectivity
    class(field)             , intent(in), optional :: proportions

    call this % moved(source, into, connectivity, ADDITIVITY_EXTENSIVE, .true., .true., proportions)

  end subroutine split

  !===================================================================!
  ! Returns the set a disassembly writes on: the parts'
  !===================================================================!

  function disassembly_destination(this, connectivity) result(set)

    class(disassembly)   , intent(in) :: this
    class(correspondence), intent(in) :: connectivity
    type(finite_set)                  :: set

    associate (u1 => this); end associate
    set = connectivity % domain()

  end function disassembly_destination

  !===================================================================!
  ! Returns the converse of a disassembly: an assembly
  !===================================================================!

  function disassembly_converse(this) result(dual)

    class(disassembly), intent(in)              :: this
    class(correspondence_transfer), allocatable :: dual

    associate (u1 => this); end associate
    allocate(assembly :: dual)

  end function disassembly_converse

  !===================================================================!
  ! Starts an assembly: on each image the weighted mean of an
  ! intensive value, the sum of an extensive one, each whole's parts'
  ! values on this image; of a share, the copies' partial values posted
  ! to their owners. A whole with no part is zero.
  !===================================================================!

  subroutine assembly_started(this, source, into, connectivity, additivity, width, proportions)

    class(assembly)       , intent(in)           :: this
    real(dp)              , intent(inout)        :: source(:)
    real(dp), allocatable , intent(inout)        :: into(:)
    class(correspondence) , intent(in)           :: connectivity
    integer               , intent(in)           :: additivity, width
    real(dp)              , intent(in), optional :: proportions(:)

    type(finite_set) :: whole
    integer          :: at

    associate (u1 => this); end associate

    ! On several images the proportions must count every copy
    if (num_images() > 1 .and. .not. present(proportions)) then
       error stop 'assembly: on more than one image the proportions of the copies on every image are required'
    end if

    ! Each whole its parts' values on this image
    if (size(source) /= connectivity % num_sources() * width) then
       error stop 'assembly: the field is not on the parts of the connectivity'
    end if
    if (present(proportions)) then
       call assemble_values(connectivity, additivity, width, source, into, proportions)
    else
       call assemble_values(connectivity, additivity, width, source, into)
    end if

    ! Of a share, the copies' partial values to their owners
    whole = connectivity % codomain()
    if (whole % is_shared() .and. num_images() > 1) then
       at = plan_of(whole, width)
       call posted(plans(at), into, owned=.false.)
    end if

  end subroutine assembly_started

  !===================================================================!
  ! Finishes an assembly: of a share, each owner adds its copies'
  ! partial values and returns the sum to them; of a whole on every image,
  ! the sum over the images, the proportions of every copy summing to
  ! one
  !===================================================================!

  subroutine assembly_finished(this, source, into, connectivity, additivity, width, proportions)

    class(assembly)       , intent(in)           :: this
    real(dp)              , intent(inout)        :: source(:)
    real(dp), allocatable , intent(inout)        :: into(:)
    class(correspondence) , intent(in)           :: connectivity
    integer               , intent(in)           :: additivity, width
    real(dp)              , intent(in), optional :: proportions(:)

    type(finite_set) :: whole
    integer          :: at

    associate (u1 => this, u2 => source, u3 => additivity); end associate
    if (num_images() == 1) return
    if (.not. present(proportions)) return
    whole = connectivity % codomain()
    if (whole % is_shared()) then
       at = plan_of(whole, width)
       call taken(plans(at), into, owned=.false., adds=.true.)
       call posted(plans(at), into, owned=.true.)
       call taken(plans(at), into, owned=.true., adds=.false.)
    else
       call co_sum(into)
    end if

  end subroutine assembly_finished

  !===================================================================!
  ! Assembles a field on the parts into their whole by the weighted
  ! mean, as intensive
  !===================================================================!

  subroutine mean(this, source, into, connectivity, proportions)

    class(assembly)          , intent(in)           :: this
    class(field)             , intent(in)           :: source
    class(field), allocatable, intent(inout)        :: into
    class(correspondence)    , intent(in)           :: connectivity
    class(field)             , intent(in), optional :: proportions

    call this % moved(source, into, connectivity, ADDITIVITY_INTENSIVE, .true., .true., proportions)

  end subroutine mean

  !===================================================================!
  ! Assembles a field on the parts into their whole by the sum, as
  ! extensive
  !===================================================================!

  subroutine assembly_sum(this, source, into, connectivity, proportions)

    class(assembly)          , intent(in)           :: this
    class(field)             , intent(in)           :: source
    class(field), allocatable, intent(inout)        :: into
    class(correspondence)    , intent(in)           :: connectivity
    class(field)             , intent(in), optional :: proportions

    call this % moved(source, into, connectivity, ADDITIVITY_EXTENSIVE, .true., .true., proportions)

  end subroutine assembly_sum

  !===================================================================!
  ! Returns the set an assembly writes on: the whole's
  !===================================================================!

  function assembly_destination(this, connectivity) result(set)

    class(assembly)      , intent(in) :: this
    class(correspondence), intent(in) :: connectivity
    type(finite_set)                  :: set

    associate (u1 => this); end associate
    set = connectivity % codomain()

  end function assembly_destination

  !===================================================================!
  ! Returns the converse of an assembly: a disassembly
  !===================================================================!

  function assembly_converse(this) result(dual)

    class(assembly), intent(in)                 :: this
    class(correspondence_transfer), allocatable :: dual

    associate (u1 => this); end associate
    allocate(disassembly :: dual)

  end function assembly_converse

  !===================================================================!
  ! Posts a round of a share's traffic: the owned entries each
  ! neighbour has copies of (owned), or the copies to their owners,
  ! written into this image's region of the box, in the buffer of the
  ! next round
  !===================================================================!

  subroutine posted(plan, x, owned)

    type(traffic), intent(inout) :: plan
    real(dp)     , intent(in)    :: x(:)
    logical      , intent(in)    :: owned

    integer :: k, a, b, shift

    plan % round = plan % round + 1
    shift = plan % base + mod(plan % round, 2) * plan % length
    do k = 1, size(plan % neighbours)
       if (owned) then
          a = plan % owned_first(k)
          b = plan % owned_first(k + 1) - 1
          if (b >= a) box(shift + a:shift + b) = x(plan % owned_at(a:b))
       else
          a = plan % copy_first(k)
          b = plan % copy_first(k + 1) - 1
          if (b >= a) box(shift + a:shift + b) = x(plan % copy_at(a:b))
       end if
    end do

  end subroutine posted

  !===================================================================!
  ! Takes the round posted, owned naming what was posted: after one
  ! synchronisation with the neighbours, each neighbour's segment for
  ! this image read from its box, its owned entries into this image's
  ! copies (owned), or its copies into this image's owned entries,
  ! added (adds) or written
  !
  !      owner q            box of q: [ owned for p | ... ]
  !      copies on p        x(copy_at) <- box(...)[q]
  !===================================================================!

  subroutine taken(plan, x, owned, adds)

    type(traffic), intent(in)    :: plan
    real(dp)     , intent(inout) :: x(:)
    logical      , intent(in)    :: owned, adds

    real(dp), allocatable :: segment(:)
    integer               :: k, a, b, ra, shift

    if (size(plan % neighbours) == 0) return
    shift = plan % base + mod(plan % round, 2) * plan % length
    sync images(plan % neighbours)
    allocate(segment(max(size(plan % copy_at), size(plan % owned_at), 1)))
    do k = 1, size(plan % neighbours)

       ! The neighbour's owned entries, posted for this image, into its
       ! copies; or its copies into this image's owned entries
       if (owned) then
          a  = plan % copy_first(k)
          b  = plan % copy_first(k + 1) - 1
          if (b < a) cycle
          ra = shift + plan % remote_owned_first(k)
          call read_remote(box, ra, ra + b - a, plan % neighbours(k), segment)
          if (adds) then
             x(plan % copy_at(a:b)) = x(plan % copy_at(a:b)) + segment(1:b - a + 1)
          else
             x(plan % copy_at(a:b)) = segment(1:b - a + 1)
          end if
       else
          a  = plan % owned_first(k)
          b  = plan % owned_first(k + 1) - 1
          if (b < a) cycle
          ra = shift + plan % remote_copy_first(k)
          call read_remote(box, ra, ra + b - a, plan % neighbours(k), segment)
          if (adds) then
             x(plan % owned_at(a:b)) = x(plan % owned_at(a:b)) + segment(1:b - a + 1)
          else
             x(plan % owned_at(a:b)) = segment(1:b - a + 1)
          end if
       end if

    end do

  end subroutine taken

  !===================================================================!
  ! Returns the place of a share's traffic among the plans, formed by
  ! its first transfer, by every image at once
  !===================================================================!

  function plan_of(set, width) result(at)

    type(finite_set), intent(in) :: set
    integer         , intent(in) :: width
    integer                      :: at

    type(traffic), allocatable :: grown(:)
    integer(int64)             :: signature

    signature = sum(int(set % whole_members(), int64))
    if (allocated(plans)) then
       do at = 1, size(plans)
          if (plans(at) % width /= width .or. plans(at) % members /= set % num_members()) cycle
          if (plans(at) % signature /= signature) cycle
          if (plans(at) % set % same_as(set % identity())) return
       end do
       allocate(grown(size(plans) + 1))
       grown(1:size(plans)) = plans
       call move_alloc(grown, plans)
    else
       allocate(plans(1))
    end if
    at = size(plans)
    plans(at) = traffic_of(set, width)
    plans(at) % signature = signature

  end function plan_of

  !===================================================================!
  ! Forms the traffic of a share, by every image at once: each image
  ! names its copies to their owners, atomically reserving its place
  ! in each owner's requests; each owner finds there the images that
  ! hold copies of its members; the neighbours are the two together,
  ! and each publishes where its segments begin. Nothing is the length
  ! of the whole or of the images.
  !===================================================================!

  function traffic_of(set, width) result(plan)

    type(finite_set), intent(in) :: set
    integer         , intent(in) :: width
    type(traffic)                :: plan

    type(listed_set_representation) :: members
    integer , allocatable :: whole(:), owner(:), owners_of_copies(:), offset(:), named(:), requesters(:)
    integer , allocatable :: request_first(:), table(:)
    real(dp), allocatable :: published(:)
    integer               :: me, n, nn, q, k, j, i, c, pos, count_of, received, largest, length, position, w
    integer(atomic_int_kind) :: need

    me    = this_image()
    w     = width
    whole = set % whole_members()
    owner = set % owners(me)
    n     = size(whole)
    plan % set     = set % identity()
    plan % members = n
    plan % width   = w
    members = listed_set_representation(whole)
    if (members % num_members() /= n) error stop 'correspondence_transfer: a share names a whole member twice'

    ! The owners of this image's copies, each one's place reserved
    owners_of_copies = distinct_ascending(pack(owner, owner /= me))
    allocate(offset(size(owners_of_copies)))
    call atomic_define(incoming, 0_atomic_int_kind)
    sync all
    do k = 1, size(owners_of_copies)
       count_of = count(owner == owners_of_copies(k))
       offset(k) = int(reserved(incoming, owners_of_copies(k), count_of + 2))
    end do
    sync all
    call atomic_ref(need, incoming)
    received = int(need)
    largest  = max(received, 1)
    call co_max(largest)
    if (allocated(requests)) then
       if (size(requests) < largest) deallocate(requests)
    end if
    if (.not. allocated(requests)) allocate(requests(largest)[*])

    ! Each copy named to its owner, in this image's order
    do k = 1, size(owners_of_copies)
       named = pack(whole, owner == owners_of_copies(k))
       call put_remote(requests, offset(k) + 1, [me, size(named), named], owners_of_copies(k))
    end do
    sync all

    ! The images that hold copies of this image's members, ascending,
    ! and where each one's request begins
    allocate(requesters(0), request_first(0))
    pos = 1
    do while (pos <= received)
       requesters    = [requesters, requests(pos)]
       request_first = [request_first, pos]
       pos = pos + requests(pos + 1) + 2
    end do

    ! The neighbours: the owners of the copies and the requesters
    plan % neighbours = distinct_ascending([owners_of_copies, requesters])
    nn = size(plan % neighbours)
    allocate(plan % owned_first(nn + 1), plan % copy_first(nn + 1))
    allocate(plan % owned_at(0), plan % copy_at(0))
    plan % owned_first(1) = 1
    plan % copy_first(1)  = 1
    do k = 1, nn
       q = plan % neighbours(k)

       ! The entries this image owns of which q has copies, in q's order
       j = findloc(requesters, q, dim=1)
       if (j > 0) then
          pos = request_first(j)
          do i = 1, requests(pos + 1)
             position = members % local_index(requests(pos + 1 + i))
             if (position == 0) error stop 'correspondence_transfer: a copy names a member its owner does not hold'
             if (owner(position) /= me) error stop 'correspondence_transfer: a copy names an owner that does not own it'
             plan % owned_at = [plan % owned_at, [((position - 1) * w + c, c = 1, w)]]
          end do
       end if
       plan % owned_first(k + 1) = size(plan % owned_at) + 1

       ! The entries this image has as copies of q's, in its order
       do position = 1, n
          if (owner(position) /= q) cycle
          plan % copy_at = [plan % copy_at, [((position - 1) * w + c, c = 1, w)]]
       end do
       plan % copy_first(k + 1) = size(plan % copy_at) + 1
    end do

    ! This share's region of the box, at the same base on every image
    length = max(size(plan % owned_at), size(plan % copy_at), 1 + 5 * nn)
    call co_max(length)
    plan % length = length
    plan % base   = box_length
    box_length    = box_length + 2 * length
    if (allocated(box)) then
       if (size(box) < box_length) deallocate(box)
    end if
    if (.not. allocated(box)) allocate(box(box_length)[*])

    ! Each image's segments published: its neighbours, and where its
    ! owned entries and its copies for each begin and how many
    box(plan % base + 1) = real(nn, dp)
    do k = 1, nn
       box(plan % base + 1 + 5 * (k - 1) + 1) = real(plan % neighbours(k), dp)
       box(plan % base + 1 + 5 * (k - 1) + 2) = real(plan % owned_first(k), dp)
       box(plan % base + 1 + 5 * (k - 1) + 3) = real(plan % owned_first(k + 1) - plan % owned_first(k), dp)
       box(plan % base + 1 + 5 * (k - 1) + 4) = real(plan % copy_first(k), dp)
       box(plan % base + 1 + 5 * (k - 1) + 5) = real(plan % copy_first(k + 1) - plan % copy_first(k), dp)
    end do
    if (nn > 0) sync images(plan % neighbours)
    allocate(plan % remote_owned_first(nn), plan % remote_copy_first(nn))
    allocate(published(length))
    do k = 1, nn
       q = plan % neighbours(k)
       call read_remote(box, plan % base + 1, plan % base + 1, q, published)
       j = nint(published(1))
       call read_remote(box, plan % base + 2, plan % base + 1 + 5 * j, q, published)
       table = nint(published(1:5 * j))
       i = findloc(table(1::5), me, dim=1)
       if (i == 0) error stop 'correspondence_transfer: a neighbour does not name this image among its neighbours'

       ! Its owned entries for this image are this image's copies of
       ! its members, and the converse
       if (table(5 * (i - 1) + 3) /= plan % copy_first(k + 1) - plan % copy_first(k) .or. &
            & table(5 * (i - 1) + 5) /= plan % owned_first(k + 1) - plan % owned_first(k)) then
          error stop 'correspondence_transfer: a share receives from a neighbour what the neighbour does not send to it'
       end if
       plan % remote_owned_first(k) = table(5 * (i - 1) + 2)
       plan % remote_copy_first(k)  = table(5 * (i - 1) + 4)
    end do

    ! Every neighbour read before the region is written again
    if (nn > 0) sync images(plan % neighbours)

  end function traffic_of

  !===================================================================!
  ! Returns the place reserved for a request of the length given in the
  ! count on the image: the count before it, the count increased by
  ! the length, atomically, by a compare and swap until no other image
  ! changed it between
  !===================================================================!

  function reserved(counter, image, length) result(before)

    integer(atomic_int_kind), intent(inout) :: counter[*]
    integer                 , intent(in)    :: image, length
    integer(atomic_int_kind)                :: before

    integer(atomic_int_kind) :: found

    call atomic_ref(before, counter[image])
    do
       call atomic_cas(counter[image], found, before, before + int(length, atomic_int_kind))
       if (found == before) return
       before = found
    end do

  end function reserved

  !===================================================================!
  ! Returns the distinct values given, ascending, by the listed set
  !===================================================================!

  pure function distinct_ascending(values) result(distinct)

    integer, intent(in)  :: values(:)
    integer, allocatable :: distinct(:)

    type(listed_set_representation) :: set
    integer, allocatable            :: positions(:)
    integer                         :: i

    set       = listed_set_representation(values)
    positions = set % ascending_order()
    distinct  = [(set % member(positions(i)), i = 1, size(positions))]

  end function distinct_ascending

  !===================================================================!
  ! Reads the entries first..last of the box on the image into the
  ! leading entries of segment. The box is an allocatable dummy
  ! argument: gfortran 15 stops with an internal error compiling a
  ! remote read of a module coarray named directly in a module
  ! procedure.
  !===================================================================!

  subroutine read_remote(from, first, last, image, segment)

    real(dp), allocatable, intent(in) :: from(:)[:]
    integer , intent(in)    :: first, last, image
    real(dp), intent(inout) :: segment(:)

    segment(1:last - first + 1) = from(first:last)[image]

  end subroutine read_remote

  !===================================================================!
  ! Writes the values into the requests on the image, from first
  !===================================================================!

  subroutine put_remote(onto, first, values, image)

    integer, allocatable, intent(inout) :: onto(:)[:]
    integer, intent(in) :: first, values(:), image

    onto(first:first + size(values) - 1)[image] = values

  end subroutine put_remote

end module transform_correspondence
