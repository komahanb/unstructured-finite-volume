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
! the proportions (relation_correspondence). The proportions of all the
! copies of a whole, on every processing image, sum to one, so that the
! assembly is the sum over the images of each image's weighted sum, for
! every connectivity: a part on one image, a halo copy of
! proportion zero, a value repeated on every image of proportion one
! over their number. On more than one image an assembly onto a share,
! or onto a whole every image names, therefore requires them.
!
! The converse of a disassembly is an assembly, and the converse of
! that is the disassembly again: on an intensive field the assembly
! inverts the disassembly; on an extensive field it is its transpose.
!
! The whole is spread over the images as its set states: local to
! this image, a whole every image names alike, or a share. The acts on
! the correspondence move the values across the images by that kind
! (relation_correspondence); this module reads the field's values and
! additivity, calls the act, and writes the result back.
!
! A transfer runs in two halves, start and finish, so that the work
! that reads no neighbour proceeds between them; apply is the two. One
! transfer is between its start and its finish at a time on a share,
! and into, allocated on the destination, receives the values in place,
! or, with adding, has them added to its own, y <- y + S x.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module transform_correspondence

  use util_precision         , only : dp
  use graph_fractal          , only : graph
  use field_calculus         , only : field, ADDITIVITY_INTENSIVE, ADDITIVITY_EXTENSIVE, FIELD_REAL
  use field_stored           , only : stored_field
  use relation_correspondence, only : correspondence
  use map_set                , only : finite_set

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
       real(dp)                      , intent(in)           :: source(:)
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

contains

  !===================================================================!
  ! Applies the transfer to a field, the map chosen by its additivity:
  ! its start and its finish
  !===================================================================!

  subroutine apply(this, source, into, connectivity, proportions, adding)

    class(correspondence_transfer), intent(in)           :: this
    class(field)                  , intent(in)           :: source
    class(field), allocatable     , intent(inout)        :: into
    class(correspondence)         , intent(in)           :: connectivity
    class(field)                  , intent(in), optional :: proportions
    logical                       , intent(in), optional :: adding

    call this % moved(source, into, connectivity, source % additivity(), .true., .true., proportions, adding)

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

  subroutine moved(this, source, into, connectivity, additivity, starts, finishes, proportions, adding)

    class(correspondence_transfer), intent(in)           :: this
    class(field)                  , intent(in)           :: source
    class(field), allocatable     , intent(inout)        :: into
    class(correspondence)         , intent(in)           :: connectivity
    integer                       , intent(in)           :: additivity
    logical                       , intent(in)           :: starts, finishes
    class(field)                  , intent(in), optional :: proportions
    logical                       , intent(in), optional :: adding

    type(stored_field)    :: out
    type(finite_set)      :: set
    type(graph)           :: on
    real(dp), allocatable :: values(:), result_values(:), weights(:), before(:)
    integer               :: width
    logical               :: adds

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
    ! field on the destination, of its set, entries, name and additivity
    set   = this % destination(connectivity)
    width = source % num_components()
    if (allocated(into)) then
       if (into % num_entries() /= set % num_members() .or. into % num_components() /= width .or. &
            & into % additivity() /= source % additivity() .or. into % name() /= source % name()) then
          deallocate(into)
       else
          on = into % domain()
          if (.not. on % same_as(set % identity())) deallocate(into)
       end if
    end if
    if (.not. allocated(into)) then
       out = stored_field(source % name(), set % identity(), set % num_members(), &
            & num_components=width, unit_name=source % units(), additivity=source % additivity())
       allocate(into, source=out)
    end if

    ! Read once, moved in arrays; of a transfer that adds, the values
    ! the destination has, added after the transfer, so that a share's
    ! traffic moves the transfer's values alone
    adds = .false.
    if (present(adding)) adds = adding
    call source % real_vector(values)
    call into % real_vector(result_values)
    ! a field without values yet: zeros of the destination's length
    if (size(result_values) /= set % num_members() * width) then
       deallocate(result_values)
       allocate(result_values(set % num_members() * width), source=0.0_dp)
    end if
    if (adds) before = result_values
    if (present(proportions)) call proportions % real_vector(weights)
    ! weights unallocated, without proportions, is passed as absent
    if (starts) call this % values_started(values, result_values, connectivity, additivity, width, weights)
    if (finishes) call this % values_finished(values, result_values, connectivity, additivity, width, weights)

    ! Written back once
    if (adds) result_values = before + result_values
    select type (into)
    class is (stored_field)
       call into % set_real_vector(result_values)
    class default
       error stop 'correspondence_transfer: the destination is not a stored_field'
    end select

  end subroutine moved

  !===================================================================!
  ! Starts a disassembly: the act's first half, of a share the owners'
  ! values posted to the copies, of any other set the whole of it
  !===================================================================!

  subroutine disassembly_started(this, source, into, connectivity, additivity, width, proportions)

    class(disassembly)    , intent(in)           :: this
    real(dp)              , intent(in)           :: source(:)
    real(dp), allocatable , intent(inout)        :: into(:)
    class(correspondence) , intent(in)           :: connectivity
    integer               , intent(in)           :: additivity, width
    real(dp)              , intent(in), optional :: proportions(:)

    associate (u1 => this); end associate
    if (size(source) /= connectivity % num_targets() * width) then
       error stop 'disassembly: the field is not on the whole of the connectivity'
    end if
    if (additivity == ADDITIVITY_EXTENSIVE) then
       call connectivity % split(source, into=into, proportions=proportions, finishes=.false.)
    else
       call connectivity % copy(source, into=into, proportions=proportions, finishes=.false.)
    end if

  end subroutine disassembly_started

  !===================================================================!
  ! Finishes a disassembly: the act's second half, of a share the
  ! copies' values read from their owners, and each part its whole's
  ! value, copied for an intensive value and split by its proportion
  ! for an extensive one
  !===================================================================!

  subroutine disassembly_finished(this, source, into, connectivity, additivity, width, proportions)

    class(disassembly)    , intent(in)           :: this
    real(dp)              , intent(in)           :: source(:)
    real(dp), allocatable , intent(inout)        :: into(:)
    class(correspondence) , intent(in)           :: connectivity
    integer               , intent(in)           :: additivity, width
    real(dp)              , intent(in), optional :: proportions(:)

    associate (u1 => this, u2 => width); end associate
    if (additivity == ADDITIVITY_EXTENSIVE) then
       call connectivity % split(source, into=into, proportions=proportions, starts=.false.)
    else
       call connectivity % copy(source, into=into, proportions=proportions, starts=.false.)
    end if

  end subroutine disassembly_finished

  !===================================================================!
  ! Copies a field on the whole into its parts, as intensive
  !===================================================================!

  subroutine copy(this, source, into, connectivity, proportions, adding)

    class(disassembly)       , intent(in)           :: this
    class(field)             , intent(in)           :: source
    class(field), allocatable, intent(inout)        :: into
    class(correspondence)    , intent(in)           :: connectivity
    class(field)             , intent(in), optional :: proportions
    logical                  , intent(in), optional :: adding

    call this % moved(source, into, connectivity, ADDITIVITY_INTENSIVE, .true., .true., proportions, adding)

  end subroutine copy

  !===================================================================!
  ! Splits a field on the whole among its parts, as extensive
  !===================================================================!

  subroutine split(this, source, into, connectivity, proportions, adding)

    class(disassembly)       , intent(in)           :: this
    class(field)             , intent(in)           :: source
    class(field), allocatable, intent(inout)        :: into
    class(correspondence)    , intent(in)           :: connectivity
    class(field)             , intent(in), optional :: proportions
    logical                  , intent(in), optional :: adding

    call this % moved(source, into, connectivity, ADDITIVITY_EXTENSIVE, .true., .true., proportions, adding)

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
  ! Starts an assembly: the act's first half, on each image the
  ! weighted mean of an intensive value, the sum of an extensive one,
  ! each whole's parts' values on this image, and of a share the copies'
  ! partial values posted to their owners. A whole with no part is zero.
  !===================================================================!

  subroutine assembly_started(this, source, into, connectivity, additivity, width, proportions)

    class(assembly)       , intent(in)           :: this
    real(dp)              , intent(in)           :: source(:)
    real(dp), allocatable , intent(inout)        :: into(:)
    class(correspondence) , intent(in)           :: connectivity
    integer               , intent(in)           :: additivity, width
    real(dp)              , intent(in), optional :: proportions(:)

    associate (u1 => this); end associate
    if (size(source) /= connectivity % num_sources() * width) then
       error stop 'assembly: the field is not on the parts of the connectivity'
    end if
    if (additivity == ADDITIVITY_EXTENSIVE) then
       call connectivity % sum(source, into=into, proportions=proportions, finishes=.false.)
    else
       call connectivity % mean(source, into=into, proportions=proportions, finishes=.false.)
    end if

  end subroutine assembly_started

  !===================================================================!
  ! Finishes an assembly: the act's second half, of a share each owner
  ! adds its copies' partial values and returns the sum to them, of a
  ! whole every image names the sum over the images
  !===================================================================!

  subroutine assembly_finished(this, source, into, connectivity, additivity, width, proportions)

    class(assembly)       , intent(in)           :: this
    real(dp)              , intent(in)           :: source(:)
    real(dp), allocatable , intent(inout)        :: into(:)
    class(correspondence) , intent(in)           :: connectivity
    integer               , intent(in)           :: additivity, width
    real(dp)              , intent(in), optional :: proportions(:)

    associate (u1 => this, u2 => width); end associate
    if (additivity == ADDITIVITY_EXTENSIVE) then
       call connectivity % sum(source, into=into, proportions=proportions, starts=.false.)
    else
       call connectivity % mean(source, into=into, proportions=proportions, starts=.false.)
    end if

  end subroutine assembly_finished

  !===================================================================!
  ! Assembles a field on the parts into their whole by the weighted
  ! mean, as intensive
  !===================================================================!

  subroutine mean(this, source, into, connectivity, proportions, adding)

    class(assembly)          , intent(in)           :: this
    class(field)             , intent(in)           :: source
    class(field), allocatable, intent(inout)        :: into
    class(correspondence)    , intent(in)           :: connectivity
    class(field)             , intent(in), optional :: proportions
    logical                  , intent(in), optional :: adding

    call this % moved(source, into, connectivity, ADDITIVITY_INTENSIVE, .true., .true., proportions, adding)

  end subroutine mean

  !===================================================================!
  ! Assembles a field on the parts into their whole by the sum, as
  ! extensive
  !===================================================================!

  subroutine assembly_sum(this, source, into, connectivity, proportions, adding)

    class(assembly)          , intent(in)           :: this
    class(field)             , intent(in)           :: source
    class(field), allocatable, intent(inout)        :: into
    class(correspondence)    , intent(in)           :: connectivity
    class(field)             , intent(in), optional :: proportions
    logical                  , intent(in), optional :: adding

    call this % moved(source, into, connectivity, ADDITIVITY_EXTENSIVE, .true., .true., proportions, adding)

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

end module transform_correspondence
