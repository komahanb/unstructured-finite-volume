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
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module transform_correspondence

  use util_precision         , only : dp
  use field_calculus         , only : field, ADDITIVITY_INTENSIVE, ADDITIVITY_EXTENSIVE, FIELD_REAL
  use field_stored           , only : stored_field
  use relation_correspondence, only : correspondence
  use map_set                , only : finite_set
  use transform_structure    , only : decompose_values, assemble_values

  implicit none

  private

  public :: correspondence_transfer, disassembly, assembly

  !-------------------------------------------------------------------!
  ! Type that models the transfer along a correspondence: one act,
  ! apply, on a field, and its converse, the same transfer read the
  ! other way
  !-------------------------------------------------------------------!

  type, abstract :: correspondence_transfer
   contains
     procedure                                    :: apply
     procedure(converse_interface)    , deferred :: converse
     procedure, private                           :: moved
     procedure(values_moved_interface), deferred, private :: values_moved
     procedure(destination_interface) , deferred, private :: destination
  end type correspondence_transfer

  abstract interface

     ! the same transfer, read the other way
     function converse_interface(this) result(dual)
       import :: correspondence_transfer
       class(correspondence_transfer), intent(in)  :: this
       class(correspondence_transfer), allocatable :: dual
     end function converse_interface

     ! the values on one set into values on the other: the kernel each
     ! direction states
     subroutine values_moved_interface(this, source, into, connectivity, additivity, width, proportions)
       import :: correspondence_transfer, correspondence, dp
       class(correspondence_transfer), intent(in)           :: this
       real(dp)                      , intent(in)           :: source(:)
       real(dp), allocatable         , intent(out)          :: into(:)
       class(correspondence)         , intent(in)           :: connectivity
       integer                       , intent(in)           :: additivity, width
       real(dp)                      , intent(in), optional :: proportions(:)
     end subroutine values_moved_interface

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
     procedure          :: converse     => disassembly_converse
     procedure          :: copy
     procedure          :: split
     procedure, private :: values_moved => disassembly_values_moved
     procedure, private :: destination  => disassembly_destination
  end type disassembly

  !-------------------------------------------------------------------!
  ! Type that models the assembly: the parts into their whole, the
  ! weighted mean of an intensive field and the sum of an extensive
  ! one, and then the sum over the images
  !-------------------------------------------------------------------!

  type, extends(correspondence_transfer) :: assembly
   contains
     procedure          :: converse     => assembly_converse
     procedure          :: mean
     procedure          :: sum          => assembly_sum
     procedure, private :: values_moved => assembly_values_moved
     procedure, private :: destination  => assembly_destination
  end type assembly

contains

  !===================================================================!
  ! Applies the transfer to a field, the map chosen by its additivity
  !===================================================================!

  subroutine apply(this, source, into, connectivity, proportions)

    class(correspondence_transfer), intent(in)           :: this
    class(field)                  , intent(in)           :: source
    class(field), allocatable     , intent(out)          :: into
    class(correspondence)         , intent(in)           :: connectivity
    class(field)                  , intent(in), optional :: proportions

    call this % moved(source, into, connectivity, source % additivity(), proportions)

  end subroutine apply

  !===================================================================!
  ! Moves a field by the map of the additivity given: its values read
  ! once, moved in arrays, and written back once into a field on the
  ! destination, named and measured as the source
  !===================================================================!

  subroutine moved(this, source, into, connectivity, additivity, proportions)

    class(correspondence_transfer), intent(in)           :: this
    class(field)                  , intent(in)           :: source
    class(field), allocatable     , intent(out)          :: into
    class(correspondence)         , intent(in)           :: connectivity
    integer                       , intent(in)           :: additivity
    class(field)                  , intent(in), optional :: proportions

    type(stored_field)    :: out
    type(finite_set)      :: set
    real(dp), allocatable :: values(:), result_values(:), weights(:)

    ! Real values are moved; another kind waits for its kernel
    if (source % value_kind() /= FIELD_REAL) then
       error stop 'correspondence_transfer: only a field of real values is moved'
    end if

    select type (source)
    class is (stored_field)

       ! Read once, moved in arrays
       call source % real_vector(values)
       if (present(proportions)) then
          call proportions % real_vector(weights)
          call this % values_moved(values, result_values, connectivity, additivity, source % num_components(), weights)
       else
          call this % values_moved(values, result_values, connectivity, additivity, source % num_components())
       end if

       ! Written back once, on the destination, named as the source
       set = this % destination(connectivity)
       out = stored_field(source % name(), set % identity(), set % num_members(), &
            & num_components=source % num_components(), unit_name=source % units(), &
            & additivity=source % additivity())
       call out % set_real_vector(result_values)
       allocate(into, source=out)

    class default
       error stop 'correspondence_transfer: the field is not a stored_field'
    end select

  end subroutine moved

  !===================================================================!
  ! Disassembles values on the whole into its parts: each part its
  ! whole's value, copied for an intensive value and split by its
  ! proportion for an extensive one
  !===================================================================!

  subroutine disassembly_values_moved(this, source, into, connectivity, additivity, width, proportions)

    class(disassembly)    , intent(in)           :: this
    real(dp)              , intent(in)           :: source(:)
    real(dp), allocatable , intent(out)          :: into(:)
    class(correspondence) , intent(in)           :: connectivity
    integer               , intent(in)           :: additivity, width
    real(dp)              , intent(in), optional :: proportions(:)

    associate (u1 => this); end associate
    if (size(source) /= connectivity % num_targets() * width) then
       error stop 'disassembly: the field is not on the whole of the connectivity'
    end if
    if (present(proportions)) then
       call decompose_values(connectivity, additivity, width, source, into, proportions)
    else
       call decompose_values(connectivity, additivity, width, source, into)
    end if

  end subroutine disassembly_values_moved

  !===================================================================!
  ! Copies a field on the whole into its parts, as intensive
  !===================================================================!

  subroutine copy(this, source, into, connectivity, proportions)

    class(disassembly)       , intent(in)           :: this
    class(field)             , intent(in)           :: source
    class(field), allocatable, intent(out)          :: into
    class(correspondence)    , intent(in)           :: connectivity
    class(field)             , intent(in), optional :: proportions

    call this % moved(source, into, connectivity, ADDITIVITY_INTENSIVE, proportions)

  end subroutine copy

  !===================================================================!
  ! Splits a field on the whole among its parts, as extensive
  !===================================================================!

  subroutine split(this, source, into, connectivity, proportions)

    class(disassembly)       , intent(in)           :: this
    class(field)             , intent(in)           :: source
    class(field), allocatable, intent(out)          :: into
    class(correspondence)    , intent(in)           :: connectivity
    class(field)             , intent(in), optional :: proportions

    call this % moved(source, into, connectivity, ADDITIVITY_EXTENSIVE, proportions)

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
  ! Assembles values on the parts into their whole: on each image the
  ! weighted mean of an intensive value, the sum of an extensive one,
  ! and then the sum over the images; a whole with no part zero
  !===================================================================!

  subroutine assembly_values_moved(this, source, into, connectivity, additivity, width, proportions)

    class(assembly)       , intent(in)           :: this
    real(dp)              , intent(in)           :: source(:)
    real(dp), allocatable , intent(out)          :: into(:)
    class(correspondence) , intent(in)           :: connectivity
    integer               , intent(in)           :: additivity, width
    real(dp)              , intent(in), optional :: proportions(:)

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

    ! The sum over the images, the proportions of every copy summing
    ! to one
    if (num_images() > 1) call co_sum(into)

  end subroutine assembly_values_moved

  !===================================================================!
  ! Assembles a field on the parts into their whole by the weighted
  ! mean, as intensive
  !===================================================================!

  subroutine mean(this, source, into, connectivity, proportions)

    class(assembly)          , intent(in)           :: this
    class(field)             , intent(in)           :: source
    class(field), allocatable, intent(out)          :: into
    class(correspondence)    , intent(in)           :: connectivity
    class(field)             , intent(in), optional :: proportions

    call this % moved(source, into, connectivity, ADDITIVITY_INTENSIVE, proportions)

  end subroutine mean

  !===================================================================!
  ! Assembles a field on the parts into their whole by the sum, as
  ! extensive
  !===================================================================!

  subroutine assembly_sum(this, source, into, connectivity, proportions)

    class(assembly)          , intent(in)           :: this
    class(field)             , intent(in)           :: source
    class(field), allocatable, intent(out)          :: into
    class(correspondence)    , intent(in)           :: connectivity
    class(field)             , intent(in), optional :: proportions

    call this % moved(source, into, connectivity, ADDITIVITY_EXTENSIVE, proportions)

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
