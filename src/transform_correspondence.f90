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
! The connectivity is a many-to-one correspondence, from the parts to
! the whole; it is the pattern of the transfer, and the proportions its
! coefficients. The direction belongs to the transfer, never to the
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
  use field_calculus         , only : field
  use field_stored           , only : stored_field
  use relation_correspondence, only : correspondence, many_to_one
  use map_set                , only : finite_set
  use transform_structure    , only : decompose_values, assemble_values

  implicit none

  private

  public :: correspondence_transfer, disassembly, assembly

  !-------------------------------------------------------------------!
  ! Type that models the transfer along a correspondence: one act,
  ! apply, and its converse, the same transfer read the other way
  !-------------------------------------------------------------------!

  type, abstract :: correspondence_transfer
   contains
     procedure(apply_interface)   , deferred :: apply
     procedure(converse_interface), deferred :: converse
  end type correspondence_transfer

  abstract interface

     ! the source into a field on the other set, in accordance with the
     ! connectivity and the proportions
     subroutine apply_interface(this, source, into, connectivity, proportions)
       import :: correspondence_transfer, field, correspondence
       class(correspondence_transfer), intent(in)           :: this
       class(field)                  , intent(in)           :: source
       class(field), allocatable     , intent(out)          :: into
       class(correspondence)         , intent(in)           :: connectivity
       class(field)                  , intent(in), optional :: proportions
     end subroutine apply_interface

     ! the same transfer, read the other way
     function converse_interface(this) result(dual)
       import :: correspondence_transfer
       class(correspondence_transfer), intent(in)  :: this
       class(correspondence_transfer), allocatable :: dual
     end function converse_interface

  end interface

  !-------------------------------------------------------------------!
  ! Type that models the disassembly: the whole into its parts
  !-------------------------------------------------------------------!

  type, extends(correspondence_transfer) :: disassembly
   contains
     procedure :: apply    => disassembly_apply
     procedure :: converse => disassembly_converse
  end type disassembly

  !-------------------------------------------------------------------!
  ! Type that models the assembly: the parts into their whole
  !-------------------------------------------------------------------!

  type, extends(correspondence_transfer) :: assembly
   contains
     procedure :: apply    => assembly_apply
     procedure :: converse => assembly_converse
  end type assembly

contains

  !===================================================================!
  ! Disassembles a field on the whole into its parts: each part its
  ! whole's value, copied for an intensive field and split by its
  ! proportion for an extensive one
  !===================================================================!

  subroutine disassembly_apply(this, source, into, connectivity, proportions)

    class(disassembly)       , intent(in)           :: this
    class(field)             , intent(in)           :: source
    class(field), allocatable, intent(out)          :: into
    class(correspondence)    , intent(in)           :: connectivity
    class(field)             , intent(in), optional :: proportions

    type(stored_field)    :: out
    type(finite_set)      :: parts
    real(dp), allocatable :: whole_values(:), part_values(:), weights(:)

    associate (u1 => this); end associate

    select type (connectivity)
    class is (many_to_one)
       select type (source)
       class is (stored_field)

          ! The whole's values, one entry a target
          if (source % num_entries() /= connectivity % num_targets()) then
             error stop 'disassembly: the field is not on the whole of the connectivity'
          end if
          call source % real_vector(whole_values)

          ! Each part its whole's value, by the field's additivity
          if (present(proportions)) then
             call proportions % real_vector(weights)
             call decompose_values(connectivity, source % additivity(), source % num_components(), &
                  & whole_values, part_values, weights)
          else
             call decompose_values(connectivity, source % additivity(), source % num_components(), &
                  & whole_values, part_values)
          end if

          ! The field on the parts, named and measured as the whole's
          parts = connectivity % domain()
          out = stored_field(source % name(), parts % identity(), parts % num_members(), &
               & num_components=source % num_components(), unit_name=source % units(), &
               & additivity=source % additivity())
          call out % set_real_vector(part_values)
          allocate(into, source=out)

       class default
          error stop 'disassembly: the field is not a stored_field'
       end select
    class default
       error stop 'disassembly: the connectivity is not many_to_one'
    end select

  end subroutine disassembly_apply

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
  ! Assembles a field on the parts into their whole: on each image the
  ! weighted mean of an intensive field, the sum of an extensive one,
  ! and then the sum over the images; a whole with no part zero
  !===================================================================!

  subroutine assembly_apply(this, source, into, connectivity, proportions)

    class(assembly)          , intent(in)           :: this
    class(field)             , intent(in)           :: source
    class(field), allocatable, intent(out)          :: into
    class(correspondence)    , intent(in)           :: connectivity
    class(field)             , intent(in), optional :: proportions

    type(stored_field)    :: out
    type(finite_set)      :: whole
    real(dp), allocatable :: part_values(:), whole_values(:), weights(:)

    associate (u1 => this); end associate

    ! On several images the proportions must count every copy
    if (num_images() > 1 .and. .not. present(proportions)) then
       error stop 'assembly: on more than one image the proportions of the copies on every image are required'
    end if

    select type (connectivity)
    class is (many_to_one)
       select type (source)
       class is (stored_field)

          ! The parts' values, one entry a source
          if (source % num_entries() /= connectivity % num_sources()) then
             error stop 'assembly: the field is not on the parts of the connectivity'
          end if
          call source % real_vector(part_values)

          ! Each whole its parts' values on this image, by the field's
          ! additivity
          if (present(proportions)) then
             call proportions % real_vector(weights)
             call assemble_values(connectivity, source % additivity(), source % num_components(), &
                  & part_values, whole_values, weights)
          else
             call assemble_values(connectivity, source % additivity(), source % num_components(), &
                  & part_values, whole_values)
          end if

          ! The sum over the images, the proportions of every copy
          ! summing to one
          if (num_images() > 1) call co_sum(whole_values)

          ! The field on the whole, named and measured as the parts'
          whole = connectivity % codomain()
          out = stored_field(source % name(), whole % identity(), whole % num_members(), &
               & num_components=source % num_components(), unit_name=source % units(), &
               & additivity=source % additivity())
          call out % set_real_vector(whole_values)
          allocate(into, source=out)

       class default
          error stop 'assembly: the field is not a stored_field'
       end select
    class default
       error stop 'assembly: the connectivity is not many_to_one'
    end select

  end subroutine assembly_apply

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
