!=====================================================================!
! Module that states the transfer along a correspondence: a field
! moved from one of its two sets to the other, read as
!
!      call decomposition % apply(whole, along=ownership, to=part)
!      call assembly      % apply(part,  along=ownership, to=whole)
!
! The correspondence is always the many-to-one, from the pieces to the
! whole; the direction belongs to the transfer, never to the
! correspondence, so that it is stated in one place only.
!
!      decomposition    the codomain to the domain: each source its
!                       image's value, copied, or split by its share
!      assembly         the domain to the codomain: each target its
!                       preimage's values, by the weighted mean, or by
!                       the sum
!
! The field states its additivity, and the weights follow from it and
! the shares (transform_structure). The converse of a decomposition is
! the assembly with the same shares, and the converse of that is the
! decomposition again:
!
!      on an intensive field   assemble(decompose(u)) = u, the inverse
!      on an extensive field   <x, C u> = <S x, u>, the transpose
!
! so that one converse gives the round trip of a state and the adjoint
! of its contributions.
!
! What is not here: the sum over the processing images. Whether the
! sources of a correspondence lie on separate images is a fact of the
! partition's correspondence, stated with it.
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

  public :: correspondence_transfer, decomposition, assembly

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

     ! source -> to, along a many-to-one correspondence
     subroutine apply_interface(this, source, along, to)
       import :: correspondence_transfer, field, correspondence
       class(correspondence_transfer), intent(in)  :: this
       class(field)                  , intent(in)  :: source
       class(correspondence)         , intent(in)  :: along
       class(field), allocatable     , intent(out) :: to
     end subroutine apply_interface

     ! the same transfer, read the other way
     function converse_interface(this) result(dual)
       import :: correspondence_transfer
       class(correspondence_transfer), intent(in)  :: this
       class(correspondence_transfer), allocatable :: dual
     end function converse_interface

  end interface

  !-------------------------------------------------------------------!
  ! Type that models the decomposition: the whole's values to the
  ! pieces, each piece's share of its whole one unless given
  !-------------------------------------------------------------------!

  type, extends(correspondence_transfer) :: decomposition
     real(dp), allocatable :: share(:)
   contains
     procedure :: apply    => decomposition_apply
     procedure :: converse => decomposition_converse
  end type decomposition

  !-------------------------------------------------------------------!
  ! Type that models the assembly: the pieces' values to the whole,
  ! with the same shares as the decomposition it is the converse of
  !-------------------------------------------------------------------!

  type, extends(correspondence_transfer) :: assembly
     real(dp), allocatable :: share(:)
   contains
     procedure :: apply    => assembly_apply
     procedure :: converse => assembly_converse
  end type assembly

contains

  !===================================================================!
  ! Decomposes a field on the codomain onto the domain: each source its
  ! image's value, copied for an intensive field and split by its share
  ! for an extensive one
  !===================================================================!

  subroutine decomposition_apply(this, source, along, to)

    class(decomposition)     , intent(in)  :: this
    class(field)             , intent(in)  :: source
    class(correspondence)    , intent(in)  :: along
    class(field), allocatable, intent(out) :: to

    type(stored_field)    :: out
    type(finite_set)      :: set
    real(dp), allocatable :: target_values(:), source_values(:)

    select type (along)
    class is (many_to_one)
       select type (source)
       class is (stored_field)

          ! The whole's values, one entry a target
          if (source % num_entries() /= along % num_targets()) then
             error stop 'decomposition: the field is not on the codomain of the correspondence'
          end if
          call source % real_vector(target_values)

          ! Each source its image's value, by the field's additivity
          if (allocated(this % share)) then
             call decompose_values(along, source % additivity(), source % num_components(), &
                  & target_values, source_values, this % share)
          else
             call decompose_values(along, source % additivity(), source % num_components(), &
                  & target_values, source_values)
          end if

          ! The field on the domain, named and measured as the whole's
          set = along % domain()
          out = stored_field(source % name(), set % identity(), set % num_members(), &
               & num_components=source % num_components(), unit_name=source % units(), &
               & additivity=source % additivity())
          call out % set_real_vector(source_values)
          allocate(to, source=out)

       class default
          error stop 'decomposition: the field is not a stored_field'
       end select
    class default
       error stop 'decomposition: the correspondence is not many_to_one'
    end select

  end subroutine decomposition_apply

  !===================================================================!
  ! Returns the converse of a decomposition: the assembly with the same
  ! shares
  !===================================================================!

  function decomposition_converse(this) result(dual)

    class(decomposition), intent(in)            :: this
    class(correspondence_transfer), allocatable :: dual

    ! The mirror, built in place, with the same shares
    allocate(assembly :: dual)
    select type (dual)
    type is (assembly)
       if (allocated(this % share)) dual % share = this % share
    end select

  end function decomposition_converse

  !===================================================================!
  ! Assembles a field on the domain onto the codomain: each target the
  ! weighted mean of its preimage for an intensive field, their sum for
  ! an extensive one; a target with an empty preimage zero
  !===================================================================!

  subroutine assembly_apply(this, source, along, to)

    class(assembly)          , intent(in)  :: this
    class(field)             , intent(in)  :: source
    class(correspondence)    , intent(in)  :: along
    class(field), allocatable, intent(out) :: to

    type(stored_field)    :: out
    type(finite_set)      :: set
    real(dp), allocatable :: source_values(:), target_values(:)

    select type (along)
    class is (many_to_one)
       select type (source)
       class is (stored_field)

          ! The pieces' values, one entry a source
          if (source % num_entries() /= along % num_sources()) then
             error stop 'assembly: the field is not on the domain of the correspondence'
          end if
          call source % real_vector(source_values)

          ! Each target its preimage's values, by the field's additivity
          if (allocated(this % share)) then
             call assemble_values(along, source % additivity(), source % num_components(), &
                  & source_values, target_values, this % share)
          else
             call assemble_values(along, source % additivity(), source % num_components(), &
                  & source_values, target_values)
          end if

          ! The field on the codomain, named and measured as the pieces'
          set = along % codomain()
          out = stored_field(source % name(), set % identity(), set % num_members(), &
               & num_components=source % num_components(), unit_name=source % units(), &
               & additivity=source % additivity())
          call out % set_real_vector(target_values)
          allocate(to, source=out)

       class default
          error stop 'assembly: the field is not a stored_field'
       end select
    class default
       error stop 'assembly: the correspondence is not many_to_one'
    end select

  end subroutine assembly_apply

  !===================================================================!
  ! Returns the converse of an assembly: the decomposition with the
  ! same shares
  !===================================================================!

  function assembly_converse(this) result(dual)

    class(assembly), intent(in)                 :: this
    class(correspondence_transfer), allocatable :: dual

    ! The mirror, built in place, with the same shares
    allocate(decomposition :: dual)
    select type (dual)
    type is (decomposition)
       if (allocated(this % share)) dual % share = this % share
    end select

  end function assembly_converse

end module transform_correspondence
