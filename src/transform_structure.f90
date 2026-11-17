!=====================================================================!
! Module that states the transform prime: the operation between
! graphs, graph -> graph, with data mapped along. At this level it has
! one symbol, an admissibility predicate: may this transform act on
! that graph. The concrete transforms, partition, assemble, coarsen
! and refine, are each checked by a round-trip law:
!
!      exact        assemble(partition(G)) = G      both ways
!      one-sided    coarsen(refine(G)) = G          one way only
!
!          partition                       refine
!       G ----------> parts             G ------->  G'
!       ^               |               ^           |
!       |   assemble    |               |  coarsen  |
!       +---------------+               +-----------+
!
! The interfaces are impure for a language constraint that no longer
! binds: F2018 C1594, on copying inside a pure subprogram a set that
! contains pointers. An impure interface permits a pure override, and
! every implementation is pure.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module transform_structure

  use util_precision, only : dp
  use view_directed       , only : directed_graph
  use relation_correspondence, only : correspondence
  use field_calculus      , only : ADDITIVITY_INTENSIVE, ADDITIVITY_EXTENSIVE

  implicit none

  private

  public :: transform
  public :: decompose_values, assemble_values

  !-------------------------------------------------------------------!
  ! Type that every transform between graphs extends
  !-------------------------------------------------------------------!

  type, abstract :: transform

   contains

     ! Deferred procedures
     procedure(transform_on_graph_interface), deferred :: defined_on_graph

  end type transform

  abstract interface

     !----------------------------------------------------------------!
     ! Interface for the admissibility predicate: whether the transform
     ! may act on the graph
     !----------------------------------------------------------------!

     logical function transform_on_graph_interface(this, input_graph)
       import :: transform, directed_graph
       class(transform)     , intent(in) :: this
       class(directed_graph), intent(in) :: input_graph
     end function transform_on_graph_interface

  end interface

contains

  !===================================================================!
  ! The transfer in accordance with a correspondence of any kind, read
  ! pair by pair, both ways:
  ! the one map between a level and its blocks, a part and its whole,
  ! the entries and their total. Values are num_components wide per
  ! source and per target.
  !
  ! Decomposition pulls a target's value back to its preimage, x_s =
  ! a_s u_image(s); assembly pushes the sources' values forward to
  ! their image, u_t = sum over the preimage of b_s x_s. The weights
  ! are read from the field's additivity and the proportion h_s of each
  ! source in its target, 1 / multiplicity unless given:
  !
  !      additivity     a_s     b_s     decompose      assemble
  !      intensive      1       h_s     copy           weighted mean
  !      extensive      h_s     1       split          sum
  !
  ! The proportions of a preimage sum to one, so assembly after
  ! decomposition is the identity in both rows; swapping a and b is the
  ! transpose, the copy against the sum and the split against the mean.
  !
  !   image = [1, 1, 2, 2, 2]
  !
  !   sources  [ a ] [ b ] [ c ] [ d ] [ e ]
  !              \     /     \     |     /
  !   assemble    \   /       \    |    /
  !   targets     [a + b]     [c + d + e]      (/ 2 and / 3, intensive)
  !
  !   targets     [ A ]       [ B ]
  !              +--+--+     +--+--+-----+
  !   decompose  |     |     |     |     |
  !   sources  [ A ] [ A ] [ B ] [ B ] [ B ]  (/ 2 and / 3, extensive)
  !
  ! coarsen(refine(G)) = G is this map read twice, which is why it is
  ! written once.
  !===================================================================!

  pure subroutine decompose_values(along, additivity, num_components, target_values, source_values, proportions)

    class(correspondence), intent(in)           :: along
    integer              , intent(in)           :: additivity, num_components
    real(dp)             , intent(in)           :: target_values(:)
    real(dp), allocatable, intent(out)          :: source_values(:)
    real(dp)             , intent(in), optional :: proportions(:)

    integer, allocatable :: pair_source(:), pair_target(:), pairs_of(:)
    logical, allocatable :: reached(:)
    real(dp)             :: contribution(num_components)
    integer              :: p, s, t, lo, hi

    if (size(target_values) /= along % num_targets() * num_components) then
       error stop 'decompose_values: the targets must hold num_targets*num_components values'
    end if
    pair_source = along % pair_sources()
    pair_target = along % pair_targets()
    if (present(proportions)) then
       if (size(proportions) /= size(pair_source)) error stop 'decompose_values: one proportion a pair'
    end if
    allocate(source_values(along % num_sources() * num_components), source=0.0_dp)
    allocate(reached(along % num_sources()), source=.false.)

    ! The number of pairs of each target, where an extensive value is
    ! split equally
    if (additivity == ADDITIVITY_EXTENSIVE .and. .not. present(proportions)) then
       allocate(pairs_of(along % num_targets()), source=0)
       do p = 1, size(pair_target)
          pairs_of(pair_target(p)) = pairs_of(pair_target(p)) + 1
       end do
    end if

    do p = 1, size(pair_source)

       ! Each pair moves its target's value to its source: copied for
       ! an intensive field, split for an extensive one
       s  = pair_source(p)
       t  = pair_target(p)
       lo = (s - 1) * num_components
       hi = (t - 1) * num_components
       if (additivity == ADDITIVITY_EXTENSIVE) then
          if (present(proportions)) then
             contribution = target_values(hi + 1 : hi + num_components) * proportions(p)
          else
             contribution = target_values(hi + 1 : hi + num_components) / real(pairs_of(t), dp)
          end if
       else
          contribution = target_values(hi + 1 : hi + num_components)
       end if

       ! The first pair of a source sets its value and the others add,
       ! so that a source of one pair takes its value exactly
       if (reached(s)) then
          source_values(lo + 1 : lo + num_components) = source_values(lo + 1 : lo + num_components) + contribution
       else
          source_values(lo + 1 : lo + num_components) = contribution
          reached(s) = .true.
       end if

    end do

  end subroutine decompose_values

  !===================================================================!
  ! Assembles the sources' values onto their targets, pair by pair: the
  ! weighted mean of an intensive field, the sum of an extensive one; a
  ! target with no pair assembles to zero. The mirror of
  ! decompose_values.
  !===================================================================!

  pure subroutine assemble_values(along, additivity, num_components, source_values, target_values, proportions)

    class(correspondence), intent(in)           :: along
    integer              , intent(in)           :: additivity, num_components
    real(dp)             , intent(in)           :: source_values(:)
    real(dp), allocatable, intent(out)          :: target_values(:)
    real(dp)             , intent(in), optional :: proportions(:)

    integer, allocatable :: pair_source(:), pair_target(:), pairs_of(:)
    integer              :: p, s, t, lo, hi

    if (size(source_values) /= along % num_sources() * num_components) then
       error stop 'assemble_values: the sources must hold num_sources*num_components values'
    end if
    pair_source = along % pair_sources()
    pair_target = along % pair_targets()
    if (present(proportions)) then
       if (size(proportions) /= size(pair_source)) error stop 'assemble_values: one proportion a pair'
    end if
    allocate(target_values(along % num_targets() * num_components), source=0.0_dp)

    ! Each target the sum over its pairs, weighted by the proportions
    ! where the field is intensive and the proportions are given
    do p = 1, size(pair_source)
       s  = pair_source(p)
       t  = pair_target(p)
       lo = (s - 1) * num_components
       hi = (t - 1) * num_components
       if (additivity == ADDITIVITY_INTENSIVE .and. present(proportions)) then
          ! a pair of proportion zero, a copy its target does not count,
          ! is skipped and never multiplied, whatever its value
          if (proportions(p) == 0.0_dp) cycle
          target_values(hi + 1 : hi + num_components) = target_values(hi + 1 : hi + num_components) &
               & + proportions(p) * source_values(lo + 1 : lo + num_components)
       else
          target_values(hi + 1 : hi + num_components) = target_values(hi + 1 : hi + num_components) &
               & + source_values(lo + 1 : lo + num_components)
       end if
    end do

    ! The equal proportions of an intensive field, the mean over each
    ! target's pairs
    if (additivity == ADDITIVITY_INTENSIVE .and. .not. present(proportions)) then
       allocate(pairs_of(along % num_targets()), source=0)
       do p = 1, size(pair_target)
          pairs_of(pair_target(p)) = pairs_of(pair_target(p)) + 1
       end do
       do t = 1, along % num_targets()
          if (pairs_of(t) > 0) then
             target_values((t - 1) * num_components + 1 : t * num_components) = &
                  & target_values((t - 1) * num_components + 1 : t * num_components) / real(pairs_of(t), dp)
          end if
       end do
    end if

  end subroutine assemble_values

end module transform_structure
