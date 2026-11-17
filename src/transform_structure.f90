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
  use relation_star_forest, only : star_forest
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
  ! The transfer along a star forest, pi : leaves -> roots, read both
  ! ways: the one map between a level and its blocks, a part and its
  ! whole, the entries and their total. Values are num_components wide
  ! per leaf and per root.
  !
  ! Decomposition pulls a root's value back to its leaves, x_l =
  ! a_l u_pi(l); assembly pushes the leaves' values forward to their
  ! root, u_r = sum over the fibre of b_l x_l. The weights are read
  ! from the field's additivity and the share s_l of each leaf in its
  ! fibre, 1 / multiplicity unless given:
  !
  !      additivity     a_l     b_l     decompose      assemble
  !      intensive      1       s_l     copy           weighted mean
  !      extensive      s_l     1       split          sum
  !
  ! The shares of a fibre sum to one, so assembly after decomposition
  ! is the identity in both rows; swapping a and b is the transpose,
  ! the copy against the sum and the split against the mean.
  !
  !   pi = [1, 1, 2, 2, 2]
  !
  !   leaves   [ a ] [ b ] [ c ] [ d ] [ e ]
  !              \     /     \     |     /
  !   assemble    \   /       \    |    /
  !   roots       [a + b]     [c + d + e]      (/ 2 and / 3, intensive)
  !
  !   roots       [ A ]       [ B ]
  !              +--+--+     +--+--+-----+
  !   decompose  |     |     |     |     |
  !   leaves   [ A ] [ A ] [ B ] [ B ] [ B ]  (/ 2 and / 3, extensive)
  !
  ! coarsen(refine(G)) = G is this map read twice, which is why it is
  ! written once.
  !===================================================================!

  pure subroutine decompose_values(forest, additivity, num_components, roots, leaves, share)

    class(star_forest)   , intent(in)           :: forest
    integer              , intent(in)           :: additivity, num_components
    real(dp)             , intent(in)           :: roots(:)
    real(dp), allocatable, intent(out)          :: leaves(:)
    real(dp)             , intent(in), optional :: share(:)

    integer :: leaf, r, lo, hi

    if (size(roots) /= forest % num_roots() * num_components) then
       error stop 'decompose_values: roots must hold num_roots*num_components values'
    end if
    allocate(leaves(forest % num_leaves() * num_components))

    do leaf = 1, forest % num_leaves()

       ! Each leaf its root's value
       r  = forest % root(leaf)
       lo = (leaf - 1) * num_components
       hi = (r - 1) * num_components
       leaves(lo + 1 : lo + num_components) = roots(hi + 1 : hi + num_components)

       ! An extensive value split by the leaf's share
       if (additivity == ADDITIVITY_EXTENSIVE) then
          if (present(share)) then
             leaves(lo + 1 : lo + num_components) = leaves(lo + 1 : lo + num_components) * share(leaf)
          else
             leaves(lo + 1 : lo + num_components) = leaves(lo + 1 : lo + num_components) &
                  & / real(forest % multiplicity(r), dp)
          end if
       end if

    end do

  end subroutine decompose_values

  !===================================================================!
  ! Assembles the leaves' values onto their roots: the weighted mean of
  ! an intensive field, the sum of an extensive one; a root with no
  ! leaf assembles to zero. The mirror of decompose_values.
  !===================================================================!

  pure subroutine assemble_values(forest, additivity, num_components, leaves, roots, share)

    class(star_forest)   , intent(in)           :: forest
    integer              , intent(in)           :: additivity, num_components
    real(dp)             , intent(in)           :: leaves(:)
    real(dp), allocatable, intent(out)          :: roots(:)
    real(dp)             , intent(in), optional :: share(:)

    integer :: leaf, r, lo, hi

    if (size(leaves) /= forest % num_leaves() * num_components) then
       error stop 'assemble_values: leaves must hold num_leaves*num_components values'
    end if
    allocate(roots(forest % num_roots() * num_components), source=0.0_dp)

    ! Each root the sum of its leaves, weighted by their shares where
    ! the field is intensive and the shares are given
    do leaf = 1, forest % num_leaves()
       r  = forest % root(leaf)
       lo = (leaf - 1) * num_components
       hi = (r - 1) * num_components
       if (additivity == ADDITIVITY_INTENSIVE .and. present(share)) then
          roots(hi + 1 : hi + num_components) = roots(hi + 1 : hi + num_components) &
               & + share(leaf) * leaves(lo + 1 : lo + num_components)
       else
          roots(hi + 1 : hi + num_components) = roots(hi + 1 : hi + num_components) &
               & + leaves(lo + 1 : lo + num_components)
       end if
    end do

    ! The equal shares of an intensive field, the mean of each fibre
    if (additivity == ADDITIVITY_INTENSIVE .and. .not. present(share)) then
       do r = 1, forest % num_roots()
          if (forest % multiplicity(r) > 0) then
             roots((r - 1) * num_components + 1 : r * num_components) = &
                  & roots((r - 1) * num_components + 1 : r * num_components) / real(forest % multiplicity(r), dp)
          end if
       end do
    end if

  end subroutine assemble_values

end module transform_structure
