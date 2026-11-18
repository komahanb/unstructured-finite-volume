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

  use view_directed       , only : directed_graph

  implicit none

  private

  public :: transform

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

end module transform_structure
