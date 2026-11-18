!=====================================================================!
! PARTITIONED IMPLICIT PDE TOWER . LEVEL 4 . GRAPH CALCULUS
!
! The level answers one question: WHAT HAPPENS WHEN THE WHOLE GRAPH
! IS INTERPRETED THROUGH THE PARTITION TRANSFORM. This is where the
! production partitioner first appears, and where the words OWNED,
! BORROWED and OVERLAP first mean something:
!
!      GLOBAL   1 -- 2 -- 3 -- 4 -- 5 -- 6
!                          |
!                         cut
!
!      G1  1 -- 2 -- 3 -- (4)        globals [1,2,3,4], borrows 4
!      G2 (3) -- 4 -- 5 -- 6         globals [4,5,6,3], borrows 3
!
! The parentheses are VISIBILITY, not ownership: a borrowed vertex
! is present because a stencil will need to see it, and it belongs
! to the other part.
!
! And the rung's sharpest truth: production's edge ownership is
! read as a CHOICE BETWEEN TWO NAMED POLICIES, not as agreement with
! a single forced law. Level 2 derived both, from the primitive
! facts alone, before any partitioner existed:
!
!      TailOwner = Own^T o Tail : E -> K
!      HeadOwner = Own^T o Head : E -> K
!
! Both are total functions, so both satisfy the reconstruction law
! and neither is singled out by it. They differ on exactly one edge
! here - the crossing edge e3 - and that one edge is what lets this
! level say which policy production implements:
!
!      production(e3) = part1 = TailOwner(e3) /= HeadOwner(e3)
!
! so the conclusion is empirical and specific: PRODUCTION SELECTS
! THE TAIL-BASED POLICY. Not "production satisfies the uniquely
! forced ownership theorem" - there is no such theorem.
!
! This also names an old prose defect exactly. The partitioner's
! comment once described a hybrid - tail owner normally, head owner
! when the tail is borrowed - while the executable behaviour was
! uniformly TailOwner. With both policies in hand that sentence is
! no longer merely wrong; it is wrong in a way this level can spell.
!
! This level is graph-to-graph interpretation ONLY. No field is
! transported here; that is Level 5's mathematics.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

program partitioned_pde_level_4

  use partitioned_pde_assert , only : report, assert_all
  use graph_fractal        , only : graph
  use map_set_representation, only : counted_set_representation
  use map_set        , only : set_map, finite_set
  use map_set_store  , only : set_store
  use view_directed    , only : SIDE_VERTEX, SIDE_EDGE
  use relation_binary  , only : csr_relation
  use view_directed_stored            , only : stored_directed_graph
  use transform_partitioner, only : linear_partitioner
  use chain_carriers_fixture , only : chain_carriers
  use chain_relations_fixture, only : tail_relation, head_relation, &
       &                              own_relation
  use chain_algebra_fixture  , only : derive_tail_owner, derive_head_owner

  implicit none

  type(graph)          :: v, e, k
  type(set_map)          :: sets
  type(csr_relation), target :: tail, head, own
  type(csr_relation)         :: tail_owner, head_owner
  type(stored_directed_graph)         :: g
  type(stored_directed_graph), allocatable :: g1, g2
  integer                    :: nfail

  nfail = 0

  write(*,'(1x,a)') "============================================="
  write(*,'(1x,a)') "partitioned pde tower . level 4 . partition"
  write(*,'(1x,a)') "============================================="

  ! BOTH Level-2 candidate policies, re-derived here so this level
  ! selects between mathematics rather than recalling an observation.
  call chain_carriers(sets, v, e, k)
  tail = tail_relation(e, v, sets)
  head = head_relation(e, v, sets)
  own  = own_relation(k, v, sets)
  tail_owner = derive_tail_owner(tail, own, sets)
  head_owner = derive_head_owner(head, own, sets)

  g = stored_directed_graph(6, tails=[1,2,3,4,5], heads=[2,3,4,5,6])
  call sets % bind(g % vertex_set(), &
       & counted_set_representation(g % num_vertices()))
  call sets % bind(g % edge_set(), &
       & counted_set_representation(g % num_edges()))
  call cut(g1, 1)
  call cut(g2, 2)

  call check_part_identity(g1, 1, nfail)
  call check_part_identity(g2, 2, nfail)
  call check_maps_and_ownership(g1, 1, [1,2,3,4], 4, nfail)
  call check_maps_and_ownership(g2, 2, [4,5,6,3], 3, nfail)
  call check_crossing_edge_presence(nfail)
  call check_production_selects_tail_ownership(nfail)

  call assert_all(nfail, "level 4")

contains

  subroutine cut(part, kpart)

    type(stored_directed_graph), allocatable, intent(out) :: part
    integer                  , intent(in)  :: kpart

    type(linear_partitioner) :: p

    p = linear_partitioner(num_parts=2, part=kpart)
    call p % partition_graph(g, part)

  end subroutine cut

  subroutine check_part_identity(part, kpart, nfail)

    class(stored_directed_graph), intent(in) :: part
    integer     , intent(in)    :: kpart
    integer     , intent(inout) :: nfail

    character(len=1) :: tag
    type(finite_set) :: share

    write(tag,'(i1)') kpart

    share = part % share(SIDE_VERTEX)
    call report(share % is_shared() .and. &
         &      part % num_parts() .eq. 2 .and. &
         &      part % id() .eq. kpart, &
         & "G" // tag // " is part " // tag // " of two", &
         & nfail)

  end subroutine check_part_identity

  !===================================================================!
  ! The maps, and the distinction the whole tower rests on: a part
  ! HOLDS members it does not OWN. The owned, borrowed and overlap
  ! subsets are declared here from the share's owners, as
  ! subobjects of the part's own vertex carrier: the directed view
  ! no longer declares them (bff4a06).
  !===================================================================!

  subroutine check_maps_and_ownership(part, kpart, globals, &
       & halo_global_index, nfail)

    class(stored_directed_graph), intent(in) :: part
    integer     , intent(in)    :: kpart, globals(:), halo_global_index
    integer     , intent(inout) :: nfail

    type(graph) :: owned, halo, overlap
    type(set_store)  :: subsets
    character(len=1) :: tag
    integer          :: i
    logical          :: satisfied
    type(finite_set) :: share
    integer, allocatable :: whole_vertex(:), owner(:)

    write(tag,'(i1)') kpart

    ! Each local vertex's whole vertex and owner, read once
    share        = part % share(SIDE_VERTEX)
    whole_vertex = share % whole_members()
    owner        = share % owners(part % id())

    satisfied = part % num_vertices() .eq. size(globals)
    do i = 1, min(part % num_vertices(), size(globals))
       satisfied = satisfied .and. (whole_vertex(i) .eq. globals(i))
    end do
    call report(satisfied, &
         & "G" // tag // "'s local-to-global map is exactly as " // &
         & "declared - local order is not global order", nfail)

    satisfied = .true.
    do i = 1, part % num_vertices()
       if (whole_vertex(i) .eq. halo_global_index) then
          satisfied = satisfied .and. (owner(i) .ne. kpart)
       else
          satisfied = satisfied .and. (owner(i) .eq. kpart)
       end if
    end do
    call report(satisfied, &
         & "G" // tag // " owns every local vertex but the one it " // &
         & "borrows: PRESENCE IS NOT OWNERSHIP", nfail)

    call subsets % bind(part % vertex_set(), &
         & counted_set_representation(part % num_vertices()))
    call subsets % declare_subobject(owned, &
         & owner_selected(owner, kpart, .true.), &
         & 'owned_vertices', part % vertex_set())
    call subsets % declare_subobject(halo, &
         & owner_selected(owner, kpart, .false.), &
         & 'borrowed_vertices', part % vertex_set())
    call subsets % declare_subobject(overlap, &
         & [owner_selected(owner, kpart, .true.), &
         &  owner_selected(owner, kpart, .false.)], &
         & 'overlap_vertices', part % vertex_set())
    call report(subsets % num_members_of(owned) .eq. 3 .and. subsets % num_members_of(halo) .eq. 1 &
         & .and. subsets % num_members_of(overlap) .eq. part % num_vertices(), &
         & "G" // tag // ": three owned, one borrowed, and the " // &
         & "overlap is the whole local carrier", nfail)

    satisfied = .false.
    do i = 1, part % num_vertices()
       if (subsets % has(halo, i)) then
          satisfied = whole_vertex(i) .eq. halo_global_index
       end if
    end do
    call report(satisfied, &
         & "G" // tag // " borrows global vertex " // &
         & achar(48 + halo_global_index) // ", and only that one", &
         & nfail)

  end subroutine check_maps_and_ownership

  ! The local vertices whose owner is this part (owned) or is not
  ! (borrowed), in local order.
  function owner_selected(owner, kpart, owned) result(members)

    integer                 , intent(in) :: owner(:)
    integer                 , intent(in) :: kpart
    logical                 , intent(in) :: owned
    integer, allocatable :: members(:)

    integer :: i

    allocate(members(0))
    do i = 1, size(owner)
       if ((owner(i) .eq. kpart) .eqv. owned) then
          members = [members, i]
       end if
    end do

  end function owner_selected

  subroutine check_crossing_edge_presence(nfail)

    integer, intent(inout) :: nfail

    call report(contains_global_edge(g1, 3) .and. contains_global_edge(g2, 3), &
         & "the crossing edge e3 = 3->4 is PRESENT in both parts", &
         & nfail)
    call report(.not. contains_global_edge(g2, 1) .and. &
         &      .not. contains_global_edge(g1, 5), &
         & "while e1 and e5 each live in one part only", nfail)

  end subroutine check_crossing_edge_presence

  !===================================================================!
  ! THE rung's selection: production's ownership read against BOTH
  ! Level-2 candidate policies, edge for edge. Agreement with
  ! TailOwner alone is what identifies the policy; agreement with
  ! "some total function" would identify nothing.
  !===================================================================!

  subroutine check_production_selects_tail_ownership(nfail)

    integer, intent(inout) :: nfail

    integer :: ge, produced
    logical :: satisfied

    satisfied = .true.
    do ge = 1, 5
       produced = owner_of_global_edge(g1, ge)
       if (produced .eq. 0) produced = owner_of_global_edge(g2, ge)
       satisfied = satisfied .and. (produced .ne. 0)
       satisfied = satisfied .and. tail_owner % has([ge, produced])
    end do
    call report(satisfied, &
         & "every edge_owner_part production reports agrees with " // &
         & "TailOwner = Own^T o Tail, edge for edge", nfail)

    ! The crossing edge is the whole discriminator: it is the only
    ! place the two policies differ, so it is the only place
    ! production can be caught choosing.
    call report(owner_of_global_edge(g1, 3) .eq. 1 .and. &
         &      owner_of_global_edge(g2, 3) .eq. 1 .and. &
         &      tail_owner % has([3, 1]), &
         & "both parts report the crossing edge as part1's, and so " // &
         & "does TailOwner(e3)", nfail)

    call report(head_owner % has([3, 2]) .and. &
         &      .not. head_owner % has([3, 1]) .and. &
         &      owner_of_global_edge(g1, 3) .ne. 2 .and. &
         &      owner_of_global_edge(g2, 3) .ne. 2, &
         & "while HeadOwner(e3) = part2, which production does NOT " // &
         & "report: PRODUCTION SELECTS THE TAIL-BASED POLICY", nfail)

  end subroutine check_production_selects_tail_ownership

  logical function contains_global_edge(part, ge)

    class(stored_directed_graph), intent(in) :: part
    integer     , intent(in) :: ge

    type(finite_set) :: share

    share = part % share(SIDE_EDGE)
    contains_global_edge = any(share % whole_members() .eq. ge)

  end function contains_global_edge

  integer function owner_of_global_edge(part, ge)

    class(stored_directed_graph), intent(in) :: part
    integer     , intent(in) :: ge

    integer, allocatable :: whole_edge(:), owner(:)
    type(finite_set)     :: share
    integer              :: i

    share      = part % share(SIDE_EDGE)
    whole_edge = share % whole_members()
    owner      = share % owners(part % id())
    owner_of_global_edge = 0
    do i = 1, size(whole_edge)
       if (whole_edge(i) .eq. ge) owner_of_global_edge = owner(i)
    end do

  end function owner_of_global_edge

end program partitioned_pde_level_4
