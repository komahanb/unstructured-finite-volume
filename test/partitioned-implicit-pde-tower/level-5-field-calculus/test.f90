!=====================================================================!
! PARTITIONED IMPLICIT PDE TOWER . LEVEL 5 . FIELD CALCULUS
!
! The level answers one question: HOW DO VALUES MOVE BETWEEN THE
! WHOLE AND ITS PART CARRIERS. Level 4 established what the parts
! ARE; this level establishes what may be read from them and what
! may be written back:
!
!      READ DOMAIN           = overlap  (owned union borrowed)
!      WRITE-BACK AUTHORITY  = owned
!
! A full global field becomes a FULL field on each part's whole
! vertex carrier - borrowed member included - because that is the
! shape a stencil will need one level above. But assembling a part
! home contributes only what that part OWNS, so the two
! contributions tile the whole exactly and no borrowed copy is
! counted twice.
!
! The same law is checked on edges, where it bites hardest: the
! crossing edge e3 lives in both parts, and an edge probe must
! come home unchanged - contributing 30 once, not twice, not never.
!
! Level 2 derived WHY that works, and the reason is narrower than
! it looks: the selected ownership policy is a TOTAL, SINGLE-VALUED
! map E -> K, so each edge answers exactly once. That property, not
! the tail anchor specifically, is what reconstruction needs -
! HeadOwner has it too. Level 4 then found which policy production
! actually selected (the tail-based one), and this level confirms
! the field machinery honours production's selection operationally.
!
! No operator appears here. Values move; nothing is computed.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

program partitioned_pde_level_5

  use iso_fortran_env  , only : dp => REAL64
  use partitioned_pde_assert, only : report, assert_all
  use partitioned_pde_assert, only : NV, NE, Q_EXACT
  use graph_fractal        , only : graph
  use map_set_representation, only : counted_set_representation, &
       & listed_set_representation
  use map_set_store  , only : set_store
  use view_directed, only : SIDE_VERTEX, SIDE_EDGE
  use field_calculus, only : field
  use view_directed_stored      , only : stored_directed_graph
  use field_stored, only : stored_field
  use transform_partitioner, only : linear_partitioner
  use transform_correspondence, only : assembly, disassembly
  use relation_correspondence , only : many_to_one
  use map_set                 , only : finite_set

  implicit none

  type(stored_directed_graph)        :: g
  type(stored_directed_graph), allocatable :: g1, g2
  integer                   :: nfail
  type(set_store)     :: sets

  nfail = 0

  write(*,'(1x,a)') "============================================="
  write(*,'(1x,a)') "partitioned pde tower . level 5 . fields"
  write(*,'(1x,a)') "============================================="

  g = stored_directed_graph(NV, tails=[1,2,3,4,5], heads=[2,3,4,5,6])
  call sets % bind(g % vertex_set(), &
       & counted_set_representation(g % num_vertices()))
  call sets % bind(g % edge_set(), &
       & counted_set_representation(g % num_edges()))
  call cut(g1, 1)
  call cut(g2, 2)

  call check_edge_assembly_law(nfail)
  call check_vertex_transport(nfail)
  call check_vertex_round_trip(nfail)
  call check_proper_subset_transport(nfail)

  call assert_all(nfail, "level 5")

contains
  !===================================================================!
  ! One part, cut from the global graph by the production rule.
  !===================================================================!

  subroutine cut(part, kpart)

    type(stored_directed_graph), allocatable, intent(out) :: part
    integer                  , intent(in)  :: kpart

    type(linear_partitioner) :: p

    p = linear_partitioner(num_parts=2, part=kpart)
    call p % partition_graph(g, part)

    ! A part is a NEW graph, so its carriers are new declared domains
    ! and must be described before anything is seated on them.
    call sets % bind(part % vertex_set(), &
         & counted_set_representation(part % num_vertices()))
    call sets % bind(part % edge_set(), &
         & counted_set_representation(part % num_edges()))

  end subroutine cut
  !===================================================================!
  ! THE LAW, imposed before any inspection: partition an edge probe
  ! to both parts, assemble each home, and the sum must be the probe
  ! EXACTLY. The crossing edge must contribute 30 once - not twice,
  ! not never. This is what makes an edge owner canonical; the
  ! ownership arrays are consulted afterwards, to document.
  !===================================================================!

  subroutine check_edge_assembly_law(nfail)

    integer, intent(inout) :: nfail

    real(dp), parameter :: test_field(NE) = &
         & [10.0_dp, 20.0_dp, 30.0_dp, 40.0_dp, 50.0_dp]
    type(stored_field)           :: z
    real(dp), allocatable :: total(:), computed_values(:)

    z = stored_field('edge probe', g % edge_set(), g % num_edges())
    call z % set_real_vector(test_field)

    allocate(total(NE))
    total = 0.0_dp
    call add_round_trip(z, 1, total)
    call add_round_trip(z, 2, total)

    call report(maxval(abs(total - test_field)) < 1.0d-13, &
         & "every global edge is assembled exactly once: the probe " // &
         & "returns unchanged", nfail)
    call report(abs(total(3) - 30.0_dp) < 1.0d-13, &
         & "and the CROSSING edge contributes 30 exactly once - " // &
         & "not doubled, not lost", nfail)

    ! The same law for a full vertex probe.
    deallocate(total)
    allocate(total(NV))
    total = 0.0_dp
    z = stored_field('vertex probe', g % vertex_set(), g % num_vertices())
    call z % set_real_vector(Q_EXACT)
    call add_round_trip(z, 1, total)
    call add_round_trip(z, 2, total)
    call report(maxval(abs(total - Q_EXACT)) < 1.0d-13, &
         & "and every global vertex likewise, borrowed copies " // &
         & "notwithstanding", nfail)

    if (allocated(computed_values)) deallocate(computed_values)

  end subroutine check_edge_assembly_law
  !===================================================================!
  ! A FULL global vertex field becomes a FULL overlap field on each
  ! part - values read by GLOBAL member, never by position.
  !===================================================================!

  subroutine check_vertex_transport(nfail)

    integer, intent(inout) :: nfail

    type(stored_field) :: q

    q = stored_field('q star', g % vertex_set(), g % num_vertices())
    call q % set_real_vector(Q_EXACT)

    call check_one_transport(q, g1, 1, [1,2,3,4], &
         & [1.0_dp, 2.0_dp, 4.0_dp, 7.0_dp], nfail)
    call check_one_transport(q, g2, 2, [4,5,6,3], &
         & [7.0_dp, 11.0_dp, 16.0_dp, 4.0_dp], nfail)

  end subroutine check_vertex_transport
  subroutine check_one_transport(q, part, k, globals, expect, nfail)

    type(stored_field)      , intent(in)    :: q
    class(stored_directed_graph), intent(in) :: part
    integer          , intent(in)    :: k, globals(:)
    real(dp)         , intent(in)    :: expect(:)
    integer          , intent(inout) :: nfail

    type(disassembly)               :: disassemble
    class(field), allocatable :: pd
    type(graph)  :: dom
    type(graph)               :: pvs
    type(finite_set)                :: share
    real(dp), allocatable           :: v(:)
    integer , allocatable           :: whole_vertex(:)
    character(len=1)                :: tag
    integer                         :: i
    logical                         :: satisfied

    write(tag,'(i1)') k

    ! The data is transported onto THIS part, along the share of the
    ! whole that THIS part's vertices are - ONE SHARE PER PART, read
    ! from the part, never from whichever was cut last.
    call disassemble % copy(q, into=pd, connectivity=part_in_whole(part, SIDE_VERTEX))

    dom = pd % domain()
    pvs = part % vertex_set()
    call report(dom % same_as(pvs) .and. sets % num_members_of(dom) .eq. 4, &
         & "q" // tag // " is defined on G" // tag // "'s whole vertex " // &
         & "carrier: a full field becomes a full OVERLAP field", &
         & nfail)

    call pd % real_vector(v)
    share        = part % share(SIDE_VERTEX)
    whole_vertex = share % whole_members()
    satisfied = .true.
    do i = 1, size(globals)
       satisfied = satisfied .and. (whole_vertex(i) .eq. globals(i))
       satisfied = satisfied .and. (abs(v(i) - expect(i)) < 1.0d-13)
    end do
    call report(satisfied, &
         & "and carries the right value at every GLOBAL member it " // &
         & "holds", nfail)

  end subroutine check_one_transport
  !===================================================================!
  ! Assemble each part's field home: each contributes only what it
  ! OWNS, and the two together are exactly q* - no borrowed value
  ! counted twice, none dropped.
  !===================================================================!

  subroutine check_vertex_round_trip(nfail)

    integer, intent(inout) :: nfail

    type(stored_field)           :: q
    real(dp)              :: from1(NV), from2(NV), total(NV)

    q = stored_field('q star', g % vertex_set(), g % num_vertices())
    call q % set_real_vector(Q_EXACT)

    from1 = 0.0_dp
    from2 = 0.0_dp
    call add_round_trip(q, 1, from1)
    call add_round_trip(q, 2, from2)

    call report(abs(from1(1) - 1.0_dp) < 1.0d-13 .and. &
         &      abs(from1(3) - 4.0_dp) < 1.0d-13 .and. &
         &      abs(from1(4)) < 1.0d-13, &
         & "part 1 contributes globals 1,2,3 and NOTHING at 4 - its " // &
         & "borrowed copy stays home", nfail)
    call report(abs(from2(4) - 7.0_dp) < 1.0d-13 .and. &
         &      abs(from2(6) - 16.0_dp) < 1.0d-13 .and. &
         &      abs(from2(3)) < 1.0d-13, &
         & "part 2 contributes globals 4,5,6 and nothing at 3", nfail)

    total = from1 + from2
    call report(maxval(abs(total - Q_EXACT)) < 1.0d-13, &
         & "and their sum is q* exactly: owned contributions tile " // &
         & "the whole", nfail)

  end subroutine check_vertex_round_trip
  !===================================================================!
  ! A PROPER global subset, declared out of global order, survives
  ! the same road: each part receives only the members it can see,
  ! read through local_index, and the assembled pieces recover S
  ! extensionally. Transformed subsets are not asked to keep S's
  ! identity token - only its members and values.
  !===================================================================!

  subroutine check_proper_subset_transport(nfail)

    integer, intent(inout) :: nfail

    type(graph)               :: vs
    type(graph)                :: s
    type(stored_field)                     :: d
    type(linear_partitioner)               :: p
    type(stored_directed_graph), allocatable :: part
    class(field), allocatable :: pd, fd
    type(graph)  :: dom
    type(finite_set)                :: share
    real(dp), allocatable           :: v(:)
    integer , allocatable           :: mem(:), whole_vertex(:)
    real(dp)                        :: total(NV)
    integer                         :: k, i, gm
    logical                         :: satisfied, represented(NV)

    vs = g % vertex_set()
    call s % declare()      ! non-global order
    call sets % bind(s, listed_set_representation([6, 3, 4]))
    call sets % name(s, 'subset probe')
    call sets % include_in(s, vs)
    d = stored_field('subset probe', s, 3)
    call d % set_real_vector([600.0_dp, 300.0_dp, 400.0_dp])

    call report(abs(600.0_dp - value_at(sets, d, s, 6)) < 1.0d-13 .and. &
         &      abs(300.0_dp - value_at(sets, d, s, 3)) < 1.0d-13, &
         & "S = {6,3,4} carries its values in DECLARATION order", &
         & nfail)

    total = 0.0_dp
    represented  = .false.
    do k = 1, 2
       p = linear_partitioner(num_parts=2, part=k)
       call p % partition_graph(g, part)
       if (allocated(pd)) deallocate(pd)
       call restricted_subset(part, d, pd)

       ! Each part receives only the members it can see.
       dom = pd % domain()
       share        = part % share(SIDE_VERTEX)
       whole_vertex = share % whole_members()
       satisfied = .true.
       do i = 1, part % num_vertices()
          if (sets % has(dom, i)) then
             gm = whole_vertex(i)
             satisfied = satisfied .and. (gm .eq. 6 .or. gm .eq. 3 .or. gm .eq. 4)
             represented(gm) = .true.
          end if
       end do
       call report(satisfied, &
            & "the transported piece holds only members of S that " // &
            & "this part can see", nfail)

       ! The assembled piece is a proper SUBOBJECT of the global
       ! carrier, so its storage is its own - read every value
       ! through the assembled domain's own local_index.
       if (allocated(fd)) deallocate(fd)
       call assembled_subset(part, pd, fd)
       dom = fd % domain()
       call fd % real_vector(v)
       call report(sets % subobject_of(dom, vs), &
            & "the assembled piece embeds in the global vertex " // &
            & "carrier", nfail)
       call sets % members_of(dom, mem)
       do i = 1, size(mem)
          total(mem(i)) = total(mem(i)) + v(sets % index_in(dom, mem(i)))
       end do
    end do

    call report(represented(3) .and. represented(4) .and. represented(6), &
         & "and between them the parts saw all three members", nfail)

    call report(abs(total(6) - 600.0_dp) < 1.0d-13 .and. &
         &      abs(total(3) - 300.0_dp) < 1.0d-13 .and. &
         &      abs(total(4) - 400.0_dp) < 1.0d-13 .and. &
         &      abs(total(1)) < 1.0d-13 .and. &
         &      abs(total(2)) < 1.0d-13 .and. &
         &      abs(total(5)) < 1.0d-13, &
         & "the assembled pieces recover S extensionally, values " // &
         & "and absences alike", nfail)

  end subroutine check_proper_subset_transport
  !===================================================================!
  ! Helpers - each composed locally from the production API.
  !===================================================================!

  ! Partition d to part k, assemble it into the whole, add it to total. The
  ! side is the one whose carrier the field is defined on.
  subroutine add_round_trip(d, k, total)

    type(stored_field)        , intent(in)    :: d
    integer            , intent(in)    :: k
    real(dp)           , intent(inout) :: total(:)

    type(linear_partitioner)               :: p
    type(disassembly)                      :: disassemble
    type(assembly)                         :: assemble
    type(stored_directed_graph), allocatable :: part
    class(field), allocatable :: pd, fd
    type(graph)                     :: dom
    real(dp), allocatable           :: v(:)
    integer                         :: side

    dom  = d % domain()
    side = merge(SIDE_VERTEX, SIDE_EDGE, dom % same_as(g % vertex_set()))
    p = linear_partitioner(num_parts=2, part=k)
    call p % partition_graph(g, part)
    call disassemble % copy(d, into=pd, connectivity=part_in_whole(part, side))
    call assemble % mean(pd, into=fd, connectivity=part_in_whole(part, side), &
         & proportions=owned_proportions(part, side))
    call fd % real_vector(v)
    total = total + v(1:size(total))

  end subroutine add_round_trip

  ! The many-to-one of a part's members on a side to the whole's,
  ! read from the part's own share
  function part_in_whole(part, side) result(along)

    class(stored_directed_graph), intent(in) :: part
    integer              , intent(in) :: side
    type(many_to_one)                 :: along

    type(finite_set) :: share

    share = part % share(side)
    along = many_to_one(of=share % whole_members(), from=share, to=part % whole(side))

  end function part_in_whole

  ! A field on the part's members, one where the part owns the member
  ! and zero at a borrowed copy: the proportions of the assembly
  function owned_proportions(part, side) result(owned)

    class(stored_directed_graph), intent(in) :: part
    integer              , intent(in) :: side
    type(stored_field)                :: owned

    type(finite_set) :: share

    share = part % share(side)
    owned = stored_field('owned', share % identity(), share % num_members())
    call owned % set_real_vector(merge(1.0_dp, 0.0_dp, share % owners(part % id()) == part % id()))

  end function owned_proportions

  ! Restricts a field on a subset of the whole's vertices to the part:
  ! the part's vertices whose whole vertex the subset has, declared a
  ! subobject of the part's carrier, each value copied from its place
  ! in the subset
  subroutine restricted_subset(part, d, pd)

    class(stored_directed_graph), intent(in) :: part
    class(field)             , intent(in)    :: d
    class(field), allocatable, intent(inout) :: pd

    type(disassembly)    :: disassemble
    type(finite_set)     :: share
    type(graph)          :: dom, sp
    integer, allocatable :: whole_vertex(:), part_members(:), position_of(:)
    integer              :: l, n

    ! The part's vertices the subset names, each with its place in it
    dom          = d % domain()
    share        = part % share(SIDE_VERTEX)
    whole_vertex = share % whole_members()
    allocate(part_members(size(whole_vertex)), position_of(size(whole_vertex)))
    n = 0
    do l = 1, size(whole_vertex)
       if (.not. sets % has(dom, whole_vertex(l))) cycle
       n = n + 1
       part_members(n) = l
       position_of(n)  = sets % index_in(dom, whole_vertex(l))
    end do

    ! A new subset of the part's carrier, under the subset's label, and
    ! the values copied along the correspondence onto it
    call sets % declare_subobject(sp, part_members(1:n), sets % label_of(dom), part % vertex_set())
    call disassemble % copy(d, into=pd, connectivity=many_to_one(of=position_of(1:n), &
         & from=finite_set(sp, n), to=finite_set(dom, d % num_entries())))

  end subroutine restricted_subset

  ! Assembles a field on a subset of the part's vertices into the whole: its
  ! owned members alone, declared a subobject of the whole's carrier by
  ! their whole vertices, each value copied from its place in the part
  subroutine assembled_subset(part, pd, fd)

    class(stored_directed_graph), intent(in) :: part
    class(field)             , intent(in)    :: pd
    class(field), allocatable, intent(inout) :: fd

    type(disassembly)    :: disassemble
    type(finite_set)     :: share
    type(graph)          :: dom, sg
    integer, allocatable :: whole_vertex(:), owner(:), global_members(:), origin(:)
    integer              :: l, at, n

    ! The owned members of the subset, each with its whole vertex
    dom          = pd % domain()
    share        = part % share(SIDE_VERTEX)
    whole_vertex = share % whole_members()
    owner        = share % owners(part % id())
    allocate(global_members(pd % num_entries()), origin(pd % num_entries()))
    n = 0
    do l = 1, pd % num_entries()
       at = sets % member_of(dom, l)
       if (owner(at) /= part % id()) cycle
       n = n + 1
       global_members(n) = whole_vertex(at)
       origin(n)         = l
    end do

    ! A new subset of the whole's carrier, and the owned values copied
    ! onto it
    call sets % declare_subobject(sg, global_members(1:n), sets % label_of(dom), g % vertex_set())
    call disassemble % copy(pd, into=fd, connectivity=many_to_one(of=origin(1:n), &
         & from=finite_set(sg, n), to=finite_set(dom, pd % num_entries())))

  end subroutine assembled_subset
  real(dp) function value_at(sets, d, dom, member)

    type(set_store)  , intent(in) :: sets
    type(stored_field)    , intent(in) :: d
    type(graph), intent(in) :: dom
    integer        , intent(in) :: member

    real(dp), allocatable :: v(:)

    call d % real_vector(v)
    value_at = v(sets % index_in(dom, member))

  end function value_at
end program partitioned_pde_level_5
