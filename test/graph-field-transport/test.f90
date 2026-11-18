!=====================================================================!
! The domain-transport suite (phase 5B acceptance): partition and
! assembly must transport FIELD DOMAINS, not merely values. A six-cell
! chain is cut linearly in two, so carrier identities differ, part
! numbering differs from global numbering, and shared members
! exist across the cut. Five laws, both families:
!
!      full vertex . full edge . proper vertex subset {6,3,1} .
!      proper edge subset {5,3,2} . empty subsets
!
! Proper subsets are declared in NONNUMERIC order with num_components=2, so
! domain indexing and component indexing are tested at once, and
! every value is read through index_in - never by assuming
! member equals position. Transported subobjects are NEW
! declarations: the round trip is extensional - same global
! ambient, same members, same values by member - never same token.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

program test_graph_field_transport

  use iso_fortran_env        , only : dp => REAL64
  use graph_fractal           , only : graph
  use map_set_representation, only : counted_set_representation, &
       & listed_set_representation
  use map_set_store     , only : set_store
  use view_directed    , only : SIDE_VERTEX, SIDE_EDGE
  use field_calculus   , only : field
  use view_directed_stored            , only : stored_directed_graph
  use field_stored      , only : stored_field
  use transform_partitioner, only : linear_partitioner
  use relation_correspondence, only : correspondence, one_to_one, many_to_one, one_to_many, many_to_many
  use map_set, only : finite_set
  use transform_correspondence, only : correspondence_transfer, disassembly, assembly
  use field_calculus   , only : ADDITIVITY_INTENSIVE, ADDITIVITY_EXTENSIVE
  implicit none

  type(stored_directed_graph) :: g
  integer            :: nfail

  nfail = 0
  write(*,'(1x,a)') "============================================="
  write(*,'(1x,a)') "graph field transport suite (phase 5B)"
  write(*,'(1x,a)') "============================================="

  g = stored_directed_graph(6, tails=[1,2,3,4,5], heads=[2,3,4,5,6])

  call check_full(.true. , 6, nfail)
  call check_full(.false., 5, nfail)
  call check_proper(.true. , [6, 3, 1], nfail)
  call check_proper(.false., [5, 3, 2], nfail)
  call check_empty(.true. , nfail)
  call check_empty(.false., nfail)
  call check_transfer_laws(nfail)
  call check_correspondence_kinds(nfail)

  write(*,'(1x,a)') "============================================="
  if (nfail .eq. 0) then
     write(*,'(1x,a)') "all transport checks passed"
  else
     error stop
  end if

contains

  subroutine report(passed, label, nfail)
    logical, intent(in) :: passed
    character(len=*), intent(in) :: label
    integer, intent(inout) :: nfail
    if (passed) then
       write(*,'(1x,a,a)') "PASS : ", label
    else
       write(*,'(1x,a,a)') "FAIL : ", label
       nfail = nfail + 1
    end if
  end subroutine report

  function family(v) result(s)
    logical, intent(in) :: v
    character(len=6) :: s
    if (v) then; s = 'vertex'; else; s = 'edge  '; end if
  end function family

  ! The side of a family: the vertices or the edges
  integer function side_of(verts)
    logical, intent(in) :: verts
    side_of = merge(SIDE_VERTEX, SIDE_EDGE, verts)
  end function side_of

  !===================================================================!
  ! Restricts a field on the whole, or on a subset of it, to a part:
  ! of a full field, each part member its whole member's value, copied
  ! along the part's share of the whole; of a subset, the part members
  ! whose whole member it has, declared a new subset of the part's
  ! carrier, each value copied from its place in the subset
  !===================================================================!

  subroutine restricted(part, side, d, sets, pd)

    class(stored_directed_graph), intent(in) :: part
    integer                  , intent(in)    :: side
    class(field)             , intent(in)    :: d
    type(set_store)          , intent(inout) :: sets
    class(field), allocatable, intent(out)   :: pd

    type(disassembly)    :: disassemble
    type(finite_set)     :: share, whole
    type(graph)          :: dom, sp
    integer, allocatable :: members(:), part_members(:), position_of(:)
    integer              :: l, n

    ! A full field moves along the share of the whole
    share = part % share(side)
    whole = part % whole(side)
    dom   = d % domain()
    if (dom % same_as(whole % identity())) then
       call disassemble % copy(d, into=pd, connectivity=part_in_whole(part, side))
       return
    end if

    ! Of a subset, the part members it names, each with its place in it
    members = share % whole_members()
    allocate(part_members(size(members)), position_of(size(members)))
    n = 0
    do l = 1, size(members)
       if (.not. sets % has(dom, members(l))) cycle
       n = n + 1
       part_members(n) = l
       position_of(n)  = sets % index_in(dom, members(l))
    end do

    ! A new subset of the part's carrier, its values copied from the subset
    call sets % declare_subobject(sp, part_members(1:n), sets % label_of(dom), share % identity())
    call disassemble % copy(d, into=pd, connectivity=many_to_one(of=position_of(1:n), &
         & from=finite_set(sp, n), to=finite_set(dom, d % num_entries())))

  end subroutine restricted

  !===================================================================!
  ! Assembles a part's field into the whole: of a full field, the mean
  ! along the share with proportion one where the part owns a member
  ! and zero at a halo copy; of a subset, its owned members, declared a
  ! new subset of the whole's carrier by their whole members, each
  ! value copied from its place in the part's subset
  !===================================================================!

  subroutine assembled(part, side, pd, sets, fd)

    class(stored_directed_graph), intent(in) :: part
    integer                  , intent(in)    :: side
    class(field)             , intent(in)    :: pd
    type(set_store)          , intent(inout) :: sets
    class(field), allocatable, intent(out)   :: fd

    type(assembly)       :: assemble
    type(disassembly)    :: disassemble
    type(finite_set)     :: share, whole
    type(graph)          :: dom, sg
    integer, allocatable :: members(:), owner_of(:), in_whole(:), origin(:)
    integer              :: l, at, n

    ! A full field: the mean of the owned copies along the share
    share = part % share(side)
    whole = part % whole(side)
    dom   = pd % domain()
    if (dom % same_as(share % identity())) then
       call assemble % mean(pd, into=fd, connectivity=part_in_whole(part, side), &
            & proportions=owned_proportions(part, side))
       return
    end if

    ! Of a subset, the members this part owns, each with its place in it
    members = share % whole_members()
    owner_of = share % owners(part % id())
    allocate(in_whole(pd % num_entries()), origin(pd % num_entries()))
    n = 0
    do l = 1, pd % num_entries()
       at = sets % member_of(dom, l)
       if (owner_of(at) /= part % id()) cycle
       n = n + 1
       in_whole(n) = members(at)
       origin(n)        = l
    end do

    ! A new subset of the whole's carrier, its values copied from the part's
    call sets % declare_subobject(sg, in_whole(1:n), sets % label_of(dom), whole % identity())
    call disassemble % copy(pd, into=fd, connectivity=many_to_one(of=origin(1:n), &
         & from=finite_set(sg, n), to=finite_set(dom, pd % num_entries())))

  end subroutine assembled

  !===================================================================!
  ! Returns the many-to-one of a part's members on a side to the
  ! whole's: each member's image its whole member
  !===================================================================!

  function part_in_whole(part, side) result(along)

    class(stored_directed_graph), intent(in) :: part
    integer              , intent(in) :: side
    type(many_to_one)                 :: along

    type(finite_set) :: share

    share = part % share(side)
    along = many_to_one(of=share % whole_members(), from=share, to=part % whole(side))

  end function part_in_whole

  !===================================================================!
  ! Returns the proportions of a part's members on a side: one where
  ! the part owns the member and zero at a halo copy
  !===================================================================!

  function owned_proportions(part, side) result(owned)

    class(stored_directed_graph), intent(in) :: part
    integer              , intent(in) :: side
    type(stored_field)                :: owned

    type(finite_set) :: share

    share = part % share(side)
    owned = stored_field('proportions', share % identity(), share % num_members())
    call owned % set_real_vector(merge(1.0_dp, 0.0_dp, share % owners(part % id()) == part % id()))

  end function owned_proportions

  !===================================================================!
  ! Full fields: the established law - the two assembled owned
  ! contributions sum back to the whole.
  !===================================================================!

  subroutine check_full(verts, n, nfail)

    logical, intent(in)    :: verts
    integer, intent(in)    :: n
    integer, intent(inout) :: nfail

    type(stored_field)                     :: d
    type(linear_partitioner)               :: p
    type(stored_directed_graph), allocatable :: part
    class(field), allocatable :: pd, fd
    type(set_store)                 :: sets
    real(dp), allocatable           :: v(:)
    real(dp)                        :: total(n)
    integer                         :: k, i

    if (verts) then
       call sets % bind(g % vertex_set(), &
            & counted_set_representation(g % num_vertices()))
       d = stored_field('q', g % vertex_set(), g % num_vertices())
    else
       call sets % bind(g % edge_set(), &
            & counted_set_representation(g % num_edges()))
       d = stored_field('q', g % edge_set(), g % num_edges())
    end if
    call d % set_real_vector([(10.0_dp * i, i = 1, n)])

    total = 0.0_dp
    do k = 1, 2
       p = linear_partitioner(num_parts=2, part=k)
       call p % partition_graph(g, part)
       call sets % bind(part % vertex_set(), &
            & counted_set_representation(part % num_vertices()))
       call sets % bind(part % edge_set(), &
            & counted_set_representation(part % num_edges()))
       call restricted(part, side_of(verts), d, sets, pd)
       call assembled(part, side_of(verts), pd, sets, fd)
       call fd % real_vector(v)
       total = total + v(1:n)
    end do
    call report(all(abs(total - [(10.0_dp * i, i = 1, n)]) < 1.0d-13), &
         & "a full " // family(verts) // " field survives the round trip", &
         & nfail)

  end subroutine check_full

  !===================================================================!
  ! Proper subsets, nonnumeric order, two components: partitioned
  ! pieces are subobjects of the part carriers; assembled pieces
  ! are subobjects of the global carrier; their disjoint union by
  ! member reconstructs the source, values through index_in.
  !===================================================================!

  subroutine check_proper(verts, subset_members, nfail)

    logical, intent(in)    :: verts
    integer, intent(in)    :: subset_members(:)
    integer, intent(inout) :: nfail

    type(graph)                 :: carrier, s
    type(set_store)                 :: sets
    type(stored_field)                     :: d
    type(linear_partitioner)               :: p
    type(stored_directed_graph), allocatable :: part
    class(field), allocatable :: pd, fd
    type(graph)                 :: dp_, dg
    real(dp), allocatable           :: sv(:), v(:)
    integer, allocatable            :: mem(:)
    integer                         :: k, i, c, m, counted(size(subset_members))
    logical                         :: passed, passed_part

    if (verts) then
       carrier = g % vertex_set()
       call sets % bind(carrier, counted_set_representation(g % num_vertices()))
    else
       carrier = g % edge_set()
       call sets % bind(carrier, counted_set_representation(g % num_edges()))
    end if

    ! The chosen members are a new declared set, a subobject of the
    ! carrier: identity, extension and embedding together.
    call sets % declare_subobject(s, subset_members, 'chosen', carrier)

    d = stored_field('q', s, size(subset_members), num_components=2)

    allocate(sv(2 * size(subset_members)))
    do i = 1, size(subset_members)
       sv(2 * i - 1) = 10.0_dp * subset_members(i) + 1.0_dp
       sv(2 * i)     = 10.0_dp * subset_members(i) + 2.0_dp
    end do
    call d % set_real_vector(sv)

    counted = 0
    passed   = .true.
    passed_part  = .true.
    do k = 1, 2
       p = linear_partitioner(num_parts=2, part=k)
       call p % partition_graph(g, part)
       call sets % bind(part % vertex_set(), &
            & counted_set_representation(part % num_vertices()))
       call sets % bind(part % edge_set(), &
            & counted_set_representation(part % num_edges()))

       call restricted(part, side_of(verts), d, sets, pd)

       !-------------------------------------------------------------!
       ! There is one domain type, so the question is whether the
       ! domain was declared a subobject of the part carrier: the
       ! provenance the set store records.
       !-------------------------------------------------------------!

       dp_ = pd % domain()
       if (verts) then
          passed_part = passed_part .and. sets % subobject_of(dp_, part % vertex_set())
       else
          passed_part = passed_part .and. sets % subobject_of(dp_, part % edge_set())
       end if

       call assembled(part, side_of(verts), pd, sets, fd)

       dg = fd % domain()
       passed = passed .and. sets % subobject_of(dg, carrier)
       call sets % members_of(dg, mem)
       call fd % real_vector(v)
       do i = 1, size(mem)
          m = mem(i)
          ! member identity: find m in the source declaration
          do c = 1, size(subset_members)
             if (subset_members(c) == m) counted(c) = counted(c) + 1
          end do
          passed = passed .and. &
               & abs(v((sets % index_in(dg, m) - 1) * 2 + 1) &
               &     - (10.0_dp * m + 1.0_dp)) < 1.0d-13 .and. &
               & abs(v((sets % index_in(dg, m) - 1) * 2 + 2) &
               &     - (10.0_dp * m + 2.0_dp)) < 1.0d-13
       end do
    end do

    call report(passed_part, &
         & "partitioned proper " // family(verts) // &
         & " subsets embed in the part carriers", nfail)
    call report(passed, &
         & "assembled contributions embed globally, values by member", &
         & nfail)
    call report(all(counted .eq. 1), &
         & "and their disjoint union rebuilds the source exactly once", &
         & nfail)

  end subroutine check_proper

  !===================================================================!
  ! The empty subset is transported as itself: zero members, zero
  ! values, no member manufactured, in either family.
  !===================================================================!

  subroutine check_empty(verts, nfail)

    logical, intent(in)    :: verts
    integer, intent(inout) :: nfail

    type(graph)                 :: carrier, s
    type(set_store)                 :: sets
    type(stored_field)                     :: d
    type(linear_partitioner)               :: p
    type(stored_directed_graph), allocatable :: part
    class(field), allocatable :: pd, fd
    real(dp), allocatable           :: v(:)
    logical                         :: passed

    if (verts) then
       carrier = g % vertex_set()
       call sets % bind(carrier, counted_set_representation(g % num_vertices()))
    else
       carrier = g % edge_set()
       call sets % bind(carrier, counted_set_representation(g % num_edges()))
    end if

    call sets % declare_subobject(s, [integer ::], 'none', carrier)

    d = stored_field('q', s, 0)
    call d % set_real_vector([real(dp) ::])

    p = linear_partitioner(num_parts=2, part=1)
    call p % partition_graph(g, part)
    call sets % bind(part % vertex_set(), &
         & counted_set_representation(part % num_vertices()))
    call sets % bind(part % edge_set(), &
         & counted_set_representation(part % num_edges()))
    call restricted(part, side_of(verts), d, sets, pd)
    call assembled(part, side_of(verts), pd, sets, fd)
    call fd % real_vector(v)

    passed = pd % num_entries() .eq. 0 .and. fd % num_entries() .eq. 0 &
         & .and. size(v) .eq. 0
    call report(passed, &
         & "the empty " // family(verts) // &
         & " subset is transported as itself: no member manufactured", nfail)

  end subroutine check_empty

  !===================================================================!
  ! The transfer in accordance with a correspondence: six parts of three wholes,
  ! two pieces a whole. On an intensive field the assembly inverts the
  ! disassembly; on an extensive field the assembly is the transpose
  ! of the intensive disassembly; and the converse of the converse
  ! is the transfer it started from.
  !===================================================================!

  subroutine check_transfer_laws(nfail)

    integer, intent(inout) :: nfail

    type(stored_directed_graph)   :: pieces, wholes, pair, one
    type(many_to_one)             :: ownership, halves
    type(stored_field)            :: quarters
    class(correspondence_transfer), allocatable :: decompose, assemble, again
    class(field), allocatable     :: on_pieces, on_wholes
    type(stored_field)            :: state, mass, contribution
    real(dp), allocatable         :: v(:), cu(:), sx(:)

    ! Two pieces a whole, by identity
    pieces    = stored_directed_graph(6, tails=[integer ::], heads=[integer ::])
    wholes    = stored_directed_graph(3, tails=[integer ::], heads=[integer ::])
    ownership = many_to_one(of=[1, 1, 2, 2, 3, 3], from=finite_set(pieces % vertex_set(), 6), &
         & to=finite_set(wholes % vertex_set(), 3))
    allocate(decompose, source=disassembly())
    assemble = decompose % converse()

    ! An intensive field is copied, and its mean returns it
    state = stored_field('temperature', wholes % vertex_set(), 3, additivity=ADDITIVITY_INTENSIVE)
    call state % set_real_vector([300.0_dp, 10.0_dp, 7.0_dp])
    call decompose % apply(state, into=on_pieces, connectivity=ownership)
    call on_pieces % real_vector(v)
    call report(all(v == [300.0_dp, 300.0_dp, 10.0_dp, 10.0_dp, 7.0_dp, 7.0_dp]), &
         & "an intensive field is copied to every piece of its whole", nfail)
    call assemble % apply(on_pieces, into=on_wholes, connectivity=ownership)
    call on_wholes % real_vector(v)
    call report(all(v == [300.0_dp, 10.0_dp, 7.0_dp]), &
         & "and its assembly, the mean, returns it: the inverse", nfail)

    ! An extensive field is split, and its sum returns it
    mass = stored_field('mass', wholes % vertex_set(), 3, additivity=ADDITIVITY_EXTENSIVE)
    call mass % set_real_vector([8.0_dp, 4.0_dp, 6.0_dp])
    call decompose % apply(mass, into=on_pieces, connectivity=ownership)
    call on_pieces % real_vector(v)
    call report(all(v == [4.0_dp, 4.0_dp, 2.0_dp, 2.0_dp, 3.0_dp, 3.0_dp]), &
         & "an extensive field is split among the pieces of its whole", nfail)
    call report(sum(v) == 18.0_dp, "splitting conserves the total: 8 + 4 + 6 = 18 on the pieces", nfail)
    call assemble % apply(on_pieces, into=on_wholes, connectivity=ownership)
    call on_wholes % real_vector(v)
    call report(all(v == [8.0_dp, 4.0_dp, 6.0_dp]), &
         & "and its assembly, the sum, returns it", nfail)

    ! The transpose: <x, C u> = <S x, u>, x extensive on the pieces and
    ! u intensive on the wholes, both 1047
    call decompose % apply(state, into=on_pieces, connectivity=ownership)
    call on_pieces % real_vector(cu)
    contribution = stored_field('contribution', pieces % vertex_set(), 6, additivity=ADDITIVITY_EXTENSIVE)
    call contribution % set_real_vector([1.0_dp, 2.0_dp, 3.0_dp, 4.0_dp, 5.0_dp, 6.0_dp])
    call assemble % apply(contribution, into=on_wholes, connectivity=ownership)
    call on_wholes % real_vector(sx)
    call report(sum(sx) == 21.0_dp, "summing conserves the total: 1 + ... + 6 = 21 on the wholes", nfail)
    call report(abs(dot_product([1.0_dp, 2.0_dp, 3.0_dp, 4.0_dp, 5.0_dp, 6.0_dp], cu) &
         & - dot_product(sx, [300.0_dp, 10.0_dp, 7.0_dp])) < 1.0e-12_dp * 1047.0_dp, &
         & "the sum of contributions is the transpose of the copy of a state", nfail)

    ! The count law: the copies of a state, summed as an extensive
    ! field, count the pieces of each whole, S C = D: 300 on two pieces
    ! sums to 600
    call decompose % apply(state, into=on_pieces, connectivity=ownership)
    call on_pieces % real_vector(cu)
    contribution = stored_field('copies', pieces % vertex_set(), 6, additivity=ADDITIVITY_EXTENSIVE)
    call contribution % set_real_vector(cu)
    call assemble % apply(contribution, into=on_wholes, connectivity=ownership)
    call on_wholes % real_vector(v)
    call report(all(v == [600.0_dp, 20.0_dp, 14.0_dp]), &
         & "summing the copies counts the pieces: S C = D, 300 on two pieces sums to 600", nfail)

    ! The converse of the converse is a disassembly again
    again = assemble % converse()
    select type (again)
    type is (disassembly)
       call report(.true., "the converse of the converse is the transfer it started from", nfail)
    class default
       call report(.false., "the converse of the converse is the transfer it started from", nfail)
    end select

    ! Shares of a quarter and three quarters: 300 stays 300, a mass of
    ! 8 splits into 2 and 6, and both return
    pair   = stored_directed_graph(2, tails=[integer ::], heads=[integer ::])
    one    = stored_directed_graph(1, tails=[integer ::], heads=[integer ::])
    halves = many_to_one(of=[1, 1], from=finite_set(pair % vertex_set(), 2), to=finite_set(one % vertex_set(), 1))
    quarters = stored_field('proportions', pair % vertex_set(), 2)
    call quarters % set_real_vector([0.25_dp, 0.75_dp])
    state = stored_field('temperature', one % vertex_set(), 1, additivity=ADDITIVITY_INTENSIVE)
    call state % set_real_vector([300.0_dp])
    call decompose % apply(state, into=on_pieces, connectivity=halves, proportions=quarters)
    call assemble % apply(on_pieces, into=on_wholes, connectivity=halves, proportions=quarters)
    call on_wholes % real_vector(v)
    call report(abs(v(1) - 300.0_dp) < 1.0e-12_dp * 300.0_dp, &
         & "a temperature shared a quarter and three quarters assembles to itself", nfail)
    mass = stored_field('mass', one % vertex_set(), 1, additivity=ADDITIVITY_EXTENSIVE)
    call mass % set_real_vector([8.0_dp])
    call decompose % apply(mass, into=on_pieces, connectivity=halves, proportions=quarters)
    call on_pieces % real_vector(v)
    call report(all(v == [2.0_dp, 6.0_dp]), "a mass of 8 shared so splits into 2 and 6", nfail)
    call assemble % apply(on_pieces, into=on_wholes, connectivity=halves, proportions=quarters)
    call on_wholes % real_vector(v)
    call report(all(v == [8.0_dp]), "and sums back to 8", nfail)

    ! Finite volume: the shares are volume fractions. Cells of volume 1
    ! and 3 merge into a block of volume 4; a density of 2 and 6
    ! averages to 0.25 x 2 + 0.75 x 6 = 5, and the block's content
    ! 5 x 4 = 20 is the cells' contents 2 x 1 + 6 x 3
    state = stored_field('density', pair % vertex_set(), 2, additivity=ADDITIVITY_INTENSIVE)
    call state % set_real_vector([2.0_dp, 6.0_dp])
    call assemble % apply(state, into=on_wholes, connectivity=halves, proportions=quarters)
    call on_wholes % real_vector(v)
    call report(abs(v(1) * 4.0_dp - (2.0_dp * 1.0_dp + 6.0_dp * 3.0_dp)) < 1.0e-12_dp * 20.0_dp, &
         & "volume shares make the mean the conservative average: 5 x 4 = 2 x 1 + 6 x 3", nfail)


    ! The four maps named, each a delegate of the one movement of a
    ! field: copy and split disassemble, mean and sum assemble, and they
    ! give what apply gave by the field's additivity
    block
      type(disassembly)         :: whole_into_parts
      type(assembly)            :: parts_into_whole
      type(stored_field)        :: given
      class(field), allocatable :: moved_field
      real(dp), allocatable     :: w(:)
      given = stored_field('given', wholes % vertex_set(), 3)
      call given % set_real_vector([300.0_dp, 10.0_dp, 7.0_dp])
      call whole_into_parts % copy(given, into=moved_field, connectivity=ownership)
      call moved_field % real_vector(w)
      call report(all(w == [300.0_dp, 300.0_dp, 10.0_dp, 10.0_dp, 7.0_dp, 7.0_dp]), &
           & "copy: 300, 10, 7 to every part", nfail)
      call given % set_real_vector([8.0_dp, 4.0_dp, 6.0_dp])
      call whole_into_parts % split(given, into=moved_field, connectivity=ownership)
      call moved_field % real_vector(w)
      call report(all(w == [4.0_dp, 4.0_dp, 2.0_dp, 2.0_dp, 3.0_dp, 3.0_dp]), &
           & "split: 8, 4, 6 divided between the parts", nfail)
      given = stored_field('given', pieces % vertex_set(), 6)
      call given % set_real_vector([300.0_dp, 300.0_dp, 10.0_dp, 10.0_dp, 7.0_dp, 7.0_dp])
      call parts_into_whole % mean(given, into=moved_field, connectivity=ownership)
      call moved_field % real_vector(w)
      call report(all(w == [300.0_dp, 10.0_dp, 7.0_dp]), "mean returns 300, 10, 7", nfail)
      call given % set_real_vector([1.0_dp, 2.0_dp, 3.0_dp, 4.0_dp, 5.0_dp, 6.0_dp])
      call parts_into_whole % sum(given, into=moved_field, connectivity=ownership)
      call moved_field % real_vector(w)
      call report(all(w == [3.0_dp, 7.0_dp, 11.0_dp]), "sum: 1 to 6 into 3, 7, 11", nfail)
    end block

    ! A whole held in shares: on one image every member is owned here,
    ! so the share transfers as the whole; the transfer in two halves
    ! is the transfer, and into, given again, receives the values in
    ! place
    block
      type(disassembly)         :: whole_into_parts
      type(assembly)            :: parts_into_whole
      type(many_to_one)         :: onto_share
      type(finite_set)          :: share
      type(stored_field)        :: given
      class(field), allocatable :: moved_field, again_field
      real(dp), allocatable     :: w(:)
      share = finite_set(wholes % vertex_set(), 3, whole=[21, 22, 23], owners=[1, 1, 1])
      call report(share % is_shared() .and. all(share % whole_members() == [21, 22, 23]) .and. &
           & all(share % owners(1) == [1, 1, 1]), "a share names its whole members and their owners", nfail)
      onto_share = many_to_one(of=[1, 1, 2, 2, 3, 3], from=finite_set(pieces % vertex_set(), 6), to=share)
      given = stored_field('given', wholes % vertex_set(), 3)
      call given % set_real_vector([300.0_dp, 10.0_dp, 7.0_dp])
      call whole_into_parts % start(given, into=moved_field, connectivity=onto_share)
      call whole_into_parts % finish(given, into=moved_field, connectivity=onto_share)
      call moved_field % real_vector(w)
      call report(all(w == [300.0_dp, 300.0_dp, 10.0_dp, 10.0_dp, 7.0_dp, 7.0_dp]), &
           & "a copy from a share, started and finished, is the copy", nfail)
      given = stored_field('given', pieces % vertex_set(), 6, additivity=ADDITIVITY_EXTENSIVE)
      call given % set_real_vector([1.0_dp, 2.0_dp, 3.0_dp, 4.0_dp, 5.0_dp, 6.0_dp])
      call parts_into_whole % apply(given, into=again_field, connectivity=onto_share)
      call given % set_real_vector([6.0_dp, 5.0_dp, 4.0_dp, 3.0_dp, 2.0_dp, 1.0_dp])
      call parts_into_whole % apply(given, into=again_field, connectivity=onto_share)
      call again_field % real_vector(w)
      call report(all(w == [11.0_dp, 7.0_dp, 3.0_dp]), &
           & "a sum onto a share, into given again, writes the new values in place", nfail)
    end block

  end subroutine check_transfer_laws

  !===================================================================!
  ! The four kinds, one transfer: a correspondence of any kind is
  ! passed where one is expected. The proportions are a measure, under
  ! whose inner product the mean is the adjoint of the copy; a
  ! one-to-one is a permutation, its converse its inverse; a
  ! many-to-many with coefficients on its pairs is a sparse matrix, its
  ! converse the transpose.
  !===================================================================!

  subroutine check_correspondence_kinds(nfail)

    integer, intent(inout) :: nfail

    type(stored_directed_graph)   :: two, one, three, pairs
    type(many_to_one)             :: to_columns, to_rows
    type(stored_field)            :: weighted
    real(dp)                      :: values(6)
    type(many_to_one)             :: halves
    type(one_to_one)              :: turn
    type(many_to_many)            :: matrix
    type(disassembly)             :: disassemble
    class(correspondence_transfer), allocatable :: assemble
    class(correspondence), allocatable          :: dual, again
    class(field), allocatable     :: out
    type(stored_field)            :: u, x, h
    real(dp), allocatable         :: cu(:), mx(:), v(:)

    ! The measure: <C u, x>_h = <u, M x>, 2 x 7 = 0.25 x 2 x 4 + 0.75 x 2 x 8 = 14
    two    = stored_directed_graph(2, tails=[integer ::], heads=[integer ::])
    one    = stored_directed_graph(1, tails=[integer ::], heads=[integer ::])
    halves = many_to_one(of=[1, 1], from=finite_set(two % vertex_set(), 2), to=finite_set(one % vertex_set(), 1))
    assemble = disassemble % converse()
    h = stored_field('proportions', two % vertex_set(), 2)
    call h % set_real_vector([0.25_dp, 0.75_dp])
    u = stored_field('u', one % vertex_set(), 1)
    call u % set_real_vector([2.0_dp])
    x = stored_field('x', two % vertex_set(), 2)
    call x % set_real_vector([4.0_dp, 8.0_dp])
    call disassemble % apply(u, into=out, connectivity=halves)
    call out % real_vector(cu)
    call assemble % apply(x, into=out, connectivity=halves, proportions=h)
    call out % real_vector(mx)
    call report(abs(sum([0.25_dp, 0.75_dp] * cu * [4.0_dp, 8.0_dp]) - 2.0_dp * mx(1)) < 1.0e-12_dp * 14.0_dp, &
         & "the proportions are a measure: the mean is the adjoint of the copy, both 14", nfail)

    ! The converse of a many-to-one is a one-to-many, and back
    dual = halves % converse()
    again = dual % converse()
    select type (dual)
    type is (one_to_many)
       select type (again)
       type is (many_to_one)
          call report(.true., "the converse of a many-to-one is a one-to-many, and its converse a many-to-one", nfail)
       class default
          call report(.false., "the converse of a many-to-one is a one-to-many, and its converse a many-to-one", nfail)
       end select
    class default
       call report(.false., "the converse of a many-to-one is a one-to-many, and its converse a many-to-one", nfail)
    end select

    ! A one-to-one, a permutation: [10, 20, 30] copied to [20, 30, 10]
    three = stored_directed_graph(3, tails=[integer ::], heads=[integer ::])
    turn  = one_to_one(of=[2, 3, 1], from=finite_set(three % vertex_set(), 3), to=finite_set(three % vertex_set(), 3))
    u = stored_field('u', three % vertex_set(), 3)
    call u % set_real_vector([10.0_dp, 20.0_dp, 30.0_dp])
    call disassemble % apply(u, into=out, connectivity=turn)
    call out % real_vector(v)
    call report(all(v == [20.0_dp, 30.0_dp, 10.0_dp]), "a one-to-one is a permutation: 10, 20, 30 copied to 20, 30, 10", nfail)
    select type (out)
    type is (stored_field)
       x = out
    end select
    call assemble % apply(x, into=out, connectivity=turn)
    call out % real_vector(v)
    call report(all(v == [10.0_dp, 20.0_dp, 30.0_dp]), "and the assembly returns it", nfail)
    dual = turn % converse()
    select type (dual)
    type is (one_to_one)
       call report(all(dual % pair_targets() == [3, 1, 2]), "the converse of a one-to-one is its inverse", nfail)
    class default
       call report(.false., "the converse of a one-to-one is its inverse", nfail)
    end select

    ! A sparse matrix, the rows [2 0 1], [1 1 0], [0 1 3]: its pairs a
    ! set of their own, mapped many-to-one onto the columns and onto the
    ! rows, and its values a field on the pairs. A x is three steps:
    ! the columns' values copied onto the pairs, multiplied by the
    ! values, and the pairs summed onto their rows: A x = [5, 3, 11]
    pairs = stored_directed_graph(6, tails=[integer ::], heads=[integer ::])
    to_columns = many_to_one(of=[1, 3, 1, 2, 2, 3], from=finite_set(pairs % vertex_set(), 6), &
         & to=finite_set(three % vertex_set(), 3))
    to_rows    = many_to_one(of=[1, 1, 2, 2, 3, 3], from=finite_set(pairs % vertex_set(), 6), &
         & to=finite_set(three % vertex_set(), 3))
    values = [2.0_dp, 1.0_dp, 1.0_dp, 1.0_dp, 1.0_dp, 3.0_dp]
    x = stored_field('x', three % vertex_set(), 3)
    call x % set_real_vector([1.0_dp, 2.0_dp, 3.0_dp])
    call disassemble % apply(x, into=out, connectivity=to_columns)
    call out % real_vector(v)
    weighted = stored_field('products', pairs % vertex_set(), 6, additivity=ADDITIVITY_EXTENSIVE)
    call weighted % set_real_vector(values * v)
    call assemble % apply(weighted, into=out, connectivity=to_rows)
    call out % real_vector(mx)
    call report(all(mx == [5.0_dp, 3.0_dp, 11.0_dp]), &
         & "a sparse matrix is a copy onto its pairs, their values, and a sum onto the rows: 5, 3, 11", nfail)

    ! The transpose runs the same steps from the rows: A^T 1 = [3, 2, 4]
    u = stored_field('u', three % vertex_set(), 3)
    call u % set_real_vector([1.0_dp, 1.0_dp, 1.0_dp])
    call disassemble % apply(u, into=out, connectivity=to_rows)
    call out % real_vector(v)
    call weighted % set_real_vector(values * v)
    call assemble % apply(weighted, into=out, connectivity=to_columns)
    call out % real_vector(cu)
    call report(all(cu == [3.0_dp, 2.0_dp, 4.0_dp]), "and the transpose the same steps from the rows: 3, 2, 4", nfail)
    call report(sum(mx) == dot_product([1.0_dp, 2.0_dp, 3.0_dp], cu), &
         & "<A x, 1> = <x, A^T 1>, both 19", nfail)

    ! The pairs as one many-to-many, its converse every pair's ends exchanged
    matrix = many_to_many(of=reshape([1, 1,  3, 1,  1, 2,  2, 2,  2, 3,  3, 3], [2, 6]), &
         & from=finite_set(three % vertex_set(), 3), to=finite_set(three % vertex_set(), 3))

    ! The converse of a many-to-many exchanges every pair's ends
    dual = matrix % converse()
    select type (dual)
    type is (many_to_many)
       call report(all(dual % pair_sources() == matrix % pair_targets()) .and. &
            & all(dual % pair_targets() == matrix % pair_sources()), &
            & "the converse of a many-to-many exchanges the ends of every pair", nfail)
    class default
       call report(.false., "the converse of a many-to-many exchanges the ends of every pair", nfail)
    end select

  end subroutine check_correspondence_kinds

end program test_graph_field_transport
