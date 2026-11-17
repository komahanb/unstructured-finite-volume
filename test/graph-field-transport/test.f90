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
  use view_directed    , only : directed_graph
  use field_calculus   , only : field
  use view_directed_stored            , only : stored_directed_graph
  use field_stored      , only : stored_field
  use transform_partitioner, only : linear_partitioner
  use transform_assembler  , only : assembler

  use relation_share_whole, only : share_whole_relation
  use relation_correspondence, only : many_to_one
  use map_set, only : finite_set
  use transform_correspondence, only : correspondence_transfer, disassembly
  use field_calculus   , only : ADDITIVITY_INTENSIVE, ADDITIVITY_EXTENSIVE
  implicit none
  type(share_whole_relation) :: rel

  type(stored_directed_graph) :: g
  type(assembler)    :: a
  integer            :: nfail

  nfail = 0
  write(*,'(1x,a)') "============================================="
  write(*,'(1x,a)') "graph field transport suite (phase 5B)"
  write(*,'(1x,a)') "============================================="

  g = stored_directed_graph(6, tails=[1,2,3,4,5], heads=[2,3,4,5,6])
  a = assembler()

  call check_full(.true. , 6, nfail)
  call check_full(.false., 5, nfail)
  call check_proper(.true. , [6, 3, 1], nfail)
  call check_proper(.false., [5, 3, 2], nfail)
  call check_empty(.true. , nfail)
  call check_empty(.false., nfail)
  call check_transfer_laws(nfail)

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
    class(directed_graph), allocatable       :: part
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
       call p % partition_graph(g, part, rel)
       call sets % bind(part % vertex_set(), &
            & counted_set_representation(part % num_vertices()))
       call sets % bind(part % edge_set(), &
            & counted_set_representation(part % num_edges()))
       call p % partition_data(rel, g, d, part, sets, pd)
       call a % assemble_data(rel, part, pd, g, sets, fd)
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
    class(directed_graph), allocatable       :: part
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
       call p % partition_graph(g, part, rel)
       call sets % bind(part % vertex_set(), &
            & counted_set_representation(part % num_vertices()))
       call sets % bind(part % edge_set(), &
            & counted_set_representation(part % num_edges()))

       call p % partition_data(rel, g, d, part, sets, pd)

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

       call a % assemble_data(rel, part, pd, g, sets, fd)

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
    class(directed_graph), allocatable       :: part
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
    call p % partition_graph(g, part, rel)
    call sets % bind(part % vertex_set(), &
         & counted_set_representation(part % num_vertices()))
    call sets % bind(part % edge_set(), &
         & counted_set_representation(part % num_edges()))
    call p % partition_data(rel, g, d, part, sets, pd)
    call a % assemble_data(rel, part, pd, g, sets, fd)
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

  end subroutine check_transfer_laws

end program test_graph_field_transport
