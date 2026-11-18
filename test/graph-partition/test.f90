!=====================================================================!
! THE PARTITION / ASSEMBLY LAW, FOR MORE THAN ONE PART
!
! What was proven before this suite: assemble(partition(G)) = G at
! num_parts = 1, and the test that proves it calls that the weakest case.
! Nothing was proven for num_parts > 1, and the maps therefore refused to
! call the pair a section.
!
! This suite tests the mathematical laws that the CURRENT PUBLIC INTERFACES can
! express at num_parts = 2 and 3. Nothing is migrated and no merge
! operation is invented so that an equation can be written; where the
! API cannot state a law, the suite records that it cannot.
!
! Four objects are distinguished, because they have different laws:
!
!     A  graph structure   what assemble gives back from ONE part
!     B  vertex data       sum_i A_i(P_i(D)) = D , over owned entries
!     C  edge data         the same question one dimension over
!     D  ownership         every member owned exactly once
!     F  one share         the cut and both transfers read the SAME share
!     G  the wrong one     a share from another part is told apart
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

program partition_law

  use iso_fortran_env      , only : dp => REAL64
  use view_directed_stored          , only : stored_directed_graph
  use view_directed  , only : SIDE_VERTEX, SIDE_EDGE
  use field_calculus , only : field
  use field_stored    , only : stored_field
  use graph_fractal      , only : graph
  use transform_partitioner, only : linear_partitioner
  use transform_correspondence, only : assembly, disassembly
  use relation_correspondence, only : many_to_one
  use map_set, only : finite_set

  implicit none

  integer :: failures = 0

  write(*,'(1x,a)') "partition law suite"

  call structure_law(1)
  call structure_law(2)
  call structure_law(3)

  call vertex_data_law(1)
  call vertex_data_law(2)
  call vertex_data_law(3)

  call edge_data_law(2)
  call edge_data_law(3)

  call ownership_law(2)
  call ownership_law(3)

  call one_part_is_restricted_identity()

  call check_share_consistency()
  call check_share_identity()

  if (failures .eq. 0) then
     print *, ''
     print *, ' ALL PROPOSITIONS ARE TRUE'
  else
     print *, ''
     print *, ' FAILURES :', failures
     error stop 'partition_law: a proposition failed'
  end if

contains

  type(stored_directed_graph) function chain_of_six() result(g)

    g = stored_directed_graph(6, tails=[1, 2, 3, 4, 5], heads=[2, 3, 4, 5, 6])

  end function chain_of_six

  !===================================================================!
  ! A . STRUCTURE. assemble(partition(G, k)) renames one part's edges
  ! to whole-graph names. For k parts it is therefore a SUBGRAPH of G,
  ! not G - and the union over parts is not a public operation, so the
  ! statable law is COVERAGE, both ways:
  !
  !     every assembled edge is an edge of G          soundness
  !     every edge of G is assembled by some part     completeness
  !
  ! At num_parts = 1 coverage collapses to equality, which is the law that
  ! was already proven.
  !===================================================================!

  subroutine structure_law(num_parts)

    integer, intent(in) :: num_parts

    type(stored_directed_graph)        :: g
    type(linear_partitioner)         :: p
    type(stored_directed_graph)        :: back
    type(stored_directed_graph), allocatable :: part
    integer                   :: k, e, f
    integer                   :: edge_counts(5)
    logical                   :: edges_valid
    character(len=96)         :: assertion_label

    g = chain_of_six()
    edge_counts  = 0
    edges_valid = .true.

    do k = 1, num_parts
       p = linear_partitioner(num_parts=num_parts, part=k)
       call p % partition_graph(g, part)
       back = whole_named(part)

       do e = 1, back % num_edges()
          f = whole_edge(g, back % edge_tail(e), back % edge_head(e))
          if (f .eq. 0) then
             edges_valid = .false.
          else
             edge_counts(f) = edge_counts(f) + 1
          end if
       end do
    end do

    write(assertion_label, '(a,i0,a)') "A  num_parts = ", num_parts, &
         & ": every assembled edge is an edge of G"
    call check(trim(assertion_label), edges_valid)

    write(assertion_label, '(a,i0,a)') "A  num_parts = ", num_parts, &
         & ": every edge of G is assembled by some part"
    call check(trim(assertion_label), all(edge_counts .ge. 1))

  end subroutine structure_law

  !===================================================================!
  ! Which edge of G runs between these two whole-graph cells, or 0.
  !===================================================================!

  integer function whole_edge(g, t, h) result(edge_index)

    type(stored_directed_graph), intent(in) :: g
    integer           , intent(in) :: t, h

    integer :: e

    edge_index = 0
    do e = 1, g % num_edges()
       if (g % edge_tail(e) .eq. t .and. g % edge_head(e) .eq. h) then
          edge_index = e
          return
       end if
    end do

  end function whole_edge

  !===================================================================!
  ! B . VERTEX DATA. The assembly writes only what a part OWNS and
  ! leaves the rest at zero, so the parts' contributions add:
  !
  !     sum_k  A_k( P_k(D) )  =  D
  !
  ! This is a genuine law over more than one part, and it is the one
  ! the current API does express.
  !===================================================================!

  subroutine vertex_data_law(num_parts)

    integer, intent(in) :: num_parts

    type(stored_directed_graph)              :: g
    type(linear_partitioner)               :: p
    type(stored_directed_graph), allocatable :: part
    class(field), allocatable :: pd, fd
    type(graph)                 :: on
    type(stored_field)                     :: d
    real(dp)                        :: reference_values(6), total(6)
    real(dp), allocatable           :: v(:)
    integer                         :: k
    character(len=96)               :: assertion_label

    g    = chain_of_six()
    reference_values = [10.0_dp, 20.0_dp, 30.0_dp, 40.0_dp, 50.0_dp, 60.0_dp]

    ! The field on the whole's vertices
    on = g % vertex_set()
    d  = stored_field('q', on, g % num_vertices())
    call d % set_real_vector(reference_values)

    ! Each part's copy of the field, assembled back by its owned values
    total = 0.0_dp
    do k = 1, num_parts
       p = linear_partitioner(num_parts=num_parts, part=k)
       call p % partition_graph(g, part)
       call round_trip(part, SIDE_VERTEX, d, pd, fd)

       select type (fd)
       class is (stored_field)
          call fd % real_vector(v)
          if (size(v) .eq. 6) total = total + v
       end select
    end do

    write(assertion_label, '(a,i0,a)') "B  num_parts = ", num_parts, &
         & ": sum_k A_k(P_k(D)) = D on vertex data"
    call check(trim(assertion_label), all(abs(total - reference_values) .lt. 1.0e-13_dp))

  end subroutine vertex_data_law

  !===================================================================!
  ! C . EDGE DATA. The same question one dimension over. Edges are not
  ! owned the way cells are - a cut edge belongs to both parts - so this
  ! reports what the API returns rather than assuming the sum law
  ! transfers.
  !===================================================================!

  subroutine edge_data_law(num_parts)

    integer, intent(in) :: num_parts

    type(stored_directed_graph)              :: g
    type(linear_partitioner)               :: p
    type(stored_directed_graph), allocatable :: part
    class(field), allocatable :: pd, fd
    type(graph)                 :: on
    type(stored_field)                     :: d
    real(dp)                        :: reference_values(5), total(5)
    real(dp), allocatable           :: v(:)
    integer                         :: k
    logical                         :: expressible
    character(len=96)               :: assertion_label

    g    = chain_of_six()
    reference_values = [1.0_dp, 2.0_dp, 3.0_dp, 4.0_dp, 5.0_dp]

    ! The field on the whole's edges
    on = g % edge_set()
    d  = stored_field('w', on, g % num_edges())
    call d % set_real_vector(reference_values)

    ! Each part's copy of the field, assembled back by its owned values
    total       = 0.0_dp
    expressible = .true.
    do k = 1, num_parts
       p = linear_partitioner(num_parts=num_parts, part=k)
       call p % partition_graph(g, part)
       call round_trip(part, SIDE_EDGE, d, pd, fd)

       select type (fd)
       class is (stored_field)
          call fd % real_vector(v)
          if (size(v) .eq. 5) then
             total = total + v
          else
             expressible = .false.
          end if
       end select
    end do

    write(assertion_label, '(a,i0,a)') "C  num_parts = ", num_parts, &
         & ": edge data round trip is expressible"
    call check(trim(assertion_label), expressible)

    if (expressible) then
       write(assertion_label, '(a,i0,a)') "C  num_parts = ", num_parts, &
            & ": sum_k A_k(P_k(D)) = D on edge data"
       call check(trim(assertion_label), all(abs(total - reference_values) .lt. 1.0e-13_dp))
    end if

  end subroutine edge_data_law

  !===================================================================!
  ! D . OWNERSHIP. Every whole-graph cell is owned by exactly one part.
  ! This is the ownership law at num_parts > 1, and it is weaker than any
  ! round trip: it is a statement about the partition alone. The
  ! owner of each part member is read from the part's share; a member
  ! whose owner is another part is a halo member across a cut.
  !===================================================================!

  subroutine ownership_law(num_parts)

    integer, intent(in) :: num_parts

    type(stored_directed_graph)             :: g
    type(linear_partitioner)              :: p
    type(stored_directed_graph), allocatable :: part
    type(finite_set)               :: share
    integer, allocatable           :: names(:), owners(:)
    integer                        :: times(6), k, l, gm
    logical                        :: has_halo_members
    character(len=96)              :: assertion_label

    g     = chain_of_six()
    times = 0
    has_halo_members = .false.

    do k = 1, num_parts
       p = linear_partitioner(num_parts=num_parts, part=k)
       call p % partition_graph(g, part)

       ! Each member's whole member and owner, read once
       share  = part % share(SIDE_VERTEX)
       names  = share % whole_members()
       owners = share % owners(part % id())
       do l = 1, part % num_vertices()
          gm = names(l)
          if (owners(l) .eq. part % id()) then
             times(gm) = times(gm) + 1
          else
             has_halo_members = .true.
          end if
       end do
    end do

    write(assertion_label, '(a,i0,a)') "D  num_parts = ", num_parts, &
         & ": every cell is owned exactly once"
    call check(trim(assertion_label), all(times .eq. 1))

    write(assertion_label, '(a,i0,a)') "D  num_parts = ", num_parts, &
         & ": and cells across a cut are halo members, each with one owner"
    call check(trim(assertion_label), has_halo_members)

  end subroutine ownership_law

  !===================================================================!
  ! The precise name for the one-part case. It is not a global section:
  ! it is the identity RESTRICTED to the one-part subdomain, and the
  ! restriction is where its whole force lies.
  !===================================================================!

  subroutine one_part_is_restricted_identity()

    type(stored_directed_graph)        :: g
    type(linear_partitioner)         :: p
    type(stored_directed_graph)        :: back
    type(stored_directed_graph), allocatable :: part
    integer                   :: e
    logical                   :: same, has_proper_edge_subset

    g = chain_of_six()
    p = linear_partitioner(num_parts=1, part=1)

    call p % partition_graph(g, part)
    back = whole_named(part)

    same = back % num_vertices() .eq. g % num_vertices() .and. &
         & back % num_edges() .eq. g % num_edges()
    do e = 1, g % num_edges()
       same = same .and. back % edge_tail(e) .eq. g % edge_tail(e)
       same = same .and. back % edge_head(e) .eq. g % edge_head(e)
    end do

    call check('E  at num_parts = 1 the round trip is the identity', same)

    ! And at num_parts = 2 it is not: at least one part assembles back to
    ! strictly fewer edges than G has. That is what RESTRICTED means,
    ! and it is why the one-part law is not a global section.
    has_proper_edge_subset = .false.
    do e = 1, 2
       p = linear_partitioner(num_parts=2, part=e)
       call p % partition_graph(g, part)
       back = whole_named(part)
       if (back % num_edges() .lt. g % num_edges()) has_proper_edge_subset = .true.
    end do

    call check('E  at num_parts = 2 one part alone does NOT give G back', &
         & has_proper_edge_subset)

  end subroutine one_part_is_restricted_identity

  !===================================================================!
  ! F . ONE SHARE, THE CUT AND BOTH TRANSFERS.
  !
  ! The part's share of the whole is written ONCE, by the cut, and the
  ! transfers that follow read it from the part:
  !
  !     partition_graph(G)        -> G_p, its share   written here
  !     copy along the share      -> D_p              read forward
  !     the part in whole names   -> G contribution   read backward
  !     mean along the share      -> D contribution   read backward
  !
  ! The claim this makes is not that the four agree - it is that there
  ! is nothing for them to disagree ABOUT, because exactly one value
  ! reaches all four: the share the part graph was constructed with.
  !
  ! What it checks afterwards is the consequence: the values that come
  ! back map to the whole members the share names.
  !===================================================================!

  subroutine check_share_consistency()

    type(stored_directed_graph)        :: g, back
    type(linear_partitioner)         :: p
    type(stored_directed_graph), allocatable :: part
    class(field), allocatable    :: pd, fd
    type(finite_set)          :: share
    type(stored_field)               :: d
    type(graph)           :: on, identity
    real(dp), allocatable     :: assembled_values(:)
    integer, allocatable      :: names(:), owners(:)
    integer                   :: l, gm
    logical                   :: satisfied

    g = chain_of_six()

    ! 1. THE CUT WRITES THE SHARE. Nothing else in this routine writes it.
    p = linear_partitioner(num_parts=2, part=2)
    call p % partition_graph(g, part)
    share    = part % share(SIDE_VERTEX)
    identity = share % identity()

    on = g % vertex_set()
    d  = stored_field('q', on, g % num_vertices())
    call d % set_real_vector([10.0_dp, 20.0_dp, 30.0_dp, &
         &                    40.0_dp, 50.0_dp, 60.0_dp])

    ! 2, 3, 4. THE OTHER THREE READ THE SAME SHARE.
    call check('F  the share is of the part''s vertices', &
         & identity % same_as(part % vertex_set()) .and. share % num_members() .eq. part % num_vertices())

    call round_trip(part, SIDE_VERTEX, d, pd, fd)
    back = whole_named(part)

    ! The share read backward puts the structure in the whole's names.
    call check('F  the part in whole names is on the whole''s vertices', &
         & back % num_vertices() .eq. g % num_vertices())

    ! And so did the values: every entry this part OWNS is at the
    ! member the share names, and every entry it does not own is zero -
    ! which is what stops the other part''s copy being counted twice.
    call fd % real_vector(assembled_values)
    names  = share % whole_members()
    owners = share % owners(part % id())
    satisfied = .true.
    do l = 1, part % num_vertices()
       gm = names(l)
       if (owners(l) .eq. part % id()) then
          satisfied = satisfied .and. abs(assembled_values(gm) - 10.0_dp * gm) .lt. 1.0e-12_dp
       end if
    end do
    call check('F  every owned value maps to its specified global member', satisfied)

  end subroutine check_share_consistency

  !===================================================================!
  ! G . THE WRONG SHARE IS TOLD APART.
  !
  ! ONE SHARE PER PART. NEVER ONE ACROSS TWO. A caller cutting a graph
  ! in two has two shares, and reading part 2 through the share written
  ! for part 1 is the exact mistake this design exists to make
  ! impossible - it was a real defect, found when a single relation was
  ! reused across two parts and the second part assembled to the whole
  ! through the first part''s numbering. Each part now has its own share,
  ! so no transfer can name another's.
  !
  ! It is decided on identity: the two shares here have equal shape in
  ! every respect a count could see, and are still not interchangeable,
  ! because they are shares of different sets.
  !===================================================================!

  subroutine check_share_identity()

    type(stored_directed_graph)        :: g
    type(linear_partitioner)         :: p1, p2
    type(stored_directed_graph), allocatable :: part1, part2
    type(finite_set)          :: s1, s2
    type(graph)               :: on1, on2

    g = chain_of_six()

    p1 = linear_partitioner(num_parts=2, part=1)
    p2 = linear_partitioner(num_parts=2, part=2)
    call p1 % partition_graph(g, part1)
    call p2 % partition_graph(g, part2)
    s1  = part1 % share(SIDE_VERTEX)
    s2  = part2 % share(SIDE_VERTEX)
    on1 = s1 % identity()
    on2 = s2 % identity()

    call check('G  each share is of its part', &
         & on1 % same_as(part1 % vertex_set()) .and. &
         & on2 % same_as(part2 % vertex_set()))

    call check('G  and of neither of the other''s: the wrong share ' // &
         & 'is TOLD APART, not obeyed', &
         & .not. on1 % same_as(part2 % vertex_set()) .and. &
         & .not. on2 % same_as(part1 % vertex_set()))

    ! The difference is not a size argument. Both parts have four cells
    ! and three edges here, so a check on counts alone would pass the
    ! wrong share straight through.
    call check('G  and the two are indistinguishable by size, so ' // &
         & 'IDENTITY is what told them apart', &
         & part1 % num_vertices() .eq. part2 % num_vertices() .and. &
         & part1 % num_edges()    .eq. part2 % num_edges())

  end subroutine check_share_identity

  !===================================================================!
  ! Returns the many-to-one of a part's members on a side to the
  ! whole's, each member's image its whole member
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
  ! Returns the proportion of each member of a part on a side: one
  ! where the part owns it and zero at a halo copy
  !===================================================================!

  function owned_proportions(part, side) result(owned)

    class(stored_directed_graph), intent(in) :: part
    integer              , intent(in) :: side
    type(stored_field)                :: owned

    type(finite_set) :: share

    share = part % share(side)
    owned = stored_field('owned', share % identity(), share % num_members())
    call owned % set_real_vector(merge(1.0_dp, 0.0_dp, share % owners(part % id()) .eq. part % id()))

  end function owned_proportions

  !===================================================================!
  ! Copies a field on the whole into a part, and assembles the part's
  ! copy back into the whole by its owned values
  !===================================================================!

  subroutine round_trip(part, side, d, pd, fd)

    class(stored_directed_graph), intent(in) :: part
    integer                  , intent(in)    :: side
    class(field)             , intent(in)    :: d
    class(field), allocatable, intent(inout) :: pd, fd

    type(disassembly) :: disassemble
    type(assembly)    :: assemble

    ! A field of another part is not reused
    if (allocated(pd)) deallocate(pd)
    if (allocated(fd)) deallocate(fd)
    call disassemble % copy(d, into=pd, connectivity=part_in_whole(part, side))
    call assemble % mean(pd, into=fd, connectivity=part_in_whole(part, side), &
         & proportions=owned_proportions(part, side))

  end subroutine round_trip

  !===================================================================!
  ! Returns the part in the whole's names: each edge's ends renamed to
  ! their whole members, on the whole's vertices
  !===================================================================!

  function whole_named(part) result(back)

    class(stored_directed_graph), intent(in) :: part
    type(stored_directed_graph)       :: back

    type(finite_set)     :: share, whole
    integer, allocatable :: names(:), tails(:), heads(:)
    integer              :: e

    share = part % share(SIDE_VERTEX)
    whole = part % whole(SIDE_VERTEX)
    names = share % whole_members()
    tails = [(names(part % edge_tail(e)), e = 1, part % num_edges())]
    heads = [(merge(names(max(part % edge_head(e), 1)), 0, part % edge_has_head(e)), e = 1, part % num_edges())]
    back  = stored_directed_graph(whole % num_members(), tails=tails, heads=heads)

  end function whole_named

  subroutine check(label, satisfied)

    character(len=*), intent(in) :: label
    logical         , intent(in) :: satisfied

    if (satisfied) then
       print *, ' PASS : ', label
    else
       print *, ' FAIL : ', label
       failures = failures + 1
    end if

  end subroutine check

end program partition_law
