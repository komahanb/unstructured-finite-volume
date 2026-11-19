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
!     H  the move          from a given partition to a chosen one, for
!                          every kind: one to one, one to many, many to
!                          one, many to many, and a mesh from geometry
!     I  on the images     the move carried by the template's acts
!                          across the images, the parts the images
!
! Laws A to H state parts within one image, so that on several images
! (make COARRAY=lib, mpiexec.mpich -np N ./run) propositions I alone
! apply, the parts being the images; on one image I is the one-part
! case.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

program partition_law

  use iso_fortran_env      , only : dp => REAL64, int64
  use view_directed_stored          , only : stored_directed_graph
  use view_directed  , only : SIDE_VERTEX, SIDE_EDGE
  use field_calculus , only : field
  use field_stored    , only : stored_field
  use graph_fractal      , only : graph
  use transform_partitioner, only : linear_partitioner
  use transform_correspondence, only : assembly, disassembly
  use relation_correspondence, only : correspondence, many_to_one, many_to_many, compose, distinct
  use map_set, only : finite_set

  implicit none

  integer :: failures = 0

  if (this_image() == 1) write(*,'(1x,a)') "partition law suite"

  ! laws A to H state parts within one image; on several images the
  ! parts are the images, and the move on them, I, alone applies
  if (num_images() == 1) then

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

  ! the move, one to one: a serial file on one image, a file in three
  ! parts unchanged on three, a mesh from geometry on three
  call move_law(1, 1, .false.)
  call move_law(3, 3, .false.)
  call move_law(3, 3, .true.)

  ! one to many: a serial file on three images, two parts on four
  call move_law(1, 3, .false.)
  call move_law(2, 4, .false.)

  ! many to one: three parts on one image, four on two
  call move_law(3, 1, .false.)
  call move_law(4, 2, .false.)

  ! many to many: two parts on three images, three on two
  call move_law(2, 3, .false.)
  call move_law(3, 2, .false.)

  end if

  ! the move on the images; on one image the one-part case
  call move_on_images()

  call conclude()

contains

  ! every image's verdict, printed by the first
  subroutine conclude()
    if (failures .eq. 0) then
       if (this_image() == 1) print *, ''
       if (this_image() == 1) print *, ' ALL PROPOSITIONS ARE TRUE'
    else
       if (this_image() == 1) print *, ''
       if (this_image() == 1) print *, ' FAILURES :', failures
       error stop 'partition_law: a proposition failed'
    end if
  end subroutine conclude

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

  !===================================================================!
  ! H . THE MOVE FROM A GIVEN PARTITION. The mesh is given in M parts,
  ! pi0, and the run wants P, pi; both are many-to-one correspondences
  ! of the cells. The move is R = pi o converse(pi0), holders to
  ! images: compose gives one path a cell, holder -> cell -> image, and
  ! distinct gives the distinct pairs, the move, and maps each path onto
  ! its pair, so that the pairs are the pieces of the common refinement
  ! and each cell's piece is read from the map. Five laws, for every
  ! kind of move:
  !
  !     1  bijection      every cell in one piece; the pieces' cells sum
  !                       to each holder's and to each image's
  !     2  conservation   an extensive field summed into the pieces and
  !                       then into the images equals its sum over pi
  !     3  kind           the kind of R, read from its pairs, is the one
  !                       the order of refinement of pi and pi0 predicts
  !     4  round trip     the move back, pi0 o converse(pi), has the
  !                       same pieces, each pair reversed
  !     5  traffic        the cells moved, of the pieces not already on
  !                       their image, are those whose holder is read by
  !                       another image than their own; none for one to one
  !
  ! Holder h is read by image mod(h - 1, P) + 1. A mesh created from the
  ! geometry is given on every image, each image creating its own
  ! cells: its holders are the images, pi0 = pi.
  !===================================================================!

  subroutine move_law(M, P, from_geometry)

    integer, intent(in) :: M, P
    logical, intent(in) :: from_geometry

    integer, parameter :: cells = 24

    type(many_to_one)                  :: given, chosen, onto, into_pieces, pieces_to_images, pieces_to_holders
    type(many_to_many)                 :: paths, move, back_paths, back
    type(many_to_one)                  :: back_onto
    class(correspondence), allocatable :: reversed
    integer, allocatable               :: holder_of(:), image_of(:), first_pair(:), second_pair(:), cell_of_path(:)
    integer, allocatable               :: piece_of(:), holders(:), images(:), fan_out(:), fan_in(:)
    real(dp), allocatable              :: ones(:), size_of(:), field(:), by_pieces(:), by_images(:), directly(:)
    character(len=16)                  :: predicted, found
    character(len=96)                  :: label
    integer                            :: q, c, h, i, moved, counted
    logical                            :: finer, coarser

    ! the given and the chosen partitions of the chain's cells, by the
    ! library's partitioner; from the geometry, the chosen one itself
    image_of  = owners_of(cells, P)
    holder_of = owners_of(cells, M)
    if (from_geometry) holder_of = image_of
    given  = many_to_one(of=holder_of, from=cells, to=maxval(holder_of))
    chosen = many_to_one(of=image_of , from=cells, to=P)

    ! the move: the paths holder -> cell -> image, their distinct pairs
    ! the pieces, and each cell's piece
    allocate(reversed, source=given % converse())
    call compose(reversed, chosen, paths, first_pair, second_pair)
    call distinct(paths, move, onto)
    cell_of_path = reversed % pair_targets()
    cell_of_path = cell_of_path(first_pair)
    allocate(piece_of(cells))
    piece_of(cell_of_path) = [(onto % image(q), q = 1, onto % count())]
    holders = move % pair_sources()
    images  = move % pair_targets()

    ! the correspondences of the pieces: their cells, their image (the
    ! assembly), their holder (the converse of the disassembly)
    into_pieces       = many_to_one(of=piece_of, from=cells, to=move % count())
    pieces_to_images  = many_to_one(of=images  , from=move % count(), to=P)
    pieces_to_holders = many_to_one(of=holders , from=move % count(), to=maxval(holder_of))

    ! 1. bijection: one path a cell, and the pieces' cells summed
    allocate(ones(cells), source=1.0_dp)
    size_of = into_pieces % sum(ones)
    write(label, '(a,i0,a,i0,a)') 'H  M = ', M, ', P = ', P, ': every cell in one piece, the pieces summing to pi0 and pi'
    if (from_geometry) write(label, '(a,i0,a)') 'H  geometry on P = ', P, ': every cell in one piece, the pieces summing to pi0 and pi'
    call check(trim(label), paths % count() == cells .and. all(count_of(cell_of_path, cells) == 1) .and. &
         & all(pieces_to_images % sum(size_of) == real(count_of(image_of, P), dp)) .and. &
         & all(pieces_to_holders % sum(size_of) == real(count_of(holder_of, maxval(holder_of)), dp)))

    ! 2. conservation: an extensive field, of whole values so that every
    ! sum is exact, into the pieces and then the images, against pi
    field     = [(real(mod(7 * c, 11) + 1, dp), c = 1, cells)]
    by_pieces = into_pieces % sum(field)
    by_images = pieces_to_images % sum(by_pieces)
    directly  = chosen % sum(field)
    call check('   and an extensive field moved through the pieces equals its sum over pi', all(by_images == directly))

    ! 3. kind: predicted by the order of refinement, found from the pairs
    finer   = all([(count_of_distinct(pack(holder_of, image_of == i)) <= 1, i = 1, P)])
    coarser = all([(count_of_distinct(pack(image_of, holder_of == h)) <= 1, h = 1, maxval(holder_of))])
    if (finer .and. coarser) then
       predicted = 'one to one'
    else if (finer) then
       predicted = 'one to many'
    else if (coarser) then
       predicted = 'many to one'
    else
       predicted = 'many to many'
    end if
    fan_out = count_of(holders, maxval(holder_of))
    fan_in  = count_of(images, P)
    if (maxval(fan_out) == 1 .and. maxval(fan_in) == 1) then
       found = 'one to one'
    else if (maxval(fan_in) == 1) then
       found = 'one to many'
    else if (maxval(fan_out) == 1) then
       found = 'many to one'
    else
       found = 'many to many'
    end if
    call check('   and the move is ' // trim(found) // ', as the order of refinement predicts', predicted == found)

    ! 4. round trip: the move back has the same pieces, each reversed
    deallocate(reversed)
    allocate(reversed, source=chosen % converse())
    call compose(reversed, given, back_paths, first_pair, second_pair)
    call distinct(back_paths, back, back_onto)
    call check('   and the move back has the same pieces, each pair reversed', &
         & back % count() == move % count() .and. same_pairs(back % pair_targets(), back % pair_sources(), holders, images))

    ! 5. traffic: the cells of the pieces not on their image, against the
    ! cells whose holder another image reads
    moved   = int(sum(size_of, mask=[(mod(holders(q) - 1, P) + 1 /= images(q), q = 1, move % count())]))
    counted = count([(mod(holder_of(c) - 1, P) + 1 /= image_of(c), c = 1, cells)])
    if (from_geometry) moved = 0
    if (from_geometry) counted = count([(holder_of(c) /= image_of(c), c = 1, cells)])
    write(label, '(a,i0,a)') '   and the cells moved, ', moved, ', are those another image reads'
    call check(trim(label), moved == counted .and. (trim(found) /= 'one to one' .or. moved == 0))

  end subroutine move_law

  ! the owner of each of n cells in a chain cut into k parts by the
  ! library's partitioner, read from each part's share
  function owners_of(n, k) result(owner)
    integer, intent(in)              :: n, k
    integer                          :: owner(n)
    type(stored_directed_graph)              :: g
    type(linear_partitioner)                 :: p
    type(stored_directed_graph), allocatable :: part
    type(finite_set)                         :: share
    integer, allocatable                     :: names(:), owners(:)
    integer                                  :: part_index, l
    g = stored_directed_graph(n, tails=[(l, l = 1, n - 1)], heads=[(l + 1, l = 1, n - 1)])
    owner = 0
    do part_index = 1, k
       p = linear_partitioner(num_parts=k, part=part_index)
       call p % partition_graph(g, part)
       share  = part % share(SIDE_VERTEX)
       names  = share % whole_members()
       owners = share % owners(part % id())
       do l = 1, size(names)
          if (owners(l) == part % id()) owner(names(l)) = part_index
       end do
    end do
  end function owners_of

  ! the number of times each of 1..n appears
  pure function count_of(members, n) result(times)
    integer, intent(in) :: members(:), n
    integer             :: times(n), k
    times = [(count(members == k), k = 1, n)]
  end function count_of

  pure integer function count_of_distinct(members)
    integer, intent(in) :: members(:)
    integer             :: k
    count_of_distinct = count([(all(members(1:k - 1) /= members(k)), k = 1, size(members))])
  end function count_of_distinct

  ! whether two lists of pairs are the same set of pairs
  pure logical function same_pairs(a1, b1, a2, b2)
    integer, intent(in) :: a1(:), b1(:), a2(:), b2(:)
    integer             :: k
    same_pairs = size(a1) == size(a2) .and. &
         & all([(any(a2 == a1(k) .and. b2 == b1(k)), k = 1, size(a1))])
  end function same_pairs

  !===================================================================!
  ! I . THE MOVE ON THE IMAGES. The chain of 720 cells is held by the
  ! images in the library's uniform cut, pi0, and moves to the cuts in
  ! proportion to 1, 2, ..., P, pi: N k (k + 1) / (P (P + 1)). On each
  ! image a share names the cells it held, its own, and the cells it
  ! comes to own, copies of their holders'; the template's co_copy along
  ! the many-to-one of its new cells onto the share brings each value
  ! from its holder, the traffic between the images that share a piece
  ! of the common refinement alone. Five laws:
  !
  !     1  arrival        every new cell's value is its holder's, exactly
  !     2  round trip     the move back, by the converse share, returns
  !                       every held value exactly
  !     3  conservation   the sum of an extensive field over the images,
  !                       by co_sum onto a set named everywhere, is its
  !                       sum over the chain
  !     4  traffic        the copies each image names are the degrees of
  !                       freedom it receives in the move Lagrangian's
  !                       closed form, and the images it reads from and
  !                       sends to are its partners there, d_r
  !     5  time           the act's least time over 20 moves, printed
  !                       beside the bytes it moves, 8 a copy
  !
  ! On one image the move is the one-part case: no copy, no traffic.
  !===================================================================!

  subroutine move_on_images()

    integer, parameter :: cells = 720, trips = 20

    type(many_to_one)     :: forward, backward, total
    type(finite_set)      :: share, back_share
    integer, allocatable  :: holder_of(:), image_of(:), members(:), back_members(:), positions(:)
    integer, allocatable  :: new_cells(:), old_cells(:), takes(:, :)
    real(dp), allocatable :: values(:), arrived(:), returned(:), sums(:)
    real(dp)              :: old_cut(0:num_images()), new_cut(0:num_images()), shared, received, least
    integer               :: P, me, c, k, r, h, wrong, partners, closed_partners, copies
    integer(int64)        :: start, finish, rate
    character(len=96)     :: label

    P  = num_images()
    me = this_image()

    ! the holders, the library's uniform cut, and the images of the cuts
    ! in proportion to the image number
    holder_of = owners_of(cells, P)
    old_cut   = [0.0_dp, [(real(count(holder_of <= k), dp), k = 1, P)]]
    new_cut   = [(real(cells, dp) * real(k * (k + 1), dp) / real(P * (P + 1), dp), k = 0, P)]
    image_of  = [(count(new_cut(1:P - 1) < real(c, dp) - 0.5_dp) + 1, c = 1, cells)]
    new_cells = pack([(c, c = 1, cells)], image_of == me)
    old_cells = pack([(c, c = 1, cells)], holder_of == me)

    ! the share: the cells held, then the new cells held by another, each
    ! owned by its holder; the many-to-one of the new cells onto it
    members   = [old_cells, pack(new_cells, holder_of(new_cells) /= me)]
    share     = finite_set(size(members), whole=members, owners=holder_of(members))
    positions = [(findloc(members, new_cells(k), dim=1), k = 1, size(new_cells))]
    forward   = many_to_one(of=positions, from=finite_set(size(new_cells)), to=share)

    ! 1. arrival: the holders' values, whole numbers, copied to the new cells
    values = merge(cell_value(members), 0.0_dp, holder_of(members) == me)
    allocate(arrived(size(new_cells)))
    call forward % co_copy(values, into=arrived)
    wrong = count(arrived /= cell_value(new_cells))
    call co_sum(wrong)
    write(label, '(a,i0,a)') 'I  on ', P, ' images: every new cell''s value is its holder''s, exactly'
    call check(trim(label), wrong == 0)

    ! 2. round trip: the share of the new owners, the old cells copied back
    back_members = [new_cells, pack(old_cells, image_of(old_cells) /= me)]
    back_share   = finite_set(size(back_members), whole=back_members, owners=image_of(back_members))
    positions    = [(findloc(back_members, old_cells(k), dim=1), k = 1, size(old_cells))]
    backward     = many_to_one(of=positions, from=finite_set(size(old_cells)), to=back_share)
    values       = [arrived, [(0.0_dp, k = 1, size(back_members) - size(new_cells))]]
    allocate(returned(size(old_cells)))
    call backward % co_copy(values, into=returned)
    wrong = count(returned /= cell_value(old_cells))
    call co_sum(wrong)
    call check('   and the move back returns every held value exactly', wrong == 0)

    ! 3. conservation: the new cells' values summed onto a set named
    ! everywhere, each pair of proportion one
    total = many_to_one(of=[(1, k = 1, size(new_cells))], from=finite_set(size(new_cells)), &
         &              to=finite_set(1, everywhere=.true.))
    allocate(sums(1), source=0.0_dp)
    call total % co_sum(arrived, into=sums, proportions=[(1.0_dp, k = 1, size(new_cells))])
    call check('   and the sum over the images of the moved field is its sum over the chain', &
         & sums(1) == sum(cell_value([(c, c = 1, cells)])))

    ! 4. traffic: the copies against the closed form of the degrees of
    ! freedom received, and the images read from or sent to against the
    ! partners of the intervals
    copies   = count(holder_of(members) /= me)
    shared   = max(0.0_dp, min(new_cut(me), old_cut(me)) - max(new_cut(me - 1), old_cut(me - 1)))
    received = (new_cut(me) - new_cut(me - 1)) - shared
    allocate(takes(P, P), source=0)
    do k = 1, size(members)
       if (holder_of(members(k)) /= me) takes(me, holder_of(members(k))) = 1
    end do
    call co_sum(takes)
    partners = count([(takes(me, h) == 1 .or. takes(h, me) == 1, h = 1, P)])
    closed_partners = count([(h /= me .and. min(old_cut(h), new_cut(me)) - max(old_cut(h - 1), new_cut(me - 1)) > 0.0_dp &
         &              .or. h /= me .and. min(old_cut(me), new_cut(h)) - max(old_cut(me - 1), new_cut(h - 1)) > 0.0_dp, &
         &              h = 1, P)])
    wrong = merge(0, 1, real(copies, dp) == received .and. partners == closed_partners)
    call co_sum(wrong)
    call check('   and each image''s copies are the dofs it receives, its readers and senders its partners d_r', &
         & wrong == 0)

    ! 5. time: the least of 20 moves on the slowest image, the traffic
    ! formed by the first act
    least = huge(1.0_dp)
    do r = 1, trips
       sync all
       call system_clock(start, rate)
       call forward % co_copy(cell_value(members) * merge(1.0_dp, 0.0_dp, holder_of(members) == me), into=arrived)
       call system_clock(finish)
       least = min(least, real(finish - start, dp) / real(rate, dp))
    end do
    call co_max(least)
    copies = count(holder_of(members) /= me)
    call co_max(copies)
    if (me == 1) write(*,'(a,es10.3,a,i0,a)') '      the move''s least time ', least * 1.0e9_dp, &
         & ' ns, the busiest image receiving ', 8 * copies, ' bytes'

  end subroutine move_on_images

  ! the value of each cell, a whole number, so that every sum is exact
  elemental real(dp) function cell_value(c)
    integer, intent(in) :: c
    cell_value = real(mod(7 * c, 11) + 1, dp)
  end function cell_value

  subroutine check(label, satisfied)

    character(len=*), intent(in) :: label
    logical         , intent(in) :: satisfied

    if (satisfied) then
       if (this_image() == 1) print *, ' PASS : ', label
    else
       if (this_image() == 1) print *, ' FAIL : ', label
       failures = failures + 1
    end if

  end subroutine check

end program partition_law
