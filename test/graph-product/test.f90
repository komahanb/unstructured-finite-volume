!=====================================================================!
! THE PRODUCT GRAPH LAWS. The product A x B of two directed graphs has
! the vertices V_A x V_B and the edges E_A x V_B + V_A x E_B, the
! pairs of an edge of one factor and a vertex of the other. The laws:
!
!   counts      |V| = |V_A| |V_B|,  |E| = |E_A| |V_B| + |V_A| |E_B|
!   pairs       member(1, vertex_of(a, b)) = a, member(2, ..) = b,
!               and vertex_of(member(1, v), member(2, v)) = v
!   pairing     the edge (e, b), e from a to a' in A, runs from (a, b)
!               to (a', b), an edge without a head giving one without
!               a head; the edge (a, e) of B alike; and edge_factor,
!               factor_edge and edge_member invert edge_of
!   restriction the edges paired with one member of B, read on the
!               vertices of A, are the edges of A; alike for B
!   transpose   (A x B)^T = A^T x B^T, edge for edge
!   partition   assemble(partition(A x B)) = A x B at one part, and
!               at two parts every vertex is owned by exactly one
!   projection  the product's own edges projected onto A are A's
!               edges, each once per member of B, in order, the edges
!               of B dropped as edges within one member of A; and the
!               projection is on A's own vertices, the same carrier
!
! A is a chain of three moments with an edge without a head, B a
! diamond with a boundary edge and an isolated vertex; the transpose
! law on factors without such edges.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

program test_graph_product

  use view_directed        , only : SIDE_VERTEX
  use view_directed_stored , only : stored_directed_graph
  use view_directed_product, only : product_graph, FIRST_FACTOR, SECOND_FACTOR
  use transform_partitioner, only : partitioner, breadth_first_partitioner, linear_partitioner
  use graph_fractal        , only : graph
  use map_set              , only : finite_set

  implicit none

  type(stored_directed_graph) :: a, b
  type(product_graph)         :: g
  integer                     :: nfail

  nfail = 0

  write(*,'(1x,a)') "============================================="
  write(*,'(1x,a)') "product graph law suite"
  write(*,'(1x,a)') "============================================="

  a = stored_directed_graph(3, tails=[1, 2, 3], heads=[2, 3, 0])
  b = stored_directed_graph(5, tails=[1, 1, 2, 3, 4], heads=[2, 3, 4, 4, 0])
  g = product_graph(a, b)

  call check_counts(g, a, b, nfail)
  call check_pairs(g, a, b, nfail)
  call check_pairing(g, a, b, nfail)
  call check_restriction(g, a, b, nfail)
  call check_transpose(nfail)
  call check_partition(g, nfail)
  call check_projection(g, a, b, nfail)

  if (nfail .eq. 0) then
     write(*,'(1x,a)') "ALL PROPOSITIONS ARE TRUE"
  else
     write(*,'(1x,a,i0)') "FAILURES : ", nfail
     error stop 'graph-product: a proposition failed'
  end if

contains

  subroutine check_counts(g, a, b, nfail)
    type(product_graph)        , intent(in)    :: g
    type(stored_directed_graph), intent(in)    :: a, b
    integer                    , intent(inout) :: nfail
    call report(g % num_vertices() .eq. a % num_vertices() * b % num_vertices() .and. &
         & g % num_edges() .eq. a % num_edges() * b % num_vertices() + a % num_vertices() * b % num_edges() .and. &
         & g % num_factor_vertices(FIRST_FACTOR) .eq. a % num_vertices() .and. &
         & g % num_factor_vertices(SECOND_FACTOR) .eq. b % num_vertices() .and. &
         & g % num_factor_edges(FIRST_FACTOR) .eq. a % num_edges() .and. &
         & g % num_factor_edges(SECOND_FACTOR) .eq. b % num_edges(), &
         & "counts: |V| = |V_A| |V_B| and |E| = |E_A| |V_B| + |V_A| |E_B|, 15 vertices and 25 edges", nfail)
  end subroutine check_counts

  subroutine check_pairs(g, a, b, nfail)
    type(product_graph)        , intent(in)    :: g
    type(stored_directed_graph), intent(in)    :: a, b
    integer                    , intent(inout) :: nfail
    integer :: ia, ib, v
    logical :: satisfied
    satisfied = .true.
    do ia = 1, a % num_vertices()
       do ib = 1, b % num_vertices()
          v  = g % vertex_of(ia, ib)
          satisfied = satisfied .and. v .ge. 1 .and. v .le. g % num_vertices() &
               & .and. g % member(FIRST_FACTOR, v) .eq. ia .and. g % member(SECOND_FACTOR, v) .eq. ib
       end do
    end do
    do v = 1, g % num_vertices()
       satisfied = satisfied .and. g % vertex_of(g % member(FIRST_FACTOR, v), g % member(SECOND_FACTOR, v)) .eq. v
    end do
    call report(satisfied, "pairs: member and vertex_of invert each other on every vertex", nfail)
  end subroutine check_pairs

  subroutine check_pairing(g, a, b, nfail)
    type(product_graph)        , intent(in)    :: g
    type(stored_directed_graph), intent(in)    :: a, b
    integer                    , intent(inout) :: nfail
    integer :: e, v, le
    logical :: satisfied, inverts, heads
    satisfied = .true.; inverts = .true.; heads = .true.
    do e = 1, a % num_edges()
       do v = 1, b % num_vertices()
          le = g % edge_of(FIRST_FACTOR, e, v)
          satisfied = satisfied .and. g % edge_tail(le) .eq. g % vertex_of(a % edge_tail(e), v)
          heads = heads .and. (g % edge_has_head(le) .eqv. a % edge_has_head(e))
          if (a % edge_has_head(e)) satisfied = satisfied .and. g % edge_head(le) .eq. g % vertex_of(a % edge_head(e), v)
          inverts = inverts .and. g % edge_factor(le) .eq. FIRST_FACTOR .and. g % factor_edge(le) .eq. e &
               & .and. g % edge_member(le) .eq. v
       end do
    end do
    do v = 1, a % num_vertices()
       do e = 1, b % num_edges()
          le = g % edge_of(SECOND_FACTOR, e, v)
          satisfied = satisfied .and. g % edge_tail(le) .eq. g % vertex_of(v, b % edge_tail(e))
          heads = heads .and. (g % edge_has_head(le) .eqv. b % edge_has_head(e))
          if (b % edge_has_head(e)) satisfied = satisfied .and. g % edge_head(le) .eq. g % vertex_of(v, b % edge_head(e))
          inverts = inverts .and. g % edge_factor(le) .eq. SECOND_FACTOR .and. g % factor_edge(le) .eq. e &
               & .and. g % edge_member(le) .eq. v
       end do
    end do
    call report(satisfied, "pairing: the edge of a factor's edge and a member joins the pairs of its ends", nfail)
    call report(heads, "pairing: an edge without a head gives edges without a head", nfail)
    call report(inverts, "pairing: edge_factor, factor_edge and edge_member invert edge_of", nfail)
  end subroutine check_pairing

  ! The edges paired with one member of the other factor, read on the
  ! factor's vertices, are the factor's edges: the same tails and heads
  ! in the factor's own numbering
  subroutine check_restriction(g, a, b, nfail)
    type(product_graph)        , intent(in)    :: g
    type(stored_directed_graph), intent(in)    :: a, b
    integer                    , intent(inout) :: nfail
    integer :: e, le, at
    logical :: satisfied
    satisfied = .true.
    do at = 1, b % num_vertices()
       do e = 1, a % num_edges()
          le = g % edge_of(FIRST_FACTOR, e, at)
          satisfied = satisfied .and. g % member(FIRST_FACTOR, g % edge_tail(le)) .eq. a % edge_tail(e) &
               & .and. g % member(SECOND_FACTOR, g % edge_tail(le)) .eq. at
          if (a % edge_has_head(e)) satisfied = satisfied .and. g % member(FIRST_FACTOR, g % edge_head(le)) .eq. a % edge_head(e)
       end do
    end do
    do at = 1, a % num_vertices()
       do e = 1, b % num_edges()
          le = g % edge_of(SECOND_FACTOR, e, at)
          satisfied = satisfied .and. g % member(SECOND_FACTOR, g % edge_tail(le)) .eq. b % edge_tail(e) &
               & .and. g % member(FIRST_FACTOR, g % edge_tail(le)) .eq. at
          if (b % edge_has_head(e)) satisfied = satisfied .and. g % member(SECOND_FACTOR, g % edge_head(le)) .eq. b % edge_head(e)
       end do
    end do
    call report(satisfied, "restriction: the edges paired with one member of the other factor are the factor's edges", nfail)
  end subroutine check_restriction

  ! (A x B)^T = A^T x B^T: the transpose of the product has the edges of
  ! the product of the transposes, edge for edge, on factors whose
  ! every edge has a head
  subroutine check_transpose(nfail)
    integer, intent(inout) :: nfail
    type(stored_directed_graph) :: p, q, pt
    type(product_graph)         :: g, gt
    integer                     :: e
    logical                     :: satisfied
    p  = stored_directed_graph(3, tails=[1, 2], heads=[2, 3])
    q  = stored_directed_graph(2, tails=[1], heads=[2])
    g  = product_graph(p, q)
    gt = product_graph(p % transpose(), q % transpose())
    pt = g % transpose()
    satisfied = pt % num_edges() .eq. gt % num_edges()
    do e = 1, g % num_edges()
       satisfied = satisfied .and. pt % edge_tail(e) .eq. gt % edge_tail(e) .and. pt % edge_head(e) .eq. gt % edge_head(e)
    end do
    call report(satisfied, "transpose: (A x B)^T = A^T x B^T, edge for edge", nfail)
  end subroutine check_transpose

  ! The partitioner cuts the product as it cuts a mesh: at one part
  ! the part in the whole's names restores it exactly; at two parts
  ! every vertex is owned by exactly one part
  subroutine check_partition(g, nfail)
    type(product_graph), intent(in)    :: g
    integer            , intent(inout) :: nfail
    class(partitioner), allocatable                  :: p
    type(stored_directed_graph)        :: back
    type(finite_set)                   :: share
    type(stored_directed_graph), allocatable :: part
    integer, allocatable               :: owned(:), names(:), owners(:)
    integer                            :: k, v, e
    logical                            :: satisfied
    p = linear_partitioner(num_parts=1, part=1)
    call p % partition_graph(g, part)
    ! the part's edges renamed to the whole's vertices
    share = part % share(SIDE_VERTEX)
    names = share % whole_members()
    back  = stored_directed_graph(g % num_vertices(), tails=[(names(part % edge_tail(e)), e = 1, part % num_edges())], &
         & heads=[(merge(names(max(part % edge_head(e), 1)), 0, part % edge_has_head(e)), e = 1, part % num_edges())])
    satisfied = back % num_vertices() .eq. g % num_vertices() .and. back % num_edges() .eq. g % num_edges()
    do e = 1, min(back % num_edges(), g % num_edges())
       satisfied = satisfied .and. back % edge_tail(e) .eq. g % edge_tail(e) &
            & .and. (back % edge_has_head(e) .eqv. g % edge_has_head(e))
    end do
    call report(satisfied, "partition: assemble(partition(A x B)) = A x B at one part", nfail)
    allocate(owned(g % num_vertices()), source=0)
    do k = 1, 2
       p = breadth_first_partitioner(num_parts=2, part=k)
       call p % partition_graph(g, part)
       share  = part % share(SIDE_VERTEX)
       names  = share % whole_members()
       owners = share % owners(k)
       do v = 1, part % num_vertices()
          if (owners(v) .eq. k) owned(names(v)) = owned(names(v)) + 1
       end do
    end do
    call report(all(owned .eq. 1), "partition: at two parts every vertex of A x B is owned by exactly one part", nfail)
  end subroutine check_partition

  ! The product's own edges projected onto the first factor are the
  ! first factor's edges with a head, each once per member of the
  ! second, factor edge outer; the second factor's edges join two
  ! pairs of one member of the first and are dropped
  subroutine check_projection(g, a, b, nfail)
    type(product_graph)        , intent(in)    :: g
    type(stored_directed_graph), intent(in)    :: a, b
    integer                    , intent(inout) :: nfail
    type(stored_directed_graph) :: p
    type(graph)                 :: pv, av, bv
    integer                     :: e, v, k
    logical                     :: satisfied
    p = g % projection(g, FIRST_FACTOR)
    satisfied = p % num_vertices() .eq. a % num_vertices()
    k = 0
    do e = 1, a % num_edges()
       if (.not. a % edge_has_head(e)) cycle
       do v = 1, b % num_vertices()
          k = k + 1
          satisfied = satisfied .and. k .le. p % num_edges()
          if (.not. satisfied) exit
          satisfied = satisfied .and. p % edge_tail(k) .eq. a % edge_tail(e) .and. p % edge_head(k) .eq. a % edge_head(e)
       end do
    end do
    satisfied = satisfied .and. p % num_edges() .eq. k
    call report(satisfied, "projection: A x B onto A gives A's edges once per member of B, B's edges dropped", nfail)
    pv = p % vertex_set()
    av = a % vertex_set()
    bv = b % vertex_set()
    call report(pv % same_as(av) .and. .not. pv % same_as(bv), &
         & "projection: on A's own vertices, the same carrier, not B's", nfail)
    p  = g % projection(g, SECOND_FACTOR)
    pv = p % vertex_set()
    call report(pv % same_as(bv) .and. .not. pv % same_as(av), &
         & "projection: onto B, on B's own vertices", nfail)
  end subroutine check_projection

  subroutine report(passes, label, nfail)
    logical         , intent(in)    :: passes
    character(len=*), intent(in)    :: label
    integer         , intent(inout) :: nfail
    if (passes) then
       write(*,'(1x,a,a)') "PASS : ", label
    else
       write(*,'(1x,a,a)') "FAIL : ", label
       nfail = nfail + 1
    end if
  end subroutine report

end program test_graph_product
