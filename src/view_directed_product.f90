!=====================================================================!
! Module that states the product graph: the Cartesian product A x B
! of two directed graphs, whose vertices are the pairs of the factors'
! vertices and whose edges are the pairs of an edge of one factor and
! a vertex of the other,
!
!      V = V_A x V_B
!      E = E_A x V_B  +  V_A x E_B
!
! The edge (e, b), e from a to a' in A, runs from (a, b) to (a', b);
! the edge (a, e), e from b to b' in B, runs from (a, b) to (a, b').
! An edge of a factor without a head, a boundary face, gives edges
! without a head.
!
!      A:  1 --> 2         B:  1 --> 2
!
!      A x B, vertex (a, b) at (a - 1) nB + b:
!
!          (1,1) --> (1,2)         the edge (1, e) of B's edge e
!            |         |
!            v         v           the edges (e, 1), (e, 2) of A's edge e
!          (2,1) --> (2,2)         the edge (2, e) of B's edge e
!
! This is the shape of a block of a march: the moments of a step (the
! family's connectivity) times the points of the region (the method's
! graph), so that a time stencil is T x I, a space stencil I x S, and
! the partitioner cuts the block as it cuts a mesh. The product is a
! stored directed graph, with the queries of the factors beside it:
! which pair a vertex is, which vertex a pair is, which factor an edge
! comes from, which edge of that factor it is, and which member of the
! other factor it is paired with. The edges of A come first, factor
! edge outer and paired member inner, then the edges of B, paired
! member outer and factor edge inner.
!
! The projection of a graph on the product's vertices onto a factor
! is the graph on the factor's vertices with an edge from the member
! of each edge's tail to the member of its head, in the order of the
! edges, an edge within one member, or without a head, dropped: the
! coupling of the points of a block from the coupling of its
! unknowns, the unknowns the product of the points and a tuple's
! components.
!
!      unknowns   (1,1) -- (2,1)        onto the points    1 -- 2
!                 (1,2)    (2,2)
!
! The projection is a graph on the factor's own vertices, its vertex
! carrier the factor's by identity: a field on the points of a block
! is a field on the coupling of its points, and the partitioner that
! cuts the coupling restricts the field along the same relation.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module view_directed_product

  use view_directed       , only : directed_graph
  use view_directed_stored, only : stored_directed_graph

  implicit none

  private

  public :: product_graph
  public :: FIRST_FACTOR, SECOND_FACTOR

  ! The two factors, a finite axis
  integer, parameter :: FIRST_FACTOR  = 1
  integer, parameter :: SECOND_FACTOR = 2

  !-------------------------------------------------------------------!
  ! Type that models a stored directed graph that is the product of
  ! two directed graphs, with the counts of the factors
  !-------------------------------------------------------------------!

  type, extends(stored_directed_graph) :: product_graph

     integer, private :: num_a  = 0
     integer, private :: num_b  = 0
     integer, private :: edges_a = 0
     integer, private :: edges_b = 0

     ! The vertices of each factor, a graph without edges on the
     ! factor's vertex carrier, on which a projection is formed
     type(stored_directed_graph), private :: factor_vertices(2)

   contains

     procedure :: num_factor_vertices
     procedure :: num_factor_edges
     procedure :: vertex_of
     procedure :: member
     procedure :: edge_of
     procedure :: edge_factor
     procedure :: factor_edge
     procedure :: edge_member
     procedure :: projection

  end type product_graph

  interface product_graph
     module procedure create
  end interface product_graph

contains

  !===================================================================!
  ! Creates the product of two directed graphs. Fortran has no call to
  ! a parent's constructor, so the parent part is built and assigned
  ! whole, and the factors' counts are attached after it.
  !===================================================================!

  type(product_graph) function create(a, b) result(this)

    class(directed_graph), intent(in) :: a, b

    integer, allocatable :: tails(:), heads(:)
    integer              :: na, nb, nea, neb, e, v, k, tail, head

    na  = a % num_vertices()
    nb  = b % num_vertices()
    nea = a % num_edges()
    neb = b % num_edges()
    allocate(tails(nea * nb + na * neb), heads(nea * nb + na * neb))
    k = 0
    do e = 1, nea
       tail = a % edge_tail(e)
       head = 0
       if (a % edge_has_head(e)) head = a % edge_head(e)
       do v = 1, nb
          k = k + 1
          tails(k) = (tail - 1) * nb + v
          heads(k) = 0
          if (head > 0) heads(k) = (head - 1) * nb + v
       end do
    end do
    do v = 1, na
       do e = 1, neb
          k = k + 1
          tails(k) = (v - 1) * nb + b % edge_tail(e)
          heads(k) = 0
          if (b % edge_has_head(e)) heads(k) = (v - 1) * nb + b % edge_head(e)
       end do
    end do

    this % stored_directed_graph = stored_directed_graph(na * nb, tails=tails, heads=heads)
    this % num_a   = na
    this % num_b   = nb
    this % edges_a = nea
    this % edges_b = neb
    this % factor_vertices(FIRST_FACTOR)  = stored_directed_graph(na, tails=[integer ::], heads=[integer ::], &
         & vertices_of=a)
    this % factor_vertices(SECOND_FACTOR) = stored_directed_graph(nb, tails=[integer ::], heads=[integer ::], &
         & vertices_of=b)

  end function create

  !===================================================================!
  ! Returns the count of a factor's vertices
  !===================================================================!

  pure integer function num_factor_vertices(this, factor)

    class(product_graph), intent(in) :: this
    integer             , intent(in) :: factor

    num_factor_vertices = merge(this % num_a, this % num_b, factor == FIRST_FACTOR)

  end function num_factor_vertices

  !===================================================================!
  ! Returns the count of a factor's edges
  !===================================================================!

  pure integer function num_factor_edges(this, factor)

    class(product_graph), intent(in) :: this
    integer             , intent(in) :: factor

    num_factor_edges = merge(this % edges_a, this % edges_b, factor == FIRST_FACTOR)

  end function num_factor_edges

  !===================================================================!
  ! Returns the vertex of the pair (a, b)
  !===================================================================!

  pure integer function vertex_of(this, a, b)

    class(product_graph), intent(in) :: this
    integer             , intent(in) :: a, b

    vertex_of = (a - 1) * this % num_b + b

  end function vertex_of

  !===================================================================!
  ! Returns the member of a factor that a vertex is the pair of
  !===================================================================!

  pure integer function member(this, factor, vertex)

    class(product_graph), intent(in) :: this
    integer             , intent(in) :: factor, vertex

    if (factor == FIRST_FACTOR) then
       member = (vertex - 1) / this % num_b + 1
    else
       member = mod(vertex - 1, this % num_b) + 1
    end if

  end function member

  !===================================================================!
  ! Returns the edge of the product that is the pair of an edge of a
  ! factor and a member of the other factor
  !===================================================================!

  pure integer function edge_of(this, factor, edge, at)

    class(product_graph), intent(in) :: this
    integer             , intent(in) :: factor, edge, at

    if (factor == FIRST_FACTOR) then
       edge_of = (edge - 1) * this % num_b + at
    else
       edge_of = this % edges_a * this % num_b + (at - 1) * this % edges_b + edge
    end if

  end function edge_of

  !===================================================================!
  ! Returns the factor an edge of the product comes from
  !===================================================================!

  pure integer function edge_factor(this, edge)

    class(product_graph), intent(in) :: this
    integer             , intent(in) :: edge

    edge_factor = merge(FIRST_FACTOR, SECOND_FACTOR, edge <= this % edges_a * this % num_b)

  end function edge_factor

  !===================================================================!
  ! Returns the edge of its factor that an edge of the product is
  !===================================================================!

  pure integer function factor_edge(this, edge)

    class(product_graph), intent(in) :: this
    integer             , intent(in) :: edge

    if (edge <= this % edges_a * this % num_b) then
       factor_edge = (edge - 1) / this % num_b + 1
    else
       factor_edge = mod(edge - this % edges_a * this % num_b - 1, this % edges_b) + 1
    end if

  end function factor_edge

  !===================================================================!
  ! Returns the member of the other factor that an edge of the product
  ! is paired with
  !===================================================================!

  pure integer function edge_member(this, edge)

    class(product_graph), intent(in) :: this
    integer             , intent(in) :: edge

    if (edge <= this % edges_a * this % num_b) then
       edge_member = mod(edge - 1, this % num_b) + 1
    else
       edge_member = (edge - this % edges_a * this % num_b - 1) / this % edges_b + 1
    end if

  end function edge_member

  !===================================================================!
  ! Returns the projection of a graph on the product's vertices onto a
  ! factor: an edge from the member of each edge's tail to the member
  ! of its head, in the order of the edges, an edge within one member
  ! or without a head dropped. A graph of another vertex count than
  ! the product is invalid input.
  !===================================================================!

  function projection(this, g, factor) result(projected)

    class(product_graph) , intent(in) :: this
    class(directed_graph), intent(in) :: g
    integer              , intent(in) :: factor
    type(stored_directed_graph)       :: projected

    integer, allocatable :: tails(:), heads(:)
    integer              :: e, n, tail, head
    character(len=250)   :: message

    if (g % num_vertices() /= this % num_vertices()) then
       write(message,'(a,i0,a,i0)') 'view_directed_product: the graph projected has one vertex per vertex of the &
            &product; vertices = ', g % num_vertices(), ', product = ', this % num_vertices()
       error stop trim(message)
    end if
    allocate(tails(g % num_edges()), heads(g % num_edges()))
    n = 0
    do e = 1, g % num_edges()
       if (.not. g % edge_has_head(e)) cycle
       tail = this % member(factor, g % edge_tail(e))
       head = this % member(factor, g % edge_head(e))
       if (tail == head) cycle
       n = n + 1
       tails(n) = tail
       heads(n) = head
    end do
    projected = stored_directed_graph(this % num_factor_vertices(factor), tails=tails(1:n), heads=heads(1:n), &
         & vertices_of=this % factor_vertices(factor))

  end function projection

end module view_directed_product
