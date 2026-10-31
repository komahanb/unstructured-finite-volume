!=====================================================================!
! Module that states the product graph: the directed graph whose
! vertices are the pairs of two graphs' vertices and whose edges are
! the edges of each factor lifted along every vertex of the other,
!
!      V = V_A x V_B
!      E = E_A x V_B  +  V_A x E_B
!
! An edge of A from a to a' lifted at b runs from (a, b) to (a', b);
! an edge of B from b to b' lifted at a runs from (a, b) to (a, b').
! An edge of a factor without a head, a boundary face, lifts to edges
! without a head.
!
!      A:  1 --> 2         B:  1 --> 2
!
!      A x B, vertex (a, b) at (a - 1) nB + b:
!
!          (1,1) --> (1,2)         the edge of B lifted at a = 1
!            |         |
!            v         v           the edge of A lifted at b = 1, 2
!          (2,1) --> (2,2)         the edge of B lifted at a = 2
!
! This is the shape of a block of a march: the moments of a step (the
! family's connectivity) times the points of the region (the method's
! graph), so that a time stencil is T x I, a space stencil I x S, and
! the partitioner cuts the block as it cuts a mesh. The product is a
! stored directed graph, with the queries of the factors beside it:
! which pair a vertex is, which vertex a pair is, which factor an edge
! was lifted from, at which member of the other factor, and which edge
! of the factor it is. The edges of A come first, factor edge outer and
! lifted member inner, then the edges of B, lifting member outer and
! factor edge inner.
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

   contains

     procedure :: num_factor_vertices
     procedure :: num_factor_edges
     procedure :: vertex_of
     procedure :: member
     procedure :: lifted_edge
     procedure :: edge_factor
     procedure :: factor_edge
     procedure :: lifting_member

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
  ! Returns the edge of the product that is the edge of a factor
  ! lifted at a member of the other factor
  !===================================================================!

  pure integer function lifted_edge(this, factor, edge, at)

    class(product_graph), intent(in) :: this
    integer             , intent(in) :: factor, edge, at

    if (factor == FIRST_FACTOR) then
       lifted_edge = (edge - 1) * this % num_b + at
    else
       lifted_edge = this % edges_a * this % num_b + (at - 1) * this % edges_b + edge
    end if

  end function lifted_edge

  !===================================================================!
  ! Returns the factor an edge of the product was lifted from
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
  ! was lifted at
  !===================================================================!

  pure integer function lifting_member(this, edge)

    class(product_graph), intent(in) :: this
    integer             , intent(in) :: edge

    if (edge <= this % edges_a * this % num_b) then
       lifting_member = mod(edge - 1, this % num_b) + 1
    else
       lifting_member = (edge - this % edges_a * this % num_b - 1) / this % edges_b + 1
    end if

  end function lifting_member

end module view_directed_product
