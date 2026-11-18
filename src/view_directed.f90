!=====================================================================!
! Module that states the directed graph, as a view of the kernel
! graph:
!
!            D = ( V, E, tail, head )
!
!            V              vertex set identity, and its count
!            E              edge set identity, and its count
!            tail, head     E -> V
!
! Its transpose D^T = ( V, E, head, tail ) is the same view read in
! the reverse orientation: a stored graph stores both orientations and
! switches between them without rebuilding an edge, so that
! (D^T)^T = D exactly.
!
! That is the whole of the role. `directed` is what the structure is,
! two finite domains and two maps between them, and it is a view over
! the ontology, never a kind of graph.
!
! Named vertex and edge subsets are not extra structure: each is a
! subobject of V or of E, returned as a set graph identity and
! described in the caller's set store. Neighbourhood queries are
! compositions of tail and head, materialized because they are called
! inside loops.
!
! This module was split out of graph_grammar, which had become the one
! module every legacy dependency passed through
! (doc/final-codebase-cutover-plan.md, PR2). The type was renamed from
! `graph`, and then from `ordinary_` to `directed_`, because
! `ordinary` names no mathematical role and `directed` names the role
! this contract has.
!
! What this module exports: one name, the abstract type. graph is
! imported to write the signatures below and is not re-exported; a
! consumer that requires the kernel graph imports it from the kernel,
! which defines it. Importing a name to write a declaration is not the
! same as re-exporting it.
!
! What a graph is made of. A vertex is a member of V. An edge joins
! two vertices, tail to head:
!
!                            e
!                     i ----------> j       edge_tail(e) = i
!                                           edge_head(e) = j
!                                           edge_has_head(e) = .true.
!
!                            b
!                     i ----------o         edge_tail(b) = i
!                                           edge_has_head(b) = .false.
!
! The second edge is attached to vertex i alone. That is a boundary
! face, and this is how it is written without introducing a fictitious
! cell beyond the boundary.
!
! Can a graph change? No. Everything a graph stores, its structure,
! its tags and its relation to the whole it was partitioned from, is
! set at construction, and no procedure below accepts data afterwards.
! When an operation computes a new quantity, the result is returned
! through that operation's output argument. The reason is
! repeatability: the same query on a graph evaluated twice returns the
! same value twice, whatever executed between the two evaluations.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module view_directed

  !-------------------------------------------------------------------!
  ! The domain is a graph, and its interpretation is the caller's.
  !
  ! graph is the kernel's graph, renamed on import for one reason only:
  ! this module and the kernel both define graph types, and a reader of
  ! a signature must be able to tell which. The collision is gone: the
  ! abstract type below is `directed_graph` now, and no other module
  ! exports a type called `graph` to any module that uses this one.
  ! What remains is a convenience rename, not a disambiguation.
  !
  ! A domain-producing symbol here returns which set. Where the result
  ! is a set the graph already stores, the identity is all the symbol
  ! returns, and the caller reconstructs the extension from a count it
  ! can already read. Where the result is a subset declared on demand,
  ! the symbol writes its extension, name and embedding into one set
  ! store. The graph does not own those associated data, and callers no
  ! longer pass three maps through every signature.
  !-------------------------------------------------------------------!

  use graph_fractal, only : graph
  use map_set_store, only : set_store
  use relation_correspondence, only : many_to_one

  implicit none

  private

  public :: directed_graph
  public :: forward, reverse

  ! The two orientations a directed view is read in: along its edges,
  ! tail before head, or against them, which is reading its transpose
  integer, parameter :: forward = 1
  integer, parameter :: reverse = 2
  public :: SIDE_VERTEX
  public :: incidence, incidence_roles
  public :: SIDE_EDGE

  ! The two sides of a directed graph an operation's output may be
  ! defined on. Output-side identity only, not field-domain identity
  ! and not a subset: domains are set graph identities.
  integer, parameter :: SIDE_VERTEX = 1
  integer, parameter :: SIDE_EDGE   = 2

  !-------------------------------------------------------------------!
  ! Type that models the structure query interface of a directed
  ! graph.
  !
  ! Fifteen symbols, all queries: identity, counts, incidence, the
  ! tagged edge set, and neighbourhoods. A graph returns values; it
  ! performs no algorithm. Algorithms are applied to it from the levels
  ! above, which is what keeps this contract small.
  !
  ! The graph stores no values. A field references its domain; the
  ! reference never points the other way. What an operation reads is
  ! passed at construction, as a field argument the compiler can check;
  ! a name passed as a string would defer the same binding to run time.
  ! Vocabulary that names particular data (a cell volume, a face
  ! normal) belongs to the level that defines those quantities, as
  ! typed procedures on its concretes, never as string keys here. The
  ! one string below is the tag, and it is data, not a symbol: it
  ! originates outside the code, in the mesh file that named its
  ! boundary groups.
  !
  ! A named set is a set graph. The whole sets are the graph's own
  ! carriers: one stable identity, queried twice, returning the same
  ! identity. The subsets declared on demand return a new identity and
  ! bind its extension into the caller's set store,
  !
  !      vertex_set             tagged_edges('edge')
  !      the vertex carrier     a new set { 11 14 19 } c--> edges
  !
  ! and membership, size, order and position are queries on the
  ! representation the caller stores, not on the graph, which records
  ! only which set it named.
  !
  ! A part graph is still a graph. Its members on either side are a
  ! share of the whole's, each with its whole member and its owner, so
  ! that a transfer between the part and the whole reads them.
  !
  ! The hierarchy, stated once. Three types, three roles, three names:
  !
  !     graph_fractal        :: graph                   the ontology, G=(B1,B2)
  !     view_directed        :: directed_graph          this contract, D
  !     view_directed_stored :: stored_directed_graph   one stored realization
  !
  ! The migration state that made this type share the ontology's name
  ! is resolved. What remains of it is the module name
  ! view_directed_stored, which states less than the type inside it
  ! does. Do not present this as ontology, and add no new concretion:
  ! one realization is what a contract needs to be instantiated.
  !-------------------------------------------------------------------!

  type, abstract :: directed_graph

   contains

     ! Identity and size
     procedure(directed_id_interface)    , deferred :: id
     procedure(directed_count_interface) , deferred :: num_vertices
     procedure(directed_count_interface) , deferred :: num_edges

     ! The carrier map (migration, AGENTS.md 5B): the graph's two
     ! persistent declared domains, for consumers that must determine
     ! which set a field domain is defined on. This root is already
     ! explicitly the directed vertex/edge contract: V and E, by
     ! identity.
     procedure(member_set_interface), deferred :: vertex_set
     procedure(member_set_interface), deferred :: edge_set

     ! Incidence: the two integer edge fields that are the structure
     procedure(directed_edge_end_interface)     , deferred :: edge_tail
     procedure(directed_edge_end_interface)     , deferred :: edge_head
     procedure(directed_edge_has_head_interface), deferred :: edge_has_head

     ! The oriented incidence: each edge's tail, then its head where it
     ! has one, read onto either side, and the role of each, +1 at a
     ! tail and -1 at a head. Tails and heads are views of it.
     procedure :: incidence
     procedure :: incidence_roles

     ! The one named subset, declared on demand: a new set each call,
     ! so each call binds its extension, its label and its declared
     ! embedding into the caller's set store; called twice, it returns
     ! two sets. The whole vertex and edge sets are the carriers above,
     ! vertex_set and edge_set: stable identities, no binding.
     procedure(directed_tagged_set_interface), deferred :: tagged_edges

     ! Neighbourhoods. Called inside loops, so the results are bare
     ! indices and the procedures are pure; returning a graph here
     ! would allocate three times per neighbour query.
     procedure(directed_from_vertex_interface), deferred :: incident_edges
     procedure(directed_from_vertex_interface), deferred :: adjacent_vertices
     procedure(directed_from_vertex_interface), deferred :: outgoing_edges
     procedure(directed_from_vertex_interface), deferred :: incoming_edges
     procedure(directed_from_vertex_interface), deferred :: outgoing_vertices
     procedure(directed_from_vertex_interface), deferred :: incoming_vertices

     !----------------------------------------------------------------!
     ! The part relation is not here. A part's members on a side as a
     ! share of the whole's, the whole's members and the number of
     ! parts are readers of the stored graph (stored_directed_graph),
     ! not of D = (V, E, tail, head).
     !----------------------------------------------------------------!

  end type directed_graph

  abstract interface

     !----------------------------------------------------------------!
     ! Interface for the graph's identity
     !----------------------------------------------------------------!

     pure integer function directed_id_interface(this)
       import :: directed_graph
       class(directed_graph), intent(in) :: this
     end function directed_id_interface

     !----------------------------------------------------------------!
     ! Interface for a count: of the vertices or of the edges
     !----------------------------------------------------------------!

     pure integer function directed_count_interface(this)
       import :: directed_graph
       class(directed_graph), intent(in) :: this
     end function directed_count_interface

     !----------------------------------------------------------------!
     ! Interface for a domain the graph already stores: its identity,
     ! and nothing else. The extension is 1..num_vertices() or
     ! 1..num_edges(), which the caller can already read, so a counted
     ! representation is one constructor call, and no map need be
     ! returned with the result.
     !
     ! Not pure: a set graph contains a pointer component, so copying
     ! one out of an INTENT(IN) dummy is barred from a pure subprogram
     ! (F2018 C1594). Identity is still returned by value.
     !----------------------------------------------------------------!

     type(graph) function member_set_interface(this)
       import :: directed_graph, graph
       class(directed_graph), intent(in) :: this
     end function member_set_interface

     !----------------------------------------------------------------!
     ! Interface for an end of an edge: its tail or its head
     !----------------------------------------------------------------!

     pure integer function directed_edge_end_interface(this, edge_index)
       import :: directed_graph
       class(directed_graph), intent(in) :: this
       integer              , intent(in) :: edge_index
     end function directed_edge_end_interface

     !----------------------------------------------------------------!
     ! Interface for whether an edge has a head, false at a boundary
     ! face
     !----------------------------------------------------------------!

     pure logical function directed_edge_has_head_interface(this, edge_index)
       import :: directed_graph
       class(directed_graph), intent(in) :: this
       integer              , intent(in) :: edge_index
     end function directed_edge_has_head_interface

     !----------------------------------------------------------------!
     ! Interface for the declared subset of the edges of one tag.
     ! Called once, when an operation begins, so its cost is incurred
     ! per sweep and not per cell.
     !
     ! Each call declares a new set, a new identity: a subset declares
     ! its own identity, so two calls to tagged_edges() are two domains.
     !
     ! What the result needs beyond identity, the call binds in the
     ! caller's set store: its listed extension, its name and its
     ! embedding into the graph's own carrier. The store is referenced
     ! for the duration of the call and never retained.
     !----------------------------------------------------------------!

     subroutine directed_tagged_set_interface(this, tag, sets, members)
       import :: directed_graph, graph, set_store
       class(directed_graph), intent(in)    :: this
       character(len=*)     , intent(in)    :: tag
       type(set_store)      , intent(inout) :: sets
       type(graph)          , intent(out)   :: members
     end subroutine directed_tagged_set_interface

     !----------------------------------------------------------------!
     ! Interface for a neighbourhood of a vertex: bare indices, pure,
     ! safe inside loops
     !----------------------------------------------------------------!

     pure subroutine directed_from_vertex_interface(this, vertex_index, indices)
       import :: directed_graph
       class(directed_graph), intent(in)  :: this
       integer              , intent(in)  :: vertex_index
       integer, allocatable , intent(out) :: indices(:)
     end subroutine directed_from_vertex_interface

  end interface

contains

  !===================================================================!
  ! Returns the oriented incidence read onto a side: the many-to-one
  ! from the incidences, each edge's tail and then its head where it
  ! has one, to the vertices (SIDE_VERTEX) or to the edges (SIDE_EDGE).
  ! A headless edge has its tail's incidence alone, with no member put
  ! in place of the head.
  !===================================================================!

  function incidence(this, side) result(along)

    class(directed_graph), intent(in) :: this
    integer              , intent(in) :: side
    type(many_to_one)                 :: along

    integer, allocatable :: vertices(:), edges(:)
    integer              :: e, p

    ! As many incidences as tails and heads, each edge's tail first
    p = this % num_edges() + count([(this % edge_has_head(e), e = 1, this % num_edges())])
    allocate(vertices(p), edges(p))
    p = 0
    do e = 1, this % num_edges()
       p = p + 1
       edges(p)    = e
       vertices(p) = this % edge_tail(e)
       if (.not. this % edge_has_head(e)) cycle
       p = p + 1
       edges(p)    = e
       vertices(p) = this % edge_head(e)
    end do
    if (side == SIDE_VERTEX) then
       along = many_to_one(of=vertices, from=size(vertices), to=this % num_vertices())
    else if (side == SIDE_EDGE) then
       along = many_to_one(of=edges, from=size(edges), to=this % num_edges())
    else
       error stop 'directed_graph: the incidence is read onto the vertices or the edges'
    end if

  end function incidence

  !===================================================================!
  ! Returns the role of each incidence, in the order of the incidence:
  ! +1 at a tail and -1 at a head; the tail is the first incidence of
  ! each edge's fibre
  !===================================================================!

  function incidence_roles(this) result(role)

    class(directed_graph), intent(in) :: this
    integer, allocatable              :: role(:)

    type(many_to_one) :: onto_edges
    integer           :: e

    onto_edges = this % incidence(SIDE_EDGE)
    allocate(role(onto_edges % num_sources()), source=-1)
    role(onto_edges % source_at(onto_edges % preimage_first([(e, e = 1, this % num_edges())]))) = 1

  end function incidence_roles

end module view_directed
