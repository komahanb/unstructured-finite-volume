!=====================================================================!
! Module that states a concrete graph that stores its structure.
!
! Given a vertex count and an edge list, the constructor computes,
! once, the neighbour lists every later query reads:
!
!            tails  1 1 2 3            e1: 1 -> 2
!            heads  2 3 4 4            e2: 1 -> 3
!                                      e3: 2 -> 4
!                                      e4: 3 -> 4
!
!                        (1)
!                       /   \
!                      v     v
!                    (2)     (3)
!                      \     /
!                       v   v
!                        (4)
!
! An edge whose head is not a vertex of the graph has no head. That is
! a boundary face: it is attached to one cell alone, and no fictitious
! cell is created beyond the boundary.
!
!            (c) ----e---->|        head(e) = 0: no cell beyond
!
! The oriented incidence is built at construction and never rebuilt,
! and three compressed lists are read from it once: the vertices
! adjacent to a vertex, and its edges split by edge direction. Every
! traversal query is then a slice, of the incidence's fibre or of an
! array, which is what lets those queries stay pure and of low enough
! cost to be called inside a loop over a million cells. For the graph
! above:
!
!            vertex          1        2        3        4
!            incidence  | 1  2 |  1  3 |  2  4 |  3  4 |    incident edges
!            vadj       | 2  3 |  1  4 |  1  4 |  2  3 |    adjacent vertices
!            eout       | 1  2 |  3    |  4    |       |    edges leaving
!            ein        |      |  1    |  2    |  3  4 |    edges entering
!
! What this graph does not contain. The graph stores no geometry, no
! physics, no solver state, and no algorithm. Colouring, traversal
! order, partitioning and the rest are operations and transforms that
! read a graph; they are not procedures of the graph. Each convenience
! procedure added here weakens that separation, one procedure at a
! time.
!
! The graph stores no values. A field references its domain; the
! reference never points the other way. What an operation reads is
! passed to the operation at construction, as explicit arguments. The
! one string stored is the tag, which is data: the mesh file named its
! boundary groups, and those names are read from outside the code.
!
! Read only. No procedure puts data on a graph after construction.
! Anything computed leaves as an operation's output. Without this rule
! the graph accumulates state, and its results come to depend on the
! order of past calls rather than on the mesh it was built from.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module view_directed_stored

  use view_directed         , only : directed_graph, forward, reverse, SIDE_VERTEX, SIDE_EDGE, incidence, incidence_roles
  use relation_algorithms   , only : topological_order
  use graph_fractal         , only : graph
  use token_identity        , only : token
  use relation_binary       , only : csr_relation
  use map_set_representation, only : counted_set_representation, listed_set_representation
  use map_set               , only : set_map, finite_set
  use map_set_store         , only : set_store
  use relation_correspondence, only : many_to_one, many_to_many, compose, distinct, restricted

  implicit none

  private

  public :: stored_directed_graph

  !-------------------------------------------------------------------!
  ! Type that models a graph that stores its own structure in arrays
  !-------------------------------------------------------------------!

  type, extends(directed_graph) :: stored_directed_graph

     private

     integer :: number = 1
     integer :: nv     = 0
     integer :: ne     = 0

     !----------------------------------------------------------------!
     ! The orientation. D = (V, E, tail, head) and its transpose
     ! D^T = (V, E, head, tail) have the same carrier identities: both
     ! endpoint lists and both compressed directions are stored, and
     ! reversed records which is which. The transpose of the transpose
     ! restores the original orientation. Each graph value owns its
     ! arrays and every copy of the value copies them, so a value is
     ! valid under every Fortran copy mechanism. reverse changes the
     ! orientation of this value in place at constant cost; transpose
     ! is an owning copy in the other orientation.
     !
     !      reversed     edge_tail   edge_head   outgoing   incoming
     !      false        tail        head        eout       ein
     !      true         head        tail        ein        eout
     !----------------------------------------------------------------!

     logical :: reversed = .false.

     !----------------------------------------------------------------!
     ! Edge endpoints. A head of zero means the edge has none; the
     ! number of such edges, counted once at construction, decides
     ! whether the orientation can be reversed.
     !----------------------------------------------------------------!

     integer, allocatable :: tail(:)
     integer, allocatable :: head(:)
     integer              :: num_without_head = 0

     !----------------------------------------------------------------!
     ! The compressed lists, built once from the incidence. Vertex v's
     ! adjacent vertices are vadj(xadj(v) : xadj(v+1)-1), and so on for
     ! the other two; its incident edges are the incidence's fibre.
     !----------------------------------------------------------------!

     integer, allocatable :: xadj(:), vadj(:)
     integer, allocatable :: xout(:), eout(:)
     integer, allocatable :: xin(:) , ein(:)

     !----------------------------------------------------------------!
     ! The oriented incidence, built once: read onto the vertices and
     ! onto the edges, and the role of each incidence as stored, +1 at
     ! a tail and -1 at a head (negated when the view is reversed)
     !----------------------------------------------------------------!

     type(many_to_one)    :: onto_vertices, onto_edges
     integer, allocatable :: roles(:)

     !----------------------------------------------------------------!
     ! Names stored on vertices and edges. Blank means untagged.
     !----------------------------------------------------------------!

     character(len=:), allocatable :: vtag(:)
     character(len=:), allocatable :: etag(:)

     !----------------------------------------------------------------!
     ! How this graph is a part of a whole: its vertices and its edges
     ! as shares of the whole's, each member with its whole member and
     ! its owning part; the whole's two sides, by identity and count;
     ! and the number of parts. A graph read directly from a mesh file
     ! is its own whole, of one part, and its shares name no whole
     ! members.
     !----------------------------------------------------------------!

     type(finite_set) :: vertex_share, edge_share
     type(finite_set) :: whole_vertices, whole_edges
     integer          :: np = 1

     !----------------------------------------------------------------!
     ! The graph's two carriers (AGENTS.md, phase 1): its vertices and
     ! its edges as declared set graphs, declared once at construction
     ! and returned beside the old vocabulary. Every call to vertex_set
     ! returns the same domain, so a relation signature can retain the
     ! identity.
     !
     ! Identity only. The extension is 1..nv and 1..ne, which the graph
     ! already returns through num_vertices/num_edges, so storing a
     ! representation here would store a second copy of a fact, and
     ! storing a map would make the graph a registry of
     ! interpretations, which it is not.
     !----------------------------------------------------------------!

     type(graph) :: vset
     type(graph) :: eset

   contains

     !----------------------------------------------------------------!
     ! Identity and size
     !----------------------------------------------------------------!

     procedure :: id
     procedure :: num_vertices
     procedure :: num_edges

     !----------------------------------------------------------------!
     ! The carriers, beside the old vocabulary (AGENTS.md, phase 1)
     !----------------------------------------------------------------!

     procedure :: vertex_set
     procedure :: edge_set

     !----------------------------------------------------------------!
     ! The endpoints of an edge, the orientation, and the loop
     !----------------------------------------------------------------!

     procedure :: edge_tail
     procedure :: edge_head
     procedure :: edge_has_head
     procedure :: transpose
     procedure :: reverse => reverse_orientation
     procedure :: transposed
     procedure :: loop

     !----------------------------------------------------------------!
     ! The named edge set
     !----------------------------------------------------------------!

     procedure :: tagged_edges
     procedure :: edge_tag

     !----------------------------------------------------------------!
     ! Traversal, without regard to direction and with it
     !----------------------------------------------------------------!

     procedure :: incident_edges
     procedure :: incidence       => stored_incidence
     procedure :: incidence_roles => stored_incidence_roles
     procedure :: adjacent_vertices
     procedure :: outgoing_edges
     procedure :: incoming_edges
     procedure :: outgoing_vertices
     procedure :: incoming_vertices
     procedure :: read_incoming
     procedure :: read_outgoing

     !----------------------------------------------------------------!
     ! How a part is a share of the whole, on either side
     !----------------------------------------------------------------!

     procedure :: share
     procedure :: whole
     procedure :: num_parts

  end type stored_directed_graph

  ! The constructor
  interface stored_directed_graph
     module procedure create
  end interface stored_directed_graph

  abstract interface

     !----------------------------------------------------------------!
     ! Interface for a reader of the compressed incidence: offsets,
     ! the edge indices they slice, and each edge's far vertex
     !----------------------------------------------------------------!

     subroutine incoming_reader(offsets, indices, sources)
       integer, intent(in) :: offsets(:), indices(:), sources(:)
     end subroutine incoming_reader

  end interface

contains

  !===================================================================!
  ! Creates a graph from a vertex count and an edge list.
  !
  ! A head of zero (or anything outside 1..nv) means the edge has no
  ! head: a boundary face. Tags are optional; an untagged graph returns
  ! an empty set for every tagged query.
  !
  ! Given vertices_of, the graph is on that graph's vertices: the same
  ! vertex carrier, by identity, with another incidence on it, so that
  ! a field on the one graph's vertices is a field on the other's.
  !
  !      vertices_of    1 -- 2 -- 3        one carrier V
  !      this graph     1 ------> 3        another edge set on V
  !===================================================================!

  type(stored_directed_graph) function create(nv, tails, heads, vtags, etags, &
       &                             number, vglobal, vowner, eglobal, &
       &                             eowner, num_parts, whole_vertices, whole_edges, &
       &                             num_whole_vertices, num_whole_edges, vertices_of) result(this)

    integer         , intent(in)           :: nv
    integer         , intent(in)           :: tails(:)
    integer         , intent(in)           :: heads(:)
    character(len=*), intent(in), optional :: vtags(:)
    character(len=*), intent(in), optional :: etags(:)
    integer         , intent(in), optional :: number

    !-----------------------------------------------------------------!
    ! The shares, for a graph that is a piece of a larger one: what
    ! each of its own members is called in the whole, and which part
    ! owns it. These are passed here or not at all: a graph whose shares
    ! could be set afterwards would return two results for the same
    ! query in one lifetime, which the grammar forbids. Present vglobal
    ! is what makes a graph a piece; absent, it is a whole.
    !-----------------------------------------------------------------!

    integer         , intent(in), optional :: vglobal(:)
    integer         , intent(in), optional :: vowner(:)
    integer         , intent(in), optional :: eglobal(:)
    integer         , intent(in), optional :: eowner(:)
    integer         , intent(in), optional :: num_parts

    !-----------------------------------------------------------------!
    ! The whole's two sides, by identity and count, so that a transfer
    ! between the part and the whole names the sets it relates
    !-----------------------------------------------------------------!

    type(graph)     , intent(in), optional :: whole_vertices, whole_edges
    integer         , intent(in), optional :: num_whole_vertices, num_whole_edges

    ! The graph whose vertices are this graph's, of nv vertices
    class(directed_graph), intent(in), optional :: vertices_of

    integer            :: e, np, part_number, nwv, nwe
    type(token)        :: whole_identity
    character(len=250) :: message

    ! Validate the input arrays before reading endpoints or constructing
    ! any compressed index. Every edge has a tail in the vertex set; the
    ! documented boundary convention applies only to its head.
    if (nv < 0) then
       write(message,'(a,i0)') 'stored_directed_graph: the vertex count must be nonnegative; nv = ', nv
       error stop trim(message)
    end if
    if (size(heads) /= size(tails)) then
       write(message,'(a,i0,a,i0)') 'stored_directed_graph: head and tail arrays must have equal &
            &extent; size(heads) = ', size(heads), ', size(tails) = ', size(tails)
       error stop trim(message)
    end if
    if (any(tails < 1) .or. any(tails > nv)) then
       write(message,'(a,i0,a,i0,a,i0)') 'stored_directed_graph: every tail must belong to the &
            &vertex set 1..', nv, '; tails range from ', minval(tails), ' to ', maxval(tails)
       error stop trim(message)
    end if
    if (present(vtags)) then
       if (size(vtags) /= nv) then
          write(message,'(a,i0,a,i0)') 'stored_directed_graph: one tag is required per vertex; &
               &size(vtags) = ', size(vtags), ', nv = ', nv
          error stop trim(message)
       end if
    end if
    if (present(etags)) then
       if (size(etags) /= size(tails)) then
          write(message,'(a,i0,a,i0)') 'stored_directed_graph: one tag is required per edge; &
               &size(etags) = ', size(etags), ', size(tails) = ', size(tails)
          error stop trim(message)
       end if
    end if

    if (present(vglobal)) then
       if (size(vglobal) /= nv) then
          write(message,'(a,i0,a,i0)') 'stored_directed_graph: one global index is required per &
               &vertex; size(vglobal) = ', size(vglobal), ', nv = ', nv
          error stop trim(message)
       end if
       np = merge_count(num_parts, 1)
       part_number = merge_count(number, 1)
       nwv = merge_count(num_whole_vertices, nv)
       nwe = merge_count(num_whole_edges, size(tails))
       if (present(whole_vertices)) then
          whole_identity = whole_vertices % id()
          if (.not. whole_identity % declared()) then
             error stop 'stored_directed_graph: whole_vertices was passed but its identity is undeclared'
          end if
       else if (nwv /= nv) then
          write(message,'(a,i0,a,i0)') 'stored_directed_graph: the vertex carrier''s extent must &
               &equal nv; num_whole_vertices = ', nwv, ', nv = ', nv
          error stop trim(message)
       end if
       if (present(whole_edges)) then
          whole_identity = whole_edges % id()
          if (.not. whole_identity % declared()) then
             error stop 'stored_directed_graph: whole_edges was passed but its identity is undeclared'
          end if
       else if (nwe /= size(tails)) then
          write(message,'(a,i0,a,i0)') 'stored_directed_graph: the edge carrier''s extent must &
               &equal size(tails); num_whole_edges = ', nwe, ', size(tails) = ', size(tails)
          error stop trim(message)
       end if
       if (np < 1 .or. part_number < 1 .or. part_number > np) then
          write(message,'(a,i0,a,i0)') 'stored_directed_graph: the part number must lie in 1..np; &
               &number = ', part_number, ', np = ', np
          error stop trim(message)
       end if
       if (nwv < 0 .or. nwe < 0) then
          write(message,'(a,i0,a,i0)') 'stored_directed_graph: whole carrier counts must be &
               &nonnegative; num_whole_vertices = ', nwv, ', num_whole_edges = ', nwe
          error stop trim(message)
       end if
       if (any(vglobal < 1) .or. any(vglobal > nwv)) then
          write(message,'(a,i0,a,i0,a,i0)') 'stored_directed_graph: every global vertex index must &
               &belong to the whole carrier 1..', nwv, '; vglobal ranges from ', minval(vglobal), &
               & ' to ', maxval(vglobal)
          error stop trim(message)
       end if
       if (.not. injective(vglobal)) then
          error stop 'stored_directed_graph: global vertex indices must be injective, but a value repeats'
       end if
       if (present(vowner)) then
          if (size(vowner) /= nv) then
             write(message,'(a,i0,a,i0)') 'stored_directed_graph: one owner is required per vertex; &
                  &size(vowner) = ', size(vowner), ', nv = ', nv
             error stop trim(message)
          end if
          if (any(vowner < 1) .or. any(vowner > np)) then
             write(message,'(a,i0,a,i0,a,i0)') 'stored_directed_graph: every vertex owner must &
                  &belong to the set of parts 1..', np, '; vowner ranges from ', minval(vowner), &
                  & ' to ', maxval(vowner)
             error stop trim(message)
          end if
       end if
       if (present(eglobal)) then
          if (size(eglobal) /= size(tails)) then
             write(message,'(a,i0,a,i0)') 'stored_directed_graph: one global index is required &
                  &per edge; size(eglobal) = ', size(eglobal), ', size(tails) = ', size(tails)
             error stop trim(message)
          end if
          if (any(eglobal < 1) .or. any(eglobal > nwe)) then
             write(message,'(a,i0,a,i0,a,i0)') 'stored_directed_graph: every global edge index must &
                  &belong to the whole carrier 1..', nwe, '; eglobal ranges from ', minval(eglobal), &
                  & ' to ', maxval(eglobal)
             error stop trim(message)
          end if
          if (.not. injective(eglobal)) then
             error stop 'stored_directed_graph: global edge indices must be injective, but a value repeats'
          end if
       else if (size(tails) > nwe) then
          write(message,'(a,i0,a,i0)') 'stored_directed_graph: with no eglobal, edges are numbered &
               &by position, but size(tails) exceeds num_whole_edges; size(tails) = ', size(tails), &
               & ', num_whole_edges = ', nwe
          error stop trim(message)
       end if
       if (present(eowner)) then
          if (size(eowner) /= size(tails)) then
             write(message,'(a,i0,a,i0)') 'stored_directed_graph: one owner is required per edge; &
                  &size(eowner) = ', size(eowner), ', size(tails) = ', size(tails)
             error stop trim(message)
          end if
          if (any(eowner < 1) .or. any(eowner > np)) then
             write(message,'(a,i0,a,i0,a,i0)') 'stored_directed_graph: every edge owner must belong &
                  &to the set of parts 1..', np, '; eowner ranges from ', minval(eowner), ' to ', &
                  & maxval(eowner)
             error stop trim(message)
          end if
       end if
    else if (present(vowner) .or. present(eglobal) .or. present(eowner) .or. &
         & present(num_parts) .or. present(whole_vertices) .or. present(whole_edges) .or. &
         & present(num_whole_vertices) .or. present(num_whole_edges)) then
       error stop 'stored_directed_graph: a partition argument (vowner, eglobal, eowner, num_parts, &
            &whole_vertices, whole_edges, num_whole_vertices or num_whole_edges) was passed without vglobal'
    end if

    this % nv = nv
    this % ne = size(tails)

    ! Declare the two domains once, here, so every later result has one
    ! identity per side for this graph's whole lifetime; on another
    ! graph's vertices, the vertex domain is that graph's
    if (present(vertices_of)) then
       if (vertices_of % num_vertices() /= nv) then
          write(message,'(a,i0,a,i0)') 'stored_directed_graph: a graph on another graph''s vertices &
               &has as many vertices; nv = ', nv, ', vertices_of % num_vertices() = ', &
               & vertices_of % num_vertices()
          error stop trim(message)
       end if
       this % vset = vertices_of % vertex_set()
    else
       call this % vset % declare()
    end if
    call this % eset % declare()

    if (present(number)) this % number = number

    allocate(this % tail, source=tails)
    allocate(this % head(this % ne))

    ! Normalise every missing head to zero, so one test suffices
    ! everywhere afterwards
    this % num_without_head = 0
    do e = 1, this % ne
       if (heads(e) >= 1 .and. heads(e) <= nv) then
          this % head(e) = heads(e)
       else
          this % head(e) = 0
          this % num_without_head = this % num_without_head + 1
       end if
    end do

    !-----------------------------------------------------------------!
    ! The shares are stored here at construction. A graph whose shares
    ! could be set afterwards would return two results for one query in
    ! one lifetime; present vglobal is what makes a graph a piece, and
    ! absent, it is its own whole.
    !-----------------------------------------------------------------!

    if (present(vglobal)) then
       this % np             = np
       this % vertex_share   = finite_set(this % vset, this % nv, whole=vglobal, &
            & owners=select_owner(vowner, this % nv, this % number))
       this % edge_share     = finite_set(this % eset, this % ne, whole=select_global(eglobal, this % ne), &
            & owners=select_owner(eowner, this % ne, this % number))
       this % whole_vertices = finite_set(merge_set(whole_vertices, this % vset), nwv, everywhere=.true.)
       this % whole_edges    = finite_set(merge_set(whole_edges, this % eset), nwe, everywhere=.true.)
    else
       this % vertex_share   = finite_set(this % vset, this % nv)
       this % edge_share     = finite_set(this % eset, this % ne)
       this % whole_vertices = this % vertex_share
       this % whole_edges    = this % edge_share
    end if

    if (present(vtags)) allocate(this % vtag, source=vtags)
    if (present(etags)) allocate(this % etag, source=etags)

    ! Everything the mesh recorded is stored here and never changes
    ! again

    ! The oriented incidence, read once onto either side
    this % onto_vertices = incidence(this, SIDE_VERTEX)
    this % onto_edges    = incidence(this, SIDE_EDGE)
    this % roles         = incidence_roles(this)

    ! The adjacency and the edges leaving and entering each vertex, read
    ! from the incidence: its tails and its heads
    call build_adjacency(this % nv, this % onto_vertices, this % onto_edges, this % xadj, this % vadj)
    call build_directed(this % onto_vertices, this % onto_edges, this % roles == 1, this % xout, this % eout)
    call build_directed(this % onto_vertices, this % onto_edges, this % roles == -1, this % xin, this % ein)

  end function create

  !===================================================================!
  ! Returns whether the values are injective. Injectivity is a
  ! cardinality equality. The listed representation removes
  ! repetitions through its O(n log n) inverse construction, using
  ! storage proportional to this part, not the whole carrier.
  !===================================================================!

  pure logical function injective(values)

    integer, intent(in)             :: values(:)
    type(listed_set_representation) :: members

    members = listed_set_representation(values)
    injective = members % num_members() == size(values)

  end function injective

  !===================================================================!
  ! Builds the adjacency: a vertex's neighbours are the far ends of the
  ! edges touching it, each once however many edges join the pair, in
  ! the order of its incidences. They are the paths vertex -> edge ->
  ! vertex through the incidence, its own end left out, each distinct
  ! pair once.
  !===================================================================!

  subroutine build_adjacency(nv, onto_vertices, onto_edges, xptr, vlist)

    integer             , intent(in)  :: nv
    type(many_to_one)   , intent(in)  :: onto_vertices, onto_edges
    integer, allocatable, intent(out) :: xptr(:), vlist(:)

    type(many_to_many)   :: ends, paths, unique
    type(many_to_one)    :: onto
    integer, allocatable :: first(:), second(:)
    integer              :: v, k

    ! The paths from a far end through an edge to a vertex
    ends = many_to_many(of=reshape([onto_vertices % pair_targets(), onto_edges % pair_targets()], &
         & [2, onto_vertices % count()], order=[2, 1]), from=nv, to=onto_edges % num_targets())
    call compose(ends, ends % converse(), paths, first, second)

    ! Each vertex's far ends once, its own end left out
    call distinct(restricted(paths, paths % pair_sources() /= paths % pair_targets()), unique, onto)
    xptr  = unique % preimage_first([(v, v = 1, nv + 1)])
    vlist = unique % source_at([(k, k = 1, unique % count())])

  end subroutine build_adjacency

  !===================================================================!
  ! Builds the edges of each vertex at the incidences chosen: its tails
  ! for the outgoing lists, its heads for the incoming ones, each list
  ! in the order of the edges
  !===================================================================!

  subroutine build_directed(onto_vertices, onto_edges, chosen, xptr, elist)

    type(many_to_one)   , intent(in)  :: onto_vertices, onto_edges
    logical             , intent(in)  :: chosen(:)
    integer, allocatable, intent(out) :: xptr(:), elist(:)

    type(many_to_many)   :: part
    integer, allocatable :: edges(:)
    integer              :: v, k

    part  = restricted(onto_vertices, chosen)
    edges = onto_edges % pair_targets()
    xptr  = part % preimage_first([(v, v = 1, part % num_targets() + 1)])
    elist = edges(part % source_at([(k, k = 1, part % count())]))

  end subroutine build_directed

  !===================================================================!
  ! Returns the graph's number, its part
  !===================================================================!

  pure integer function id(this)

    class(stored_directed_graph), intent(in) :: this

    id = this % number

  end function id

  !===================================================================!
  ! Returns how many vertices
  !===================================================================!

  pure integer function num_vertices(this)

    class(stored_directed_graph), intent(in) :: this

    num_vertices = this % nv

  end function num_vertices

  !===================================================================!
  ! Returns the vertex carrier, as declared at construction. Copies of
  ! one declared domain: every call returns a set that same_as reports
  ! is the same set (AGENTS.md, phase 1).
  !===================================================================!

  type(graph) function vertex_set(this)

    class(stored_directed_graph), intent(in) :: this

    vertex_set = this % vset

  end function vertex_set

  !===================================================================!
  ! Returns the edge carrier, as declared at construction
  !===================================================================!

  type(graph) function edge_set(this)

    class(stored_directed_graph), intent(in) :: this

    edge_set = this % eset

  end function edge_set

  !===================================================================!
  ! Returns how many edges
  !===================================================================!

  pure integer function num_edges(this)

    class(stored_directed_graph), intent(in) :: this

    num_edges = this % ne

  end function num_edges

  !===================================================================!
  ! Returns the loop over the graph: its vertices in an order every
  ! edge respects, a tail before its head in the forward orientation, a
  ! head before its tail in reverse, which is the loop over the
  ! transpose. It exists only where the graph has no cycle; a graph with
  ! one has no loop, and the request stops the program. A march is this
  ! loop forward and its adjoint this loop in reverse, and neither
  ! records an instant's index. The order is the one topological sort
  ! in the source tree, over the graph's own adjacency.
  !
  !      the graph above, forward      1 first, then 2 and 3, then 4
  !                       reverse      4 first, then 2 and 3, then 1
  !===================================================================!

  function loop(this, orientation) result(order)

    class(stored_directed_graph), intent(in)           :: this
    integer                     , intent(in), optional :: orientation
    integer, allocatable                               :: order(:)

    type(set_map)        :: sets
    type(csr_relation)   :: adjacency
    integer, allocatable :: table(:,:)
    logical              :: acyclic
    integer              :: direction, e, n
    character(len=250)   :: message

    direction = forward
    if (present(orientation)) direction = orientation
    if (direction /= forward .and. direction /= reverse) then
       write(message,'(a,i0,a,i0,a,i0)') 'stored_directed_graph: orientation must equal forward or &
            &reverse; orientation = ', direction, ' (forward = ', forward, ', reverse = ', reverse
       error stop trim(message)
    end if

    allocate(table(2, this % ne))
    n = 0
    do e = 1, this % ne
       if (.not. this % edge_has_head(e)) cycle
       n = n + 1
       if (direction == forward) then
          table(:, n) = [this % edge_tail(e), this % edge_head(e)]
       else
          table(:, n) = [this % edge_head(e), this % edge_tail(e)]
       end if
    end do

    call sets % bind(this % vset, counted_set_representation(this % nv))
    adjacency = csr_relation('adjacency', this % vset, this % vset, table(:, 1:n), sets)
    call topological_order(adjacency, sets, order, acyclic)
    if (.not. acyclic) then
       write(message,'(a,i0,a,i0,a)') 'stored_directed_graph: a loop requires an acyclic graph, but &
            &this graph (', this % nv, ' vertices, ', this % ne, ' edges) has a cycle'
       error stop trim(message)
    end if

  end function loop

  !===================================================================!
  ! Returns the transpose: an owning copy read in the reverse
  ! orientation, every edge's tail its head and head its tail, so that
  ! transposing twice returns the original. An edge without a head
  ! would become an edge without a tail, which is not an edge; such a
  ! graph has no transpose and the request stops the program. Intrinsic
  ! assignment copies the allocatable storage: the cost is proportional
  ! to the graph, and the copy is valid after this value is finalized
  ! or replaced. A value that is only read in the other orientation
  ! from now on is reversed in place instead.
  !===================================================================!

  type(stored_directed_graph) function transpose(this) result(transposed_graph)

    class(stored_directed_graph), intent(in) :: this

    transposed_graph = this
    call transposed_graph % reverse()

  end function transpose

  !===================================================================!
  ! Reverses the orientation of this value in place: the same immutable
  ! arrays read with tail and head exchanged, at constant cost and
  ! without allocation. Reversing twice restores the orientation. An
  ! edge without a head stops the program, as in the transpose.
  !===================================================================!

  subroutine reverse_orientation(this)

    class(stored_directed_graph), intent(inout) :: this

    character(len=250) :: message

    if (this % num_without_head > 0) then
       write(message,'(a,i0,a)') 'stored_directed_graph: this graph cannot be transposed; ', &
            & this % num_without_head, ' edge(s) lack a head'
       error stop trim(message)
    end if

    this % reversed = .not. this % reversed

  end subroutine reverse_orientation

  !===================================================================!
  ! Returns whether this value is read in the reverse orientation
  !===================================================================!

  pure logical function transposed(this)

    class(stored_directed_graph), intent(in) :: this

    transposed = this % reversed

  end function transposed

  !===================================================================!
  ! Returns the vertex an edge leaves: (i) --e--> (j) returns i
  !===================================================================!

  pure integer function edge_tail(this, edge_index)

    class(stored_directed_graph), intent(in) :: this
    integer                     , intent(in) :: edge_index

    if (this % reversed) then
       edge_tail = this % head(edge_index)
    else
       edge_tail = this % tail(edge_index)
    end if

  end function edge_tail

  !===================================================================!
  ! Returns the vertex an edge enters: (i) --e--> (j) returns j. A
  ! boundary edge enters no vertex and returns zero.
  !===================================================================!

  pure integer function edge_head(this, edge_index)

    class(stored_directed_graph), intent(in) :: this
    integer                     , intent(in) :: edge_index

    if (this % reversed) then
       edge_head = this % tail(edge_index)
    else
       edge_head = this % head(edge_index)
    end if

  end function edge_head

  !===================================================================!
  ! Returns whether the edge enters a vertex at all; false marks a
  ! boundary edge
  !===================================================================!

  pure logical function edge_has_head(this, edge_index)

    class(stored_directed_graph), intent(in) :: this
    integer                     , intent(in) :: edge_index

    edge_has_head = this % edge_head(edge_index) >= 1

  end function edge_has_head

  !===================================================================!
  ! Returns the tag of an edge, blank where it is untagged
  !===================================================================!

  pure function edge_tag(this, e) result(tag)

    class(stored_directed_graph), intent(in) :: this
    integer                     , intent(in) :: e
    character(len=:), allocatable            :: tag

    tag = ''
    if (allocated(this % etag)) tag = trim(this % etag(e))

  end function edge_tag

  !===================================================================!
  ! Returns the edges with this tag: a mesh's named patches are queried
  ! here. An untagged graph returns an empty set.
  !===================================================================!

  subroutine tagged_edges(this, tag, sets, members)

    class(stored_directed_graph), intent(in)    :: this
    character(len=*)            , intent(in)    :: tag
    type(set_store)             , intent(inout) :: sets
    type(graph)                 , intent(out)   :: members

    logical, allocatable :: tagged(:)
    integer              :: e

    allocate(tagged(this % ne), source=.false.)
    if (allocated(this % etag)) tagged = [(trim(this % etag(e)) == tag, e = 1, this % ne)]

    call sets % declare_subobject(members, pack([(e, e = 1, this % ne)], tagged), &
         & 'tagged_edges', this % eset)

  end subroutine tagged_edges

  !===================================================================!
  ! Returns a set given, or the fallback. Optional arguments are
  ! defaulted where the share requires a value: a piece given its
  ! global vertex names but not its whole's identity defaults the whole
  ! to itself.
  !===================================================================!

  function merge_set(given, fallback) result(s)
    type(graph), intent(in), optional :: given
    type(graph), intent(in)           :: fallback
    type(graph)                       :: s
    if (present(given)) then
       s = given
    else
       s = fallback
    end if
  end function merge_set

  !===================================================================!
  ! Returns a count given, or the fallback
  !===================================================================!

  pure integer function merge_count(given, fallback)
    integer, intent(in), optional :: given
    integer, intent(in)           :: fallback
    if (present(given)) then
       merge_count = given
    else
       merge_count = fallback
    end if
  end function merge_count

  !===================================================================!
  ! Returns the global indices given, or 1..n
  !===================================================================!

  pure function select_global(given, n) result(g)
    integer, intent(in), optional :: given(:)
    integer, intent(in)           :: n
    integer, allocatable          :: g(:)
    integer                       :: i
    if (present(given)) then
       g = given
    else
       g = [(i, i = 1, n)]
    end if
  end function select_global

  !===================================================================!
  ! Returns the owners given, or this part n times
  !===================================================================!

  pure function select_owner(given, n, own_part) result(o)
    integer, intent(in), optional :: given(:)
    integer, intent(in)           :: n, own_part
    integer, allocatable          :: o(:)
    integer                       :: i
    if (present(given)) then
       o = given
    else
       o = [(own_part, i = 1, n)]
    end if
  end function select_owner

  !===================================================================!
  ! Returns the oriented incidence read onto a side, the one built
  ! when the graph was made
  !===================================================================!

  function stored_incidence(this, side) result(along)

    class(stored_directed_graph), intent(in) :: this
    integer                     , intent(in) :: side
    type(many_to_one)                        :: along

    if (.not. allocated(this % roles)) then
       along = incidence(this, side)
    else if (side == SIDE_VERTEX) then
       along = this % onto_vertices
    else if (side == SIDE_EDGE) then
       along = this % onto_edges
    else
       error stop 'stored_directed_graph: the incidence is read onto the vertices or the edges'
    end if

  end function stored_incidence

  !===================================================================!
  ! Returns the role of each incidence: +1 at a tail and -1 at a head,
  ! read in the orientation of the view
  !===================================================================!

  function stored_incidence_roles(this) result(role)

    class(stored_directed_graph), intent(in) :: this
    integer, allocatable                     :: role(:)

    if (.not. allocated(this % roles)) then
       role = incidence_roles(this)
    else if (this % reversed) then
       role = -this % roles
    else
       role = this % roles
    end if

  end function stored_incidence_roles

  !===================================================================!
  ! Returns the edges incident to a vertex. Each traversal is a slice
  ! of a list built once at construction, which is what keeps them pure
  ! and of low enough cost to call per vertex.
  !===================================================================!

  pure subroutine incident_edges(this, vertex_index, indices)

    class(stored_directed_graph), intent(in)  :: this
    integer                     , intent(in)  :: vertex_index
    integer, allocatable        , intent(out) :: indices(:)

    integer :: k, first

    ! The edge of each incidence of the vertex, read from the incidence
    first = this % onto_vertices % preimage_first(vertex_index)
    allocate(indices(this % onto_vertices % preimage_first(vertex_index + 1) - first))
    do k = 1, size(indices)
       indices(k) = this % onto_edges % image(this % onto_vertices % source_at(first + k - 1))
    end do

  end subroutine incident_edges

  !===================================================================!
  ! Returns the vertices one edge away, either direction
  !===================================================================!

  pure subroutine adjacent_vertices(this, vertex_index, indices)

    class(stored_directed_graph), intent(in)  :: this
    integer                     , intent(in)  :: vertex_index
    integer, allocatable        , intent(out) :: indices(:)

    indices = this % vadj(this % xadj(vertex_index) : this % xadj(vertex_index + 1) - 1)

  end subroutine adjacent_vertices

  !===================================================================!
  ! Returns the edges leaving this vertex, in the current orientation
  !===================================================================!

  pure subroutine outgoing_edges(this, vertex_index, indices)

    class(stored_directed_graph), intent(in)  :: this
    integer                     , intent(in)  :: vertex_index
    integer, allocatable        , intent(out) :: indices(:)

    if (this % reversed) then
       indices = this % ein(this % xin(vertex_index) : this % xin(vertex_index + 1) - 1)
    else
       indices = this % eout(this % xout(vertex_index) : this % xout(vertex_index + 1) - 1)
    end if

  end subroutine outgoing_edges

  !===================================================================!
  ! Returns the edges entering this vertex, in the current orientation
  !===================================================================!

  pure subroutine incoming_edges(this, vertex_index, indices)

    class(stored_directed_graph), intent(in)  :: this
    integer                     , intent(in)  :: vertex_index
    integer, allocatable        , intent(out) :: indices(:)

    if (this % reversed) then
       indices = this % eout(this % xout(vertex_index) : this % xout(vertex_index + 1) - 1)
    else
       indices = this % ein(this % xin(vertex_index) : this % xin(vertex_index + 1) - 1)
    end if

  end subroutine incoming_edges

  !===================================================================!
  ! Reads the incoming compressed incidence once for a whole traversal.
  ! For vertex v, indices(offsets(v):offsets(v+1)-1) lists its edges,
  ! and sources(e) is edge e's tail in the current orientation.
  !
  ! The reader receives INTENT(IN) arrays, without TARGET or POINTER.
  ! It can neither alter the topology nor retain a conforming pointer
  ! alias. Storage remains owned by this graph throughout the call; no
  ! neighbourhood allocation or per-edge dispatch is introduced.
  !===================================================================!

  subroutine read_incoming(this, reader)

    class(stored_directed_graph), intent(in) :: this
    procedure(incoming_reader)               :: reader

    ! A default value has empty carriers and no allocated indices. Its
    ! incidence has the same empty read as a constructed empty graph.
    if (.not. allocated(this % xin)) then
       call reader([1], [integer ::], [integer ::])
    else if (this % reversed) then
       call reader(this % xout, this % eout, this % head)
    else
       call reader(this % xin, this % ein, this % tail)
    end if

  end subroutine read_incoming

  !===================================================================!
  ! Reads the outgoing compressed incidence, the transpose read: for
  ! vertex v, indices(offsets(v):offsets(v+1)-1) lists the edges
  ! leaving it, and targets(e) is edge e's head in the current
  ! orientation. The reader has the same form as the incoming one.
  !===================================================================!

  subroutine read_outgoing(this, reader)

    class(stored_directed_graph), intent(in) :: this
    procedure(incoming_reader)               :: reader

    if (.not. allocated(this % xout)) then
       call reader([1], [integer ::], [integer ::])
    else if (this % reversed) then
       call reader(this % xin, this % ein, this % tail)
    else
       call reader(this % xout, this % eout, this % head)
    end if

  end subroutine read_outgoing

  !===================================================================!
  ! Returns the heads of the outgoing edges, the out-neighbours. An
  ! edge with no head has no head vertex and is omitted.
  !===================================================================!

  pure subroutine outgoing_vertices(this, vertex_index, indices)

    class(stored_directed_graph), intent(in)  :: this
    integer                     , intent(in)  :: vertex_index
    integer, allocatable        , intent(out) :: indices(:)

    integer, allocatable :: edges(:)
    integer              :: k

    call this % outgoing_edges(vertex_index, edges)
    indices = [(this % edge_head(edges(k)), k = 1, size(edges))]
    indices = pack(indices, indices >= 1)

  end subroutine outgoing_vertices

  !===================================================================!
  ! Returns the vertices whose edges enter this one, the in-neighbours
  !===================================================================!

  pure subroutine incoming_vertices(this, vertex_index, indices)

    class(stored_directed_graph), intent(in)  :: this
    integer                     , intent(in)  :: vertex_index
    integer, allocatable        , intent(out) :: indices(:)

    integer, allocatable :: edges(:)
    integer              :: k

    call this % incoming_edges(vertex_index, edges)
    indices = [(this % edge_tail(edges(k)), k = 1, size(edges))]

  end subroutine incoming_vertices

  !===================================================================!
  ! Returns the part's members on a side as a share of the whole's:
  ! each member's whole member and its owning part. Of a graph that is
  ! not cut, the members themselves, named whole.
  !===================================================================!

  type(finite_set) function share(this, side)

    class(stored_directed_graph), intent(in) :: this
    integer                     , intent(in) :: side

    if (side == SIDE_VERTEX) then
       share = this % vertex_share
    else if (side == SIDE_EDGE) then
       share = this % edge_share
    else
       error stop 'stored_directed_graph: a share is of the vertices or of the edges'
    end if

  end function share

  !===================================================================!
  ! Returns the whole's members on a side, by identity and count
  !===================================================================!

  type(finite_set) function whole(this, side)

    class(stored_directed_graph), intent(in) :: this
    integer                     , intent(in) :: side

    if (side == SIDE_VERTEX) then
       whole = this % whole_vertices
    else if (side == SIDE_EDGE) then
       whole = this % whole_edges
    else
       error stop 'stored_directed_graph: a whole is of the vertices or of the edges'
    end if

  end function whole

  !===================================================================!
  ! Returns the number of parts the whole was cut into
  !===================================================================!

  pure integer function num_parts(this)

    class(stored_directed_graph), intent(in) :: this

    num_parts = this % np

  end function num_parts

end module view_directed_stored
