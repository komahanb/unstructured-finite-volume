!=====================================================================!
! Module that states the graph partitioners: one abstract partitioner,
! and one extension of it for each strategy of partitioning.
!
! P cuts a graph into parts. The strategy, how the owner of each cell
! is found, is the one deferred binding; restricting the graph and its
! data to a part is written once, for every strategy. A user states a
! strategy of their own by extending the same class.
!
!      partitioner                  abstract: assign_owners deferred
!        linear_partitioner         equal blocks of the numbering
!        breadth_first_partitioner  parts grown in rings from a seed
!        prescribed_partitioner     the rank of each vertex, given
!
!         o---o---o---o---o---o
!                     :                cut where few edges cross, so
!         o---o---o   :   o---o---o    few values pass between the
!                part 1     part 2     parts
!
! The output is one part, in its own numbering, and the part is still
! a graph. The part also records its relation to the whole: which
! cells it owns, which it reads as halo copies, and the global index of
! each of its own numbers.
!
!         global graph    1   2   3   4   5   6   7   8
!                                     |   |   |
!         part 2                      1   2   3
!
!                       global_vertex_index(2) = 5
!
! Owned, halo, overlap. A part owns the cells it must produce values
! for. The part reads as halo copies the neighbouring cells that other
! parts own, because a face term needs the value on both sides.
! Together those are the overlap: the cells this part must read to
! complete what it owns.
!
!            part 1                        part 2
!       +---------------+            +---------------+
!       |  o    o    o  |            |  o    o    o  |
!       |  o    o    o--|------------|--b    o    o  |
!       +---------------+            +---------------+
!                    \______________/
!                       part 1 reads one halo cell, b, from part 2
!
! Every cell is owned by exactly one part. That is what stops a
! conserved quantity being counted twice when the parts are added back
! together.
!
! What is not here: no physics, no geometry, no solver behaviour. A
! partitioner computes which cells belong to which part and restricts
! the data across the same cut. It evaluates nothing.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module transform_partitioner

  use util_precision      , only : dp
  use view_directed       , only : directed_graph
  use relation_share_whole  , only : share_whole_relation
  use field_calculus      , only : field, ADDITIVITY_INTENSIVE
  use graph_fractal       , only : graph
  use map_set_store       , only : set_store
  use transform_structure , only : transform, decompose_values
  use relation_correspondence, only : many_to_one
  use view_directed_stored, only : stored_directed_graph
  use field_stored        , only : stored_field
  use operation_traversal , only : traversal, TRAVERSAL_VISIT_ORDER

  implicit none

  private

  public :: partitioner
  public :: linear_partitioner, breadth_first_partitioner, prescribed_partitioner

  !-------------------------------------------------------------------!
  ! The strategies, on a grid of 4 x 3 cells numbered by rows, into two
  ! parts:
  !
  !      linear                     breadth first, from cell 1
  !      1  1  1  1                 1  1  1  2
  !      1  1  2  2                 1  1  2  2
  !      2  2  2  2                 1  2  2  2
  !
  ! Here both cut five edges. The linear blocks follow the numbering,
  ! and on a numbering unrelated to the connections they scatter; the
  ! breadth-first parts grow in rings from the seed and stay connected.
  !-------------------------------------------------------------------!

  !-------------------------------------------------------------------!
  ! Type that models the partitioner, the transform that cuts a whole
  ! into parts: into how many, and which part to return; how to cut is
  ! the strategy each extension states.
  !
  ! partition_graph returns the part and the relation
  ! r <= S_part x S_whole recording how the part embeds in the whole;
  ! the relation is required output, because a part without it cannot
  ! be reassembled. partition_data restricts a field onto a part along
  ! that same relation, writing the declared domain into the caller's
  ! set store.
  !
  !      whole G  --partition_graph-->  (G_p, r_p)
  !      field on G  --partition_data, along r_p-->  field on G_p
  !-------------------------------------------------------------------!

  type, abstract, extends(transform) :: partitioner

     integer :: num_parts = 1
     integer :: part      = 1

   contains

     ! The strategy: the owning part of each cell of the whole graph
     procedure(owners_interface), deferred :: assign_owners

     ! Written once, for every strategy

     procedure :: defined_on_graph
     procedure :: partition_graph
     procedure :: partition_data

  end type partitioner

  abstract interface
     subroutine owners_interface(this, global_graph, owner)
       import :: partitioner, directed_graph
       class(partitioner)   , intent(in)  :: this
       class(directed_graph), intent(in)  :: global_graph
       integer, allocatable , intent(out) :: owner(:)
     end subroutine owners_interface
  end interface

  !-------------------------------------------------------------------!
  ! Slices the vertex numbering into equal blocks. Low cost,
  ! deterministic, and independent of how the cells are connected:
  ! useful as a reference the other strategies are compared against.
  !-------------------------------------------------------------------!

  type, extends(partitioner) :: linear_partitioner
   contains
     procedure :: assign_owners => linear_owners
  end type linear_partitioner

  !-------------------------------------------------------------------!
  ! Grows each part outward from a seed cell, one ring at a time, until
  ! the part has its share. The strategy follows the connections, so it
  ! cuts fewer edges.
  !-------------------------------------------------------------------!

  type, extends(partitioner) :: breadth_first_partitioner
   contains
     procedure :: assign_owners => breadth_first_owners
  end type breadth_first_partitioner

  !-------------------------------------------------------------------!
  ! Applies the rank of each vertex as prescribed: by a mesh file, an
  ! outside library, a previous run. One rank per whole-graph vertex.
  !-------------------------------------------------------------------!

  type, extends(partitioner) :: prescribed_partitioner
     integer, allocatable :: rank(:)
   contains
     procedure :: assign_owners    => prescribed_owners
     procedure :: defined_on_graph => prescribed_defined_on_graph
  end type prescribed_partitioner


contains

  !===================================================================!
  ! Returns whether a graph can be partitioned: when it has vertices and
  ! the number of parts is at least one
  !===================================================================!

  pure logical function defined_on_graph(this, input_graph)

    class(partitioner)   , intent(in) :: this
    class(directed_graph), intent(in) :: input_graph

    defined_on_graph = input_graph % num_vertices() > 0 .and. this % num_parts >= 1

  end function defined_on_graph

  !===================================================================!
  ! Returns whether a prescribed map can partition a graph: the graph is
  ! partitionable and the map covers every one of its vertices
  !===================================================================!

  pure logical function prescribed_defined_on_graph(this, input_graph)

    class(prescribed_partitioner), intent(in) :: this
    class(directed_graph)     , intent(in) :: input_graph

    prescribed_defined_on_graph = defined_on_graph(this, input_graph) .and. allocated(this % rank)
    if (prescribed_defined_on_graph) then
       prescribed_defined_on_graph = size(this % rank) >= input_graph % num_vertices()
    end if

  end function prescribed_defined_on_graph

  !===================================================================!
  ! Returns the part, P: an owner assigned to every cell, this part's
  ! cells gathered, and the part built as a graph in its own numbering,
  ! with its relation to the whole.
  !
  ! An edge is retained when both its ends are in this part and at
  ! least one of them is owned here, and is owned by the part that owns
  ! its tail:
  !
  !      tail      head      retained    owned by
  !      owned     owned     yes         this part
  !      owned     halo      yes         this part
  !      halo      owned     yes         the tail's owner
  !      owned     none      yes         this part, a boundary face
  !      halo      halo      no          another part
  !      halo      none      no          another part
  !===================================================================!

  subroutine partition_graph(this, global_graph, part_graph, rel, everywhere)

    class(partitioner)                , intent(in)  :: this
    class(directed_graph)             , intent(in)  :: global_graph
    class(directed_graph), allocatable, intent(out) :: part_graph

    ! r <= S_part x S_whole, written here and nowhere else. The relation
    ! is returned beside the part, because the three procedures that
    ! read it receive it as an argument: none of them may read it from
    ! the part, and none may construct its own.
    !
    ! Required. A cut produces the pair (G_p, r_p); taking the part and
    ! leaving the relation is taking half the output.
    type(share_whole_relation), intent(out) :: rel

    ! Vertices every part contains, after its halo, read by every vertex
    ! through edges the graph given leaves out; none when absent
    integer, intent(in), optional :: everywhere(:)

    integer, allocatable :: owner(:), own_part(:), part_index(:)
    integer, allocatable :: ltail(:), lhead(:), eglobal(:), eowner(:), vowner(:)
    integer              :: nv, ne, e, t, h, k, num_part_edges

    nv = global_graph % num_vertices()
    ne = global_graph % num_edges()

    call this % assign_owners(global_graph, owner)
    if (present(everywhere)) then
       call gather_part(global_graph, owner, this % part, own_part, part_index, everywhere)
    else
       call gather_part(global_graph, owner, this % part, own_part, part_index, [integer ::])
    end if

    ! Retain an edge when both its ends are in this part and at least
    ! one of them is owned here. An edge with neither end owned belongs
    ! entirely to another part; retaining it here would add its flux to
    ! the balance twice.
    allocate(ltail(ne), lhead(ne), eglobal(ne), eowner(ne))
    num_part_edges = 0
    do e = 1, ne
       t = global_graph % edge_tail(e)
       h = global_graph % edge_head(e)

       if (part_index(t) == 0) cycle
       if (h >= 1) then
          if (part_index(h) == 0) cycle
       end if
       if (owner(t) /= this % part) then
          if (h < 1) cycle
          if (owner(h) /= this % part) cycle
       end if

       num_part_edges = num_part_edges + 1
       ltail(num_part_edges) = part_index(t)
       if (h >= 1) then
          lhead(num_part_edges) = part_index(h)
       else
          lhead(num_part_edges) = 0
       end if
       eglobal(num_part_edges) = e

       ! An edge is owned by the part that owns its tail, whether this
       ! part owns that tail or reads it as a halo copy. One global edge
       ! therefore has exactly one owner across all parts, which is what
       ! makes assembly reconstruct a global edge field exactly once.
       eowner(num_part_edges) = owner(t)
    end do

    allocate(vowner(size(own_part)))
    do k = 1, size(own_part)
       vowner(k) = owner(own_part(k))
    end do

    ! The part is constructed with r. The tuples are passed to the
    ! constructor, because a graph given its relation after construction
    ! could return two different relations in one lifetime.
    allocate(part_graph, source = &
         & stored_directed_graph(size(own_part), tails=ltail(1:num_part_edges), heads=lhead(1:num_part_edges), &
         &                       number             = this % part,                 &
         &                       num_parts          = this % num_parts,            &
         &                       vglobal            = own_part,                    &
         &                       vowner             = vowner,                      &
         &                       eglobal            = eglobal(1:num_part_edges),   &
         &                       eowner             = eowner(1:num_part_edges),    &
         &                       whole_vertices     = global_graph % vertex_set(), &
         &                       whole_edges        = global_graph % edge_set(),   &
         &                       num_whole_vertices = nv,                          &
         &                       num_whole_edges    = ne))

    select type (part_graph)
    class is (stored_directed_graph)
       rel = part_graph % whole_relation()
    end select

  end subroutine partition_graph

  !===================================================================!
  ! Returns the owning part of each cell of the whole graph, as the
  ! prescribed map gives it
  !===================================================================!

  subroutine prescribed_owners(this, global_graph, owner)

    class(prescribed_partitioner), intent(in)  :: this
    class(directed_graph)     , intent(in)  :: global_graph
    integer, allocatable      , intent(out) :: owner(:)

    owner = this % rank(1:global_graph % num_vertices())

  end subroutine prescribed_owners
  !===================================================================!
  ! Assigns equal blocks of the numbering. The first few parts take one
  ! extra cell when the count does not divide evenly: 10 cells into 3
  ! parts are 4, 3 and 3.
  !===================================================================!

  subroutine linear_owners(this, global_graph, owner)

    class(linear_partitioner), intent(in)  :: this
    class(directed_graph)    , intent(in)  :: global_graph
    integer, allocatable     , intent(out) :: owner(:)

    integer :: nv, num_parts, v, base, additional, lo, hi, k

    ! The size of each block, the first few one larger
    nv         = global_graph % num_vertices()
    num_parts  = this % num_parts
    allocate(owner(nv))
    base       = nv / num_parts
    additional = mod(nv, num_parts)

    ! The blocks, in the order of the numbering
    hi = 0
    do k = 1, num_parts
       lo = hi + 1
       hi = lo + base - 1
       if (k <= additional) hi = hi + 1
       do v = lo, min(hi, nv)
          owner(v) = k
       end do
    end do

  end subroutine linear_owners

  !===================================================================!
  ! Extends every part from a seed by successive neighbourhoods, so each
  ! part is connected and few edges cross. Part k is the first
  ! ceil(nv / num_parts) cells a breadth-first visit of the cells still
  ! unassigned reaches from the first of them; every cell the rings
  ! never reached is assigned to the last part.
  !===================================================================!

  subroutine breadth_first_owners(this, global_graph, owner)

    class(breadth_first_partitioner), intent(in)  :: this
    class(directed_graph)           , intent(in)  :: global_graph
    integer, allocatable            , intent(out) :: owner(:)

    type(stored_directed_graph) :: unassigned_graph
    type(traversal)             :: visit
    class(field), allocatable   :: traversal_order
    integer     , allocatable   :: global_vertices(:), part_index(:), tails(:), heads(:), order(:)
    integer                     :: num_parts, nv, ne, max_part_size, k, v, e, t, h, n, m

    num_parts = this % num_parts
    nv    = global_graph % num_vertices()
    ne    = global_graph % num_edges()
    allocate(owner(nv), source=0)
    max_part_size = (nv + num_parts - 1) / num_parts

    allocate(global_vertices(nv), part_index(nv), tails(ne), heads(ne))

    do k = 1, num_parts

       ! The induced graph on the unassigned vertices. The traversal
       ! implements breadth-first; this routine only calls it and reads
       ! the result.
       n = 0
       part_index = 0
       do v = 1, nv
          if (owner(v) == 0) then
             n = n + 1
             global_vertices(n) = v
             part_index(v)      = n
          end if
       end do
       if (n == 0) exit

       m = 0
       do e = 1, ne
          t = global_graph % edge_tail(e)
          if (.not. global_graph % edge_has_head(e)) cycle
          h = global_graph % edge_head(e)
          if (part_index(t) > 0 .and. part_index(h) > 0) then
             m = m + 1
             tails(m) = part_index(t)
             heads(m) = part_index(h)
          end if
       end do

       unassigned_graph = stored_directed_graph(n, tails=tails(1:m), heads=heads(1:m))

       ! The first unassigned cell seeds the part; the visit order
       ! determines its members, up to max_part_size
       visit = traversal(TRAVERSAL_VISIT_ORDER, seed=1)
       call visit % apply(unassigned_graph, output=traversal_order)
       call traversal_order % integer_vector(order)

       do v = 1, n
          if (order(v) >= 1 .and. order(v) <= max_part_size) owner(global_vertices(v)) = k
       end do

    end do

    ! Every cell the rings never reached is assigned to the last part,
    ! so every cell is owned exactly once
    do v = 1, nv
       if (owner(v) == 0) owner(v) = num_parts
    end do

  end subroutine breadth_first_owners

  !===================================================================!
  ! Returns one part's cells: the ones it owns first, then the ones it
  ! must read as halo copies to compute its own values, each in the
  ! order first met,
  !
  !      own_part         [ owned, ascending | halo, as first adjacent ]
  !      part_index(v)    the place of whole cell v in own_part, or zero
  !
  ! The owned-first order has a practical consequence: a part's owned
  ! values are stored at the front of every vector, so the portion a
  ! solver reduces over is a contiguous slice.
  !===================================================================!

  subroutine gather_part(global_graph, owner, part, own_part, part_index, everywhere)

    class(directed_graph), intent(in)  :: global_graph
    integer              , intent(in)  :: owner(:)
    integer              , intent(in)  :: part
    integer, allocatable , intent(out) :: own_part(:)
    integer, allocatable , intent(out) :: part_index(:)
    ! vertices every part contains, after its halo
    integer              , intent(in)  :: everywhere(:)

    integer, allocatable :: nbrs(:)
    integer              :: nv, v, i, n

    nv = global_graph % num_vertices()

    allocate(part_index(nv))
    part_index = 0
    allocate(own_part(nv))
    n = 0

    do v = 1, nv
       if (owner(v) == part) then
          n = n + 1
          own_part(n)   = v
          part_index(v) = n
       end if
    end do

    ! The halo: the vertices adjacent to the owned ones
    do v = 1, nv
       if (owner(v) /= part) cycle
       call global_graph % adjacent_vertices(v, nbrs)
       do i = 1, size(nbrs)
          if (owner(nbrs(i)) /= part .and. part_index(nbrs(i)) == 0) then
             n = n + 1
             own_part(n)         = nbrs(i)
             part_index(nbrs(i)) = n
          end if
       end do
    end do

    ! The vertices every part contains, after the halo
    do i = 1, size(everywhere)
       v = everywhere(i)
       if (part_index(v) /= 0) cycle
       n = n + 1
       own_part(n)   = v
       part_index(v) = n
    end do

    own_part = own_part(1:n)

  end subroutine gather_part

  !===================================================================!
  ! Restricts the data across the same cut, by the map the part graph
  ! already stores. Nothing here recomputes the cut, so the values
  ! cannot become inconsistent with the structure.
  !===================================================================!

  subroutine partition_data(this, rel, global_graph, global_data, part_graph, &
       & sets, part_data)

    class(partitioner)       , intent(in)    :: this
    type(share_whole_relation) , intent(in)    :: rel
    class(directed_graph)    , intent(in)    :: global_graph
    class(field)             , intent(in)    :: global_data
    class(directed_graph)    , intent(in)    :: part_graph
    type(set_store)          , intent(inout) :: sets
    class(field), allocatable, intent(out)   :: part_data

    type(graph)        :: dom
    integer            :: n_dom
    character(len=250) :: message

    associate (u1 => this); end associate

    ! One relation per part, checked on the restriction too. This is
    ! the direction where a wrong r is silent: values restricted onto a
    ! part by another part's numbering, no abort, wrong values near a
    ! cut, which is the failure the design exists to prevent.
    if (.not. rel % describes(part_graph)) then
       error stop 'partition: rel does not describe part_graph; rel % describes(part_graph) is false'
    end if

    select type (global_data)

    class is (stored_field)
       dom   = global_data % domain()
       n_dom = global_data % num_entries()
       ! Classify by embedding, a declared predicate evaluated through
       ! the set store. Coverage selects the restriction inside.
       if (sets % subobject_of(dom, global_graph % vertex_set())) then
          call restrict_field(global_data, dom, n_dom, &
               & global_graph % vertex_set(), global_graph % num_vertices(), &
               & part_graph, rel, .true., sets, part_data)
       else if (sets % subobject_of(dom, global_graph % edge_set())) then
          call restrict_field(global_data, dom, n_dom, &
               & global_graph % edge_set(), global_graph % num_edges(), &
               & part_graph, rel, .false., sets, part_data)
       else
          write(message,'(a,i0,a)') 'partition: global_data has ', n_dom, &
               & ' entries, which match neither the vertex set nor the edge set of global_graph'
          error stop trim(message)
       end if

    class default
       error stop 'partition: global_data''s dynamic type is not handled by this transform; &
            &only class(stored_field) is'
    end select

  end subroutine partition_data

  !===================================================================!
  ! Restricts a field, one restriction for both families and both
  ! coverages:
  !
  !      full          domain same_as the global carrier: defined on the
  !                    part's own carrier, every part member valued
  !                    through the global map
  !      proper subset restricted as a subset: the part-local members
  !                    whose global indices the subset contains, each
  !                    value read through the global domain's
  !                    local_index, never by raw member arithmetic, and
  !                    stored on a new subobject of the part's carrier
  !
  ! A new ambient means a new declared subset: identity is not
  ! preserved across restriction; extension and values are.
  !===================================================================!

  subroutine restrict_field(global_data, dom, n_dom, global_carrier, &
       &                    n_global_carrier, part_graph, rel, on_vertices, &
       &                    sets, part_data)

    type(stored_field)       , intent(in)    :: global_data
    type(graph)              , intent(in)    :: dom
    integer                  , intent(in)    :: n_dom
    type(graph)              , intent(in)    :: global_carrier
    integer                  , intent(in)    :: n_global_carrier
    class(directed_graph)    , intent(in)    :: part_graph
    type(share_whole_relation) , intent(in)    :: rel
    logical                  , intent(in)    :: on_vertices
    type(set_store)          , intent(inout) :: sets
    class(field), allocatable, intent(out)   :: part_data

    type(stored_field)    :: out
    type(graph)           :: part_carrier
    type(graph)           :: sp
    real(dp), allocatable :: fv(:), lv(:)
    integer , allocatable :: part_members(:), position_of(:)
    integer               :: nlocal, num_components, l, c, g, n, at

    if (on_vertices) then
       nlocal       = part_graph % num_vertices()
       part_carrier = part_graph % vertex_set()
    else
       nlocal       = part_graph % num_edges()
       part_carrier = part_graph % edge_set()
    end if
    num_components = global_data % num_components()

    call global_data % real_vector(fv)

    if (dom % same_as(global_carrier)) then

       ! Full coverage: the part field is defined on the part's carrier,
       ! each part member's value its whole member's, decomposed along
       ! the many-to-one correspondence of the part's members to the
       ! whole's. The value is copied whatever the additivity: the
       ! assembly reads only the owned copies
       allocate(position_of(nlocal))
       do l = 1, nlocal
          position_of(l) = sets % index_in(dom, rel % global_index(l, on_vertices))
       end do
       call decompose_values(many_to_one(of=position_of, from=nlocal, to=n_dom), ADDITIVITY_INTENSIVE, &
            & num_components, fv, lv)
       out = stored_field(global_data % name(), part_carrier, nlocal, num_components=num_components, &
            &             unit_name=global_data % units(), additivity=global_data % additivity())
       call out % set_real_vector(lv)

    else

       ! Proper subset: gather the part members the subset names
       allocate(part_members(nlocal))
       n = 0
       do l = 1, nlocal
          g = rel % global_index(l, on_vertices)
          if (sets % has(dom, g)) then
             n = n + 1
             part_members(n) = l
          end if
       end do

       ! A new ambient means a new declared subset, so this operation
       ! satisfies the subobject invariant: identity, extension, label
       ! and embedding, together. The label is the global domain's
       ! label; restriction renames nothing.
       call sets % declare_subobject(sp, part_members(1:n), sets % label_of(dom), part_carrier)

       allocate(lv(n * num_components))
       do l = 1, n
          g  = rel % global_index(part_members(l), on_vertices)
          at = sets % index_in(dom, g)
          do c = 1, num_components
             lv((l - 1) * num_components + c) = fv((at - 1) * num_components + c)
          end do
       end do
       out = stored_field(global_data % name(), sp, n, num_components=num_components, &
            &             unit_name=global_data % units(), additivity=global_data % additivity())
       call out % set_real_vector(lv)

    end if

    allocate(part_data, source=out)

  end subroutine restrict_field

end module transform_partitioner
