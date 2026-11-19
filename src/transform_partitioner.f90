!=====================================================================!
! Module that states the graph partitioners: one abstract partitioner,
! and one extension of it for each strategy of partitioning.
!
! P cuts a graph into parts. The strategy, how the owner of each cell
! is found, is the one deferred binding; restricting the graph to a
! part is written once, for every strategy. A user states a strategy
! of their own by extending the same class.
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
! a graph. Its members on either side are a share of the whole's: the
! whole member of each of its own numbers, and the part that owns it.
!
!         global graph    1   2   3   4   5   6   7   8
!                                     |   |   |
!         part 2                      1   2   3
!
!                       share(SIDE_VERTEX) % whole_members() = [4 5 6]
!
! A field moves between the part and the whole along the many-to-one
! of the share's members to the whole's, by the transfers of the
! template: a copy from the whole, and a mean into it with proportion
! one at an owned member and zero at a halo copy.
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
! What is not here: no physics, no geometry, no solver behaviour, and
! no movement of values. A partitioner computes which cells belong to
! which part. It evaluates nothing.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module transform_partitioner

  use view_directed       , only : directed_graph, SIDE_VERTEX, SIDE_EDGE
  use field_calculus      , only : field
  use transform_structure , only : transform
  use relation_correspondence, only : many_to_one
  use view_directed_stored, only : stored_directed_graph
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
  ! partition_graph returns the part, its members on either side a
  ! share of the whole's, so that a part reassembles from itself alone.
  !
  !      whole G  --partition_graph-->  G_p, its shares of G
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
  ! its members shares of the whole's.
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

  subroutine partition_graph(this, global_graph, part_graph, everywhere)

    class(partitioner)                , intent(in)  :: this
    class(directed_graph)             , intent(in)  :: global_graph
    type(stored_directed_graph), allocatable, intent(out) :: part_graph

    ! Vertices every part contains, after its halo, read by every vertex
    ! through edges the graph given leaves out; none when absent
    integer, intent(in), optional :: everywhere(:)

    type(many_to_one)    :: vertex_of, edge_of
    integer, allocatable :: owner(:), own_part(:), part_index(:), tails(:), heads(:)
    integer, allocatable :: ltail(:), lhead(:), eglobal(:), eowner(:), vowner(:)
    logical, allocatable :: in_part(:), owned(:)
    integer              :: nv, ne, e

    nv = global_graph % num_vertices()
    ne = global_graph % num_edges()

    call this % assign_owners(global_graph, owner)
    if (present(everywhere)) then
       call gather_part(global_graph, owner, this % part, own_part, part_index, everywhere)
    else
       call gather_part(global_graph, owner, this % part, own_part, part_index, [integer ::])
    end if

    ! Retain an edge when every end it has is in this part and at least
    ! one of them is owned here, read along the incidence. An edge with
    ! neither end owned belongs entirely to another part; retaining it
    ! here would add its flux to the balance twice.
    vertex_of = global_graph % incidence(SIDE_VERTEX)
    edge_of   = global_graph % incidence(SIDE_EDGE)
    allocate(in_part(ne), owned(ne))
    call edge_of % co_all(part_index(vertex_of % pair_targets()) > 0, into=in_part)
    call edge_of % co_any(owner(vertex_of % pair_targets()) == this % part, into=owned)
    eglobal = pack([(e, e = 1, ne)], in_part .and. owned)

    ! Each edge retained, in the part's numbering, a missing head none
    tails = [(global_graph % edge_tail(e), e = 1, ne)]
    heads = [(global_graph % edge_head(e), e = 1, ne)]
    ltail = part_index(tails(eglobal))
    lhead = merge(part_index(max(heads(eglobal), 1)), 0, heads(eglobal) >= 1)

    ! An edge is owned by the part that owns its tail, whether this
    ! part owns that tail or reads it as a halo copy. One global edge
    ! therefore has exactly one owner across all parts, which is what
    ! makes assembly reconstruct a global edge field exactly once.
    eowner = owner(tails(eglobal))

    vowner = owner(own_part)

    ! The part is constructed with its shares. They are passed to the
    ! constructor, because a graph given its shares after construction
    ! could return two different shares in one lifetime.
    allocate(part_graph, source = &
         & stored_directed_graph(size(own_part), tails=ltail, heads=lhead, &
         &                       number             = this % part,                 &
         &                       num_parts          = this % num_parts,            &
         &                       vglobal            = own_part,                    &
         &                       vowner             = vowner,                      &
         &                       eglobal            = eglobal,                     &
         &                       eowner             = eowner,                      &
         &                       whole_vertices     = global_graph % vertex_set(), &
         &                       whole_edges        = global_graph % edge_set(),   &
         &                       num_whole_vertices = nv,                          &
         &                       num_whole_edges    = ne))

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
    integer     , allocatable   :: global_vertices(:), part_index(:), tails(:), heads(:), order(:), retained(:)
    logical     , allocatable   :: has_head(:)
    integer                     :: num_parts, nv, ne, max_part_size, k, v, e, n

    num_parts = this % num_parts
    nv    = global_graph % num_vertices()
    ne    = global_graph % num_edges()
    allocate(owner(nv), source=0)
    max_part_size = (nv + num_parts - 1) / num_parts

    allocate(global_vertices(nv), part_index(nv))

    ! The ends of every edge, and whether it has a head
    tails    = [(global_graph % edge_tail(e), e = 1, ne)]
    heads    = [(global_graph % edge_head(e), e = 1, ne)]
    has_head = [(global_graph % edge_has_head(e), e = 1, ne)]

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

       retained = pack([(e, e = 1, ne)], has_head .and. part_index(tails) > 0 .and. part_index(max(heads, 1)) > 0)
       unassigned_graph = stored_directed_graph(n, tails=part_index(tails(retained)), heads=part_index(heads(retained)))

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

end module transform_partitioner
