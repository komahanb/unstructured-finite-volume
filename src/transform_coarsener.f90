!=====================================================================!
! Module that states the concrete graph coarsener, and the refiner,
! its converse.
!
! C maps a larger graph to a smaller one by merging cells into blocks.
! Same structure, lower resolution:
!
!      o o o o                 O   O
!      o o o o     ------>
!      o o o o                 O   O
!
!      twelve cells            four blocks
!
! Two fine cells joined by a face produce a face between their blocks,
! unless both are in the same block; then that face is interior to the
! block and is removed. That is the complete rule:
!
!   fine      1 --- 2 --- 3 --- 4 --- 5
!   blocks    [  1  ]     [  2  ]     [3]
!   faces     1-2 inside block 1: removed
!             2-3 joins blocks 1 and 2: one coarse face
!             3-4 inside block 2: removed
!             4-5 joins blocks 2 and 3: one coarse face
!
! Coarsening and partitioning are both transforms, and they are not the
! same family. Partitioning changes which part stores which cells:
! whole to parts, same resolution. Coarsening changes the resolution:
! fine to coarse, same whole.
!
! Uses: a multigrid level, where the smooth part of an error is damped
! at lower cost; an initial iterate for a fine solve; and a reduced
! view of a mesh too large to render.
!
! R is the converse direction. One cell becomes several:
!
!      O   O                   o o o o
!               ------>        o o o o
!      O   O                   o o o o
!
!      four blocks             twelve cells, split = 3
!
! Every child of one parent is joined to its siblings, and a face
! between two parents becomes a face between one child of each. The
! second rule is the strongest statement the connectivity supports: a
! geometric refiner, with positions available, joins exactly the
! children that are adjacent; this refiner has no positions, so it
! preserves the shape and asserts nothing beyond it.
!
! Values move along the many-to-one of the fine cells to their blocks,
! by the transfers of the template: an assembly onto the blocks, the
! mean of an intensive field and the sum of an extensive one, and a
! disassembly back onto the cells. This module chooses the structure
! alone.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module transform_coarsener

  use view_directed       , only : directed_graph
  use transform_structure , only : transform
  use view_directed_stored, only : stored_directed_graph
  use relation_correspondence, only : many_to_one, many_to_many, distinct

  implicit none

  private

  public :: coarsener, refiner
  public :: COARSEN_PAIRWISE, COARSEN_ADOPTED

  ! Pairwise: traverse the cells and merge each unassigned one with a
  ! neighbour that is also unassigned. Low cost, deterministic, and it
  ! follows the adjacency rather than the numbering.
  integer, parameter :: COARSEN_PAIRWISE = 1

  ! Adopted: take a map computed elsewhere, which block each cell is
  ! assigned to
  integer, parameter :: COARSEN_ADOPTED = 2

  !-------------------------------------------------------------------!
  ! Type that models the coarsener: the transform to fewer, larger
  ! cells, a multigrid level. It stores its merge rule and the
  ! resulting map, which block each fine cell belongs to.
  !-------------------------------------------------------------------!

  type, extends(transform) :: coarsener

     integer :: rule = COARSEN_PAIRWISE

     ! Which block each fine cell belongs to, and how many blocks there
     ! are. The map is the coarsening; everything else follows from it.
     integer, allocatable :: block_of(:)
     integer              :: nblocks = 0

   contains

     procedure :: defined_on_graph
     procedure :: coarsen_graph
     procedure :: blocks

     procedure, private, non_overridable :: blocks_of
  end type coarsener

  interface coarsener
     module procedure create
  end interface coarsener

  !-------------------------------------------------------------------!
  ! Type that models the refiner: the transform from one cell to
  ! split cells.
  !
  ! The pair's identity is one-sided, coarsen(refine(G)) = G, and only
  ! in that direction, because refinement invents detail that
  ! coarsening cannot recover.
  !
  ! The children of coarse cell v are numbered
  !
  !      (v - 1) * split + 1  ...  v * split
  !
  ! so a child's parent is (child - 1) / split + 1, and neither
  ! direction needs a stored map:
  !
  !   coarse cell     1          2          3
  !   children     1 2 3      4 5 6      7 8 9       split = 3
  !-------------------------------------------------------------------!

  type, extends(transform) :: refiner

     integer :: split = 2

   contains

     procedure :: defined_on_graph => refiner_defined_on_graph
     procedure :: refine_graph

  end type refiner

  interface refiner
     module procedure create_refiner
  end interface refiner

contains

  !===================================================================!
  ! Creates a coarsener that follows one rule. Pairwise requires no
  ! further input; adopted supplies its own map, cell -> block.
  !===================================================================!

  pure type(coarsener) function create(rule, block_of, nblocks) result(this)

    integer, intent(in)           :: rule
    integer, intent(in), optional :: block_of(:)
    integer, intent(in), optional :: nblocks

    this % rule = rule

    if (present(block_of)) allocate(this % block_of, source=block_of)
    if (present(nblocks))  this % nblocks = nblocks

  end function create

  !===================================================================!
  ! Returns whether this coarsener is defined on the graph.
  !
  ! A graph with one cell is accepted: no coarser graph exists, so
  ! coarsening returns it unchanged, and returning the input unchanged
  ! is a valid result. Rejecting it would require a special case in
  ! every caller, including the smallest level of a multigrid
  ! hierarchy, where a special case is least acceptable.
  !
  ! What is rejected is an adopted map that does not cover the graph,
  ! because no valid block assignment exists then.
  !===================================================================!

  pure logical function defined_on_graph(this, input_graph)

    class(coarsener)     , intent(in) :: this
    class(directed_graph), intent(in) :: input_graph

    defined_on_graph = input_graph % num_vertices() > 0

    if (this % rule == COARSEN_ADOPTED) then
       if (.not. allocated(this % block_of)) then
          defined_on_graph = .false.
       else if (size(this % block_of) < input_graph % num_vertices()) then
          defined_on_graph = .false.
       end if
    end if

  end function defined_on_graph

  !===================================================================!
  ! Coarsens the graph, C: computes the blocks, then creates a face
  ! between two blocks wherever a fine face joined them, once per pair
  ! of blocks. A boundary face stays a boundary face, on the block of
  ! its tail.
  !===================================================================!

  subroutine coarsen_graph(this, fine_graph, coarse_graph)

    class(coarsener)                  , intent(in)  :: this
    class(directed_graph)             , intent(in)  :: fine_graph
    class(directed_graph), allocatable, intent(out) :: coarse_graph

    integer, allocatable :: blk(:), tails(:), heads(:), between(:)
    logical, allocatable :: retained(:)
    type(many_to_many)   :: unique
    type(many_to_one)    :: onto
    integer              :: nb, ne, e, u

    call this % blocks_of(fine_graph, blk, nb)

    ! Each fine face read on the blocks of its cells, a boundary face
    ! with no head
    ne    = fine_graph % num_edges()
    tails = blk([(fine_graph % edge_tail(e), e = 1, ne)])
    allocate(heads(ne), source=0)
    do e = 1, ne
       if (fine_graph % edge_has_head(e)) heads(e) = blk(fine_graph % edge_head(e))
    end do

    ! A boundary face remains, on the block of its tail cell. A face
    ! inside one block is removed. A face between two blocks is created
    ! once, at the first fine face joining them, however many join them.
    retained = heads == 0
    between  = pack([(e, e = 1, ne)], heads /= 0 .and. heads /= tails)
    call distinct(many_to_many(of=reshape([tails(between), heads(between)], [2, size(between)], order=[2, 1]), &
         & from=nb, to=nb), unique, onto)
    retained(between(onto % source_at(onto % preimage_first([(u, u = 1, onto % num_targets())])))) = .true.

    allocate(coarse_graph, source = &
         & stored_directed_graph(nb, tails=pack(tails, retained), heads=pack(heads, retained), &
         &              number=fine_graph % id()))

  end subroutine coarsen_graph

  !===================================================================!
  ! Returns the aggregate map: which block each fine cell belongs to,
  ! and how many blocks there are. A multigrid reads this to build its
  ! coarse operator; the coarsener owns the map and every other caller
  ! reads it.
  !===================================================================!

  subroutine blocks(this, fine_graph, assignment, nblocks)

    class(coarsener)     , intent(in)  :: this
    class(directed_graph), intent(in)  :: fine_graph
    integer, allocatable , intent(out) :: assignment(:)
    integer              , intent(out) :: nblocks

    call this % blocks_of(fine_graph, assignment, nblocks)

  end subroutine blocks

  !===================================================================!
  ! Returns which block each fine cell belongs to: the adopted map, or
  ! the pairwise merge. Pairwise traverses the cells; each unassigned
  ! one starts a block and adds the first unassigned neighbour found,
  ! and a cell with no unassigned neighbour is a block of one.
  !===================================================================!

  subroutine blocks_of(this, fine_graph, blk, nb)

    class(coarsener)     , intent(in)  :: this
    class(directed_graph), intent(in)  :: fine_graph
    integer, allocatable , intent(out) :: blk(:)
    integer              , intent(out) :: nb

    integer, allocatable :: nbrs(:)
    integer              :: nv, v, i, paired_vertex

    nv = fine_graph % num_vertices()
    allocate(blk(nv))

    if (this % rule == COARSEN_ADOPTED) then
       blk = this % block_of(1:nv)
       nb  = max(maxval(blk), this % nblocks)
       return
    end if

    ! Pairwise
    blk = 0
    nb  = 0

    do v = 1, nv
       if (blk(v) /= 0) cycle
       nb      = nb + 1
       blk(v)  = nb
       call fine_graph % adjacent_vertices(v, nbrs)
       paired_vertex = 0
       do i = 1, size(nbrs)
          if (blk(nbrs(i)) == 0) then
             paired_vertex = nbrs(i)
             exit
          end if
       end do
       if (paired_vertex /= 0) blk(paired_vertex) = nb
    end do

  end subroutine blocks_of

  !===================================================================!
  ! Creates a refiner that splits every cell into split cells. A split
  ! below one is taken as one: the identity refinement.
  !===================================================================!

  pure type(refiner) function create_refiner(split) result(this)

    integer, intent(in) :: split

    this % split = max(split, 1)

  end function create_refiner

  !===================================================================!
  ! Returns whether this refiner is defined on that graph: any graph
  ! with at least one cell qualifies
  !===================================================================!

  pure logical function refiner_defined_on_graph(this, input_graph)

    class(refiner)       , intent(in) :: this
    class(directed_graph), intent(in) :: input_graph

    refiner_defined_on_graph = input_graph % num_vertices() > 0 .and. this % split >= 1

  end function refiner_defined_on_graph

  !===================================================================!
  ! Refines the graph, R: splits every cell, joins the children of each
  ! cell to one another, and maps every face to one child on each side:
  !
  !   coarse      1 ------------ e ------------> 2          split = 3
  !
  !   fine        1   2   3                      4   5   6
  !               siblings joined:  1-2, 1-3, 2-3     4-5, 4-6, 5-6
  !               the face e:       3 -----------> 4
  !                                 the last child of the tail to
  !                                 the first child of the head
  !===================================================================!

  subroutine refine_graph(this, coarse_graph, fine_graph)

    class(refiner)                    , intent(in)  :: this
    class(directed_graph)             , intent(in)  :: coarse_graph
    class(directed_graph), allocatable, intent(out) :: fine_graph

    integer, allocatable :: tails(:), heads(:)
    integer              :: nv, ne, v, e, i, j, n, capacity

    nv = coarse_graph % num_vertices()
    ne = coarse_graph % num_edges()

    ! Space for every sibling pair, and one child face per coarse face
    capacity = nv * this % split * this % split + ne
    allocate(tails(capacity), heads(capacity))
    n = 0

    ! Siblings are joined to each other, so the children of one cell
    ! stay connected
    do v = 1, nv
       do i = 1, this % split - 1
          do j = i + 1, this % split
             n = n + 1
             tails(n) = child_of(v, i, this % split)
             heads(n) = child_of(v, j, this % split)
          end do
       end do
    end do

    ! A coarse face maps to an edge between the last child of its tail
    ! and the first child of its head. A boundary face stays a boundary
    ! face, on the tail's last child.
    do e = 1, ne
       n = n + 1
       tails(n) = child_of(coarse_graph % edge_tail(e), this % split, this % split)
       if (coarse_graph % edge_has_head(e)) then
          heads(n) = child_of(coarse_graph % edge_head(e), 1, this % split)
       else
          heads(n) = 0
       end if
    end do

    allocate(fine_graph, source = &
         & stored_directed_graph(nv * this % split, tails=tails(1:n), heads=heads(1:n), &
         &              number=coarse_graph % id()))

  end subroutine refine_graph

  !===================================================================!
  ! Returns the i-th child of coarse cell v
  !===================================================================!

  pure integer function child_of(v, i, split)

    integer, intent(in) :: v, i, split

    child_of = (v - 1) * split + i

  end function child_of

end module transform_coarsener
