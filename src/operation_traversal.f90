!=====================================================================!
! Module that writes traversals over a graph as operations.
!
! A traversal reads the structure of a graph and assigns a whole
! number to every cell. That makes every traversal a vertex field
! operation: the graph supplies the structure, the traversal supplies
! the rule, and an integer field is returned.
!
!      graph structure  ---> traversal --->  an integer per cell
!
! The graph stores no algorithms. It evaluates structural queries, and
! algorithms are applied to it from outside. This separation keeps the
! graph contract small, and a new algorithm is added without changing
! the graph.
!
! One type stores the rule, so a caller can store several traversals
! in a plain array, and a new traversal costs a case rather than a
! class.
!
! What each rule computes. Colouring gives every cell a colour such
! that no face has the same colour at both ends:
!
!            (1)---(2)---(3)---(4)
!             1     2     1     2
!
! This property makes a Gauss-Seidel sweep safe to run in parallel:
! all cells of one colour update at the same time, because no two of
! them are neighbours.
!
! Visit order numbers the cells in the order a breadth-first traversal
! reaches them, starting from the seed cell, one by default. Solvers
! that require a consistent ordering of the mesh read this.
!
! Component gives all the cells that can reach each other the same
! number. Two cells share a number exactly when a path joins them, so
! a mesh with two connected components reports two components.
!
! Depth counts faces from the seed cell. Cells the seed cannot reach
! are marked minus one, because no distance to them exists.
!
!        (1)---(2)---(4)
!         |
!        (3)---(5)            (6)---(7)
!
!   cell                    1   2   3   4   5   6   7
!   visit order from 1      1   2   3   4   5  -1  -1
!   depth from 1            0   1   1   2   2  -1  -1
!   component               1   1   1   1   1   2   2
!
!   (each cell's neighbours read in increasing order)
!
! Level reads an edge as its head reading its tail. Cells that read
! each other through a cycle share a level. A cell that reads no cell
! outside its cycle is at level one. Any other is one level above the
! highest cell outside its cycle that it reads:
!
!        (1) ---> (2) ---> (3) <---> (4)
!   level 1        2        3        3
!
! A sweep that visits the levels in order finds every cell it reads
! outside its cycle already new. On the moments of a march, each
! reading the moments before it, the levels are the moments in the
! order of time. ordered_colours orders the colour classes by level
! first, so that a colouring is swept in that order.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module operation_traversal

  use operation_action  , only : operation, binding
  use operation_action  , only : emit
  use view_directed     , only : directed_graph
  use field_calculus    , only : field
  use graph_fractal     , only : graph
  use field_stored      , only : stored_field
  use util_factorisation, only : components_of_edges
  use relation_correspondence, only : many_to_one

  implicit none

  private

  public :: traversal, ordered_colours
  public :: TRAVERSAL_COLOURING, TRAVERSAL_VISIT_ORDER, TRAVERSAL_COMPONENT, TRAVERSAL_DEPTH, TRAVERSAL_LEVEL

  integer, parameter :: TRAVERSAL_COLOURING   = 1
  integer, parameter :: TRAVERSAL_VISIT_ORDER = 2
  integer, parameter :: TRAVERSAL_COMPONENT   = 3
  integer, parameter :: TRAVERSAL_DEPTH       = 4
  integer, parameter :: TRAVERSAL_LEVEL       = 5

  !-------------------------------------------------------------------!
  ! Type that models one traversal: which rule it computes and where
  ! it starts
  !-------------------------------------------------------------------!

  type, extends(operation) :: traversal

     integer :: rule = TRAVERSAL_COLOURING
     integer :: seed = 1

   contains

     procedure :: apply  => traversal_apply

  end type traversal

  interface traversal
     module procedure create
  end interface traversal

contains

  !===================================================================!
  ! Creates a traversal that follows one rule, named after it. The seed
  ! names the vertex a breadth-first traversal starts from; the other
  ! rules need no seed.
  !===================================================================!

  type(traversal) function create(rule, seed) result(this)

    integer, intent(in)           :: rule
    integer, intent(in), optional :: seed

    this % rule = rule

    if (present(seed)) this % seed = seed

    ! A traversal reads no input: every value comes from the graph
    select case (rule)
    case (TRAVERSAL_VISIT_ORDER)
       call this % declare_arguments(0, label='visit order')
    case (TRAVERSAL_COMPONENT)
       call this % declare_arguments(0, label='component')
    case (TRAVERSAL_DEPTH)
       call this % declare_arguments(0, label='depth')
    case (TRAVERSAL_LEVEL)
       call this % declare_arguments(0, label='level')
    case default
       call this % declare_arguments(0, label='colouring')
    end select

  end function create

  !===================================================================!
  ! Traverses the graph and returns a whole number per cell.
  !
  ! Nothing here reads inputs. Every value comes from the structure of
  ! the graph alone: structure in, rule applied, integers out.
  !===================================================================!

  subroutine traversal_apply(this, input_graph, inputs, output)

    class(traversal)         , intent(in)           :: this
    class(directed_graph)    , intent(in)           :: input_graph
    type(binding)            , intent(in), optional :: inputs(:)
    class(field), allocatable, intent(inout)        :: output

    type(stored_field)   :: out
    integer, allocatable :: labels(:)
    integer              :: nv

    ! Names inputs, which a traversal does not read, to keep the
    ! compiler from warning that the argument is unused
    associate (u1 => present(inputs)); end associate

    nv = input_graph % num_vertices()

    out = stored_field(this % name(), input_graph % vertex_set(), input_graph % num_vertices())

    select case (this % rule)
    case (TRAVERSAL_VISIT_ORDER)
       call breadth_first(input_graph, this % seed, labels, depth_mode=.false.)
    case (TRAVERSAL_DEPTH)
       call breadth_first(input_graph, this % seed, labels, depth_mode=.true.)
    case (TRAVERSAL_COMPONENT)
       call components(input_graph, labels)
    case (TRAVERSAL_LEVEL)
       call levels(input_graph, labels)
    case default
       call colour(input_graph, labels)
    end select

    call out % set_integer_vector(labels)

    call emit(out, output)

  end subroutine traversal_apply

  !===================================================================!
  ! Assigns every cell the lowest colour not assigned to any
  ! neighbour, the cells taken in order.
  !
  ! Greedy, so the colour count is not minimal. The required guarantee
  ! is met: no face has one colour at both ends, which is what makes a
  ! colour safe to sweep in parallel.
  !===================================================================!

  subroutine colour(input_graph, labels)

    class(directed_graph), intent(in)  :: input_graph
    integer, allocatable , intent(out) :: labels(:)

    integer, allocatable :: nbrs(:)
    logical, allocatable :: adjacent_colours(:)
    integer              :: nv, v, i, c

    nv = input_graph % num_vertices()
    allocate(labels(nv))
    labels = 0

    allocate(adjacent_colours(nv + 1))

    do v = 1, nv

       ! The colours the neighbours already have
       adjacent_colours = .false.
       call input_graph % adjacent_vertices(v, nbrs)
       do i = 1, size(nbrs)
          if (labels(nbrs(i)) >= 1) adjacent_colours(labels(nbrs(i))) = .true.
       end do

       ! The lowest colour not assigned to any neighbour
       c = 1
       do while (c <= nv .and. adjacent_colours(c))
          c = c + 1
       end do
       labels(v) = c

    end do

  end subroutine colour

  !===================================================================!
  ! Traverses outward from the seed, one level at a time, and either
  ! numbers the cells in the order they are reached or counts the
  ! faces crossed to reach them:
  !
  !   queue   [ seed | its neighbours | theirs | ... ]
  !             ^head                 ^tail
  !   a cell is taken at the head, its unreached neighbours added at
  !   the tail, until the head passes the tail
  !
  ! A cell the seed cannot reach is marked minus one in either mode.
  ! Marking "not reachable" is preferred to a distance of zero, which
  ! would be indistinguishable from the seed.
  !===================================================================!

  subroutine breadth_first(input_graph, seed, labels, depth_mode)

    class(directed_graph), intent(in)  :: input_graph
    integer              , intent(in)  :: seed
    integer, allocatable , intent(out) :: labels(:)
    logical              , intent(in)  :: depth_mode

    integer, allocatable :: queue(:), depth(:), nbrs(:)
    integer              :: nv, head_of_queue, tail_of_queue, v, i, rank

    nv = input_graph % num_vertices()
    allocate(labels(nv), queue(nv), depth(nv))
    labels = -1
    depth  = -1

    if (seed < 1 .or. seed > nv) return

    queue(1)      = seed
    head_of_queue = 1
    tail_of_queue = 1
    depth(seed)   = 0
    rank          = 1
    if (depth_mode) then
       labels(seed) = 0
    else
       labels(seed) = rank
    end if

    do while (head_of_queue <= tail_of_queue)

       v = queue(head_of_queue)
       head_of_queue = head_of_queue + 1

       call input_graph % adjacent_vertices(v, nbrs)
       do i = 1, size(nbrs)
          if (depth(nbrs(i)) >= 0) cycle
          depth(nbrs(i))       = depth(v) + 1
          rank                 = rank + 1
          tail_of_queue        = tail_of_queue + 1
          queue(tail_of_queue) = nbrs(i)
          if (depth_mode) then
             labels(nbrs(i)) = depth(nbrs(i))
          else
             labels(nbrs(i)) = rank
          end if
       end do

    end do

  end subroutine breadth_first

  !===================================================================!
  ! Assigns the same number to every cell of one connected component.
  !
  ! A new number starts at the first unmarked cell, the whole component
  ! is traversed, and the search repeats. Two cells share a number
  ! exactly when a path joins them.
  !===================================================================!

  subroutine components(input_graph, labels)

    class(directed_graph), intent(in)  :: input_graph
    integer, allocatable , intent(out) :: labels(:)

    integer, allocatable :: queue(:), nbrs(:)
    integer              :: nv, v, i, component_index, head_of_queue, tail_of_queue, u

    nv = input_graph % num_vertices()
    allocate(labels(nv), queue(nv))
    labels          = 0
    component_index = 0

    do v = 1, nv

       if (labels(v) /= 0) cycle

       component_index = component_index + 1
       labels(v)       = component_index
       queue(1)        = v
       head_of_queue   = 1
       tail_of_queue   = 1

       do while (head_of_queue <= tail_of_queue)
          u = queue(head_of_queue)
          head_of_queue = head_of_queue + 1
          call input_graph % adjacent_vertices(u, nbrs)
          do i = 1, size(nbrs)
             if (labels(nbrs(i)) /= 0) cycle
             labels(nbrs(i))      = component_index
             tail_of_queue        = tail_of_queue + 1
             queue(tail_of_queue) = nbrs(i)
          end do
       end do

    end do

  end subroutine components

  !===================================================================!
  ! Assigns every cell its level, an edge read as its head reading its
  ! tail. The cells each cell reads, in compressed rows, the preimages
  ! of the edges with a head onto their heads, give the strongly
  ! connected components, each after every component it reads
  ! (util_factorisation). A component is then one level above the
  ! highest component it reads, and at level one where it reads none.
  !===================================================================!

  subroutine levels(input_graph, labels)

    class(directed_graph), intent(in)  :: input_graph
    integer, allocatable , intent(out) :: labels(:)

    type(many_to_one)    :: onto_heads
    integer, allocatable :: start(:), edge(:), heads(:), tails(:), permutation(:), block_first(:), component(:)
    integer              :: nv, v, c, i, j, level

    nv    = input_graph % num_vertices()
    heads = [(input_graph % edge_head(i), i = 1, input_graph % num_edges())]
    tails = pack([(input_graph % edge_tail(i), i = 1, size(heads))], heads >= 1)
    onto_heads = many_to_one(of=pack(heads, heads >= 1), from=size(tails), to=nv)
    start = onto_heads % preimage_first([(v, v = 1, nv + 1)])
    edge  = tails(onto_heads % source_at([(i, i = 1, size(tails))]))
    call components_of_edges(start, edge, permutation, block_first)

    allocate(component(nv), labels(nv))
    do c = 1, size(block_first) - 1
       component(permutation(block_first(c):block_first(c + 1) - 1)) = c
    end do
    ! Every component the components before it have levels for
    do c = 1, size(block_first) - 1
       level = 1
       do i = block_first(c), block_first(c + 1) - 1
          v = permutation(i)
          do j = start(v), start(v + 1) - 1
             if (component(edge(j)) /= c) level = max(level, labels(edge(j)) + 1)
          end do
       end do
       labels(permutation(block_first(c):block_first(c + 1) - 1)) = level
    end do

  end subroutine levels

  !===================================================================!
  ! Returns the colour classes ordered by level, then by colour: the
  ! k-th of the pairs (level, colour) that occur, in that order, is
  ! colour k. Two cells of one new colour share a level and a colour,
  ! so a colouring stays one, and a sweep over the new colours visits
  ! the levels in order.
  !
  !      level    1  1  2  2  3          colour   1  2  1  2  1
  !      ordered  1  2  3  4  5
  !===================================================================!

  pure function ordered_colours(level, colour) result(ordered)

    integer, intent(in)  :: level(:), colour(:)
    integer, allocatable :: ordered(:)

    integer, allocatable :: rank(:,:)
    integer              :: v, l, c, k

    allocate(ordered(size(level)))
    if (size(level) == 0) return
    allocate(rank(maxval(level), maxval(colour)), source=0)
    do v = 1, size(level)
       rank(level(v), colour(v)) = 1
    end do
    k = 0
    do l = 1, size(rank, 1)
       do c = 1, size(rank, 2)
          if (rank(l, c) == 0) cycle
          k = k + 1
          rank(l, c) = k
       end do
    end do
    do v = 1, size(level)
       ordered(v) = rank(level(v), colour(v))
    end do

  end function ordered_colours

end module operation_traversal
