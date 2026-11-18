!=====================================================================!
! THE PARTITIONED SHIFTED-LAPLACIAN FIXTURE - test-local, and the
! sealing object of this tower. It represents the SAME global map
!
!      A : V(G) -> V(G),      A(q) = 2q - L(q)
!
! but it never evaluates that map globally. Every call decomposes,
! acts locally on each part's own topology, and reassembles:
!
!      GLOBAL q
!         |
!         +-- refresh G1 overlap -> q1 -> A_G1 -> owned y1 --+
!         |                                                  |
!         +-- refresh G2 overlap -> q2 -> A_G2 -> owned y2 --+
!                                                            v
!                                                    assemble + sum
!                                                            v
!                                                       GLOBAL A q
!
! THREE THINGS ARE KEPT DISTINCT, and the type's shape enforces it:
!
!      STRUCTURAL PARTITION   G -> {G1,G2}    ONCE, at construction
!      NUMERICAL OVERLAP      q -> {q1,q2}    EVERY apply
!      OWNED ASSEMBLY         {y1,y2} -> y    EVERY apply
!
! So the type owns STRUCTURE - the global graph, both parts and the
! partitioners that cut them, each part a share of the whole that the
! template's transfers read - and owns NO mutable numerical state whatever: no cached q, no
! cached overlap, no previous result. Nothing in it can go stale,
! because there is nothing in it to go stale.
!
! And unlike Gate B's shifted_laplacian, which is GRAPH-PARAMETERIZED
! and will act on any graph it is handed, this composite is
! DECOMPOSITION-CONTEXT-BOUND: G1 and G2 were cut from one
! particular G, so any other graph - however many vertices it
! happens to have - is refused, in domain() as well as apply(), at
! the earliest honest contract point.
!
! The composite never calls the Laplacian on the whole graph. The
! only numerical topology actions in this file are on G1 and G2.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module partitioned_shifted_laplacian_fixture

  use iso_fortran_env  , only : dp => REAL64
  use graph_fractal      , only : graph
  use operation_action, only : operation, binding, bound_value
  use view_directed, only : directed_graph, SIDE_VERTEX
  use field_calculus, only : field
  use view_directed_stored      , only : stored_directed_graph
  use field_stored, only : stored_field
  use transform_partitioner, only : linear_partitioner
  use transform_correspondence, only : assembly, disassembly
  use relation_correspondence , only : many_to_one
  use map_set                 , only : finite_set
  use shifted_laplacian_fixture, only : shifted_laplacian

  implicit none

  private
  public :: partitioned_shifted_laplacian

  type, extends(operation) :: partitioned_shifted_laplacian

     ! STRUCTURE, cut once and never rebuilt.
     type(stored_directed_graph)        :: whole
     type(stored_directed_graph), allocatable :: g1, g2
     type(linear_partitioner)         :: p1, p2

     ! ONE SHARE PER PART, because each part's vertices are its own
     ! share of the whole: g1 and g2 name their whole members themselves.
     type(shifted_laplacian)   :: local

     ! ...and deliberately NO numerical state: no q, no overlap,
     ! no residual, no previous answer.

   contains
     procedure :: name   => part_name
     procedure :: domain => part_domain
     procedure :: apply  => part_apply
  end type partitioned_shifted_laplacian

  interface partitioned_shifted_laplacian
     module procedure create_partitioned
  end interface partitioned_shifted_laplacian

contains

  !===================================================================!
  ! Construction is where the STRUCTURAL partition happens - once.
  !===================================================================!

  type(partitioned_shifted_laplacian) function create_partitioned(g) &
       & result(this)

    type(stored_directed_graph), intent(in) :: g

    this % whole = g
    this % local = shifted_laplacian()
    this % p1 = linear_partitioner(num_parts=2, part=1)
    this % p2 = linear_partitioner(num_parts=2, part=2)
    call this % p1 % partition_graph(g, this % g1)
    call this % p2 % partition_graph(g, this % g2)

    ! the operation reads one input, its state
    call this % declare_arguments(1)


  end function create_partitioned

  pure function part_name(this) result(name)
    class(partitioned_shifted_laplacian), intent(in) :: this
    character(len=:), allocatable :: name
    name = 'partitioned shifted laplacian'
  end function part_name

  !===================================================================!
  ! The composite answers on the decomposition it was built from -
  ! and refuses to answer about any other graph. This is the
  ! earliest honest contract point: a solver attaching on a foreign
  ! host is refused here rather than deep inside a matvec.
  !===================================================================!

  subroutine part_domain(this, input_graph, domain, num_entries)

    class(partitioned_shifted_laplacian), intent(in) :: this
    class(directed_graph)   , intent(in)  :: input_graph
    type(graph), intent(out) :: domain
    integer        , intent(out) :: num_entries

    call demand_the_recorded_context(this, input_graph)

    domain   = this % whole % vertex_set()
    num_entries = this % whole % num_vertices()

  end subroutine part_domain

  !===================================================================!
  ! One matvec: refresh both overlaps from the CURRENT state, act
  ! locally on each part's topology, keep only what each part owns,
  ! and sum. Nothing global is differentiated; nothing is cached.
  !===================================================================!

  subroutine part_apply(this, input_graph, inputs, output)

    class(partitioned_shifted_laplacian), intent(in) :: this
    class(directed_graph), intent(in)                       :: input_graph
    type(binding), intent(in), optional       :: inputs(:)
    class(field), allocatable, intent(inout) :: output

    type(stored_field)                     :: out
    class(field), allocatable :: state, q1, q2, a1, a2
    type(graph)                 :: dom
    real(dp), allocatable           :: total(:)

    call demand_the_recorded_context(this, input_graph)

    if (.not. present(inputs)) then
       error stop 'partitioned action: the action needs a state to read'
    end if
    if (size(inputs) /= 1) then
       error stop 'partitioned action: the action reads exactly one state'
    end if
    call bound_value(inputs, this % argument(1), state)
    dom = state % domain()
    if (.not. dom % same_as(this % whole % vertex_set())) then
       error stop 'partitioned action: the state must live on the global vertex carrier'
    end if

    ! -- NUMERICAL OVERLAP REFRESH, from the state handed in NOW: the
    ! whole's values copied onto each part along its share
    call restrict(this % g1, state, q1)
    call restrict(this % g2, state, q2)

    ! -- LOCAL TOPOLOGY ACTIONS, each on its own part
    call act_locally(this % local, this % g1, q1, a1)
    call act_locally(this % local, this % g2, q2, a2)

    ! -- OWNED ASSEMBLY, and the sum of the two contributions
    allocate(total(this % whole % num_vertices()))
    total = 0.0_dp
    call add_owned(this % g1, a1, total)
    call add_owned(this % g2, a2, total)

    out = stored_field('partitioned action', this % whole % vertex_set(), &
         & this % whole % num_vertices())
    call out % set_real_vector(total)

    if (allocated(output)) deallocate(output)
    allocate(output, source=out)

  end subroutine part_apply

  !===================================================================!
  ! The context guard: same cardinality is irrelevant, identity is
  ! everything. G1 and G2 were cut from one particular G.
  !===================================================================!

  subroutine demand_the_recorded_context(this, input_graph)

    class(partitioned_shifted_laplacian), intent(in) :: this
    class(directed_graph)                        , intent(in) :: input_graph

    type(graph) :: given, recorded

    given    = input_graph % vertex_set()
    recorded = this % whole % vertex_set()

    if (.not. given % same_as(recorded)) then
       error stop 'partitioned action: this decomposition belongs to another graph'
    end if

  end subroutine demand_the_recorded_context

  !===================================================================!
  ! Apply the local action on ONE part. The repack is only Fortran
  ! bookkeeping - an array constructor needs a concrete type - and
  ! the values are unchanged.
  !===================================================================!

  subroutine act_locally(local, part, q_part, local_image)

    type(shifted_laplacian), intent(in)  :: local
    class(stored_directed_graph), intent(in) :: part
    class(field)     , intent(in)  :: q_part
    class(field), allocatable, intent(out) :: local_image

    type(stored_field)                     :: qf
    class(field), allocatable :: out
    real(dp), allocatable           :: v(:)

    call q_part % real_vector(v)
    qf = stored_field('local state', part % vertex_set(), part % num_vertices())
    call qf % set_real_vector(v)

    call local % apply(part, local % bind([qf]), out)
    allocate(local_image, source=out)

  end subroutine act_locally

  !===================================================================!
  ! The many-to-one of a part's vertices to the whole's: each part
  ! vertex's image its whole vertex, read from the part's own share
  !===================================================================!

  function part_in_whole(part) result(along)

    class(stored_directed_graph), intent(in) :: part
    type(many_to_one)                 :: along

    type(finite_set) :: share

    share = part % share(SIDE_VERTEX)
    along = many_to_one(of=share % whole_members(), from=share, to=part % whole(SIDE_VERTEX))

  end function part_in_whole

  !===================================================================!
  ! Restrict the whole state to ONE part, its halo too: a copy along
  ! the part's share
  !===================================================================!

  subroutine restrict(part, state, q_part)

    class(stored_directed_graph), intent(in) :: part
    class(field)             , intent(in)    :: state
    class(field), allocatable, intent(inout) :: q_part

    type(disassembly) :: disassemble

    call disassemble % copy(state, into=q_part, connectivity=part_in_whole(part))

  end subroutine restrict

  !===================================================================!
  ! Assemble ONE part's local result into the whole and add its contribution.
  ! The mean along the share counts an owned vertex with proportion one
  ! and a halo copy with zero, so a vertex another part owns is zero
  ! here and the parts' contributions add.
  !===================================================================!

  subroutine add_owned(part, local_image, total)

    class(stored_directed_graph), intent(in) :: part
    class(field)         , intent(in)    :: local_image
    real(dp)             , intent(inout) :: total(:)

    type(assembly)            :: assemble
    type(stored_field)        :: owned
    type(finite_set)          :: share
    class(field), allocatable :: assembled_image
    real(dp), allocatable     :: v(:)

    ! One where this part owns the vertex, zero at a halo copy
    share = part % share(SIDE_VERTEX)
    owned = stored_field('owned', share % identity(), share % num_members())
    call owned % set_real_vector(merge(1.0_dp, 0.0_dp, share % owners(part % id()) == part % id()))

    ! The owned values in the whole's order, added to the total
    call assemble % mean(local_image, into=assembled_image, connectivity=part_in_whole(part), proportions=owned)
    call assembled_image % real_vector(v)
    total = total + v

  end subroutine add_owned

end module partitioned_shifted_laplacian_fixture
