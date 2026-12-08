!=====================================================================!
! Prepared numerical execution. A plan preserves the ordered arithmetic
! and the resolved input components of one or more laws on one input
! tuple, sharing identical vertices. Each output is a vertex with its
! varied multiplier; outputs may repeat, alias an input or lie anywhere
! in the plan. It owns no changing input or temporary value. A workspace
! belongs to one execution context; a backend executes the plan. The CPU
! implementation below is the numerical evaluator lifted from
! operation_expression, including its reverse pass and
! util_derivative_terms arithmetic: one forward, reverse and
! derivative-term sweep, over the whole plan or over the ancestry of the
! outputs requested. Preparation changes execution cost, never the laws
! or their support.
!
! Nomenclature. A law is evaluated at one point on
!
!      q          the state tuple the point stores, q(0:), one entry
!                 per component the law's domain lists
!      z          the design values at the point, z(1:designs)
!      position   the point's coordinates: space x, time t, and stochastic
!                 variables y, as declared and ordered by the law's domain
!
! A local residual R_j(q, z, position) of a point is output j; its
! gradient is the partial of that one output in the tuple q of that one
! point, not the assembled Newton Jacobian dR/dQ of a discretization,
! which a residual operator assembles from these partials. A Lagrangian
! output may be differentiated in one of its constraint multipliers
! lambda_k (the varied multiplier, read as zero). Its interpretation
! depends on the constraint; it need not be a physical reaction. The reverse weights of the vertices below
! are internal to one evaluation, d(output)/d(vertex); they are neither
! constraint multipliers nor the adjoints of a discretized system.
!
!      plan = execution_plan(plans)       the laws of plans, one tuple
!      evaluate_outputs                   every selected output, one
!                                         forward pass per multiplier
!      gradient_of_output                 one output's reverse pass at
!                                         the inputs last evaluated,
!                                         over that output's ancestry
!      terms_of_outputs                   derivative terms of outputs
!=====================================================================!
module operation_execution
  use iso_fortran_env, only : int64
  use util_precision, only : dp
  use util_derivative_terms, only : derivative_terms, partial, extended_terms, product_terms, quotient_terms, max_subset_width
  use util_derivative_terms, only : integer_power_terms, function_terms, derivative_table
  use token_identity, only : token, next_token
  implicit none
  private
  public :: execution_plan, execution_vertex, execution_workspace, execution_backend, cpu_backend
  public :: cpu_values, cpu_gradient, cpu_terms, evaluate_vertices, compiled_values
  public :: cpu_tangent_gradient, plan_tangent_gradient
  integer, parameter, public :: EXEC_VERTEX_LEAF = 1
  integer, parameter, public :: EXEC_VERTEX_CONSTANT = 2
  integer, parameter, public :: EXEC_VERTEX_SUM = 3
  integer, parameter, public :: EXEC_VERTEX_DIFFERENCE = 4
  integer, parameter, public :: EXEC_VERTEX_PRODUCT = 5
  integer, parameter, public :: EXEC_VERTEX_QUOTIENT = 6
  integer, parameter, public :: EXEC_VERTEX_INTEGER_POWER = 7
  integer, parameter, public :: EXEC_VERTEX_REAL_POWER = 8
  integer, parameter, public :: EXEC_VERTEX_FUNCTION = 9
  integer, parameter, public :: EXEC_VERTEX_DERIVATIVE = 10
  integer, parameter, public :: EXEC_ARGUMENT_STATE = 1
  integer, parameter, public :: EXEC_ARGUMENT_DESIGN = 2
  integer, parameter, public :: EXEC_ARGUMENT_MULTIPLIER = 3
  integer, parameter, public :: EXEC_ARGUMENT_COORDINATE = 4
  integer, parameter, public :: EXEC_SINE = 1
  integer, parameter, public :: EXEC_COSINE = 2
  integer, parameter, public :: EXEC_EXPONENTIAL = 3
  integer, parameter, public :: EXEC_LOGARITHM = 4
  integer, parameter, public :: EXEC_SQUARE_ROOT = 5
  integer, parameter, public :: EXEC_UNIT_STEP = 6
  integer, parameter, public :: EXEC_POSITIVE_PART = 7

  ! A resolved instruction, exported by value for another backend to
  ! compile once. State leaves read component; other leaves read field.
  type :: execution_vertex
     integer :: kind, first, second, argument, field, order, component
     real(dp) :: coefficient
  end type

  type :: execution_plan
     private
     integer, allocatable :: kind(:), first(:), second(:), argument(:), field(:), order(:), component(:)
     real(dp), allocatable :: coefficient(:)
     ! per output: its vertex, its varied multiplier (zero for a value)
     ! and its ancestry; the outputs of one vertex share one ancestry
     integer, allocatable :: roots(:), selectors(:), ancestry_of(:)
     ! ancestry k, in an evaluation order with its root last, is
     ! ancestry(start(k):start(k+1)-1); live is their union, in order
     integer, allocatable :: start(:), ancestry(:), live(:)
     ! of ancestry k, the vertices that read the state or a multiplier,
     ! directly or through others, in the same order, are
     ! active_ancestry(active_start(k):active_start(k+1)-1): the reverse
     ! pass of the partials in the state visits these alone, since a
     ! vertex of neither has no partial in the state and reads no vertex
     ! that has one
     integer, allocatable :: active_start(:), active_ancestry(:)
     integer :: designs = 1, components = 0
     ! created with the plan and shared by its copies: a workspace
     ! evaluated with this plan is bound to it
     type(token) :: identity
   contains
     procedure :: num_vertices
     procedure :: vertices
     procedure :: ancestry_vertices
     procedure :: live_vertices
     procedure :: matches => plan_matches
     procedure :: identity_token
     procedure :: num_outputs
     procedure :: output
     procedure :: varied_multiplier
     procedure :: num_components
     procedure :: num_designs
     procedure, private :: traced
     procedure, private :: selected_output
  end type

  type :: execution_workspace
     private
     ! per vertex: its value, the value's partial in the varied
     ! multiplier, its reverse weight d(output)/d(vertex) and that
     ! weight's partial in the varied multiplier; and per vertex its
     ! derivative coefficients over the subsets of the directions
     real(dp), allocatable :: vertex_values(:), multiplier_partials(:)
     real(dp), allocatable :: reverse_weights(:), mixed_reverse_weights(:)
     real(dp), allocatable :: vertex_coefficients(:,:)
     ! the vertices and ancestries gathered into schedule, by selection index
     integer, allocatable :: vertex_selection(:), ancestry_selection(:), schedule(:)
     integer :: selection_index = 0
     ! the plan and the inputs of the last evaluate_outputs, at which
     ! gradient_of_output differentiates, and the outputs evaluated; the
     ! multiplier whose partials multiplier_partials contains, over the
     ! ancestry dual_ancestry, or over that multiplier's whole group
     ! where it is zero
     type(token) :: frozen_plan
     real(dp), allocatable :: frozen_q(:), frozen_z(:), frozen_position(:)
     logical, allocatable :: frozen_output(:)
     logical :: frozen_positioned = .false.
     integer :: dual_selector = 0, dual_ancestry = 0
   contains
     procedure :: reserve
     procedure :: vertex_value
     procedure :: matches => workspace_matches
  end type

  ! Impure backend contracts permit future device runtimes. The concrete
  ! CPU methods are pure, so the existing pure expression APIs remain so.
  type, abstract :: execution_backend
   contains
     procedure :: evaluate_vertices => backend_vertices
     procedure(value_interface), deferred :: evaluate
     procedure(gradient_interface), deferred :: gradient
     procedure(terms_interface), deferred :: terms
     procedure(outputs_interface), deferred :: evaluate_outputs
     procedure(output_gradient_interface), deferred :: gradient_of_output
     procedure(output_terms_interface), deferred :: terms_of_outputs
  end type

  type, extends(execution_backend) :: cpu_backend
   contains
     procedure :: evaluate => evaluate_cpu
     procedure :: gradient => gradient_cpu
     procedure :: terms => terms_cpu
     procedure :: evaluate_outputs => evaluate_outputs_cpu
     procedure :: gradient_of_output => gradient_of_output_cpu
     procedure :: terms_of_outputs => terms_of_outputs_cpu
  end type

  interface execution_plan
     module procedure prepare
     module procedure composed
     module procedure prepared_vertices
  end interface

  abstract interface
     subroutine native_interface(code, q, z, position, vertices, outputs, succeeded)
       import :: dp, int64
       integer(int64), intent(in) :: code
       real(dp), intent(in) :: q(0:), z(:), position(:)
       real(dp), intent(inout) :: vertices(:), outputs(:)
       logical, intent(out) :: succeeded
     end subroutine
     subroutine value_interface(this, plan, q, z, workspace, value, position)
       import :: execution_backend, execution_plan, execution_workspace, dp
       class(execution_backend), intent(in) :: this
       type(execution_plan), intent(in) :: plan
       real(dp), intent(in) :: q(0:), z(:)
       class(execution_workspace), intent(inout) :: workspace
       real(dp), intent(out) :: value
       real(dp), intent(in), optional :: position(:)
     end subroutine
     subroutine gradient_interface(this, plan, q, z, workspace, value, state_gradient, position, design_gradient, &
          position_gradient)
       import :: execution_backend, execution_plan, execution_workspace, dp
       class(execution_backend), intent(in) :: this
       type(execution_plan), intent(in) :: plan
       real(dp), intent(in) :: q(0:), z(:)
       class(execution_workspace), intent(inout) :: workspace
       real(dp), intent(out) :: value, state_gradient(0:)
       real(dp), intent(in), optional :: position(:)
       real(dp), intent(out), optional :: design_gradient(:), position_gradient(:)
     end subroutine
     subroutine terms_interface(this, plan, q, z, workspace, result, position, time_jet)
       import :: execution_backend, execution_plan, execution_workspace, dp, derivative_terms
       class(execution_backend), intent(in) :: this
       type(execution_plan), intent(in) :: plan
       type(derivative_terms), intent(in) :: q(0:), z(:)
       class(execution_workspace), intent(inout) :: workspace
       type(derivative_terms), intent(out) :: result
       real(dp), intent(in), optional :: position(:)
       type(derivative_terms), intent(in), optional :: time_jet
     end subroutine
     subroutine outputs_interface(this, plan, q, z, workspace, output_values, position, selected)
       import :: execution_backend, execution_plan, execution_workspace, dp
       class(execution_backend), intent(in) :: this
       type(execution_plan), intent(in) :: plan
       real(dp), intent(in) :: q(0:), z(:)
       class(execution_workspace), intent(inout) :: workspace
       real(dp), intent(inout) :: output_values(:)
       real(dp), intent(in), optional :: position(:)
       logical, intent(in), optional :: selected(:)
     end subroutine
     subroutine output_gradient_interface(this, plan, output, workspace, value, state_gradient, design_gradient, &
          position_gradient)
       import :: execution_backend, execution_plan, execution_workspace, dp
       class(execution_backend), intent(in) :: this
       type(execution_plan), intent(in) :: plan
       integer, intent(in) :: output
       class(execution_workspace), intent(inout) :: workspace
       real(dp), intent(out) :: value
       real(dp), intent(inout) :: state_gradient(0:)
       real(dp), intent(out), optional :: design_gradient(:), position_gradient(:)
     end subroutine
     subroutine output_terms_interface(this, plan, q, z, workspace, results, position, selected)
       import :: execution_backend, execution_plan, execution_workspace, dp, derivative_terms
       class(execution_backend), intent(in) :: this
       type(execution_plan), intent(in) :: plan
       type(derivative_terms), intent(in) :: q(0:), z(:)
       class(execution_workspace), intent(inout) :: workspace
       type(derivative_terms), intent(inout) :: results(:)
       real(dp), intent(in), optional :: position(:)
       logical, intent(in), optional :: selected(:)
     end subroutine
  end interface
contains

  ! One law: its last vertex is the output.
  function prepare(kind, first, second, argument, field, order, coefficient, component, varied, designs, components) result(this)
    integer, intent(in) :: kind(:), first(:), second(:), argument(:), field(:), order(:), component(:)
    real(dp), intent(in) :: coefficient(:)
    integer, intent(in) :: varied, designs, components
    type(execution_plan) :: this
    this = optimize(kind, first, second, argument, field, order, coefficient, component, [size(kind)], [varied], &
         designs, components)
  end function

  ! A lowered graph, with several demanded outputs, uses the same
  ! ordered interning as expressions and composed plans.
  function prepared_vertices(nodes, outputs, selectors, designs, components) result(this)
    type(execution_vertex), intent(in) :: nodes(:)
    integer, intent(in) :: outputs(:), selectors(:), designs, components
    type(execution_plan) :: this
    this = optimize(nodes % kind, nodes % first, nodes % second, nodes % argument, nodes % field, nodes % order, &
         nodes % coefficient, nodes % component, outputs, selectors, designs, components)
  end function

  ! The outputs of several plans over one input tuple, in order, their
  ! identical vertices merged once by optimize. The tuple's meaning is the caller's
  ! to match; its component count must agree, and the design count is
  ! the largest any plan reads.
  function composed(plans) result(this)
    type(execution_plan), intent(in) :: plans(:)
    type(execution_plan) :: this
    integer, allocatable :: kind(:), first(:), second(:), argument(:), field(:), order(:), component(:)
    integer, allocatable :: outputs(:), selectors(:)
    real(dp), allocatable :: coefficient(:)
    integer :: p, vertex_count, output_count, plan_vertices, plan_outputs, designs

    if (size(plans) == 0) error stop 'operation_execution: a composed plan requires a plan'
    vertex_count = 0; output_count = 0; designs = 1
    do p = 1, size(plans)
       if (.not. allocated(plans(p) % roots)) error stop 'operation_execution: the plan has not been prepared'
       if (plans(p) % components /= plans(1) % components) &
            error stop 'operation_execution: composed plans must read one input tuple'
       vertex_count = vertex_count + size(plans(p) % kind); output_count = output_count + size(plans(p) % roots)
       designs = max(designs, plans(p) % designs)
    end do
    allocate(kind(vertex_count), first(vertex_count), second(vertex_count), argument(vertex_count), &
         field(vertex_count), order(vertex_count), component(vertex_count), coefficient(vertex_count))
    allocate(outputs(output_count), selectors(output_count))
    vertex_count = 0; output_count = 0
    do p = 1, size(plans)
       associate(plan => plans(p), n => vertex_count, m => output_count)
         plan_vertices = size(plan % kind); plan_outputs = size(plan % roots)
         kind(n+1:n+plan_vertices) = plan % kind
         argument(n+1:n+plan_vertices) = plan % argument
         field(n+1:n+plan_vertices) = plan % field
         order(n+1:n+plan_vertices) = plan % order
         component(n+1:n+plan_vertices) = plan % component
         coefficient(n+1:n+plan_vertices) = plan % coefficient
         first(n+1:n+plan_vertices) = merge(plan % first + n, 0, plan % first > 0)
         second(n+1:n+plan_vertices) = merge(plan % second + n, 0, plan % second > 0)
         outputs(m+1:m+plan_outputs) = plan % roots + n
         selectors(m+1:m+plan_outputs) = plan % selectors
       end associate
       vertex_count = vertex_count + plan_vertices; output_count = output_count + plan_outputs
    end do
    this = optimize(kind, first, second, argument, field, order, coefficient, component, outputs, selectors, &
         designs, plans(1) % components)
  end function

  ! The plan of ordered vertices optimized: identical vertices merged
  ! once, the outputs mapped onto the merged vertices, and the ancestry
  ! of every distinct output vertex.
  function optimize(kind, first, second, argument, field, order, coefficient, component, outputs, selectors, &
       designs, components) result(this)
    integer, intent(in) :: kind(:), first(:), second(:), argument(:), field(:), order(:), component(:)
    integer, intent(in) :: outputs(:), selectors(:)
    real(dp), intent(in) :: coefficient(:)
    integer, intent(in) :: designs, components
    type(execution_plan) :: this
    integer, allocatable :: table(:), mapped(:), source(:), left(:), right(:)
    integer :: n, capacity, used, i, j, slot, f, s, k
    integer(int64) :: hash, bits(storage_size(0.0_dp)/64)

    n = size(kind)
    if (n == 0) error stop 'operation_execution: a plan requires an output vertex'
    if (any([size(first),size(second),size(argument),size(field),size(order),size(coefficient),size(component)] /= n)) &
         error stop 'operation_execution: inconsistent vertex arrays'
    if (size(outputs) == 0 .or. size(outputs) /= size(selectors)) &
         error stop 'operation_execution: one multiplier selector is required per output'
    if (any(outputs < 1) .or. any(outputs > n)) error stop 'operation_execution: an output must name a vertex'
    if (any(selectors < 0)) error stop 'operation_execution: a varied multiplier is positive, or zero for none'
    capacity = 2*n + 1
    allocate(table(capacity), source(n), mapped(0:n), left(n), right(n), source=0)
    used = 0
    do i = 1, n
       if (first(i) < 0 .or. first(i) >= i .or. second(i) < 0 .or. second(i) >= i) &
            error stop 'operation_execution: operands must precede their vertex'
       select case(kind(i))
       case(EXEC_VERTEX_LEAF)
          if (argument(i) < EXEC_ARGUMENT_STATE .or. argument(i) > EXEC_ARGUMENT_COORDINATE .or. field(i) < 1) &
               error stop 'operation_execution: invalid leaf argument or field'
          if (argument(i) == EXEC_ARGUMENT_STATE) then
             if (component(i) < 0 .or. component(i) >= components) &
                  error stop 'operation_execution: state leaf is outside the tuple'
          end if
       case(EXEC_VERTEX_CONSTANT)
          continue
       case(EXEC_VERTEX_SUM:EXEC_VERTEX_QUOTIENT)
          if (first(i) == 0 .or. second(i) == 0) error stop 'operation_execution: a binary instruction needs two operands'
       case(EXEC_VERTEX_INTEGER_POWER:EXEC_VERTEX_DERIVATIVE)
          if (first(i) == 0) error stop 'operation_execution: a unary instruction needs an operand'
       case default
          error stop 'operation_execution: unknown instruction'
       end select
       f = mapped(first(i)); s = mapped(second(i))
       hash = int(kind(i),int64)
       call mix(f); call mix(s); call mix(argument(i)); call mix(field(i)); call mix(order(i)); call mix(component(i))
       bits = transfer(coefficient(i), bits)
       do k = 1, size(bits)
          hash = ieor(ishftc(hash,7),bits(k))
       end do
       slot = int(modulo(iand(hash,huge(hash)),int(capacity,int64))) + 1
       do
          j = table(slot)
          if (j == 0) exit
          if (same(source(j),i) .and. left(j) == f .and. right(j) == s) exit
          slot = modulo(slot,capacity) + 1
       end do
       if (j == 0) then
          used = used + 1
          j = used
          source(j) = i; left(j) = f; right(j) = s; table(slot) = j
       end if
       mapped(i) = j
    end do
    this % kind = kind(source(:used)); this % first = left(:used); this % second = right(:used)
    this % argument = argument(source(:used)); this % field = field(source(:used)); this % order = order(source(:used))
    this % coefficient = coefficient(source(:used)); this % component = component(source(:used))
    this % roots = mapped(outputs); this % selectors = selectors
    this % designs = designs; this % components = components
    call this % traced()
    this % identity = next_token()
  contains
    subroutine mix(value)
      integer, intent(in) :: value
      hash = ieor(ishftc(hash,7),int(value,int64))
    end subroutine
    logical function same(a,b)
      integer, intent(in) :: a,b
      ! Bit comparison preserves signed zero and never equates different
      ! NaN payloads. No commutation or floating-point reassociation.
      same = kind(a)==kind(b) .and. argument(a)==argument(b) .and. field(a)==field(b) .and. &
           order(a)==order(b) .and. component(a)==component(b) .and. &
           all(transfer(coefficient(a),bits)==transfer(coefficient(b),bits))
    end function
  end function

  ! The ancestry of each distinct output vertex: the vertices it reads,
  ! directly or through others, in depth-first post-order, so that every
  ! vertex follows its operands and the output is last. Formed once,
  ! with the plan; its total size is the sum of the outputs' own sizes.
  ! Each ancestry's active vertices, those that read the state or a
  ! multiplier, are listed beside it in the same order.
  subroutine traced(this)
    class(execution_plan), intent(inout) :: this
    integer, allocatable :: index_of(:), visited(:), stack(:), grown(:), active_start(:), active_ancestry(:)
    logical, allocatable :: expanded(:), active(:)
    integer :: n, m, o, root, count, total, top, i, t, k, a

    n = size(this % kind); m = size(this % roots)
    allocate(index_of(n), visited(n), source=0)
    allocate(stack(2*n+1), expanded(2*n+1), this % ancestry_of(m), this % start(m+1), this % ancestry(n))
    count = 0; total = 0; this % start(1) = 1
    do o = 1, m
       root = this % roots(o)
       if (index_of(root) == 0) then
          count = count + 1; index_of(root) = count
          top = 1; stack(1) = root; expanded(1) = .false.
          do while (top > 0)
             i = stack(top)
             if (expanded(top)) then
                top = top - 1
                if (total == size(this % ancestry)) then
                   allocate(grown(2*total)); grown(:total) = this % ancestry
                   call move_alloc(grown, this % ancestry)
                end if
                total = total + 1; this % ancestry(total) = i
                cycle
             end if
             if (visited(i) == count) then
                top = top - 1
                cycle
             end if
             visited(i) = count; expanded(top) = .true.
             if (this % second(i) > 0) call push(this % second(i))
             if (this % first(i) > 0) call push(this % first(i))
          end do
          this % start(count+1) = total + 1
       end if
       this % ancestry_of(o) = index_of(root)
    end do
    this % start = this % start(:count+1)
    this % ancestry = this % ancestry(:total)
    ! the union of the ancestries, each vertex at its first occurrence:
    ! the operands of a vertex precede it in its own ancestry or earlier
    visited = 0
    allocate(grown(total)); count = 0
    do t = 1, total
       i = this % ancestry(t)
       if (visited(i) /= 0) cycle
       visited(i) = 1; count = count + 1; grown(count) = i
    end do
    this % live = grown(:count)
    ! the vertices that read the state or a multiplier, in the union's
    ! order, each after its operands; then each ancestry's own, in its
    ! order
    allocate(active(n), source=.false.)
    do t = 1, size(this % live)
       i = this % live(t)
       if (this % kind(i) == EXEC_VERTEX_LEAF) then
          active(i) = this % argument(i) == EXEC_ARGUMENT_STATE .or. this % argument(i) == EXEC_ARGUMENT_MULTIPLIER
       else
          if (this % first(i) > 0) active(i) = active(this % first(i))
          if (this % second(i) > 0) active(i) = active(i) .or. active(this % second(i))
       end if
    end do
    a = size(this % start) - 1
    allocate(active_start(a + 1), active_ancestry(size(this % ancestry)))
    total = 0
    do k = 1, a
       active_start(k) = total + 1
       do t = this % start(k), this % start(k + 1) - 1
          i = this % ancestry(t)
          if (.not. active(i)) cycle
          total = total + 1
          active_ancestry(total) = i
       end do
    end do
    active_start(a + 1) = total + 1
    this % active_start    = active_start
    this % active_ancestry = active_ancestry(:total)
  contains
    subroutine push(vertex)
      integer, intent(in) :: vertex
      if (visited(vertex) == count) return
      top = top + 1; stack(top) = vertex; expanded(top) = .false.
    end subroutine
  end subroutine

  pure integer function num_vertices(this)
    class(execution_plan), intent(in) :: this
    num_vertices = 0
    if (allocated(this % kind)) num_vertices = size(this % kind)
  end function

  function vertices(this) result(nodes)
    class(execution_plan), intent(in) :: this
    type(execution_vertex), allocatable :: nodes(:)
    integer :: i
    allocate(nodes(this % num_vertices()))
    do i = 1, size(nodes)
       nodes(i) = execution_vertex(this % kind(i),this % first(i),this % second(i), &
            this % argument(i),this % field(i),this % order(i),this % component(i),this % coefficient(i))
    end do
  end function

  ! Ordered ancestry and its union are views of the prepared incidence.
  function ancestry_vertices(this, output) result(indices)
    class(execution_plan), intent(in) :: this
    integer, intent(in) :: output
    integer, allocatable :: indices(:)
    integer :: k
    k = this % ancestry_of(this % selected_output(output))
    indices = this % ancestry(this % start(k):this % start(k + 1) - 1)
  end function

  function live_vertices(this) result(indices)
    class(execution_plan), intent(in) :: this
    integer, allocatable :: indices(:)
    indices = this % live
  end function

  pure function identity_token(this) result(identity)
    class(execution_plan), intent(in) :: this
    type(token) :: identity
    identity = this % identity
  end function

  pure logical function plan_matches(this, other)
    class(execution_plan), intent(in) :: this
    type(execution_plan), intent(in) :: other
    plan_matches = this % identity % matches(other % identity)
  end function

  pure logical function workspace_matches(this, plan)
    class(execution_workspace), intent(in) :: this
    type(execution_plan), intent(in) :: plan
    workspace_matches = this % frozen_plan % matches(plan % identity)
  end function

  pure real(dp) function vertex_value(this, index)
    class(execution_workspace), intent(in) :: this
    integer, intent(in) :: index
    vertex_value = this % vertex_values(index)
  end function

  pure integer function num_outputs(this)
    class(execution_plan), intent(in) :: this
    num_outputs = 0
    if (allocated(this % roots)) num_outputs = size(this % roots)
  end function

  ! The vertex of output i, the first by default; zero before preparation.
  pure integer function output(this, i)
    class(execution_plan), intent(in) :: this
    integer, intent(in), optional :: i
    output = 0
    if (.not. allocated(this % roots)) return
    output = this % roots(this % selected_output(i))
  end function

  ! The multiplier output i is the partial in, zero for its value.
  pure integer function varied_multiplier(this, i)
    class(execution_plan), intent(in) :: this
    integer, intent(in), optional :: i
    varied_multiplier = 0
    if (.not. allocated(this % roots)) return
    varied_multiplier = this % selectors(this % selected_output(i))
  end function

  pure integer function selected_output(this, i) result(o)
    class(execution_plan), intent(in) :: this
    integer, intent(in), optional :: i
    o = 1
    if (present(i)) o = i
    if (o < 1 .or. o > size(this % roots)) error stop 'operation_execution: the plan has no such output'
  end function

  pure subroutine require_prepared(plan, designs)
    type(execution_plan), intent(in) :: plan
    integer, intent(in) :: designs
    if (.not. allocated(plan % roots)) error stop 'operation_execution: the plan has not been prepared'
    if (designs < plan % designs) error stop 'operation_execution: missing design values'
  end subroutine

  pure integer function num_components(this)
    class(execution_plan), intent(in) :: this
    num_components = this % components
  end function

  pure integer function num_designs(this)
    class(execution_plan), intent(in) :: this
    num_designs = this % designs
  end function

  pure subroutine reserve(this, n, reverse, directions)
    class(execution_workspace), intent(inout) :: this
    integer, intent(in) :: n
    logical, intent(in), optional :: reverse
    integer, intent(in), optional :: directions
    if (present(directions)) then
       if (directions < 0 .or. directions > max_subset_width()) &
            error stop 'operation_execution: derivative direction count exceeds the subset width'
       if (allocated(this % vertex_coefficients)) then
          if (size(this % vertex_coefficients,1) /= 2**directions .or. size(this % vertex_coefficients,2) < n) &
               deallocate(this % vertex_coefficients)
       end if
       if (.not. allocated(this % vertex_coefficients)) allocate(this % vertex_coefficients(0:2**directions-1,n))
       return
    end if
    if (allocated(this % vertex_values)) then
       if (size(this % vertex_values) < n) deallocate(this % vertex_values,this % multiplier_partials)
    end if
    if (.not. allocated(this % vertex_values)) allocate(this % vertex_values(n),this % multiplier_partials(n))
    if (.not. present(reverse)) return
    if (.not. reverse) return
    if (allocated(this % reverse_weights)) then
       if (size(this % reverse_weights) < n) deallocate(this % reverse_weights,this % mixed_reverse_weights)
    end if
    if (.not. allocated(this % reverse_weights)) allocate(this % reverse_weights(n),this % mixed_reverse_weights(n))
  end subroutine

  pure subroutine evaluate_cpu(this, plan, q, z, workspace, value, position)
    class(cpu_backend), intent(in) :: this
    type(execution_plan), intent(in) :: plan
    real(dp), intent(in) :: q(0:), z(:)
    class(execution_workspace), intent(inout) :: workspace
    real(dp), intent(out) :: value
    real(dp), intent(in), optional :: position(:)
    call require_prepared(plan,size(z))
    ! one output sweeps the whole plan, as an unprepared law does; of
    ! several, the first output's ancestry alone
    associate(k => plan % ancestry_of(1))
    associate(path => plan % ancestry(plan % start(k):plan % start(k+1)-1))
    if (size(plan % roots) == 1) then
       call cpu_values(plan % kind,plan % first,plan % second,plan % argument,plan % field,plan % order, &
            plan % coefficient,plan % component,plan % selectors(1),plan % roots(1),q,z,workspace,value,position)
    else
       call cpu_values(plan % kind,plan % first,plan % second,plan % argument,plan % field,plan % order, &
            plan % coefficient,plan % component,plan % selectors(1),plan % roots(1),q,z,workspace,value,position,path)
    end if
    end associate
    end associate
  end subroutine

  pure subroutine gradient_cpu(this, plan, q, z, workspace, value, state_gradient, position, design_gradient, &
       position_gradient)
    class(cpu_backend), intent(in) :: this
    type(execution_plan), intent(in) :: plan
    real(dp), intent(in) :: q(0:), z(:)
    class(execution_workspace), intent(inout) :: workspace
    real(dp), intent(out) :: value, state_gradient(0:)
    real(dp), intent(in), optional :: position(:)
    real(dp), intent(out), optional :: design_gradient(:), position_gradient(:)
    call require_prepared(plan,size(z))
    associate(k => plan % ancestry_of(1))
    associate(path => plan % ancestry(plan % start(k):plan % start(k+1)-1))
    if (size(plan % roots) == 1) then
       call cpu_gradient(plan % kind,plan % first,plan % second,plan % argument,plan % field,plan % order, &
            plan % coefficient,plan % component,plan % selectors(1),plan % roots(1),q,z,workspace,value, &
            state_gradient,position,design_gradient,position_gradient)
    else
       call cpu_gradient(plan % kind,plan % first,plan % second,plan % argument,plan % field,plan % order, &
            plan % coefficient,plan % component,plan % selectors(1),plan % roots(1),q,z,workspace,value, &
            state_gradient,position,design_gradient,position_gradient,path)
    end if
    end associate
    end associate
  end subroutine

  pure subroutine terms_cpu(this, plan, q, z, workspace, result, position, time_jet)
    class(cpu_backend), intent(in) :: this
    type(execution_plan), intent(in) :: plan
    type(derivative_terms), intent(in) :: q(0:), z(:)
    class(execution_workspace), intent(inout) :: workspace
    type(derivative_terms), intent(out) :: result
    real(dp), intent(in), optional :: position(:)
    type(derivative_terms), intent(in), optional :: time_jet
    integer :: directions
    call require_prepared(plan,plan % designs)
    directions = directions_of(plan,q,z)
    if (plan % selectors(1) > 0) directions = directions + 1
    associate(k => plan % ancestry_of(1))
    associate(path => plan % ancestry(plan % start(k):plan % start(k+1)-1))
    if (size(plan % roots) == 1) then
       call cpu_terms(plan % kind,plan % first,plan % second,plan % argument,plan % field,plan % order, &
            plan % coefficient,plan % component,plan % selectors(1),plan % roots(1),q,z,directions,workspace,result, &
            position,time_jet=time_jet)
    else
       call cpu_terms(plan % kind,plan % first,plan % second,plan % argument,plan % field,plan % order, &
            plan % coefficient,plan % component,plan % selectors(1),plan % roots(1),q,z,directions,workspace,result, &
            position,path,time_jet)
    end if
    end associate
    end associate
    if (plan % selectors(1) > 0) result = partial(result,directions)
  end subroutine

  ! The caller's derivative directions, checking the inputs' layout.
  pure integer function directions_of(plan, q, z) result(directions)
    type(execution_plan), intent(in) :: plan
    type(derivative_terms), intent(in) :: q(0:), z(:)
    if (size(q) /= plan % components .or. size(z) < plan % designs) &
         error stop 'operation_execution: derivative inputs do not match the plan'
    directions = z(1) % num_directions()
    if (size(q) > 0) directions = max(directions,q(0) % num_directions())
  end function

  !===================================================================!
  ! The selected outputs (every output by default) at one tuple (q, z)
  ! and position: output_values(o) is output o's value, or its partial
  ! in its varied multiplier; an output not selected keeps its entry,
  ! and no vertex outside the selected ancestries is evaluated, so a law
  ! not selected is not evaluated outside its domain. The outputs of no
  ! varied multiplier share one forward pass; those of multiplier k
  ! share one forward pass with that multiplier's partials. The plan's
  ! identity and the inputs are recorded in the workspace, so that
  ! gradient_of_output differentiates at them and at no later input.
  !===================================================================!

  pure subroutine evaluate_outputs_cpu(this, plan, q, z, workspace, output_values, position, selected)
    class(cpu_backend), intent(in) :: this
    type(execution_plan), intent(in) :: plan
    real(dp), intent(in) :: q(0:), z(:)
    class(execution_workspace), intent(inout) :: workspace
    real(dp), intent(inout) :: output_values(:)
    real(dp), intent(in), optional :: position(:)
    logical, intent(in), optional :: selected(:)
    logical, allocatable :: chosen(:), pending(:)
    integer :: output_count, o, k, multiplier, count

    call require_prepared(plan,size(z))
    output_count = size(plan % roots)
    if (size(output_values) /= output_count) error stop 'operation_execution: one value is returned per output'
    call chosen_outputs(plan,selected,chosen)
    workspace % frozen_plan = plan % identity
    workspace % frozen_q = q
    workspace % frozen_z = z
    workspace % frozen_positioned = present(position)
    if (present(position)) workspace % frozen_position = position
    workspace % frozen_output = chosen
    workspace % dual_selector = 0
    workspace % dual_ancestry = 0
    ! every output selected, none varied: the precomputed union
    if (all(chosen) .and. all(plan % selectors == 0)) then
       call forward_sweep(plan % kind,plan % first,plan % second,plan % argument,plan % field,plan % order, &
            plan % coefficient,plan % component,0,q,z,workspace,position,plan % live)
    else if (any(chosen .and. plan % selectors == 0)) then
       call gathered(plan,workspace,chosen .and. plan % selectors == 0,count)
       call forward_sweep(plan % kind,plan % first,plan % second,plan % argument,plan % field,plan % order, &
            plan % coefficient,plan % component,0,q,z,workspace,position,workspace % schedule(:count))
    end if
    do o = 1, output_count
       if (chosen(o) .and. plan % selectors(o) == 0) output_values(o) = workspace % vertex_values(plan % roots(o))
    end do
    if (.not. any(chosen .and. plan % selectors > 0)) return
    pending = chosen .and. plan % selectors > 0
    do o = 1, output_count
       if (.not. pending(o)) cycle
       multiplier = plan % selectors(o)
       call gathered(plan,workspace,pending .and. plan % selectors == multiplier,count)
       call forward_sweep(plan % kind,plan % first,plan % second,plan % argument,plan % field,plan % order, &
            plan % coefficient,plan % component,multiplier,q,z,workspace,position,workspace % schedule(:count))
       do k = o, output_count
          if (.not. pending(k) .or. plan % selectors(k) /= multiplier) cycle
          output_values(k) = workspace % multiplier_partials(plan % roots(k))
          pending(k) = .false.
       end do
       workspace % dual_selector = multiplier
    end do
  end subroutine

  !===================================================================!
  ! The partials of one output in the tuple q of its point, at the
  ! inputs of the last evaluate_outputs on this workspace with this
  ! plan (a copy of the plan is the plan): one reverse pass over the
  ! output's ancestry alone, every contribution of a shared operand
  ! accumulated. The write is sparse: state_gradient(c) is overwritten
  ! for every state component c the output's ancestry reads and left
  ! unchanged elsewhere, so a caller that reads the whole array sets it
  ! to zero first. The partials in the design and in the coordinates
  ! are written whole when requested. An output of a varied multiplier
  ! repeats the forward pass with that multiplier's partials over its
  ! ancestry unless the workspace already contains them. Another plan, a
  ! workspace never evaluated, or one whose forward storage a scalar
  ! call has since overwritten, is refused.
  !===================================================================!

  pure subroutine gradient_of_output_cpu(this, plan, output, workspace, value, state_gradient, design_gradient, &
       position_gradient)
    class(cpu_backend), intent(in) :: this
    type(execution_plan), intent(in) :: plan
    integer, intent(in) :: output
    class(execution_workspace), intent(inout) :: workspace
    real(dp), intent(out) :: value
    real(dp), intent(inout) :: state_gradient(0:)
    real(dp), intent(out), optional :: design_gradient(:), position_gradient(:)
    integer :: k, multiplier, t, i
    logical :: current

    call require_prepared(plan,plan % designs)
    if (output < 1 .or. output > size(plan % roots)) error stop 'operation_execution: the plan has no such output'
    if (.not. workspace % frozen_plan % matches(plan % identity)) &
         error stop 'operation_execution: the outputs were not last evaluated with this workspace and plan'
    if (.not. workspace % frozen_output(output)) error stop 'operation_execution: the output was not evaluated'
    if (size(state_gradient) < plan % components) error stop 'operation_execution: the gradient is shorter than the tuple'
    k = plan % ancestry_of(output)
    multiplier = plan % selectors(output)
    ! the reverse pass visits the output's active vertices alone, unless
    ! the partials in the design or the coordinates are requested
    associate(path => plan % ancestry(plan % start(k):plan % start(k+1)-1), &
         active_path => plan % active_ancestry(plan % active_start(k):plan % active_start(k+1)-1))
    if (multiplier > 0) then
       current = workspace % dual_selector == multiplier .and. &
            (workspace % dual_ancestry == 0 .or. workspace % dual_ancestry == k)
       if (.not. current) then
          if (workspace % frozen_positioned) then
             call forward_sweep(plan % kind,plan % first,plan % second,plan % argument,plan % field,plan % order, &
                  plan % coefficient,plan % component,multiplier,workspace % frozen_q,workspace % frozen_z,workspace, &
                  workspace % frozen_position,path)
          else
             call forward_sweep(plan % kind,plan % first,plan % second,plan % argument,plan % field,plan % order, &
                  plan % coefficient,plan % component,multiplier,workspace % frozen_q,workspace % frozen_z,workspace, &
                  schedule=path)
          end if
          workspace % dual_selector = multiplier
          workspace % dual_ancestry = k
       end if
       value = workspace % multiplier_partials(plan % roots(output))
    else
       value = workspace % vertex_values(plan % roots(output))
    end if
    do t = 1, size(active_path)
       i = active_path(t)
       if (plan % kind(i) == EXEC_VERTEX_LEAF .and. plan % argument(i) == EXEC_ARGUMENT_STATE) &
            state_gradient(plan % component(i)) = 0.0_dp
    end do
    if (present(design_gradient)) design_gradient = 0.0_dp
    if (present(position_gradient)) position_gradient = 0.0_dp
    if (present(design_gradient) .or. present(position_gradient)) then
       call reverse_sweep(plan % kind,plan % first,plan % second,plan % argument,plan % field,plan % order, &
            plan % coefficient,plan % component,multiplier,plan % roots(output),workspace,state_gradient, &
            design_gradient,position_gradient,path)
    else
       call reverse_sweep(plan % kind,plan % first,plan % second,plan % argument,plan % field,plan % order, &
            plan % coefficient,plan % component,multiplier,plan % roots(output),workspace,state_gradient, &
            schedule=active_path)
    end if
    end associate
  end subroutine

  !===================================================================!
  ! The derivative terms of the selected outputs (every output by
  ! default) on the caller's directions; an output not selected keeps
  ! its entry. As evaluate_outputs, one pass per varied multiplier,
  ! that multiplier's direction appended and its partial returned.
  !===================================================================!

  pure subroutine terms_of_outputs_cpu(this, plan, q, z, workspace, results, position, selected)
    class(cpu_backend), intent(in) :: this
    type(execution_plan), intent(in) :: plan
    type(derivative_terms), intent(in) :: q(0:), z(:)
    class(execution_workspace), intent(inout) :: workspace
    type(derivative_terms), intent(inout) :: results(:)
    real(dp), intent(in), optional :: position(:)
    logical, intent(in), optional :: selected(:)
    logical, allocatable :: chosen(:), pending(:)
    integer :: directions, output_count, o, k, multiplier, count

    call require_prepared(plan,plan % designs)
    directions = directions_of(plan,q,z)
    output_count = size(plan % roots)
    if (size(results) /= output_count) error stop 'operation_execution: one result is returned per output'
    call chosen_outputs(plan,selected,chosen)
    pending = chosen .and. plan % selectors == 0
    if (all(chosen) .and. all(plan % selectors == 0)) then
       call terms_sweep(plan % kind,plan % first,plan % second,plan % argument,plan % field,plan % order, &
            plan % coefficient,plan % component,0,q,z,directions,workspace,position,plan % live)
    else if (any(pending)) then
       call gathered(plan,workspace,pending,count)
       call terms_sweep(plan % kind,plan % first,plan % second,plan % argument,plan % field,plan % order, &
            plan % coefficient,plan % component,0,q,z,directions,workspace,position,workspace % schedule(:count))
    end if
    do o = 1, output_count
       if (pending(o)) results(o) = derivative_terms(workspace % vertex_coefficients(:,plan % roots(o)))
    end do
    pending = chosen .and. plan % selectors > 0
    do o = 1, output_count
       if (.not. pending(o)) cycle
       multiplier = plan % selectors(o)
       call gathered(plan,workspace,pending .and. plan % selectors == multiplier,count)
       call terms_sweep(plan % kind,plan % first,plan % second,plan % argument,plan % field,plan % order, &
            plan % coefficient,plan % component,multiplier,q,z,directions+1,workspace,position, &
            workspace % schedule(:count))
       do k = o, output_count
          if (.not. pending(k) .or. plan % selectors(k) /= multiplier) cycle
          results(k) = partial(derivative_terms(workspace % vertex_coefficients(:,plan % roots(k))),directions+1)
          pending(k) = .false.
       end do
    end do
  end subroutine

  pure subroutine chosen_outputs(plan, selected, chosen)
    type(execution_plan), intent(in) :: plan
    logical, intent(in), optional :: selected(:)
    logical, allocatable, intent(out) :: chosen(:)
    allocate(chosen(size(plan % roots)), source=.true.)
    if (.not. present(selected)) return
    if (size(selected) /= size(chosen)) error stop 'operation_execution: one selection is required per output'
    chosen = selected
  end subroutine

  ! The union of the ancestries of the chosen outputs, into the
  ! workspace's schedule in an evaluation order; each ancestry and each
  ! vertex is gathered once, by selection index, without a pass over the plan.
  pure subroutine gathered(plan, workspace, chosen, count)
    type(execution_plan), intent(in) :: plan
    class(execution_workspace), intent(inout) :: workspace
    logical, intent(in) :: chosen(:)
    integer, intent(out) :: count
    integer :: n, o, k, t, i

    n = size(plan % kind)
    if (allocated(workspace % vertex_selection)) then
       if (size(workspace % vertex_selection) < n .or. size(workspace % ancestry_selection) < size(plan % start) .or. &
            workspace % selection_index == huge(0)) &
            deallocate(workspace % vertex_selection,workspace % ancestry_selection,workspace % schedule)
    end if
    if (.not. allocated(workspace % vertex_selection)) then
       allocate(workspace % vertex_selection(n),workspace % schedule(n),workspace % ancestry_selection(size(plan % start)), &
            source=0)
       workspace % selection_index = 0
    end if
    workspace % selection_index = workspace % selection_index + 1
    count = 0
    associate(selection_index => workspace % selection_index, selected_vertices => workspace % vertex_selection, &
         selected_ancestries => workspace % ancestry_selection)
    do o = 1, size(chosen)
       if (.not. chosen(o)) cycle
       k = plan % ancestry_of(o)
       if (selected_ancestries(k) == selection_index) cycle
       selected_ancestries(k) = selection_index
       do t = plan % start(k), plan % start(k+1) - 1
          i = plan % ancestry(t)
          if (selected_vertices(i) == selection_index) cycle
          selected_vertices(i) = selection_index
          count = count + 1
          workspace % schedule(count) = i
       end do
    end do
    end associate
  end subroutine

  ! The value at root, and with a varied multiplier its partial in it,
  ! from one forward sweep over schedule in its order, or every vertex.
  subroutine backend_vertices(this, plan, q, z, workspace, schedule, position)
    class(execution_backend), intent(in) :: this
    type(execution_plan), intent(in) :: plan
    real(dp), intent(in) :: q(0:), z(:)
    class(execution_workspace), intent(inout) :: workspace
    integer, intent(in) :: schedule(:)
    real(dp), intent(in), optional :: position(:)
    call evaluate_vertices(plan, q, z, workspace, schedule, position)
  end subroutine

  ! A native kernel writes the same workspace as the reference sweep.
  ! The caller certifies its plan, selected outputs and ordered schedule.
  ! Failed compilation or an expired native handle leaves CPU fallback
  ! to the backend. No numerical value survives a changed input epoch.
  subroutine compiled_values(plan, q, z, workspace, values, kernel, code, succeeded, position, selected, freeze)
    type(execution_plan), intent(in) :: plan
    real(dp), intent(in) :: q(0:), z(:)
    class(execution_workspace), intent(inout) :: workspace
    real(dp), intent(inout) :: values(:)
    procedure(native_interface) :: kernel
    integer(int64), intent(in) :: code
    logical, intent(out) :: succeeded
    real(dp), intent(in), optional :: position(:)
    logical, intent(in), optional :: selected(:), freeze
    logical, allocatable :: chosen(:)
    logical :: frozen
    integer :: i
    call require_prepared(plan, size(z))
    if (size(q) < plan % components .or. size(values) /= plan % num_outputs()) &
         error stop 'operation_execution: native input or output dimensions differ from the plan'
    do i = 1, plan % num_vertices()
       if (plan % kind(i) /= EXEC_VERTEX_LEAF .or. plan % argument(i) /= EXEC_ARGUMENT_COORDINATE) cycle
       if (.not. present(position)) then
          succeeded = .false.; return
       end if
       if (plan % field(i) > size(position)) then
          succeeded = .false.; return
       end if
    end do
    call chosen_outputs(plan, selected, chosen)
    call workspace % reserve(plan % num_vertices())
    if (present(position)) then
       call kernel(code, q, z, position, workspace % vertex_values, values, succeeded)
    else
       call kernel(code, q, z, [0.0_dp], workspace % vertex_values, values, succeeded)
    end if
    if (.not. succeeded) return
    workspace % frozen_plan = token()
    frozen = .true.
    if (present(freeze)) frozen = freeze
    if (.not. frozen) return
    workspace % frozen_plan = plan % identity
    workspace % frozen_q = q; workspace % frozen_z = z
    workspace % frozen_positioned = present(position)
    if (present(position)) workspace % frozen_position = position
    workspace % frozen_output = chosen
    workspace % dual_selector = 0; workspace % dual_ancestry = 0
  end subroutine

  ! Execute an explicitly demanded, dependency-ordered subset. This
  ! also serves lowered derivative plans whose partials are not roots.
  pure subroutine evaluate_vertices(plan, q, z, workspace, schedule, position)
    type(execution_plan), intent(in) :: plan
    real(dp), intent(in) :: q(0:), z(:)
    class(execution_workspace), intent(inout) :: workspace
    integer, intent(in) :: schedule(:)
    real(dp), intent(in), optional :: position(:)
    call require_prepared(plan, size(z))
    workspace % frozen_plan = token()
    call forward_sweep(plan % kind, plan % first, plan % second, plan % argument, plan % field, plan % order, &
         plan % coefficient, plan % component, 0, q, z, workspace, position, schedule)
  end subroutine

  pure subroutine cpu_values(kind, first, second, argument, field, order, coefficient, component, varied, root, q, &
         & z, workspace, value, position, schedule)

    integer, intent(in) :: kind(:), first(:), second(:), argument(:), field(:), order(:), component(:), varied, root
    real(dp), intent(in) :: coefficient(:)
    class(execution_workspace), intent(inout) :: workspace
    real(dp)             , intent(in)           :: q(0:)
    real(dp)             , intent(in)           :: z(:)
    real(dp)             , intent(in), optional :: position(:)
    real(dp), intent(out) :: value
    integer              , intent(in), optional :: schedule(:)

    type(token) :: undeclared

    call forward_sweep(kind, first, second, argument, field, order, coefficient, component, varied, q, z, &
         & workspace, position, schedule)
    ! the forward storage is no longer that of the outputs last evaluated
    workspace % frozen_plan = undeclared
    value = workspace % vertex_values(root)
    if (varied > 0) value = workspace % multiplier_partials(root)
  end subroutine cpu_values

  ! The value of every vertex of schedule, or of every vertex, and with
  ! a varied multiplier its partial in that multiplier: a multiplier
  ! reads zero, the varied one with partial one.
  pure subroutine forward_sweep(kind, first, second, argument, field, order, coefficient, component, varied, q, &
         & z, workspace, position, schedule, dq, dz)

    integer, intent(in) :: kind(:), first(:), second(:), argument(:), field(:), order(:), component(:), varied
    real(dp), intent(in) :: coefficient(:)
    class(execution_workspace), intent(inout) :: workspace
    real(dp)             , intent(in)           :: q(0:)
    real(dp)             , intent(in)           :: z(:)
    real(dp)             , intent(in), optional :: position(:)
    integer              , intent(in), optional :: schedule(:)
    real(dp)             , intent(in), optional :: dq(0:), dz(:)

    integer  :: i, at, f, s, n, t, count
    real(dp) :: d, table(0:1)
    logical  :: differentiated

    ! the derivative formed: in the varied multiplier, or along the
    ! direction (dq, dz) of the state and the design
    differentiated = varied > 0 .or. present(dq)

    call workspace % reserve(size(kind))
    associate(vertex_value => workspace % vertex_values, multiplier_partial => workspace % multiplier_partials)
    count = size(kind)
    if (present(schedule)) count = size(schedule)
    if (differentiated .and. present(schedule)) then
       multiplier_partial(schedule) = 0.0_dp
    else if (differentiated) then
       multiplier_partial(:size(kind)) = 0.0_dp
    end if

    do t = 1, count
       i = t
       if (present(schedule)) i = schedule(t)
       f = first(i)
       s = second(i)
       select case (kind(i))
       case (EXEC_VERTEX_LEAF)
          if (argument(i) == EXEC_ARGUMENT_DESIGN) then
             vertex_value(i) = z(field(i))
             if (present(dz)) multiplier_partial(i) = dz(field(i))
          else if (argument(i) == EXEC_ARGUMENT_COORDINATE) then
             if (.not. present(position)) then
                error stop 'operation_expression: the expression reads a coordinate, but no position was given'
             end if
             if (field(i) > size(position)) then
                error stop 'operation_expression: the expression reads a coordinate the position does not have'
             end if
             vertex_value(i) = position(field(i))
          else if (argument(i) == EXEC_ARGUMENT_MULTIPLIER) then
             vertex_value(i) = 0.0_dp
             if (field(i) == varied) multiplier_partial(i) = 1.0_dp
          else
             at = component(i)
             if (at > ubound(q, 1)) then
                error stop 'operation_expression: the state does not store the component read, &
                     &beyond the end of the stored tuple'
             end if
             vertex_value(i) = q(at)
             if (present(dq)) multiplier_partial(i) = dq(at)
          end if
       case (EXEC_VERTEX_CONSTANT)
          vertex_value(i) = coefficient(i)
       case (EXEC_VERTEX_SUM)
          vertex_value(i) = vertex_value(f) + vertex_value(s)
          if (differentiated) multiplier_partial(i) = multiplier_partial(f) + multiplier_partial(s)
       case (EXEC_VERTEX_DIFFERENCE)
          vertex_value(i) = vertex_value(f) - vertex_value(s)
          if (differentiated) multiplier_partial(i) = multiplier_partial(f) - multiplier_partial(s)
       case (EXEC_VERTEX_PRODUCT)
          vertex_value(i) = vertex_value(f) * vertex_value(s)
          if (differentiated) multiplier_partial(i) = multiplier_partial(f) * vertex_value(s) &
               + vertex_value(f) * multiplier_partial(s)
       case (EXEC_VERTEX_QUOTIENT)
          vertex_value(i) = vertex_value(f) / vertex_value(s)
          if (differentiated) multiplier_partial(i) = (multiplier_partial(f) - vertex_value(i) * multiplier_partial(s)) &
               / vertex_value(s)
       case (EXEC_VERTEX_INTEGER_POWER)
          n = nint(coefficient(i))
          vertex_value(i) = vertex_value(f) ** n
          if (differentiated) d = 0.0_dp
          if (differentiated .and. n /= 0) d = n * vertex_value(f) ** (n - 1)
          if (differentiated) multiplier_partial(i) = d * multiplier_partial(f)
       case (EXEC_VERTEX_REAL_POWER)
          vertex_value(i) = vertex_value(f) ** coefficient(i)
          if (differentiated) multiplier_partial(i) = coefficient(i) * vertex_value(f) ** (coefficient(i) - 1.0_dp) &
               * multiplier_partial(f)
       case (EXEC_VERTEX_FUNCTION)
          select case (order(i))
          case (EXEC_SINE, EXEC_COSINE, EXEC_EXPONENTIAL, EXEC_LOGARITHM, EXEC_SQUARE_ROOT, EXEC_POSITIVE_PART)
             if (differentiated) then
                table = derivative_table(order(i), vertex_value(f), 1)
                multiplier_partial(i) = table(1) * multiplier_partial(f)
             else
                table(0:0) = derivative_table(order(i), vertex_value(f), 0)
             end if
             vertex_value(i) = table(0)
          case (EXEC_UNIT_STEP)
             if (differentiated) then
                if (multiplier_partial(f) /= 0.0_dp) error stop 'operation_expression: a step is differentiated &
                  &along a direction its argument reads, where its derivative is a measure'
             end if
             vertex_value(i) = merge(1.0_dp, 0.0_dp, vertex_value(f) >= 0.0_dp)
             if (differentiated) multiplier_partial(i) = 0.0_dp
          case default
             error stop 'operation_expression: this vertex names a function that is not one of &
                  &those defined'
          end select
       case (EXEC_VERTEX_DERIVATIVE)
          error stop 'operation_expression: a law with a derivative operator is evaluated only in its &
               &jet form; jet_form replaces the operator by the jet components it denotes'
       case default
          error stop 'operation_expression: this vertex names a kind that is not one of those &
               &defined'
       end select
    end do

    end associate
  end subroutine forward_sweep

  !===================================================================!
  ! The partials of the value at root in q and z, and their derivatives
  ! along the direction (dq, dz): one forward sweep forming every
  ! value's derivative along the direction, then the reverse sweep for
  ! the weights and their derivatives (forward over reverse). A rule
  ! with a varied multiplier forms its derivative in that multiplier instead, and is
  ! not evaluated here.
  !
  !      state_gradient(c)   d(root)/dq(c)
  !      state_tangent(c)    d/de d(root)/dq(c)  at (q + e dq, z + e dz)
  !      design_gradient(i), design_tangent(i)   the same in z(i)
  !===================================================================!

  pure subroutine cpu_tangent_gradient(kind, first, second, argument, field, order, coefficient, component, root, &
         & q, dq, z, dz, workspace, state_gradient, design_gradient, state_tangent, design_tangent, position, schedule)

    integer, intent(in) :: kind(:), first(:), second(:), argument(:), field(:), order(:), component(:), root
    real(dp), intent(in) :: coefficient(:)
    real(dp), intent(in) :: q(0:), dq(0:), z(:), dz(:)
    class(execution_workspace), intent(inout) :: workspace
    real(dp), intent(out) :: state_gradient(0:), design_gradient(:), state_tangent(0:), design_tangent(:)
    real(dp), intent(in), optional :: position(:)
    integer , intent(in), optional :: schedule(:)

    type(token) :: undeclared

    call forward_sweep(kind, first, second, argument, field, order, coefficient, component, 0, q, z, workspace, &
         & position, schedule, dq, dz)
    workspace % frozen_plan = undeclared
    state_gradient  = 0.0_dp
    design_gradient = 0.0_dp
    call reverse_sweep(kind, first, second, argument, field, order, coefficient, component, 0, root, workspace, &
         & state_gradient, design_gradient, schedule=schedule)
    state_tangent  = 0.0_dp
    design_tangent = 0.0_dp
    call reverse_sweep(kind, first, second, argument, field, order, coefficient, component, 1, root, workspace, &
         & state_tangent, design_tangent, schedule=schedule)

  end subroutine cpu_tangent_gradient

  !===================================================================!
  ! cpu_tangent_gradient on a prepared plan, over the ancestry of its
  ! first output as gradient_cpu
  !===================================================================!

  pure subroutine plan_tangent_gradient(plan, q, dq, z, dz, workspace, state_gradient, design_gradient, &
         & state_tangent, design_tangent, position)

    type(execution_plan), intent(in) :: plan
    real(dp), intent(in) :: q(0:), dq(0:), z(:), dz(:)
    class(execution_workspace), intent(inout) :: workspace
    real(dp), intent(out) :: state_gradient(0:), design_gradient(:), state_tangent(0:), design_tangent(:)
    real(dp), intent(in), optional :: position(:)

    call require_prepared(plan, size(z))
    associate(k => plan % ancestry_of(1))
    associate(path => plan % ancestry(plan % start(k):plan % start(k+1)-1))
    if (size(plan % roots) == 1) then
       call cpu_tangent_gradient(plan % kind, plan % first, plan % second, plan % argument, plan % field, &
            & plan % order, plan % coefficient, plan % component, plan % roots(1), q, dq, z, dz, workspace, &
            & state_gradient, design_gradient, state_tangent, design_tangent, position)
    else
       call cpu_tangent_gradient(plan % kind, plan % first, plan % second, plan % argument, plan % field, &
            & plan % order, plan % coefficient, plan % component, plan % roots(1), q, dq, z, dz, workspace, &
            & state_gradient, design_gradient, state_tangent, design_tangent, position, path)
    end if
    end associate
    end associate

  end subroutine plan_tangent_gradient


  ! The value at root and its partials in q, z and the position, from
  ! one forward and one reverse sweep; every entry is written.
  pure subroutine cpu_gradient(kind, first, second, argument, field, order, coefficient, component, varied, root, q, &
         & z, workspace, value, state_gradient, position, design_gradient, position_gradient, schedule)

    integer, intent(in) :: kind(:), first(:), second(:), argument(:), field(:), order(:), component(:), varied, root
    real(dp), intent(in) :: coefficient(:)
    class(execution_workspace), intent(inout) :: workspace
    real(dp)         , intent(in)            :: q(0:)
    real(dp)         , intent(in)            :: z(:)
    real(dp)         , intent(out)           :: value
    real(dp)         , intent(out)           :: state_gradient(0:)
    real(dp)         , intent(in), optional  :: position(:)
    real(dp)         , intent(out), optional :: design_gradient(:), position_gradient(:)
    integer          , intent(in), optional  :: schedule(:)

    call cpu_values(kind, first, second, argument, field, order, coefficient, component, varied, root, q, z, &
         & workspace, value, position, schedule)
    state_gradient = 0.0_dp
    if (present(design_gradient)) design_gradient = 0.0_dp
    if (present(position_gradient)) position_gradient = 0.0_dp
    call reverse_sweep(kind, first, second, argument, field, order, coefficient, component, varied, root, &
         & workspace, state_gradient, design_gradient, position_gradient, schedule)
  end subroutine cpu_gradient

  !===================================================================!
  ! The reverse weights from root, over schedule in reverse or over
  ! every vertex, accumulated into the partials at the leaves:
  !
  !      weight(i)        = d(root)/d(vertex i)
  !      mixed_weight(i)  = d(weight(i))/d(lambda_k), k the varied one
  !      state leaf c     state_gradient(c) += mixed_weight for a
  !                       multiplier partial, weight otherwise
  !
  ! The forward values, and with a varied multiplier their partials, are
  ! those of the workspace. Each vertex is visited after every vertex
  ! that reads it, so a shared operand receives every contribution.
  !===================================================================!

  pure subroutine reverse_sweep(kind, first, second, argument, field, order, coefficient, component, varied, root, &
         & workspace, state_gradient, design_gradient, position_gradient, schedule)

    integer, intent(in) :: kind(:), first(:), second(:), argument(:), field(:), order(:), component(:), varied, root
    real(dp), intent(in) :: coefficient(:)
    class(execution_workspace), intent(inout) :: workspace
    real(dp)         , intent(inout)           :: state_gradient(0:)
    real(dp)         , intent(inout), optional :: design_gradient(:), position_gradient(:)
    integer          , intent(in), optional    :: schedule(:)

    integer               :: i, f, s, at, n, t, count
    real(dp)              :: d, dd, c, dc, contribution, table(0:2)

    call workspace % reserve(size(kind),reverse=.true.)
    associate(vertex_value => workspace % vertex_values, multiplier_partial => workspace % multiplier_partials, &
         weight => workspace % reverse_weights, mixed_weight => workspace % mixed_reverse_weights)
    count = size(kind)
    if (present(schedule)) then
       count = size(schedule)
       weight(schedule) = 0.0_dp
       mixed_weight(schedule) = 0.0_dp
    else
       weight(:size(kind)) = 0.0_dp
       mixed_weight(:size(kind)) = 0.0_dp
    end if
    weight(root) = 1.0_dp

    do t = count, 1, -1
       i = t
       if (present(schedule)) i = schedule(t)
       if (weight(i) == 0.0_dp .and. mixed_weight(i) == 0.0_dp) cycle
       f = first(i)
       s = second(i)
       select case (kind(i))
       case (EXEC_VERTEX_LEAF)
          contribution = weight(i)
          if (varied > 0) contribution = mixed_weight(i)
          if (argument(i) == EXEC_ARGUMENT_STATE) then
             at = component(i)
             state_gradient(at) = state_gradient(at) + contribution
          else if (argument(i) == EXEC_ARGUMENT_DESIGN .and. present(design_gradient)) then
             ! the partial in the design, by the same reverse pass
             design_gradient(field(i)) = design_gradient(field(i)) + contribution
          else if (argument(i) == EXEC_ARGUMENT_COORDINATE .and. present(position_gradient)) then
             ! the partial in the coordinates, by the same reverse pass
             position_gradient(field(i)) = position_gradient(field(i)) + contribution
          end if
       case (EXEC_VERTEX_CONSTANT)
          continue
       case (EXEC_VERTEX_SUM)
          weight(f) = weight(f) + weight(i)
          weight(s) = weight(s) + weight(i)
          if (varied > 0) mixed_weight(f) = mixed_weight(f) + mixed_weight(i)
          if (varied > 0) mixed_weight(s) = mixed_weight(s) + mixed_weight(i)
       case (EXEC_VERTEX_DIFFERENCE)
          weight(f) = weight(f) + weight(i)
          weight(s) = weight(s) - weight(i)
          if (varied > 0) mixed_weight(f) = mixed_weight(f) + mixed_weight(i)
          if (varied > 0) mixed_weight(s) = mixed_weight(s) - mixed_weight(i)
       case (EXEC_VERTEX_PRODUCT)
          weight(f) = weight(f) + weight(i) * vertex_value(s)
          if (varied > 0) mixed_weight(f) = mixed_weight(f) + mixed_weight(i) * vertex_value(s) &
               + weight(i) * multiplier_partial(s)
          weight(s) = weight(s) + weight(i) * vertex_value(f)
          if (varied > 0) mixed_weight(s) = mixed_weight(s) + mixed_weight(i) * vertex_value(f) &
               + weight(i) * multiplier_partial(f)
       case (EXEC_VERTEX_QUOTIENT)
          ! d(root)/d(first) = weight / second,
          ! d(root)/d(second) = -weight value / second
          c = 1.0_dp / vertex_value(s)
          if (varied > 0) dc = -multiplier_partial(s) * c * c
          weight(f) = weight(f) + weight(i) * c
          if (varied > 0) mixed_weight(f) = mixed_weight(f) + mixed_weight(i) * c + weight(i) * dc
          weight(s) = weight(s) - weight(i) * vertex_value(i) * c
          if (varied > 0) mixed_weight(s) = mixed_weight(s) - (mixed_weight(i) * vertex_value(i) * c &
               + weight(i) * multiplier_partial(i) * c + weight(i) * vertex_value(i) * dc)
       case (EXEC_VERTEX_INTEGER_POWER)
          n = nint(coefficient(i))
          d = 0.0_dp
          if (varied > 0) dd = 0.0_dp
          if (n /= 0) d = n * vertex_value(f) ** (n - 1)
          if (varied > 0 .and. n /= 0 .and. n /= 1) dd = n * (n - 1) * vertex_value(f) ** (n - 2) * multiplier_partial(f)
          weight(f) = weight(f) + weight(i) * d
          if (varied > 0) mixed_weight(f) = mixed_weight(f) + mixed_weight(i) * d + weight(i) * dd
       case (EXEC_VERTEX_REAL_POWER)
          d = coefficient(i) * vertex_value(f) ** (coefficient(i) - 1.0_dp)
          if (varied > 0) dd = coefficient(i) * (coefficient(i) - 1.0_dp) * vertex_value(f) ** (coefficient(i) - 2.0_dp) &
               * multiplier_partial(f)
          weight(f) = weight(f) + weight(i) * d
          if (varied > 0) mixed_weight(f) = mixed_weight(f) + mixed_weight(i) * d + weight(i) * dd
       case (EXEC_VERTEX_FUNCTION)
          ! the first two derivatives of the function, from the table;
          ! the step, of the coordinates alone, has none
          d = 0.0_dp
          if (varied > 0) dd = 0.0_dp
          if (order(i) /= EXEC_UNIT_STEP) then
             if (varied > 0) then
                table = derivative_table(order(i), vertex_value(f), 2)
             else
                table(0:1) = derivative_table(order(i), vertex_value(f), 1)
             end if
             d = table(1)
             if (varied > 0) dd = table(2) * multiplier_partial(f)
          end if
          weight(f) = weight(f) + weight(i) * d
          if (varied > 0) mixed_weight(f) = mixed_weight(f) + mixed_weight(i) * d + weight(i) * dd
       end select
    end do

    end associate
  end subroutine reverse_sweep

  pure subroutine cpu_terms(kind, first, second, argument, field, order, coefficient, component, varied, root, q, &
         & z, directions, workspace, result, position, schedule, time_jet)

    integer, intent(in) :: kind(:), first(:), second(:), argument(:), field(:), order(:), component(:), varied, root
    real(dp), intent(in) :: coefficient(:)
    class(execution_workspace), intent(inout) :: workspace
    type(derivative_terms), intent(in)           :: q(0:)
    type(derivative_terms), intent(in)           :: z(:)
    integer               , intent(in)           :: directions
    real(dp)              , intent(in), optional :: position(:)
    type(derivative_terms), intent(out) :: result
    integer               , intent(in), optional :: schedule(:)
    type(derivative_terms), intent(in), optional :: time_jet

    call terms_sweep(kind, first, second, argument, field, order, coefficient, component, varied, q, z, directions, &
         & workspace, position, schedule, time_jet)
    result = derivative_terms(workspace % vertex_coefficients(:, root))
  end subroutine cpu_terms

  !===================================================================!
  ! The derivative coefficients over the directions at the vertices of
  ! schedule in its order, or at every vertex, each rule of
  ! util_derivative_terms applied to its operands' coefficients; a
  ! varied multiplier is the last direction.
  !
  !      coefficients(b, i)   vertex i on the subset b of the
  !                           directions, a set of bits; b = 0 the value
  !===================================================================!

  pure subroutine terms_sweep(kind, first, second, argument, field, order, coefficient, component, varied, q, &
         & z, directions, workspace, position, schedule, time_jet)

    integer, intent(in) :: kind(:), first(:), second(:), argument(:), field(:), order(:), component(:), varied
    real(dp), intent(in) :: coefficient(:)
    class(execution_workspace), intent(inout) :: workspace
    type(derivative_terms), intent(in)           :: q(0:)
    type(derivative_terms), intent(in)           :: z(:)
    integer               , intent(in)           :: directions
    real(dp)              , intent(in), optional :: position(:)
    integer               , intent(in), optional :: schedule(:)
    ! the time of the point as a jet over the directions, where the
    ! point moves with the instants; absent, the time is a constant
    type(derivative_terms), intent(in), optional :: time_jet

    integer               :: i, at, f, s, t, count

    call workspace % reserve(size(kind),directions=directions)
    associate(coefficients => workspace % vertex_coefficients)
    count = size(kind)
    if (present(schedule)) count = size(schedule)

    do t = 1, count
       i = t
       if (present(schedule)) i = schedule(t)
       f = first(i)
       s = second(i)
       select case (kind(i))
       case (EXEC_VERTEX_LEAF)
          select case (argument(i))
          case (EXEC_ARGUMENT_DESIGN)
             call extended_terms(z(field(i)), coefficients(:, i))
          case (EXEC_ARGUMENT_COORDINATE)
             ! a coordinate is read from the position of the point,
             ! which an evaluation without a position does not have
             if (.not. present(position)) then
                error stop 'operation_expression: the expression reads a coordinate, but no position was given'
             end if
             if (field(i) > size(position)) then
                error stop 'operation_expression: the expression reads a coordinate the position does not have'
             end if
             if (present(time_jet) .and. field(i) == 1) then
                call extended_terms(time_jet, coefficients(:, i))
             else
                coefficients(:, i) = 0.0_dp
                coefficients(0, i) = position(field(i))
             end if
          case (EXEC_ARGUMENT_MULTIPLIER)
             coefficients(:, i) = 0.0_dp
             if (field(i) == varied) coefficients(2**(directions - 1), i) = 1.0_dp
          case default
             ! the tuple lists every field's components together, the
             ! components along time first, then along space
             at = component(i)
             if (at > ubound(q, 1)) then
                error stop 'operation_expression: the state does not store the component read, &
                     &beyond the end of the stored tuple'
             end if
             call extended_terms(q(at), coefficients(:, i))
          end select
       case (EXEC_VERTEX_CONSTANT)
          coefficients(:, i) = 0.0_dp
          coefficients(0, i) = coefficient(i)
       case (EXEC_VERTEX_SUM)
          coefficients(:, i) = coefficients(:, f) + coefficients(:, s)
       case (EXEC_VERTEX_DIFFERENCE)
          coefficients(:, i) = coefficients(:, f) - coefficients(:, s)
       case (EXEC_VERTEX_PRODUCT)
          call product_terms(coefficients(:, f), coefficients(:, s), coefficients(:, i))
       case (EXEC_VERTEX_QUOTIENT)
          call quotient_terms(coefficients(:, f), coefficients(:, s), coefficients(:, i))
       case (EXEC_VERTEX_INTEGER_POWER)
          call integer_power_terms(coefficients(:, f), nint(coefficient(i)), coefficients(:, i))
       case (EXEC_VERTEX_REAL_POWER)
          call function_terms(coefficients(:, f), 0, coefficients(:, i), exponent=coefficient(i))
       case (EXEC_VERTEX_FUNCTION)
          select case (order(i))
          case (EXEC_SINE, EXEC_COSINE, EXEC_EXPONENTIAL, EXEC_LOGARITHM, EXEC_SQUARE_ROOT, EXEC_POSITIVE_PART)
             call function_terms(coefficients(:, f), order(i), coefficients(:, i))
          case (EXEC_UNIT_STEP)
             if (any(coefficients(1:, f) /= 0.0_dp)) error stop 'operation_expression: a step is differentiated &
                  &along a direction its argument reads, where its derivative is a measure'
             coefficients(:, i) = 0.0_dp
             coefficients(0, i) = merge(1.0_dp, 0.0_dp, coefficients(0, f) >= 0.0_dp)
          case default
             error stop 'operation_expression: this vertex names a function that is not one of &
                  &those defined'
          end select
       case (EXEC_VERTEX_DERIVATIVE)
          error stop 'operation_expression: a law with a derivative operator is evaluated only in its &
               &jet form; jet_form replaces the operator by the jet components it denotes'
       case default
          error stop 'operation_expression: this vertex names a kind that is not one of those &
               &defined'
       end select
    end do

    end associate
  end subroutine terms_sweep
end module operation_execution
