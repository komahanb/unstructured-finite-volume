!=====================================================================!
! The execution Lagrangian: the serial execution of the selected graph
! Gamma of a prepared plan, stated as laws over execution events
! k = 1..K, each law paired with a dual unknown in local densities that
! operation_expression forms, evaluates and differentiates.
!
! Gamma. For the selected outputs of a plan (operation_execution), an
! item i is
!
!      (v, kappa)   the forward value of plan vertex v in the pass of
!                   context kappa: kappa = 0 the value pass, kappa > 0
!                   the pass varying multiplier lambda_kappa, which
!                   stores v's value and its partial in lambda_kappa.
!                   Contexts never merge, even where values coincide.
!      token o      the completed write of output o into reserved output
!                   storage, for an output declared emitted; it stores
!                   nothing in the derived store (fixed output bytes
!                   belong in the reserved memory M_r)
!
! with an edge p -> i for each distinct operand p of i, and the demanded
! items: each selected output's root, or its token when emitted. A
! vertex outside every selected ancestry has no item, so a masked law
! is never computed. Leaves and constants are read instructions from
! the immutable inputs (q, z, position), whose storage is counted in
! M_r. Nothing is pruned for a numerical value.
!
! Laws. With c(i,k) computed at event k, h(i,k) resident before k
! (k = 1..K+1) and d(i,k) discarded after k,
!
!      transition  h(i,k+1) - h(i,k) - c(i,k) + d(i,k)          = 0
!      dependency  c(i,k) - h(p,k)                             <= 0  edge p -> i
!      exclusion   c(i,k) + h(i,k) - 1                         <= 0  no duplicate
!      discard     d(i,k) - h(i,k)                             <= 0
!      serial      sum_i c(i,k) - 1                            <= 0
!      memory      M_r + sum_i m_i h(i,k) + (m_i+s_i) c(i,k) - M  <= 0
!      initial     h(i,1)                                       = 0  empty store
!      capacity    M_r - M                                    <= 0  before any event
!      final       h(i,K+1) - 1                                 = 0  demanded i
!      lower/upper -c, -h, -d <= 0 and c - 1, h - 1, d - 1 <= 0
!
! A value computed at k is resident from k+1 and is discarded after k+1
! at the earliest; the destination m_i and scratch s_i of a compute
! count during its event beside its resident operands. The operand use
! u(p,i,k) is eliminated exactly by u = c(i,k). The objective
!
!      G = C_prep + sum_{i,k} w_i c(i,k)
!
! charges each compute its instruction cost and the read cost of its
! operand slots; retention is free. One model is one invocation: the
! store starts empty and no value survives a change of inputs.
!
! The Lagrangian L = G + dual . g(primal), primal = (c, h, d), is the
! sum of local densities (EXEC_DENSITY_*), each one expression
! formed and prepared once and applied to every item, edge and event.
! The duals are ordinary unknown leaves of the densities: a formal
! multiplier() reads zero in the evaluator and would lose them. The
! partial of a density in a dual unknown is its law, in a primal one its
! share of the stationarity. Counts and indices of the time expansion
! are int64; L, its reverse gradient, its Taylor coefficients and the
! KKT residuals of the relaxation are evaluated on dense primal and
! dual arrays, so only for bounded models. The audit of a schedule
! streams items, events, scheduled operand reads and discards, with no
! time expansion, for a plan of any size.
!
! Scope. cpu_schedule is a reference compute-once forward schedule of
! evaluate_outputs: the value pass, then one pass per varied multiplier,
! each over the union of its outputs' ancestries in depth-first order,
! each output written after its pass. Its order follows the backend's
! cached ancestries but is not asserted identical to them; with every
! value retained, G and the peak are independent of that order.
! EXEC_RETAIN_ALL keeps every forward value, as the reverse sweep of
! gradient_of_output requires, and every context's copy, a conservative
! model of a workspace that recycles slots; EXEC_RETAIN_RESIDUAL models
! a residual-only caller that discards a value after its last read. The
! reverse and derivative-term sweeps are not modelled; nothing here
! claims an optimal derivative schedule. A feasible integral schedule of
! least G is a global optimum of the binary program; a KKT point is a
! stationary point of its relaxation, generally fractional and of lower
! or equal G.
!
! Costs have declared units (execution_costs): G in cost_unit, memory
! in memory_unit. Memory counts logical values and caller-reserved
! storage. Unused CPU workspace planes, allocation capacity and other
! process storage are not inferred from a plan; this peak is not RSS.
!=====================================================================!
module operation_execution_lagrangian
  use iso_fortran_env, only : int64
  use util_precision, only : dp
  use operation_execution, only : execution_plan, execution_vertex, execution_workspace, cpu_backend
  use operation_execution, only : EXEC_VERTEX_LEAF, EXEC_VERTEX_CONSTANT, EXEC_VERTEX_SUM, EXEC_VERTEX_QUOTIENT
  use operation_execution, only : EXEC_VERTEX_DERIVATIVE, EXEC_ARGUMENT_MULTIPLIER
  use operation_expression, only : expression, unknown, design, operator(+), operator(-), operator(*)
  use util_derivative_terms, only : derivative_terms, coefficient
  implicit none
  private
  public :: execution_costs, execution_lagrangian, execution_schedule, execution_audit, cpu_schedule

  ! the primal variables
  integer, parameter, public :: EXEC_COMPUTE = 1, EXEC_RESIDENT = 2, EXEC_DISCARD = 3
  ! the laws; a selection violation (an instruction outside Gamma) is the audit's alone
  integer, parameter, public :: EXEC_LAW_TRANSITION = 1, EXEC_LAW_DEPENDENCY = 2, EXEC_LAW_EXCLUSION = 3, &
       EXEC_LAW_DISCARD = 4, EXEC_LAW_SERIAL = 5, EXEC_LAW_MEMORY = 6, EXEC_LAW_INITIAL = 7, EXEC_LAW_FINAL = 8, &
       EXEC_LAW_LOWER = 9, EXEC_LAW_UPPER = 10, EXEC_LAW_SELECTION = 11, EXEC_LAW_HORIZON = 12, EXEC_NUM_LAWS = 12
  ! the local densities
  integer, parameter, public :: EXEC_DENSITY_ITEM = 1, EXEC_DENSITY_OPERAND = 2, EXEC_DENSITY_EVENT = 3, &
       EXEC_DENSITY_BOUNDARY = 4, EXEC_DENSITY_FINAL = 5, EXEC_DENSITY_CAPACITY = 6
  ! the retention of cpu_schedule
  integer, parameter, public :: EXEC_RETAIN_ALL = 1, EXEC_RETAIN_RESIDUAL = 2

  ! Hardware costs in declared units: cost_unit for G, memory_unit for M.
  ! The defaults count instructions and stored values; they are not
  ! measurements.
  type :: execution_costs
     character(len=32) :: cost_unit = 'instruction', memory_unit = 'value'
     ! per compute, by instruction kind (EXEC_VERTEX_*), times
     ! varied_factor in a varied-multiplier pass
     real(dp) :: instruction(EXEC_VERTEX_DERIVATIVE) = 1.0_dp
     real(dp) :: varied_factor = 1.0_dp
     ! per operand slot read (a leaf reads its input) and per output token
     real(dp) :: operand_read = 0.0_dp, output_write = 0.0_dp
     real(dp) :: preparation = 0.0_dp
     ! one stored real (a varied pass stores two per item), the transient
     ! scratch of one compute by kind, the bound M, and M_r: the immutable
     ! inputs and the reserved output storage
     real(dp) :: word = 1.0_dp
     real(dp) :: scratch(EXEC_VERTEX_DERIVATIVE) = 0.0_dp
     ! huge means unspecified; construction derives a finite nonbinding bound.
     real(dp) :: capacity = huge(1.0_dp), reserved = 0.0_dp
  end type

  ! A serial schedule: at each event the items computed, then those
  ! discarded after it. Items outside Gamma are retained for the audit.
  type :: execution_schedule
     private
     integer :: events = 0
     integer, allocatable :: compute_start(:), computed(:), discard_start(:), discarded(:)
   contains
     procedure :: num_events => schedule_events
     procedure :: computed_at
     procedure :: discarded_at
  end type

  ! The streamed audit of a schedule: the violations of each law, the
  ! first one (event 0: before any event; events+1: the final state), G
  ! and the peak of the memory law, M_r included
  type :: execution_audit
     logical :: feasible = .true.
     integer :: violations(EXEC_NUM_LAWS) = 0
     integer :: first_law = 0, first_event = 0, first_item = 0
     integer :: events = 0, computes = 0, recomputes = 0, discards = 0
     real(dp) :: objective = 0.0_dp, peak_memory = 0.0_dp, final_memory = 0.0_dp
     character(len=32) :: cost_unit = '', memory_unit = ''
  end type

  type :: execution_lagrangian
     private
     integer :: items = 0, edges = 0, events = 0, demands = 0, plan_vertices = 0
     ! per item: its plan vertex (zero for a token), its context, its
     ! operands parent(edge_start(i):edge_start(i+1)-1), its rank among
     ! the demanded (zero if not), its cost w, memory m and scratch s;
     ! per edge its child; per rank the demanded item
     integer, allocatable :: vertex(:), context(:), edge_start(:), parent(:), child(:), rank(:), demand(:)
     real(dp), allocatable :: cost(:), memory(:), scratch(:)
     ! the items of plan vertex v, by_vertex(vertex_start(v):vertex_start(v+1)-1);
     ! per output its root item and its token
     integer, allocatable :: vertex_start(:), by_vertex(:), root(:), token_of(:)
     real(dp) :: preparation = 0.0_dp, capacity = huge(1.0_dp), reserved = 0.0_dp
     character(len=32) :: cost_unit = '', memory_unit = ''
     type(expression) :: densities(6)
     type(execution_plan) :: plans(6)
   contains
     procedure :: num_items, num_edges, num_demanded, num_primal, num_dual
     procedure :: num_events => lagrangian_events
     procedure :: instruction, token, edge, item_vertex, item_context, demanded
     procedure :: primal_index, dual_index, density
     procedure :: objective, evaluate, taylor, kkt, primal_point, audit
     procedure, private :: application, applications, inequalities, require_dense, stated
  end type

  interface execution_lagrangian
     module procedure lagrangian_of_plan, lagrangian_of_graph
  end interface

  interface execution_schedule
     module procedure scheduled
  end interface

contains

  ! The execution Lagrangian of a plan's selected outputs
  function lagrangian_of_plan(plan, costs, selected, emitted, events) result(this)
    type(execution_plan), intent(in) :: plan
    type(execution_costs), intent(in) :: costs
    logical, intent(in), optional :: selected(:), emitted(:)
    integer, intent(in), optional :: events
    type(execution_lagrangian) :: this
    integer :: o
    this = lagrangian_of_graph(plan % vertices(), [(plan % output(o), o = 1, plan % num_outputs())], &
         [(plan % varied_multiplier(o), o = 1, plan % num_outputs())], costs, selected, emitted, events)
  end function

  !===================================================================!
  ! The execution Lagrangian of vertices in evaluation order (a plan's,
  ! or a small exported subgraph's) with outputs and their varied
  ! multipliers. Gamma is formed pass by pass in the backend's order: the
  ! value outputs, then each varied multiplier by its first selected
  ! output; within a pass the union of the selected ancestries, depth
  ! first, operands (first, then second) before their reader; the tokens
  ! last. events is K of the time expansion, by default one per item.
  !===================================================================!
  function lagrangian_of_graph(nodes, outputs, selectors, costs, selected, emitted, events) result(this)
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
    type(execution_vertex), intent(in) :: nodes(:)
    integer, intent(in) :: outputs(:), selectors(:)
    type(execution_costs), intent(in) :: costs
    logical, intent(in), optional :: selected(:), emitted(:)
    integer, intent(in), optional :: events
    type(execution_lagrangian) :: this
    logical, allocatable :: chosen(:), written(:), expanded(:)
    integer, allocatable :: contexts(:), mark(:), local(:), stack(:), vertex(:), context(:), start(:), parent(:)
    integer :: n, m, c, o, v, i, top, found, linked

    if (.not. all(ieee_is_finite([costs % word, costs % reserved, costs % scratch])) .or. &
         costs % word < 0.0_dp .or. costs % reserved < 0.0_dp .or. any(costs % scratch < 0.0_dp)) &
         error stop 'operation_execution_lagrangian: storage and scratch are finite nonnegative quantities'
    n = size(nodes); m = size(outputs)
    if (size(selectors) /= m .or. any(outputs < 1) .or. any(outputs > n) .or. any(selectors < 0)) &
         error stop 'operation_execution_lagrangian: each output names a vertex and a varied multiplier, or zero'
    do v = 1, n
       if (nodes(v) % kind < EXEC_VERTEX_LEAF .or. nodes(v) % kind > EXEC_VERTEX_DERIVATIVE .or. &
            nodes(v) % first < 0 .or. nodes(v) % first >= v .or. nodes(v) % second < 0 .or. nodes(v) % second >= v) &
            error stop 'operation_execution_lagrangian: a vertex has an unknown kind or an operand after it'
    end do
    chosen = [(.true., o = 1, m)]
    if (present(selected)) chosen = selected
    written = [(.false., o = 1, m)]
    if (present(emitted)) written = emitted
    if (size(chosen) /= m .or. size(written) /= m) &
         error stop 'operation_execution_lagrangian: one selection and one emission are given per output'
    written = written .and. chosen

    ! the passes: the values, then each varied multiplier by its first output
    contexts = [integer ::]
    if (any(chosen .and. selectors == 0)) contexts = [0]
    do o = 1, m
       if (.not. chosen(o) .or. selectors(o) == 0) cycle
       if (.not. any(contexts == selectors(o))) contexts = [contexts, selectors(o)]
    end do

    allocate(mark(n), local(n), source=0)
    allocate(stack(2*n + 1), expanded(2*n + 1))
    allocate(vertex(max(n, 1)), context(max(n, 1)), start(max(n, 1) + 1), parent(max(2*n, 1)))
    allocate(this % root(m), this % token_of(m), source=0)
    found = 0; linked = 0
    do c = 1, size(contexts)
       do o = 1, m
          if (.not. chosen(o) .or. selectors(o) /= contexts(c)) cycle
          top = 1; stack(1) = outputs(o); expanded(1) = .false.
          do while (top > 0)
             v = stack(top)
             if (expanded(top)) then
                top = top - 1
                call add_item(v, contexts(c))
             else if (mark(v) == c) then
                top = top - 1
             else
                mark(v) = c; expanded(top) = .true.
                if (nodes(v) % second > 0) call push(nodes(v) % second)
                if (nodes(v) % first > 0) call push(nodes(v) % first)
             end if
          end do
          this % root(o) = local(outputs(o))
       end do
    end do
    ! a token reads its root and writes into reserved output storage
    do o = 1, m
       if (.not. written(o)) cycle
       call add_item(0, selectors(o))
       call add_edge(this % root(o))
       this % token_of(o) = found
    end do
    call ensure(start, found + 1)
    start(found + 1) = linked + 1

    this % items = found; this % edges = linked; this % plan_vertices = n
    this % vertex = vertex(:found); this % context = context(:found)
    this % edge_start = start(:found + 1); this % parent = parent(:linked)
    allocate(this % child(linked), this % rank(found), source=0)
    do i = 1, found
       this % child(start(i):start(i + 1) - 1) = i
    end do
    do o = 1, m
       if (.not. chosen(o)) cycle
       i = this % root(o)
       if (written(o)) i = this % token_of(o)
       if (this % rank(i) > 0) cycle
       this % demands = this % demands + 1
       this % rank(i) = this % demands
    end do
    allocate(this % demand(this % demands))
    do i = 1, found
       if (this % rank(i) > 0) this % demand(this % rank(i)) = i
    end do

    allocate(this % cost(found), this % memory(found), this % scratch(found), source=0.0_dp)
    do i = 1, found
       v = this % vertex(i)
       if (v == 0) then
          this % cost(i) = costs % output_write + costs % operand_read
       else
          this % cost(i) = costs % instruction(nodes(v) % kind) * merge(1.0_dp, costs % varied_factor, &
               this % context(i) == 0) + costs % operand_read * reads(nodes(v))
          this % memory(i) = costs % word * merge(1.0_dp, 2.0_dp, this % context(i) == 0)
          this % scratch(i) = costs % scratch(nodes(v) % kind)
       end if
    end do

    allocate(this % vertex_start(n + 1), source=0)
    do i = 1, found
       v = this % vertex(i)
       if (v > 0) this % vertex_start(v + 1) = this % vertex_start(v + 1) + 1
    end do
    this % vertex_start(1) = 1
    do v = 1, n
       this % vertex_start(v + 1) = this % vertex_start(v + 1) + this % vertex_start(v)
    end do
    local = this % vertex_start(:n)
    allocate(this % by_vertex(this % vertex_start(n + 1) - 1))
    do i = 1, found
       v = this % vertex(i)
       if (v == 0) cycle
       this % by_vertex(local(v)) = i
       local(v) = local(v) + 1
    end do

    this % events = found
    if (present(events)) this % events = events
    if (this % events < 0) error stop 'operation_execution_lagrangian: the event count is not negative'
    this % preparation = costs % preparation; this % capacity = costs % capacity; this % reserved = costs % reserved
    ! No supplied capacity bound: exclusion gives h+c <= 1 per item,
    ! and seriality gives sum(c) <= 1, hence this finite bound is
    ! redundant for both binary schedules and their relaxation. It
    ! avoids huge coefficients in the Lagrangian and its derivatives.
    if (costs % capacity == huge(1.0_dp)) this % capacity = this % reserved + sum(this % memory) &
         + max(0.0_dp, maxval(this % scratch))
    this % cost_unit = costs % cost_unit; this % memory_unit = costs % memory_unit
    call this % stated()
  contains
    subroutine push(w)
      integer, intent(in) :: w
      if (mark(w) == c) return
      top = top + 1; stack(top) = w; expanded(top) = .false.
    end subroutine
    subroutine add_item(w, kappa)
      integer, intent(in) :: w, kappa
      found = found + 1
      call ensure(vertex, found); call ensure(context, found); call ensure(start, found + 1)
      vertex(found) = w; context(found) = kappa; start(found) = linked + 1
      if (w == 0) return
      local(w) = found
      if (nodes(w) % first > 0) call add_edge(local(nodes(w) % first))
      if (nodes(w) % second > 0 .and. nodes(w) % second /= nodes(w) % first) call add_edge(local(nodes(w) % second))
    end subroutine
    subroutine add_edge(p)
      integer, intent(in) :: p
      linked = linked + 1
      call ensure(parent, linked)
      parent(linked) = p
    end subroutine
  end function

  pure subroutine ensure(a, needed)
    integer, allocatable, intent(inout) :: a(:)
    integer, intent(in) :: needed
    integer, allocatable :: b(:)
    if (size(a) >= needed) return
    allocate(b(max(needed, 2*size(a))), source=0)
    b(:size(a)) = a
    call move_alloc(b, a)
  end subroutine

  ! The operand slots an instruction reads: a leaf its input, unless a
  ! multiplier, which reads zero
  pure integer function reads(node)
    type(execution_vertex), intent(in) :: node
    select case (node % kind)
    case (EXEC_VERTEX_LEAF)
       reads = merge(0, 1, node % argument == EXEC_ARGUMENT_MULTIPLIER)
    case (EXEC_VERTEX_CONSTANT)
       reads = 0
    case (EXEC_VERTEX_SUM:EXEC_VERTEX_QUOTIENT)
       reads = 2
    case default
       reads = 1
    end select
  end function

  !===================================================================!
  ! The local densities, on tuples of unknown leaves (primal and dual)
  ! and designs (coefficients):
  !
  !   item     (c, h, d, h', lambda, mu_X, mu_Q, nu-_c, nu+_c, nu-_h,
  !            nu+_h, nu-_d, nu+_d, mu_S, mu_M), design (w, m, m + s):
  !            w c + lambda (h' - h - c + d) + mu_X (c + h - 1)
  !            + mu_Q (d - h) + nu (box laws) + mu_S c + mu_M (m h + (m+s) c)
  !   operand  (c_child, h_parent, mu_D):  mu_D (c_child - h_parent)
  !   event    (mu_S, mu_M), design (M - M_r):  -mu_S - (M - M_r) mu_M
  !   boundary (h(1), h(K+1), lambda_I, nu-, nu+):
  !            lambda_I h(1) - nu- h(K+1) + nu+ (h(K+1) - 1)
  !   final    (h(K+1), lambda_F):  lambda_F (h(K+1) - 1)
  !   capacity (mu_0), design (M - M_r): -(M - M_r) mu_0
  !
  ! The serial and memory laws of an event are its items' shares and the
  ! event's constant.
  !===================================================================!
  subroutine stated(this)
    class(execution_lagrangian), intent(inout) :: this
    type(expression) :: c, h, d, next, law(11), l
    integer :: j
    c = unknown(1); h = unknown(2); d = unknown(3); next = unknown(4)
    law(1) = next - h - c + d
    law(2) = c + h - 1.0_dp
    law(3) = d - h
    law(4) = -c
    law(5) = c - 1.0_dp
    law(6) = -h
    law(7) = h - 1.0_dp
    law(8) = -d
    law(9) = d - 1.0_dp
    law(10) = c
    law(11) = design(2)*h + design(3)*c
    l = design(1)*c
    do j = 1, size(law)
       l = l + unknown(4 + j)*law(j)
    end do
    this % densities(EXEC_DENSITY_ITEM) = l
    this % densities(EXEC_DENSITY_OPERAND) = unknown(3)*(unknown(1) - unknown(2))
    this % densities(EXEC_DENSITY_EVENT) = -unknown(1) - design(1)*unknown(2)
    this % densities(EXEC_DENSITY_BOUNDARY) = unknown(3)*unknown(1) - unknown(4)*unknown(2) &
         + unknown(5)*(unknown(2) - 1.0_dp)
    this % densities(EXEC_DENSITY_FINAL) = unknown(2)*(unknown(1) - 1.0_dp)
    ! Reserved storage must fit even when there are no execution events.
    this % densities(EXEC_DENSITY_CAPACITY) = -design(1)*unknown(1)
    do j = 1, size(this % densities)
       this % plans(j) = this % densities(j) % execution()
    end do
  end subroutine

  pure integer function num_items(this)
    class(execution_lagrangian), intent(in) :: this
    num_items = this % items
  end function

  pure integer function num_edges(this)
    class(execution_lagrangian), intent(in) :: this
    num_edges = this % edges
  end function

  pure integer function num_demanded(this)
    class(execution_lagrangian), intent(in) :: this
    num_demanded = this % demands
  end function

  pure integer function lagrangian_events(this)
    class(execution_lagrangian), intent(in) :: this
    lagrangian_events = this % events
  end function

  ! The primal unknowns of the time expansion, 3 N K + N, in int64
  pure integer(int64) function num_primal(this)
    class(execution_lagrangian), intent(in) :: this
    num_primal = int(this % items, int64)*(3_int64*this % events + 1_int64)
  end function

  ! One dual per law, including reserved capacity before any event.
  pure integer(int64) function num_dual(this)
    class(execution_lagrangian), intent(in) :: this
    num_dual = int(this % events, int64)*(9_int64*this % items + this % edges + 2) + 3_int64*this % items &
         + this % demands + 1_int64
  end function

  ! The item of a plan vertex in a context (zero: the value pass), or
  ! zero when the vertex is outside the selected graph
  pure integer function instruction(this, vertex, context) result(i)
    class(execution_lagrangian), intent(in) :: this
    integer, intent(in) :: vertex
    integer, intent(in), optional :: context
    integer :: kappa, t
    kappa = 0
    if (present(context)) kappa = context
    i = 0
    if (vertex < 1 .or. vertex > this % plan_vertices) return
    do t = this % vertex_start(vertex), this % vertex_start(vertex + 1) - 1
       if (this % context(this % by_vertex(t)) == kappa) i = this % by_vertex(t)
    end do
  end function

  ! The write token of output o, zero unless o is selected and emitted
  pure integer function token(this, output)
    class(execution_lagrangian), intent(in) :: this
    integer, intent(in) :: output
    token = 0
    if (output >= 1 .and. output <= size(this % token_of)) token = this % token_of(output)
  end function

  ! The edge parent -> child, zero when the parent is not an operand
  pure integer function edge(this, parent, child) result(e)
    class(execution_lagrangian), intent(in) :: this
    integer, intent(in) :: parent, child
    integer :: t
    e = 0
    if (child < 1 .or. child > this % items) return
    do t = this % edge_start(child), this % edge_start(child + 1) - 1
       if (this % parent(t) == parent) e = t
    end do
  end function

  pure integer function item_vertex(this, item)
    class(execution_lagrangian), intent(in) :: this
    integer, intent(in) :: item
    item_vertex = this % vertex(item)
  end function

  pure integer function item_context(this, item)
    class(execution_lagrangian), intent(in) :: this
    integer, intent(in) :: item
    item_context = this % context(item)
  end function

  pure logical function demanded(this, item)
    class(execution_lagrangian), intent(in) :: this
    integer, intent(in) :: item
    demanded = this % rank(item) > 0
  end function

  function density(this, which) result(l)
    class(execution_lagrangian), intent(in) :: this
    integer, intent(in) :: which
    type(expression) :: l
    if (which < 1 .or. which > size(this % densities)) error stop 'operation_execution_lagrangian: no such density'
    l = this % densities(which)
  end function

  !===================================================================!
  ! The place of a primal variable: per event k <= K a block of 3 N, the
  ! computes, the residencies and the discards of the items; after them
  ! h(i,K+1). int64, for the counts of a large plan.
  !===================================================================!
  pure integer(int64) function primal_index(this, variable, item, event) result(j)
    class(execution_lagrangian), intent(in) :: this
    integer, intent(in) :: variable, item, event
    integer(int64) :: n
    if (item < 1 .or. item > this % items .or. event < 1 .or. event > this % events + 1 .or. &
         variable < EXEC_COMPUTE .or. variable > EXEC_DISCARD .or. &
         (event > this % events .and. variable /= EXEC_RESIDENT)) &
         error stop 'operation_execution_lagrangian: no such primal variable'
    n = this % items
    if (event > this % events) then
       j = 3*n*this % events + item
    else
       j = (event - 1)*3*n + (variable - 1)*n + item
    end if
  end function

  !===================================================================!
  ! The place of the dual unknown of a law: per event k <= K a block
  ! (transition, exclusion, discard: N each; the lower and upper laws of
  ! c, h, d: 6 N; dependency: E; serial; memory), then the initial laws,
  ! the lower and upper laws of h(K+1), N each, and the final laws by
  ! demand rank. row is the item, or the edge of a dependency; variable
  ! names the box variable. Zero: no such law (a final law of an item
  ! not demanded). MEMORY at event zero names the reserved-capacity law.
  !===================================================================!
  pure integer(int64) function dual_index(this, law, row, event, variable) result(j)
    class(execution_lagrangian), intent(in) :: this
    integer, intent(in) :: law, row
    integer, intent(in), optional :: event, variable
    integer(int64) :: n, block, base, tail
    integer :: k, v
    k = 1
    if (present(event)) k = event
    v = EXEC_COMPUTE
    if (present(variable)) v = variable
    if (law == EXEC_LAW_MEMORY .and. k == 0 .and. row == 0) then
       j = this % num_dual()
       return
    end if
    if (k < 1 .or. k > this % events + 1 .or. v < EXEC_COMPUTE .or. v > EXEC_DISCARD) &
         error stop 'operation_execution_lagrangian: no such law'
    n = this % items
    block = 9*n + this % edges + 2
    tail = this % events*block
    base = (k - 1)*block
    j = 0
    select case (law)
    case (EXEC_LAW_TRANSITION)
       if (k > this % events .or. row < 1 .or. row > this % items) return
       j = base + row
    case (EXEC_LAW_EXCLUSION)
       if (k > this % events .or. row < 1 .or. row > this % items) return
       j = base + n + row
    case (EXEC_LAW_DISCARD)
       if (k > this % events .or. row < 1 .or. row > this % items) return
       j = base + 2*n + row
    case (EXEC_LAW_LOWER, EXEC_LAW_UPPER)
       if (row < 1 .or. row > this % items) return
       if (k > this % events) then
          if (v /= EXEC_RESIDENT) return
          j = tail + merge(n, 2*n, law == EXEC_LAW_LOWER) + row
       else
          j = base + (1 + 2*v + merge(0, 1, law == EXEC_LAW_LOWER))*n + row
       end if
    case (EXEC_LAW_DEPENDENCY)
       if (k > this % events .or. row < 1 .or. row > this % edges) return
       j = base + 9*n + row
    case (EXEC_LAW_SERIAL)
       if (k > this % events .or. row /= 0) return
       j = base + 9*n + this % edges + 1
    case (EXEC_LAW_MEMORY)
       if (k > this % events .or. row /= 0) return
       j = base + 9*n + this % edges + 2
    case (EXEC_LAW_INITIAL)
       if (row < 1 .or. row > this % items) return
       j = tail + row
    case (EXEC_LAW_FINAL)
       if (row < 1 .or. row > this % items) return
       if (this % rank(row) > 0) j = tail + 3*n + this % rank(row)
    end select
  end function

  pure integer(int64) function applications(this)
    class(execution_lagrangian), intent(in) :: this
    applications = int(this % events, int64)*(int(this % items, int64) + this % edges + 1) &
         + this % items + this % demands + 1_int64
  end function

  ! The a-th application of a local density: which density, the place
  ! of each slot of its tuple (a primal index, or minus a dual index),
  ! the slot count and its design
  subroutine application(this, a, which, slots, n, z)
    class(execution_lagrangian), intent(in) :: this
    integer(int64), intent(in) :: a
    integer, intent(out) :: which, n
    integer(int64), intent(out) :: slots(15)
    real(dp), intent(out) :: z(3)
    integer(int64) :: block, top, r
    integer :: k, i, e, v, last
    block = int(this % items, int64) + this % edges + 1
    top = this % events*block
    last = this % events + 1
    slots = 0; z = 0.0_dp
    if (a <= top) then
       k = int((a - 1)/block) + 1
       r = a - (k - 1)*block
       if (r <= this % items) then
          i = int(r)
          which = EXEC_DENSITY_ITEM; n = 15
          slots(1:4) = [this % primal_index(EXEC_COMPUTE, i, k), this % primal_index(EXEC_RESIDENT, i, k), &
               this % primal_index(EXEC_DISCARD, i, k), this % primal_index(EXEC_RESIDENT, i, k + 1)]
          slots(5:7) = -[this % dual_index(EXEC_LAW_TRANSITION, i, k), this % dual_index(EXEC_LAW_EXCLUSION, i, k), &
               this % dual_index(EXEC_LAW_DISCARD, i, k)]
          do v = EXEC_COMPUTE, EXEC_DISCARD
             slots(6 + 2*v) = -this % dual_index(EXEC_LAW_LOWER, i, k, v)
             slots(7 + 2*v) = -this % dual_index(EXEC_LAW_UPPER, i, k, v)
          end do
          slots(14:15) = -[this % dual_index(EXEC_LAW_SERIAL, 0, k), this % dual_index(EXEC_LAW_MEMORY, 0, k)]
          z = [this % cost(i), this % memory(i), this % memory(i) + this % scratch(i)]
       else if (r <= this % items + this % edges) then
          e = int(r) - this % items
          which = EXEC_DENSITY_OPERAND; n = 3
          slots(1:3) = [this % primal_index(EXEC_COMPUTE, this % child(e), k), &
               this % primal_index(EXEC_RESIDENT, this % parent(e), k), -this % dual_index(EXEC_LAW_DEPENDENCY, e, k)]
       else
          which = EXEC_DENSITY_EVENT; n = 2
          slots(1:2) = -[this % dual_index(EXEC_LAW_SERIAL, 0, k), this % dual_index(EXEC_LAW_MEMORY, 0, k)]
          z(1) = this % capacity - this % reserved
       end if
    else if (a <= top + this % items) then
       i = int(a - top)
       which = EXEC_DENSITY_BOUNDARY; n = 5
       slots(1:5) = [this % primal_index(EXEC_RESIDENT, i, 1), this % primal_index(EXEC_RESIDENT, i, last), &
            -this % dual_index(EXEC_LAW_INITIAL, i), -this % dual_index(EXEC_LAW_LOWER, i, last, EXEC_RESIDENT), &
            -this % dual_index(EXEC_LAW_UPPER, i, last, EXEC_RESIDENT)]
    else if (a <= top + this % items + this % demands) then
       i = this % demand(int(a - top) - this % items)
       which = EXEC_DENSITY_FINAL; n = 2
       slots(1:2) = [this % primal_index(EXEC_RESIDENT, i, last), -this % dual_index(EXEC_LAW_FINAL, i)]
    else
       which = EXEC_DENSITY_CAPACITY; n = 1
       slots(1) = -this % dual_index(EXEC_LAW_MEMORY, 0, 0)
       z(1) = this % capacity - this % reserved
    end if
  end subroutine

  subroutine require_dense(this, primal, dual)
    class(execution_lagrangian), intent(in) :: this
    real(dp), intent(in) :: primal(:), dual(:)
    if (size(primal, kind=int64) /= this % num_primal() .or. size(dual, kind=int64) /= this % num_dual()) &
         error stop 'operation_execution_lagrangian: primal and dual must be the points of the time expansion'
  end subroutine

  pure subroutine gathered(primal, dual, slots, local)
    real(dp), intent(in) :: primal(:), dual(:)
    integer(int64), intent(in) :: slots(:)
    real(dp), intent(out) :: local(:)
    integer :: j
    do j = 1, size(slots)
       if (slots(j) > 0) then
          local(j) = primal(slots(j))
       else
          local(j) = dual(-slots(j))
       end if
    end do
  end subroutine

  !===================================================================!
  ! L at (primal, dual) and its partials by the reverse kernel, density
  ! by density: the primal partials are the stationarity, the dual
  ! partials the laws g(primal). Bounded models: the time expansion is
  ! visited whole.
  !===================================================================!
  subroutine evaluate(this, primal, dual, value, primal_gradient, dual_gradient)
    class(execution_lagrangian), intent(in) :: this
    real(dp), intent(in) :: primal(:), dual(:)
    real(dp), intent(out) :: value
    real(dp), intent(out), optional :: primal_gradient(:), dual_gradient(:)
    type(cpu_backend) :: cpu
    type(execution_workspace) :: workspace
    real(dp), allocatable :: along_primal(:), along_dual(:)
    real(dp) :: local(0:14), partials(0:14), z(3), part
    integer(int64) :: a, slots(15)
    integer :: j, which, n
    call this % require_dense(primal, dual)
    allocate(along_primal(size(primal)), along_dual(size(dual)), source=0.0_dp)
    value = this % preparation
    do a = 1, this % applications()
       call this % application(a, which, slots, n, z)
       call gathered(primal, dual, slots(:n), local(:n - 1))
       call cpu % gradient(this % plans(which), local(:n - 1), z, workspace, part, partials(:n - 1))
       value = value + part
       do j = 1, n
          if (slots(j) > 0) then
             along_primal(slots(j)) = along_primal(slots(j)) + partials(j - 1)
          else
             along_dual(-slots(j)) = along_dual(-slots(j)) + partials(j - 1)
          end if
       end do
    end do
    if (present(primal_gradient)) primal_gradient = along_primal
    if (present(dual_gradient)) dual_gradient = along_dual
  end subroutine

  !===================================================================!
  ! L along primal + s1 primal_direction, dual + s2 dual_direction by the
  ! derivative_terms kernel: its value, its first derivatives in s1 and s2
  ! and the mixed one, dual_direction . A primal_direction for the law
  ! Jacobian A, L being bilinear.
  !===================================================================!
  subroutine taylor(this, primal, dual, primal_direction, dual_direction, value, along_primal, along_dual, mixed)
    class(execution_lagrangian), intent(in) :: this
    real(dp), intent(in) :: primal(:), dual(:), primal_direction(:), dual_direction(:)
    real(dp), intent(out) :: value, along_primal, along_dual, mixed
    type(cpu_backend) :: cpu
    type(execution_workspace) :: workspace
    type(derivative_terms) :: tuple(0:14), designs(3), terms
    real(dp) :: local(0:14), z(3)
    integer(int64) :: a, slots(15)
    integer :: j, which, n
    call this % require_dense(primal, dual)
    if (size(primal_direction) /= size(primal) .or. size(dual_direction) /= size(dual)) &
         error stop 'operation_execution_lagrangian: a direction must match its point'
    value = this % preparation; along_primal = 0.0_dp; along_dual = 0.0_dp; mixed = 0.0_dp
    do a = 1, this % applications()
       call this % application(a, which, slots, n, z)
       call gathered(primal, dual, slots(:n), local(:n - 1))
       do j = 1, n
          tuple(j - 1) = derivative_terms(local(j - 1), 2)
          if (slots(j) > 0) then
             call tuple(j - 1) % set_direction(1, primal_direction(slots(j)))
          else
             call tuple(j - 1) % set_direction(2, dual_direction(-slots(j)))
          end if
       end do
       do j = 1, 3
          designs(j) = derivative_terms(z(j), 2)
       end do
       call cpu % terms(this % plans(which), tuple(:n - 1), designs, workspace, terms)
       value = value + coefficient(terms, 0)
       along_primal = along_primal + coefficient(terms, 1)
       along_dual = along_dual + coefficient(terms, 2)
       mixed = mixed + coefficient(terms, 3)
    end do
  end subroutine

  ! G(primal): L with every dual unknown zero
  real(dp) function objective(this, primal)
    class(execution_lagrangian), intent(in) :: this
    real(dp), intent(in) :: primal(:)
    real(dp), allocatable :: dual(:)
    allocate(dual(this % num_dual()), source=0.0_dp)
    call this % evaluate(primal, dual, objective)
  end function

  ! Whether each dual unknown belongs to an inequality
  function inequalities(this) result(mask)
    class(execution_lagrangian), intent(in) :: this
    logical, allocatable :: mask(:)
    integer(int64) :: n, block, tail, k
    n = this % items
    block = 9*n + this % edges + 2
    tail = this % events*block
    allocate(mask(this % num_dual()), source=.true.)
    do k = 1, this % events
       mask((k - 1)*block + 1:(k - 1)*block + n) = .false.
    end do
    mask(tail + 1:tail + n) = .false.
    mask(tail + 3*n + 1:tail + 3*n + this % demands) = .false.
  end function

  !===================================================================!
  ! The KKT residuals of the relaxation at (primal, dual): the largest
  ! stationarity |dL/dprimal|, law violation (|g| of an equality, g > 0
  ! of an inequality), negative inequality multiplier, and |mu g| of an
  ! inequality. Zero together at a stationary point of the relaxation;
  ! nothing forces an inequality active.
  !===================================================================!
  subroutine kkt(this, primal, dual, stationarity, infeasibility, dual_infeasibility, complementarity)
    class(execution_lagrangian), intent(in) :: this
    real(dp), intent(in) :: primal(:), dual(:)
    real(dp), intent(out) :: stationarity, infeasibility, dual_infeasibility, complementarity
    real(dp), allocatable :: along_primal(:), laws(:)
    logical, allocatable :: inequality(:)
    real(dp) :: value
    allocate(along_primal(size(primal)), laws(size(dual)))
    call this % evaluate(primal, dual, value, along_primal, laws)
    inequality = this % inequalities()
    stationarity = max(0.0_dp, maxval(abs(along_primal)))
    infeasibility = max(0.0_dp, maxval(abs(laws), mask=.not. inequality), maxval(laws, mask=inequality))
    dual_infeasibility = max(0.0_dp, maxval(-dual, mask=inequality))
    complementarity = max(0.0_dp, maxval(abs(dual*laws), mask=inequality))
  end subroutine

  !===================================================================!
  ! The primal point of a schedule on the time expansion: c and d as
  ! scheduled, h by the transition law from the empty store, so that an
  ! invalid schedule violates the other laws as the audit reports. An
  ! instruction outside Gamma has no variable; idle events pad K.
  !===================================================================!
  function primal_point(this, schedule) result(primal)
    class(execution_lagrangian), intent(in) :: this
    type(execution_schedule), intent(in) :: schedule
    real(dp), allocatable :: primal(:), residency(:)
    integer(int64) :: n, base
    integer :: k, t, i
    if (schedule % events > this % events) &
         error stop 'operation_execution_lagrangian: the schedule has more events than the time expansion'
    n = this % items
    allocate(primal(this % num_primal()), source=0.0_dp)
    allocate(residency(this % items), source=0.0_dp)
    do k = 1, this % events
       base = 3*n*(k - 1)
       primal(base + n + 1:base + 2*n) = residency
       if (k <= schedule % events) then
          do t = schedule % compute_start(k), schedule % compute_start(k + 1) - 1
             i = schedule % computed(t)
             if (i >= 1 .and. i <= this % items) primal(base + i) = primal(base + i) + 1.0_dp
          end do
          do t = schedule % discard_start(k), schedule % discard_start(k + 1) - 1
             i = schedule % discarded(t)
             if (i >= 1 .and. i <= this % items) primal(base + 2*n + i) = primal(base + 2*n + i) + 1.0_dp
          end do
       end if
       residency = residency + primal(base + 1:base + n) - primal(base + 2*n + 1:base + 3*n)
    end do
    primal(3*n*this % events + 1:) = residency
  end function

  !===================================================================!
  ! The streamed audit visits items, events, scheduled operand reads
  ! and discards: at each event the serial law, then each
  ! compute (selection, exclusion, dependency on values resident before
  ! the event), the memory law over the resident values with each
  ! compute's destination and scratch, then the discards of values
  ! resident before the event, then the transition. The reserved memory
  ! alone is checked before any event; the final law after the last.
  !===================================================================!
  function audit(this, schedule) result(report)
    class(execution_lagrangian), intent(in) :: this
    type(execution_schedule), intent(in) :: schedule
    type(execution_audit) :: report
    logical, allocatable :: resident(:), produced(:)
    real(dp) :: resident_memory, load, slack
    integer :: k, t, i, e, doing

    allocate(resident(this % items), produced(this % items), source=.false.)
    report % events = schedule % events
    report % cost_unit = this % cost_unit; report % memory_unit = this % memory_unit
    report % objective = this % preparation
    slack = 64*epsilon(1.0_dp)*max(1.0_dp, abs(this % capacity))
    resident_memory = this % reserved
    report % peak_memory = resident_memory
    if (resident_memory - this % capacity > slack) call violated(EXEC_LAW_MEMORY, 0, 0)
    if (schedule % events > this % events) call violated(EXEC_LAW_HORIZON, this % events + 1, 0)
    do k = 1, schedule % events
       associate(computed => schedule % computed(schedule % compute_start(k):schedule % compute_start(k + 1) - 1), &
            discarded => schedule % discarded(schedule % discard_start(k):schedule % discard_start(k + 1) - 1))
       if (size(computed) > 1) call violated(EXEC_LAW_SERIAL, k, computed(2))
       load = resident_memory; doing = 0
       do t = 1, size(computed)
          i = computed(t)
          if (i < 1 .or. i > this % items) then
             call violated(EXEC_LAW_SELECTION, k, i)
             cycle
          end if
          doing = i
          load = load + this % memory(i) + this % scratch(i)
          if (resident(i)) call violated(EXEC_LAW_EXCLUSION, k, i)
          do e = this % edge_start(i), this % edge_start(i + 1) - 1
             if (.not. resident(this % parent(e))) call violated(EXEC_LAW_DEPENDENCY, k, i)
          end do
          report % objective = report % objective + this % cost(i)
          report % computes = report % computes + 1
          if (produced(i)) report % recomputes = report % recomputes + 1
          produced(i) = .true.
       end do
       report % peak_memory = max(report % peak_memory, load)
       if (load - this % capacity > slack) call violated(EXEC_LAW_MEMORY, k, doing)
       do t = 1, size(discarded)
          i = discarded(t)
          if (i < 1 .or. i > this % items) then
             call violated(EXEC_LAW_SELECTION, k, i)
          else if (.not. resident(i)) then
             call violated(EXEC_LAW_DISCARD, k, i)
          else
             resident(i) = .false.
             resident_memory = resident_memory - this % memory(i)
             report % discards = report % discards + 1
          end if
       end do
       do t = 1, size(computed)
          i = computed(t)
          if (i < 1 .or. i > this % items) cycle
          if (resident(i)) cycle
          resident(i) = .true.
          resident_memory = resident_memory + this % memory(i)
       end do
       end associate
    end do
    do i = 1, this % items
       if (this % rank(i) > 0 .and. .not. resident(i)) call violated(EXEC_LAW_FINAL, schedule % events + 1, i)
    end do
    report % final_memory = resident_memory
  contains
    subroutine violated(law, event, item)
      integer, intent(in) :: law, event, item
      report % feasible = .false.
      report % violations(law) = report % violations(law) + 1
      if (report % first_law /= 0) return
      report % first_law = law; report % first_event = event; report % first_item = item
    end subroutine
  end function

  !===================================================================!
  ! A schedule of events 1..events from (event, item) pairs of computes
  ! and of discards, each pair retained in its given order within its event
  !===================================================================!
  function scheduled(events, compute_event, compute_item, discard_event, discard_item) result(this)
    integer, intent(in) :: events, compute_event(:), compute_item(:), discard_event(:), discard_item(:)
    type(execution_schedule) :: this
    if (events < 0 .or. size(compute_event) /= size(compute_item) .or. size(discard_event) /= size(discard_item)) &
         error stop 'operation_execution_lagrangian: a schedule pairs every compute and discard with one event'
    if (any(compute_event < 1) .or. any(compute_event > events) .or. any(discard_event < 1) .or. &
         any(discard_event > events)) error stop 'operation_execution_lagrangian: a scheduled event is outside 1..events'
    this % events = events
    call grouped(compute_event, compute_item, this % compute_start, this % computed)
    call grouped(discard_event, discard_item, this % discard_start, this % discarded)
  contains
    pure subroutine grouped(event, item, start, list)
      integer, intent(in) :: event(:), item(:)
      integer, allocatable, intent(out) :: start(:), list(:)
      integer, allocatable :: fill(:)
      integer :: t, k
      allocate(start(events + 1), source=0)
      do t = 1, size(event)
         start(event(t) + 1) = start(event(t) + 1) + 1
      end do
      start(1) = 1
      do k = 1, events
         start(k + 1) = start(k + 1) + start(k)
      end do
      fill = start(:events)
      allocate(list(size(item)))
      do t = 1, size(item)
         list(fill(event(t))) = item(t)
         fill(event(t)) = fill(event(t)) + 1
      end do
    end subroutine
  end function

  pure integer function schedule_events(this)
    class(execution_schedule), intent(in) :: this
    schedule_events = this % events
  end function

  function computed_at(this, event) result(items)
    class(execution_schedule), intent(in) :: this
    integer, intent(in) :: event
    integer, allocatable :: items(:)
    if (event < 1 .or. event > this % events) error stop 'operation_execution_lagrangian: no such event'
    items = this % computed(this % compute_start(event):this % compute_start(event + 1) - 1)
  end function

  function discarded_at(this, event) result(items)
    class(execution_schedule), intent(in) :: this
    integer, intent(in) :: event
    integer, allocatable :: items(:)
    if (event < 1 .or. event > this % events) error stop 'operation_execution_lagrangian: no such event'
    items = this % discarded(this % discard_start(event):this % discard_start(event + 1) - 1)
  end function

  !===================================================================!
  ! The reference compute-once forward schedule of evaluate_outputs: one
  ! event per item, each pass's values in Gamma's depth-first order, then
  ! the tokens of that pass's outputs. EXEC_RETAIN_ALL discards nothing,
  ! as the existing reverse sweep reads every forward value;
  ! EXEC_RETAIN_RESIDUAL discards each value not demanded after the event
  ! of its last read.
  !===================================================================!
  function cpu_schedule(gamma, retention) result(schedule)
    type(execution_lagrangian), intent(in) :: gamma
    integer, intent(in), optional :: retention
    type(execution_schedule) :: schedule
    integer, allocatable :: order(:), last(:), discard_item(:)
    integer :: n, values, i, k, t, e, kappa
    logical :: residual
    residual = .false.
    if (present(retention)) residual = retention == EXEC_RETAIN_RESIDUAL
    n = gamma % items
    values = count(gamma % vertex > 0)
    allocate(order(n), last(n), source=0)
    k = 0; i = 1
    do while (i <= values)
       kappa = gamma % context(i)
       do while (i <= values)
          if (gamma % context(i) /= kappa) exit
          k = k + 1; order(k) = i; i = i + 1
       end do
       do t = values + 1, n
          if (gamma % context(t) /= kappa) cycle
          k = k + 1; order(k) = t
       end do
    end do
    do k = 1, n
       do e = gamma % edge_start(order(k)), gamma % edge_start(order(k) + 1) - 1
          last(gamma % parent(e)) = k
       end do
    end do
    if (residual) then
       discard_item = pack([(i, i = 1, n)], last > 0 .and. gamma % rank == 0)
    else
       allocate(discard_item(0))
    end if
    schedule = scheduled(n, [(k, k = 1, n)], order, last(discard_item), discard_item)
  end function

end module operation_execution_lagrangian
