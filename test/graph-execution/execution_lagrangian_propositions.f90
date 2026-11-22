! The execution Lagrangian laws. A schedule of the selected graph Gamma
! is feasible exactly when it satisfies every law, by the streamed audit
! and by the time-expanded laws alike; the laws are the partials of L in
! its dual unknowns and the stationarity its partials in the schedule,
! by the reverse and Taylor kernels; the global integral optimum of a
! small graph, found by exhaustive search, replays feasibly; and a
! stationary point of the relaxation is distinct from it.
!
! Symbols: k an execution event; c, h, d compute, residency and discard;
! G the objective; Gamma the selected graph. The test graph
!
!      v1 = q_0 (a read)   v2 = sin(v1)   v3 = exp(v2)   v4 = v3 v1
!
! costs, in cycles, 1 per read, 20 per function, 4 per product and 0.5
! per operand read, so w = (1.5, 20.5, 20.5, 5); one word per value and
! 2 words of scratch per function evaluation.
module execution_lagrangian_propositions
  use iso_fortran_env, only : int64
  use util_precision, only : dp
  use operation_execution, only : execution_plan, execution_vertex, EXEC_VERTEX_LEAF, EXEC_VERTEX_PRODUCT
  use operation_execution, only : EXEC_VERTEX_FUNCTION, EXEC_ARGUMENT_STATE, EXEC_SINE, EXEC_EXPONENTIAL
  use operation_expression, only : expression, unknown, constant, multiplier, euler_lagrange, on_domain, log
  use operation_expression, only : partial_derivative, operator(+), operator(*)
  use operation_execution_lagrangian, only : execution_costs, execution_lagrangian, execution_schedule
  use operation_execution_lagrangian, only : execution_audit, cpu_schedule, EXEC_RETAIN_RESIDUAL
  use operation_execution_lagrangian, only : EXEC_COMPUTE, EXEC_RESIDENT, EXEC_DISCARD
  use operation_execution_lagrangian, only : EXEC_LAW_TRANSITION, EXEC_LAW_DEPENDENCY, EXEC_LAW_EXCLUSION
  use operation_execution_lagrangian, only : EXEC_LAW_DISCARD, EXEC_LAW_SERIAL, EXEC_LAW_MEMORY, EXEC_LAW_INITIAL
  use operation_execution_lagrangian, only : EXEC_LAW_FINAL, EXEC_LAW_LOWER, EXEC_LAW_UPPER, EXEC_LAW_SELECTION
  use operation_execution_lagrangian, only : EXEC_LAW_HORIZON
  use operation_execution_lagrangian, only : EXEC_DENSITY_ITEM
  implicit none
  private
  public :: check_execution_lagrangian
  integer :: failures = 0
  real(dp), parameter :: tolerance = 1.e-11_dp
  integer, parameter :: none(0) = [integer ::]
contains

  subroutine check_execution_lagrangian(num_failures)
    integer, intent(inout) :: num_failures
    failures = 0
    call check_schedule_laws()
    call check_memory_and_optimum()
    call check_emitted_outputs()
    call check_duals_and_relaxation()
    call check_derivatives()
    call check_selection_and_contexts()
    call check_boundary_and_counts()
    num_failures = num_failures + failures
    if (failures == 0) print *, 'ALL EXECUTION LAGRANGIAN PROPOSITIONS ARE TRUE'
  end subroutine

  !-------------------------------------------------------------------!
  ! Each law violated alone is reported first, at its event and item,
  ! by the audit, and violates the time-expanded laws
  !-------------------------------------------------------------------!
  subroutine check_schedule_laws()
    type(execution_lagrangian) :: gamma
    type(execution_audit) :: report
    type(execution_schedule) :: valid
    integer :: a, b, c, e
    gamma = execution_lagrangian(chain_graph(), [4], [0], chain_costs(5.0_dp), events=6)
    a = gamma % instruction(1); b = gamma % instruction(2); c = gamma % instruction(3); e = gamma % instruction(4)
    call check(gamma % num_items() == 4 .and. gamma % num_edges() == 4 .and. all([a, b, c, e] > 0) .and. &
         gamma % edge(a, e) > 0 .and. gamma % edge(c, e) > 0 .and. gamma % edge(b, e) == 0, &
         'Gamma has one item per vertex of the output ancestry and one edge per distinct operand')
    valid = execution_schedule(4, [1, 2, 3, 4], [a, b, c, e], [3], [b])
    report = gamma % audit(valid)
    call check(report % feasible .and. report % computes == 4 .and. report % recomputes == 0 .and. &
         report % discards == 1, 'a topological schedule is feasible')
    call replay(gamma, valid, 47.5_dp, 'G charges each instruction and its operand reads, not retention')
    call violates(gamma, execution_schedule(1, [1], [e], none, none), EXEC_LAW_DEPENDENCY, 1, e, &
         'a value used before this invocation produces it')
    call violates(gamma, execution_schedule(1, [1], [a], [1], [a]), EXEC_LAW_DISCARD, 1, a, &
         'a value discarded at the event that produces it')
    call violates(gamma, execution_schedule(1, none, none, [1], [b]), EXEC_LAW_DISCARD, 1, b, &
         'a value discarded before it is produced')
    call violates(gamma, execution_schedule(2, [1, 2], [a, a], none, none), EXEC_LAW_EXCLUSION, 2, a, &
         'a resident value computed again')
    call violates(gamma, execution_schedule(1, [1, 1], [a, b], none, none), EXEC_LAW_SERIAL, 1, b, &
         'two computes at one event')
    call violates(gamma, execution_schedule(3, [1, 2, 3], [a, b, c], [3], [b]), EXEC_LAW_FINAL, 4, e, &
         'a demanded output never computed')
    call violates(gamma, execution_schedule(1, [1], [gamma % num_items() + 1], none, none), EXEC_LAW_SELECTION, &
         1, gamma % num_items() + 1, 'an instruction outside the selected graph')
  end subroutine

  !-------------------------------------------------------------------!
  ! Transient memory, recomputation after discard, and the global
  ! integral optimum by exhaustive search, replayed
  !-------------------------------------------------------------------!
  subroutine check_memory_and_optimum()
    type(execution_lagrangian) :: tight, loose, reserving
    type(execution_schedule) :: retained, recomputed
    type(execution_audit) :: report
    type(execution_costs) :: costs
    integer :: a, b, c, e, operands(4)
    real(dp) :: cost(4), memory(4), scratch(4)
    tight = execution_lagrangian(chain_graph(), [4], [0], chain_costs(4.0_dp), events=6)
    loose = execution_lagrangian(chain_graph(), [4], [0], chain_costs(5.0_dp), events=6)
    a = tight % instruction(1); b = tight % instruction(2); c = tight % instruction(3); e = tight % instruction(4)
    retained = execution_schedule(4, [1, 2, 3, 4], [a, b, c, e], [3], [b])
    recomputed = execution_schedule(5, [1, 2, 3, 4, 5], [a, b, c, a, e], [2, 3], [a, b])
    report = loose % audit(retained)
    call check(report % feasible, 'keeping q_0 through exp(sin(q_0)) fits five words')
    call close(report % peak_memory, 5.0_dp, &
         'the peak counts the destination and scratch of a compute beside its resident operands')
    call violates(tight, retained, EXEC_LAW_MEMORY, 3, c, 'keeping q_0 through exp(sin(q_0)) exceeds four words')
    report = tight % audit(recomputed)
    call check(report % feasible .and. report % recomputes == 1 .and. report % discards == 2, &
         'recomputation after discard satisfies four words')
    call close(report % peak_memory, 4.0_dp, 'the peak of the recomputing schedule')
    ! the global integral optimum, independently of the audit
    cost([a, b, c, e]) = [1.5_dp, 20.5_dp, 20.5_dp, 5.0_dp]
    memory = 1.0_dp
    scratch([a, b, c, e]) = [0.0_dp, 2.0_dp, 2.0_dp, 0.0_dp]
    operands = 0
    operands(b) = ibset(0, a - 1); operands(c) = ibset(0, b - 1); operands(e) = ior(ibset(0, c - 1), ibset(0, a - 1))
    call close(least_cost(operands, ibset(0, e - 1), cost, memory, scratch, 4.0_dp, 6), 49.0_dp, &
         'the least cost under four words recomputes q_0 once')
    call close(least_cost(operands, ibset(0, e - 1), cost, memory, scratch, 5.0_dp, 6), 47.5_dp, &
         'under five words the least cost computes each value once')
    call check(least_cost(operands, ibset(0, e - 1), cost, memory, scratch, 3.0_dp, 6) == huge(1.0_dp), &
         'no schedule exists below the transient peak of sin(q_0)')
    call replay(tight, recomputed, 49.0_dp, 'the global optimum under four words')
    call replay(loose, retained, 47.5_dp, 'the global optimum under five words')
    ! reserved storage of the immutable inputs and outputs
    costs = chain_costs(8.0_dp); costs % reserved = 3.0_dp
    reserving = execution_lagrangian(chain_graph(), [4], [0], costs, events=6)
    report = reserving % audit(retained)
    call check(report % feasible, 'the reserved storage and the peak fit eight words')
    call close(report % peak_memory, 8.0_dp, 'the reserved storage counts in the memory law')
    costs % capacity = 7.5_dp
    reserving = execution_lagrangian(chain_graph(), [4], [0], costs, events=6)
    call violates(reserving, retained, EXEC_LAW_MEMORY, 3, c, 'the reserved storage makes the same peak exceed 7.5 words')
    costs % capacity = 2.0_dp
    reserving = execution_lagrangian(chain_graph(), [4], [0], costs, events=6)
    report = reserving % audit(execution_schedule(0, none, none, none, none))
    call check(.not. report % feasible .and. report % first_law == EXEC_LAW_MEMORY .and. report % first_event == 0, &
         'reserved storage alone above the capacity is refused before any event')
  end subroutine

  !-------------------------------------------------------------------!
  ! A root is discarded only after its write into reserved storage
  !-------------------------------------------------------------------!
  subroutine check_emitted_outputs()
    type(execution_costs) :: costs
    type(execution_lagrangian) :: emitted, resident
    integer :: a, b, c, e, t
    costs = chain_costs(5.0_dp); costs % output_write = 2.0_dp
    emitted = execution_lagrangian(chain_graph(), [4], [0], costs, emitted=[.true.], events=6)
    resident = execution_lagrangian(chain_graph(), [4], [0], costs, events=6)
    a = emitted % instruction(1); b = emitted % instruction(2); c = emitted % instruction(3)
    e = emitted % instruction(4); t = emitted % token(1)
    call check(t > 0 .and. emitted % demanded(t) .and. .not. emitted % demanded(e) .and. &
         resident % token(1) == 0 .and. resident % demanded(e), &
         'an emitted output demands its write token, a resident output its root')
    call replay(emitted, execution_schedule(5, [1, 2, 3, 4, 5], [a, b, c, e, t], [3, 5], [b, e]), 50.0_dp, &
         'a root discarded after its write into reserved output storage')
    call violates(resident, execution_schedule(5, [1, 2, 3, 4], [a, b, c, e], [3, 5], [b, e]), EXEC_LAW_FINAL, &
         6, e, 'a root discarded without being emitted')
    call violates(emitted, execution_schedule(5, [1, 2, 3, 4, 5], [a, b, c, t, e], [3], [b]), EXEC_LAW_DEPENDENCY, &
         4, t, 'an output written before its root is computed')
  end subroutine

  !-------------------------------------------------------------------!
  ! The chain v1 -> sin(v1), w = (1, 3), C_prep = 1/4. With K = 2 the
  ! compute-once schedule is a KKT point of the relaxation for duals
  ! derived by hand: the transition multipliers price residency at the
  ! cost of production, the dependency multipliers the parent's cost,
  ! and the final-law multiplier is minus the marginal cost of the
  ! demand. With K = 3 a fractional schedule satisfies every law at a
  ! G below the global integral optimum.
  !-------------------------------------------------------------------!
  subroutine check_duals_and_relaxation()
    type(execution_vertex) :: nodes(2)
    type(execution_costs) :: costs
    type(execution_lagrangian) :: gamma, longer
    real(dp), allocatable :: primal(:), dual(:), fraction(:)
    real(dp) :: stationarity, infeasibility, dual_infeasibility, complementarity, value, wp, wq, cost(2)
    integer :: p, q, e, k, operands(2)
    nodes(1) = execution_vertex(EXEC_VERTEX_LEAF, 0, 0, EXEC_ARGUMENT_STATE, 1, 0, 0, 0.0_dp)
    nodes(2) = execution_vertex(EXEC_VERTEX_FUNCTION, 1, 0, 0, 0, EXEC_SINE, 0, 0.0_dp)
    costs % instruction = 1.0_dp; costs % instruction(EXEC_VERTEX_FUNCTION) = 3.0_dp
    costs % preparation = 0.25_dp; costs % capacity = 100.0_dp
    wp = 1.0_dp; wq = 3.0_dp
    gamma = execution_lagrangian(nodes, [2], [0], costs, events=2)
    p = gamma % instruction(1); q = gamma % instruction(2); e = gamma % edge(p, q)
    primal = gamma % primal_point(execution_schedule(2, [1, 2], [p, q], none, none))
    allocate(dual(gamma % num_dual()), source=0.0_dp)
    dual(gamma % dual_index(EXEC_LAW_TRANSITION, p, 1)) = wp
    dual(gamma % dual_index(EXEC_LAW_TRANSITION, q, 1)) = wp + wq
    dual(gamma % dual_index(EXEC_LAW_TRANSITION, q, 2)) = wp + wq
    dual(gamma % dual_index(EXEC_LAW_DEPENDENCY, e, 1)) = wp
    dual(gamma % dual_index(EXEC_LAW_DEPENDENCY, e, 2)) = wp
    dual(gamma % dual_index(EXEC_LAW_INITIAL, p)) = 2*wp
    dual(gamma % dual_index(EXEC_LAW_INITIAL, q)) = wp + wq
    dual(gamma % dual_index(EXEC_LAW_FINAL, q)) = -(wp + wq)
    dual(gamma % dual_index(EXEC_LAW_LOWER, p, 2, EXEC_COMPUTE)) = wp
    dual(gamma % dual_index(EXEC_LAW_LOWER, p, 1, EXEC_DISCARD)) = wp
    dual(gamma % dual_index(EXEC_LAW_LOWER, q, 1, EXEC_DISCARD)) = wp + wq
    dual(gamma % dual_index(EXEC_LAW_LOWER, q, 2, EXEC_DISCARD)) = wp + wq
    call gamma % kkt(primal, dual, stationarity, infeasibility, dual_infeasibility, complementarity)
    call check(max(stationarity, infeasibility, dual_infeasibility, complementarity) < tolerance, &
         'the compute-once schedule of a chain with K = 2 is a KKT point of the relaxation')
    call gamma % evaluate(primal, dual, value)
    call close(value, gamma % objective(primal), 'at the KKT point L = G: each multiplier pairs with an active law')
    call close(gamma % objective(primal), costs % preparation + wp + wq, 'G includes C_prep')
    call close(-dual(gamma % dual_index(EXEC_LAW_FINAL, q)), gamma % objective(primal) - costs % preparation, &
         'the final-law multiplier is minus the marginal cost of demanding the root')
    call check(dual(gamma % dual_index(EXEC_LAW_DEPENDENCY, e, 2)) > 0.0_dp .and. &
         dual(gamma % dual_index(EXEC_LAW_TRANSITION, q, 2)) > 0.0_dp, &
         'residency and dependency multipliers are positive prices along the needed path')
    k = int(gamma % dual_index(EXEC_LAW_FINAL, q))
    dual(k) = -dual(k)
    call gamma % kkt(primal, dual, stationarity, infeasibility, dual_infeasibility, complementarity)
    call close(stationarity, 2*(wp + wq), 'the opposite sign of the final-law multiplier is not stationary')
    dual(k) = -dual(k)
    dual(gamma % dual_index(EXEC_LAW_DEPENDENCY, e, 2)) = -wp
    call gamma % kkt(primal, dual, stationarity, infeasibility, dual_infeasibility, complementarity)
    call close(dual_infeasibility, wp, 'a negative inequality multiplier is dual infeasible')

    longer = execution_lagrangian(nodes, [2], [0], costs, events=3)
    allocate(fraction(longer % num_primal()), source=0.0_dp)
    fraction(longer % primal_index(EXEC_COMPUTE, p, 1)) = 0.5_dp
    fraction(longer % primal_index(EXEC_COMPUTE, q, 2)) = 0.5_dp
    fraction(longer % primal_index(EXEC_COMPUTE, q, 3)) = 0.5_dp
    do k = 2, 4
       fraction(longer % primal_index(EXEC_RESIDENT, p, k)) = 0.5_dp
    end do
    fraction(longer % primal_index(EXEC_RESIDENT, q, 3)) = 0.5_dp
    fraction(longer % primal_index(EXEC_RESIDENT, q, 4)) = 1.0_dp
    deallocate(dual); allocate(dual(longer % num_dual()), source=0.0_dp)
    call longer % kkt(fraction, dual, stationarity, infeasibility, dual_infeasibility, complementarity)
    operands = 0; operands(q) = ibset(0, p - 1)
    cost(p) = wp; cost(q) = wq
    value = costs % preparation + least_cost(operands, ibset(0, q - 1), cost, [1.0_dp, 1.0_dp], [0.0_dp, 0.0_dp], &
         100.0_dp, 3)
    call close(value, costs % preparation + wp + wq, 'the global integral optimum of the chain with K = 3')
    call check(infeasibility < tolerance .and. longer % objective(fraction) < value - 0.25_dp, &
         'a fractional schedule satisfies every law below the integral optimum: relaxation and optimum differ')
  end subroutine

  !-------------------------------------------------------------------!
  ! At arbitrary primal and dual points of the emitted test graph with
  ! K = 3: the dual partials of L are the laws, its primal partials the
  ! stationarity, from their definitions; the symbolic partials of a
  ! density; the Taylor coefficients against the reverse gradient, and
  ! the forward/transpose dot identity of the law Jacobian
  !-------------------------------------------------------------------!
  subroutine check_derivatives()
    type(execution_costs) :: costs
    type(execution_lagrangian) :: gamma
    type(expression) :: item_density, law
    real(dp), allocatable :: primal(:), dual(:), primal_direction(:), dual_direction(:)
    real(dp), allocatable :: along_primal(:), laws(:), expected_primal(:), expected_laws(:)
    real(dp), allocatable :: moved_laws(:), along_dual_direction(:), along_zero(:), zeros(:)
    integer, allocatable :: covered(:)
    real(dp) :: value, taylor_value, along_p, along_d, mixed, w(5), m(5), s(5), tuple(0:14), z(3), total
    integer :: a, b, c, e, t, i, j, k, v, n, steps, items(5), parents(5), children(5)
    integer(int64) :: ic, ih, id, ed
    costs = chain_costs(5.0_dp); costs % output_write = 2.0_dp; costs % reserved = 0.5_dp
    steps = 3
    gamma = execution_lagrangian(chain_graph(), [4], [0], costs, emitted=[.true.], events=steps)
    a = gamma % instruction(1); b = gamma % instruction(2); c = gamma % instruction(3)
    e = gamma % instruction(4); t = gamma % token(1)
    n = gamma % num_items()
    items = [a, b, c, e, t]
    w(items) = [1.5_dp, 20.5_dp, 20.5_dp, 5.0_dp, 2.5_dp]
    m(items) = [1.0_dp, 1.0_dp, 1.0_dp, 1.0_dp, 0.0_dp]
    s(items) = [0.0_dp, 2.0_dp, 2.0_dp, 0.0_dp, 0.0_dp]
    parents = [a, b, c, a, e]; children = [b, c, e, e, t]
    allocate(primal(gamma % num_primal()), primal_direction(gamma % num_primal()), along_primal(gamma % num_primal()))
    allocate(dual(gamma % num_dual()), dual_direction(gamma % num_dual()), laws(gamma % num_dual()))
    allocate(expected_laws(gamma % num_dual()), source=0.0_dp)
    allocate(covered(gamma % num_dual()), source=0)
    do j = 1, size(primal)
       primal(j) = 0.5_dp + 0.4_dp*sin(1.3_dp*j); primal_direction(j) = sin(0.37_dp*j + 1.1_dp)
    end do
    do j = 1, size(dual)
       dual(j) = cos(0.7_dp*j + 0.2_dp); dual_direction(j) = cos(1.9_dp*j)
    end do
    call gamma % evaluate(primal, dual, value, along_primal, laws)

    ! the laws from their definitions, each dual unknown once
    do k = 1, steps
       total = 0.0_dp
       do i = 1, n
          call expect(EXEC_LAW_TRANSITION, i, k, EXEC_COMPUTE, at(EXEC_RESIDENT, i, k + 1) - at(EXEC_RESIDENT, i, k) &
               - at(EXEC_COMPUTE, i, k) + at(EXEC_DISCARD, i, k))
          call expect(EXEC_LAW_EXCLUSION, i, k, EXEC_COMPUTE, at(EXEC_COMPUTE, i, k) + at(EXEC_RESIDENT, i, k) - 1)
          call expect(EXEC_LAW_DISCARD, i, k, EXEC_COMPUTE, at(EXEC_DISCARD, i, k) - at(EXEC_RESIDENT, i, k))
          do v = EXEC_COMPUTE, EXEC_DISCARD
             call expect(EXEC_LAW_LOWER, i, k, v, -at(v, i, k))
             call expect(EXEC_LAW_UPPER, i, k, v, at(v, i, k) - 1)
          end do
          total = total + m(i)*at(EXEC_RESIDENT, i, k) + (m(i) + s(i))*at(EXEC_COMPUTE, i, k)
       end do
       do j = 1, size(parents)
          call expect(EXEC_LAW_DEPENDENCY, gamma % edge(parents(j), children(j)), k, EXEC_COMPUTE, &
               at(EXEC_COMPUTE, children(j), k) - at(EXEC_RESIDENT, parents(j), k))
       end do
       call expect(EXEC_LAW_SERIAL, 0, k, EXEC_COMPUTE, sum([(at(EXEC_COMPUTE, i, k), i = 1, n)]) - 1)
       call expect(EXEC_LAW_MEMORY, 0, k, EXEC_COMPUTE, costs % reserved + total - costs % capacity)
    end do
    do i = 1, n
       call expect(EXEC_LAW_INITIAL, i, 1, EXEC_COMPUTE, at(EXEC_RESIDENT, i, 1))
       call expect(EXEC_LAW_LOWER, i, steps + 1, EXEC_RESIDENT, -at(EXEC_RESIDENT, i, steps + 1))
       call expect(EXEC_LAW_UPPER, i, steps + 1, EXEC_RESIDENT, at(EXEC_RESIDENT, i, steps + 1) - 1)
    end do
    call expect(EXEC_LAW_FINAL, t, 1, EXEC_COMPUTE, at(EXEC_RESIDENT, t, steps + 1) - 1)
    call expect(EXEC_LAW_MEMORY, 0, 0, EXEC_COMPUTE, costs % reserved - costs % capacity)
    call check(all(covered == 1), 'one dual unknown per law: none lost, none shared')
    call check(maxval(abs(laws - expected_laws)) < tolerance, 'the partial of L in each dual unknown is its law')

    ! the stationarity from its definition
    allocate(expected_primal(size(primal)), source=0.0_dp)
    do k = 1, steps
       do i = 1, n
          ic = gamma % primal_index(EXEC_COMPUTE, i, k)
          ih = gamma % primal_index(EXEC_RESIDENT, i, k)
          id = gamma % primal_index(EXEC_DISCARD, i, k)
          expected_primal(ic) = w(i) - mult(EXEC_LAW_TRANSITION, i, k) + mult(EXEC_LAW_EXCLUSION, i, k) &
               + mult(EXEC_LAW_SERIAL, 0, k) + (m(i) + s(i))*mult(EXEC_LAW_MEMORY, 0, k) &
               - mult(EXEC_LAW_LOWER, i, k, EXEC_COMPUTE) + mult(EXEC_LAW_UPPER, i, k, EXEC_COMPUTE)
          expected_primal(ih) = -mult(EXEC_LAW_TRANSITION, i, k) + mult(EXEC_LAW_EXCLUSION, i, k) &
               - mult(EXEC_LAW_DISCARD, i, k) + m(i)*mult(EXEC_LAW_MEMORY, 0, k) &
               - mult(EXEC_LAW_LOWER, i, k, EXEC_RESIDENT) + mult(EXEC_LAW_UPPER, i, k, EXEC_RESIDENT)
          if (k > 1) expected_primal(ih) = expected_primal(ih) + mult(EXEC_LAW_TRANSITION, i, k - 1)
          if (k == 1) expected_primal(ih) = expected_primal(ih) + mult(EXEC_LAW_INITIAL, i, 1)
          expected_primal(id) = mult(EXEC_LAW_TRANSITION, i, k) + mult(EXEC_LAW_DISCARD, i, k) &
               - mult(EXEC_LAW_LOWER, i, k, EXEC_DISCARD) + mult(EXEC_LAW_UPPER, i, k, EXEC_DISCARD)
       end do
       do j = 1, size(parents)
          ed = gamma % edge(parents(j), children(j))
          ic = gamma % primal_index(EXEC_COMPUTE, children(j), k)
          ih = gamma % primal_index(EXEC_RESIDENT, parents(j), k)
          expected_primal(ic) = expected_primal(ic) + mult(EXEC_LAW_DEPENDENCY, int(ed), k)
          expected_primal(ih) = expected_primal(ih) - mult(EXEC_LAW_DEPENDENCY, int(ed), k)
       end do
    end do
    do i = 1, n
       ih = gamma % primal_index(EXEC_RESIDENT, i, steps + 1)
       expected_primal(ih) = mult(EXEC_LAW_TRANSITION, i, steps) - mult(EXEC_LAW_LOWER, i, steps + 1, EXEC_RESIDENT) &
            + mult(EXEC_LAW_UPPER, i, steps + 1, EXEC_RESIDENT)
       if (i == t) expected_primal(ih) = expected_primal(ih) + mult(EXEC_LAW_FINAL, t, 1)
    end do
    call check(maxval(abs(along_primal - expected_primal)) < tolerance, &
         'the reverse-kernel partials of L in the schedule are the analytic stationarity')

    ! the symbolic partials of the item density (partial_derivative)
    item_density = gamma % density(EXEC_DENSITY_ITEM)
    tuple = [(0.3_dp + 0.1_dp*j, j = 0, 14)]; z = [2.0_dp, 1.5_dp, 3.5_dp]
    law = on_domain(partial_derivative(item_density, 5, 0), item_density)
    call close(law % value_on(tuple, z), tuple(3) - tuple(1) - tuple(0) + tuple(2), &
         'the symbolic partial of the item density in its transition dual is the transition law')
    law = on_domain(partial_derivative(item_density, 15, 0), item_density)
    call close(law % value_on(tuple, z), z(2)*tuple(1) + z(3)*tuple(0), &
         'the symbolic partial in the memory dual is the item''s share of the memory law')
    law = on_domain(partial_derivative(item_density, 1, 0), item_density)
    call close(law % value_on(tuple, z), z(1) - tuple(4) + tuple(5) - tuple(7) + tuple(8) + tuple(13) &
         + z(3)*tuple(14), 'the symbolic partial in the compute variable is its share of the stationarity')

    ! the Taylor kernel and the forward/transpose dot identity
    call gamma % taylor(primal, dual, primal_direction, dual_direction, taylor_value, along_p, along_d, mixed)
    call close(taylor_value, value, 'the Taylor and reverse kernels evaluate one L')
    call close(along_p, dot_product(along_primal, primal_direction), &
         'the forward derivative of L in the schedule is the reverse gradient along it')
    call close(along_d, dot_product(laws, dual_direction), 'the forward derivative of L in the duals is the laws along it')
    allocate(moved_laws(size(dual)), along_dual_direction(size(primal)), along_zero(size(primal)))
    allocate(zeros(size(dual)), source=0.0_dp)
    call gamma % evaluate(primal + primal_direction, dual, total, dual_gradient=moved_laws)
    call gamma % evaluate(primal, dual_direction, total, primal_gradient=along_dual_direction)
    call gamma % evaluate(primal, zeros, total, primal_gradient=along_zero)
    call close(mixed, dot_product(dual_direction, moved_laws - laws), &
         'the mixed Taylor coefficient is the forward action of the law Jacobian')
    call close(dot_product(dual_direction, moved_laws - laws), dot_product(along_dual_direction - along_zero, &
         primal_direction), 'forward/transpose dot identity of the law Jacobian')
  contains
    real(dp) function at(variable, item, event)
      integer, intent(in) :: variable, item, event
      at = primal(gamma % primal_index(variable, item, event))
    end function
    real(dp) function mult(law, row, event, variable)
      integer, intent(in) :: law, row, event
      integer, intent(in), optional :: variable
      mult = dual(gamma % dual_index(law, row, event, variable))
    end function
    subroutine expect(law, row, event, variable, expected)
      integer, intent(in) :: law, row, event, variable
      real(dp), intent(in) :: expected
      integer(int64) :: j
      j = gamma % dual_index(law, row, event, variable)
      covered(j) = covered(j) + 1
      expected_laws(j) = expected
    end subroutine
  end subroutine

  !-------------------------------------------------------------------!
  ! A plan of three outputs: R_1 = q_1 q_2 + q_1, its non-factorable
  ! stationarity in lambda_1, and log(q_1), masked out. Selection masks,
  ! distinct multiplier contexts, the reference CPU schedule and its
  ! retention, and no pruning of a numerically zero term.
  !-------------------------------------------------------------------!
  subroutine check_selection_and_contexts()
    type(expression) :: q1, q2, raw, lagrangian, stationary, guarded, zeroed
    type(execution_plan) :: parts(3), plan, zero_plan
    type(execution_vertex), allocatable :: nodes(:)
    type(execution_costs) :: costs
    type(execution_lagrangian) :: gamma, values_only, everything, pruned
    type(execution_audit) :: report, residual
    integer, allocatable :: order(:)
    integer :: i, v_raw, n0, n1, raw_value, raw_varied, leaf
    q1 = unknown(1); q2 = unknown(2)
    raw = q1*q2 + q1
    lagrangian = multiplier(1)*raw + multiplier(1)*raw*raw
    stationary = euler_lagrange(lagrangian, 1)
    guarded = on_domain(log(q1), raw)
    parts(1) = raw % execution(); parts(2) = stationary % execution(); parts(3) = guarded % execution()
    plan = execution_plan(parts)
    gamma = execution_lagrangian(plan, costs, selected=[.true., .true., .false.])
    v_raw = plan % output(1)
    raw_value = gamma % instruction(v_raw, 0); raw_varied = gamma % instruction(v_raw, 1)
    call check(plan % varied_multiplier(2) == 1 .and. gamma % instruction(plan % output(3)) == 0, &
         'a masked output''s law has no item: it is never computed')
    call check(raw_value > 0 .and. raw_varied > 0 .and. raw_value /= raw_varied, &
         'one vertex in two multiplier contexts is two items')
    n0 = count([(gamma % item_context(i) == 0, i = 1, gamma % num_items())])
    n1 = gamma % num_items() - n0
    report = gamma % audit(cpu_schedule(gamma))
    call check(report % feasible .and. report % recomputes == 0 .and. report % computes == gamma % num_items() &
         .and. report % discards == 0, &
         'the reference CPU forward schedule computes each item once and retains every value for the reverse sweep')
    call close(report % final_memory, real(n0 + 2*n1, dp), 'a varied pass stores a value and its multiplier partial')
    residual = gamma % audit(cpu_schedule(gamma, EXEC_RETAIN_RESIDUAL))
    call check(residual % feasible .and. residual % discards > 0 .and. residual % peak_memory <= report % peak_memory, &
         'a residual-only caller may discard each value after its last read')
    call close(residual % objective, report % objective, 'retention costs nothing in G')
    call close(residual % final_memory, 3.0_dp, 'a residual-only caller ends with the demanded roots alone')
    order = [pack([(i, i = 1, gamma % num_items())], [(gamma % item_context(i) == 0, i = 1, gamma % num_items())]), &
         raw_varied]
    report = gamma % audit(execution_schedule(size(order), [(i, i = 1, size(order))], order, none, none))
    call check(.not. report % feasible .and. report % first_law == EXEC_LAW_DEPENDENCY .and. &
         report % first_item == raw_varied, 'a value-pass item does not stand in for a varied-pass operand')
    values_only = execution_lagrangian(plan, costs, selected=[.true., .false., .false.])
    everything = execution_lagrangian(plan, costs)
    call check(values_only % instruction(v_raw, 1) == 0 .and. everything % instruction(plan % output(3)) > 0, &
         'the selection mask decides Gamma')
    ! no numeric-zero pruning: 0 q_1 + q_2 keeps its product
    zeroed = constant(0.0_dp)*q1 + q2
    zero_plan = zeroed % execution()
    pruned = execution_lagrangian(zero_plan, costs)
    nodes = zero_plan % vertices()
    leaf = 0
    do i = 1, size(nodes)
       if (nodes(i) % kind == EXEC_VERTEX_LEAF .and. nodes(i) % component == 1) leaf = i
    end do
    call check(leaf > 0 .and. pruned % num_items() == zero_plan % num_vertices(), &
         'a product with a zero constant keeps its operands in Gamma')
    report = pruned % audit(execution_schedule(2, [1, 2], [pruned % instruction(leaf), &
         pruned % instruction(zero_plan % output())], none, none))
    call check(report % first_law == EXEC_LAW_DEPENDENCY, 'skipping a term whose value is zero violates the dependency law')
  end subroutine

  ! Event boundaries and counts remain meaningful for empty and large
  ! graphs, without evaluating or allocating a dense large model.
  subroutine check_boundary_and_counts()
    type(execution_vertex), allocatable :: nodes(:)
    type(execution_costs) :: costs
    type(execution_lagrangian) :: gamma
    type(execution_audit) :: report
    real(dp), allocatable :: primal(:), dual(:)
    real(dp) :: stationarity, infeasibility, dual_infeasibility, complementarity
    integer :: i
    allocate(nodes(1))
    nodes(1) = execution_vertex(EXEC_VERTEX_LEAF, 0, 0, EXEC_ARGUMENT_STATE, 1, 0, 0, 0.0_dp)
    costs % capacity = 2.0_dp; costs % reserved = 3.0_dp
    gamma = execution_lagrangian(nodes, [1], [0], costs, selected=[.false.], events=0)
    primal = gamma % primal_point(execution_schedule(0, none, none, none, none))
    allocate(dual(gamma % num_dual()), source=0.0_dp)
    call gamma % kkt(primal, dual, stationarity, infeasibility, dual_infeasibility, complementarity)
    call close(infeasibility, 1.0_dp, 'reserved capacity is a symbolic law even with no events or selected outputs')
    costs = execution_costs()
    gamma = execution_lagrangian(nodes, [1], [0], costs, events=1)
    call check(gamma % dual_index(EXEC_LAW_FINAL, 0) == 0_int64 .and. &
         gamma % dual_index(EXEC_LAW_TRANSITION, 2, 1) == 0_int64 .and. &
         gamma % dual_index(EXEC_LAW_LOWER, 1, 2, EXEC_COMPUTE) == 0_int64, &
         'a nonexistent law cannot alias a neighbouring multiplier')
    report = gamma % audit(execution_schedule(2, [1], [1], none, none))
    call check(.not. report % feasible .and. report % first_law == EXEC_LAW_HORIZON, &
         'a schedule cannot exceed the fixed event horizon of its model')
    primal = gamma % primal_point(cpu_schedule(gamma))
    deallocate(dual); allocate(dual(gamma % num_dual()), source=1.0_dp)
    call gamma % kkt(primal, dual, stationarity, infeasibility, dual_infeasibility, complementarity)
    call close(infeasibility, 0.0_dp, 'the derived unlimited-capacity bound admits the feasible schedule')
    call close(complementarity, 1.0_dp, 'the default capacity gives finite laws for nonzero duals')
    gamma = execution_lagrangian(nodes, [1], [0], costs, events=0)
    primal = gamma % primal_point(execution_schedule(0, none, none, none, none))
    deallocate(dual); allocate(dual(gamma % num_dual()), source=0.0_dp)
    call gamma % kkt(primal, dual, stationarity, infeasibility, dual_infeasibility, complementarity)
    call close(infeasibility, 1.0_dp, 'zero events cannot produce a demanded output from an empty store')
    deallocate(nodes)
    allocate(nodes(50000))
    nodes(1) = execution_vertex(EXEC_VERTEX_LEAF, 0, 0, EXEC_ARGUMENT_STATE, 1, 0, 0, 0.0_dp)
    do i = 2, size(nodes)
       nodes(i) = execution_vertex(EXEC_VERTEX_FUNCTION, i - 1, 0, 0, 0, EXEC_SINE, 0, 0.0_dp)
    end do
    gamma = execution_lagrangian(nodes, [size(nodes)], [0], costs)
    call check(gamma % num_primal() == 50000_int64*(3_int64*50000 + 1), &
         'time-expanded counts exceed 32-bit integers without overflow or dense allocation')
    report = gamma % audit(cpu_schedule(gamma))
    call check(report % feasible .and. report % computes == 50000, &
         'the streamed large-graph audit accepts an unlimited capacity without floating-point overflow')
  end subroutine

  !===================================================================!
  ! Fixtures and helpers
  !===================================================================!

  function chain_graph() result(nodes)
    type(execution_vertex) :: nodes(4)
    nodes(1) = execution_vertex(EXEC_VERTEX_LEAF, 0, 0, EXEC_ARGUMENT_STATE, 1, 0, 0, 0.0_dp)
    nodes(2) = execution_vertex(EXEC_VERTEX_FUNCTION, 1, 0, 0, 0, EXEC_SINE, 0, 0.0_dp)
    nodes(3) = execution_vertex(EXEC_VERTEX_FUNCTION, 2, 0, 0, 0, EXEC_EXPONENTIAL, 0, 0.0_dp)
    nodes(4) = execution_vertex(EXEC_VERTEX_PRODUCT, 3, 1, 0, 0, 0, 0, 0.0_dp)
  end function

  function chain_costs(capacity) result(costs)
    real(dp), intent(in) :: capacity
    type(execution_costs) :: costs
    costs % cost_unit = 'cycle'; costs % memory_unit = 'word'
    costs % instruction = 1.0_dp
    costs % instruction(EXEC_VERTEX_FUNCTION) = 20.0_dp
    costs % instruction(EXEC_VERTEX_PRODUCT) = 4.0_dp
    costs % operand_read = 0.5_dp
    costs % scratch(EXEC_VERTEX_FUNCTION) = 2.0_dp
    costs % capacity = capacity
  end function

  ! A feasible schedule: the audit and the time-expanded laws agree, and
  ! G by the expression densities equals the streamed G
  subroutine replay(gamma, schedule, expected, label)
    type(execution_lagrangian), intent(in) :: gamma
    type(execution_schedule), intent(in) :: schedule
    real(dp), intent(in) :: expected
    character(len=*), intent(in) :: label
    type(execution_audit) :: report
    real(dp), allocatable :: primal(:), dual(:)
    real(dp) :: stationarity, infeasibility, dual_infeasibility, complementarity
    report = gamma % audit(schedule)
    primal = gamma % primal_point(schedule)
    allocate(dual(gamma % num_dual()), source=0.0_dp)
    call gamma % kkt(primal, dual, stationarity, infeasibility, dual_infeasibility, complementarity)
    call check(report % feasible .and. infeasibility < tolerance, 'replay satisfies every law: '//label)
    call close(report % objective, expected, 'streamed G: '//label)
    call close(gamma % objective(primal), report % objective, 'G of the densities equals the streamed G: '//label)
  end subroutine

  ! An infeasible schedule: the audit's first violation, and the
  ! time-expanded laws violated (no variable exists outside Gamma)
  subroutine violates(gamma, schedule, law, event, item, label)
    type(execution_lagrangian), intent(in) :: gamma
    type(execution_schedule), intent(in) :: schedule
    integer, intent(in) :: law, event, item
    character(len=*), intent(in) :: label
    type(execution_audit) :: report
    real(dp), allocatable :: primal(:), dual(:)
    real(dp) :: stationarity, infeasibility, dual_infeasibility, complementarity
    report = gamma % audit(schedule)
    call check(.not. report % feasible .and. report % violations(law) > 0 .and. report % first_law == law .and. &
         report % first_event == event .and. report % first_item == item, 'audit refuses '//label)
    if (law == EXEC_LAW_SELECTION) return
    primal = gamma % primal_point(schedule)
    allocate(dual(gamma % num_dual()), source=0.0_dp)
    call gamma % kkt(primal, dual, stationarity, infeasibility, dual_infeasibility, complementarity)
    call check(infeasibility > 0.25_dp, 'the time-expanded laws refuse '//label)
  end subroutine

  !-------------------------------------------------------------------!
  ! The least G - C_prep of a schedule of at most `events` events ending
  ! with every demanded item resident, by exhaustive dynamic programming
  ! over resident sets: an event computes at most one item that is not
  ! resident, whose operands are, within the capacity during the event,
  ! then discards any values resident before it. huge if none exists.
  !-------------------------------------------------------------------!
  function least_cost(operands, demanded, cost, memory, scratch, capacity, events) result(minimum_cost)
    integer, intent(in) :: operands(:), demanded, events
    real(dp), intent(in) :: cost(:), memory(:), scratch(:), capacity
    real(dp) :: minimum_cost
    real(dp), allocatable :: reach(:), next(:)
    real(dp) :: resident_memory, accumulated_cost
    integer :: n, k, set, i, gone, retained
    n = size(operands)
    allocate(reach(0:2**n - 1), next(0:2**n - 1))
    reach = huge(1.0_dp); reach(0) = 0.0_dp
    minimum_cost = huge(1.0_dp)
    do k = 1, events
       next = huge(1.0_dp)
       do set = 0, 2**n - 1
          if (reach(set) == huge(1.0_dp)) cycle
          resident_memory = 0.0_dp
          do i = 1, n
             if (btest(set, i - 1)) resident_memory = resident_memory + memory(i)
          end do
          do i = 0, n
             accumulated_cost = reach(set)
             if (i > 0) then
                if (btest(set, i - 1)) cycle
                if (iand(operands(i), set) /= operands(i)) cycle
                if (resident_memory + memory(i) + scratch(i) > capacity) cycle
                accumulated_cost = accumulated_cost + cost(i)
             end if
             gone = set
             do
                retained = ieor(set, gone)
                if (i > 0) retained = ibset(retained, i - 1)
                next(retained) = min(next(retained), accumulated_cost)
                if (gone == 0) exit
                gone = iand(gone - 1, set)
             end do
          end do
       end do
       reach = next
       do set = 0, 2**n - 1
          if (iand(set, demanded) == demanded) minimum_cost = min(minimum_cost, reach(set))
       end do
    end do
  end function

  subroutine close(actual, expected, label)
    real(dp), intent(in) :: actual, expected
    character(len=*), intent(in) :: label
    call check(abs(actual - expected) <= tolerance*max(1.0_dp, abs(expected)), label)
    if (.not. abs(actual - expected) <= tolerance*max(1.0_dp, abs(expected))) print *, '  actual/expected:', actual, expected
  end subroutine

  subroutine check(satisfied, label)
    logical, intent(in) :: satisfied
    character(len=*), intent(in) :: label
    if (satisfied) then
       print *, 'PASS: ', label
    else
       failures = failures + 1
       print *, 'FAIL: ', label
    end if
  end subroutine

end module execution_lagrangian_propositions
