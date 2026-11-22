! Propositions of the linearization of a prepared plan. The derivative
! of a plan is an ordinary plan: the CPU backend evaluates it to the
! original values, and the partials accumulated over its edges equal the
! analytic partials, the CPU backend's per-output reverse partials and,
! through its Taylor terms, the higher derivatives of the original plan.
!
! Symbols: q the state tuple (q_0, q_1), z the design, x the coordinate,
! lambda_k a varied multiplier, R_j output j. The laws, s = q_0 q_1 +
! sin q_0:
!
!      R_1 = s^2 + z q_1             R_4 = q_0/q_1 + q_1^3 + sqrt(q_1) + cos q_0
!      R_2 = exp(s) - x q_0          R_5 = log(q_0) q_1^1.5 + max(0, q_0 - 0.1)
!      R_3 = s                       R_6 = H(x) q_1 + 2.5
module execution_derivative_propositions
  use util_precision, only : dp
  use operation_expression, only : expression, unknown, design, coordinate, multiplier, on_domain, euler_lagrange
  use operation_expression, only : operator(+), operator(-), operator(*), operator(/), operator(**)
  use operation_expression, only : sin, cos, exp, log, sqrt, max, heaviside
  use operation_execution, only : execution_plan, execution_vertex, execution_workspace, cpu_backend, evaluate_vertices
  use operation_execution, only : EXEC_VERTEX_LEAF, EXEC_VERTEX_PRODUCT, EXEC_VERTEX_DIFFERENCE, EXEC_VERTEX_SUM
  use operation_execution, only : EXEC_VERTEX_FUNCTION, EXEC_UNIT_STEP
  use operation_execution, only : EXEC_ARGUMENT_STATE, EXEC_ARGUMENT_DESIGN, EXEC_ARGUMENT_MULTIPLIER
  use operation_execution, only : EXEC_ARGUMENT_COORDINATE
  use operation_execution_derivative, only : execution_linearization, linearization_workspace
  use util_derivative_terms, only : derivative_terms, mixed_partial
  implicit none
  private
  public :: check_execution_derivative
  integer, parameter :: outputs = 6
  real(dp), parameter :: tolerance = 1.e-11_dp
  real(dp), parameter :: point(0:1) = [0.7_dp, 1.2_dp], design_value(1) = [0.4_dp], position(1) = [0.3_dp]
  real(dp), parameter :: state_direction(0:1) = [0.3_dp, -0.7_dp], second_direction(0:1) = [-0.2_dp, 0.5_dp]
  real(dp), parameter :: design_direction(1) = [0.2_dp], position_direction(1) = [-0.4_dp]
  real(dp), parameter :: weights(outputs) = [0.5_dp, -1.0_dp, 0.25_dp, 2.0_dp, -0.3_dp, 0.7_dp]
  integer :: failures = 0
contains

  subroutine check_execution_derivative(num_failures)
    integer, intent(inout) :: num_failures
    failures = 0
    call check_value_partials()
    call check_actions()
    call check_selection_and_inputs()
    call check_varied_multipliers()
    call check_fallback()
    call check_emitted_jacobian()
    call check_backend_and_schedule()
    call check_singular_partials()
    call check_original_reads()
    num_failures = num_failures + failures
    if (failures == 0) print *, 'ALL EXECUTION DERIVATIVE PROPOSITIONS ARE TRUE'
  end subroutine

  !-------------------------------------------------------------------!
  ! Values bit for bit, partials in q, z and x equal to the analytic
  ! partials and to gradient_of_output, by a copy of the linearization
  !-------------------------------------------------------------------!
  subroutine check_value_partials()
    type(expression) :: residuals(outputs)
    type(execution_plan) :: shared, extended
    type(execution_linearization) :: lin, copied
    type(linearization_workspace) :: work
    type(execution_workspace) :: reference
    type(cpu_backend) :: cpu
    real(dp) :: values(outputs), cpu_values(outputs), extended_values(outputs)
    real(dp) :: exact_values(outputs), jq(outputs,0:1), jz(outputs), jx(outputs)
    real(dp) :: g(0:1), dg(1), xg(1), rg(0:1), rdg(1), rxg(1), value, reference_value
    integer :: o, c

    call residual_laws(residuals, shared)
    lin = execution_linearization(shared)
    call check(lin % num_outputs() == outputs .and. all([(lin % supported(o), o = 1, outputs)]), &
         'every output of a plan without a varied multiplier is linearized')
    call check(lin % num_lowered() == shared % num_vertices(), 'value outputs need no tangent vertex')
    extended = lin % extended_plan()
    call check(extended % num_outputs() == outputs .and. extended % num_vertices() > shared % num_vertices() .and. &
         lin % num_edges() > 0, 'the partials extend the plan by ordinary vertices')
    call check(all([(extended % output(o) == shared % output(o) .and. extended % varied_multiplier(o) == 0, &
         o = 1, outputs)]), 'each output of the extended plan is the vertex of the original output')
    call exact(point, design_value(1), position(1), exact_values, jq, jz, jx)
    call cpu % evaluate_outputs(extended, point, design_value, reference, extended_values, position)
    call cpu % evaluate_outputs(shared, point, design_value, reference, cpu_values, position)
    call check(all(extended_values == cpu_values), 'the CPU backend evaluates the extended plan to the original values')
    call lin % evaluate(work, point, design_value, values, position)
    call check(all(values == cpu_values), 'the linearization evaluates the original values by the same instructions')
    do o = 1, outputs
       call close(values(o), exact_values(o), 'the value of each output')
    end do
    copied = lin
    do o = 1, outputs
       g = 0.0_dp; rg = 0.0_dp
       call copied % gradient(work, o, value, g, dg, xg)
       call cpu % gradient_of_output(shared, o, reference, reference_value, rg, rdg, rxg)
       call check(value == values(o), 'a gradient returns the value evaluated')
       do c = 0, 1
          call close(g(c), jq(o,c), 'the partial in the state, by a copy of the linearization')
          call close(g(c), rg(c), 'the partial in the state equals gradient_of_output')
       end do
       call close(dg(1), jz(o), 'the partial in the design')
       call close(dg(1), rdg(1), 'the partial in the design equals gradient_of_output')
       call close(xg(1), jx(o), 'the partial in the coordinate')
       call close(xg(1), rxg(1), 'the partial in the coordinate equals gradient_of_output')
    end do
  end subroutine

  !-------------------------------------------------------------------!
  ! J d and J^T w over every output: analytic, dual, and the first
  ! Taylor term of the CPU kernel
  !-------------------------------------------------------------------!
  subroutine check_actions()
    type(expression) :: residuals(outputs)
    type(execution_plan) :: shared
    type(execution_linearization) :: lin
    type(linearization_workspace) :: work
    type(execution_workspace) :: reference
    type(cpu_backend) :: cpu
    type(derivative_terms) :: qj(0:1), zj(1), results(outputs)
    real(dp) :: values(outputs), actions(outputs), exact_values(outputs), jq(outputs,0:1), jz(outputs), jx(outputs)
    real(dp) :: state_adjoint(0:1), design_adjoint(1), position_adjoint(1), expected
    integer :: o, c

    call residual_laws(residuals, shared)
    lin = execution_linearization(shared)
    call exact(point, design_value(1), position(1), exact_values, jq, jz, jx)
    call lin % evaluate(work, point, design_value, values, position)
    actions = 0.0_dp
    call lin % forward_action(work, state_direction, actions, design_direction, position_direction)
    do o = 1, outputs
       expected = dot_product(jq(o,:), state_direction) + jz(o)*design_direction(1) + jx(o)*position_direction(1)
       call close(actions(o), expected, 'the forward action is the partials times the directions')
    end do
    call lin % transpose_action(work, weights, state_adjoint, design_adjoint, position_adjoint)
    do c = 0, 1
       call close(state_adjoint(c), dot_product(weights, jq(:,c)), 'the transpose action in the state')
    end do
    call close(design_adjoint(1), dot_product(weights, jz), 'the transpose action in the design')
    call close(position_adjoint(1), dot_product(weights, jx), 'the transpose action in the coordinate')
    call close(dot_product(weights, actions), dot_product(state_adjoint, state_direction) + &
         design_adjoint(1)*design_direction(1) + position_adjoint(1)*position_direction(1), &
         'the forward and transpose actions are dual')
    ! the first-order Taylor terms of the CPU kernel, the coordinate
    ! not a direction there; the steps of R_5 and R_6 are not selected
    do c = 0, 1
       qj(c) = derivative_terms(point(c), 1)
       call qj(c) % set_direction(1, state_direction(c))
    end do
    zj(1) = derivative_terms(design_value(1), 1)
    call zj(1) % set_direction(1, design_direction(1))
    call cpu % terms_of_outputs(shared, qj, zj, reference, results, position, &
         selected=[.true., .true., .true., .true., .false., .false.])
    do o = 1, 4
       call close(actions(o) - jx(o)*position_direction(1), mixed_partial(results(o)), &
            'the forward action equals the first Taylor term of the CPU kernel')
    end do
  end subroutine

  !-------------------------------------------------------------------!
  ! A selection evaluates nothing of the outputs not selected: none
  ! reads the absent coordinate, and log q_0 is not formed at q_0 < 0.
  ! New inputs give new partials.
  !-------------------------------------------------------------------!
  subroutine check_selection_and_inputs()
    type(expression) :: residuals(outputs)
    type(execution_plan) :: shared
    type(execution_linearization) :: lin
    type(linearization_workspace) :: work
    real(dp) :: values(outputs), actions(outputs), exact_values(outputs), jq(outputs,0:1), jz(outputs), jx(outputs)
    real(dp) :: g(0:1), q(0:1), z(1), x(1), value
    integer :: o, c

    call residual_laws(residuals, shared)
    lin = execution_linearization(shared)
    call exact(point, design_value(1), position(1), exact_values, jq, jz, jx)
    values = -99.0_dp
    call lin % evaluate(work, point, design_value, values, selected=[.true., .false., .true., .true., .true., .false.])
    call check(values(2) == -99.0_dp .and. values(6) == -99.0_dp, &
         'outputs not selected retain their entries; without a position none reading x is evaluated')
    do o = 1, 5
       if (o == 2) cycle
       call close(values(o), exact_values(o), 'a selected value without a position')
    end do
    g = 0.0_dp
    call lin % gradient(work, 4, value, g)
    call close(g(0), jq(4,0), 'a selected partial without a position')
    call close(g(1), jq(4,1), 'a selected partial without a position')
    actions = -5.0_dp
    call lin % forward_action(work, state_direction, actions)
    call check(actions(2) == -5.0_dp .and. actions(6) == -5.0_dp, 'the forward action is formed only for evaluated outputs')
    call close(actions(1), dot_product(jq(1,:), state_direction), 'the forward action of a selected output')

    q = [-1.0_dp, 1.2_dp]
    call exact(q, design_value(1), position(1), exact_values, jq, jz, jx)
    values = -99.0_dp
    call lin % evaluate(work, q, design_value, values, selected=[.true., .false., .true., .true., .false., .false.])
    call check(values(5) == -99.0_dp, 'the logarithm at q_0 < 0 is not selected')
    call close(values(4), exact_values(4), 'a selected value outside the domain of another output')
    g = 0.0_dp
    call lin % gradient(work, 4, value, g)
    call close(g(0), jq(4,0), 'a selected partial outside the domain of another output')
    call close(g(1), jq(4,1), 'a selected partial outside the domain of another output')

    q = [1.1_dp, 0.6_dp]; z = [0.9_dp]; x = [-0.2_dp]
    call exact(q, z(1), x(1), exact_values, jq, jz, jx)
    call lin % evaluate(work, q, z, values, x)
    do o = 1, outputs
       g = 0.0_dp
       call lin % gradient(work, o, value, g)
       call close(value, exact_values(o), 'a value at new inputs')
       do c = 0, 1
          call close(g(c), jq(o,c), 'a partial at new inputs, not the earlier ones')
       end do
    end do
  end subroutine

  !-------------------------------------------------------------------!
  ! Stationarities of a Lagrangian that reads each multiplier twice:
  !
  !      L = lambda_1 R_1 + lambda_1^2 R_2 + lambda_2 R_2 + lambda_2 lambda_1 R_3
  !
  ! dL/dlambda_1 = R_1 and dL/dlambda_2 = R_2 at lambda = 0. Lowered,
  ! each is an output without a varied multiplier.
  !-------------------------------------------------------------------!
  subroutine check_varied_multipliers()
    type(expression) :: residuals(outputs), lagrangian, stationary(4)
    type(execution_plan) :: shared, varied, extended, plans(4)
    type(execution_linearization) :: lin
    type(linearization_workspace) :: work
    type(execution_workspace) :: reference
    type(cpu_backend) :: cpu
    real(dp) :: values(4), cpu_values(4), extended_values(4), actions(4)
    real(dp) :: exact_values(outputs), jq(outputs,0:1), jz(outputs), jx(outputs)
    real(dp) :: g(0:1), dg(1), xg(1), rg(0:1), rdg(1), rxg(1), value, reference_value
    real(dp) :: state_adjoint(0:1), design_adjoint(1), position_adjoint(1)
    integer, parameter :: rows(4) = [1, 2, 3, 1]
    integer :: o, c

    call residual_laws(residuals, shared)
    lagrangian = multiplier(1)*residuals(1) + multiplier(1)*multiplier(1)*residuals(2) &
         + multiplier(2)*residuals(2) + multiplier(2)*multiplier(1)*residuals(3)
    stationary(1) = euler_lagrange(lagrangian, 1)
    stationary(2) = euler_lagrange(lagrangian, 2)
    stationary(3) = on_domain(residuals(3), lagrangian)
    stationary(4) = euler_lagrange(lagrangian, 1)
    do o = 1, 4
       plans(o) = stationary(o) % execution()
    end do
    varied = execution_plan(plans)
    call check(varied % varied_multiplier(1) == 1 .and. varied % varied_multiplier(2) == 2 .and. &
         varied % varied_multiplier(3) == 0 .and. varied % varied_multiplier(4) == 1, &
         'the plan has two varied multipliers and a value output')
    lin = execution_linearization(varied)
    call check(all([(lin % supported(o), o = 1, 4)]), 'stationarities in varied multipliers are lowered')
    extended = lin % extended_plan()
    call check(all([(extended % varied_multiplier(o) == 0, o = 1, 4)]) .and. &
         lin % num_lowered() > varied % num_vertices(), 'lowering replaces each varied multiplier by tangent vertices')
    call exact(point, design_value(1), position(1), exact_values, jq, jz, jx)
    call cpu % evaluate_outputs(extended, point, design_value, reference, extended_values, position)
    call cpu % evaluate_outputs(varied, point, design_value, reference, cpu_values, position)
    call lin % evaluate(work, point, design_value, values, position)
    do o = 1, 4
       call close(values(o), exact_values(rows(o)), 'a lowered stationarity is the law its multiplier multiplies')
       call close(values(o), cpu_values(o), 'a lowered stationarity equals the varied evaluation of the CPU kernel')
       call close(extended_values(o), cpu_values(o), 'the CPU backend evaluates the lowered stationarities')
    end do
    do o = 1, 4
       g = 0.0_dp; rg = 0.0_dp
       call lin % gradient(work, o, value, g, dg, xg)
       call cpu % gradient_of_output(varied, o, reference, reference_value, rg, rdg, rxg)
       do c = 0, 1
          call close(g(c), jq(rows(o),c), 'the partial of a stationarity in the state')
          call close(g(c), rg(c), 'the partial of a stationarity equals the mixed reverse partial')
       end do
       call close(dg(1), rdg(1), 'the partial of a stationarity in the design equals the mixed reverse partial')
       call close(xg(1), rxg(1), 'the partial of a stationarity in the coordinate equals the mixed reverse partial')
       call close(dg(1), jz(rows(o)), 'the partial of a stationarity in the design')
    end do
    actions = 0.0_dp
    call lin % forward_action(work, state_direction, actions, design_direction, position_direction)
    call lin % transpose_action(work, weights(1:4), state_adjoint, design_adjoint, position_adjoint)
    call close(dot_product(weights(1:4), actions), dot_product(state_adjoint, state_direction) + &
         design_adjoint(1)*design_direction(1) + position_adjoint(1)*position_direction(1), &
         'the actions of lowered stationarities are dual')
  end subroutine

  !-------------------------------------------------------------------!
  ! A tangent through a step whose argument reads lambda_1 is not
  ! lowered; that output falls back to the CPU backend, which checks
  ! the step numerically. The step here is of lambda_1 (q_0 - q_0), its
  ! partial zero at run time. Formed from vertices, since an expression
  ! refuses a step of the state or a multiplier.
  !
  !      L = lambda_1 q_0 + H(lambda_1 (q_0 - q_0)) q_0
  !      outputs: dL/dlambda_1 (fallback), L (lowered value), d(lambda_1 q_0)/dlambda_1
  !-------------------------------------------------------------------!
  subroutine check_fallback()
    type(execution_vertex) :: nodes(8)
    type(execution_plan) :: raw, extended
    type(execution_linearization) :: lin
    type(linearization_workspace) :: work
    type(execution_workspace) :: reference
    type(cpu_backend) :: cpu
    real(dp) :: q(0:0), z(1), values(3), cpu_values(3), actions(3), g(0:0), rg(0:0), value, reference_value
    real(dp) :: state_adjoint(0:0)
    integer :: o

    nodes(1) = execution_vertex(EXEC_VERTEX_LEAF, 0, 0, EXEC_ARGUMENT_STATE, 1, 0, 0, 0.0_dp)
    nodes(2) = execution_vertex(EXEC_VERTEX_LEAF, 0, 0, EXEC_ARGUMENT_MULTIPLIER, 1, 0, 0, 0.0_dp)
    nodes(3) = execution_vertex(EXEC_VERTEX_PRODUCT, 2, 1, 0, 0, 0, 0, 0.0_dp)
    nodes(4) = execution_vertex(EXEC_VERTEX_DIFFERENCE, 1, 1, 0, 0, 0, 0, 0.0_dp)
    nodes(5) = execution_vertex(EXEC_VERTEX_PRODUCT, 2, 4, 0, 0, 0, 0, 0.0_dp)
    nodes(6) = execution_vertex(EXEC_VERTEX_FUNCTION, 5, 0, 0, 0, EXEC_UNIT_STEP, 0, 0.0_dp)
    nodes(7) = execution_vertex(EXEC_VERTEX_PRODUCT, 6, 1, 0, 0, 0, 0, 0.0_dp)
    nodes(8) = execution_vertex(EXEC_VERTEX_SUM, 3, 7, 0, 0, 0, 0, 0.0_dp)
    raw = execution_plan(nodes, [8, 8, 3], [1, 0, 1], 1, 1)
    lin = execution_linearization(raw)
    call check(.not. lin % supported(1) .and. lin % supported(2) .and. lin % supported(3), &
         'only the tangent through a step of lambda_1 falls back')
    extended = lin % extended_plan()
    call check(extended % output(1) == raw % output(1) .and. extended % varied_multiplier(1) == 1 .and. &
         extended % varied_multiplier(2) == 0 .and. extended % varied_multiplier(3) == 0, &
         'a fallback output retains its vertex and selector in the extended plan')
    q = [0.8_dp]; z = [0.4_dp]
    call cpu % evaluate_outputs(raw, q, z, reference, cpu_values)
    call lin % evaluate(work, q, z, values)
    call check(values(1) == cpu_values(1), 'a fallback value is the CPU kernel''s')
    do o = 1, 3
       call close(values(o), 0.8_dp, 'each output is q_0')
    end do
    do o = 1, 3
       g = 0.0_dp; rg = 0.0_dp
       call lin % gradient(work, o, value, g)
       call close(g(0), 1.0_dp, 'each partial is one; the partial of a step is zero')
       if (o == 1) then
          call cpu % gradient_of_output(raw, o, reference, reference_value, rg)
          call check(g(0) == rg(0), 'a fallback partial is the CPU kernel''s')
       end if
    end do
    actions = 0.0_dp
    call lin % forward_action(work, [0.5_dp], actions)
    do o = 1, 3
       call close(actions(o), 0.5_dp, 'the forward action with a fallback output')
    end do
    call lin % transpose_action(work, [1.0_dp, 2.0_dp, 3.0_dp], state_adjoint)
    call close(state_adjoint(0), 6.0_dp, 'the transpose action with a fallback output')
    call close(dot_product([1.0_dp, 2.0_dp, 3.0_dp], actions), state_adjoint(0)*0.5_dp, &
         'the actions with a fallback output are dual')
  end subroutine

  !-------------------------------------------------------------------!
  ! The demanded sparse Jacobian as an ordinary plan: its pattern, its
  ! values, and its Taylor terms, the second and third derivatives of the
  ! original plan
  !-------------------------------------------------------------------!
  subroutine check_emitted_jacobian()
    type(expression) :: residuals(outputs), lagrangian, stationary(2)
    type(execution_plan) :: shared, jacobian, state_only, one_output, varied, varied_jacobian, plans(2)
    type(execution_linearization) :: lin, varied_lin
    type(linearization_workspace) :: work
    type(execution_workspace) :: reference
    type(cpu_backend) :: cpu
    type(derivative_terms) :: qj(0:1), zj(1)
    type(derivative_terms), allocatable :: results(:)
    integer, allocatable :: entry_output(:), entry_argument(:), entry_index(:), other_output(:), other_argument(:)
    integer, allocatable :: other_index(:)
    real(dp), allocatable :: entry_values(:)
    real(dp) :: exact_values(outputs), jq(outputs,0:1), jz(outputs), jx(outputs), expected, values(2), g(0:1), value
    logical, allocatable :: chosen(:)
    integer :: k, c

    call residual_laws(residuals, shared)
    lin = execution_linearization(shared)
    call lin % emitted_jacobian(jacobian, entry_output, entry_argument, entry_index, state=.true., design=.true., &
         position=.true.)
    call check(size(entry_output) == 14 .and. jacobian % num_outputs() == 14, &
         'one entry per leaf each output''s ancestry reads')
    call check(all([(jacobian % varied_multiplier(k) == 0, k = 1, size(entry_output))]), &
         'the Jacobian plan has no varied multiplier')
    call check(all(entry_output(1:3) == 1) .and. all(entry_argument(1:3) == [EXEC_ARGUMENT_STATE, EXEC_ARGUMENT_STATE, &
         EXEC_ARGUMENT_DESIGN]) .and. all(entry_index(1:3) == [0, 1, 1]), &
         'the entries of an output: the state ascending, then the design')
    call check(count(entry_output == 6) == 2 .and. any(entry_output == 6 .and. entry_argument == EXEC_ARGUMENT_COORDINATE) &
         .and. .not. any(entry_output == 6 .and. entry_argument == EXEC_ARGUMENT_STATE .and. entry_index == 0), &
         'the step of x is an entry, q_0 not read by R_6 is none')
    call exact(point, design_value(1), position(1), exact_values, jq, jz, jx)
    allocate(entry_values(size(entry_output)))
    call cpu % evaluate_outputs(jacobian, point, design_value, reference, entry_values, position)
    do k = 1, size(entry_output)
       select case (entry_argument(k))
       case (EXEC_ARGUMENT_STATE)
          expected = jq(entry_output(k), entry_index(k))
       case (EXEC_ARGUMENT_DESIGN)
          expected = jz(entry_output(k))
       case default
          expected = jx(entry_output(k))
       end select
       call close(entry_values(k), expected, 'the CPU backend evaluates each Jacobian entry')
       if (entry_output(k) == 6 .and. entry_argument(k) == EXEC_ARGUMENT_COORDINATE) &
            call check(entry_values(k) == 0.0_dp, 'the partial of a step is structurally zero')
    end do
    call lin % emitted_jacobian(state_only, other_output, other_argument, other_index)
    call check(size(other_output) == 11 .and. all(other_argument == EXEC_ARGUMENT_STATE), &
         'the state partials are demanded by default')
    call lin % emitted_jacobian(one_output, other_output, other_argument, other_index, &
         selected=[.false., .false., .false., .true., .false., .false.])
    call check(size(other_output) == 2 .and. all(other_output == 4) .and. one_output % num_outputs() == 2, &
         'a selection bounds the Jacobian plan to its outputs')

    ! Taylor terms through the Jacobian plan: the steps of R_5 and R_6
    ! and the coordinate partials, not a Taylor direction, not selected
    chosen = entry_output <= 4 .and. entry_argument /= EXEC_ARGUMENT_COORDINATE
    call compare_taylor(shared, jacobian, entry_output, entry_argument, entry_index, chosen, 1, &
         'the first Taylor term of a Jacobian entry is a second derivative of the plan')
    call compare_taylor(shared, jacobian, entry_output, entry_argument, entry_index, chosen, 2, &
         'the second Taylor term of a Jacobian entry is a third derivative of the plan')
    call compare_taylor(shared, jacobian, entry_output, entry_argument, entry_index, chosen, 3, &
         'the third Taylor term of a Jacobian entry is a fourth derivative of the plan')
    ! analytic: d/de dR_4/dq_1 (q + e d) = -d_0/q_1^2 + (2 q_0/q_1^3 + 6 q_1 - q_1^-1.5/4) d_1
    allocate(results(size(entry_output)))
    do c = 0, 1
       qj(c) = derivative_terms(point(c), 1)
       call qj(c) % set_direction(1, state_direction(c))
    end do
    zj(1) = derivative_terms(design_value(1), 1)
    call cpu % terms_of_outputs(jacobian, qj, zj, reference, results, position, &
         selected=entry_output == 4 .and. entry_argument == EXEC_ARGUMENT_STATE .and. entry_index == 1)
    k = findloc(entry_output == 4 .and. entry_argument == EXEC_ARGUMENT_STATE .and. entry_index == 1, .true., 1)
    expected = -state_direction(0)/point(1)**2 + (2*point(0)/point(1)**3 + 6*point(1) - 0.25_dp*point(1)**(-1.5_dp)) &
         *state_direction(1)
    call close(mixed_partial(results(k)), expected, 'the analytic second derivative of R_4 through its Jacobian entry')

    ! the Jacobian of lowered stationarities
    lagrangian = multiplier(1)*residuals(1) + multiplier(1)*multiplier(1)*residuals(2) &
         + multiplier(2)*residuals(2) + multiplier(2)*multiplier(1)*residuals(3)
    stationary(1) = euler_lagrange(lagrangian, 1)
    stationary(2) = euler_lagrange(lagrangian, 2)
    plans(1) = stationary(1) % execution(); plans(2) = stationary(2) % execution()
    varied = execution_plan(plans)
    varied_lin = execution_linearization(varied)
    call varied_lin % emitted_jacobian(varied_jacobian, other_output, other_argument, other_index)
    deallocate(entry_values); allocate(entry_values(size(other_output)))
    call cpu % evaluate_outputs(varied_jacobian, point, design_value, reference, entry_values, position)
    call varied_lin % evaluate(work, point, design_value, values, position)
    do k = 1, size(other_output)
       g = 0.0_dp
       call varied_lin % gradient(work, other_output(k), value, g)
       call close(entry_values(k), g(other_index(k)), 'a Jacobian entry of a stationarity equals its accumulated partial')
       call close(entry_values(k), jq(other_output(k), other_index(k)), 'a Jacobian entry of a stationarity')
    end do
    chosen = [(.true., k = 1, size(other_output))]
    call compare_taylor(varied, varied_jacobian, other_output, other_argument, other_index, chosen, 1, &
         'the Taylor term of a stationarity''s Jacobian entry is the mixed derivative of the varied plan')
  end subroutine

  !-------------------------------------------------------------------!
  ! An evaluation by a backend's evaluate_vertices, here the CPU
  ! backend, equals the default; evaluation_vertices is the schedule it
  ! evaluates: the ancestries first, each vertex once, operands first,
  ! and evaluated directly it gives the same values
  !-------------------------------------------------------------------!
  subroutine check_backend_and_schedule()
    type(expression) :: residuals(outputs)
    type(execution_plan) :: shared, extended
    type(execution_linearization) :: lin
    type(linearization_workspace) :: work, by_backend
    type(execution_workspace) :: direct
    type(cpu_backend) :: cpu
    type(execution_vertex), allocatable :: nodes(:)
    integer, allocatable :: order(:), primal(:), selected_order(:), place(:)
    real(dp) :: values(outputs), backend_values(outputs), g(0:1), gb(0:1), dg(1), dgb(1), value
    logical :: ordered
    integer :: o, t, v

    call residual_laws(residuals, shared)
    lin = execution_linearization(shared)
    call lin % evaluate(work, point, design_value, values, position)
    call lin % evaluate(by_backend, point, design_value, backend_values, position, backend=cpu)
    call check(all(values == backend_values), 'an evaluation by the CPU backend''s evaluate_vertices equals the default')
    do o = 1, outputs
       g = 0.0_dp; gb = 0.0_dp
       call lin % gradient(work, o, value, g, dg)
       call lin % gradient(by_backend, o, value, gb, dgb)
       call check(all(g == gb) .and. dg(1) == dgb(1), 'partials after an evaluation by a backend equal the default')
    end do
    order = lin % evaluation_vertices()
    primal = lin % evaluation_vertices(primal=.true.)
    call check(size(primal) > 0 .and. size(primal) < size(order) .and. all(order(:size(primal)) == primal), &
         'the schedule is the ancestries, then the partial closure')
    extended = lin % extended_plan()
    nodes = extended % vertices()
    allocate(place(size(nodes)), source=0)
    ordered = .true.
    do t = 1, size(order)
       v = order(t)
       if (place(v) /= 0) ordered = .false.
       place(v) = t
       if (nodes(v) % first > 0) ordered = ordered .and. place(nodes(v) % first) > 0
       if (nodes(v) % second > 0) ordered = ordered .and. place(nodes(v) % second) > 0
    end do
    call check(ordered, 'the schedule names each vertex once, after its operands')
    call evaluate_vertices(extended, point, design_value, direct, order, position)
    call check(all([(direct % vertex_value(extended % output(o)) == values(o), o = 1, outputs)]), &
         'the schedule evaluated directly gives the values of evaluate')
    selected_order = lin % evaluation_vertices(selected=[.true., .false., .true., .true., .true., .false.])
    call check(size(selected_order) < size(order), 'a selection shortens the schedule')
  end subroutine

  !-------------------------------------------------------------------!
  ! R_1 = q_1 sqrt(q_0) at q_0 = q_1 = 0: the partial of sqrt, 0.5/sqrt
  ! q_0, is outside its domain, while the reverse kernel, its weight
  ! zero, never reads it and returns the finite partials (0, 0). That
  ! evaluation falls back; a regular one is accelerated.
  !-------------------------------------------------------------------!
  subroutine check_singular_partials()
    type(expression) :: laws(2), base, q0, q1
    type(execution_plan) :: plans(2), plan
    type(execution_linearization) :: lin
    type(linearization_workspace) :: work
    type(execution_workspace) :: reference
    type(cpu_backend) :: cpu
    real(dp) :: values(2), cpu_values(2), actions(2), g(0:1), rg(0:1), adjoint(0:1), value, reference_value
    integer :: o

    q0 = unknown(1); q1 = unknown(2)
    laws(1) = q1*sqrt(q0)
    laws(2) = q0 + q1
    base = laws(1) + laws(2)
    do o = 1, 2
       laws(o) = on_domain(laws(o), base)
       plans(o) = laws(o) % execution()
    end do
    plan = execution_plan(plans)
    lin = execution_linearization(plan)
    call cpu % evaluate_outputs(plan, [0.0_dp, 0.0_dp], design_value, reference, cpu_values)
    call lin % evaluate(work, [0.0_dp, 0.0_dp], design_value, values)
    call check(.not. lin % accelerated(work, 1) .and. lin % accelerated(work, 2), &
         'only the output whose partial is outside its domain falls back for this evaluation')
    call check(all(values == cpu_values), 'the values at the singular point')
    g = 0.0_dp; rg = 0.0_dp
    call lin % gradient(work, 1, value, g)
    call cpu % gradient_of_output(plan, 1, reference, reference_value, rg)
    call check(all(g == rg) .and. all(g == 0.0_dp), 'the finite partials of the reverse kernel at the singular point')
    actions = -1.0_dp
    call lin % forward_action(work, state_direction, actions)
    call check(actions(1) == 0.0_dp, 'the forward action of the output that falls back')
    call close(actions(2), sum(state_direction), 'the forward action of the regular output')
    call lin % transpose_action(work, [1.0_dp, 2.0_dp], adjoint)
    call check(all(adjoint == 2.0_dp), 'the transpose action with an output that falls back')
    call lin % evaluate(work, [0.25_dp, 2.0_dp], design_value, values)
    call check(lin % accelerated(work, 1) .and. lin % accelerated(work, 2), 'a regular evaluation is accelerated')
    g = 0.0_dp
    call lin % gradient(work, 1, value, g)
    call close(g(0), 2.0_dp, 'q_1 0.5/sqrt(q_0) at a regular point')
    call close(g(1), 0.5_dp, 'sqrt(q_0) at a regular point')
  end subroutine

  !-------------------------------------------------------------------!
  ! dL/dlambda_1 of L = lambda_1 q_0 + lambda_1^2 q_1 + lambda_2 q_2:
  ! lowering removes q_2, which the original ancestry reads; as
  ! gradient_of_output, the partial overwrites it with zero
  !-------------------------------------------------------------------!
  subroutine check_original_reads()
    type(expression) :: q0, q1, q2, lagrangian, stationary
    type(execution_plan) :: plan
    type(execution_linearization) :: lin
    type(linearization_workspace) :: work
    type(execution_workspace) :: reference
    type(cpu_backend) :: cpu
    real(dp) :: q(0:2), values(1), g(0:2), rg(0:2), value, reference_value

    q0 = unknown(1); q1 = unknown(2); q2 = unknown(3)
    lagrangian = multiplier(1)*q0 + multiplier(1)*multiplier(1)*q1 + multiplier(2)*q2
    stationary = euler_lagrange(lagrangian, 1)
    plan = stationary % execution()
    call check(plan % num_components() == 3 .and. plan % varied_multiplier(1) == 1, &
         'the stationarity reads three components and varies lambda_1')
    lin = execution_linearization(plan)
    q = [0.5_dp, 0.6_dp, 0.7_dp]
    call cpu % evaluate_outputs(plan, q, design_value, reference, values)
    call lin % evaluate(work, q, design_value, values)
    g = 7.0_dp; rg = 7.0_dp
    call lin % gradient(work, 1, value, g)
    call cpu % gradient_of_output(plan, 1, reference, reference_value, rg)
    call check(g(2) == 0.0_dp .and. rg(2) == 0.0_dp, &
         'a component lowering removes is overwritten with zero, as gradient_of_output')
    call close(g(0), 1.0_dp, 'the partial in q_0 of the stationarity')
    call close(g(1), 0.0_dp, 'the partial in q_1 of the stationarity, 2 lambda_1 = 0')
    call close(g(1), rg(1), 'the partial in q_1 equals gradient_of_output')
  end subroutine

  !-------------------------------------------------------------------!
  ! The Taylor terms of order n of the chosen Jacobian entries along
  ! the directions equal the mixed partials of their outputs along the
  ! entry's variable and the same directions, by the CPU kernel alone
  !-------------------------------------------------------------------!
  subroutine compare_taylor(original, jacobian, entry_output, entry_argument, entry_index, chosen, order, label)
    type(execution_plan), intent(in) :: original, jacobian
    integer, intent(in) :: entry_output(:), entry_argument(:), entry_index(:), order
    logical, intent(in) :: chosen(:)
    character(len=*), intent(in) :: label
    type(cpu_backend) :: cpu
    type(execution_workspace) :: jacobian_work, original_work
    type(derivative_terms) :: qj(0:1), zj(1), qo(0:1), zo(1)
    type(derivative_terms), allocatable :: results(:), original_results(:)
    real(dp) :: directions(0:1,3)
    integer :: k, c, n, p

    directions(:,1) = state_direction; directions(:,2) = second_direction; directions(:,3) = [0.4_dp, -0.1_dp]
    allocate(results(size(entry_output)), original_results(original % num_outputs()))
    do c = 0, 1
       qj(c) = derivative_terms(point(c), order)
       do n = 1, order
          call qj(c) % set_direction(n, directions(c,n))
       end do
    end do
    zj(1) = derivative_terms(design_value(1), order)
    call cpu % terms_of_outputs(jacobian, qj, zj, jacobian_work, results, position, selected=chosen)
    do k = 1, size(entry_output)
       if (.not. chosen(k)) cycle
       do c = 0, 1
          qo(c) = derivative_terms(point(c), order + 1)
          if (entry_argument(k) == EXEC_ARGUMENT_STATE .and. entry_index(k) == c) call qo(c) % set_direction(1, 1.0_dp)
          do n = 1, order
             call qo(c) % set_direction(n + 1, directions(c,n))
          end do
       end do
       zo(1) = derivative_terms(design_value(1), order + 1)
       if (entry_argument(k) == EXEC_ARGUMENT_DESIGN) call zo(1) % set_direction(1, 1.0_dp)
       call cpu % terms_of_outputs(original, qo, zo, original_work, original_results, position, &
            selected=[(p == entry_output(k), p = 1, original % num_outputs())])
       call close(mixed_partial(results(k)), mixed_partial(original_results(entry_output(k))), label)
    end do
  end subroutine

  !-------------------------------------------------------------------!
  ! Fixtures
  !-------------------------------------------------------------------!
  subroutine residual_laws(residuals, shared)
    type(expression), intent(out) :: residuals(outputs)
    type(execution_plan), intent(out) :: shared
    type(expression) :: q0, q1, s, base
    type(execution_plan) :: plans(outputs)
    integer :: o
    q0 = unknown(1); q1 = unknown(2)
    s = q0*q1 + sin(q0)
    residuals(1) = s*s + design()*q1
    residuals(2) = exp(s) - coordinate(1)*q0
    residuals(3) = s
    residuals(4) = q0/q1 + q1**3 + sqrt(q1) + cos(q0)
    residuals(5) = log(q0)*q1**1.5_dp + max(0.0_dp, q0 - 0.1_dp)
    residuals(6) = heaviside(coordinate(1))*q1 + 2.5_dp
    base = residuals(1) + residuals(2)
    do o = 1, outputs
       residuals(o) = on_domain(residuals(o), base)
       plans(o) = residuals(o) % execution()
    end do
    shared = execution_plan(plans)
  end subroutine

  ! The values and partials of R_1 .. R_6; R_5 only where q_0 > 0. The
  ! partial of a step is zero, as the reverse kernel takes it.
  subroutine exact(q, z, x, values, jq, jz, jx)
    real(dp), intent(in) :: q(0:1), z, x
    real(dp), intent(out) :: values(outputs), jq(outputs,0:1), jz(outputs), jx(outputs)
    real(dp) :: s, s0, s1, h
    s = q(0)*q(1) + sin(q(0)); s0 = q(1) + cos(q(0)); s1 = q(0)
    h = merge(1.0_dp, 0.0_dp, x >= 0.0_dp)
    values = 0.0_dp; jq = 0.0_dp; jz = 0.0_dp; jx = 0.0_dp
    values(1) = s*s + z*q(1); jq(1,:) = [2*s*s0, 2*s*s1 + z]; jz(1) = q(1)
    values(2) = exp(s) - x*q(0); jq(2,:) = [exp(s)*s0 - x, exp(s)*s1]; jx(2) = -q(0)
    values(3) = s; jq(3,:) = [s0, s1]
    values(4) = q(0)/q(1) + q(1)**3 + sqrt(q(1)) + cos(q(0))
    jq(4,:) = [1/q(1) - sin(q(0)), -q(0)/q(1)**2 + 3*q(1)**2 + 0.5_dp/sqrt(q(1))]
    if (q(0) > 0.0_dp) then
       values(5) = log(q(0))*q(1)**1.5_dp + max(0.0_dp, q(0) - 0.1_dp)
       jq(5,:) = [q(1)**1.5_dp/q(0) + merge(1.0_dp, 0.0_dp, q(0) - 0.1_dp >= 0.0_dp), 1.5_dp*log(q(0))*sqrt(q(1))]
    end if
    values(6) = h*q(1) + 2.5_dp; jq(6,:) = [0.0_dp, h]
  end subroutine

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

end module execution_derivative_propositions
