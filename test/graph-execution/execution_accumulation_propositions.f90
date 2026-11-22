! Propositions of the forward/reverse accumulation cut. For every cut
! closed under consumers (the minimum, every vertex reverse, every
! vertex forward, and cuts by vertex order), the partials formed through
! the cut equal those of the linearization and the analytic partials;
! the rows give the forward and transpose actions and their solves.
! The minimum cut carries its flow certificate and, on a small graph,
! equals the exhaustive minimum over admissible cuts (enumeration is the
! test's oracle only).
!
! The laws of execution_derivative_propositions, s = q_0 q_1 + sin q_0,
! with R_3 = s an ancestor of R_1 and R_7 an alias of R_1:
!
!      R_1 = s^2 + z q_1             R_4 = q_0/q_1 + q_1^3 + sqrt(q_1) + cos q_0
!      R_2 = exp(s) - x q_0          R_5 = log(q_0) q_1^1.5 + max(0, q_0 - 0.1)
!      R_3 = s                       R_6 = H(x) q_1 + 2.5,  R_7 = R_1
module execution_accumulation_propositions
  use iso_fortran_env, only : int64
  use util_precision, only : dp
  use operation_expression, only : expression, unknown, design, coordinate, on_domain
  use operation_expression, only : operator(+), operator(-), operator(*), operator(/), operator(**)
  use operation_expression, only : sin, cos, exp, log, sqrt, max, heaviside
  use operation_execution, only : execution_plan, execution_vertex, execution_workspace, cpu_backend
  use operation_execution, only : EXEC_VERTEX_LEAF, EXEC_VERTEX_CONSTANT, EXEC_VERTEX_SUM, EXEC_VERTEX_PRODUCT
  use operation_execution, only : EXEC_ARGUMENT_STATE
  use operation_execution_derivative, only : execution_linearization, linearization_workspace
  use operation_execution_accumulation, only : accumulation_partition, partition_costs
  implicit none
  private
  public :: check_execution_accumulation
  integer, parameter :: outputs = 7
  real(dp), parameter :: tolerance = 1.e-11_dp
  real(dp), parameter :: point(0:1) = [0.7_dp, 1.2_dp], design_value(1) = [0.4_dp], position(1) = [0.3_dp]
  real(dp), parameter :: state_direction(0:1) = [0.3_dp, -0.7_dp]
  real(dp), parameter :: weights(outputs) = [0.5_dp, -1.0_dp, 0.25_dp, 2.0_dp, -0.3_dp, 0.7_dp, 1.5_dp]
  integer :: failures = 0
contains

  subroutine check_execution_accumulation(num_failures)
    integer, intent(inout) :: num_failures
    failures = 0
    call check_cut_rows()
    call check_singular_and_selection()
    call check_minimum_oracle()
    call check_chain_scale()
    num_failures = num_failures + failures
    if (failures == 0) print *, 'ALL EXECUTION ACCUMULATION PROPOSITIONS ARE TRUE'
  end subroutine

  !-------------------------------------------------------------------!
  ! Partials through five admissible cuts; costs and certificate;
  ! actions and solves from the partitioned rows
  !-------------------------------------------------------------------!
  subroutine check_cut_rows()
    character(len=*), parameter :: names(5) = [character(len=11) :: 'minimum', 'all reverse', 'all forward', &
         'upper third', 'upper half']
    type(execution_plan) :: shared, extended
    type(execution_linearization) :: lin
    type(linearization_workspace) :: work
    type(accumulation_partition) :: cuts(5)
    type(partition_costs) :: minimum, report
    logical, allocatable :: selected(:)
    real(dp) :: values(outputs), exact_values(outputs), jq(outputs,0:1), jz(outputs), jx(outputs)
    real(dp) :: g(0:1), rg(0:1), value, reference_value, jacobian(outputs,0:1), actions(outputs), adjoint(0:1)
    real(dp) :: block(2,2), b(2), d(0:1), r(0:1), transposed(outputs), det
    integer :: n, v, o, c, k

    call residual_laws(shared)
    lin = execution_linearization(shared)
    extended = lin % extended_plan()
    n = extended % num_vertices()
    selected = [(lin % supported(o), o = 1, outputs)]
    call check(all(selected), 'every output of the fixture is linearized')
    cuts(1) = accumulation_partition(extended, selected)
    cuts(2) = accumulation_partition(extended, selected, reverse_side=[(.true., v = 1, n)])
    cuts(3) = accumulation_partition(extended, selected, reverse_side=[(.false., v = 1, n)])
    cuts(4) = accumulation_partition(extended, selected, reverse_side=[(v > n/3, v = 1, n)])
    cuts(5) = accumulation_partition(extended, selected, reverse_side=[(v > n/2, v = 1, n)])

    minimum = cuts(1) % costs()
    call check(minimum % minimum .and. minimum % flow_value + minimum % constant == minimum % cut_bound, &
         'the flow value plus the constant of the reduction is G at the minimum cut')
    call check(minimum % cut_exact <= minimum % cut_bound, 'the exact recount does not exceed the bound')
    call check(minimum % cut_bound <= minimum % all_reverse .and. minimum % cut_bound <= minimum % all_forward_bound, &
         'the minimum is not above every vertex reverse or every vertex forward')
    do k = 2, 5
       report = cuts(k) % costs()
       call check(.not. report % minimum .and. minimum % cut_bound <= report % cut_bound, &
            trim(names(k)) // ': the minimum is not above another admissible cut')
    end do
    report = cuts(2) % costs()
    call check(report % cut_bound == report % all_reverse .and. report % cut_exact == report % all_reverse .and. &
         report % boundary_vertices == 0, 'with every vertex reverse, G is the work of the per-output reverse sweeps')
    report = cuts(3) % costs()
    call check(report % cut_bound == report % all_forward_bound .and. report % reverse_vertices == 0, &
         'with every vertex forward, G is the forward bound')

    call exact(point, design_value(1), position(1), exact_values, jq, jz, jx)
    do k = 1, 5
       call lin % evaluate(work, point, design_value, values, position, partition=cuts(k))
       do o = 1, outputs
          g = 7.0_dp; rg = 7.0_dp
          call lin % partition_gradient(work, cuts(k), o, value, g)
          call lin % gradient(work, o, reference_value, rg)
          call check(value == values(o), trim(names(k)) // ': a partitioned gradient returns the value evaluated')
          do c = 0, 1
             call close(g(c), rg(c), trim(names(k)) // ': a partitioned partial equals the linearized partial')
             if (o == 6 .and. c == 0) then
                call check(g(c) == 7.0_dp, trim(names(k)) // ': a component the output does not read is unchanged')
             else
                call close(g(c), jq(o,c), trim(names(k)) // ': a partitioned partial equals the analytic partial')
             end if
          end do
          if (k == 1) jacobian(o,:) = g
       end do
    end do
    jacobian(6,0) = 0.0_dp

    ! the actions and solves from the rows of the minimum cut
    call lin % evaluate(work, point, design_value, values, position, partition=cuts(1))
    actions = 0.0_dp
    call lin % forward_action(work, state_direction, actions)
    do o = 1, outputs
       call close(actions(o), dot_product(jacobian(o,:), state_direction), &
            'the partitioned rows times d equal the forward action')
    end do
    call lin % transpose_action(work, weights, adjoint)
    do c = 0, 1
       call close(adjoint(c), dot_product(weights, jacobian(:,c)), &
            'the transposed partitioned rows times w equal the transpose action')
    end do
    block = jacobian(1:2, 0:1)
    det = block(1,1)*block(2,2) - block(1,2)*block(2,1)
    b = [1.0_dp, -2.0_dp]
    d(0) = (b(1)*block(2,2) - block(1,2)*b(2))/det
    d(1) = (block(1,1)*b(2) - block(2,1)*b(1))/det
    actions = 0.0_dp
    call lin % forward_action(work, d, actions)
    call close(actions(1), b(1), 'the forward action at the solution of the partitioned rows of R_1, R_2')
    call close(actions(2), b(2), 'the forward action at the solution of the partitioned rows of R_1, R_2')
    r = [0.5_dp, 1.5_dp]
    transposed = 0.0_dp
    transposed(1) = (r(0)*block(2,2) - block(2,1)*r(1))/det
    transposed(2) = (block(1,1)*r(1) - block(1,2)*r(0))/det
    call lin % transpose_action(work, transposed, adjoint)
    call close(adjoint(0), r(0), 'the transpose action at the solution of the transposed partitioned rows')
    call close(adjoint(1), r(1), 'the transpose action at the solution of the transposed partitioned rows')
  end subroutine

  !-------------------------------------------------------------------!
  ! q_1 sqrt(q_0) at q_0 = q_1 = 0 falls back for that evaluation; new
  ! inputs give new partials; a selection without a position and
  ! outside the domain of log forms only the selected partials
  !-------------------------------------------------------------------!
  subroutine check_singular_and_selection()
    type(expression) :: laws(2), base, q0, q1
    type(execution_plan) :: plans(2), plan, shared
    type(execution_linearization) :: lin, residual_lin
    type(linearization_workspace) :: work, residual_work
    type(accumulation_partition) :: partition, residual_partition
    type(execution_workspace) :: reference
    type(cpu_backend) :: cpu
    real(dp) :: values(2), cpu_values(2), g(0:1), rg(0:1), value, reference_value
    real(dp) :: residual_values(outputs), exact_values(outputs), jq(outputs,0:1), jz(outputs), jx(outputs), q(0:1)
    logical, parameter :: mask(outputs) = [.true., .false., .true., .true., .false., .false., .true.]
    integer :: o, c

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
    partition = accumulation_partition(lin % extended_plan(), [lin % supported(1), lin % supported(2)])
    call cpu % evaluate_outputs(plan, [0.0_dp, 0.0_dp], design_value, reference, cpu_values)
    call lin % evaluate(work, [0.0_dp, 0.0_dp], design_value, values, partition=partition)
    call check(.not. lin % accelerated(work, 1) .and. lin % accelerated(work, 2), &
         'the output whose partial is outside its domain falls back for this evaluation')
    g = 0.0_dp; rg = 0.0_dp
    call lin % partition_gradient(work, partition, 1, value, g)
    call cpu % gradient_of_output(plan, 1, reference, reference_value, rg)
    call check(all(g == rg) .and. all(g == 0.0_dp), 'the partitioned partials at the singular point are the CPU kernel''s')
    g = 0.0_dp
    call lin % partition_gradient(work, partition, 2, value, g)
    call check(all(g == 1.0_dp), 'the regular output beside it is partitioned')
    call lin % evaluate(work, [0.25_dp, 2.0_dp], design_value, values, partition=partition)
    g = 0.0_dp
    call lin % partition_gradient(work, partition, 1, value, g)
    call close(g(0), 2.0_dp, 'q_1 0.5/sqrt(q_0) through the cut at new inputs')
    call close(g(1), 0.5_dp, 'sqrt(q_0) through the cut at new inputs')

    call residual_laws(shared)
    residual_lin = execution_linearization(shared)
    residual_partition = accumulation_partition(residual_lin % extended_plan(), &
         [(residual_lin % supported(o), o = 1, outputs)])
    q = [-1.0_dp, 1.2_dp]
    call exact(q, design_value(1), position(1), exact_values, jq, jz, jx)
    residual_values = -99.0_dp
    call residual_lin % evaluate(residual_work, q, design_value, residual_values, selected=mask, &
         partition=residual_partition)
    call check(all(pack(residual_values, .not. mask) == -99.0_dp), &
         'without a position and at q_0 < 0, outputs not selected are not evaluated')
    do o = 1, outputs
       if (.not. mask(o)) cycle
       g = 0.0_dp
       call residual_lin % partition_gradient(residual_work, residual_partition, o, value, g)
       do c = 0, 1
          call close(g(c), jq(o,c), 'a selected partial through the cut')
       end do
    end do
  end subroutine

  !-------------------------------------------------------------------!
  ! On a graph of few vertices, the minimum cut equals the least G over
  ! every reverse side closed under consumers, and G with every vertex
  ! reverse equals the reverse work counted from each output's ancestry
  !-------------------------------------------------------------------!
  subroutine check_minimum_oracle()
    type(expression) :: laws(3), base, q0, q1, q2, a
    type(execution_plan) :: plans(3), plan
    type(accumulation_partition) :: partition
    type(partition_costs) :: report
    type(execution_vertex), allocatable :: nodes(:)
    logical, allocatable :: side(:), ancestry(:)
    integer, allocatable :: uses(:)
    integer(int64) :: least, reverse_work
    integer :: n, code, v, o, slots
    logical :: closed

    q0 = unknown(1); q1 = unknown(2); q2 = unknown(3)
    a = q0*q1
    laws(1) = sin(a) + q2*a
    laws(2) = a*q2 - q0
    laws(3) = a
    base = laws(1) + laws(2)
    do o = 1, 3
       laws(o) = on_domain(laws(o), base)
       plans(o) = laws(o) % execution()
    end do
    plan = execution_plan(plans)
    nodes = plan % vertices(); n = size(nodes)
    call check(n <= 16, 'the oracle graph is small')
    if (n > 16) return
    least = huge(0_int64)
    do code = 0, 2**n - 1
       side = [(btest(code, v - 1), v = 1, n)]
       closed = .true.
       do v = 1, n
          if (nodes(v) % first > 0) closed = closed .and. (side(v) .or. .not. side(nodes(v) % first))
          if (nodes(v) % second > 0) closed = closed .and. (side(v) .or. .not. side(nodes(v) % second))
       end do
       if (.not. closed) cycle
       partition = accumulation_partition(plan, reverse_side=side)
       report = partition % costs()
       least = min(least, report % cut_bound)
    end do
    partition = accumulation_partition(plan)
    report = partition % costs()
    call check(report % minimum .and. report % flow_value + report % constant == report % cut_bound, &
         'the oracle graph''s minimum carries its flow certificate')
    call check(report % cut_bound == least, 'the minimum cut equals the exhaustive minimum over admissible cuts')
    ! the reverse work from each output's ancestry
    allocate(uses(n), source=0)
    do o = 1, 3
       ancestry = [(.false., v = 1, n)]
       ancestry(plan % output(o)) = .true.
       do v = n, 1, -1
          if (.not. ancestry(v)) cycle
          if (nodes(v) % first > 0) ancestry(nodes(v) % first) = .true.
          if (nodes(v) % second > 0) ancestry(nodes(v) % second) = .true.
       end do
       uses = uses + merge(1, 0, ancestry)
    end do
    reverse_work = 0
    do v = 1, n
       slots = merge(1, 0, nodes(v) % first > 0) + merge(1, 0, nodes(v) % second > 0)
       if (nodes(v) % kind == EXEC_VERTEX_LEAF .and. nodes(v) % argument == EXEC_ARGUMENT_STATE) slots = slots + 1
       reverse_work = reverse_work + int(slots, int64)*uses(v)
    end do
    call check(report % all_reverse == reverse_work, 'G with every vertex reverse counts each output''s ancestry')
  end subroutine

  !-------------------------------------------------------------------!
  ! A chain of 50000 vertices, v = 0.5 v + q_0 or q_1 alternately:
  ! the partition, its certificate, and the partitioned partials of four
  ! outputs along it
  !-------------------------------------------------------------------!
  subroutine check_chain_scale()
    integer, parameter :: length = 50000
    type(execution_vertex), allocatable :: nodes(:)
    type(execution_plan) :: plan
    type(execution_linearization) :: lin
    type(linearization_workspace) :: work
    type(accumulation_partition) :: partition
    type(partition_costs) :: report
    real(dp) :: values(4), g(0:1), rg(0:1), value
    integer :: k, o

    allocate(nodes(length))
    nodes(1) = execution_vertex(EXEC_VERTEX_LEAF, 0, 0, EXEC_ARGUMENT_STATE, 1, 0, 0, 0.0_dp)
    nodes(2) = execution_vertex(EXEC_VERTEX_LEAF, 0, 0, EXEC_ARGUMENT_STATE, 1, 0, 1, 0.0_dp)
    nodes(3) = execution_vertex(EXEC_VERTEX_CONSTANT, 0, 0, 0, 0, 0, 0, 0.5_dp)
    do k = 4, length
       if (mod(k, 2) == 0) then
          nodes(k) = execution_vertex(EXEC_VERTEX_PRODUCT, k - 1, 3, 0, 0, 0, 0, 0.0_dp)
       else
          nodes(k) = execution_vertex(EXEC_VERTEX_SUM, k - 1, 1 + mod(k/2, 2), 0, 0, 0, 0, 0.0_dp)
       end if
    end do
    plan = execution_plan(nodes, [length/4, length/2, 3*length/4, length], [0, 0, 0, 0], 1, 2)
    lin = execution_linearization(plan)
    partition = accumulation_partition(lin % extended_plan(), [(lin % supported(o), o = 1, 4)])
    report = partition % costs()
    call check(report % minimum .and. report % flow_value + report % constant == report % cut_bound .and. &
         report % cut_bound <= report % all_reverse, 'the chain''s minimum cut and its certificate')
    call lin % evaluate(work, [0.3_dp, 0.6_dp], design_value, values, partition=partition)
    do o = 1, 4
       g = 0.0_dp; rg = 0.0_dp
       call lin % partition_gradient(work, partition, o, value, g)
       call lin % gradient(work, o, value, rg)
       call close(g(0), rg(0), 'a partitioned partial along the chain')
       call close(g(1), rg(1), 'a partitioned partial along the chain')
    end do
  end subroutine

  !-------------------------------------------------------------------!
  ! Fixtures
  !-------------------------------------------------------------------!
  subroutine residual_laws(shared)
    type(execution_plan), intent(out) :: shared
    type(expression) :: q0, q1, s, base, residuals(outputs)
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
    residuals(7) = residuals(1)
    base = residuals(1) + residuals(2)
    do o = 1, outputs
       residuals(o) = on_domain(residuals(o), base)
       plans(o) = residuals(o) % execution()
    end do
    shared = execution_plan(plans)
  end subroutine

  ! The values and partials of R_1 .. R_7; R_5 only where q_0 > 0; the
  ! partial of a step is zero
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
    values(7) = values(1); jq(7,:) = jq(1,:); jz(7) = jz(1)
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

end module execution_accumulation_propositions
