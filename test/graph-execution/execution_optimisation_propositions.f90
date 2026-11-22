! The binary execution program solved. A schedule of least G is returned
! with a certificate: counting (K < N), the closed form (w >= 0, the
! compute-once schedule audited feasible, G = C_prep + sum w), or the
! solver on the sparse program whose coefficients the local densities
! give. Oracles are independent of the solver: analytic optima and the
! exhaustive dynamic programme of execution_lagrangian_propositions
! (47.5 under five words, 49 under four, none under three).
!
! Symbols: k an execution event; c, h, d compute, residency, discard; G
! the objective; K the event count; N the item count. The test graph
!
!      v1 = q_0 (a read)   v2 = sin(v1)   v3 = exp(v2)   v4 = v3 v1
!
! costs, in cycles, 1 per read, 20 per function, 4 per product and 0.5
! per operand read, so w = (1.5, 20.5, 20.5, 5); one word per value and
! 2 words of scratch per function evaluation.
!
! Without the GLPK runtime only the solver checks are skipped; the
! certificates, the sparse coefficients and the refusals are checked.
!
! Execution: schedules are executed numerically by gamma % execute and
! compared with the CPU backend's evaluate_outputs and with the closed
! forms exp(sin q) q, sin q (the partial in a varied multiplier) and
! z sin q. Per-vertex costs price sin and exp apart, a distinction their
! common kind cannot make.
module execution_optimisation_propositions
  use iso_fortran_env, only : int64
  use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_positive_inf, ieee_quiet_nan
  use util_precision, only : dp
  use operation_execution, only : execution_vertex, execution_plan, execution_workspace, cpu_backend
  use operation_execution, only : EXEC_VERTEX_LEAF, EXEC_VERTEX_SUM, EXEC_VERTEX_PRODUCT, EXEC_VERTEX_FUNCTION
  use operation_execution, only : EXEC_ARGUMENT_STATE, EXEC_ARGUMENT_DESIGN, EXEC_ARGUMENT_MULTIPLIER
  use operation_execution, only : EXEC_SINE, EXEC_EXPONENTIAL
  use operation_execution_lagrangian, only : execution_costs, execution_lagrangian, execution_schedule
  use operation_execution_lagrangian, only : execution_audit, execution_optimum, cpu_schedule
  use operation_execution_lagrangian, only : EXEC_RETAIN_ALL, EXEC_RETAIN_RESIDUAL, EXEC_RESIDENT
  use operation_execution_lagrangian, only : EXEC_LAW_FINAL, EXEC_LAW_UPPER
  use operation_execution_lagrangian, only : EXEC_STATUS_OPTIMAL, EXEC_STATUS_INFEASIBLE, EXEC_STATUS_UNAVAILABLE
  use operation_execution_lagrangian, only : EXEC_STATUS_TOO_LARGE, EXEC_STATUS_UNSUPPORTED, EXEC_STATUS_INVALID
  use operation_execution_lagrangian, only : EXEC_CERTIFICATE_CLOSED_FORM, EXEC_CERTIFICATE_COUNTING
  use operation_execution_lagrangian, only : EXEC_CERTIFICATE_SOLVER
  use util_linear_program, only : linear_program, linear_program_solution, linear_program_available
  use util_linear_program, only : LINEAR_PROGRAM_OPTIMAL, LINEAR_PROGRAM_INFEASIBLE, LINEAR_PROGRAM_INVALID
  use util_linear_program, only : LINEAR_PROGRAM_UNAVAILABLE, LINEAR_PROGRAM_UNBOUNDED, LINEAR_PROGRAM_NOT_SOLVED
  implicit none
  private
  public :: check_execution_optimisation
  integer :: failures = 0
  logical :: available = .false.
  real(dp), parameter :: tolerance = 1.e-11_dp, solver_tolerance = 1.e-7_dp
contains

  subroutine check_execution_optimisation(num_failures)
    integer, intent(inout) :: num_failures
    failures = 0
    available = linear_program_available()
    if (.not. available) print *, 'SKIP: no GLPK runtime; solver checks are skipped, certificates are checked'
    call check_certificates()
    call check_large_graph()
    call check_sparse_program()
    call check_refusals()
    call check_chain_execution()
    call check_varied_execution()
    call check_vertex_costs()
    call check_trivial_programs()
    if (available) then
       call check_generic_program()
       call check_chain_optimum()
       call check_negative_costs()
    end if
    num_failures = num_failures + failures
    if (failures == 0) print *, 'ALL EXECUTION OPTIMISATION PROPOSITIONS ARE TRUE'
  end subroutine

  !-------------------------------------------------------------------!
  ! The closed form and counting certificates, without a solver
  !-------------------------------------------------------------------!
  subroutine check_certificates()
    type(execution_lagrangian) :: loose, tight, short
    type(execution_optimum) :: found
    loose = execution_lagrangian(chain_graph(), [4], [0], chain_costs(5.0_dp), events=6)
    found = loose % optimum(retention=EXEC_RETAIN_RESIDUAL)
    call check(found % status == EXEC_STATUS_OPTIMAL .and. found % certificate == EXEC_CERTIFICATE_CLOSED_FORM, &
         'ample storage and w >= 0: the compute-once schedule is certified optimal in closed form')
    call close(found % objective, 47.5_dp, 'the closed-form optimum under five words equals the exhaustive optimum')
    call close(found % lower_bound, 47.5_dp, 'the closed-form lower bound is C_prep + sum w')
    call check(found % gap <= tolerance .and. found % report % feasible .and. found % report % recomputes == 0 .and. &
         .not. allocated(found % primal) .and. .not. allocated(found % integral), &
         'the closed form audits its schedule and forms no time expansion')
    call replay(loose, found % schedule, 47.5_dp, 'the closed-form residual schedule')
    found = loose % optimum()
    call check(found % status == EXEC_STATUS_OPTIMAL .and. found % certificate == EXEC_CERTIFICATE_CLOSED_FORM .and. &
         found % retention == EXEC_RETAIN_ALL .and. found % report % discards == 0, &
         'retaining every forward value is the default retention and is certified when it fits')
    call close(found % report % final_memory, 4.0_dp, 'the retained schedule ends with every forward value resident')
    call close(found % objective, 47.5_dp, 'retention costs nothing in G')

    short = execution_lagrangian(chain_graph(), [4], [0], chain_costs(5.0_dp), events=3)
    found = short % optimum()
    call check(found % status == EXEC_STATUS_INFEASIBLE .and. found % certificate == EXEC_CERTIFICATE_COUNTING, &
         'fewer events than items: each item is computed once at least, so no schedule exists for this K')

    tight = execution_lagrangian(chain_graph(), [4], [0], chain_costs(4.0_dp), events=6)
    found = tight % optimum(retention=EXEC_RETAIN_RESIDUAL)
    call check(found % certificate /= EXEC_CERTIFICATE_CLOSED_FORM, &
         'under four words the compute-once schedule is refused by the audit and certifies nothing')
    if (.not. available) call check(found % status == EXEC_STATUS_UNAVAILABLE, &
         'without a solver the tight model is reported unavailable, not infeasible')
  end subroutine

  !-------------------------------------------------------------------!
  ! A chain of 50000 functions: the streamed closed form certifies it
  ! with no time expansion (whose 3 N K + N unknowns exceed 32 bits);
  ! where only the residual retention fits two words, retaining every
  ! value needs the time expansion, which is unsupported, not infeasible
  !-------------------------------------------------------------------!
  subroutine check_large_graph()
    type(execution_vertex), allocatable :: nodes(:)
    type(execution_costs) :: costs
    type(execution_lagrangian) :: gamma
    type(execution_optimum) :: found
    integer :: i
    allocate(nodes(50000))
    nodes(1) = execution_vertex(EXEC_VERTEX_LEAF, 0, 0, EXEC_ARGUMENT_STATE, 1, 0, 0, 0.0_dp)
    do i = 2, size(nodes)
       nodes(i) = execution_vertex(EXEC_VERTEX_FUNCTION, i - 1, 0, 0, 0, EXEC_SINE, 0, 0.0_dp)
    end do
    gamma = execution_lagrangian(nodes, [size(nodes)], [0], costs)
    found = gamma % optimum()
    call check(gamma % num_primal() > huge(1) .and. found % status == EXEC_STATUS_OPTIMAL .and. &
         found % certificate == EXEC_CERTIFICATE_CLOSED_FORM .and. .not. allocated(found % primal), &
         'the 50000-item chain is certified optimal by the streamed closed form, without time expansion')
    call close(found % objective, 50000.0_dp, 'its optimum computes each of the 50000 items once')
    call check(found % report % computes == 50000 .and. found % gap <= tolerance, &
         'the large certificate has a zero gap')
    costs % capacity = 2.0_dp
    gamma = execution_lagrangian(nodes, [size(nodes)], [0], costs)
    found = gamma % optimum(retention=EXEC_RETAIN_RESIDUAL)
    call check(found % status == EXEC_STATUS_OPTIMAL .and. found % certificate == EXEC_CERTIFICATE_CLOSED_FORM, &
         'two words suffice for the residual compute-once schedule of the chain')
    call close(found % report % peak_memory, 2.0_dp, 'the residual peak is an operand and its reader')
    found = gamma % optimum(retention=EXEC_RETAIN_ALL)
    call check(found % status == EXEC_STATUS_UNSUPPORTED .and. .not. allocated(found % primal), &
         'retaining 50000 values in two words needs a time expansion beyond 32-bit indices: unsupported')
  end subroutine

  !-------------------------------------------------------------------!
  ! The sparse program of the emitted test graph with K = 3 against the
  ! laws and G of the densities at an arbitrary primal point
  !-------------------------------------------------------------------!
  subroutine check_sparse_program()
    type(execution_costs) :: costs
    type(execution_lagrangian) :: gamma
    type(linear_program) :: residual, retained
    real(dp), allocatable :: primal(:), dual(:), laws(:)
    real(dp) :: value
    integer :: j
    costs = chain_costs(5.0_dp); costs % output_write = 2.0_dp; costs % reserved = 0.5_dp; costs % preparation = 0.25_dp
    gamma = execution_lagrangian(chain_graph(), [4], [0], costs, emitted=[.true.], events=3)
    residual = gamma % sparse_program(EXEC_RETAIN_RESIDUAL)
    retained = gamma % sparse_program(EXEC_RETAIN_ALL)
    call check(int(residual % rows, int64) == gamma % num_dual() .and. &
         int(residual % columns, int64) == gamma % num_primal() .and. all(residual % integral) .and. &
         all(residual % column_lower == -huge(1.0_dp)) .and. all(residual % column_upper == huge(1.0_dp)), &
         'one row per law and one free integral column per primal unknown')
    allocate(primal(gamma % num_primal()), dual(gamma % num_dual()), laws(gamma % num_dual()), source=0.0_dp)
    do j = 1, size(primal)
       primal(j) = 0.5_dp + 0.4_dp*sin(1.3_dp*j)
    end do
    call gamma % evaluate(primal, dual, value, dual_gradient=laws)
    call check(maxval(abs(residual % activity(primal) - residual % upper - laws)) < tolerance, &
         'the coefficients from the density kernels reproduce every law A x + b')
    call close(dot_product(residual % objective, primal) + residual % constant, gamma % objective(primal), &
         'the objective coefficients and constant reproduce G, C_prep included')
    call check(count(residual % lower == residual % upper) == count(residual % lower > -huge(1.0_dp)), &
         'a row is an equality or a one-sided inequality')
    call check(count(retained % upper /= residual % upper) == gamma % num_items() - gamma % num_demanded() .and. &
         maxval(abs(retained % upper - residual % upper)) == 1.0_dp, &
         'retaining every value tightens h(i,K+1) >= 1 for each item not demanded, and nothing else')
  end subroutine

  !-------------------------------------------------------------------!
  ! Sizes refused by the caller's limit, non-finite data, and the
  ! generic program's validation, none of which is infeasibility
  !-------------------------------------------------------------------!
  subroutine check_refusals()
    type(execution_lagrangian) :: tight, unbounded
    type(execution_costs) :: costs
    type(execution_optimum) :: found
    type(linear_program) :: program_data
    type(linear_program_solution) :: solution
    tight = execution_lagrangian(chain_graph(), [4], [0], chain_costs(4.0_dp), events=6)
    found = tight % optimum(size_limit=10_int64)
    call check(found % status == EXEC_STATUS_TOO_LARGE, 'a time expansion above the caller''s size limit is too large')
    costs = chain_costs(4.0_dp)
    costs % instruction(EXEC_VERTEX_FUNCTION) = ieee_value(1.0_dp, ieee_positive_inf)
    unbounded = execution_lagrangian(chain_graph(), [4], [0], costs, events=6)
    found = unbounded % optimum()
    call check(found % status == EXEC_STATUS_INVALID, 'an infinite instruction cost is invalid')
    program_data = linear_program(1, 1, [1], [1], [ieee_value(1.0_dp, ieee_quiet_nan)], [-huge(1.0_dp)], [1.0_dp], &
         [1.0_dp], 0.0_dp)
    solution = program_data % solve()
    call check(solution % relaxation_status == LINEAR_PROGRAM_INVALID, 'a NaN coefficient is invalid, not solved')
    program_data = linear_program(1, 1, [2], [1], [1.0_dp], [-huge(1.0_dp)], [1.0_dp], [1.0_dp], 0.0_dp)
    solution = program_data % solve()
    call check(solution % relaxation_status == LINEAR_PROGRAM_INVALID, 'a triplet outside the program is invalid')
    if (.not. available) then
       program_data = linear_program(1, 1, [1], [1], [1.0_dp], [-huge(1.0_dp)], [1.0_dp], [1.0_dp], 0.0_dp)
       solution = program_data % solve()
       call check(solution % relaxation_status == LINEAR_PROGRAM_UNAVAILABLE .and. &
            solution % integer_status == LINEAR_PROGRAM_UNAVAILABLE, 'without GLPK a valid program is unavailable')
    end if
  end subroutine

  !-------------------------------------------------------------------!
  ! The generic program: the least -x - y subject to x + 2y <= 4,
  ! 3x + y <= 6, x, y >= 0 (rows, free columns), the first entry stated
  ! as two halves. Relaxation (8/5, 6/5), G = -14/5, multipliers
  ! (2/5, 1/5, 0, 0); integral optimum -2.
  !-------------------------------------------------------------------!
  subroutine check_generic_program()
    type(linear_program) :: program_data
    type(linear_program_solution) :: solution
    real(dp), parameter :: free = huge(1.0_dp)
    program_data = linear_program(4, 2, [1, 1, 1, 2, 2, 3, 4], [1, 1, 2, 1, 2, 1, 2], &
         [0.5_dp, 0.5_dp, 2.0_dp, 3.0_dp, 1.0_dp, -1.0_dp, -1.0_dp], [-free, -free, -free, -free], &
         [4.0_dp, 6.0_dp, 0.0_dp, 0.0_dp], [-1.0_dp, -1.0_dp], 0.0_dp, integral=[.true., .true.])
    solution = program_data % solve()
    call check(solution % relaxation_status == LINEAR_PROGRAM_OPTIMAL .and. &
         solution % integer_status == LINEAR_PROGRAM_OPTIMAL, 'the generic program and its relaxation are solved')
    call check(maxval(abs(solution % primal - [1.6_dp, 1.2_dp])) < solver_tolerance .and. &
         abs(solution % relaxation_objective + 2.8_dp) < solver_tolerance, 'the relaxation optimum, duplicates summed')
    call check(maxval(abs(solution % dual - [0.4_dp, 0.2_dp, 0.0_dp, 0.0_dp])) < solver_tolerance, &
         'the row multipliers in the convention L = c.x + dual.(A x - b), nonnegative on upper bounds')
    call check(abs(solution % integer_objective + 2.0_dp) < solver_tolerance .and. &
         abs(solution % lower_bound + 2.0_dp) < solver_tolerance .and. solution % gap() < solver_tolerance, &
         'the integral optimum is proved by the solver with no gap')
    program_data = linear_program(2, 1, [1, 2], [1, 1], [1.0_dp, -1.0_dp], [-free, -free], [1.0_dp, -2.0_dp], &
         [1.0_dp], 0.0_dp, integral=[.true.])
    solution = program_data % solve()
    call check(solution % relaxation_status == LINEAR_PROGRAM_INFEASIBLE .and. &
         solution % integer_status == LINEAR_PROGRAM_INFEASIBLE, 'x <= 1 and x >= 2 is infeasible')
  end subroutine

  !-------------------------------------------------------------------!
  ! The chain solved: the integral optima of the exhaustive oracle, the
  ! schedules replayed, the relaxation certified by kkt
  !-------------------------------------------------------------------!
  subroutine check_chain_optimum()
    type(execution_lagrangian) :: loose, tight, narrow
    type(execution_optimum) :: found
    integer :: a, e
    loose = execution_lagrangian(chain_graph(), [4], [0], chain_costs(5.0_dp), events=6)
    found = loose % optimum(retention=EXEC_RETAIN_RESIDUAL, closed_form=.false.)
    call solved(loose, found, 47.5_dp, 'five words')
    call check(found % report % recomputes == 0, 'under five words the solver computes each value once')

    tight = execution_lagrangian(chain_graph(), [4], [0], chain_costs(4.0_dp), events=6)
    a = tight % instruction(1); e = tight % instruction(4)
    found = tight % optimum(retention=EXEC_RETAIN_RESIDUAL)
    call solved(tight, found, 49.0_dp, 'four words')
    call check(found % report % recomputes == 1 .and. computes_of(found % schedule, a) == 2 .and. &
         found % report % peak_memory <= 4.0_dp + tolerance, 'under four words the solver recomputes q_0 once')
    ! demanding a fraction 1 - t of the root scales a relaxed schedule by
    ! 1 - t: the relaxation's marginal cost of the demand is positive
    if (allocated(found % dual)) call check(dual_of(tight, found, EXEC_LAW_FINAL, e, 1) + &
         dual_of(tight, found, EXEC_LAW_UPPER, e, tight % num_events() + 1) < 0.0_dp, &
         'the multiplier of the demanded value at the end is minus a positive marginal cost')

    found = tight % optimum(retention=EXEC_RETAIN_ALL)
    call check(found % status == EXEC_STATUS_OPTIMAL .and. found % certificate == EXEC_CERTIFICATE_SOLVER .and. &
         found % report % feasible, 'retaining every value under four words is solved')
    call close(found % objective, 49.0_dp, 'retaining every value under four words recomputes q_0 after exp(sin(q_0))')
    call close(found % report % final_memory, 4.0_dp, 'every forward value is resident after the last event')

    narrow = execution_lagrangian(chain_graph(), [4], [0], chain_costs(3.0_dp), events=6)
    found = narrow % optimum(retention=EXEC_RETAIN_RESIDUAL)
    call check(found % status == EXEC_STATUS_INFEASIBLE .and. found % certificate == EXEC_CERTIFICATE_SOLVER, &
         'below the transient peak of sin(q_0) the solver proves infeasibility')
  end subroutine

  !-------------------------------------------------------------------!
  ! w(q_0) = -1/2 voids the closed form. With K = 6, b, c and e computed
  ! once each (w > 0) leave three events, so G >= 46 - 3/2 = 44.5, and
  ! a(1) b(2, discard a) a(3) c(4, discard a) a(5) e(6) attains it.
  !-------------------------------------------------------------------!
  subroutine check_negative_costs()
    type(execution_costs) :: costs
    type(execution_lagrangian) :: gamma
    type(execution_optimum) :: found
    costs = chain_costs(5.0_dp); costs % instruction(EXEC_VERTEX_LEAF) = -1.0_dp
    gamma = execution_lagrangian(chain_graph(), [4], [0], costs, events=6)
    found = gamma % optimum(retention=EXEC_RETAIN_RESIDUAL)
    call check(found % certificate /= EXEC_CERTIFICATE_CLOSED_FORM, 'a negative cost voids the closed form')
    call solved(gamma, found, 44.5_dp, 'a negative cost')
    call check(found % report % recomputes == 2, 'a negative cost is recomputed in every spare event')
  end subroutine

  !-------------------------------------------------------------------!
  ! The chain executed by schedules other than a topological sweep: the
  ! four-word schedule a(1) b(2, discard a) c(3, discard b) a(4)
  ! e(5, discard c and a) recomputes q_0 (G = 49); with GLPK, the
  ! solver's own optimum. Values agree with the CPU backend at two
  ! inputs. A schedule reading the discarded q_0 is refused untouched.
  !-------------------------------------------------------------------!
  subroutine check_chain_execution()
    type(execution_plan) :: plan
    type(execution_lagrangian) :: gamma
    type(execution_schedule) :: schedule
    type(execution_audit) :: report
    type(execution_optimum) :: found
    type(cpu_backend) :: cpu
    type(execution_workspace) :: workspace
    real(dp) :: values(1), expected(1), earlier(1)
    integer :: a, b, c, e
    plan = execution_plan(chain_graph(), [4], [0], 1, 1)
    gamma = execution_lagrangian(plan, chain_costs(4.0_dp), events=6)
    a = gamma % instruction(1); b = gamma % instruction(2); c = gamma % instruction(3); e = gamma % instruction(4)
    schedule = execution_schedule(5, [1, 2, 3, 4, 5], [a, b, c, a, e], [2, 3, 5, 5], [a, b, c, a])
    values = -7.0_dp
    call gamma % execute(plan, schedule, [0.3_dp], [0.0_dp], values, report=report)
    call check(report % feasible .and. report % computes == 5 .and. report % recomputes == 1 .and. &
         report % peak_memory <= 4.0_dp + tolerance, 'the four-word schedule recomputing q_0 is audited and executed')
    call close(report % objective, 49.0_dp, 'the executed four-word schedule costs 49')
    call cpu % evaluate_outputs(plan, [0.3_dp], [0.0_dp], workspace, expected)
    call agree(values(1), expected(1), 'the schedule with a recomputation gives the CPU backend''s output')
    call close(values(1), exp(sin(0.3_dp))*0.3_dp, 'the executed chain is exp(sin q) q')
    earlier = values
    call gamma % execute(plan, schedule, [1.1_dp], [0.0_dp], values)
    call cpu % evaluate_outputs(plan, [1.1_dp], [0.0_dp], workspace, expected)
    call agree(values(1), expected(1), 'changed inputs: the same schedule gives the CPU output at the new input')
    call check(values(1) /= earlier(1), 'changed inputs: no value of the previous execution survives')

    schedule = execution_schedule(4, [1, 2, 3, 4], [a, b, c, e], [2], [a])
    values = -7.0_dp
    call gamma % execute(plan, schedule, [0.3_dp], [0.0_dp], values, report=report)
    call check(.not. report % feasible .and. all(values == -7.0_dp), &
         'a schedule reading the discarded q_0 is refused by its audit and leaves the values untouched')

    if (.not. available) return
    found = gamma % optimum(retention=EXEC_RETAIN_RESIDUAL)
    call check(found % status == EXEC_STATUS_OPTIMAL, 'the four-word chain is solved for execution')
    if (found % status /= EXEC_STATUS_OPTIMAL) return
    call gamma % execute(plan, found % schedule, [0.3_dp], [0.0_dp], values, report=report)
    call cpu % evaluate_outputs(plan, [0.3_dp], [0.0_dp], workspace, expected)
    call check(report % feasible .and. report % recomputes == 1, &
         'the solver''s optimum is executed as returned, with its recomputation')
    call agree(values(1), expected(1), 'the solver''s optimal schedule gives the CPU backend''s output')
  end subroutine

  !-------------------------------------------------------------------!
  ! Outputs (exp(sin q) q, L, dL/dlambda, z sin q) of L = exp(sin q) q
  ! + lambda sin q, the second not selected, the third and fourth
  ! emitted. The varied pass keeps its own copies of q and sin q. Under
  ! the residual retention the root of dL/dlambda is discarded once its
  ! token has read it, so that output can come from the token alone.
  ! Both retentions, at two inputs, against the CPU backend.
  !-------------------------------------------------------------------!
  subroutine check_varied_execution()
    type(execution_plan) :: plan
    type(execution_lagrangian) :: gamma
    type(execution_costs) :: costs
    type(execution_schedule) :: schedule
    type(execution_audit) :: report
    type(cpu_backend) :: cpu
    type(execution_workspace) :: workspace
    logical, parameter :: chosen(4) = [.true., .false., .true., .true.], written(4) = [.false., .false., .true., .true.]
    real(dp) :: values(4), expected(4), q(1), z(1)
    integer :: trial, retention, o
    plan = execution_plan(lagrangian_graph(), [4, 7, 7, 9], [0, 0, 1, 0], 1, 1)
    gamma = execution_lagrangian(plan, costs, selected=chosen, emitted=written)
    call check(gamma % instruction(2, 0) > 0 .and. gamma % instruction(2, 1) > 0 .and. &
         gamma % instruction(2, 0) /= gamma % instruction(2, 1) .and. gamma % instruction(7, 0) == 0, &
         'sin q has an item per context, and the unselected law has no value item')
    call check(gamma % token(3) > 0 .and. gamma % demanded(gamma % token(3)) .and. &
         .not. gamma % demanded(gamma % instruction(7, 1)), 'the emitted partial is demanded through its token alone')
    do trial = 1, 2
       q = merge(0.7_dp, -0.4_dp, trial == 1); z = merge(2.5_dp, -1.25_dp, trial == 1)
       expected = -7.0_dp
       call cpu % evaluate_outputs(plan, q, z, workspace, expected, selected=chosen)
       do retention = EXEC_RETAIN_ALL, EXEC_RETAIN_RESIDUAL
          schedule = cpu_schedule(gamma, retention)
          values = -7.0_dp
          call gamma % execute(plan, schedule, q, z, values, report=report)
          call check(report % feasible .and. report % recomputes == 0, 'the compute-once schedule is executed')
          do o = 1, 4
             call agree(values(o), expected(o), 'each output agrees with the CPU backend''s selected outputs')
          end do
          call check(values(2) == -7.0_dp, 'the output not selected keeps its entry')
          call close(values(1), exp(sin(q(1)))*q(1), 'the retained root gives exp(sin q) q')
          call close(values(3), sin(q(1)), 'the token of the varied pass writes dL/dlambda = sin q')
          call close(values(4), z(1)*sin(q(1)), 'the token of the value pass writes z sin q')
          if (retention == EXEC_RETAIN_RESIDUAL) call check(discards_of(schedule, gamma % instruction(7, 1)) == 1, &
               'the residual schedule discards the varied root after its token read it')
       end do
    end do
  end subroutine

  !-------------------------------------------------------------------!
  ! Per-vertex costs in cost_unit replace the kind price of each vertex:
  ! equal to the kind prices they reproduce G; sin and exp (one kind)
  ! priced apart give their own G, C_prep and operand reads added
  ! separately; a varied pass multiplies them by varied_factor; a
  ! negative one voids the closed form; a NaN one is invalid
  !-------------------------------------------------------------------!
  subroutine check_vertex_costs()
    type(execution_costs) :: costs, plain
    type(execution_lagrangian) :: by_kind, by_vertex
    type(execution_optimum) :: found
    type(execution_audit) :: kind_report, vertex_report
    type(execution_plan) :: plan
    integer :: v
    costs = chain_costs(5.0_dp)
    by_kind = execution_lagrangian(chain_graph(), [4], [0], costs, events=6)
    costs % per_vertex = [1.0_dp, 20.0_dp, 20.0_dp, 4.0_dp]; costs % per_vertex_unit = 'cycle'
    by_vertex = execution_lagrangian(chain_graph(), [4], [0], costs, events=6)
    kind_report = by_kind % audit(cpu_schedule(by_kind))
    vertex_report = by_vertex % audit(cpu_schedule(by_vertex))
    call close(vertex_report % objective, kind_report % objective, 'per-vertex costs equal to the kind prices reproduce G')

    costs % per_vertex = [1.0_dp, 7.0_dp, 30.0_dp, 4.0_dp]; costs % preparation = 0.25_dp
    by_vertex = execution_lagrangian(chain_graph(), [4], [0], costs, events=6)
    found = by_vertex % optimum()
    call check(found % status == EXEC_STATUS_OPTIMAL .and. found % certificate == EXEC_CERTIFICATE_CLOSED_FORM, &
         'nonnegative per-vertex costs keep the closed-form certificate')
    call close(found % objective, 0.25_dp + 1.5_dp + 7.5_dp + 30.5_dp + 5.0_dp, &
         'sin and exp, of one kind, are priced apart; operand reads and C_prep are added separately')
    call close(found % lower_bound, found % objective, 'the per-vertex closed form has a zero gap')

    plan = execution_plan(lagrangian_graph(), [4, 7, 7, 9], [0, 0, 1, 0], 1, 1)
    plain % per_vertex = [(1.0_dp, v = 1, plan % num_vertices())]; plain % per_vertex_unit = 'instruction'
    plain % varied_factor = 3.0_dp
    by_vertex = execution_lagrangian(plan, plain)
    found = by_vertex % optimum()
    call close(found % objective, 9.0_dp + 3.0_dp*7.0_dp, &
         'per-vertex costs are multiplied by varied_factor in the varied pass (9 value items, 7 varied)')

    costs = chain_costs(5.0_dp)
    costs % per_vertex = [-1.0_dp, 20.0_dp, 20.0_dp, 4.0_dp]; costs % per_vertex_unit = 'cycle'
    by_vertex = execution_lagrangian(chain_graph(), [4], [0], costs, events=6)
    found = by_vertex % optimum(retention=EXEC_RETAIN_RESIDUAL)
    call check(found % certificate /= EXEC_CERTIFICATE_CLOSED_FORM, &
         'a negative per-vertex cost is accepted and voids the closed form')
    if (available) then
       call check(found % status == EXEC_STATUS_OPTIMAL, 'a negative per-vertex cost is solved')
       call close(found % objective, 44.5_dp, 'a negative per-vertex cost gives the per-kind negative optimum')
    end if
    costs % per_vertex(3) = ieee_value(1.0_dp, ieee_quiet_nan)
    by_vertex = execution_lagrangian(chain_graph(), [4], [0], costs, events=6)
    found = by_vertex % optimum()
    call check(found % status == EXEC_STATUS_INVALID, 'a NaN per-vertex cost is invalid')
  end subroutine

  !-------------------------------------------------------------------!
  ! Programs with no nonzero coefficient, never handed to GLPK
  ! (glp_add_rows(0) and glp_add_cols(0) terminate the process): no rows
  ! and no columns; rows only, feasible and infeasible; columns only,
  ! with an integral optimum, an unbounded direction, no integral point;
  ! entries that cancel. Without the runtime: unavailable.
  !-------------------------------------------------------------------!
  subroutine check_trivial_programs()
    type(linear_program) :: program_data
    type(linear_program_solution) :: solution
    real(dp), parameter :: free = huge(1.0_dp)
    program_data = linear_program(0, 0, [integer ::], [integer ::], [real(dp) ::], [real(dp) ::], [real(dp) ::], &
         [real(dp) ::], 3.5_dp)
    solution = program_data % solve()
    if (.not. available) then
       call check(solution % relaxation_status == LINEAR_PROGRAM_UNAVAILABLE, &
            'without GLPK an empty program is unavailable: the runtime remains optional')
       return
    end if
    call check(solution % relaxation_status == LINEAR_PROGRAM_OPTIMAL .and. &
         solution % integer_status == LINEAR_PROGRAM_NOT_SOLVED, 'no rows and no columns: optimal, nothing integral')
    if (solution % relaxation_status == LINEAR_PROGRAM_OPTIMAL) then
       call check(size(solution % primal) == 0 .and. size(solution % dual) == 0, 'the empty program has empty points')
       call close(solution % relaxation_objective, 3.5_dp, 'the empty program''s optimum is its constant')
    end if

    program_data = linear_program(2, 0, [integer ::], [integer ::], [real(dp) ::], [-1.0_dp, 0.0_dp], [1.0_dp, free], &
         [real(dp) ::], -2.0_dp)
    solution = program_data % solve()
    call check(solution % relaxation_status == LINEAR_PROGRAM_OPTIMAL, 'rows without columns admitting zero: optimal')
    if (solution % relaxation_status == LINEAR_PROGRAM_OPTIMAL) then
       call check(size(solution % dual) == 2 .and. all(solution % dual == 0.0_dp), 'rows without columns: zero multipliers')
       call close(solution % relaxation_objective, -2.0_dp, 'rows without columns: the constant')
    end if
    program_data = linear_program(1, 0, [integer ::], [integer ::], [real(dp) ::], [1.0_dp], [2.0_dp], [real(dp) ::], 0.0_dp)
    solution = program_data % solve()
    call check(solution % relaxation_status == LINEAR_PROGRAM_INFEASIBLE .and. &
         solution % integer_status == LINEAR_PROGRAM_INFEASIBLE, 'a row without columns excluding zero is infeasible')

    program_data = linear_program(0, 2, [integer ::], [integer ::], [real(dp) ::], [real(dp) ::], [real(dp) ::], &
         [2.0_dp, -3.0_dp], 1.0_dp, integral=[.true., .true.], column_lower=[0.5_dp, -1.0_dp], &
         column_upper=[4.0_dp, 2.5_dp])
    solution = program_data % solve()
    call check(solution % relaxation_status == LINEAR_PROGRAM_OPTIMAL .and. &
         solution % integer_status == LINEAR_PROGRAM_OPTIMAL, 'columns without rows: relaxation and integer optima')
    if (solution % integer_status == LINEAR_PROGRAM_OPTIMAL) then
       call check(all(solution % primal == [0.5_dp, 2.5_dp]) .and. all(solution % integer_primal == [1.0_dp, 2.0_dp]), &
            'each column at its cheaper bound, an integral column at its cheaper integral point')
       call close(solution % relaxation_objective, -5.5_dp, 'columns without rows: the relaxation optimum')
       call close(solution % integer_objective, -3.0_dp, 'columns without rows: the integral optimum')
       call check(solution % gap() == 0.0_dp, 'columns without rows: proved with no gap')
    end if
    program_data = linear_program(0, 1, [integer ::], [integer ::], [real(dp) ::], [real(dp) ::], [real(dp) ::], &
         [-1.0_dp], 0.0_dp, column_lower=[0.0_dp])
    solution = program_data % solve()
    call check(solution % relaxation_status == LINEAR_PROGRAM_UNBOUNDED, 'a column descending without bound is unbounded')
    program_data = linear_program(0, 1, [integer ::], [integer ::], [real(dp) ::], [real(dp) ::], [real(dp) ::], &
         [1.0_dp], 0.0_dp, integral=[.true.], column_lower=[0.2_dp], column_upper=[0.8_dp])
    solution = program_data % solve()
    call check(solution % relaxation_status == LINEAR_PROGRAM_OPTIMAL .and. &
         solution % integer_status == LINEAR_PROGRAM_INFEASIBLE, 'an integral column without an integral point is infeasible')

    program_data = linear_program(1, 1, [1, 1], [1, 1], [1.0_dp, -1.0_dp], [1.0_dp], [free], [1.0_dp], 0.0_dp, &
         column_lower=[0.0_dp])
    solution = program_data % solve()
    call check(solution % relaxation_status == LINEAR_PROGRAM_INFEASIBLE, 'entries that cancel leave 0 >= 1: infeasible')
    program_data = linear_program(1, 1, [1, 1], [1, 1], [1.0_dp, -1.0_dp], [-1.0_dp], [free], [1.0_dp], 0.0_dp, &
         column_lower=[0.0_dp])
    solution = program_data % solve()
    call check(solution % relaxation_status == LINEAR_PROGRAM_OPTIMAL, 'entries that cancel leave a feasible row: optimal')
    if (solution % relaxation_status == LINEAR_PROGRAM_OPTIMAL) call check(all(solution % primal == [0.0_dp]) .and. &
         all(solution % dual == [0.0_dp]), 'entries that cancel: the column at its bound, a zero multiplier')
    program_data = linear_program(1, 1, [1, 1], [1, 1], [free, free], [-free], [1.0_dp], [1.0_dp], 0.0_dp)
    solution = program_data % solve()
    call check(solution % relaxation_status == LINEAR_PROGRAM_INVALID .and. &
         solution % integer_status == LINEAR_PROGRAM_INVALID, 'duplicate coefficients whose sum overflows are invalid')
  end subroutine

  !===================================================================!
  ! Fixtures and helpers
  !===================================================================!

  ! A solver optimum: proved with no gap, its schedule replayed and equal
  ! to the integer primal, its relaxation a KKT point of the laws below G
  subroutine solved(gamma, found, expected, label)
    type(execution_lagrangian), intent(in) :: gamma
    type(execution_optimum), intent(in) :: found
    real(dp), intent(in) :: expected
    character(len=*), intent(in) :: label
    real(dp) :: stationarity, infeasibility, dual_infeasibility, complementarity
    call check(found % status == EXEC_STATUS_OPTIMAL .and. found % certificate == EXEC_CERTIFICATE_SOLVER, &
         'the solver proves an integral optimum: '//label)
    if (found % status /= EXEC_STATUS_OPTIMAL) return
    call close(found % objective, expected, 'the solver optimum equals the independent oracle: '//label)
    call check(found % gap <= solver_tolerance .and. found % lower_bound >= found % relaxation - solver_tolerance .and. &
         found % relaxation <= found % objective + solver_tolerance, &
         'relaxation <= proved lower bound = integer optimum: '//label)
    call replay(gamma, found % schedule, expected, 'the solver schedule: '//label)
    call check(maxval(abs(gamma % primal_point(found % schedule) - found % integral)) < solver_tolerance, &
         'the replayed schedule is the integer primal of the solver: '//label)
    call gamma % kkt(found % primal, found % dual, stationarity, infeasibility, dual_infeasibility, complementarity)
    call check(max(stationarity, infeasibility, dual_infeasibility, complementarity) < solver_tolerance, &
         'the relaxation optimum and its row multipliers are a KKT point of the laws: '//label)
    if (.not. max(stationarity, infeasibility, dual_infeasibility, complementarity) < solver_tolerance) &
         print *, '  kkt residuals:', stationarity, infeasibility, dual_infeasibility, complementarity
    call check(abs(gamma % objective(found % primal) - found % relaxation) < solver_tolerance, &
         'G of the densities at the relaxation optimum is the solver''s objective: '//label)
  end subroutine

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

  real(dp) function dual_of(gamma, found, law, item, event)
    type(execution_lagrangian), intent(in) :: gamma
    type(execution_optimum), intent(in) :: found
    integer, intent(in) :: law, item, event
    dual_of = found % dual(gamma % dual_index(law, item, event, EXEC_RESIDENT))
  end function

  integer function computes_of(schedule, item) result(n)
    type(execution_schedule), intent(in) :: schedule
    integer, intent(in) :: item
    integer :: k
    n = 0
    do k = 1, schedule % num_events()
       n = n + count(schedule % computed_at(k) == item)
    end do
  end function

  integer function discards_of(schedule, item) result(n)
    type(execution_schedule), intent(in) :: schedule
    integer, intent(in) :: item
    integer :: k
    n = 0
    do k = 1, schedule % num_events()
       n = n + count(schedule % discarded_at(k) == item)
    end do
  end function

  ! The chain, then L = v4 + lambda_1 sin q (v7) and z_1 sin q (v9)
  function lagrangian_graph() result(nodes)
    type(execution_vertex) :: nodes(9)
    nodes(1:4) = chain_graph()
    nodes(5) = execution_vertex(EXEC_VERTEX_LEAF, 0, 0, EXEC_ARGUMENT_MULTIPLIER, 1, 0, 0, 0.0_dp)
    nodes(6) = execution_vertex(EXEC_VERTEX_PRODUCT, 5, 2, 0, 0, 0, 0, 0.0_dp)
    nodes(7) = execution_vertex(EXEC_VERTEX_SUM, 4, 6, 0, 0, 0, 0, 0.0_dp)
    nodes(8) = execution_vertex(EXEC_VERTEX_LEAF, 0, 0, EXEC_ARGUMENT_DESIGN, 1, 0, 0, 0.0_dp)
    nodes(9) = execution_vertex(EXEC_VERTEX_PRODUCT, 8, 2, 0, 0, 0, 0, 0.0_dp)
  end function

  ! Agreement to round-off: the executor and the backend share cpu_values
  subroutine agree(actual, expected, label)
    real(dp), intent(in) :: actual, expected
    character(len=*), intent(in) :: label
    logical :: met
    met = abs(actual - expected) <= 4*epsilon(1.0_dp)*max(1.0_dp, abs(expected))
    call check(met, label)
    if (.not. met) print *, '  actual/expected:', actual, expected
  end subroutine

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

end module execution_optimisation_propositions
