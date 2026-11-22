program execution_refusal
  use util_precision, only : dp
  use operation_driver, only : driver, rule_graph, data_graph
  use view_read_write, only : bipartite_digraph
  use view_directed_stored, only : stored_directed_graph
  use linear_rules, only : linear_rule, placed_rule
  use operation_expression, only : expression, unknown, operator(+), operator(*)
  use operation_execution, only : execution_plan, execution_workspace, execution_backend, cpu_backend
  implicit none
  type(driver) :: schedule
  type(stored_directed_graph) :: domain
  type(rule_graph) :: rules
  type(data_graph) :: values
  type(placed_rule) :: rule
  character(len=32) :: case_name

  call get_command_argument(1, case_name)
  domain = stored_directed_graph(1, [integer ::], [integer ::])
  schedule = driver(linear_rule([real(dp) ::], 0.0_dp), &
       & bipartite_digraph(1, 1, [1], [1], [2], [1]))
  allocate(rules % at(1), values % at(1))
  select case(trim(case_name))
  case('unpaired_advance')
     call schedule % advance(domain)
  case('unpaired_advance_with')
     call schedule % advance_with(domain, rule)
  case('unpaired_set')
     call schedule % set_rule(1, linear_rule([real(dp) ::], 0.0_dp))
  case('unpaired_clear')
     call schedule % clear_rule(1)
  case('outside_set')
     call schedule % pair_with(rules % pair(values))
     call schedule % set_rule(2, linear_rule([real(dp) ::], 0.0_dp))
  case('outside_clear')
     call schedule % pair_with(rules % pair(values))
     call schedule % clear_rule(0)
  case('outside_position')
     call schedule % pair_with(rules % pair(values), position=2)
  case('outside_live')
     call schedule % pair_with(rules % pair(values))
     print *, schedule % live_after(-1)
  case('stale_after_scalar', 'other_plan_same_size', 'unevaluated_output')
     call shared_refusal(trim(case_name))
  case default
     error stop 'unknown refusal case'
  end select
  print *, 'Invalid execution was admitted.'

contains

  ! A gradient of an output is taken only at the evaluation the
  ! workspace last recorded for that same plan, and of an output that
  ! evaluation selected.
  subroutine shared_refusal(name)
    character(len=*), intent(in) :: name
    type(expression) :: first_state, second_state, laws(2)
    type(execution_plan) :: parts(2), evaluated, other
    type(execution_workspace) :: workspace
    class(execution_backend), allocatable :: backend
    real(dp) :: q(0:1), z(1), output_values(2), value, state_gradient(0:1)
    allocate(cpu_backend :: backend)
    first_state = unknown(1); second_state = unknown(2)
    laws(1) = first_state*second_state + first_state
    laws(2) = laws(1)*laws(1)
    parts(1) = laws(1) % execution(); parts(2) = laws(2) % execution()
    evaluated = execution_plan(parts)
    q = [0.5_dp, 2.0_dp]; z = [1.0_dp]
    select case(name)
    case('stale_after_scalar')
       call backend % evaluate_outputs(evaluated, q, z, workspace, output_values)
       call backend % evaluate(parts(1), q, z, workspace, value)
       call backend % gradient_of_output(evaluated, 2, workspace, value, state_gradient)
    case('other_plan_same_size')
       ! the same laws composed again: the same size, another plan
       other = execution_plan(parts)
       call backend % evaluate_outputs(evaluated, q, z, workspace, output_values)
       call backend % gradient_of_output(other, 2, workspace, value, state_gradient)
    case('unevaluated_output')
       call backend % evaluate_outputs(evaluated, q, z, workspace, output_values, selected=[.true., .false.])
       call backend % gradient_of_output(evaluated, 2, workspace, value, state_gradient)
    end select
  end subroutine shared_refusal

end program execution_refusal
