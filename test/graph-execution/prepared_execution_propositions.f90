! The execution laws: preparation preserves values, derivative actions,
! argument identities and component layout. Shared operands accumulate
! every reverse contribution; workspaces may be reused across plans.
module prepared_execution_propositions
  use util_precision, only : dp
  use operation_expression, only : expression, unknown, design, coordinate, constant, multiplier, component, on_domain
  use operation_expression, only : euler_lagrange, operator(+), operator(-), operator(*), operator(/), operator(**)
  use operation_expression, only : sin, cos, exp, log, sqrt, max, heaviside
  use operation_execution, only : execution_plan, execution_vertex, execution_workspace, execution_backend, cpu_backend
  use operation_action, only : argument, binding, variation
  use operation_linearization, only : linearization, jacobian_of
  use field_calculus, only : field
  use field_stored, only : stored_field, typed_field_domain
  use view_directed_stored, only : stored_directed_graph
  use util_derivative_terms, only : derivative_terms, mixed_partial
  use util_factorisation, only : dense_factorisation
  implicit none
  private
  public :: check_prepared_execution
  public :: check_shared_execution
contains
  subroutine check_prepared_execution(num_failures)
  integer, intent(inout) :: num_failures
  type(expression) :: q1, q2, shared_value, law, raw, other, mixed, reference, rebased, fourth
  type(execution_plan) :: plan, small, fourth_plan
  type(execution_vertex), allocatable :: nodes(:)
  type(execution_workspace) :: workspace
  class(execution_backend), allocatable :: backend
  type(derivative_terms) :: q_terms(0:1), z_terms(1), result, plain
  type(argument) :: identity
  type(dense_factorisation) :: factor
  type(stored_directed_graph) :: graph
  type(typed_field_domain) :: state_domain, design_domain, coordinate_domain
  type(stored_field) :: fields(3), direction
  type(linearization) :: jacobian
  class(field), allocatable :: output_field
  real(dp), allocatable :: emitted(:)
  real(dp) :: q(0:1), z(1), position(1), value, expected, state_gradient(0:1), design_gradient(1), &
       & position_gradient(1), reference_gradient(0:1), ref_value
  real(dp) :: directions(2,4), design_directions(4), jacobian_entries(2,2), forward(2), weight(2), reverse(2), solved(2)
  real(dp) :: base, first(3), second(3,3), error, maximum_error
  integer :: i, j, k, failures
  failures=0; maximum_error=0.0_dp
  allocate(cpu_backend :: backend)
  q=[0.7_dp,1.2_dp]; z=[0.4_dp]; position=[0.3_dp]
  directions=reshape([0.2_dp,-0.3_dp, -0.1_dp,0.4_dp, 0.5_dp,0.2_dp, 0.3_dp,-0.2_dp],[2,4])
  design_directions=[0.2_dp,-0.1_dp,0.05_dp,0.3_dp]
  q1=unknown(1); q2=unknown(2); shared_value=q1*q2+q1
  ! Repeat shared_value explicitly so sharing, including aliased product operands,
  ! is exercised rather than hidden in an integer-power instruction.
  law=shared_value*shared_value*shared_value+design()*q2+coordinate(1)*q1
  raw=law; identity=law % argument(1); plan=law % execution()
  call check(plan % num_vertices() < law % num_vertices(),'preparation shares repeated subexpressions')
  nodes=plan % vertices()
  call check(size(nodes)==plan % num_vertices() .and. plan % output()>0,'another backend can inspect the resolved plan')
  call law % prepare_execution()
  call check(law % owns(identity),'preparation preserves operation argument identity')
  call backend % gradient(plan,q,z,workspace,value,state_gradient,position,design_gradient,position_gradient)
  expected=(q(0)*(q(1)+1))**3+z(1)*q(1)+position(1)*q(0)
  call close(value,expected,'prepared polynomial value')
  call close(state_gradient(0),3*q(0)**2*(q(1)+1)**3+position(1),'reverse derivative in first state')
  call close(state_gradient(1),3*q(0)**3*(q(1)+1)**2+z(1),'reverse derivative in second state')
  call close(design_gradient(1),q(1),'reverse derivative in design')
  call close(position_gradient(1),q(0),'reverse derivative in coordinate')
  jacobian_entries(1,:)=state_gradient
  other=q1*q2+q1**2; small=other % execution()
  call backend % gradient(small,q,z,workspace,value,state_gradient)
  jacobian_entries(2,:)=state_gradient
  call seed(1)
  call backend % terms(plan,q_terms,z_terms,workspace,result,position)
  forward(1)=mixed_partial(result)-q(1)*design_directions(1)
  call backend % terms(small,q_terms,z_terms,workspace,result)
  forward(2)=mixed_partial(result)
  do i=1,2
     call close(forward(i),dot_product(jacobian_entries(i,:),directions(:,1)),'forward action agrees with reverse rows')
  end do
  weight=[0.6_dp,-0.8_dp]; reverse=matmul(transpose(jacobian_entries),weight)
  call close(dot_product(weight,forward),dot_product(reverse,directions(:,1)),'forward/transpose duality')
  call factor % factorise(jacobian_entries,epsilon(1.0_dp))
  call factor % substituted(matmul(jacobian_entries,directions(:,1)),solved,.false.)
  call check(maxval(abs(solved-directions(:,1)))<1.e-12_dp,'forward solve of prepared Jacobian')
  call factor % substituted(matmul(transpose(jacobian_entries),weight),solved,.true.)
  call check(maxval(abs(solved-weight))<1.e-12_dp,'transpose solve of prepared Jacobian')

  base=q(0)*(q(1)+1)
  do i=1,3
     first(i)=directions(1,i)*(q(1)+1)+q(0)*directions(2,i)
     do j=1,3
        second(i,j)=directions(1,i)*directions(2,j)+directions(1,j)*directions(2,i)
     end do
  end do
  call seed(2)
  call backend % terms(plan,q_terms,z_terms,workspace,result,position)
  expected=6*base*first(1)*first(2)+3*base**2*second(1,2) &
       +design_directions(1)*directions(2,2)+design_directions(2)*directions(2,1)
  call close(mixed_partial(result),expected,'mixed second derivative including state/design terms')
  call seed(3)
  call backend % terms(plan,q_terms,z_terms,workspace,result,position)
  expected=6*product(first)+6*base*(second(1,2)*first(3)+second(1,3)*first(2)+second(2,3)*first(1))
  call close(mixed_partial(result),expected,'mixed third derivative')
  fourth=on_domain(q1**5,law); fourth_plan=fourth % execution()
  call seed(4)
  call backend % terms(fourth_plan,q_terms,z_terms,workspace,result,position)
  call close(mixed_partial(result),120*q(0)*product(directions(1,:)), &
       & 'fourth derivative uses derivatives, not factorial-scaled coefficients')

  ! Two occurrences of the multiplier force the genuine stationarity
  ! path, including the mixed multiplier/state reverse derivative.
  mixed=euler_lagrange(multiplier(1)*raw+multiplier(1)*raw*raw,1)
  reference=raw+raw*raw; plan=mixed % execution()
  call check(plan % varied_multiplier()==1,'non-factorable stationarity retains its output selector')
  call mixed % prepare_execution()
  call backend % gradient(plan,q,z,workspace,value,state_gradient,position,design_gradient,position_gradient)
  call reference % gradient_at(q,z,ref_value,reference_gradient,position)
  call close(value,ref_value,'multiplier stationarity value')
  do i=0,1
     call close(state_gradient(i),reference_gradient(i),'multiplier stationarity reverse derivative')
  end do
  do k=1,3
     call seed(k)
     call backend % terms(plan,q_terms,z_terms,workspace,result,position)
     plain=reference % at_instant(q_terms,z_terms,position)
     call close(mixed_partial(result),mixed_partial(plain),'higher derivative of multiplier stationarity')
  end do
  call backend % evaluate(small,q,z,workspace,value)
  call close(value,q(0)*q(1)+q(0)**2,'workspace reused after a larger stationarity and higher derivatives')

  law=sin(q1)+cos(q2)+exp(design())+log(q1)+sqrt(q2)+q1/q2+q1**(-2)+q2**1.5_dp+max(0.0_dp,q1-0.1_dp)+heaviside(coordinate(1))
  raw=law; plan=law % execution(); call law % prepare_execution()
  call backend % gradient(plan,q,z,workspace,value,state_gradient,position,design_gradient,position_gradient)
  call close(value,raw % value_on(q,z,position),'elementary-function values')
  call close(state_gradient(0),cos(q(0))+1/q(0)+1/q(1)-2/q(0)**3+1,'elementary-function first state derivative')
  call close(state_gradient(1),-sin(q(1))+0.5_dp/sqrt(q(1))-q(0)/q(1)**2+1.5_dp*sqrt(q(1)), &
       & 'elementary-function second state derivative')
  call close(design_gradient(1),exp(z(1)),'elementary-function design derivative')
  plan=law % execution()
  call check(plan % num_components()==2 .and. plan % num_designs()==1,'cached preparation retains its input layout')
  do k=1,3
     call seed(k)
     result=law % at_instant(q_terms,z_terms,position); plain=raw % at_instant(q_terms,z_terms,position)
     call close(mixed_partial(result),mixed_partial(plain),'prepared and direct higher-derivative primitive paths')
  end do

  ! The solver-facing operation API remains the same after preparation.
  graph=stored_directed_graph(1,tails=[integer::],heads=[integer::])
  state_domain=typed_field_domain(graph,2); design_domain=typed_field_domain(graph,1)
  coordinate_domain=typed_field_domain(graph,1)
  fields(1)=state_domain % direction(q); fields(2)=design_domain % direction(z)
  fields(3)=coordinate_domain % direction(position)
  direction=state_domain % direction(directions(:,1))
  jacobian=jacobian_of(law)
  call jacobian % freeze(fields)
  call jacobian % apply(graph,jacobian % bind([direction]),output_field)
  call output_field % real_vector(emitted)
  call close(emitted(1),dot_product(state_gradient,directions(:,1)),'existing jacobian_of and apply use prepared execution')
  call law % partial_action(graph,law % bind(fields), &
       [variation(law % argument(1),direction),variation(law % argument(1),direction)],output_field)
  call output_field % real_vector(emitted)
  do i=0,1
     q_terms(i)=derivative_terms(q(i),2)
     call q_terms(i) % set_direction(1,directions(i+1,1)); call q_terms(i) % set_direction(2,directions(i+1,1))
  end do
  z_terms(1)=derivative_terms(z(1),2); plain=raw % at_instant(q_terms,z_terms,position)
  call close(emitted(1),mixed_partial(plain),'existing partial_action retains second derivatives')

  law=q1+q2; call law % prepare_execution()
  rebased=on_domain(law,component(q1,1)+q2)
  call close(rebased % value_on([2.0_dp,99.0_dp,3.0_dp],z),5.0_dp,'changing the tuple layout invalidates preparation')
  call rebased % prepare_execution()
  call close(rebased % value_on([2.0_dp,99.0_dp,3.0_dp],z),5.0_dp,'preparation uses the new component indices')
  law=constant(-0.0_dp)+constant(0.0_dp); plan=law % execution()
  call check(plan % num_vertices()==3,'sharing distinguishes signed-zero constants')
  call check_shared_execution(failures,maximum_error)
  write(*,'(a,es12.4)') 'Maximum scaled error: ',maximum_error
  num_failures=num_failures+failures
  if (failures==0) print *, 'ALL EXECUTION PROPOSITIONS ARE TRUE'
contains
  subroutine seed(n)
    integer, intent(in) :: n
    integer :: state_component,b
    do state_component=0,1
       q_terms(state_component)=derivative_terms(q(state_component),n)
       do b=1,n
          call q_terms(state_component) % set_direction(b,directions(state_component+1,b))
       end do
    end do
    z_terms(1)=derivative_terms(z(1),n)
    do b=1,n
       call z_terms(1) % set_direction(b,design_directions(b))
    end do
  end subroutine
  subroutine close(actual,expected,label)
    real(dp), intent(in) :: actual,expected
    character(len=*), intent(in) :: label
    error=abs(actual-expected)/max(1.0_dp,abs(expected))
    maximum_error=max(maximum_error,error)
    call check(error<2.e-12_dp,label)
    if (.not.(error<2.e-12_dp)) print *, ' actual/expected:',actual,expected
  end subroutine
  subroutine check(satisfied,label)
    logical, intent(in) :: satisfied
    character(len=*), intent(in) :: label
    if (satisfied) then
       print *, 'PASS: ',label
    else
       failures=failures+1
       print *, 'FAIL: ',label
    end if
  end subroutine
end subroutine check_prepared_execution

  !=====================================================================
  ! Sharing between laws. Local residuals R_o(q, z, position) of one
  ! point, on one state tuple q = (q_0, q_1), one design z and one
  ! coordinate of the position, share the nonlinear term
  !
  !      s   = q_0 q_1 + sin(q_0)
  !      R_1 = s^2 + z q_1          R_2 = exp(s) - position_1 q_0
  !      R_3 = s                    R_4 = R_1          R_5 = 5/2
  !
  ! as the outputs of one plan: a repeated operand (s s), an output
  ! inside another's ancestry (R_3), a duplicate (R_4) and a constant
  ! (R_5). Every value, local partial and derivative term equals the
  ! analytic one and the law's own scalar plan; the 2 x 2 matrix of the
  ! partials of (R_1, R_2) in q is checked by its actions and solves.
  ! Directions: direction(:, k) in q and design_direction(k) in z, for
  ! k = 1..4. Every call goes through a polymorphic backend.
  !=====================================================================
  subroutine check_shared_execution(failures, maximum_error)
  integer, intent(inout) :: failures
  real(dp), intent(inout) :: maximum_error
  integer, parameter :: outputs = 5
  ! an order of gradients that alternates the multipliers held
  integer, parameter :: gradient_order(5) = [1, 2, 4, 3, 2]
  type(expression) :: state_0, state_1, base, residuals(outputs), lagrangian, stationary(4), guarded(2)
  type(expression) :: summed, rebased_sum, rebased_product
  type(execution_plan) :: plans(outputs), shared, copied, stationary_plans(4), varied, guarded_parts(2), guarded_plan
  type(execution_plan) :: zero_parts(2), signed, layout_parts(2), layout
  type(execution_workspace) :: workspace, scalar_workspace
  class(execution_backend), allocatable :: backend
  type(derivative_terms) :: qj(0:1), zj(1), results(outputs), varied_results(4), own
  type(dense_factorisation) :: factor
  real(dp) :: q(0:1), z(1), position(1), output_values(outputs), first_values(outputs), varied_values(4)
  real(dp) :: exact_values(outputs), state_partial(0:1,outputs), design_partial(outputs), position_partial(outputs)
  real(dp) :: state_gradient(0:1), design_gradient(1), position_gradient(1), scalar_gradient(0:1), value
  real(dp) :: direction(2,4), design_direction(4), jacobian(2,2), action(2), weight(2), solved(2), expected
  real(dp) :: guarded_values(2), zero_values(2), layout_values(2), no_state(0)
  integer :: o, i, sum_vertices
  real(dp) :: error

  allocate(cpu_backend :: backend)
  q = [0.7_dp, 1.2_dp]; z = [0.4_dp]; position = [0.3_dp]
  direction = reshape([0.2_dp,-0.3_dp, -0.1_dp,0.4_dp, 0.5_dp,0.2_dp, 0.3_dp,-0.2_dp],[2,4])
  design_direction = [0.2_dp,-0.1_dp,0.05_dp,0.3_dp]
  state_0 = unknown(1); state_1 = unknown(2)
  residuals(3) = state_0*state_1 + sin(state_0)
  residuals(1) = residuals(3)*residuals(3) + design()*state_1
  residuals(2) = exp(residuals(3)) - coordinate(1)*state_0
  residuals(4) = residuals(1)
  residuals(5) = constant(2.5_dp)
  base = residuals(1) + residuals(2)
  sum_vertices = 0
  do o = 1, outputs
     residuals(o) = on_domain(residuals(o), base)
     plans(o) = residuals(o) % execution()
     sum_vertices = sum_vertices + plans(o) % num_vertices()
  end do
  shared = execution_plan(plans)
  call check(shared % num_outputs()==outputs .and. shared % num_vertices() < sum_vertices, &
       'laws on one tuple share their common vertices')
  call check(shared % output(4)==shared % output(1) .and. shared % output()==shared % output(1), &
       'a duplicate output keeps its place and names the same vertex')
  call check(shared % output(3) < shared % num_vertices() .and. shared % output(3) /= shared % output(1), &
       'an output inside another output''s ancestry is a distinct, non-last output')
  call check(all([(shared % varied_multiplier(o)==0, o=1,outputs)]), 'value outputs carry no varied multiplier')

  ! values and local partials in q, z and the position
  call exact(q, z(1), position(1))
  call backend % evaluate_outputs(shared, q, z, workspace, output_values, position)
  first_values = output_values
  do o = 1, outputs
     call close(output_values(o), exact_values(o), 'shared value of each output')
  end do
  copied = shared
  do o = 1, outputs
     state_gradient = 0.0_dp
     call backend % gradient_of_output(copied, o, workspace, value, state_gradient, design_gradient, position_gradient)
     call close(value, exact_values(o), 'value returned with a local partial')
     do i = 0, 1
        call close(state_gradient(i), state_partial(i,o), 'shared local partial in the state, a copy of the plan')
     end do
     call close(design_gradient(1), design_partial(o), 'shared local partial in the design')
     call close(position_gradient(1), position_partial(o), 'shared local partial in the coordinate')
     call backend % gradient(plans(o), q, z, scalar_workspace, value, scalar_gradient, position)
     do i = 0, 1
        call close(state_gradient(i), scalar_gradient(i), 'shared and scalar local partials agree')
     end do
     if (o <= 2) jacobian(o,:) = state_gradient
  end do
  state_gradient = 7.0_dp
  call backend % gradient_of_output(shared, 5, workspace, value, state_gradient)
  call check(all(state_gradient == 7.0_dp), 'a sparse partial leaves components its output does not read')
  call backend % gradient(shared, q, z, scalar_workspace, value, scalar_gradient, position)
  call close(scalar_gradient(0), state_partial(0,1), 'the scalar interface reads the first output of a shared plan')
  call backend % evaluate_outputs(shared, q, z, workspace, output_values, position, selected=[(.true., o=1,outputs)])
  call check(all(output_values == first_values), 'an all-true selection equals the unselected evaluation')

  ! the 2 x 2 local partials of (R_1, R_2) in q: actions, duality and solves
  call seed(1, .false.)
  call backend % terms_of_outputs(shared, qj, zj, workspace, results, position)
  do o = 1, 2
     action(o) = mixed_partial(results(o))
     call close(action(o), dot_product(jacobian(o,:), direction(:,1)), 'shared forward action equals the partials')
  end do
  weight = [0.6_dp, -0.8_dp]
  call close(dot_product(weight, action), dot_product(matmul(transpose(jacobian), weight), direction(:,1)), &
       'shared forward and transpose actions are dual')
  call factor % factorise(jacobian, epsilon(1.0_dp))
  call factor % substituted(matmul(jacobian, direction(:,1)), solved, .false.)
  call check(maxval(abs(solved - direction(:,1))) < 1.e-12_dp, 'forward solve with the shared partials')
  call factor % substituted(matmul(transpose(jacobian), weight), solved, .true.)
  call check(maxval(abs(solved - weight)) < 1.e-12_dp, 'transpose solve with the shared partials')

  ! new inputs give new values and partials, never the earlier ones
  q = [1.1_dp, -0.4_dp]; z = [0.9_dp]; position = [-0.2_dp]
  call exact(q, z(1), position(1))
  call backend % evaluate_outputs(shared, q, z, workspace, output_values, position)
  do o = 1, outputs
     call close(output_values(o), exact_values(o), 'values at new inputs')
  end do
  state_gradient = 0.0_dp
  call backend % gradient_of_output(shared, 1, workspace, value, state_gradient)
  call close(state_gradient(0), state_partial(0,1), 'partials at new inputs, not the earlier ones')
  call close(state_gradient(1), state_partial(1,1), 'partials at new inputs, not the earlier ones')

  ! a scalar call on a separate workspace leaves the evaluation intact;
  ! on this workspace it is followed by a new evaluation
  call backend % evaluate(plans(2), q, z, scalar_workspace, value, position)
  call backend % gradient_of_output(shared, 2, workspace, value, state_gradient)
  call close(state_gradient(1), state_partial(1,2), 'a scalar call on another workspace keeps the evaluation')
  call backend % evaluate(plans(2), q, z, workspace, value, position)
  call backend % evaluate_outputs(shared, q, z, workspace, output_values, position)
  call backend % gradient_of_output(shared, 2, workspace, value, state_gradient)
  call close(state_gradient(0), state_partial(0,2), 'an evaluation after a scalar call on the workspace')

  ! second, third and fourth derivative terms: analytic and scalar
  call seed(2, .true.)
  call backend % terms_of_outputs(shared, qj, zj, workspace, results, position)
  expected = 2*first_of(1)*first_of(2) + 2*s_value()*second_of(1,2) &
       + design_direction(1)*direction(2,2) + design_direction(2)*direction(2,1)
  call close(mixed_partial(results(1)), expected, 'shared Hessian contraction of R_1')
  call close(mixed_partial(results(2)), exp(s_value())*(first_of(1)*first_of(2) + second_of(1,2)), &
       'shared Hessian contraction of R_2')
  call close(mixed_partial(results(3)), second_of(1,2), 'shared Hessian contraction of R_3')
  call close(mixed_partial(results(5)), 0.0_dp, 'a constant output has no second derivative')
  call compare_scalar('shared and scalar second derivatives')
  call seed(3, .true.)
  call backend % terms_of_outputs(shared, qj, zj, workspace, results, position)
  expected = exp(s_value())*(first_of(1)*first_of(2)*first_of(3) + second_of(1,2)*first_of(3) &
       + second_of(1,3)*first_of(2) + second_of(2,3)*first_of(1) - cos(q(0))*product(direction(1,1:3)))
  call close(mixed_partial(results(2)), expected, 'shared mixed third derivative of R_2')
  call compare_scalar('shared and scalar third derivatives')
  call seed(4, .false.)
  call backend % terms_of_outputs(shared, qj, zj, workspace, results, position)
  call close(mixed_partial(results(3)), sin(q(0))*product(direction(1,:)), 'shared mixed fourth derivative of R_3')
  call compare_scalar('shared and scalar fourth derivatives')

  ! Constraint multipliers lambda_1, lambda_2 of a Lagrangian read
  ! twice each: its stationarities are not factors, each output is the
  ! Lagrangian's partial in its own multiplier, at lambda = 0
  !
  !      L = lambda_1 R_1 + lambda_1^2 R_2 + lambda_2 R_2 + lambda_2 lambda_1 R_3
  !      dL/dlambda_1 = R_1,  dL/dlambda_2 = R_2
  lagrangian = multiplier(1)*residuals(1) + multiplier(1)*multiplier(1)*residuals(2) &
       + multiplier(2)*residuals(2) + multiplier(2)*multiplier(1)*residuals(3)
  stationary(1) = euler_lagrange(lagrangian, 1)
  stationary(2) = euler_lagrange(lagrangian, 2)
  stationary(3) = on_domain(residuals(3), lagrangian)
  stationary(4) = euler_lagrange(lagrangian, 1)
  do o = 1, 4
     stationary_plans(o) = stationary(o) % execution()
  end do
  varied = execution_plan(stationary_plans)
  call check(varied % varied_multiplier(1)==1 .and. varied % varied_multiplier(2)==2 .and. &
       varied % varied_multiplier(3)==0 .and. varied % varied_multiplier(4)==1, &
       'each output retains its own multiplier selector')
  call backend % evaluate_outputs(varied, q, z, workspace, varied_values, position)
  call close(varied_values(1), exact_values(1), 'stationarity in lambda_1 with other selectors in the batch')
  call close(varied_values(2), exact_values(2), 'stationarity in lambda_2 with other selectors in the batch')
  call close(varied_values(3), exact_values(3), 'value output beside stationarities')
  call close(varied_values(4), exact_values(1), 'duplicate stationarity')
  do i = 1, size(gradient_order)
     o = gradient_order(i)
     state_gradient = 0.0_dp
     call backend % gradient_of_output(varied, o, workspace, value, state_gradient)
     call close(state_gradient(0), state_partial(0,merge(1,o,o==4)), 'stationarity partials in any order')
     call close(state_gradient(1), state_partial(1,merge(1,o,o==4)), 'stationarity partials in any order')
  end do
  varied_values = -99.0_dp
  call backend % evaluate_outputs(varied, q, z, workspace, varied_values, position, selected=[.true.,.false.,.true.,.false.])
  call check(varied_values(2) == -99.0_dp .and. varied_values(4) == -99.0_dp, 'an output not selected keeps its entry')
  call close(varied_values(1), exact_values(1), 'selected stationarity')
  call close(varied_values(3), exact_values(3), 'selected value output')
  state_gradient = 0.0_dp
  call backend % gradient_of_output(varied, 3, workspace, value, state_gradient)
  call close(state_gradient(0), state_partial(0,3), 'partial of a selected value output beside stationarities')
  call seed(2, .true.)
  call backend % terms_of_outputs(varied, qj, zj, workspace, varied_results, position)
  expected = 2*first_of(1)*first_of(2) + 2*s_value()*second_of(1,2) &
       + design_direction(1)*direction(2,2) + design_direction(2)*direction(2,1)
  call close(mixed_partial(varied_results(1)), expected, 'second derivative of a stationarity in a batch')
  call close(mixed_partial(varied_results(4)), expected, 'second derivative of a duplicate stationarity')
  call close(mixed_partial(varied_results(2)), exp(s_value())*(first_of(1)*first_of(2) + second_of(1,2)), &
       'second derivative of another multiplier''s stationarity')
  call close(mixed_partial(varied_results(3)), second_of(1,2), 'second derivative of a value output beside them')

  ! a law not selected is not evaluated outside its domain: log(q_0)
  ! at q_0 < 0, where only q_0 q_1 is requested
  guarded(1) = on_domain(log(state_0), base)
  guarded(2) = on_domain(state_0*state_1, base)
  guarded_parts(1) = guarded(1) % execution(); guarded_parts(2) = guarded(2) % execution()
  guarded_plan = execution_plan(guarded_parts)
  guarded_values = 99.0_dp
  call backend % evaluate_outputs(guarded_plan, [-1.0_dp, 2.0_dp], z, workspace, guarded_values, position, &
       selected=[.false., .true.])
  call check(guarded_values(1) == 99.0_dp, 'an inactive output outside its domain is not evaluated')
  call close(guarded_values(2), -2.0_dp, 'the active output beside an inactive one')
  state_gradient = 0.0_dp
  call backend % gradient_of_output(guarded_plan, 2, workspace, value, state_gradient)
  call close(state_gradient(0), 2.0_dp, 'partial of the active output beside an inactive one')
  call close(state_gradient(1), -1.0_dp, 'partial of the active output beside an inactive one')

  ! the workspace of a small plan serves a large one again
  q = [0.7_dp, 1.2_dp]; z = [0.4_dp]; position = [0.3_dp]
  call exact(q, z(1), position(1))
  call backend % evaluate_outputs(shared, q, z, workspace, output_values, position)
  do o = 1, outputs
     call close(output_values(o), first_values(o), 'a workspace reused from a small plan to a large one')
  end do
  state_gradient = 0.0_dp
  call backend % gradient_of_output(shared, 2, workspace, value, state_gradient)
  call close(state_gradient(0), state_partial(0,2), 'partials after reuse from a small plan')

  ! signed zeros are distinct outputs
  summed = constant(-0.0_dp); zero_parts(1) = summed % execution()
  summed = constant(0.0_dp); zero_parts(2) = summed % execution()
  signed = execution_plan(zero_parts)
  call backend % evaluate_outputs(signed, no_state, z, workspace, zero_values)
  call check(signed % num_vertices()==2 .and. signed % output(1) /= signed % output(2), &
       'composition distinguishes signed-zero constants')
  call check(sign(1.0_dp, zero_values(1)) < 0.0_dp .and. sign(1.0_dp, zero_values(2)) > 0.0_dp, &
       'signed-zero outputs keep their signs')

  ! a changed tuple layout gives new component indices in a composition
  summed = state_0 + state_1; call summed % prepare_execution()
  rebased_sum = on_domain(summed, component(state_0,1) + state_1)
  rebased_product = on_domain(state_0*state_1, component(state_0,1) + state_1)
  layout_parts(1) = rebased_sum % execution(); layout_parts(2) = rebased_product % execution()
  layout = execution_plan(layout_parts)
  call backend % evaluate_outputs(layout, [2.0_dp, 99.0_dp, 3.0_dp], z, workspace, layout_values)
  call check(layout % num_components()==3, 'a composition keeps the new tuple layout')
  call close(layout_values(1), 5.0_dp, 'a rebased law in a composition reads the new indices')
  call close(layout_values(2), 6.0_dp, 'a rebased law in a composition reads the new indices')
contains
  ! the analytic values and local partials of the outputs
  subroutine exact(state, design_value, coordinate_value)
    real(dp), intent(in) :: state(0:1), design_value, coordinate_value
    real(dp) :: s, s_q0, s_q1
    s = state(0)*state(1) + sin(state(0)); s_q0 = state(1) + cos(state(0)); s_q1 = state(0)
    exact_values = [s*s + design_value*state(1), exp(s) - coordinate_value*state(0), s, &
         s*s + design_value*state(1), 2.5_dp]
    state_partial(:,1) = [2*s*s_q0, 2*s*s_q1 + design_value]
    state_partial(:,2) = [exp(s)*s_q0 - coordinate_value, exp(s)*s_q1]
    state_partial(:,3) = [s_q0, s_q1]
    state_partial(:,4) = state_partial(:,1)
    state_partial(:,5) = 0.0_dp
    design_partial = [state(1), 0.0_dp, 0.0_dp, state(1), 0.0_dp]
    position_partial = [0.0_dp, -state(0), 0.0_dp, 0.0_dp, 0.0_dp]
  end subroutine
  real(dp) function s_value()
    s_value = q(0)*q(1) + sin(q(0))
  end function
  ! the derivative of s along direction k, and along directions k and l
  real(dp) function first_of(k)
    integer, intent(in) :: k
    first_of = (q(1) + cos(q(0)))*direction(1,k) + q(0)*direction(2,k)
  end function
  real(dp) function second_of(k, l)
    integer, intent(in) :: k, l
    second_of = direction(1,k)*direction(2,l) + direction(1,l)*direction(2,k) - sin(q(0))*direction(1,k)*direction(1,l)
  end function
  subroutine seed(n, with_design)
    integer, intent(in) :: n
    logical, intent(in) :: with_design
    integer :: c, k
    do c = 0, 1
       qj(c) = derivative_terms(q(c), n)
       do k = 1, n
          call qj(c) % set_direction(k, direction(c+1,k))
       end do
    end do
    zj(1) = derivative_terms(z(1), n)
    do k = 1, n
       if (with_design) call zj(1) % set_direction(k, design_direction(k))
    end do
  end subroutine
  subroutine compare_scalar(label)
    character(len=*), intent(in) :: label
    integer :: k
    do k = 1, outputs
       call backend % terms(plans(k), qj, zj, scalar_workspace, own, position)
       call close(mixed_partial(results(k)), mixed_partial(own), label)
    end do
  end subroutine
  subroutine close(actual, expected, label)
    real(dp), intent(in) :: actual, expected
    character(len=*), intent(in) :: label
    error = abs(actual - expected)/max(1.0_dp, abs(expected))
    maximum_error = max(maximum_error, error)
    call check(error < 2.e-12_dp, label)
    if (.not. (error < 2.e-12_dp)) print *, ' actual/expected:', actual, expected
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
  end subroutine check_shared_execution
end module prepared_execution_propositions
