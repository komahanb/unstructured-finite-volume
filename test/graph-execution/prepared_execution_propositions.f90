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
contains
  subroutine check_prepared_execution(num_failures)
  integer, intent(inout) :: num_failures
  type(expression) :: x, y, t, law, raw, other, mixed, reference, rebased, fourth
  type(execution_plan) :: plan, small, fourth_plan
  type(execution_vertex), allocatable :: nodes(:)
  type(execution_workspace) :: workspace
  class(execution_backend), allocatable :: backend
  type(derivative_terms) :: qj(0:1), nj(1), result, plain
  type(argument) :: identity
  type(dense_factorisation) :: factor
  type(stored_directed_graph) :: graph
  type(typed_field_domain) :: state_domain, design_domain, coordinate_domain
  type(stored_field) :: fields(3), direction
  type(linearization) :: jacobian
  class(field), allocatable :: output_field
  real(dp), allocatable :: emitted(:)
  real(dp) :: q(0:1), nu(1), position(1), value, expected, g(0:1), gd(1), gp(1), g0(0:1), ref_value
  real(dp) :: directions(2,4), design_directions(4), a(2,2), forward(2), weight(2), reverse(2), solved(2)
  real(dp) :: base, first(3), second(3,3), error, maximum_error
  integer :: i, j, k, failures
  failures=0; maximum_error=0.0_dp
  allocate(cpu_backend :: backend)
  q=[0.7_dp,1.2_dp]; nu=[0.4_dp]; position=[0.3_dp]
  directions=reshape([0.2_dp,-0.3_dp, -0.1_dp,0.4_dp, 0.5_dp,0.2_dp, 0.3_dp,-0.2_dp],[2,4])
  design_directions=[0.2_dp,-0.1_dp,0.05_dp,0.3_dp]
  x=unknown(1); y=unknown(2); t=x*y+x
  ! Repeat t explicitly so sharing, including aliased product operands,
  ! is exercised rather than hidden in an integer-power instruction.
  law=t*t*t+design()*y+coordinate(1)*x
  raw=law; identity=law % argument(1); plan=law % execution()
  call check(plan % num_vertices() < law % num_vertices(),'preparation shares repeated subexpressions')
  nodes=plan % vertices()
  call check(size(nodes)==plan % num_vertices() .and. plan % output()>0,'another backend can inspect the resolved plan')
  call law % prepare_execution()
  call check(law % owns(identity),'preparation preserves operation argument identity')
  call backend % gradient(plan,q,nu,workspace,value,g,position,gd,gp)
  expected=(q(0)*(q(1)+1))**3+nu(1)*q(1)+position(1)*q(0)
  call close(value,expected,'prepared polynomial value')
  call close(g(0),3*q(0)**2*(q(1)+1)**3+position(1),'reverse derivative in first state')
  call close(g(1),3*q(0)**3*(q(1)+1)**2+nu(1),'reverse derivative in second state')
  call close(gd(1),q(1),'reverse derivative in design')
  call close(gp(1),q(0),'reverse derivative in coordinate')
  a(1,:)=g
  other=x*y+x**2; small=other % execution()
  call backend % gradient(small,q,nu,workspace,value,g)
  a(2,:)=g
  call seed(1)
  call backend % terms(plan,qj,nj,workspace,result,position)
  forward(1)=mixed_partial(result)-q(1)*design_directions(1)
  call backend % terms(small,qj,nj,workspace,result)
  forward(2)=mixed_partial(result)
  do i=1,2
     call close(forward(i),dot_product(a(i,:),directions(:,1)),'forward action agrees with reverse rows')
  end do
  weight=[0.6_dp,-0.8_dp]; reverse=matmul(transpose(a),weight)
  call close(dot_product(weight,forward),dot_product(reverse,directions(:,1)),'forward/transpose duality')
  call factor % factorise(a,epsilon(1.0_dp))
  call factor % substituted(matmul(a,directions(:,1)),solved,.false.)
  call check(maxval(abs(solved-directions(:,1)))<1.e-12_dp,'forward solve of prepared Jacobian')
  call factor % substituted(matmul(transpose(a),weight),solved,.true.)
  call check(maxval(abs(solved-weight))<1.e-12_dp,'transpose solve of prepared Jacobian')

  base=q(0)*(q(1)+1)
  do i=1,3
     first(i)=directions(1,i)*(q(1)+1)+q(0)*directions(2,i)
     do j=1,3
        second(i,j)=directions(1,i)*directions(2,j)+directions(1,j)*directions(2,i)
     end do
  end do
  call seed(2)
  call backend % terms(plan,qj,nj,workspace,result,position)
  expected=6*base*first(1)*first(2)+3*base**2*second(1,2) &
       +design_directions(1)*directions(2,2)+design_directions(2)*directions(2,1)
  call close(mixed_partial(result),expected,'mixed second derivative including state/design terms')
  call seed(3)
  call backend % terms(plan,qj,nj,workspace,result,position)
  expected=6*product(first)+6*base*(second(1,2)*first(3)+second(1,3)*first(2)+second(2,3)*first(1))
  call close(mixed_partial(result),expected,'mixed third derivative')
  fourth=on_domain(x**5,law); fourth_plan=fourth % execution()
  call seed(4)
  call backend % terms(fourth_plan,qj,nj,workspace,result,position)
  call close(mixed_partial(result),120*q(0)*product(directions(1,:)),'fourth derivative uses derivatives, not factorial-scaled coefficients')

  ! Two occurrences of the multiplier force the genuine stationarity
  ! path, including the mixed multiplier/state reverse derivative.
  mixed=euler_lagrange(multiplier(1)*raw+multiplier(1)*raw*raw,1)
  reference=raw+raw*raw; plan=mixed % execution()
  call check(plan % varied_multiplier()==1,'non-factorable stationarity retains its output selector')
  call mixed % prepare_execution()
  call backend % gradient(plan,q,nu,workspace,value,g,position,gd,gp)
  call reference % gradient_at(q,nu,ref_value,g0,position)
  call close(value,ref_value,'multiplier stationarity value')
  do i=0,1
     call close(g(i),g0(i),'multiplier stationarity reverse derivative')
  end do
  do k=1,3
     call seed(k)
     call backend % terms(plan,qj,nj,workspace,result,position)
     plain=reference % at_instant(qj,nj,position)
     call close(mixed_partial(result),mixed_partial(plain),'higher derivative of multiplier stationarity')
  end do
  call backend % evaluate(small,q,nu,workspace,value)
  call close(value,q(0)*q(1)+q(0)**2,'workspace reused after a larger stationarity and higher derivatives')

  law=sin(x)+cos(y)+exp(design())+log(x)+sqrt(y)+x/y+x**(-2)+y**1.5_dp+max(0.0_dp,x-0.1_dp)+heaviside(coordinate(1))
  raw=law; plan=law % execution(); call law % prepare_execution()
  call backend % gradient(plan,q,nu,workspace,value,g,position,gd,gp)
  call close(value,raw % value_on(q,nu,position),'elementary-function values')
  call close(g(0),cos(q(0))+1/q(0)+1/q(1)-2/q(0)**3+1,'elementary-function first state derivative')
  call close(g(1),-sin(q(1))+0.5_dp/sqrt(q(1))-q(0)/q(1)**2+1.5_dp*sqrt(q(1)),'elementary-function second state derivative')
  call close(gd(1),exp(nu(1)),'elementary-function design derivative')
  plan=law % execution()
  call check(plan % num_components()==2 .and. plan % num_designs()==1,'cached preparation retains its input layout')
  do k=1,3
     call seed(k)
     result=law % at_instant(qj,nj,position); plain=raw % at_instant(qj,nj,position)
     call close(mixed_partial(result),mixed_partial(plain),'prepared and direct higher-derivative primitive paths')
  end do

  ! The solver-facing operation API remains the same after preparation.
  graph=stored_directed_graph(1,tails=[integer::],heads=[integer::])
  state_domain=typed_field_domain(graph,2); design_domain=typed_field_domain(graph,1)
  coordinate_domain=typed_field_domain(graph,1)
  fields(1)=state_domain % direction(q); fields(2)=design_domain % direction(nu)
  fields(3)=coordinate_domain % direction(position)
  direction=state_domain % direction(directions(:,1))
  jacobian=jacobian_of(law)
  call jacobian % freeze(fields)
  call jacobian % apply(graph,jacobian % bind([direction]),output_field)
  call output_field % real_vector(emitted)
  call close(emitted(1),dot_product(g,directions(:,1)),'existing jacobian_of and apply use prepared execution')
  call law % partial_action(graph,law % bind(fields), &
       [variation(law % argument(1),direction),variation(law % argument(1),direction)],output_field)
  call output_field % real_vector(emitted)
  do i=0,1
     qj(i)=derivative_terms(q(i),2)
     call qj(i) % set_direction(1,directions(i+1,1)); call qj(i) % set_direction(2,directions(i+1,1))
  end do
  nj(1)=derivative_terms(nu(1),2); plain=raw % at_instant(qj,nj,position)
  call close(emitted(1),mixed_partial(plain),'existing partial_action retains second derivatives')

  law=x+y; call law % prepare_execution()
  rebased=on_domain(law,component(x,1)+y)
  call close(rebased % value_on([2.0_dp,99.0_dp,3.0_dp],nu),5.0_dp,'changing the tuple layout invalidates preparation')
  call rebased % prepare_execution()
  call close(rebased % value_on([2.0_dp,99.0_dp,3.0_dp],nu),5.0_dp,'preparation uses the new component indices')
  law=constant(-0.0_dp)+constant(0.0_dp); plan=law % execution()
  call check(plan % num_vertices()==3,'sharing distinguishes signed-zero constants')
  write(*,'(a,es12.4)') 'Maximum scaled error: ',maximum_error
  num_failures=num_failures+failures
  if (failures==0) print *, 'ALL EXECUTION PROPOSITIONS ARE TRUE'
contains
  subroutine seed(n)
    integer, intent(in) :: n
    integer :: a,b
    do a=0,1
       qj(a)=derivative_terms(q(a),n)
       do b=1,n
          call qj(a) % set_direction(b,directions(a+1,b))
       end do
    end do
    nj(1)=derivative_terms(nu(1),n)
    do b=1,n
       call nj(1) % set_direction(b,design_directions(b))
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
end module prepared_execution_propositions
