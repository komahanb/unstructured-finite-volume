! Native execution preserves the prepared plan's numerical contract.
! These checks also run in the dependency-free build, exercising fallback.
module execution_llvm_propositions
  use util_precision, only : dp
  use operation_expression, only : expression, unknown, design, coordinate, multiplier, euler_lagrange
  use operation_expression, only : operator(+), operator(-), operator(*), operator(/), operator(**)
  use operation_expression, only : sin, cos, exp, log, sqrt, max, heaviside
  use operation_execution, only : execution_plan, execution_workspace, cpu_backend
  use operation_execution_llvm, only : llvm_backend, llvm_available, llvm_programs, llvm_evaluations
  use operation_execution_derivative, only : execution_linearization
  use util_derivative_terms, only : derivative_terms, mixed_partial
  use util_factorisation, only : dense_factorisation
  implicit none
  private
  public :: check_execution_llvm
contains
  subroutine check_execution_llvm(failures)
    integer, intent(inout) :: failures
    type(expression) :: law(7), a, b, common, varied
    type(execution_plan) :: plan, small, jacobian
    type(execution_workspace) :: reference, work
    type(execution_linearization) :: lin
    type(cpu_backend) :: cpu
    type(llvm_backend) :: native, copied
    type(derivative_terms) :: qt(0:1), zt(1), rt(7), st(7)
    type(dense_factorisation) :: factor
    real(dp) :: q(0:1), z(1), x(1), r(7), s(7), g(0:1), h(0:1), dg(1), dh(1), gx(1), hx(1), v
    real(dp) :: matrix(2,2), direction(2), weights(2), solved(2), before
    real(dp), allocatable :: entries(:), expected(:), costs(:)
    integer, allocatable :: row(:), argument(:), component(:), schedule(:)
    logical :: chosen(7)
    integer :: i, k, n, initial_programs
    initial_programs = llvm_programs()
    before = real(llvm_evaluations(),dp)
    a=unknown(1);b=unknown(2);common=a*b+sin(a)
    law(1)=common*common+design()*b
    law(2)=exp(common)-coordinate(1)*a
    law(3)=a/b+b**3+sqrt(b)+cos(a)
    law(4)=log(a)*b**1.5_dp+max(0.0_dp,a-0.1_dp)
    law(5)=heaviside(coordinate(1))*b+2.5_dp
    law(6)=a**(-2)+b**(-3)
    law(7)=a*a-b
    plan=execution_plan([(law(i)%execution(),i=1,7)])
    call native%prepare(plan)
    call check(native%available().eqv.llvm_available(),'native preparation follows build availability')
    if (native%available()) then
       costs=native%instruction_costs()
       call check(size(costs)==plan%num_vertices(),'target costs have one entry per vertex')
    end if
    do k=1,3
       q=[0.7_dp+0.01_dp*k,1.2_dp];z=[0.4_dp];x=[0.3_dp]
       call cpu%evaluate_outputs(plan,q,z,reference,r,x)
       call native%evaluate_outputs(plan,q,z,work,s,x)
       call check(maxval(abs(r-s)/max(1.0_dp,abs(r)))<1.e-12_dp,'native values at changed inputs')
       do i=1,7
          g=0;h=0
          call cpu%gradient_of_output(plan,i,reference,v,g,dg,gx)
          call native%gradient_of_output(plan,i,work,v,h,dh,hx)
          call check(maxval(abs(g-h)/max(1.0_dp,abs(g)))<1.e-12_dp,'native workspace gives the CPU state partials')
          call check(maxval(abs(dg-dh))+maxval(abs(gx-hx))<1.e-12_dp,'design and position partials agree')
       end do
    end do
    if (llvm_available()) call check(real(llvm_evaluations(),dp)-before==3.0_dp, &
         'the checked native evaluations executed compiled code')
    ! A compiled plan with a different identity is never used.
    small=law(7)%execution()
    call native%evaluate(small,q,z,work,v)
    call check(abs(v-(q(0)*q(0)-q(1)))<1.e-12_dp,'a different plan takes the CPU fallback')
    ! A masked singular expression must not be evaluated by a larger kernel.
    chosen=.true.;chosen(4)=.false.;q(0)=-0.7_dp
    r=-9;s=-9
    call cpu%evaluate_outputs(plan,q,z,reference,r,x,chosen)
    call native%evaluate_outputs(plan,q,z,work,s,x,chosen)
    call check(s(4)==-9 .and. maxval(abs(r-s))<1.e-12_dp,'changed masks preserve unselected values and domains')
    call native%prepare(plan,selected=chosen)
    call native%evaluate_outputs(plan,q,z,work,s,x,chosen)
    call check(maxval(abs(r-s))<1.e-12_dp,'a compiled selected schedule excludes the invalid logarithm')
    ! Higher terms deliberately use the existing Taylor kernel.
    q=[0.7_dp,1.2_dp]
    do k=1,4
       qt(0)=derivative_terms(q(0),k)
       qt(1)=derivative_terms(q(1),k)
       zt(1)=derivative_terms(z(1),k)
       do n=1,k
          call qt(0)%set_direction(n,0.2_dp/n)
          call qt(1)%set_direction(n,-0.3_dp/n)
          call zt(1)%set_direction(n,0.1_dp/n)
       end do
       call cpu%terms_of_outputs(plan,qt,zt,reference,rt,x)
       call native%terms_of_outputs(plan,qt,zt,work,st,x)
       do i=1,7
          call check(abs(mixed_partial(rt(i))-mixed_partial(st(i)))<1.e-12_dp, &
               'native backend retains higher derivative kernel through order four')
       end do
    end do
    ! An emitted Jacobian is also an ordinary compilable plan.
    small=execution_plan([law(1)%execution(),law(7)%execution()])
    lin=execution_linearization(small)
    call lin%emitted_jacobian(jacobian,row,argument,component,state=.true.,design=.false.,position=.false.)
    call native%prepare(jacobian)
    allocate(entries(jacobian%num_outputs()),expected(jacobian%num_outputs()))
    call cpu%evaluate_outputs(jacobian,q,z,reference,expected)
    call native%evaluate_outputs(jacobian,q,z,work,entries)
    call check(maxval(abs(entries-expected))<1.e-12_dp,'compiled emitted Jacobian agrees')
    matrix=0
    do i=1,size(entries)
       matrix(row(i),component(i)+1)=entries(i)
    end do
    direction=[0.2_dp,-0.7_dp];weights=[-0.4_dp,0.6_dp]
    call check(abs(dot_product(weights,matmul(matrix,direction))- &
         dot_product(matmul(transpose(matrix),weights),direction))<1.e-12_dp,'compiled forward and transpose duality')
    call factor%factorise(matrix,epsilon(1.0_dp))
    call factor%substituted(matmul(matrix,direction),solved,.false.)
    call check(maxval(abs(solved-direction))<1.e-12_dp,'forward solve of compiled Jacobian')
    call factor%substituted(matmul(transpose(matrix),weights),solved,.true.)
    call check(maxval(abs(solved-weights))<1.e-12_dp,'transpose solve of compiled Jacobian')
    copied=native
    call native%close()
    call copied%evaluate_outputs(jacobian,q,z,work,entries)
    call check(.not.copied%available().and.maxval(abs(entries-expected))<1.e-12_dp,'closed copied handles fall back safely')
    call copied%close()
    call native%prepare(plan,schedule=[0])
    call check(.not.native%available(),'a schedule below the vertex range is refused before indexing')
    call native%prepare(plan,schedule=[plan%num_vertices()+1])
    call check(.not.native%available(),'a schedule above the vertex range is refused before indexing')
    call check(llvm_programs()==initial_programs,'explicit close releases every native program')
    print *, 'LLVM execution checks completed; native available: ',llvm_available()
  contains
    subroutine check(satisfied,message)
      logical, intent(in) :: satisfied
      character(*), intent(in) :: message
      if (.not.satisfied) then
         failures=failures+1
         print *, 'FAIL: ',message
      end if
    end subroutine
  end subroutine
end module
