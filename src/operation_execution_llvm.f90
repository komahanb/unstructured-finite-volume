! LLVM is an optional execution backend of an unchanged prepared plan.
! Preparation is impure; the numerical CPU backend retains its purity.
! Native code belongs to the C++ runtime. Backend copies are checked
! views of one code handle; close invalidates those views, after which
! they use the CPU implementation. An executing call retains native code
! until it returns, including when another thread closes the handle.
! The runtime releases remaining code on process exit. No input values
! are cached by the compiler, and no fast-math flags are introduced.
module operation_execution_llvm
  use iso_fortran_env, only : int64
  use iso_c_binding, only : c_int, c_int64_t, c_double, c_char, c_null_char
  use util_precision, only : dp
  use util_derivative_terms, only : derivative_terms
  use token_identity, only : token
  use operation_execution, only : execution_backend, cpu_backend, execution_plan, execution_workspace
  use operation_execution, only : execution_vertex, compiled_values, evaluate_vertices, EXEC_VERTEX_DERIVATIVE
  implicit none
  private
  public :: llvm_backend, llvm_available, llvm_programs, llvm_evaluations, llvm_fallbacks

  type, extends(execution_backend) :: llvm_backend
     private
     type(token) :: identity
     integer(c_int64_t) :: code = 0
     integer, allocatable :: schedule(:)
     logical, allocatable :: chosen(:)
     logical :: vertices_only = .false.
     real(dp), allocatable :: costs(:)
     character(len=:), allocatable :: diagnostic
   contains
     procedure :: prepare
     procedure :: close
     procedure :: available
     procedure :: instruction_costs
     procedure :: reason
     procedure :: evaluate => llvm_value
     procedure :: gradient => llvm_gradient
     procedure :: terms => llvm_terms
     procedure :: evaluate_outputs => llvm_outputs
     procedure :: gradient_of_output => llvm_output_gradient
     procedure :: terms_of_outputs => llvm_output_terms
     procedure :: evaluate_vertices => llvm_vertices
     procedure, private :: matching
     procedure, private :: execute
  end type

  interface
     integer(c_int64_t) function native_evaluations() bind(c, name='ufvm_llvm_evaluations')
       import :: c_int64_t
     end function
     integer(c_int64_t) function native_fallbacks() bind(c, name='ufvm_llvm_fallbacks')
       import :: c_int64_t
     end function
     subroutine native_fallback() bind(c, name='ufvm_llvm_fallback')
     end subroutine
     integer(c_int) function native_available() bind(c, name='ufvm_llvm_available')
       import :: c_int
     end function
     integer(c_int) function native_present(code) bind(c, name='ufvm_llvm_present')
       import :: c_int, c_int64_t
       integer(c_int64_t), value :: code
     end function
     integer(c_int) function native_programs() bind(c, name='ufvm_llvm_programs')
       import :: c_int
     end function
     function native_prepare(n, kind, first, second, argument, field, order, component, coefficient, &
          ns, schedule, nr, ends, no, outputs, selected, costs, message, capacity) result(code) bind(c, name='ufvm_llvm_prepare')
       import :: c_int, c_int64_t, c_double, c_char
       integer(c_int), value :: n, ns, nr, no, capacity
       integer(c_int), intent(in) :: kind(*), first(*), second(*), argument(*), field(*), order(*), component(*)
       integer(c_int), intent(in) :: schedule(*), ends(*), outputs(*), selected(*)
       real(c_double), intent(in) :: coefficient(*)
       real(c_double), intent(out) :: costs(*)
       character(c_char), intent(out) :: message(*)
       integer(c_int64_t) :: code
     end function
     integer(c_int) function native_evaluate(code, q, z, position, vertices, outputs) bind(c, name='ufvm_llvm_evaluate')
       import :: c_int, c_int64_t, c_double
       integer(c_int64_t), value :: code
       real(c_double), intent(in) :: q(*), z(*), position(*)
       real(c_double), intent(inout) :: vertices(*), outputs(*)
     end function
     subroutine native_close(code) bind(c, name='ufvm_llvm_close')
       import :: c_int64_t
       integer(c_int64_t), value :: code
     end subroutine
  end interface
contains
  integer(int64) function llvm_evaluations()
    llvm_evaluations = int(native_evaluations(),int64)
  end function

  integer(int64) function llvm_fallbacks()
    llvm_fallbacks = int(native_fallbacks(),int64)
  end function

  logical function llvm_available()
    llvm_available = dp == c_double .and. native_available() /= 0
  end function

  integer function llvm_programs()
    llvm_programs = native_programs()
  end function

  subroutine prepare(this, plan, selected, schedule)
    class(llvm_backend), intent(inout) :: this
    type(execution_plan), intent(in) :: plan
    logical, intent(in), optional :: selected(:)
    integer, intent(in), optional :: schedule(:)
    type(execution_vertex), allocatable :: nodes(:)
    logical, allocatable :: needed(:)
    integer, allocatable :: path(:), roots(:), selectors(:), ends(:)
    real(c_double), allocatable :: estimates(:)
    character(c_char) :: message(1024)
    integer :: o, i, n
    call this % close()
    this % identity = plan % identity_token()
    this % diagnostic = ''
    this % chosen = [(.true., o=1,plan % num_outputs())]
    if (present(selected)) this % chosen = selected
    if (size(this % chosen) /= plan % num_outputs()) error stop 'operation_execution_llvm: output selection size differs'
    this % vertices_only = present(schedule)
    nodes = plan % vertices(); n = size(nodes)
    roots = [(plan % output(o), o=1,plan % num_outputs())]
    selectors = [(plan % varied_multiplier(o), o=1,plan % num_outputs())]
    if (.not. llvm_available()) then
       this % diagnostic = 'LLVM is unavailable for this build or precision'; return
    end if
    if (.not. present(schedule) .and. any(this % chosen .and. selectors /= 0)) then
       this % diagnostic = 'Varied multiplier outputs use the CPU backend until lowered'; return
    end if
    if (present(schedule)) then
       this % schedule = schedule
       this % chosen = .false.
    else
       allocate(needed(n), source=.false.)
       do o=1,size(roots)
          if (.not. this % chosen(o)) cycle
          path = plan % ancestry_vertices(o); needed(path) = .true.
       end do
       path = plan % live_vertices()
       this % schedule = pack(path, needed(path))
    end if
    if (any(this % schedule < 1) .or. any(this % schedule > n)) then
       this % diagnostic = 'A scheduled vertex is outside the prepared plan'; return
    end if
    if (any(nodes(this % schedule) % kind == EXEC_VERTEX_DERIVATIVE)) then
       this % diagnostic = 'Unresolved derivative instructions use the CPU backend'; return
    end if
    ! Residual-output incidence supplies compilation boundaries. Shared
    ! ancestors remain in the workspace and are never recomputed by a
    ! later region. This is a fixed restriction of the schedule, not a
    ! claim that the region cuts minimise compilation time.
    if (size(this % schedule)==0) then
       this % diagnostic = 'An empty demand uses the CPU backend'; return
    end if
    if (.not. allocated(needed)) allocate(needed(n))
    needed = .false.; needed(roots) = .true.
    ends = pack([(i,i=1,size(this % schedule))],needed(this % schedule))
    if (size(ends)==0) then
       ends = [size(this % schedule)]
    else if (ends(size(ends))/=size(this % schedule)) then
       ends = [ends,size(this % schedule)]
    end if
    allocate(estimates(n)); message = c_null_char
    this % code = native_prepare(int(n,c_int), int(nodes % kind,c_int), int(nodes % first,c_int), &
         int(nodes % second,c_int), int(nodes % argument,c_int), int(nodes % field,c_int), &
         int(nodes % order,c_int), int(nodes % component,c_int), real(nodes % coefficient,c_double), &
         int(size(this % schedule),c_int), int(this % schedule,c_int), int(size(ends),c_int), int(ends,c_int), &
         int(size(roots),c_int), int(roots,c_int), &
         int(merge(1,0,this % chosen),c_int), estimates, message, int(size(message),c_int))
    if (this % code /= 0) this % costs = real(estimates,dp)
    do i=1,size(message)
       if (message(i) == c_null_char) exit
       this % diagnostic = this % diagnostic // message(i)
    end do
  end subroutine

  subroutine close(this)
    class(llvm_backend), intent(inout) :: this
    if (this % code /= 0) call native_close(this % code)
    this % code = 0
    if (allocated(this % costs)) deallocate(this % costs)
    if (allocated(this % schedule)) deallocate(this % schedule)
    if (allocated(this % chosen)) deallocate(this % chosen)
  end subroutine

  logical function available(this)
    class(llvm_backend), intent(in) :: this
    available = native_present(this % code) /= 0
  end function

  function instruction_costs(this) result(costs)
    class(llvm_backend), intent(in) :: this
    real(dp), allocatable :: costs(:)
    allocate(costs(0))
    if (allocated(this % costs)) costs = this % costs
  end function

  function reason(this) result(message)
    class(llvm_backend), intent(in) :: this
    character(len=:), allocatable :: message
    message = ''
    if (allocated(this % diagnostic)) message = this % diagnostic
  end function

  logical function matching(this, plan)
    class(llvm_backend), intent(in) :: this
    type(execution_plan), intent(in) :: plan
    type(token) :: identity
    identity = plan % identity_token()
    matching = this % code /= 0 .and. this % identity % matches(identity)
  end function

  subroutine execute(this, plan, q, z, workspace, values, succeeded, position, selected, freeze)
    class(llvm_backend), intent(in) :: this
    type(execution_plan), intent(in) :: plan
    real(dp), intent(in) :: q(0:), z(:)
    class(execution_workspace), intent(inout) :: workspace
    real(dp), intent(inout) :: values(:)
    logical, intent(out) :: succeeded
    real(dp), intent(in), optional :: position(:)
    logical, intent(in), optional :: selected(:), freeze
    call compiled_values(plan,q,z,workspace,values,native_kernel,int(this % code,int64), &
         succeeded,position,selected,freeze)
  end subroutine

  subroutine native_kernel(code, q, z, position, vertices, outputs, succeeded)
    integer(int64), intent(in) :: code
    real(dp), intent(in) :: q(0:), z(:), position(:)
    real(dp), intent(inout) :: vertices(:), outputs(:)
    logical, intent(out) :: succeeded
#ifdef PRECISION_QUAD
    succeeded = .false.
#else
    succeeded = native_evaluate(int(code,c_int64_t),q,z,position,vertices,outputs) /= 0
#endif
  end subroutine

  subroutine llvm_outputs(this, plan, q, z, workspace, output_values, position, selected)
    class(llvm_backend), intent(in) :: this
    type(execution_plan), intent(in) :: plan
    real(dp), intent(in) :: q(0:), z(:)
    class(execution_workspace), intent(inout) :: workspace
    real(dp), intent(inout) :: output_values(:)
    real(dp), intent(in), optional :: position(:)
    logical, intent(in), optional :: selected(:)
    type(cpu_backend) :: cpu
    logical :: succeeded, chosen(plan % num_outputs())
    chosen = .true.
    if (present(selected)) then
       if (size(selected) /= size(chosen)) error stop 'operation_execution_llvm: output selection size differs'
       chosen = selected
    end if
    succeeded = .false.
    if (this % matching(plan) .and. .not. this % vertices_only) then
       if (size(chosen) == size(this % chosen)) then
          if (all(chosen .eqv. this % chosen)) &
               call this % execute(plan,q,z,workspace,output_values,succeeded,position,selected)
       end if
    end if
    if (.not. succeeded) then
       call native_fallback()
       call cpu % evaluate_outputs(plan,q,z,workspace,output_values,position,selected)
    end if
  end subroutine

  subroutine llvm_vertices(this, plan, q, z, workspace, schedule, position)
    class(llvm_backend), intent(in) :: this
    type(execution_plan), intent(in) :: plan
    real(dp), intent(in) :: q(0:), z(:)
    class(execution_workspace), intent(inout) :: workspace
    integer, intent(in) :: schedule(:)
    real(dp), intent(in), optional :: position(:)
    real(dp) :: values(plan % num_outputs())
    logical :: succeeded
    succeeded = .false.
    if (this % matching(plan) .and. this % vertices_only) then
       if (size(schedule) == size(this % schedule)) then
          if (all(schedule == this % schedule)) &
               call this % execute(plan,q,z,workspace,values,succeeded,position,freeze=.false.)
       end if
    end if
    if (.not. succeeded) then
       call native_fallback()
       call evaluate_vertices(plan,q,z,workspace,schedule,position)
    end if
  end subroutine

  subroutine llvm_value(this, plan, q, z, workspace, value, position)
    class(llvm_backend), intent(in) :: this
    type(execution_plan), intent(in) :: plan
    real(dp), intent(in) :: q(0:), z(:)
    class(execution_workspace), intent(inout) :: workspace
    real(dp), intent(out) :: value
    real(dp), intent(in), optional :: position(:)
    type(cpu_backend) :: cpu
    real(dp) :: values(plan % num_outputs())
    if (plan % num_outputs() == 1) then
       call this % evaluate_outputs(plan,q,z,workspace,values,position); value = values(1)
    else
       call cpu % evaluate(plan,q,z,workspace,value,position)
    end if
  end subroutine

  subroutine llvm_gradient(this, plan, q, z, workspace, value, state_gradient, position, design_gradient, position_gradient)
    class(llvm_backend), intent(in) :: this
    type(execution_plan), intent(in) :: plan
    real(dp), intent(in) :: q(0:), z(:)
    class(execution_workspace), intent(inout) :: workspace
    real(dp), intent(out) :: value, state_gradient(0:)
    real(dp), intent(in), optional :: position(:)
    real(dp), intent(out), optional :: design_gradient(:), position_gradient(:)
    type(cpu_backend) :: cpu
    real(dp) :: values(plan % num_outputs())
    if (plan % num_outputs() == 1) then
       call this % evaluate_outputs(plan,q,z,workspace,values,position)
       state_gradient = 0.0_dp
       call cpu % gradient_of_output(plan,1,workspace,value,state_gradient,design_gradient,position_gradient)
    else
       call cpu % gradient(plan,q,z,workspace,value,state_gradient,position,design_gradient,position_gradient)
    end if
  end subroutine

  subroutine llvm_output_gradient(this, plan, output, workspace, value, state_gradient, design_gradient, position_gradient)
    class(llvm_backend), intent(in) :: this
    type(execution_plan), intent(in) :: plan
    integer, intent(in) :: output
    class(execution_workspace), intent(inout) :: workspace
    real(dp), intent(out) :: value
    real(dp), intent(inout) :: state_gradient(0:)
    real(dp), intent(out), optional :: design_gradient(:), position_gradient(:)
    type(cpu_backend) :: cpu
    call cpu % gradient_of_output(plan,output,workspace,value,state_gradient,design_gradient,position_gradient)
  end subroutine

  subroutine llvm_terms(this, plan, q, z, workspace, result, position, time_jet)
    class(llvm_backend), intent(in) :: this
    type(execution_plan), intent(in) :: plan
    type(derivative_terms), intent(in) :: q(0:), z(:)
    class(execution_workspace), intent(inout) :: workspace
    type(derivative_terms), intent(out) :: result
    real(dp), intent(in), optional :: position(:)
    type(derivative_terms), intent(in), optional :: time_jet
    type(cpu_backend) :: cpu
    call cpu % terms(plan,q,z,workspace,result,position,time_jet)
  end subroutine

  subroutine llvm_output_terms(this, plan, q, z, workspace, results, position, selected)
    class(llvm_backend), intent(in) :: this
    type(execution_plan), intent(in) :: plan
    type(derivative_terms), intent(in) :: q(0:), z(:)
    class(execution_workspace), intent(inout) :: workspace
    type(derivative_terms), intent(inout) :: results(:)
    real(dp), intent(in), optional :: position(:)
    logical, intent(in), optional :: selected(:)
    type(cpu_backend) :: cpu
    call cpu % terms_of_outputs(plan,q,z,workspace,results,position,selected)
  end subroutine
end module
