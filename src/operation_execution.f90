!=====================================================================!
! Prepared numerical execution. A plan preserves the ordered arithmetic
! and the resolved input components of a law, sharing identical vertices.
! It owns no changing input or temporary value. A workspace belongs to
! one execution context; a backend executes the plan. The CPU implementation
! below is the numerical evaluator lifted from operation_expression,
! including its reverse pass and util_derivative_terms arithmetic.
! Preparation changes execution cost, never the law or its support.
!=====================================================================!
module operation_execution
  use iso_fortran_env, only : int64
  use util_precision, only : dp
  use util_derivative_terms, only : derivative_terms, partial, extended_terms, product_terms, quotient_terms, max_subset_width
  use util_derivative_terms, only : integer_power_terms, function_terms, derivative_table
  implicit none
  private
  public :: execution_plan, execution_vertex, execution_workspace, execution_backend, cpu_backend
  public :: cpu_values, cpu_gradient, cpu_terms
  integer, parameter, public :: EXEC_VERTEX_LEAF = 1
  integer, parameter, public :: EXEC_VERTEX_CONSTANT = 2
  integer, parameter, public :: EXEC_VERTEX_SUM = 3
  integer, parameter, public :: EXEC_VERTEX_DIFFERENCE = 4
  integer, parameter, public :: EXEC_VERTEX_PRODUCT = 5
  integer, parameter, public :: EXEC_VERTEX_QUOTIENT = 6
  integer, parameter, public :: EXEC_VERTEX_INTEGER_POWER = 7
  integer, parameter, public :: EXEC_VERTEX_REAL_POWER = 8
  integer, parameter, public :: EXEC_VERTEX_FUNCTION = 9
  integer, parameter, public :: EXEC_VERTEX_DERIVATIVE = 10
  integer, parameter, public :: EXEC_ARGUMENT_STATE = 1
  integer, parameter, public :: EXEC_ARGUMENT_DESIGN = 2
  integer, parameter, public :: EXEC_ARGUMENT_MULTIPLIER = 3
  integer, parameter, public :: EXEC_ARGUMENT_COORDINATE = 4
  integer, parameter, public :: EXEC_SINE = 1
  integer, parameter, public :: EXEC_COSINE = 2
  integer, parameter, public :: EXEC_EXPONENTIAL = 3
  integer, parameter, public :: EXEC_LOGARITHM = 4
  integer, parameter, public :: EXEC_SQUARE_ROOT = 5
  integer, parameter, public :: EXEC_UNIT_STEP = 6
  integer, parameter, public :: EXEC_POSITIVE_PART = 7

  ! A resolved instruction, exported by value for another backend to
  ! compile once. State leaves read component; other leaves read field.
  type :: execution_vertex
     integer :: kind, first, second, argument, field, order, component
     real(dp) :: coefficient
  end type

  type :: execution_plan
     private
     integer, allocatable :: kind(:), first(:), second(:), argument(:), field(:), order(:), component(:)
     real(dp), allocatable :: coefficient(:)
     integer :: root = 0, varied = 0, designs = 1, components = 0
   contains
     procedure :: num_vertices
     procedure :: vertices
     procedure :: output
     procedure :: varied_multiplier
     procedure :: num_components
     procedure :: num_designs
  end type

  type :: execution_workspace
     private
     real(dp), allocatable :: v(:), dv(:), a(:), da(:), jet(:,:)
   contains
     procedure :: reserve
  end type

  ! Impure backend contracts permit future device runtimes. The concrete
  ! CPU methods are pure, so the existing pure expression APIs remain so.
  type, abstract :: execution_backend
   contains
     procedure(value_interface), deferred :: evaluate
     procedure(gradient_interface), deferred :: gradient
     procedure(terms_interface), deferred :: terms
  end type

  type, extends(execution_backend) :: cpu_backend
   contains
     procedure :: evaluate => evaluate_cpu
     procedure :: gradient => gradient_cpu
     procedure :: terms => terms_cpu
  end type

  interface execution_plan
     module procedure prepare
  end interface

  abstract interface
     subroutine value_interface(this, plan, q, nu, workspace, value, position)
       import :: execution_backend, execution_plan, execution_workspace, dp
       class(execution_backend), intent(in) :: this
       type(execution_plan), intent(in) :: plan
       real(dp), intent(in) :: q(0:), nu(:)
       class(execution_workspace), intent(inout) :: workspace
       real(dp), intent(out) :: value
       real(dp), intent(in), optional :: position(:)
     end subroutine
     subroutine gradient_interface(this, plan, q, nu, workspace, value, g, position, g_design, g_position)
       import :: execution_backend, execution_plan, execution_workspace, dp
       class(execution_backend), intent(in) :: this
       type(execution_plan), intent(in) :: plan
       real(dp), intent(in) :: q(0:), nu(:)
       class(execution_workspace), intent(inout) :: workspace
       real(dp), intent(out) :: value, g(0:)
       real(dp), intent(in), optional :: position(:)
       real(dp), intent(out), optional :: g_design(:), g_position(:)
     end subroutine
     subroutine terms_interface(this, plan, q, nu, workspace, result, position)
       import :: execution_backend, execution_plan, execution_workspace, dp, derivative_terms
       class(execution_backend), intent(in) :: this
       type(execution_plan), intent(in) :: plan
       type(derivative_terms), intent(in) :: q(0:), nu(:)
       class(execution_workspace), intent(inout) :: workspace
       type(derivative_terms), intent(out) :: result
       real(dp), intent(in), optional :: position(:)
     end subroutine
  end interface
contains

  function prepare(kind, first, second, argument, field, order, coefficient, component, varied, designs, components) result(this)
    integer, intent(in) :: kind(:), first(:), second(:), argument(:), field(:), order(:), component(:)
    real(dp), intent(in) :: coefficient(:)
    integer, intent(in) :: varied, designs, components
    type(execution_plan) :: this
    integer, allocatable :: table(:), mapped(:), source(:), left(:), right(:)
    integer :: n, capacity, used, i, j, slot, f, s, k
    integer(int64) :: hash, bits(storage_size(0.0_dp)/64)

    n = size(kind)
    if (n == 0) error stop 'operation_execution: a plan requires an output vertex'
    if (any([size(first),size(second),size(argument),size(field),size(order),size(coefficient),size(component)] /= n)) &
         error stop 'operation_execution: inconsistent vertex arrays'
    capacity = 2*n + 1
    allocate(table(capacity), source(n), mapped(0:n), left(n), right(n), source=0)
    used = 0
    do i = 1, n
       if (first(i) < 0 .or. first(i) >= i .or. second(i) < 0 .or. second(i) >= i) &
            error stop 'operation_execution: operands must precede their vertex'
       select case(kind(i))
       case(EXEC_VERTEX_LEAF)
          if (argument(i) < EXEC_ARGUMENT_STATE .or. argument(i) > EXEC_ARGUMENT_COORDINATE .or. field(i) < 1) &
               error stop 'operation_execution: invalid leaf argument or field'
          if (argument(i) == EXEC_ARGUMENT_STATE) then
             if (component(i) < 0 .or. component(i) >= components) &
                  error stop 'operation_execution: state leaf is outside the tuple'
          end if
       case(EXEC_VERTEX_CONSTANT)
          continue
       case(EXEC_VERTEX_SUM:EXEC_VERTEX_QUOTIENT)
          if (first(i) == 0 .or. second(i) == 0) error stop 'operation_execution: a binary instruction needs two operands'
       case(EXEC_VERTEX_INTEGER_POWER:EXEC_VERTEX_DERIVATIVE)
          if (first(i) == 0) error stop 'operation_execution: a unary instruction needs an operand'
       case default
          error stop 'operation_execution: unknown instruction'
       end select
       f = mapped(first(i)); s = mapped(second(i))
       hash = int(kind(i),int64)
       call mix(f); call mix(s); call mix(argument(i)); call mix(field(i)); call mix(order(i)); call mix(component(i))
       bits = transfer(coefficient(i), bits)
       do k = 1, size(bits)
          hash = ieor(ishftc(hash,7),bits(k))
       end do
       slot = int(modulo(iand(hash,huge(hash)),int(capacity,int64))) + 1
       do
          j = table(slot)
          if (j == 0) exit
          if (same(source(j),i) .and. left(j) == f .and. right(j) == s) exit
          slot = modulo(slot,capacity) + 1
       end do
       if (j == 0) then
          used = used + 1
          j = used
          source(j) = i; left(j) = f; right(j) = s; table(slot) = j
       end if
       mapped(i) = j
    end do
    this % kind = kind(source(:used)); this % first = left(:used); this % second = right(:used)
    this % argument = argument(source(:used)); this % field = field(source(:used)); this % order = order(source(:used))
    this % coefficient = coefficient(source(:used)); this % component = component(source(:used))
    this % root = mapped(n); this % varied = varied; this % designs = designs; this % components = components
  contains
    subroutine mix(value)
      integer, intent(in) :: value
      hash = ieor(ishftc(hash,7),int(value,int64))
    end subroutine
    logical function same(a,b)
      integer, intent(in) :: a,b
      ! Bit comparison preserves signed zero and never equates different
      ! NaN payloads. No commutation or floating-point reassociation.
      same = kind(a)==kind(b) .and. argument(a)==argument(b) .and. field(a)==field(b) .and. &
           order(a)==order(b) .and. component(a)==component(b) .and. &
           all(transfer(coefficient(a),bits)==transfer(coefficient(b),bits))
    end function
  end function

  pure integer function num_vertices(this)
    class(execution_plan), intent(in) :: this
    num_vertices = 0
    if (allocated(this % kind)) num_vertices = size(this % kind)
  end function

  function vertices(this) result(nodes)
    class(execution_plan), intent(in) :: this
    type(execution_vertex), allocatable :: nodes(:)
    integer :: i
    allocate(nodes(this % num_vertices()))
    do i = 1, size(nodes)
       nodes(i) = execution_vertex(this % kind(i),this % first(i),this % second(i), &
            this % argument(i),this % field(i),this % order(i),this % component(i),this % coefficient(i))
    end do
  end function

  pure integer function output(this)
    class(execution_plan), intent(in) :: this
    output = this % root
  end function

  pure integer function varied_multiplier(this)
    class(execution_plan), intent(in) :: this
    varied_multiplier = this % varied
  end function

  pure integer function num_components(this)
    class(execution_plan), intent(in) :: this
    num_components = this % components
  end function

  pure integer function num_designs(this)
    class(execution_plan), intent(in) :: this
    num_designs = this % designs
  end function

  pure subroutine reserve(this, n, reverse, directions)
    class(execution_workspace), intent(inout) :: this
    integer, intent(in) :: n
    logical, intent(in), optional :: reverse
    integer, intent(in), optional :: directions
    if (present(directions)) then
       if (directions < 0 .or. directions > max_subset_width()) &
            error stop 'operation_execution: derivative direction count exceeds the subset width'
       if (allocated(this % jet)) then
          if (size(this % jet,1) /= 2**directions .or. size(this % jet,2) < n) deallocate(this % jet)
       end if
       if (.not. allocated(this % jet)) allocate(this % jet(0:2**directions-1,n))
       return
    end if
    if (allocated(this % v)) then
       if (size(this % v) < n) deallocate(this % v,this % dv)
    end if
    if (.not. allocated(this % v)) allocate(this % v(n),this % dv(n))
    if (.not. present(reverse)) return
    if (.not. reverse) return
    if (allocated(this % a)) then
       if (size(this % a) < n) deallocate(this % a,this % da)
    end if
    if (.not. allocated(this % a)) allocate(this % a(n),this % da(n))
  end subroutine

  pure subroutine evaluate_cpu(this, plan, q, nu, workspace, value, position)
    class(cpu_backend), intent(in) :: this
    type(execution_plan), intent(in) :: plan
    real(dp), intent(in) :: q(0:), nu(:)
    class(execution_workspace), intent(inout) :: workspace
    real(dp), intent(out) :: value
    real(dp), intent(in), optional :: position(:)
    if (plan % root == 0) error stop 'operation_execution: the plan has not been prepared'
    if (size(nu) < plan % designs) error stop 'operation_execution: missing design values'
    call cpu_values(plan % kind,plan % first,plan % second,plan % argument,plan % field,plan % order, &
         plan % coefficient,plan % component,plan % varied,plan % root,q,nu,workspace,value,position)
  end subroutine

  pure subroutine gradient_cpu(this, plan, q, nu, workspace, value, g, position, g_design, g_position)
    class(cpu_backend), intent(in) :: this
    type(execution_plan), intent(in) :: plan
    real(dp), intent(in) :: q(0:), nu(:)
    class(execution_workspace), intent(inout) :: workspace
    real(dp), intent(out) :: value, g(0:)
    real(dp), intent(in), optional :: position(:)
    real(dp), intent(out), optional :: g_design(:), g_position(:)
    if (plan % root == 0) error stop 'operation_execution: the plan has not been prepared'
    if (size(nu) < plan % designs) error stop 'operation_execution: missing design values'
    call cpu_gradient(plan % kind,plan % first,plan % second,plan % argument,plan % field,plan % order, &
         plan % coefficient,plan % component,plan % varied,plan % root,q,nu,workspace,value,g,position,g_design,g_position)
  end subroutine

  pure subroutine terms_cpu(this, plan, q, nu, workspace, result, position)
    class(cpu_backend), intent(in) :: this
    type(execution_plan), intent(in) :: plan
    type(derivative_terms), intent(in) :: q(0:), nu(:)
    class(execution_workspace), intent(inout) :: workspace
    type(derivative_terms), intent(out) :: result
    real(dp), intent(in), optional :: position(:)
    integer :: n
    if (plan % root == 0) error stop 'operation_execution: the plan has not been prepared'
    if (size(q) /= plan % components .or. size(nu) < plan % designs) &
         error stop 'operation_execution: derivative inputs do not match the plan'
    n = nu(1) % num_directions()
    if (size(q) > 0) n = max(n,q(0) % num_directions())
    if (plan % varied > 0) n = n + 1
    call cpu_terms(plan % kind,plan % first,plan % second,plan % argument,plan % field,plan % order, &
         plan % coefficient,plan % component,plan % varied,plan % root,q,nu,n,workspace,result,position)
    if (plan % varied > 0) result = partial(result,n)
  end subroutine

  pure subroutine cpu_values(kind, first, second, argument, field, order, coefficient, component, varied, root, q, &
         & nu, workspace, value, position)

    integer, intent(in) :: kind(:), first(:), second(:), argument(:), field(:), order(:), component(:), varied, root
    real(dp), intent(in) :: coefficient(:)
    class(execution_workspace), intent(inout) :: workspace
    real(dp)             , intent(in)           :: q(0:)
    real(dp)             , intent(in)           :: nu(:)
    real(dp)             , intent(in), optional :: position(:)
    real(dp), intent(out) :: value

    integer  :: i, at, f, s, n
    real(dp) :: d, table(0:1)

    call workspace % reserve(size(kind))
    associate(v => workspace % v, dv => workspace % dv)
    if (varied > 0) dv(:size(kind)) = 0.0_dp

    do i = 1, size(kind)
       f = first(i)
       s = second(i)
       select case (kind(i))
       case (EXEC_VERTEX_LEAF)
          if (argument(i) == EXEC_ARGUMENT_DESIGN) then
             v(i) = nu(field(i))
          else if (argument(i) == EXEC_ARGUMENT_COORDINATE) then
             if (.not. present(position)) then
                error stop 'operation_expression: the expression reads a coordinate, but no position was given'
             end if
             if (field(i) > size(position)) then
                error stop 'operation_expression: the expression reads a coordinate the position does not have'
             end if
             v(i) = position(field(i))
          else if (argument(i) == EXEC_ARGUMENT_MULTIPLIER) then
             v(i) = 0.0_dp
             if (field(i) == varied) dv(i) = 1.0_dp
          else
             at = component(i)
             if (at > ubound(q, 1)) then
                error stop 'operation_expression: the state does not store the component read, &
                     &beyond the end of the stored tuple'
             end if
             v(i) = q(at)
          end if
       case (EXEC_VERTEX_CONSTANT)
          v(i) = coefficient(i)
       case (EXEC_VERTEX_SUM)
          v(i)  = v(f) + v(s)
          if (varied > 0) dv(i) = dv(f) + dv(s)
       case (EXEC_VERTEX_DIFFERENCE)
          v(i)  = v(f) - v(s)
          if (varied > 0) dv(i) = dv(f) - dv(s)
       case (EXEC_VERTEX_PRODUCT)
          v(i)  = v(f) * v(s)
          if (varied > 0) dv(i) = dv(f) * v(s) + v(f) * dv(s)
       case (EXEC_VERTEX_QUOTIENT)
          v(i)  = v(f) / v(s)
          if (varied > 0) dv(i) = (dv(f) - v(i) * dv(s)) / v(s)
       case (EXEC_VERTEX_INTEGER_POWER)
          n = nint(coefficient(i))
          v(i) = v(f) ** n
          if (varied > 0) d = 0.0_dp
          if (varied > 0 .and. n /= 0) d = n * v(f) ** (n - 1)
          if (varied > 0) dv(i) = d * dv(f)
       case (EXEC_VERTEX_REAL_POWER)
          v(i)  = v(f) ** coefficient(i)
          if (varied > 0) dv(i) = coefficient(i) * v(f) ** (coefficient(i) - 1.0_dp) * dv(f)
       case (EXEC_VERTEX_FUNCTION)
          select case (order(i))
          case (EXEC_SINE, EXEC_COSINE, EXEC_EXPONENTIAL, EXEC_LOGARITHM, EXEC_SQUARE_ROOT, EXEC_POSITIVE_PART)
             if (varied > 0) then
                table = derivative_table(order(i), v(f), 1)
                if (varied > 0) dv(i) = table(1) * dv(f)
             else
                table(0:0) = derivative_table(order(i), v(f), 0)
             end if
             v(i) = table(0)
          case (EXEC_UNIT_STEP)
             if (varied > 0) then
                if (dv(f) /= 0.0_dp) error stop 'operation_expression: a step is differentiated along a direction &
                  &its argument reads, where its derivative is a measure'
             end if
             v(i)  = merge(1.0_dp, 0.0_dp, v(f) >= 0.0_dp)
             if (varied > 0) dv(i) = 0.0_dp
          case default
             error stop 'operation_expression: this vertex names a function that is not one of &
                  &those defined'
          end select
       case (EXEC_VERTEX_DERIVATIVE)
          error stop 'operation_expression: a law with a derivative operator is evaluated only in its &
               &jet form; jet_form replaces the operator by the jet components it denotes'
       case default
          error stop 'operation_expression: this vertex names a kind that is not one of those &
               &defined'
       end select
    end do

    value = v(root)
    if (varied > 0) value = dv(root)
    end associate
  end subroutine cpu_values

  pure subroutine cpu_gradient(kind, first, second, argument, field, order, coefficient, component, varied, root, q, &
         & nu, workspace, value, g, position, g_design, g_position)

    integer, intent(in) :: kind(:), first(:), second(:), argument(:), field(:), order(:), component(:), varied, root
    real(dp), intent(in) :: coefficient(:)
    class(execution_workspace), intent(inout) :: workspace
    real(dp)         , intent(in)            :: q(0:)
    real(dp)         , intent(in)            :: nu(:)
    real(dp)         , intent(out)           :: value
    real(dp)         , intent(out)           :: g(0:)
    real(dp)         , intent(in), optional  :: position(:)
    real(dp)         , intent(out), optional :: g_design(:), g_position(:)

    integer               :: i, f, s, at, n
    real(dp)              :: d, dd, c, dc, table(0:2)

    call cpu_values(kind, first, second, argument, field, order, coefficient, component, varied, root, q, nu, &
         & workspace, value, position)
    call workspace % reserve(size(kind),reverse=.true.)
    associate(v => workspace % v, dv => workspace % dv, a => workspace % a, da => workspace % da)
    a(:size(kind)) = 0.0_dp
    da(:size(kind)) = 0.0_dp
    a(root) = 1.0_dp
    g = 0.0_dp
    if (present(g_design)) g_design = 0.0_dp
    if (present(g_position)) g_position = 0.0_dp

    do i = size(kind), 1, -1
       if (a(i) == 0.0_dp .and. da(i) == 0.0_dp) cycle
       f = first(i)
       s = second(i)
       select case (kind(i))
       case (EXEC_VERTEX_LEAF)
          if (argument(i) == EXEC_ARGUMENT_STATE) then
             at = component(i)
             if (varied > 0) then
                g(at) = g(at) + da(i)
             else
                g(at) = g(at) + a(i)
             end if
          else if (argument(i) == EXEC_ARGUMENT_DESIGN .and. present(g_design)) then
             ! the gradient in the design, by the same reverse pass
             if (varied > 0) then
                g_design(field(i)) = g_design(field(i)) + da(i)
             else
                g_design(field(i)) = g_design(field(i)) + a(i)
             end if
          else if (argument(i) == EXEC_ARGUMENT_COORDINATE .and. present(g_position)) then
             ! the gradient in the coordinates, by the same reverse pass
             if (varied > 0) then
                g_position(field(i)) = g_position(field(i)) + da(i)
             else
                g_position(field(i)) = g_position(field(i)) + a(i)
             end if
          end if
       case (EXEC_VERTEX_CONSTANT)
          continue
       case (EXEC_VERTEX_SUM)
          a(f)  = a(f)  + a(i)
          a(s)  = a(s)  + a(i)
          if (varied > 0) da(f) = da(f) + da(i)
          if (varied > 0) da(s) = da(s) + da(i)
       case (EXEC_VERTEX_DIFFERENCE)
          a(f)  = a(f)  + a(i)
          a(s)  = a(s)  - a(i)
          if (varied > 0) da(f) = da(f) + da(i)
          if (varied > 0) da(s) = da(s) - da(i)
       case (EXEC_VERTEX_PRODUCT)
          a(f)  = a(f)  + a(i) * v(s)
          if (varied > 0) da(f) = da(f) + da(i) * v(s) + a(i) * dv(s)
          a(s)  = a(s)  + a(i) * v(f)
          if (varied > 0) da(s) = da(s) + da(i) * v(f) + a(i) * dv(f)
       case (EXEC_VERTEX_QUOTIENT)
          ! d(root)/d(first) = a / second, d(root)/d(second) = -a v / second
          c  = 1.0_dp / v(s)
          if (varied > 0) dc = -dv(s) * c * c
          a(f)  = a(f)  + a(i) * c
          if (varied > 0) da(f) = da(f) + da(i) * c + a(i) * dc
          a(s)  = a(s)  - a(i) * v(i) * c
          if (varied > 0) da(s) = da(s) - (da(i) * v(i) * c + a(i) * dv(i) * c + a(i) * v(i) * dc)
       case (EXEC_VERTEX_INTEGER_POWER)
          n = nint(coefficient(i))
          d  = 0.0_dp
          if (varied > 0) dd = 0.0_dp
          if (n /= 0) d = n * v(f) ** (n - 1)
          if (varied > 0 .and. n /= 0 .and. n /= 1) dd = n * (n - 1) * v(f) ** (n - 2) * dv(f)
          a(f)  = a(f)  + a(i) * d
          if (varied > 0) da(f) = da(f) + da(i) * d + a(i) * dd
       case (EXEC_VERTEX_REAL_POWER)
          d  = coefficient(i) * v(f) ** (coefficient(i) - 1.0_dp)
          if (varied > 0) dd = coefficient(i) * (coefficient(i) - 1.0_dp) * v(f) ** (coefficient(i) - 2.0_dp) * dv(f)
          a(f)  = a(f)  + a(i) * d
          if (varied > 0) da(f) = da(f) + da(i) * d + a(i) * dd
       case (EXEC_VERTEX_FUNCTION)
          ! the first two derivatives of the function, from the table
          ! the jets compose; the step, of the coordinates alone, has none
          d  = 0.0_dp
          if (varied > 0) dd = 0.0_dp
          if (order(i) /= EXEC_UNIT_STEP) then
             if (varied > 0) then
                table = derivative_table(order(i), v(f), 2)
             else
                table(0:1) = derivative_table(order(i), v(f), 1)
             end if
             d     = table(1)
             if (varied > 0) dd    = table(2) * dv(f)
          end if
          a(f)  = a(f)  + a(i) * d
          if (varied > 0) da(f) = da(f) + da(i) * d + a(i) * dd
       end select
    end do

    end associate
  end subroutine cpu_gradient

  pure subroutine cpu_terms(kind, first, second, argument, field, order, coefficient, component, varied, root, q, &
         & nu, n, workspace, r, position)

    integer, intent(in) :: kind(:), first(:), second(:), argument(:), field(:), order(:), component(:), varied, root
    real(dp), intent(in) :: coefficient(:)
    class(execution_workspace), intent(inout) :: workspace
    type(derivative_terms), intent(in)           :: q(0:)
    type(derivative_terms), intent(in)           :: nu(:)
    integer               , intent(in)           :: n
    real(dp)              , intent(in), optional :: position(:)
    type(derivative_terms), intent(out) :: r

    integer               :: i, at, f, s

    call workspace % reserve(size(kind),directions=n)
    associate(v => workspace % jet)

    do i = 1, size(kind)
       f = first(i)
       s = second(i)
       select case (kind(i))
       case (EXEC_VERTEX_LEAF)
          select case (argument(i))
          case (EXEC_ARGUMENT_DESIGN)
             call extended_terms(nu(field(i)), v(:, i))
          case (EXEC_ARGUMENT_COORDINATE)
             ! a coordinate is read from the position of the point,
             ! which an evaluation without a position does not have
             if (.not. present(position)) then
                error stop 'operation_expression: the expression reads a coordinate, but no position was given'
             end if
             if (field(i) > size(position)) then
                error stop 'operation_expression: the expression reads a coordinate the position does not have'
             end if
             v(:, i) = 0.0_dp
             v(0, i) = position(field(i))
          case (EXEC_ARGUMENT_MULTIPLIER)
             v(:, i) = 0.0_dp
             if (field(i) == varied) v(2**(n - 1), i) = 1.0_dp
          case default
             ! the tuple lists every field's components together, the
             ! components along time first, then along space
             at = component(i)
             if (at > ubound(q, 1)) then
                error stop 'operation_expression: the state does not store the component read, &
                     &beyond the end of the stored tuple'
             end if
             call extended_terms(q(at), v(:, i))
          end select
       case (EXEC_VERTEX_CONSTANT)
          v(:, i) = 0.0_dp
          v(0, i) = coefficient(i)
       case (EXEC_VERTEX_SUM)
          v(:, i) = v(:, f) + v(:, s)
       case (EXEC_VERTEX_DIFFERENCE)
          v(:, i) = v(:, f) - v(:, s)
       case (EXEC_VERTEX_PRODUCT)
          call product_terms(v(:, f), v(:, s), v(:, i))
       case (EXEC_VERTEX_QUOTIENT)
          call quotient_terms(v(:, f), v(:, s), v(:, i))
       case (EXEC_VERTEX_INTEGER_POWER)
          call integer_power_terms(v(:, f), nint(coefficient(i)), v(:, i))
       case (EXEC_VERTEX_REAL_POWER)
          call function_terms(v(:, f), 0, v(:, i), exponent=coefficient(i))
       case (EXEC_VERTEX_FUNCTION)
          select case (order(i))
          case (EXEC_SINE, EXEC_COSINE, EXEC_EXPONENTIAL, EXEC_LOGARITHM, EXEC_SQUARE_ROOT, EXEC_POSITIVE_PART)
             call function_terms(v(:, f), order(i), v(:, i))
          case (EXEC_UNIT_STEP)
             if (any(v(1:, f) /= 0.0_dp)) error stop 'operation_expression: a step is differentiated along a &
                  &direction its argument reads, where its derivative is a measure'
             v(:, i) = 0.0_dp
             v(0, i) = merge(1.0_dp, 0.0_dp, v(0, f) >= 0.0_dp)
          case default
             error stop 'operation_expression: this vertex names a function that is not one of &
                  &those defined'
          end select
       case (EXEC_VERTEX_DERIVATIVE)
          error stop 'operation_expression: a law with a derivative operator is evaluated only in its &
               &jet form; jet_form replaces the operator by the jet components it denotes'
       case default
          error stop 'operation_expression: this vertex names a kind that is not one of those &
               &defined'
       end select
    end do

    r = derivative_terms(v(:, root))

    end associate
  end subroutine cpu_terms
end module operation_execution
