!=====================================================================!
! Module that states a continuous law in named coordinates, stored as
! data: a graph whose vertices are typed operators and whose edges are
! the reads between them.
!
! Domain. The law itself has no point graph. Its domain is read from
! its leaves: the fields, the highest derivative order of each field
! along each coordinate, and the multipliers. A discrete domain places
! the law on a directed graph when values are evaluated.
!
!      input graph       the points where the law is evaluated
!      state argument    the state, one field over those points with
!                        num_components() components per point
!      design argument   the design, num_designs() values per point,
!                        so a design that varies over the points needs
!                        no other shape
!      output            one value per point
!
! Vertices. A leaf reads a component of an argument (the state's
! component of degree d, or the design), or a multiplier, or a
! coordinate of the point's position, or stores a constant. Every
! other vertex is an arithmetic operation, a power, or an elementary
! function of the vertices it reads. The vertices are stored in
! evaluation order, every read before its reader, and the root is the
! last one.
!
! A rule is built by the intrinsic operators on expressions, so it
! reads as it is written and the compiler checks it:
!
!      q  = unknown()
!      nu = design()
!      r  = component(q, 2) + nu * component(q, 1) + sin(component(q, 0))
!
! component(q, d) is the component of degree d: along the instants
! the derivatives are unknowns the scheme relates, so the vertex
! selects and does not differentiate. The state r reads stores the
! components of degree 0, 1 and 2: the highest degree any leaf names.
! The rule component(q, 2) + nu * component(q, 1) is stored as
!
!      vertex   kind        reads
!      1        leaf q_2
!      2        leaf nu
!      3        leaf q_1
!      4        product     2, 3
!      5        sum         1, 4     the root, last
!
! Several fields. unknown(i) is the i-th zeroth-order field; unknown()
! is the first. A rule that reads fields 1..m is over m fields, the
! highest index read. Along the first coordinate each field stores its
! own jet, to the highest degree the rule names for it; along every
! later coordinate the fields share the highest degree named there. A
! point's tuple lists the fields in order, each field's components
! together.
!
!      tuple   [ u  u_t  u_tt | u_x  u_xx | u_tx  u_txx ] [ v ... ]
!                along t        along x     mixed           field 2
!
! Several coordinates after the first. A leaf is a derivative of a
! field by a multi-index, its order along each coordinate. Along the
! first and one later coordinate it is stored as above; along two or
! more later coordinates, u_xy or u_txyy, its orders along them are
! stored with the leaf (cross), and every field stores after its
! components above the same such multi-indices, once for each of its
! orders along the first coordinate: those along two coordinates or
! more, of a total order at most the highest a leaf names, each order
! at most its coordinate's degree, by total order. The derivatives
! commute, so that D_x D_y u and D_y D_x u name one component.
!
!      tuple   [ u  u_t | u_x  u_xx  u_y  u_yy | u_xy  u_xxy  u_xyy ]
!                along t  along x    along y     along x and y
!
! The Lagrangian. A rule that reads multiplier(j), j = 1..k, is a
! Lagrangian, its j-th multiplier paired with its j-th field, and the
! rules it generates are its partials. euler_lagrange(l, j) is the
! stationarity of l in its j-th multiplier, the coefficient of one
! direction seeded on that multiplier, and at_zero(l) is l with every
! multiplier at zero. A multiplier is not part of the tuple a rule
! reads, so the state contract excludes it; it is supplied inside the
! evaluation, zero in value, with its own direction when its
! stationarity is read. Nothing is rewritten: the same vertices are
! evaluated with one more direction, but for a Lagrangian that is a
! sum of terms, each a multiplier times a law free of multipliers,
! whose stationarity in a multiplier is the vertices of the law it
! multiplies, the same numbers without the vertices of the other
! laws.
!
! The partials. Construction can differentiate expressions symbolically.
! Numerical evaluation uses operation_execution: one forward pass for
! values, a reverse pass for every component of a gradient, and the
! derivative_terms algebra for contracted higher partials. Preparation
! shares identical numerical vertices without rewriting the symbolic
! tree. Cached plans are invalidated whenever the tuple domain changes;
! each call or batch supplies its own reusable execution workspace.
!
! What is rejected. A derivative of anything but the unknown, or of
! negative degree; a state whose extent is not the points times the
! components; a design that is not num_designs() values per point; a
! missing argument; a variation naming neither argument; a function
! index outside those defined; a stationarity in a multiplier the rule
! does not read. Each stops the program.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module operation_expression

  use iso_fortran_env    , only : int64
  use operation_execution, only : execution_plan, execution_workspace, cpu_backend, cpu_values, cpu_gradient, cpu_terms
  use operation_execution, only : cpu_tangent_gradient, plan_tangent_gradient
  use operation_execution, only : EXEC_VERTEX_LEAF
  use operation_execution, only : EXEC_VERTEX_CONSTANT
  use operation_execution, only : EXEC_VERTEX_SUM
  use operation_execution, only : EXEC_VERTEX_DIFFERENCE
  use operation_execution, only : EXEC_VERTEX_PRODUCT
  use operation_execution, only : EXEC_VERTEX_QUOTIENT
  use operation_execution, only : EXEC_VERTEX_INTEGER_POWER
  use operation_execution, only : EXEC_VERTEX_REAL_POWER
  use operation_execution, only : EXEC_VERTEX_FUNCTION
  use operation_execution, only : EXEC_VERTEX_DERIVATIVE
  use operation_execution, only : EXEC_ARGUMENT_STATE
  use operation_execution, only : EXEC_ARGUMENT_DESIGN
  use operation_execution, only : EXEC_ARGUMENT_MULTIPLIER
  use operation_execution, only : EXEC_ARGUMENT_COORDINATE
  use operation_execution, only : EXEC_SINE
  use operation_execution, only : EXEC_COSINE
  use operation_execution, only : EXEC_EXPONENTIAL
  use operation_execution, only : EXEC_LOGARITHM
  use operation_execution, only : EXEC_SQUARE_ROOT
  use operation_execution, only : EXEC_UNIT_STEP
  use operation_execution, only : EXEC_POSITIVE_PART
  use util_precision       , only : dp
  use operation_action     , only : operation, variation, contract
  use operation_action     , only : binding, seeded_argument, emit_real, bound_real_vector
  use field_calculus       , only : FIELD_REAL
  use view_directed        , only : directed_graph
  use field_calculus       , only : field
  use util_derivative_terms, only : derivative_terms, mixed_partial, max_subset_width
  use util_derivative_terms, only : partial

  implicit none

  private
  public :: expression
  public :: unknown, design, constant, multiplier, coordinate, component, component_along, component_of
  public :: derivative, jet_form, represented_component, on_domain, paired
  public :: euler_lagrange, at_zero
  public :: partial_derivative, partial_in_component, partial_in_design, partial_in_coordinate, total_derivative
  public :: stationarity, boundary_terms, orders_of
  public :: flux_form, coefficient_form
  public :: operator(+), operator(-), operator(*), operator(/), operator(**)
  public :: sin, cos, exp, log, sqrt, heaviside, max

  ! The vertex kinds
  integer, parameter, public :: VERTEX_LEAF          = EXEC_VERTEX_LEAF
  integer, parameter, public :: VERTEX_CONSTANT      = EXEC_VERTEX_CONSTANT
  integer, parameter, public :: VERTEX_SUM           = EXEC_VERTEX_SUM
  integer, parameter, public :: VERTEX_DIFFERENCE    = EXEC_VERTEX_DIFFERENCE
  integer, parameter, public :: VERTEX_PRODUCT       = EXEC_VERTEX_PRODUCT
  integer, parameter, public :: VERTEX_QUOTIENT      = EXEC_VERTEX_QUOTIENT
  integer, parameter, public :: VERTEX_INTEGER_POWER = EXEC_VERTEX_INTEGER_POWER
  integer, parameter, public :: VERTEX_REAL_POWER    = EXEC_VERTEX_REAL_POWER
  integer, parameter, public :: VERTEX_FUNCTION      = EXEC_VERTEX_FUNCTION
  ! the derivative of the vertex read, of an order along a coordinate:
  ! an operator, replaced by jet components before the law is evaluated
  integer, parameter, public :: VERTEX_DERIVATIVE    = EXEC_VERTEX_DERIVATIVE

  ! The coordinate a derivative follows, named by its place among the
  ! coordinates the state is declared over. One is the first declared;
  ! nothing here specifies which that is, and nothing here limits how
  ! many there are.
  integer, parameter, public :: FIRST_COORDINATE = 1
  ! The coordinate of a leaf differentiated along several coordinates
  ! after the first: none of them alone, its orders stored as cross
  integer, parameter, public :: ALONG_SEVERAL = 0

  ! The arguments a leaf reads, in the operation's order; a multiplier
  ! is read from no argument, and a coordinate from the position of
  ! the point, and the position names each
  integer, parameter, public :: ARGUMENT_STATE      = EXEC_ARGUMENT_STATE
  integer, parameter, public :: ARGUMENT_DESIGN     = EXEC_ARGUMENT_DESIGN
  integer, parameter, public :: ARGUMENT_MULTIPLIER = EXEC_ARGUMENT_MULTIPLIER
  integer, parameter, public :: ARGUMENT_COORDINATE = EXEC_ARGUMENT_COORDINATE

  ! The elementary functions. The step H(a), one where a >= 0 and zero
  ! elsewhere, is of a function of the coordinates alone: its
  ! derivative along a coordinate a reads is a measure, not a
  ! function, and is refused, and along any other zero. The positive
  ! part max(0, a) is the integral of the step: its derivative is H(a),
  ! the derivative from the right where a = 0, as H(0) = 1, and its
  ! second derivative zero, the measure at a = 0 omitted, as for a
  ! piecewise linear function. All but the step are tabulated with the
  ! jets (util_derivative_terms), which reads the same codes.
  integer, parameter, public :: SINE        = EXEC_SINE
  integer, parameter, public :: COSINE      = EXEC_COSINE
  integer, parameter, public :: EXPONENTIAL = EXEC_EXPONENTIAL
  integer, parameter, public :: LOGARITHM   = EXEC_LOGARITHM
  integer, parameter, public :: SQUARE_ROOT = EXEC_SQUARE_ROOT
  integer, parameter, public :: UNIT_STEP   = EXEC_UNIT_STEP
  integer, parameter, public :: POSITIVE_PART = EXEC_POSITIVE_PART

  !-------------------------------------------------------------------!
  ! Type that models one vertex as a value, for a view: the kind, the
  ! two vertices read (0 if none), a leaf's argument, field, order and
  ! coordinate, a constant or an exponent, and for a leaf along several
  ! coordinates after the first its orders along them
  !-------------------------------------------------------------------!

  type, public :: expression_vertex
     integer  :: kind = 0, first = 0, second = 0
     integer  :: position = 0, field = 0, order = 0, along = FIRST_COORDINATE, mixed_order = 0
     real(dp) :: coefficient = 0.0_dp
     integer , allocatable :: cross(:)
  end type expression_vertex

  !-------------------------------------------------------------------!
  ! Type that models an expression: its vertex table in evaluation
  ! order, and the domain read from its leaves
  !-------------------------------------------------------------------!

  type, extends(operation) :: expression

     ! The domain, read from the leaves at every construction and
     ! stored so that evaluation indexes the tuple without a pass over
     ! the vertices: one degree per coordinate (the first includes the
     ! component of order zero, the state itself, so it stores
     ! degrees(1) + 1 components; every later coordinate stores
     ! degrees(c), its orders running from one); the state fields,
     ! each with its degree along the first coordinate; the
     ! multipliers, absent from the tuple and zero in value; and
     ! varied, the multiplier whose stationarity the rule is, or zero.
     integer , allocatable, private :: degrees(:)
     integer              , private :: fields      = 0
     integer              , private :: multipliers = 0
     ! the designs the expression reads, one value per design at a
     ! point: the highest index named, one at least
     integer              , private :: designs     = 1
     integer              , private :: varied      = 0
     ! the coordinates the expression reads from the position of a
     ! point: the highest index named, zero when none is read
     integer              , private :: position_coordinates = 0
     ! per field, the highest order along the first coordinate at which
     ! this expression's own leaves read it, minus one where none does:
     ! read from the vertices once, when the domain is declared
     integer , allocatable, private :: order_read(:)
     integer , allocatable, private :: field_degree(:)
     ! per field, the highest order along the first coordinate of a
     ! mixed component, zero when the field has none
     integer , allocatable, private :: mixed_degree_of_field(:)
     ! the highest total order of a leaf along several coordinates
     ! after the first, zero when none is named, and the multi-indices
     ! along them every field stores, one column each
     integer              , private :: cross_degree = 0
     integer , allocatable, private :: cross_set(:,:)
     ! per field, its first component in the tuple, and after the last
     ! field the count of components
     integer , allocatable, private :: field_offset(:)
     ! per vertex, the component of the tuple a state or multiplier
     ! leaf reads, formed with the domain; -1 for any other vertex
     integer , allocatable, private :: leaf_component(:)
     ! Whether the domain is declared. An expression formed inside a
     ! differentiation or a jet form from an operand not yet declared
     ! waits, undeclared, and the result is declared once, where it is
     ! returned (differentiated, jet_form)
     logical              , private :: domain_declared = .false.

     type(execution_plan), allocatable, private :: prepared

     ! The vertex table, one entry per vertex in evaluation order
     integer , allocatable, private :: kind(:)
     integer , allocatable, private :: first(:), second(:)    ! the vertices read; 0 if none
     integer , allocatable, private :: position(:)            ! a leaf's argument
     integer , allocatable, private :: field(:)               ! a state leaf's field, a multiplier's index
     integer , allocatable, private :: order(:)               ! a leaf's component, or a function index
     integer , allocatable, private :: along(:)               ! the coordinate a leaf's derivative follows
     integer , allocatable, private :: mixed_order(:)         ! a leaf's order along the first coordinate, too
     real(dp), allocatable, private :: coefficient(:)         ! a constant, or an exponent
     ! a leaf's orders along the coordinates after the first, row r the
     ! coordinate FIRST_COORDINATE + r, for a leaf along several of them
     ! (ALONG_SEVERAL); zero for every other vertex
     integer , allocatable, private :: cross(:,:)

   contains

     ! The operation's symbols and the evaluation
     procedure :: apply           => expression_apply
     procedure :: defined_at_zero => expression_defined_at_zero
     procedure :: partial_action  => expression_partial_action
     procedure :: at_instant      => expression_at_instant
     procedure, private :: evaluate => expression_evaluate
     procedure :: value_at
     procedure :: gradient_at
     procedure :: tangent_gradient_at
     procedure :: value_on
     procedure :: prepare_execution
     procedure :: execution
     procedure :: value_into

     ! The trace on a level of one coordinate, the restriction to the
     ! level where it is an expression, and the degree along it; the
     ! unknowns renumbered, a field read on another manifold
     procedure :: trace
     procedure :: restricted
     procedure :: renumbered
     procedure :: reads_beyond
     procedure :: polynomial_degree
     procedure :: steps

     ! The queries of the leaves, the tuple and the domain
     procedure :: reads_state
     procedure :: equation_degree
     procedure :: num_coordinates
     procedure :: num_position_coordinates
     procedure :: num_components
     procedure :: component_at
     procedure :: indexed_at
     procedure :: stores_index
     procedure :: cross_indices
     procedure :: leaf_orders
     procedure :: highest_degree_along
     procedure :: total_order_from
     procedure :: read_indices
     procedure :: highest_order_read
     procedure :: read_components
     procedure :: root
     procedure :: vertices
     procedure :: num_vertices
     procedure :: num_fields
     procedure :: num_multipliers
     procedure :: num_designs
     procedure :: design_step_arguments
     procedure :: leaf_field
     procedure :: leaf_order
     procedure :: leaf_along
     procedure :: degree_along
     procedure :: degree_of_field
     procedure :: offset_of_field
     procedure :: mixed_degree

     ! The degree along the first coordinate, and the affine part at a
     ! point of an expression affine in the components it reads
     procedure :: top_degree
     procedure :: reads_top_degree
     procedure :: affine_part
     procedure :: affine_slopes
     procedure :: affine_leaves

     ! The layout of the tuple, the evaluation over derivative terms,
     ! and the domain
     procedure, private :: leaf_at
     procedure, private :: leaf_index
     procedure, private :: cross_at
     procedure, private :: components_per_field
     procedure, private :: stored_at
     procedure, private :: order_at
     procedure, private :: evaluated_over
     procedure, private :: derive_domain
     procedure, private :: declare_domain
     procedure, private, non_overridable :: vertex_place
     procedure, private, non_overridable :: index_vertex
     procedure, private, non_overridable :: vertex_slot
     procedure, private, non_overridable :: same_vertex
     procedure, private, non_overridable :: keep_vertices
     procedure, private, non_overridable :: ancestry
     procedure, private, non_overridable :: simplify_sum
     procedure, private, non_overridable :: simplify_difference
     procedure, private, non_overridable :: simplify_product

  end type expression

  interface operator(+)
     module procedure plus, real_plus, plus_real
  end interface operator(+)

  interface operator(-)
     module procedure minus, real_minus, minus_real, negated
  end interface operator(-)

  interface operator(*)
     module procedure times, real_times, times_real
  end interface operator(*)

  interface operator(/)
     module procedure over, real_over, over_real
  end interface operator(/)

  interface operator(**)
     module procedure to_integer, to_real
  end interface operator(**)

  interface sin
     module procedure sine_of
  end interface sin

  interface cos
     module procedure cosine_of
  end interface cos

  interface exp
     module procedure exponential_of
  end interface exp

  interface log
     module procedure logarithm_of
  end interface log

  interface sqrt
     module procedure root_of
  end interface sqrt

  ! The stationarity of a Lagrangian in one multiplier, or in each
  interface euler_lagrange
     module procedure euler_lagrange_in, euler_lagrange_in_each
  end interface euler_lagrange

  interface heaviside
     module procedure step_of
  end interface heaviside

  interface max
     module procedure larger_of_number_and
  end interface max

contains

  !===================================================================!
  ! Creates an expression of one vertex, a leaf or a constant, and
  ! reads its domain, unless declared is false
  !===================================================================!

  function vertex(kind, position, order, coefficient, along, field, mixed_order, cross, declared) result(this)

    integer , intent(in)           :: kind, position, order
    real(dp), intent(in)           :: coefficient
    integer , intent(in), optional :: along, field, mixed_order, cross(:)
    logical , intent(in), optional :: declared
    type(expression)               :: this

    this % kind        = [kind]
    this % first       = [0]
    this % second      = [0]
    this % position    = [position]
    this % order       = [order]
    this % coefficient = [coefficient]
    this % along       = [FIRST_COORDINATE]
    this % field       = [0]
    this % mixed_order = [0]
    if (present(along)) this % along = [along]
    if (present(field)) this % field = [field]
    if (present(mixed_order)) this % mixed_order = [mixed_order]
    if (present(cross)) then
       this % cross = reshape(cross, [size(cross), 1])
    else
       allocate(this % cross(0, 1))
    end if

    if (present(declared)) then
       if (.not. declared) return
    end if
    call this % derive_domain()

  end function vertex

  !===================================================================!
  ! Returns the i-th zeroth-order field, the first when none is named.
  ! An index below one stops the program.
  !===================================================================!

  function unknown(i) result(this)

    integer, intent(in), optional :: i
    type(expression)              :: this

    integer            :: field
    character(len=250) :: message

    field = 1
    if (present(i)) field = i
    if (field < 1) then
       write(message,'(a,i0)') 'operation_expression: a field must be named by a positive index; field = ', field
       error stop trim(message)
    end if

    this = vertex(VERTEX_LEAF, ARGUMENT_STATE, 0, 0.0_dp, field=field)

  end function unknown

  !===================================================================!
  ! Returns the i-th design: read from the design of the point, a
  ! vector of one value per design coordinate. An index below one
  ! stops the program; the first when none is given.
  !===================================================================!

  function design(field) result(this)

    integer, intent(in), optional :: field
    type(expression)              :: this

    integer            :: f
    character(len=250) :: message

    f = 1
    if (present(field)) f = field
    if (f < 1) then
       write(message,'(a,i0)') 'operation_expression: a design must be named by a positive index; field = ', f
       error stop trim(message)
    end if

    this = vertex(VERTEX_LEAF, ARGUMENT_DESIGN, 0, 0.0_dp, field=f)

  end function design

  !===================================================================!
  ! Returns the constant c, its domain declared unless declared is
  ! false
  !===================================================================!

  function constant(c, declared) result(this)

    real(dp), intent(in)           :: c
    logical , intent(in), optional :: declared
    type(expression)               :: this

    this = vertex(VERTEX_CONSTANT, 0, 0, c, declared=declared)

  end function constant

  !===================================================================!
  ! Returns the j-th multiplier: read from no argument, zero in value
  ! unless its stationarity is read. An index below one stops the
  ! program.
  !===================================================================!

  function multiplier(j) result(this)

    integer, intent(in) :: j
    type(expression)    :: this

    character(len=250) :: message

    if (j < 1) then
       write(message,'(a,i0)') 'operation_expression: a multiplier must be named by a positive index; j = ', j
       error stop trim(message)
    end if

    this = vertex(VERTEX_LEAF, ARGUMENT_MULTIPLIER, 0, 0.0_dp, field=j)

  end function multiplier

  !===================================================================!
  ! Returns the laws paired with their multipliers, multiplier(1) *
  ! laws(1) + multiplier(2) * laws(2) + ..., formed in one pass: the
  ! vertices the products and the sums formed one at a time would
  ! have, in their order, without the copy of the sum each would make.
  !
  !      lambda_1 | c_1 ... | x | lambda_2 | c_2 ... | x | + | ...
  !                           ^                        ^   ^
  !               lambda_1 c_1             lambda_2 c_2   their sum
  !===================================================================!

  function paired(laws) result(this)

    type(expression), intent(in) :: laws(:)
    type(expression)             :: this

    integer :: total, j, n, at, leaf, root

    total = sum([(laws(j) % root() + 2, j = 1, size(laws))]) + size(laws) - 1
    allocate(this % kind(total), this % first(total), this % second(total), this % position(total), &
         & this % field(total), this % order(total), this % along(total), this % mixed_order(total), &
         & this % coefficient(total))
    this % first       = 0
    this % second      = 0
    this % position    = 0
    this % field       = 0
    this % order       = 0
    this % along       = FIRST_COORDINATE
    this % mixed_order = 0
    this % coefficient = 0.0_dp
    allocate(this % cross(maxval([(size(laws(j) % cross, 1), j = 1, size(laws))]), total), source=0)
    at   = 0
    root = 0
    do j = 1, size(laws)
       ! the multiplier
       at = at + 1
       leaf = at
       this % kind(at)     = VERTEX_LEAF
       this % position(at) = ARGUMENT_MULTIPLIER
       this % field(at)    = j
       ! the law
       n = laws(j) % root()
       this % kind(at + 1:at + n)        = laws(j) % kind
       this % first(at + 1:at + n)       = shifted(laws(j) % first, at)
       this % second(at + 1:at + n)      = shifted(laws(j) % second, at)
       this % position(at + 1:at + n)    = laws(j) % position
       this % field(at + 1:at + n)       = laws(j) % field
       this % order(at + 1:at + n)       = laws(j) % order
       this % along(at + 1:at + n)       = laws(j) % along
       this % mixed_order(at + 1:at + n) = laws(j) % mixed_order
       this % coefficient(at + 1:at + n) = laws(j) % coefficient
       this % cross(1:size(laws(j) % cross, 1), at + 1:at + n) = laws(j) % cross
       at = at + n
       ! their product, and its sum with the terms before
       at = at + 1
       this % kind(at)   = VERTEX_PRODUCT
       this % first(at)  = leaf
       this % second(at) = at - 1
       if (j > 1) then
          at = at + 1
          this % kind(at)   = VERTEX_SUM
          this % first(at)  = root
          this % second(at) = at - 1
       end if
       root = at
    end do
    call this % derive_domain()

  end function paired

  !===================================================================!
  ! Returns the c-th coordinate function: read from the position of the
  ! point the expression is evaluated at. An index below one stops the
  ! program.
  !===================================================================!

  function coordinate(c) result(this)

    integer, intent(in) :: c
    type(expression)    :: this

    character(len=250) :: message

    if (c < 1) then
       write(message,'(a,i0)') 'operation_expression: a coordinate must be named by a positive index; c = ', c
       error stop trim(message)
    end if

    this = vertex(VERTEX_LEAF, ARGUMENT_COORDINATE, 0, 0.0_dp, field=c)

  end function coordinate

  !===================================================================!
  ! Returns the component of degree d of the unknown. Anything but a
  ! bare unknown, or a negative degree, stops the program: along the
  ! instants only the unknown has components.
  !===================================================================!

  function component(x, d) result(this)

    type(expression), intent(in) :: x
    integer         , intent(in) :: d
    type(expression)             :: this

    integer            :: n
    character(len=250) :: message

    n = x % root()
    if (n /= 1 .or. x % kind(1) /= VERTEX_LEAF .or. x % position(1) /= ARGUMENT_STATE) then
       write(message,'(a,i0,a,i0,a,i0)') 'operation_expression: component requires its &
            &argument to be the unknown; num_vertices = ', n, ', x % kind(1) = ', &
            & x % kind(1), ', x % position(1) = ', x % position(1)
       error stop trim(message)
    end if
    if (d < 0) then
       write(message,'(a,i0)') 'operation_expression: the degree of a derivative must not be &
            &negative; d = ', d
       error stop trim(message)
    end if

    this = vertex(VERTEX_LEAF, ARGUMENT_STATE, d, 0.0_dp, FIRST_COORDINATE, x % field(1))

  end function component

  !===================================================================!
  ! Returns the same component named along any coordinate: which one
  ! is given by its place among those declared, so a rule reads no
  ! differently whether the coordinate is a time, a length or a
  ! sample. With a mixed order the component is also of that order
  ! along the first coordinate.
  !
  !      component_along(u, x, 2)      u_xx
  !      component_along(u, x, 2, 1)   u_txx, with t the first
  !
  ! Invalid input: a mixed order below zero, or one along the first
  ! coordinate itself.
  !===================================================================!

  function component_along(x, coordinate, d, mixed_order) result(this)

    type(expression), intent(in)           :: x
    integer         , intent(in)           :: coordinate, d
    integer         , intent(in), optional :: mixed_order
    type(expression)                       :: this

    integer            :: n
    character(len=250) :: message

    n = x % root()
    if (n /= 1 .or. x % kind(1) /= VERTEX_LEAF .or. x % position(1) /= ARGUMENT_STATE) then
       write(message,'(a,i0,a,i0,a,i0)') 'operation_expression: component_along requires its &
            &argument to be the unknown; num_vertices = ', n, ', x % kind(1) = ', &
            & x % kind(1), ', x % position(1) = ', x % position(1)
       error stop trim(message)
    end if
    if (d < 0) then
       write(message,'(a,i0)') 'operation_expression: the degree of a derivative must not be &
            &negative; d = ', d
       error stop trim(message)
    end if
    if (coordinate < FIRST_COORDINATE) then
       write(message,'(a,i0,a,i0)') 'operation_expression: a coordinate must be one of those &
            &declared; coordinate = ', coordinate, ', FIRST_COORDINATE = ', FIRST_COORDINATE
       error stop trim(message)
    end if

    this = vertex(VERTEX_LEAF, ARGUMENT_STATE, d, 0.0_dp, coordinate, x % field(1))
    if (.not. present(mixed_order)) return
    if (mixed_order < 0 .or. (mixed_order > 0 .and. (coordinate == FIRST_COORDINATE .or. d < 1))) then
       error stop 'operation_expression: a mixed component is of positive order along a later &
            &coordinate and of nonnegative order along the first'
    end if
    this % mixed_order = [mixed_order]

  end function component_along

  !===================================================================!
  ! Returns the component of the unknown of a multi-index: its order
  ! along each coordinate, the first coordinate's first, a later one
  ! absent zero. The derivatives commute, so the multi-index names the
  ! component whatever the order they are taken in.
  !
  !      component_of(u, [0, 1, 1])   u_xy, with t the first
  !      component_of(u, [1, 0, 2])   u_tyy
  !
  ! Invalid input: anything but a bare unknown, or a negative order.
  !===================================================================!

  function component_of(x, index) result(this)

    type(expression), intent(in) :: x
    integer         , intent(in) :: index(:)
    type(expression)             :: this

    if (x % root() /= 1 .or. x % kind(1) /= VERTEX_LEAF .or. x % position(1) /= ARGUMENT_STATE) then
       error stop 'operation_expression: component_of requires its argument to be the unknown'
    end if
    if (any(index < 0)) then
       error stop 'operation_expression: the orders of a derivative must not be negative'
    end if
    this = leaf_of(x % field(1), index)

  end function component_of

  !===================================================================!
  ! Returns the state leaf of a field of a multi-index, stored as the
  ! leaf is named: along the first coordinate alone, along one later
  ! coordinate with its order along the first, or along several later
  ! coordinates, its orders along them as cross, the trailing zeros
  ! dropped
  !===================================================================!

  function leaf_of(field, index, declared) result(this)

    integer, intent(in)           :: field, index(:)
    logical, intent(in), optional :: declared
    type(expression)              :: this

    integer, allocatable :: beta(:)
    integer              :: c, last

    beta = index(FIRST_COORDINATE + 1:)
    select case (count(beta > 0))
    case (0)
       this = vertex(VERTEX_LEAF, ARGUMENT_STATE, index(FIRST_COORDINATE), 0.0_dp, FIRST_COORDINATE, field, &
            & declared=declared)
    case (1)
       c = FIRST_COORDINATE + findloc(beta > 0, .true., dim=1)
       this = vertex(VERTEX_LEAF, ARGUMENT_STATE, index(c), 0.0_dp, c, field, index(FIRST_COORDINATE), &
            & declared=declared)
    case default
       last = findloc(beta > 0, .true., dim=1, back=.true.)
       this = vertex(VERTEX_LEAF, ARGUMENT_STATE, sum(beta), 0.0_dp, ALONG_SEVERAL, field, index(FIRST_COORDINATE), &
            & cross=beta(1:last), declared=declared)
    end select

  end function leaf_of

  !===================================================================!
  ! Returns the derivative operator of an order along a coordinate,
  ! applied to any expression and stored in the law as a vertex. The
  ! law is not evaluated until jet_form has replaced every such vertex
  ! by the jet components it denotes. Invalid input: an order below
  ! one, or a coordinate before the first.
  !===================================================================!

  function derivative(x, along, order) result(this)

    type(expression), intent(in) :: x
    integer         , intent(in) :: along, order
    type(expression)             :: this

    character(len=250) :: message

    if (order < 1 .or. along < FIRST_COORDINATE) then
       write(message,'(a,i0,a,i0)') 'operation_expression: a derivative operator is of order one or &
            &more along a declared coordinate; order = ', order, ', along = ', along
       error stop trim(message)
    end if
    this = applied(x, VERTEX_DERIVATIVE, order, 0.0_dp)
    this % along(size(this % along)) = along

  end function derivative

  !===================================================================!
  ! Returns the jet form of a law: every derivative operator replaced
  ! by what it denotes in the jet, the total derivative of the
  ! expression it reads by the chain rule, order times along its
  ! coordinate. A law with no operator is returned as it is. A mixed
  ! derivative of a component stops the program, as the total
  ! derivative does.
  !
  !      derivative(u_t * u, x, 1)   -->   u_tx u + u_t u_x
  !===================================================================!

  function jet_form(x) result(this)

    type(expression), intent(in) :: x
    type(expression)             :: this

    if (.not. any(x % kind == VERTEX_DERIVATIVE)) then
       this = x
       return
    end if
    this = subtree(x, x % root(), resolved=.true., declared=.false.)
    if (.not. this % domain_declared) call this % derive_domain()

  end function jet_form

  !===================================================================!
  ! Returns the component a representation law defines: for a law
  ! d^b(q) - p, an operator applied to a jet component less the jet
  ! component the operator denotes, the field, the order and the
  ! coordinate of p; zeros for any other law.
  !
  !      D_t u - u_(1)   -->   [field of u, 1, the first coordinate]
  !
  ! A law that is not the difference of operators on a leaf and a
  ! leaf, whose jet form is not the difference of two equal state
  ! components, or that has no operator, is not a representation law;
  ! the shape is read before the jet form, so that no other law is
  ! differentiated.
  !===================================================================!

  function represented_component(x) result(defined)

    type(expression), intent(in) :: x
    integer                      :: defined(3)

    type(expression) :: form
    integer          :: r, a, b

    defined = 0
    if (.not. any(x % kind == VERTEX_DERIVATIVE)) return
    r = x % root()
    if (x % kind(r) /= VERTEX_DIFFERENCE) return
    a = x % first(r)
    if (x % kind(x % second(r)) /= VERTEX_LEAF) return
    do while (x % kind(a) == VERTEX_DERIVATIVE)
       a = x % first(a)
    end do
    if (x % kind(a) /= VERTEX_LEAF) return
    form = jet_form(x)
    r = form % root()
    if (form % kind(r) /= VERTEX_DIFFERENCE) return
    a = form % first(r)
    b = form % second(r)
    if (form % kind(a) /= VERTEX_LEAF .or. form % kind(b) /= VERTEX_LEAF) return
    if (form % position(a) /= ARGUMENT_STATE .or. form % position(b) /= ARGUMENT_STATE) return
    if (form % field(a) /= form % field(b) .or. form % order(a) /= form % order(b)) return
    if (form % order(b) < 1 .or. form % along(a) /= form % along(b)) return
    if (form % mixed_order(a) /= form % mixed_order(b)) return
    if (.not. same_orders(form % leaf_index(a, 1), form % leaf_index(b, 1))) return
    if (form % mixed_order(b) > 0 .or. form % along(b) == ALONG_SEVERAL) then
       error stop 'operation_expression: a representation law of a mixed component is not stated; &
            &the concretion along space defines the mixed components'
    end if
    defined = [form % field(b), form % order(b), form % along(b)]

  end function represented_component

  !===================================================================!
  ! Returns the stationarity of a Lagrangian in its j-th multiplier:
  ! the partial of the rule along that multiplier, at zero. When the
  ! Lagrangian is a sum of terms, each a multiplier times a law free of
  ! multipliers, and the j-th multiplier is read in one term alone, the
  ! partial is that term's law: its vertices, on the domain and the
  ! arguments of the Lagrangian, so that it reads the Lagrangian's
  ! tuple. A multiplier the rule does not read stops the program.
  !
  !      L = lambda_1 c_1 + lambda_2 c_2
  !      euler_lagrange(L, 2)   c_2, its own vertices on L's domain
  !      euler_lagrange(L)      [c_1, c_2], the factors found at once
  !      any other form of L    L with lambda_2 varied, dL/dlambda_2
  !===================================================================!

  function euler_lagrange_in(lagrangian, multiplier, label) result(this)

    type(expression), intent(in)           :: lagrangian
    integer         , intent(in)           :: multiplier
    character(len=*), intent(in), optional :: label
    type(expression)                       :: this

    character(len=250)   :: message
    integer, allocatable :: law(:)

    if (multiplier < 1 .or. multiplier > lagrangian % multipliers) then
       write(message,'(a,i0,a,i0)') 'operation_expression: the stationarity must be in a &
            &multiplier the Lagrangian reads; multiplier = ', multiplier, &
            & ', lagrangian % multipliers = ', lagrangian % multipliers
       error stop trim(message)
    end if
    law  = factors_of(lagrangian)
    this = stationarity_by_factor(lagrangian, multiplier, law(multiplier), label)

  end function euler_lagrange_in

  !===================================================================!
  ! Returns the stationarities of a Lagrangian in each of its
  ! multipliers, in order (euler_lagrange_in), the factors of all of
  ! them found in one pass over the Lagrangian (factors_of)
  !===================================================================!

  function euler_lagrange_in_each(lagrangian) result(laws)

    type(expression), intent(in)  :: lagrangian
    type(expression), allocatable :: laws(:)

    integer, allocatable :: law(:)
    integer              :: j

    law = factors_of(lagrangian)
    allocate(laws(lagrangian % multipliers))
    do j = 1, lagrangian % multipliers
       laws(j) = stationarity_by_factor(lagrangian, j, law(j))
    end do

  end function euler_lagrange_in_each

  !===================================================================!
  ! Returns the stationarity in the j-th multiplier, given the vertex
  ! of the law it multiplies (factors_of): that law's ancestry on the
  ! Lagrangian's domain where the vertex is given, the Lagrangian with
  ! the multiplier varied where it is zero
  !===================================================================!

  function stationarity_by_factor(lagrangian, multiplier, law, label) result(this)

    type(expression), intent(in)           :: lagrangian
    integer         , intent(in)           :: multiplier, law
    character(len=*), intent(in), optional :: label
    type(expression)                       :: this

    if (law > 0) then
       ! the law the multiplier multiplies, the ancestry of its root,
       ! on the Lagrangian's domain, its own never derived
       this = subtree(lagrangian, law, declared=.false.)
       this % fields                = lagrangian % fields
       this % multipliers           = lagrangian % multipliers
       this % designs               = lagrangian % designs
       this % position_coordinates  = lagrangian % position_coordinates
       this % field_degree          = lagrangian % field_degree
       this % mixed_degree_of_field = lagrangian % mixed_degree_of_field
       this % degrees               = lagrangian % degrees
       this % cross_degree          = lagrangian % cross_degree
       call this % share_arguments(lagrangian)
       call this % declare_domain(label)
       return
    end if
    this = lagrangian
    this % varied = multiplier
    call this % derive_domain(label)

  end function stationarity_by_factor

  !===================================================================!
  ! Returns, for each multiplier j, the vertex of the law it
  ! multiplies, in a Lagrangian whose terms are summed and the j-th
  ! multiplier read once, as a factor of a term whose other factor
  ! reads no multiplier; zero for a multiplier of any other form. One
  ! pass finds them all: the multiplier leaves and the readers of each
  ! vertex counted, the vertices whose subtree reads a multiplier
  ! marked in evaluation order, and the terms reached from the root
  ! through sums alone, each once.
  !===================================================================!

  function factors_of(lagrangian) result(law)

    type(expression), intent(in) :: lagrangian
    integer, allocatable         :: law(:)

    integer, allocatable :: leaves(:), leaf(:), readers(:), pending(:)
    logical, allocatable :: reads_multiplier(:), reached(:)
    integer              :: n, i, k, top, other, j

    n = lagrangian % root()
    allocate(law(lagrangian % multipliers), leaves(lagrangian % multipliers), source=0)
    allocate(leaf(lagrangian % multipliers), source=0)
    allocate(readers(n), source=0)
    allocate(reads_multiplier(n), reached(n), source=.false.)
    do i = 1, n
       if (lagrangian % first(i)  > 0) readers(lagrangian % first(i))  = readers(lagrangian % first(i))  + 1
       if (lagrangian % second(i) > 0) readers(lagrangian % second(i)) = readers(lagrangian % second(i)) + 1
       if (multiplier_leaf(i)) then
          j         = lagrangian % field(i)
          leaves(j) = leaves(j) + 1
          if (leaf(j) == 0) leaf(j) = i
          reads_multiplier(i) = .true.
       end if
       if (lagrangian % first(i)  > 0) reads_multiplier(i) = reads_multiplier(i) .or. &
            & reads_multiplier(lagrangian % first(i))
       if (lagrangian % second(i) > 0) reads_multiplier(i) = reads_multiplier(i) .or. &
            & reads_multiplier(lagrangian % second(i))
    end do

    ! the terms, through the sums from the root, each vertex once
    allocate(pending(n))
    top          = 1
    pending(top) = n
    reached(n)   = .true.
    do while (top > 0)
       i   = pending(top)
       top = top - 1
       select case (lagrangian % kind(i))
       case (VERTEX_SUM)
          do k = 1, 2
             other = merge(lagrangian % first(i), lagrangian % second(i), k == 1)
             if (reached(other)) cycle
             reached(other) = .true.
             top            = top + 1
             pending(top)   = other
          end do
       case (VERTEX_PRODUCT)
          if (multiplier_leaf(lagrangian % first(i)))  call factor_found(lagrangian % first(i), lagrangian % second(i))
          if (multiplier_leaf(lagrangian % second(i))) call factor_found(lagrangian % second(i), lagrangian % first(i))
       end select
    end do

  contains

    !-----------------------------------------------------------------!
    ! Returns whether vertex k is a multiplier's leaf
    !-----------------------------------------------------------------!

    logical function multiplier_leaf(k)

      integer, intent(in) :: k

      multiplier_leaf = lagrangian % kind(k) == VERTEX_LEAF .and. lagrangian % position(k) == ARGUMENT_MULTIPLIER

    end function multiplier_leaf

    !-----------------------------------------------------------------!
    ! States the factor of the multiplier at the leaf m, the vertex f
    ! it multiplies: the multiplier read once, by one reader, and f
    ! reading no multiplier
    !-----------------------------------------------------------------!

    subroutine factor_found(m, f)

      integer, intent(in) :: m, f

      j = lagrangian % field(m)
      if (leaves(j) /= 1 .or. readers(leaf(j)) /= 1) return
      if (reads_multiplier(f)) return
      law(j) = f

    end subroutine factor_found

  end function factors_of

  !===================================================================!
  ! Returns the Lagrangian with every multiplier at zero, which for a
  ! Lagrangian linear in them is the functional beside the constraints
  !===================================================================!

  function at_zero(lagrangian, label) result(this)

    type(expression), intent(in)           :: lagrangian
    character(len=*), intent(in), optional :: label
    type(expression)                       :: this

    this = lagrangian
    this % varied = 0
    call this % derive_domain(label)

  end function at_zero

  !===================================================================!
  ! Returns a binary vertex of kind reading two roots. The left
  ! operand's vertices keep their places; of the right operand's, only
  ! those the left lacks are appended, each read renumbered; the new
  ! root reads both roots and is last. A vertex is identified by what
  ! it is (its kind, its reads, its leaf, its constant), so a
  ! subexpression the two operands both hold is stored once:
  !
  !      a: 1 .. na | b's own: na + 1 .. n | root: reads na, map(nb)
  !===================================================================!

  function joined(a, b, kind) result(this)

    type(expression), intent(in) :: a, b
    integer         , intent(in) :: kind
    type(expression)             :: this

    integer, allocatable :: table(:), map(:)
    integer              :: na, nb, n, j, k, rows, capacity

    na   = a % root()
    nb   = b % root()
    rows = max(size(a % cross, 1), size(b % cross, 1))

    ! space for every vertex of both and the root, trimmed at the end
    allocate(this % kind(na + nb + 1), this % first(na + nb + 1), this % second(na + nb + 1), &
         & this % position(na + nb + 1), this % field(na + nb + 1), this % order(na + nb + 1), &
         & this % along(na + nb + 1), this % mixed_order(na + nb + 1), this % coefficient(na + nb + 1))
    allocate(this % cross(rows, na + nb + 1), source=0)
    this % kind(1:na)        = a % kind(1:na)
    this % first(1:na)       = a % first(1:na)
    this % second(1:na)      = a % second(1:na)
    this % position(1:na)    = a % position(1:na)
    this % field(1:na)       = a % field(1:na)
    this % order(1:na)       = a % order(1:na)
    this % along(1:na)       = a % along(1:na)
    this % mixed_order(1:na) = a % mixed_order(1:na)
    this % coefficient(1:na) = a % coefficient(1:na)
    this % cross(1:size(a % cross, 1), 1:na) = a % cross(:, 1:na)

    ! the left operand's vertices, indexed by what each is
    capacity = 2 * (na + nb) + 1
    allocate(table(capacity), source=0)
    do j = 1, na
       k = this % vertex_place(table, j)
       if (k == 0) call this % index_vertex(table, j)
    end do

    ! the right operand's, each either found among those stored or
    ! appended with its reads renumbered
    allocate(map(0:nb), source=0)
    n = na
    do j = 1, nb
       n = n + 1
       this % kind(n)        = b % kind(j)
       this % first(n)       = map(b % first(j))
       this % second(n)      = map(b % second(j))
       this % position(n)    = b % position(j)
       this % field(n)       = b % field(j)
       this % order(n)       = b % order(j)
       this % along(n)       = b % along(j)
       this % mixed_order(n) = b % mixed_order(j)
       this % coefficient(n) = b % coefficient(j)
       this % cross(:, n)    = 0
       this % cross(1:size(b % cross, 1), n) = b % cross(:, j)
       k = this % vertex_place(table, n)
       if (k > 0) then
          map(j) = k
          n = n - 1
       else
          call this % index_vertex(table, n)
          map(j) = n
       end if
    end do

    ! the root, last
    n = n + 1
    this % kind(n)        = kind
    this % first(n)       = na
    this % second(n)      = map(nb)
    this % position(n)    = 0
    this % field(n)       = 0
    this % order(n)       = 0
    this % along(n)       = FIRST_COORDINATE
    this % mixed_order(n) = 0
    this % coefficient(n) = 0.0_dp
    this % cross(:, n)    = 0

    call this % keep_vertices(n)
    if (a % domain_declared .and. b % domain_declared) call this % derive_domain()

  end function joined

  !===================================================================!
  ! Returns the place of a vertex already indexed in the table that is
  ! the vertex at i, the same kind, reads, leaf and constant; zero when
  ! none is. The table is open addressing, a place per slot, zero for
  ! an empty slot.
  !===================================================================!

  pure integer function vertex_place(this, table, i) result(place)

    class(expression), intent(in) :: this
    integer          , intent(in) :: table(:), i

    integer :: slot

    slot = this % vertex_slot(i, size(table))
    do
       place = table(slot)
       if (place == 0) return
       if (place /= i .and. this % same_vertex(place, i)) return
       slot = modulo(slot, size(table)) + 1
    end do

  end function vertex_place

  !===================================================================!
  ! Indexes the vertex at i in the table, at the first empty slot from
  ! its hash
  !===================================================================!

  pure subroutine index_vertex(this, table, i)

    class(expression), intent(in)    :: this
    integer          , intent(inout) :: table(:)
    integer          , intent(in)    :: i

    integer :: slot

    slot = this % vertex_slot(i, size(table))
    do while (table(slot) /= 0)
       slot = modulo(slot, size(table)) + 1
    end do
    table(slot) = i

  end subroutine index_vertex

  !===================================================================!
  ! Returns the first slot of the vertex at i in a table of capacity
  ! slots: a hash of what the vertex is, rotated and combined so that it
  ! never overflows
  !===================================================================!

  pure integer function vertex_slot(this, i, capacity) result(slot)

    class(expression), intent(in) :: this
    integer          , intent(in) :: i, capacity

    integer(int64) :: hash, bits(storage_size(0.0_dp) / 64)
    integer        :: k

    hash = int(this % kind(i), int64)
    hash = mixed(hash, this % first(i))
    hash = mixed(hash, this % second(i))
    hash = mixed(hash, this % position(i))
    hash = mixed(hash, this % field(i))
    hash = mixed(hash, this % order(i))
    hash = mixed(hash, this % along(i))
    hash = mixed(hash, this % mixed_order(i))
    do k = 1, size(this % cross, 1)
       hash = mixed(hash, this % cross(k, i))
    end do
    bits = transfer(this % coefficient(i), bits)
    do k = 1, size(bits)
       hash = ieor(ishftc(hash, 7), bits(k))
    end do
    slot = int(modulo(iand(hash, huge(hash)), int(capacity, int64))) + 1

  contains

    pure integer(int64) function mixed(hash, value)
      integer(int64), intent(in) :: hash
      integer       , intent(in) :: value
      mixed = ieor(ishftc(hash, 7), int(value, int64))
    end function mixed

  end function vertex_slot

  !===================================================================!
  ! Returns whether the vertices at i and j are one vertex: the same
  ! kind and reads, the same leaf, and a constant or exponent of the
  ! same bits
  !===================================================================!

  pure logical function same_vertex(this, i, j)

    class(expression), intent(in) :: this
    integer          , intent(in) :: i, j

    same_vertex = this % kind(i) == this % kind(j) .and. this % first(i) == this % first(j) &
         & .and. this % second(i) == this % second(j) .and. this % position(i) == this % position(j) &
         & .and. this % field(i) == this % field(j) .and. this % order(i) == this % order(j) &
         & .and. this % along(i) == this % along(j) .and. this % mixed_order(i) == this % mixed_order(j) &
         & .and. all(this % cross(:, i) == this % cross(:, j)) &
         & .and. transfer(this % coefficient(i), 0_int64) == transfer(this % coefficient(j), 0_int64)

  end function same_vertex

  !===================================================================!
  ! Keeps the first n vertices of the table, those formed, and drops
  ! the unused space
  !===================================================================!

  subroutine keep_vertices(this, n)

    class(expression), intent(inout) :: this
    integer          , intent(in)    :: n

    this % kind        = this % kind(1:n)
    this % first       = this % first(1:n)
    this % second      = this % second(1:n)
    this % position    = this % position(1:n)
    this % field       = this % field(1:n)
    this % order       = this % order(1:n)
    this % along       = this % along(1:n)
    this % mixed_order = this % mixed_order(1:n)
    this % coefficient = this % coefficient(1:n)
    this % cross       = this % cross(:, 1:n)

  end subroutine keep_vertices

  !===================================================================!
  ! Returns the ancestry of the vertex at i: the vertices it reads,
  ! directly or through others, and itself. The vertices are in
  ! evaluation order, so one sweep down from i marks them all.
  !===================================================================!

  pure function ancestry(this, i) result(on)

    class(expression), intent(in) :: this
    integer          , intent(in) :: i
    logical                       :: on(i)

    integer :: k

    on    = .false.
    on(i) = .true.
    do k = i, 1, -1
       if (.not. on(k)) cycle
       if (this % first(k)  > 0) on(this % first(k))  = .true.
       if (this % second(k) > 0) on(this % second(k)) = .true.
    end do

  end function ancestry

  !===================================================================!
  ! Returns the cross orders of two vertex tables side by side and n
  ! columns of zeros after them, as many rows as the longer has
  !===================================================================!

  pure function stacked(a, b, n) result(c)

    integer, intent(in) :: a(:,:), b(:,:), n
    integer             :: c(max(size(a, 1), size(b, 1)), size(a, 2) + size(b, 2) + n)

    c = 0
    c(1:size(a, 1), 1:size(a, 2)) = a
    c(1:size(b, 1), size(a, 2) + 1:size(a, 2) + size(b, 2)) = b

  end function stacked

  !===================================================================!
  ! Returns whether two multi-indices are equal, the shorter's absent
  ! orders zero
  !===================================================================!

  pure logical function same_orders(a, b)

    integer, intent(in) :: a(:), b(:)

    integer :: n

    n = min(size(a), size(b))
    same_orders = all(a(1:n) == b(1:n)) .and. all(a(n + 1:) == 0) .and. all(b(n + 1:) == 0)

  end function same_orders

  !===================================================================!
  ! Returns the copy of the subtree at i; resolved, every derivative
  ! operator replaced by the total derivatives it denotes, as jet_form
  ! requires; declared false, a subtree free of derivative operators
  ! is left undeclared, an operand of a differentiation.
  !===================================================================!

  recursive function subtree(x, i, resolved, declared) result(this)

    type(expression), intent(in)           :: x
    integer         , intent(in)           :: i
    logical         , intent(in), optional :: resolved, declared
    type(expression)                       :: this

    integer, allocatable :: place(:), members(:)
    logical, allocatable :: on(:)
    integer :: k, n
    logical :: jet, operated

    jet = .false.
    if (present(resolved)) jet = resolved
    ! a subtree free of derivative operators is the ancestry of its
    ! root, in order and renumbered, the root last: the vertices the
    ! joins below would form, each once. The members are listed once
    ! and every table gathered at them, a vertex's place among them
    ! its new number and a child's place 0 where it has none
    on = x % ancestry(i)
    allocate(place(0:i), members(count(on)))
    place(0) = 0
    n        = 0
    operated = .false.
    do k = 1, i
       if (on(k)) then
          n          = n + 1
          members(n) = k
          operated   = operated .or. x % kind(k) == VERTEX_DERIVATIVE
       end if
       place(k) = n
    end do
    if (.not. operated) then
       this % kind        = x % kind(members)
       this % first       = place(x % first(members))
       this % second      = place(x % second(members))
       this % position    = x % position(members)
       this % field       = x % field(members)
       this % order       = x % order(members)
       this % along       = x % along(members)
       this % mixed_order = x % mixed_order(members)
       this % coefficient = x % coefficient(members)
       this % cross       = x % cross(:, members)
       if (present(declared)) then
          if (.not. declared) return
       end if
       call this % derive_domain()
       return
    end if
    select case (x % kind(i))
    case (VERTEX_LEAF)
       if (x % position(i) == ARGUMENT_STATE .and. x % along(i) == ALONG_SEVERAL) then
          this = leaf_of(x % field(i), x % leaf_index(i, 1), declared=declared)
       else
          this = vertex(VERTEX_LEAF, x % position(i), x % order(i), 0.0_dp, x % along(i), x % field(i), &
               & x % mixed_order(i), declared=declared)
       end if
    case (VERTEX_CONSTANT)
       this = constant(x % coefficient(i), declared=declared)
    case (VERTEX_SUM, VERTEX_DIFFERENCE, VERTEX_PRODUCT, VERTEX_QUOTIENT)
       this = joined(subtree(x, x % first(i), resolved, declared), subtree(x, x % second(i), resolved, declared), &
            & x % kind(i))
    case (VERTEX_DERIVATIVE)
       this = subtree(x, x % first(i), resolved, declared)
       if (.not. jet) then
          this = derivative(this, x % along(i), x % order(i))
          return
       end if
       ! the total derivatives, each undeclared where the subtree is
       do k = 1, x % order(i)
          this = differentiated(this, 3, 0, [0], x % along(i), declared=.false.)
       end do
       if (.not. (this % domain_declared .or. left_undeclared())) call this % derive_domain()
    case default
       this = applied(subtree(x, x % first(i), resolved, declared), x % kind(i), x % order(i), x % coefficient(i))
    end select

  contains

    ! whether the subtree is left undeclared, an operand of a further
    ! differentiation
    logical function left_undeclared()
      left_undeclared = .false.
      if (present(declared)) left_undeclared = .not. declared
    end function left_undeclared

  end function subtree

  !===================================================================!
  ! Returns whether x is the constant c alone
  !===================================================================!

  pure logical function is_constant(x, c)

    type(expression), intent(in) :: x
    real(dp)        , intent(in) :: c

    is_constant = .false.
    if (x % root() == 1) then
       if (x % kind(1) == VERTEX_CONSTANT) is_constant = x % coefficient(1) == c
    end if

  end function is_constant

  !===================================================================!
  ! Returns the product of this and b, simplified by the identities of
  ! zero and one: 0 b = 0, 1 b = b, b 1 = b
  !===================================================================!

  function simplify_product(this, b) result(product)

    class(expression), intent(in) :: this
    type(expression) , intent(in) :: b
    type(expression)              :: product

    if (is_constant(this, 0.0_dp) .or. is_constant(b, 0.0_dp)) then
       product = constant(0.0_dp)
    else if (is_constant(this, 1.0_dp)) then
       product = b
    else if (is_constant(b, 1.0_dp)) then
       product = this
    else
       product = this * b
    end if

  end function simplify_product

  !===================================================================!
  ! Returns the sum of this and b, simplified by the identity of zero:
  ! 0 + b = b, b + 0 = b
  !===================================================================!

  function simplify_sum(this, b) result(sum)

    class(expression), intent(in) :: this
    type(expression) , intent(in) :: b
    type(expression)              :: sum

    if (is_constant(this, 0.0_dp)) then
       sum = b
    else if (is_constant(b, 0.0_dp)) then
       sum = this
    else
       sum = this + b
    end if

  end function simplify_sum

  !===================================================================!
  ! Returns the difference of this and b, simplified by the identity of
  ! zero: b - 0 = b, 0 - b = -b
  !===================================================================!

  function simplify_difference(this, b) result(difference)

    class(expression), intent(in) :: this
    type(expression) , intent(in) :: b
    type(expression)              :: difference

    if (is_constant(b, 0.0_dp)) then
       difference = this
    else if (is_constant(this, 0.0_dp)) then
       difference = -b
    else
       difference = this - b
    end if

  end function simplify_difference

  !===================================================================!
  ! Returns the derivative of x, its leaves differentiated by the mode
  !
  !      mode   the derivative
  !      1      the partial in the state component of the field of the
  !             multi-index target
  !      2      the partial in the design field
  !      3      the total derivative along the coordinate along
  !      4      the partial in the coordinate along, its explicit
  !             occurrence: every state component's leaf zero
  !
  ! Given the rates of the fields (rate_field, rate_order), the total
  ! derivative reads the rate of a field's leaf as the leaf of the
  ! field given for it, of rate_order more orders along the coordinate,
  ! and a field given none, rate_field zero, as not moving:
  !
  !      rate_field = [2, 0, 3], rate_order = [0, 0, 1]
  !      u_1 u_2 + u_3   -->   u_2 u_2 + u_3,t
  !
  ! One sweep over the vertices in evaluation order forms the
  ! derivative of each vertex once, from the derivatives of the
  ! vertices it reads, in one table with x's vertices that the
  ! derivative reads, each vertex in it once: a vertex that reads no
  ! leaf the mode differentiates (leaves_read) has the derivative zero,
  ! and the identities of zero and one are applied as each vertex is
  ! formed,
  !
  !      d(a + b) = da + db           d(a b) = da b + a db
  !      d(a - b) = da - db           d(a / b) = (da b - a db) / (b b)
  !      d(a^n) = n a^(n-1) da        d(f(a)) = f'(a) da
  !      0 b = 0, 1 b = b, b 1 = b, 0 + b = b, b - 0 = b, 0 - b = -b
  !
  ! The derivative is the ancestry of the root's, declared unless
  ! declared is false, an operand of a further differentiation.
  !===================================================================!

  function differentiated(x, mode, field, target, along, rate_field, rate_order, declared) result(this)

    type(expression), intent(in)           :: x
    integer         , intent(in)           :: mode, field, target(:), along
    integer         , intent(in), optional :: rate_field(:), rate_order(:)
    logical         , intent(in), optional :: declared
    type(expression)                       :: this

    type(expression)     :: g
    integer, allocatable :: d(:), placed(:), table(:)
    logical, allocatable :: reads(:)
    integer              :: n, m, i, a, b, da, db, p, t, k

    reads = leaves_read(x, mode, field, target, along, rate_field)
    n     = x % root()
    allocate(d(n), placed(n), source=0)
    m = 0
    k = max(n, 16)
    allocate(g % kind(k), g % first(k), g % second(k), g % position(k), g % field(k), g % order(k), &
         & g % along(k), g % mixed_order(k), g % coefficient(k))
    allocate(g % cross(size(x % cross, 1), k), source=0)
    allocate(table(4 * k), source=0)

    ! the derivative of each vertex, from those of the vertices it reads
    do i = 1, n
       if (.not. reads(i)) cycle
       a = x % first(i)
       b = x % second(i)
       if (a > 0) da = d(a)
       if (b > 0) db = d(b)
       select case (x % kind(i))
       case (VERTEX_DERIVATIVE)
          error stop 'operation_expression: a law with a derivative operator is differentiated only in its &
               &jet form; jet_form replaces the operator by the jet components it denotes'
       case (VERTEX_LEAF)
          d(i) = leaf_derivative(i)
       case (VERTEX_SUM)
          d(i) = sum_of(da, db)
       case (VERTEX_DIFFERENCE)
          d(i) = difference_of(da, db)
       case (VERTEX_PRODUCT)
          if (is_zero(da)) then
             d(i) = product_of(primal(a), db)
          else if (is_zero(db)) then
             d(i) = product_of(da, primal(b))
          else
             p    = product_of(da, primal(b))
             t    = product_of(primal(a), db)
             d(i) = sum_of(p, t)
          end if
       case (VERTEX_QUOTIENT)
          if (is_zero(da) .and. is_zero(db)) cycle
          p    = product_of(da, primal(b))
          t    = product_of(primal(a), db)
          d(i) = difference_of(p, t)
          if (.not. is_zero(d(i))) then
             d(i) = operation(VERTEX_QUOTIENT, d(i), operation(VERTEX_PRODUCT, primal(b), primal(b)))
          end if
       case (VERTEX_INTEGER_POWER)
          if (is_zero(da)) cycle
          k = nint(x % coefficient(i))
          if (k == 1) then
             d(i) = da
          else if (k == 2) then
             d(i) = product_of(product_of(constant_of(2.0_dp), primal(a)), da)
          else if (k /= 0) then
             p    = operation(VERTEX_INTEGER_POWER, primal(a), 0, 0, real(k - 1, dp))
             d(i) = product_of(product_of(constant_of(real(k, dp)), p), da)
          end if
       case (VERTEX_REAL_POWER)
          if (is_zero(da)) cycle
          p    = operation(VERTEX_REAL_POWER, primal(a), 0, 0, x % coefficient(i) - 1.0_dp)
          d(i) = product_of(product_of(constant_of(x % coefficient(i)), p), da)
       case (VERTEX_FUNCTION)
          if (is_zero(da)) cycle
          select case (x % order(i))
          case (SINE)
             d(i) = product_of(operation(VERTEX_FUNCTION, primal(a), 0, COSINE), da)
          case (COSINE)
             p    = negation(operation(VERTEX_FUNCTION, primal(a), 0, SINE))
             d(i) = product_of(p, da)
          case (EXPONENTIAL)
             d(i) = product_of(operation(VERTEX_FUNCTION, primal(a), 0, EXPONENTIAL), da)
          case (LOGARITHM)
             d(i) = operation(VERTEX_QUOTIENT, da, primal(a))
          case (SQUARE_ROOT)
             p    = operation(VERTEX_FUNCTION, primal(a), 0, SQUARE_ROOT)
             d(i) = operation(VERTEX_QUOTIENT, da, operation(VERTEX_PRODUCT, constant_of(2.0_dp), p))
          case (UNIT_STEP)
             error stop 'operation_expression: the derivative of a step along a variable its argument reads is a &
                  &measure, not a function'
          case (POSITIVE_PART)
             d(i) = product_of(operation(VERTEX_FUNCTION, primal(a), 0, UNIT_STEP), da)
          case default
             error stop 'operation_expression: the function is not one this module differentiates'
          end select
       case (VERTEX_CONSTANT)
          d(i) = 0
       case default
          error stop 'operation_expression: the vertex kind is not one this module differentiates'
       end select
    end do

    if (d(n) == 0) then
       this = constant(0.0_dp, declared=.false.)
    else
       this = subtree(g, d(n), declared=.false.)
    end if
    if (present(declared)) then
       if (.not. declared) return
    end if
    call this % derive_domain()

  contains

    ! the derivative of the leaf at i by the mode, zero where it is a
    ! constant zero
    integer function leaf_derivative(i) result(place)
      integer, intent(in)  :: i
      integer, allocatable :: index(:)
      place = 0
      select case (mode)
      case (1)
         if (x % position(i) == ARGUMENT_STATE .and. x % field(i) == field) then
            if (same_orders(x % leaf_index(i, 1), target)) place = constant_of(1.0_dp)
         end if
      case (2)
         if (x % position(i) == ARGUMENT_DESIGN .and. x % field(i) == field) place = constant_of(1.0_dp)
      case (3)
         if (x % position(i) == ARGUMENT_STATE .and. present(rate_field)) then
            ! the rate of the field read as the field given for it, of
            ! as many orders more along the coordinate as given
            if (rate_field(x % field(i)) > 0) then
               index = x % leaf_index(i, along)
               index(along) = index(along) + rate_order(x % field(i))
               place = vertex_of(leaf_of(rate_field(x % field(i)), index, declared=.false.))
            end if
         else if (x % position(i) == ARGUMENT_STATE) then
            ! one order more along the coordinate, the derivatives
            ! commuting
            index = x % leaf_index(i, along)
            index(along) = index(along) + 1
            place = vertex_of(leaf_of(x % field(i), index, declared=.false.))
         else if (x % position(i) == ARGUMENT_COORDINATE .and. x % field(i) == along) then
            place = constant_of(1.0_dp)
         end if
      case (4)
         if (x % position(i) == ARGUMENT_COORDINATE .and. x % field(i) == along) place = constant_of(1.0_dp)
      end select
    end function leaf_derivative

    ! whether a place is zero: no vertex, or the constant zero
    logical function is_zero(v)
      integer, intent(in) :: v
      is_zero = v == 0
      if (v > 0) is_zero = g % kind(v) == VERTEX_CONSTANT .and. g % coefficient(v) == 0.0_dp
    end function is_zero

    ! whether a place is the constant one
    logical function is_one(v)
      integer, intent(in) :: v
      is_one = .false.
      if (v > 0) is_one = g % kind(v) == VERTEX_CONSTANT .and. g % coefficient(v) == 1.0_dp
    end function is_one

    ! the product, the sum, the difference and the negation by the
    ! identities of zero and one
    integer function product_of(u, v) result(place)
      integer, intent(in) :: u, v
      if (is_zero(u) .or. is_zero(v)) then
         place = 0
      else if (is_one(u)) then
         place = v
      else if (is_one(v)) then
         place = u
      else
         place = operation(VERTEX_PRODUCT, u, v)
      end if
    end function product_of

    integer function sum_of(u, v) result(place)
      integer, intent(in) :: u, v
      if (is_zero(u)) then
         place = v
      else if (is_zero(v)) then
         place = u
      else
         place = operation(VERTEX_SUM, u, v)
      end if
    end function sum_of

    integer function difference_of(u, v) result(place)
      integer, intent(in) :: u, v
      if (is_zero(v)) then
         place = u
      else if (is_zero(u)) then
         place = negation(v)
      else
         place = operation(VERTEX_DIFFERENCE, u, v)
      end if
    end function difference_of

    integer function negation(v) result(place)
      integer, intent(in) :: v
      place = operation(VERTEX_PRODUCT, constant_of(-1.0_dp), v)
    end function negation

    ! the place of x's vertex k in the table, its ancestry placed first
    recursive integer function primal(k) result(place)
      integer, intent(in) :: k
      integer             :: u, v
      if (placed(k) == 0) then
         u = 0
         v = 0
         if (x % first(k) > 0) u = primal(x % first(k))
         if (x % second(k) > 0) v = primal(x % second(k))
         placed(k) = placed_vertex(x % kind(k), u, v, x % position(k), x % field(k), x % order(k), x % along(k), &
              & x % mixed_order(k), x % coefficient(k), x % cross(:, k))
      end if
      place = placed(k)
    end function primal

    ! the place of an operation on the places u and v, of a function
    ! index or an exponent
    integer function operation(kind, u, v, order, coefficient) result(place)
      integer , intent(in)           :: kind, u, v
      integer , intent(in), optional :: order
      real(dp), intent(in), optional :: coefficient
      integer  :: o
      real(dp) :: c
      o = 0
      c = 0.0_dp
      if (present(order)) o = order
      if (present(coefficient)) c = coefficient
      place = placed_vertex(kind, u, v, 0, 0, o, FIRST_COORDINATE, 0, c, [integer ::])
    end function operation

    ! the place of a constant, and of the one vertex of a leaf
    integer function constant_of(c) result(place)
      real(dp), intent(in) :: c
      place = vertex_of(constant(c, declared=.false.))
    end function constant_of

    integer function vertex_of(e) result(place)
      type(expression), intent(in) :: e
      place = placed_vertex(e % kind(1), 0, 0, e % position(1), e % field(1), e % order(1), e % along(1), &
           & e % mixed_order(1), e % coefficient(1), e % cross(:, 1))
    end function vertex_of

    ! the place of a vertex: the one in the table that is the same, or
    ! the vertex appended, the table grown where it is full
    integer function placed_vertex(kind, u, v, position, leaf_field, order, leaf_along, mixed, coefficient, cross) &
         & result(place)
      integer , intent(in) :: kind, u, v, position, leaf_field, order, leaf_along, mixed, cross(:)
      real(dp), intent(in) :: coefficient
      if (m == size(g % kind) .or. size(cross) > size(g % cross, 1)) call grown(size(cross))
      m = m + 1
      g % kind(m)        = kind
      g % first(m)       = u
      g % second(m)      = v
      g % position(m)    = position
      g % field(m)       = leaf_field
      g % order(m)       = order
      g % along(m)       = leaf_along
      g % mixed_order(m) = mixed
      g % coefficient(m) = coefficient
      g % cross(:, m)    = 0
      g % cross(1:size(cross), m) = cross
      place = g % vertex_place(table, m)
      if (place > 0) then
         m = m - 1
         return
      end if
      call g % index_vertex(table, m)
      place = m
    end function placed_vertex

    ! the table of twice the vertices, and of rows cross orders at least
    subroutine grown(rows)
      integer, intent(in)  :: rows
      integer, allocatable :: cross(:,:)
      integer              :: j, c
      c = 2 * size(g % kind)
      g % kind        = [g % kind(1:m), (0, j = m + 1, c)]
      g % first       = [g % first(1:m), (0, j = m + 1, c)]
      g % second      = [g % second(1:m), (0, j = m + 1, c)]
      g % position    = [g % position(1:m), (0, j = m + 1, c)]
      g % field       = [g % field(1:m), (0, j = m + 1, c)]
      g % order       = [g % order(1:m), (0, j = m + 1, c)]
      g % along       = [g % along(1:m), (0, j = m + 1, c)]
      g % mixed_order = [g % mixed_order(1:m), (0, j = m + 1, c)]
      g % coefficient = [g % coefficient(1:m), (0.0_dp, j = m + 1, c)]
      allocate(cross(max(rows, size(g % cross, 1)), c), source=0)
      cross(1:size(g % cross, 1), 1:m) = g % cross(:, 1:m)
      call move_alloc(cross, g % cross)
      deallocate(table)
      allocate(table(4 * c), source=0)
      do j = 1, m
         call g % index_vertex(table, j)
      end do
    end subroutine grown

  end function differentiated

  !===================================================================!
  ! Returns the partial in the state component of the field of that
  ! order along the coordinate, every other leaf unchanged
  !===================================================================!

  function partial_derivative(x, field, order, along) result(this)

    type(expression), intent(in)           :: x
    integer         , intent(in)           :: field, order
    integer         , intent(in), optional :: along
    type(expression)                       :: this

    integer, allocatable :: target(:)
    integer              :: c

    c = FIRST_COORDINATE
    if (present(along)) c = along
    allocate(target(max(c, FIRST_COORDINATE)), source=0)
    if (order > 0) target(c) = order
    this = differentiated(x, 1, field, target, c)

  end function partial_derivative

  !===================================================================!
  ! Returns the partial in the state component of the field of a
  ! multi-index, its order along each coordinate, the first
  ! coordinate's first, every other leaf unchanged
  !
  !      partial_in_component(u_x u_y + u_xy, 1, [0, 1, 1])   1
  !===================================================================!

  function partial_in_component(x, field, index) result(this)

    type(expression), intent(in) :: x
    integer         , intent(in) :: field, index(:)
    type(expression)             :: this

    this = differentiated(x, 1, field, index, FIRST_COORDINATE)

  end function partial_in_component

  !===================================================================!
  ! Returns the partial in the i-th design
  !===================================================================!

  function partial_in_design(x, field) result(this)

    type(expression), intent(in) :: x
    integer         , intent(in) :: field
    type(expression)             :: this

    this = differentiated(x, 2, field, [0], FIRST_COORDINATE)

  end function partial_in_design

  !===================================================================!
  ! Returns the partial in the coordinate along, its explicit
  ! occurrence, every state component unchanged: of u - d sin(w t) in
  ! t, -d w cos(w t). With the total derivative, the chain rule,
  !
  !      D_t x  =  dx/dt  +  dx/du u_(1)  +  dx/du_(1) u_(2)  +  ...
  !===================================================================!

  function partial_in_coordinate(x, along) result(this)

    type(expression), intent(in) :: x
    integer         , intent(in) :: along
    type(expression)             :: this

    this = differentiated(x, 4, 0, [0], along)

  end function partial_in_coordinate

  !===================================================================!
  ! Returns the trace on the level where the coordinate along takes
  ! the value at, the restriction to the constant
  !
  !      y w_x + D_y (y w)   on y = 1/2      w_x / 2 + w
  !===================================================================!

  function trace(this, along, at) result(traced)

    class(expression), intent(in) :: this
    integer          , intent(in) :: along
    real(dp)         , intent(in) :: at
    type(expression)              :: traced

    traced = this % restricted(along, constant(at))

  end function trace

  !===================================================================!
  ! Returns the restriction to the level where the coordinate along
  ! takes the value of the expression to: every leaf of that coordinate
  ! replaced by it, every other vertex formed again over the vertices
  ! it reads, so that to may read that coordinate itself, as a change
  ! of the coordinate's scale does. A derivative operator along that
  ! coordinate does not commute with the restriction, so such an
  ! expression is first put in its jet form, each operator replaced by
  ! the total derivatives it denotes; the unknowns are functions of the
  ! other coordinates, so a component of their jet along that
  ! coordinate is zero.
  !
  !      y w_x + D_y (y w)   on y = h / 2      h w_x / 2 + w
  !      z**2 w              on z = h z        h**2 z**2 w
  !===================================================================!

  function restricted(this, along, to) result(traced)

    class(expression), intent(in) :: this
    integer          , intent(in) :: along
    type(expression) , intent(in) :: to
    type(expression)              :: traced

    type(expression)              :: x
    type(expression), allocatable :: formed(:)
    integer                       :: k

    ! the operators along the coordinate replaced by what they denote
    x = this
    if (any(this % kind == VERTEX_DERIVATIVE .and. this % along == along)) x = jet_form(this)

    ! each vertex formed again over the vertices it reads, in order
    allocate(formed(size(x % kind)))
    do k = 1, size(x % kind)
       select case (x % kind(k))
       case (VERTEX_LEAF)
          if (x % position(k) == ARGUMENT_COORDINATE .and. x % field(k) == along) then
             formed(k) = to
          else if (x % position(k) == ARGUMENT_STATE .and. x % order(k) > 0 .and. x % along(k) == along) then
             formed(k) = constant(0.0_dp)
          else if (x % position(k) == ARGUMENT_STATE .and. x % along(k) == ALONG_SEVERAL &
               &   .and. along > FIRST_COORDINATE .and. along - FIRST_COORDINATE <= size(x % cross, 1)) then
             if (x % cross(along - FIRST_COORDINATE, k) > 0) then
                formed(k) = constant(0.0_dp)
             else
                formed(k) = subtree(x, k)
             end if
          else
             formed(k) = subtree(x, k)
          end if
       case (VERTEX_CONSTANT)
          formed(k) = constant(x % coefficient(k))
       case (VERTEX_SUM, VERTEX_DIFFERENCE, VERTEX_PRODUCT, VERTEX_QUOTIENT)
          formed(k) = joined(formed(x % first(k)), formed(x % second(k)), x % kind(k))
       case (VERTEX_DERIVATIVE)
          formed(k) = derivative(formed(x % first(k)), x % along(k), x % order(k))
       case default
          formed(k) = applied(formed(x % first(k)), x % kind(k), x % order(k), x % coefficient(k))
       end select
    end do
    traced = formed(x % root())

  end function restricted

  !===================================================================!
  ! Returns the expression with its unknowns numbered again, the field
  ! of each state leaf the entry of fields at its own number: the same
  ! expression read on another manifold that numbers the same unknowns
  ! otherwise. Invalid input: a field numbered zero by fields, or one
  ! beyond them.
  !
  !      c1_t + q    fields = [3, 1]    on the manifold of (q, ..., c1)
  !===================================================================!

  function renumbered(this, fields) result(read)

    class(expression), intent(in) :: this
    integer          , intent(in) :: fields(:)
    type(expression)              :: read

    integer :: k

    read = this
    do k = 1, size(read % kind)
       if (read % kind(k) /= VERTEX_LEAF .or. read % position(k) /= ARGUMENT_STATE) cycle
       if (read % field(k) < 1 .or. read % field(k) > size(fields)) then
          error stop 'operation_expression: an unknown numbered again is numbered by the map'
       end if
       if (fields(read % field(k)) < 1) then
          error stop 'operation_expression: an unknown numbered again has a number on the other manifold'
       end if
       read % field(k) = fields(read % field(k))
    end do
    call read % derive_domain()

  end function renumbered

  !===================================================================!
  ! Returns whether the expression reads a coordinate after the one
  ! given, its value or a derivative along it: a field of time alone
  ! reads none after the first. Where a field is given, whether it
  ! reads a derivative of that unknown along such a coordinate alone:
  ! the place of an Euler-Bernoulli beam reads w_x, a Timoshenko beam's
  ! w and phi alone.
  !===================================================================!

  pure logical function reads_beyond(this, coordinate, field) result(reads)

    class(expression), intent(in)           :: this
    integer          , intent(in)           :: coordinate
    integer          , intent(in), optional :: field

    integer :: k

    reads = .false.
    do k = 1, size(this % kind)
       if (this % kind(k) /= VERTEX_LEAF .and. this % kind(k) /= VERTEX_DERIVATIVE) cycle
       if (present(field)) then
          if (this % kind(k) /= VERTEX_LEAF) cycle
          if (this % position(k) /= ARGUMENT_STATE .or. this % field(k) /= field) cycle
       end if
       if (this % kind(k) == VERTEX_DERIVATIVE) then
          reads = reads .or. this % along(k) > coordinate
          cycle
       end if
       select case (this % position(k))
       case (ARGUMENT_COORDINATE)
          reads = reads .or. this % field(k) > coordinate
       case (ARGUMENT_STATE, ARGUMENT_MULTIPLIER)
          if (this % along(k) == ALONG_SEVERAL) then
             reads = reads .or. any(this % cross(max(1, coordinate - FIRST_COORDINATE + 1):, k) > 0)
          else
             reads = reads .or. (this % along(k) > coordinate .and. this % order(k) > 0)
          end if
       end select
    end do

  end function reads_beyond

  !===================================================================!
  ! Returns the degree of the expression as a polynomial in the
  ! coordinate along, minus one where it is none: a leaf of that
  ! coordinate of degree one, every other leaf and every constant of
  ! degree zero, the unknowns being functions of the other coordinates;
  ! a sum the larger of its operands' degrees, a product their sum, an
  ! integer power n times its base's; a quotient, a real power and a
  ! function of the degree of what they read where that is zero, and no
  ! polynomial otherwise. A unit step of an argument of degree one is
  ! of degree zero between its jumps, which steps returns: a polynomial
  ! on each piece between them. A derivative operator along another
  ! coordinate leaves the degree; one along this coordinate is first
  ! replaced by what it denotes, as in trace.
  !
  !      y**2 w_xx + sin(t) y      degree 2
  !      sin(y)                    no polynomial: -1
  !===================================================================!

  function polynomial_degree(this, along) result(degree)

    class(expression), intent(in) :: this
    integer          , intent(in) :: along
    integer                       :: degree

    type(expression)     :: x
    integer, allocatable :: of(:)
    integer              :: k, a, b

    ! the operators along the coordinate replaced by what they denote
    x = this
    if (any(this % kind == VERTEX_DERIVATIVE .and. this % along == along)) x = jet_form(this)

    ! each vertex's degree from those of the vertices it reads
    allocate(of(size(x % kind)))
    do k = 1, size(x % kind)
       a = 0
       b = 0
       if (x % first(k) > 0) a = of(x % first(k))
       if (x % second(k) > 0) b = of(x % second(k))
       select case (x % kind(k))
       case (VERTEX_LEAF)
          of(k) = merge(1, 0, x % position(k) == ARGUMENT_COORDINATE .and. x % field(k) == along)
       case (VERTEX_CONSTANT)
          of(k) = 0
       case (VERTEX_SUM, VERTEX_DIFFERENCE)
          of(k) = merge(-1, max(a, b), a < 0 .or. b < 0)
       case (VERTEX_PRODUCT)
          of(k) = merge(-1, a + b, a < 0 .or. b < 0)
       case (VERTEX_QUOTIENT)
          of(k) = merge(a, -1, b == 0)
       case (VERTEX_INTEGER_POWER)
          of(k) = merge(-1, a * nint(x % coefficient(k)), a < 0 .or. x % coefficient(k) < 0.0_dp)
       case (VERTEX_DERIVATIVE)
          of(k) = a
       case (VERTEX_FUNCTION)
          of(k) = merge(0, -1, a == 0 .or. (a == 1 .and. x % order(k) == UNIT_STEP))
       case default
          of(k) = merge(0, -1, a == 0)
       end select
    end do
    degree = of(x % root())

  end function polynomial_degree

  !===================================================================!
  ! Returns the values of the coordinate along at which the expression
  ! jumps: the zero of the argument of every unit step whose argument
  ! is of degree one in that coordinate, where the expression is a
  ! polynomial on each piece between them. Invalid input: a step whose
  ! jump along the coordinate moves with another coordinate or the
  ! state.
  !
  !      (1 - H(x - 1/2)) x + H(x - 1/2) (1 - x)      [1/2]
  !===================================================================!

  function steps(this, along) result(at)

    class(expression), intent(in) :: this
    integer          , intent(in) :: along
    real(dp), allocatable         :: at(:)

    type(expression)      :: x, argument, level
    real(dp), allocatable :: origin(:)
    real(dp)              :: offset, slope
    integer               :: k, j

    x = this
    if (any(this % kind == VERTEX_DERIVATIVE .and. this % along == along)) x = jet_form(this)

    ! the argument of each step of degree one, a + b s, zero at -a / b
    allocate(at(0))
    do k = 1, size(x % kind)
       if (x % kind(k) /= VERTEX_FUNCTION .or. x % order(k) /= UNIT_STEP) cycle
       argument = subtree(x, x % first(k))
       if (argument % polynomial_degree(along) /= 1) cycle
       if (argument % reads_state()) then
          error stop 'operation_expression: a step jumps at a value of the coordinate, not with the state'
       end if
       origin = [(0.0_dp, j = 1, max(3, argument % num_position_coordinates()))]
       level  = argument % trace(along, 0.0_dp)
       offset = level % value_at(origin)
       if (abs(level % value_at(origin + 1.0_dp) - offset) > 0.0_dp) then
          error stop 'operation_expression: a step jumps at a value of the coordinate, not with another coordinate'
       end if
       level = argument % trace(along, 1.0_dp)
       slope = level % value_at(origin) - offset
       at    = [at, -offset / slope]
    end do

  end function steps

  !===================================================================!
  ! Returns the total derivative along a coordinate c by the chain
  ! rule over every leaf
  !
  !      leaf                            its derivative along c
  !      u, order 0                      u_c
  !      order o along c                 order o + 1 along c
  !      order o along the first,        order 1 along c, mixed o
  !        c later
  !      order o along c' later,         order o along c', mixed
  !        c the first                   one more
  !      along c' later, c later         along c' and c, its orders
  !        and another                   along them as cross
  !      along several, c                one order more along c
  !      the coordinate c                one
  !      any other leaf                  zero
  !
  ! Given the rates of the fields, each field's leaf moves by its rate
  ! (differentiated): rate_field(f) the field read as the rate of
  ! field f, of rate_order(f) more orders along the coordinate, a
  ! field given zero not moving; rate_field and rate_order of an entry
  ! for each field the expression reads.
  !===================================================================!

  function total_derivative(x, along, rate_field, rate_order) result(this)

    type(expression), intent(in)           :: x
    integer         , intent(in)           :: along
    integer         , intent(in), optional :: rate_field(:), rate_order(:)
    type(expression)                       :: this

    this = differentiated(x, 3, 0, [0], along, rate_field, rate_order)

  end function total_derivative

  !===================================================================!
  ! Returns whether the subtree at each vertex reads a leaf that the
  ! mode of differentiated differentiates to other than zero
  !===================================================================!

  pure function leaves_read(x, mode, field, target, along, rate_field) result(reads)

    type(expression), intent(in)           :: x
    integer         , intent(in)           :: mode, field, target(:), along
    integer         , intent(in), optional :: rate_field(:)
    logical                                :: reads(x % num_vertices())

    integer :: i

    do i = 1, x % num_vertices()
       select case (x % kind(i))
       case (VERTEX_LEAF)
          select case (mode)
          case (1)
             reads(i) = x % position(i) == ARGUMENT_STATE .and. x % field(i) == field
             if (reads(i)) reads(i) = same_orders(x % leaf_index(i, 1), target)
          case (2)
             reads(i) = x % position(i) == ARGUMENT_DESIGN .and. x % field(i) == field
          case (4)
             reads(i) = x % position(i) == ARGUMENT_COORDINATE .and. x % field(i) == along
          case default
             reads(i) = x % position(i) == ARGUMENT_STATE .or. &
                  & (x % position(i) == ARGUMENT_COORDINATE .and. x % field(i) == along)
             if (present(rate_field) .and. x % position(i) == ARGUMENT_STATE) reads(i) = rate_field(x % field(i)) > 0
          end select
       case (VERTEX_CONSTANT)
          reads(i) = .false.
       case default
          reads(i) = reads(x % first(i))
          if (x % second(i) > 0) reads(i) = reads(i) .or. reads(x % second(i))
       end select
    end do

  end function leaves_read

  !===================================================================!
  ! Returns the Euler-Lagrange derivative in the field: the sum over
  ! the orders o of (-1)^o times the o-th total derivative along the
  ! coordinate of the partial in the component of order o; the
  ! interior equation of the stationarity of the integral of x, the
  ! boundary terms of the integration by parts aside
  !
  !      E_u(x) = dx/du - D (dx/du_(1)) + D^2 (dx/du_(2)) - ...
  !===================================================================!

  function stationarity(x, field, along) result(this)

    type(expression), intent(in)           :: x
    integer         , intent(in)           :: field
    integer         , intent(in), optional :: along
    type(expression)                       :: this

    type(expression) :: term
    integer          :: c, o, k, top

    c = FIRST_COORDINATE
    if (present(along)) c = along
    if (field < 1 .or. field > x % fields) then
       error stop 'operation_expression: the stationarity is in a field the expression reads'
    end if
    if (any(x % mixed_order > 0) .or. any(x % kind == VERTEX_LEAF .and. x % along == ALONG_SEVERAL)) then
       error stop 'operation_expression: the stationarity of an expression reading a mixed component &
            &is not formed; the partials in the mixed components are not taken'
    end if
    top = max(0, x % highest_degree_along(c, field))
    this = constant(0.0_dp)
    do o = 0, top
       term = partial_derivative(x, field, o, c)
       do k = 1, o
          term = total_derivative(term, c)
       end do
       if (mod(o, 2) == 0) then
          this = this % simplify_sum(term)
       else
          this = this % simplify_difference(term)
       end if
    end do

  end function stationarity

  !===================================================================!
  ! Returns the boundary terms of the stationarity of the integral of
  ! x in the field along a coordinate: the first variation, integrated
  ! by parts, leaves at the far end of the coordinate the sum over k of
  ! terms(k + 1) times the variation of the k-th derivative of the
  ! field, terms(k + 1) the sum over o > k of (-1)^(o - k - 1) times
  ! the (o - k - 1)-th total derivative of the partial in the component
  ! of order o. At the near end the same terms enter with the opposite
  ! sign. Where no datum fixes the field's k-th derivative,
  ! terms(k + 1) = 0 is the natural condition there.
  !
  !      top 2   terms(1) = dx/du_(1) - D (dx/du_(2))   of delta u
  !              terms(2) = dx/du_(2)                   of delta u_(1)
  !===================================================================!

  function boundary_terms(x, field, along) result(terms)

    type(expression), intent(in)           :: x
    integer         , intent(in)           :: field
    integer         , intent(in), optional :: along
    type(expression), allocatable          :: terms(:)

    type(expression) :: term
    integer          :: c, o, k, i, top

    c = FIRST_COORDINATE
    if (present(along)) c = along
    if (field < 1 .or. field > x % fields) then
       error stop 'operation_expression: the boundary terms are in a field the expression reads'
    end if
    if (any(x % mixed_order > 0) .or. any(x % kind == VERTEX_LEAF .and. x % along == ALONG_SEVERAL)) then
       error stop 'operation_expression: the boundary terms of an expression reading a mixed component &
            &are not formed; the partials in the mixed components are not taken'
    end if
    top = max(0, x % highest_degree_along(c, field))
    allocate(terms(top))
    do k = 0, top - 1
       terms(k + 1) = constant(0.0_dp)
       do o = k + 1, top
          term = partial_derivative(x, field, o, c)
          do i = 1, o - k - 1
             term = total_derivative(term, c)
          end do
          if (mod(o - k - 1, 2) == 0) then
             terms(k + 1) = terms(k + 1) % simplify_sum(term)
          else
             terms(k + 1) = terms(k + 1) % simplify_difference(term)
          end if
       end do
    end do

  end function boundary_terms

  !===================================================================!
  ! Returns the flux form of a law tested against its multiplier. The
  ! law is a sum of terms, each times a constant; a term is the
  ! derivative of a multi-index along the coordinates of space of a
  ! flux, any expression but a bare leaf, or any other expression.
  ! Integrated by parts, the pairing of the multiplier with the
  ! derivative of a multi-index alpha of a flux is (-1)^|alpha| times
  ! the pairing of the multiplier's derivative of alpha with the flux,
  ! the derivatives commuting. The terms are grouped by the derivative
  ! of the multiplier that tests them, index(:, g) its order along each
  ! coordinate, the first coordinate's first, zero the multiplier
  ! itself; flux(g) is the jet form of the sum of the group's terms with
  ! their signs. The terms of the integration by parts on the faces are
  ! left to the conditions there. space is the first coordinate of
  ! space. A derivative of the unknown itself, of the order o along
  ! space, is split between the two: the multiplier takes the lower
  ! half, floor(o / 2), along the first axes it can, and the unknown
  ! keeps the rest, so that a law of the order 2k reads the
  ! derivatives to the order k of each, u_xx as D_x (u_x), u_xy as
  ! D_x (u_y), u_xxxx as D_xx (u_xx); a first derivative stays on the
  ! unknown.
  !
  !      law     q_tt - D_x (k q_x) + 2 D_x D_y m - q_yy
  !
  !      g   tested by       flux(g)
  !      1   lambda          q_tt
  !      2   D_x lambda      k q_x       (-1)^1 times the term's -1
  !      3   D_xy lambda     2 m         (-1)^2 times the term's 2
  !      4   D_y lambda      q_y         (-1)^1 times the term's -1
  !
  !      lambda law = lambda q_tt + D_x lambda (k q_x) + D_xy lambda (2 m)
  !                   + D_y lambda q_y, less the terms on the faces
  !===================================================================!

  subroutine flux_form(x, space, index, flux)

    type(expression), intent(in)               :: x
    integer         , intent(in)               :: space
    integer         , allocatable, intent(out) :: index(:,:)
    type(expression), allocatable, intent(out) :: flux(:)

    integer , allocatable :: term(:), peeled(:,:)
    real(dp), allocatable :: factor(:)
    ! the derivatives of the unknown the multiplier shares, each the
    ! unknown's part, named by the negative of its place among them
    type(expression), allocatable :: unknown_part(:)
    type(expression)      :: group, term_factor
    integer               :: k, g, n

    ! the coordinates a derivative or a leaf names
    n = max(x % num_coordinates(), maxval(x % along, mask=x % kind == VERTEX_DERIVATIVE, dim=1))
    allocate(term(0), peeled(n, 0), factor(0), unknown_part(0))
    call collect(x % root(), 1.0_dp)

    ! the groups in the order their first term appears, the
    ! multiplier itself first
    allocate(index(n, 0))
    if (any(sum(peeled, dim=1) == 0)) index = reshape([(0, k = 1, n)], [n, 1])
    do k = 1, size(term)
       if (sum(peeled(:, k)) == 0) cycle
       if (any([(all(index(:, g) == peeled(:, k)), g = 1, size(index, 2))])) cycle
       index = reshape([index, peeled(:, k)], [n, size(index, 2) + 1])
    end do
    allocate(flux(size(index, 2)))
    do g = 1, size(index, 2)
       group = constant(0.0_dp)
       do k = 1, size(term)
          if (any(peeled(:, k) /= index(:, g))) cycle
          if (term(k) < 0) then
             term_factor = constant(factor(k))
             group = group % simplify_sum(term_factor % simplify_product(unknown_part(-term(k))))
          else
             term_factor = constant(factor(k))
             group = group % simplify_sum(term_factor % simplify_product(subtree(x, term(k), resolved=.true.)))
          end if
       end do
       flux(g) = group
    end do

  contains

    !-----------------------------------------------------------------!
    ! Collects the terms of the subtree at i, each times c: through
    ! sums, differences and products by a constant, and then each
    ! term's derivatives along the coordinates of space peeled off its
    ! flux
    !-----------------------------------------------------------------!

    recursive subroutine collect(i, c)

      integer , intent(in) :: i
      real(dp), intent(in) :: c

      integer :: j, o, leaf
      integer :: alpha(n)

      select case (x % kind(i))
      case (VERTEX_SUM)
         call collect(x % first(i), c)
         call collect(x % second(i), c)
         return
      case (VERTEX_DIFFERENCE)
         call collect(x % first(i), c)
         call collect(x % second(i), -c)
         return
      case (VERTEX_PRODUCT)
         if (x % kind(x % first(i)) == VERTEX_CONSTANT) then
            call collect(x % second(i), c * x % coefficient(x % first(i)))
            return
         end if
         if (x % kind(x % second(i)) == VERTEX_CONSTANT) then
            call collect(x % first(i), c * x % coefficient(x % second(i)))
            return
         end if
      end select
      ! the derivatives along the coordinates of space, peeled
      j = i
      alpha = 0
      do while (x % kind(j) == VERTEX_DERIVATIVE)
         if (x % along(j) < space) exit
         alpha(x % along(j)) = alpha(x % along(j)) + x % order(j)
         j = x % first(j)
      end do
      o = sum(alpha)
      ! below the derivatives along space, those along the first
      ! coordinate before it, down to the leaf they differentiate
      leaf = j
      do while (x % kind(leaf) == VERTEX_DERIVATIVE)
         leaf = x % first(leaf)
      end do
      if (x % kind(leaf) == VERTEX_LEAF .and. x % position(leaf) == ARGUMENT_STATE) then
         call share(i, j, leaf, alpha, c)
      else if (o > 0) then
         term   = [term, j]
         peeled = reshape([peeled, alpha], [n, size(term)])
         factor = [factor, c * real((-1)**o, dp)]
      else
         term   = [term, i]
         peeled = reshape([peeled, spread(0, 1, n)], [n, size(term)])
         factor = [factor, c]
      end if

    end subroutine collect

    !-----------------------------------------------------------------!
    ! Collects the term at i, the derivative alpha along space of the
    ! vertex j, itself the state leaf at leaf or its derivative along
    ! the coordinates before space, times c. Its orders along space,
    ! the leaf's own with alpha, are split: the lower half beta peeled
    ! onto the multiplier, half of each axis's order and then one more
    ! along the first axes of an odd order, and the rest the unknown's
    ! part, with its orders before space; a term of the order one or
    ! none along space is the term as it is written.
    !
    !      u_xx    beta (1, 0)   D_x lambda tests -u_x
    !      u_xy    beta (1, 0)   D_x lambda tests -u_y
    !      u_txx   beta (1, 0)   D_x lambda tests -u_tx
    !-----------------------------------------------------------------!

    subroutine share(i, j, leaf, alpha, c)

      integer , intent(in) :: i, j, leaf, alpha(:)
      real(dp), intent(in) :: c

      integer, allocatable :: total(:), beta(:)
      integer              :: a, v, half

      total = x % leaf_index(leaf, n)
      v = j
      do while (v /= leaf)
         total(x % along(v)) = total(x % along(v)) + x % order(v)
         v = x % first(v)
      end do
      total(space:n) = total(space:n) + alpha(space:n)
      half = sum(total(space:n)) / 2
      if (half == 0) then
         term   = [term, i]
         peeled = reshape([peeled, spread(0, 1, n)], [n, size(term)])
         factor = [factor, c]
         return
      end if
      allocate(beta(n), source=0)
      beta(space:n) = total(space:n) / 2
      do a = space, n
         if (sum(beta) == half) exit
         if (mod(total(a), 2) == 1) beta(a) = beta(a) + 1
      end do
      unknown_part = [unknown_part, leaf_of(x % field(leaf), total(1:n) - beta)]
      term   = [term, -size(unknown_part)]
      peeled = reshape([peeled, beta], [n, size(term)])
      factor = [factor, c * real((-1)**half, dp)]

    end subroutine share

  end subroutine flux_form

  !===================================================================!
  ! Returns the coefficients a node stores of every state field of x,
  ! as an expression that reads each once. With time the first
  ! coordinate: the orders along it that x stores, and along each
  ! coordinate of space from space to last the orders one to order,
  ! each with every order along time, the coefficient's own jet in
  ! time. Without time: the orders zero to order along the first
  ! coordinate and one to order along the others. Then the derivatives
  ! along several coordinates of space, each order one to order, the
  ! vertex jets of the order, the twist u_xy at order one in the plane;
  ! where total is given, those of a total order to total alone, u_xy
  ! among Bell's 2-jets. Its layout is the tuple of a node.
  !
  !      time and x, order 2, u of degree 1 in t
  !      reads   u, u_t, u_x, u_tx, u_xx, u_txx
  !      tuple   [ u  u_t | u_x  u_xx | u_tx  u_txx ]
  !===================================================================!

  function coefficient_form(x, space, last, order, total) result(this)

    type(expression), intent(in)           :: x
    integer         , intent(in)           :: space, last, order
    integer         , intent(in), optional :: total
    type(expression)                       :: this

    integer, allocatable :: gamma(:), index(:)
    integer              :: f, a, c, k, top

    this = constant(0.0_dp)
    do f = 1, x % fields
       top = 0
       if (space > FIRST_COORDINATE) top = x % field_degree(f)
       do a = 0, top
          this = this + vertex(VERTEX_LEAF, ARGUMENT_STATE, a, 0.0_dp, along=FIRST_COORDINATE, field=f)
       end do
       if (space == FIRST_COORDINATE) then
          do k = 1, order
             this = this + vertex(VERTEX_LEAF, ARGUMENT_STATE, k, 0.0_dp, along=FIRST_COORDINATE, field=f)
          end do
       end if
       do c = max(space, FIRST_COORDINATE + 1), last
          do k = 1, order
             do a = 0, top
                this = this + vertex(VERTEX_LEAF, ARGUMENT_STATE, k, 0.0_dp, along=c, field=f, mixed_order=a)
             end do
          end do
       end do
       ! along several coordinates of space: gamma over space .. last,
       ! each order at most order, two of them at least
       if (order < 1 .or. last - space < 1) cycle
       allocate(gamma(last - space + 1), source=0)
       do
          k = size(gamma)
          do while (k >= 1)
             if (gamma(k) < order) exit
             gamma(k) = 0
             k = k - 1
          end do
          if (k < 1) exit
          gamma(k) = gamma(k) + 1
          if (count(gamma > 0) < 2) cycle
          if (present(total)) then
             if (total > 0 .and. sum(gamma) > total) cycle
          end if
          do a = 0, top
             allocate(index(last), source=0)
             index(space:last) = gamma
             if (space > FIRST_COORDINATE) index(FIRST_COORDINATE) = a
             this = this + leaf_of(f, index)
             deallocate(index)
          end do
       end do
       deallocate(gamma)
    end do

  end function coefficient_form

  !===================================================================!
  ! Returns a unary vertex of kind reading the root of a, with its
  ! order and coefficient: a power, a function or a derivative
  !===================================================================!

  function applied(a, kind, order, coefficient) result(this)

    type(expression), intent(in) :: a
    integer         , intent(in) :: kind, order
    real(dp)        , intent(in) :: coefficient
    type(expression)             :: this

    integer :: na

    na = a % root()

    this % kind        = [a % kind,        kind]
    this % first       = [a % first,       na]
    this % second      = [a % second,      0]
    this % position    = [a % position,    0]
    this % field       = [a % field,       0]
    this % order       = [a % order,       order]
    this % along       = [a % along,       FIRST_COORDINATE]
    this % mixed_order = [a % mixed_order, 0]
    this % coefficient = [a % coefficient, coefficient]
    this % cross       = stacked(a % cross, reshape([integer ::], [0, 0]), 1)

    if (a % domain_declared) call this % derive_domain()

  end function applied

  !===================================================================!
  ! Returns the reads of a vertex table moved by an offset, a read of
  ! none left zero
  !===================================================================!

  pure function shifted(reads, by) result(moved)

    integer, intent(in) :: reads(:), by
    integer             :: moved(size(reads))

    where (reads > 0)
       moved = reads + by
    elsewhere
       moved = 0
    end where

  end function shifted

  !===================================================================!
  ! Sets the domain, read from the leaves: the fields are those any
  ! unknown names, one at least; a field's degree along the first
  ! coordinate is the highest order named for it, zero when only its
  ! value is named; along a later coordinate the degree is the highest
  ! order named there by any field, a leaf along several coordinates
  ! naming its order along each; the multipliers are those any
  ! multiplier leaf names. The argument contracts follow, with the
  ! highest exact degree, one less for a stationarity.
  !===================================================================!

  subroutine derive_domain(this, label)

    class(expression), intent(inout)        :: this
    character(len=*) , intent(in), optional :: label

    integer              :: i, f, c, r, coordinates
    integer, allocatable :: along_degree(:)

    this % fields      = 1
    this % multipliers = 0
    this % designs     = 1
    this % position_coordinates = 0
    coordinates        = FIRST_COORDINATE
    do i = 1, this % num_vertices()
       if (this % kind(i) /= VERTEX_LEAF) cycle
       select case (this % position(i))
       case (ARGUMENT_STATE)
          this % fields = max(this % fields, this % field(i))
          coordinates   = max(coordinates, this % along(i), &
               & FIRST_COORDINATE + findloc(this % cross(:, i) > 0, .true., dim=1, back=.true.))
       case (ARGUMENT_MULTIPLIER)
          this % multipliers = max(this % multipliers, this % field(i))
       case (ARGUMENT_DESIGN)
          this % designs = max(this % designs, this % field(i))
       case (ARGUMENT_COORDINATE)
          this % position_coordinates = max(this % position_coordinates, this % field(i))
       end select
    end do

    ! in one pass over the leaves: the highest mixed order of each
    ! field, its highest order along the first coordinate, and the
    ! highest order along each later coordinate
    this % mixed_degree_of_field = [(0, f = 1, this % fields)]
    this % field_degree = [(-1, f = 1, this % fields)]
    this % cross_degree = 0
    allocate(along_degree(coordinates), source=-1)
    do i = 1, this % num_vertices()
       if (this % kind(i) /= VERTEX_LEAF .or. this % position(i) /= ARGUMENT_STATE) cycle
       f = this % field(i)
       this % mixed_degree_of_field(f) = max(this % mixed_degree_of_field(f), this % mixed_order(i))
       if (this % along(i) == FIRST_COORDINATE) this % field_degree(f) = max(this % field_degree(f), this % order(i))
       if (this % along(i) >= 1) along_degree(this % along(i)) = max(along_degree(this % along(i)), this % order(i))
       ! a leaf along several coordinates: its order along each, and
       ! its total order
       if (this % along(i) == ALONG_SEVERAL) then
          do r = 1, size(this % cross, 1)
             c = FIRST_COORDINATE + r
             if (this % cross(r, i) > 0) along_degree(c) = max(along_degree(c), this % cross(r, i))
          end do
          this % cross_degree = max(this % cross_degree, this % order(i))
       end if
    end do
    ! the orders along the first coordinate a mixed component is read
    ! from are stored too
    this % field_degree = [(max(0, this % field_degree(f), this % mixed_degree_of_field(f)), f = 1, this % fields)]
    this % degrees      = [this % field_degree(1), (max(0, along_degree(c)), c = FIRST_COORDINATE + 1, coordinates)]

    call this % declare_domain(label)

  end subroutine derive_domain

  !===================================================================!
  ! Sets the layout of the tuple and the argument contracts of the
  ! domain: the state, the design, and for a rule that reads a
  ! coordinate the positions of the points as a third argument, one
  ! value per coordinate read per point
  !===================================================================!

  subroutine declare_domain(this, label)

    class(expression), intent(inout)        :: this
    character(len=*) , intent(in), optional :: label

    type(contract), allocatable :: contracts(:)
    integer, allocatable        :: offset(:)
    integer                     :: f, i

    if (allocated(this % prepared)) deallocate(this % prepared)
    this % domain_declared = .true.
    this % cross_set = cross_indices_of(this % degrees, this % cross_degree)
    allocate(offset(this % fields + 1))
    offset(1) = 0
    do f = 1, this % fields
       offset(f + 1) = offset(f) + this % components_per_field(f)
    end do
    this % field_offset = offset
    this % leaf_component = [(-1, i = 1, this % num_vertices())]
    do i = 1, this % num_vertices()
       if (this % kind(i) /= VERTEX_LEAF) cycle
       if (this % position(i) /= ARGUMENT_STATE .and. this % position(i) /= ARGUMENT_MULTIPLIER) cycle
       if (this % position(i) == ARGUMENT_STATE .and. this % along(i) == ALONG_SEVERAL) then
          this % leaf_component(i) = this % field_offset(this % field(i)) &
               & + this % cross_at(this % field(i), this % cross(:, i), this % mixed_order(i))
          cycle
       end if
       this % leaf_component(i) = this % stored_at(this % position(i), this % field(i), this % along(i), &
            & this % order(i), this % mixed_order(i))
    end do

    ! the highest order each field is read at, from this expression's
    ! own leaves: a component along a later coordinate at the order
    ! along the first it is mixed with
    this % order_read = [(-1, f = 1, this % fields)]
    do i = 1, this % num_vertices()
       if (this % kind(i) /= VERTEX_LEAF .or. this % position(i) /= ARGUMENT_STATE) cycle
       f = this % field(i)
       if (this % along(i) == FIRST_COORDINATE) then
          this % order_read(f) = max(this % order_read(f), this % order(i))
       else
          this % order_read(f) = max(this % order_read(f), this % mixed_order(i))
       end if
    end do

    contracts =[contract(FIELD_REAL, this % num_components()), contract(FIELD_REAL, this % designs)]
    if (this % position_coordinates > 0) contracts = [contracts, contract(FIELD_REAL, this % position_coordinates)]
    call this % declare_arguments(size(contracts), contracts, label=label, &
         & max_degree=max_subset_width() - merge(1, 0, this % varied > 0))

  end subroutine declare_domain

  !===================================================================!
  ! Returns the expression on the domain of another that contains its
  ! own: x read from the tuple, the designs and the positions of y, so
  ! that two rules evaluated on one block index one tuple. Invalid
  ! input: a domain that does not contain the expression's.
  !===================================================================!

  function on_domain(x, y) result(this)

    type(expression), intent(in) :: x, y
    type(expression)             :: this

    integer :: f, c

    if (x % fields > y % fields .or. x % multipliers > y % multipliers .or. x % designs > y % designs &
         & .or. x % position_coordinates > y % position_coordinates .or. size(x % degrees) > size(y % degrees) &
         & .or. x % cross_degree > y % cross_degree) then
       error stop 'operation_expression: the domain does not contain the expression''s own'
    end if
    do f = 1, x % fields
       if (x % field_degree(f) > y % field_degree(f) .or. x % mixed_degree_of_field(f) > y % mixed_degree_of_field(f)) &
            & error stop 'operation_expression: the domain does not contain the expression''s own'
    end do
    do c = 1, size(x % degrees)
       if (x % degrees(c) > y % degrees(c)) error stop 'operation_expression: the domain does not contain the &
            &expression''s own'
    end do
    this = x
    this % fields                = y % fields
    this % multipliers           = y % multipliers
    this % designs               = y % designs
    this % position_coordinates  = y % position_coordinates
    this % field_degree          = y % field_degree
    this % mixed_degree_of_field = y % mixed_degree_of_field
    this % degrees               = y % degrees
    this % cross_degree          = y % cross_degree
    call this % declare_domain()

  end function on_domain

  !===================================================================!
  ! Returns the multi-indices along the coordinates after the first
  ! that a tuple stores along several of them, one column each: each
  ! of at least two coordinates, of total order at most top, its order
  ! along each coordinate at most that coordinate's degree, degrees(1)
  ! the first coordinate's; by total order, the last coordinate's
  ! order the fastest
  !
  !      x and y of degrees 2, top 3     (1,1)  (1,2)  (2,1)
  !===================================================================!

  pure function cross_indices_of(degrees, top) result(set)

    integer, intent(in)  :: degrees(:), top
    integer, allocatable :: set(:,:)

    integer, allocatable :: beta(:)
    integer              :: n, s, k

    n = size(degrees) - 1
    allocate(set(max(n, 0), 0))
    if (n < 2 .or. top < 2) return
    do s = 2, top
       allocate(beta(n), source=0)
       do
          if (sum(beta) == s .and. count(beta > 0) >= 2) set = reshape([set, beta], [n, size(set, 2) + 1])
          ! the next multi-index of the box, the last coordinate fastest
          k = n
          do while (k >= 1)
             if (beta(k) < degrees(k + 1)) exit
             beta(k) = 0
             k = k - 1
          end do
          if (k < 1) exit
          beta(k) = beta(k) + 1
       end do
       deallocate(beta)
    end do

  end function cross_indices_of

  !===================================================================!
  ! Returns a + b
  !===================================================================!

  function plus(a, b) result(this)

    type(expression), intent(in) :: a, b
    type(expression)             :: this

    this = joined(a, b, VERTEX_SUM)

  end function plus

  !===================================================================!
  ! Returns x + b
  !===================================================================!

  function real_plus(x, b) result(this)

    real(dp)        , intent(in) :: x
    type(expression), intent(in) :: b
    type(expression)             :: this

    this = joined(constant(x), b, VERTEX_SUM)

  end function real_plus

  !===================================================================!
  ! Returns a + x
  !===================================================================!

  function plus_real(a, x) result(this)

    type(expression), intent(in) :: a
    real(dp)        , intent(in) :: x
    type(expression)             :: this

    this = joined(a, constant(x), VERTEX_SUM)

  end function plus_real

  !===================================================================!
  ! Returns a - b
  !===================================================================!

  function minus(a, b) result(this)

    type(expression), intent(in) :: a, b
    type(expression)             :: this

    this = joined(a, b, VERTEX_DIFFERENCE)

  end function minus

  !===================================================================!
  ! Returns x - b
  !===================================================================!

  function real_minus(x, b) result(this)

    real(dp)        , intent(in) :: x
    type(expression), intent(in) :: b
    type(expression)             :: this

    this = joined(constant(x), b, VERTEX_DIFFERENCE)

  end function real_minus

  !===================================================================!
  ! Returns a - x
  !===================================================================!

  function minus_real(a, x) result(this)

    type(expression), intent(in) :: a
    real(dp)        , intent(in) :: x
    type(expression)             :: this

    this = joined(a, constant(x), VERTEX_DIFFERENCE)

  end function minus_real

  !===================================================================!
  ! Returns -a, as (-1) a
  !===================================================================!

  function negated(a) result(this)

    type(expression), intent(in) :: a
    type(expression)             :: this

    this = joined(constant(-1.0_dp), a, VERTEX_PRODUCT)

  end function negated

  !===================================================================!
  ! Returns a * b
  !===================================================================!

  function times(a, b) result(this)

    type(expression), intent(in) :: a, b
    type(expression)             :: this

    this = joined(a, b, VERTEX_PRODUCT)

  end function times

  !===================================================================!
  ! Returns x * b
  !===================================================================!

  function real_times(x, b) result(this)

    real(dp)        , intent(in) :: x
    type(expression), intent(in) :: b
    type(expression)             :: this

    this = joined(constant(x), b, VERTEX_PRODUCT)

  end function real_times

  !===================================================================!
  ! Returns a * x
  !===================================================================!

  function times_real(a, x) result(this)

    type(expression), intent(in) :: a
    real(dp)        , intent(in) :: x
    type(expression)             :: this

    this = joined(a, constant(x), VERTEX_PRODUCT)

  end function times_real

  !===================================================================!
  ! Returns a / b
  !===================================================================!

  function over(a, b) result(this)

    type(expression), intent(in) :: a, b
    type(expression)             :: this

    this = joined(a, b, VERTEX_QUOTIENT)

  end function over

  !===================================================================!
  ! Returns x / b
  !===================================================================!

  function real_over(x, b) result(this)

    real(dp)        , intent(in) :: x
    type(expression), intent(in) :: b
    type(expression)             :: this

    this = joined(constant(x), b, VERTEX_QUOTIENT)

  end function real_over

  !===================================================================!
  ! Returns a / x
  !===================================================================!

  function over_real(a, x) result(this)

    type(expression), intent(in) :: a
    real(dp)        , intent(in) :: x
    type(expression)             :: this

    this = joined(a, constant(x), VERTEX_QUOTIENT)

  end function over_real

  !===================================================================!
  ! Returns a ** n
  !===================================================================!

  function to_integer(a, n) result(this)

    type(expression), intent(in) :: a
    integer         , intent(in) :: n
    type(expression)             :: this

    this = applied(a, VERTEX_INTEGER_POWER, 0, real(n, dp))

  end function to_integer

  !===================================================================!
  ! Returns a ** p
  !===================================================================!

  function to_real(a, p) result(this)

    type(expression), intent(in) :: a
    real(dp)        , intent(in) :: p
    type(expression)             :: this

    this = applied(a, VERTEX_REAL_POWER, 0, p)

  end function to_real

  !===================================================================!
  ! Returns sin(a)
  !===================================================================!

  function sine_of(a) result(this)

    type(expression), intent(in) :: a
    type(expression)             :: this

    this = applied(a, VERTEX_FUNCTION, SINE, 0.0_dp)

  end function sine_of

  !===================================================================!
  ! Returns cos(a)
  !===================================================================!

  function cosine_of(a) result(this)

    type(expression), intent(in) :: a
    type(expression)             :: this

    this = applied(a, VERTEX_FUNCTION, COSINE, 0.0_dp)

  end function cosine_of

  !===================================================================!
  ! Returns exp(a)
  !===================================================================!

  function exponential_of(a) result(this)

    type(expression), intent(in) :: a
    type(expression)             :: this

    this = applied(a, VERTEX_FUNCTION, EXPONENTIAL, 0.0_dp)

  end function exponential_of

  !===================================================================!
  ! Returns log(a)
  !===================================================================!

  function logarithm_of(a) result(this)

    type(expression), intent(in) :: a
    type(expression)             :: this

    this = applied(a, VERTEX_FUNCTION, LOGARITHM, 0.0_dp)

  end function logarithm_of

  !===================================================================!
  ! Returns sqrt(a)
  !===================================================================!

  function root_of(a) result(this)

    type(expression), intent(in) :: a
    type(expression)             :: this

    this = applied(a, VERTEX_FUNCTION, SQUARE_ROOT, 0.0_dp)

  end function root_of

  !===================================================================!
  ! Returns max(c, a), the larger of the number c and a: c plus the
  ! positive part of a - c
  !===================================================================!

  function larger_of_number_and(c, a) result(this)

    real(dp)        , intent(in) :: c
    type(expression), intent(in) :: a
    type(expression)             :: this

    this = constant(c) + applied(a - constant(c), VERTEX_FUNCTION, POSITIVE_PART, 0.0_dp)

  end function larger_of_number_and

  !===================================================================!
  ! Returns the step H(a), of the coordinates and the design; a step
  ! of the state or of a multiplier stops the program. A step that
  ! reads the design is integrated over its manifold cut at the roots
  ! of its argument, where its derivative in the design, a measure at
  ! a point, is the coarea term of the integral (operation_field)
  !===================================================================!

  function step_of(a) result(this)

    type(expression), intent(in) :: a
    type(expression)             :: this

    integer :: i

    do i = 1, a % num_vertices()
       if (a % kind(i) /= VERTEX_LEAF) cycle
       if (a % position(i) == ARGUMENT_STATE .or. a % position(i) == ARGUMENT_MULTIPLIER) then
          error stop 'operation_expression: a step is a function of the coordinates and the design alone'
       end if
    end do
    this = applied(a, VERTEX_FUNCTION, UNIT_STEP, 0.0_dp)

  end function step_of

  !===================================================================!
  ! Returns the rule at one point over derivative terms: the loop over
  ! the vertices. The tuple evaluated stores the state and then the
  ! multipliers; a multiplier, read from no input, is zero, and the
  ! varied one has one more direction, the highest, whose partial is
  ! returned over the caller's directions. A state component past
  ! those given, or a function index outside those defined, stops the
  ! program.
  !===================================================================!

  pure function expression_at_instant(this, q, nu, position, time_jet) result(r)

    class(expression)     , intent(in)           :: this
    type(derivative_terms), intent(in)           :: q(0:)
    type(derivative_terms), intent(in)           :: nu(:)
    real(dp)              , intent(in), optional :: position(:)
    ! the time of the point over the directions, where it moves with
    ! the instants; absent, position(1) is a constant
    type(derivative_terms), intent(in), optional :: time_jet
    type(derivative_terms)                       :: r

    integer :: n
    type(cpu_backend) :: cpu
    type(execution_workspace) :: workspace

    if (size(q) /= this % num_components()) then
       error stop 'operation_expression: the point does not store one component per law component'
    end if
    if (size(nu) < this % designs) then
       error stop 'operation_expression: the point does not store one value per design the law reads'
    end if

    ! the tuple evaluated stores the state and then the multipliers;
    ! a multiplier, read from no input, is zero, and the varied one
    ! has one more direction, the highest, whose partial is returned
    ! over the caller's
    if (allocated(this % prepared)) then
       call cpu % terms(this % prepared,q,nu,workspace,r,position,time_jet)
       return
    end if
    n = nu(1) % num_directions()
    if (size(q) > 0) n = max(n, q(0) % num_directions())
    if (this % multipliers > 0 .and. this % varied > 0) n = n + 1
    r = this % evaluated_over(q, nu, n, position, time_jet)
    if (this % multipliers > 0 .and. this % varied > 0) r = partial(r, n)

  end function expression_at_instant

  !===================================================================!
  ! Returns the value at a position of an expression that reads no
  ! state and no multiplier: a function of the coordinates and of
  ! constants alone. Invalid input: an expression with a state or
  ! multiplier leaf, which has no value until the state is given.
  !===================================================================!

  pure real(dp) function value_at(this, position)

    class(expression), intent(in) :: this
    real(dp)         , intent(in) :: position(:)

    real(dp), allocatable :: q(:)
    type(execution_workspace) :: workspace

    if (this % reads_state()) then
       error stop 'operation_expression: value_at requires an expression of the coordinates alone, &
            &but the expression reads the state or a multiplier'
    end if
    allocate(q(0:this % num_components() - 1), source=0.0_dp)
    call this % value_into(q, [0.0_dp], value_at, workspace, position)

  end function value_at

  !===================================================================!
  ! Returns the values at every vertex, from the leaves to the root,
  ! for one state q, one design nu and, when a coordinate is read, one
  ! position: the evaluation of the graph in real arithmetic, with the
  ! derivative dv of every value in the varied multiplier (zero
  ! throughout when none is varied). The multipliers are zero, as in
  ! at_instant; the varied one has derivative one. The derivative
  ! arithmetic of evaluated_over reads the same leaves.
  !===================================================================!

  subroutine prepare_execution(this)
    class(expression), intent(inout) :: this
    type(execution_plan) :: plan
    if (allocated(this % prepared)) return
    if (.not. this % domain_declared) error stop 'operation_expression: an expression is evaluated before its &
         &domain is declared'
    ! Build before allocating the cache: the execution reader checks that
    ! cache, so it must not observe an allocated but unformed left side.
    plan = this % execution()
    allocate(this % prepared,source=plan)
  end subroutine

  function execution(this) result(plan)
    class(expression), intent(in) :: this
    type(execution_plan) :: plan
    if (allocated(this % prepared)) then
       plan = this % prepared
    else
       plan = execution_plan(this % kind,this % first,this % second,this % position,this % field,this % order, &
            this % coefficient,this % leaf_component,this % varied,this % designs,this % num_components())
    end if
  end function

  pure subroutine value_into(this, q, nu, value, workspace, position)
    class(expression), intent(in) :: this
    real(dp), intent(in) :: q(0:), nu(:)
    real(dp), intent(out) :: value
    type(execution_workspace), intent(inout) :: workspace
    real(dp), intent(in), optional :: position(:)
    type(cpu_backend) :: cpu
    ! nu, this module's established name for the design at the point, is
    ! the design z of operation_execution
    if (size(nu) < this % designs) error stop 'operation_expression: missing design values'
    if (allocated(this % prepared)) then
       call cpu % evaluate(this % prepared,q,nu,workspace,value,position)
    else
       call cpu_values(this % kind, this % first, this % second, this % position, this % field, this % order, &
         & this % coefficient, this % leaf_component, this % varied, this % root(),q,nu,workspace,value,position)
    end if
  end subroutine value_into

  !===================================================================!
  ! Returns the rule's value on the real values of the state and the
  ! design, by the forward pass of gradient_at alone
  !===================================================================!

  pure real(dp) function value_on(this, q, nu, position) result(value)

    class(expression), intent(in)           :: this
    real(dp)         , intent(in)           :: q(0:)
    real(dp)         , intent(in)           :: nu(:)
    real(dp)         , intent(in), optional :: position(:)

    type(execution_workspace) :: workspace

    call this % value_into(q, nu, value, workspace, position)

  end function value_on

  !===================================================================!
  ! Returns the rule's value and its gradient in the state by one
  ! reverse pass: for a rule that is the stationarity in multiplier j,
  ! the value is d(root)/d(lambda_j) and g(k) = d^2(root)/d(lambda_j)
  ! d(q(k)); for a rule without a varied multiplier, the value is the
  ! root and g(k) = d(root)/d(q(k)). The gradients in the design and in
  ! the coordinates of the position are formed by the same pass when
  ! requested.
  !
  !      forward   v(i), dv(i) = dv(i)/dlambda_j      leaves to root
  !      reverse   a(i)  = d(root)/dv(i)              root to leaves
  !                da(i) = da(i)/dlambda_j
  !      leaf q(k) g(k) += da(i) for a stationarity, a(i) otherwise
  !
  ! The forward pass has every value with its derivative in lambda_j;
  ! the adjoint of each vertex is formed the same way from the root
  ! down, so that the derivative part of the adjoint at a state leaf is
  ! the mixed partial. The vertices are in evaluation order with the
  ! root last, so the pass from the last vertex to the first visits
  ! every vertex after all that read it. One pass gives every partial
  ! the jacobian of a rule needs, where the derivative arithmetic gives
  ! one direction per pass.
  !===================================================================!

  pure subroutine gradient_at(this, q, nu, value, g, position, g_design, g_position, workspace)

    class(expression), intent(in)            :: this
    real(dp)         , intent(in)            :: q(0:)
    real(dp)         , intent(in)            :: nu(:)
    real(dp)         , intent(out)           :: value
    real(dp)         , intent(out)           :: g(0:)
    real(dp)         , intent(in), optional  :: position(:)
    real(dp)         , intent(out), optional :: g_design(:), g_position(:)

    type(execution_workspace), intent(inout), optional :: workspace
    type(execution_workspace) :: local
    type(cpu_backend) :: cpu
    if (size(nu) < this % designs) error stop 'operation_expression: missing design values'
    if (present(workspace)) then
       call evaluated(workspace,value,g,g_design,g_position)
    else
       call evaluated(local,value,g,g_design,g_position)
    end if
  contains
    pure subroutine evaluated(work,value,g,g_design,g_position)
      type(execution_workspace), intent(inout) :: work
      real(dp), intent(out) :: value, g(0:)
      real(dp), intent(out), optional :: g_design(:), g_position(:)
      if (allocated(this % prepared)) then
         call cpu % gradient(this % prepared,q,nu,work,value,g,position,g_design,g_position)
      else
         call cpu_gradient(this % kind, this % first, this % second, this % position, this % field, this % order, &
         & this % coefficient, this % leaf_component, this % varied, this % root(),q,nu,work,value,g,position,g_design,g_position)
      end if
    end subroutine
  end subroutine gradient_at

  !===================================================================!
  ! Returns the rule's partials in the state and the design and their
  ! derivatives along the direction (dq, dnu), by one forward sweep
  ! that forms the derivative along the direction and the reverse
  ! sweep (forward over reverse): every design coordinate's partial in
  ! one pass, where the derivative arithmetic gives one per pass. A
  ! rule that is the stationarity in a multiplier forms its derivative in
  ! that multiplier instead; for it defined is false and nothing is formed.
  !===================================================================!

  pure subroutine tangent_gradient_at(this, q, dq, nu, dnu, g, g_design, g_tangent, g_design_tangent, position, &
       & defined)

    class(expression), intent(in)           :: this
    real(dp)         , intent(in)           :: q(0:), dq(0:), nu(:), dnu(:)
    real(dp)         , intent(out)          :: g(0:), g_design(:), g_tangent(0:), g_design_tangent(:)
    real(dp)         , intent(in), optional :: position(:)
    logical          , intent(out)          :: defined

    type(execution_workspace) :: work

    defined = this % varied == 0
    if (.not. defined) return
    if (size(nu) < this % designs) error stop 'operation_expression: missing design values'
    if (allocated(this % prepared)) then
       call plan_tangent_gradient(this % prepared, q, dq, nu, dnu, work, g, g_design, g_tangent, g_design_tangent, &
            & position)
    else
       call cpu_tangent_gradient(this % kind, this % first, this % second, this % position, this % field, &
            & this % order, this % coefficient, this % leaf_component, this % root(), q, dq, nu, dnu, work, g, &
            & g_design, g_tangent, g_design_tangent, position)
    end if

  end subroutine tangent_gradient_at

  !===================================================================!
  ! Returns whether any leaf reads the state or a multiplier
  !===================================================================!

  pure logical function reads_state(this)

    class(expression), intent(in) :: this

    integer :: i

    reads_state = .false.
    do i = 1, this % num_vertices()
       if (this % kind(i) /= VERTEX_LEAF) cycle
       if (this % position(i) == ARGUMENT_STATE .or. this % position(i) == ARGUMENT_MULTIPLIER) then
          reads_state = .true.
          return
       end if
    end do

  end function reads_state

  !===================================================================!
  ! Returns whether the zero state lies in the expression's domain. A
  ! vertex reads the state when it is a state component or when either
  ! of its operands does. The expression has a value at the zero state
  ! unless such a vertex is
  !
  !      a divisor
  !      the base of a negative integer power
  !      the base of a real power of exponent below one
  !      the argument of a logarithm or a square root
  !
  ! each of which is singular, or has a singular derivative, at zero.
  ! The design is an input of its own and is not zeroed with the state.
  !===================================================================!

  pure logical function expression_defined_at_zero(this) result(defined)

    class(expression), intent(in) :: this

    logical, allocatable :: reads_state(:)
    integer              :: i

    allocate(reads_state(this % num_vertices()), source=.false.)
    defined = .true.

    do i = 1, this % num_vertices()
       select case (this % kind(i))
       case (VERTEX_LEAF)
          reads_state(i) = this % position(i) == ARGUMENT_STATE
       case (VERTEX_CONSTANT)
          reads_state(i) = .false.
       case (VERTEX_SUM, VERTEX_DIFFERENCE, VERTEX_PRODUCT)
          reads_state(i) = reads_state(this % first(i)) .or. reads_state(this % second(i))
       case (VERTEX_QUOTIENT)
          reads_state(i) = reads_state(this % first(i)) .or. reads_state(this % second(i))
          if (reads_state(this % second(i))) defined = .false.
       case (VERTEX_INTEGER_POWER)
          reads_state(i) = reads_state(this % first(i))
          if (reads_state(i) .and. nint(this % coefficient(i)) < 0) defined = .false.
       case (VERTEX_REAL_POWER)
          reads_state(i) = reads_state(this % first(i))
          if (reads_state(i) .and. this % coefficient(i) < 1.0_dp) defined = .false.
       case (VERTEX_FUNCTION)
          reads_state(i) = reads_state(this % first(i))
          if (reads_state(i) .and. (this % order(i) == LOGARITHM .or. this % order(i) == SQUARE_ROOT)) then
             defined = .false.
          end if
       case default
          defined = .false.
       end select
    end do

  end function expression_defined_at_zero

  !===================================================================!
  ! Returns the rule over n directions by the loop over the vertices,
  ! on the stored tuple: the coefficients of every vertex over the n
  ! directions in one array, each rule of util_derivative_terms
  ! applied to the coefficients of its operands. A state leaf reads its
  ! component of q and a design leaf its design, the directions either
  ! lacks zero; a multiplier is zero, the varied one with the
  ! derivative one along the direction n.
  !
  !      v(s, i)         the coefficient of vertex i on the subset s of
  !                      the directions, a set of bits
  !      v(0, i)         the value
  !      v(2**(k-1), i)  the partial along direction k alone
  !      v(2**n - 1, i)  the mixed partial along all n
  !===================================================================!

  pure function evaluated_over(this, q, nu, n, position, time_jet) result(r)

    class(expression)     , intent(in)           :: this
    type(derivative_terms), intent(in)           :: q(0:)
    type(derivative_terms), intent(in)           :: nu(:)
    integer               , intent(in)           :: n
    real(dp)              , intent(in), optional :: position(:)
    type(derivative_terms), intent(in), optional :: time_jet
    type(derivative_terms)                       :: r

    type(execution_workspace) :: workspace
    call cpu_terms(this % kind, this % first, this % second, this % position, this % field, this % order, &
         & this % coefficient, this % leaf_component, this % varied, this % root(),q,nu,n,workspace,r,position, &
         & time_jet=time_jet)
  end function evaluated_over

  !===================================================================!
  ! Returns the highest order this rule names along one coordinate,
  ! and minus one when it names none along it. One query serves every
  ! coordinate, so adding a coordinate requires no new procedure.
  !===================================================================!

  pure integer function highest_degree_along(this, coordinate, field)

    class(expression), intent(in)           :: this
    integer          , intent(in)           :: coordinate
    integer          , intent(in), optional :: field

    integer :: i

    highest_degree_along = -1
    do i = 1, this % num_vertices()
       if (this % kind(i) == VERTEX_LEAF .and. this % position(i) == ARGUMENT_STATE &
            & .and. this % along(i) == coordinate) then
          if (present(field)) then
             if (this % field(i) /= field) cycle
          end if
          highest_degree_along = max(highest_degree_along, this % order(i))
       end if
    end do

  end function highest_degree_along

  !===================================================================!
  ! Returns the highest total order along the coordinates from first
  ! on of a state leaf, zero when none is differentiated along them
  !
  !      u_t + u_xx + u_xyy, first 2     3
  !===================================================================!

  pure integer function total_order_from(this, first) result(top)

    class(expression), intent(in) :: this
    integer          , intent(in) :: first

    integer, allocatable :: index(:)
    integer              :: i

    top = 0
    do i = 1, this % num_vertices()
       if (this % kind(i) /= VERTEX_LEAF .or. this % position(i) /= ARGUMENT_STATE) cycle
       index = this % leaf_index(i, first)
       top   = max(top, sum(index(first:)))
    end do

  end function total_order_from

  !===================================================================!
  ! Returns the multi-indices at which the rule reads a field, each
  ! once, one column each over every coordinate, the first
  ! coordinate's first, in the order of the leaves
  !===================================================================!

  pure function read_indices(this, field) result(set)

    class(expression), intent(in) :: this
    integer          , intent(in) :: field
    integer          , allocatable :: set(:,:)

    integer, allocatable :: index(:)
    integer              :: i, k, n
    logical              :: known

    n = this % num_coordinates()
    allocate(set(n, 0))
    do i = 1, this % num_vertices()
       if (this % kind(i) /= VERTEX_LEAF .or. this % position(i) /= ARGUMENT_STATE) cycle
       if (this % field(i) /= field) cycle
       index = this % leaf_index(i, n)
       known = .false.
       do k = 1, size(set, 2)
          if (all(set(:, k) == index(1:n))) known = .true.
       end do
       if (.not. known) set = reshape([set, index(1:n)], [n, size(set, 2) + 1])
    end do

  end function read_indices

  !===================================================================!
  ! Returns the highest order along the first coordinate at which this
  ! rule reads a field (a component along a later coordinate at the
  ! order along the first it is mixed with), and minus one when it
  ! reads none of the field
  !===================================================================!

  pure integer function highest_order_read(this, field)

    class(expression), intent(in) :: this
    integer          , intent(in) :: field

    highest_order_read = -1
    if (.not. allocated(this % order_read)) return
    if (field < 1 .or. field > size(this % order_read)) return
    highest_order_read = this % order_read(field)

  end function highest_order_read

  !===================================================================!
  ! Returns the components of the tuple the rule reads, each once, in
  ! increasing order: the state leaves' components, a multiplier's
  ! excluded since the tuple does not store it
  !===================================================================!

  subroutine read_components(this, components)

    class(expression)   , intent(in)  :: this
    integer, allocatable, intent(out) :: components(:)

    logical, allocatable :: read(:)
    integer              :: i, at

    allocate(read(0:this % num_components() - 1), source=.false.)
    do i = 1, this % num_vertices()
       if (this % kind(i) /= VERTEX_LEAF .or. this % position(i) /= ARGUMENT_STATE) cycle
       at = this % leaf_at(i)
       read(at) = .true.
    end do
    components = pack([(at, at = 0, size(read) - 1)], read)

  end subroutine read_components

  !===================================================================!
  ! Returns the count of vertices. Invalid input: a variable of type
  ! expression never assigned from unknown, design, constant or an
  ! operator has no vertex, so no root and no value. Every read of the
  ! vertex count passes through here, so this is the one refusal;
  ! without it the compiled code reads an array with no memory and
  ! faults in memmove with no message.
  !===================================================================!

  pure integer function num_vertices(this)

    class(expression), intent(in) :: this

    if (.not. allocated(this % kind)) then
       error stop 'operation_expression: the expression has no vertex, so no root and no value; &
            &a variable of type expression never assigned from unknown(), design(), constant() &
            &or an operator has no vertex'
    end if
    num_vertices = size(this % kind)

  end function num_vertices

  !===================================================================!
  ! Returns the root: the vertices are stored in evaluation order, so
  ! the vertex whose value is the value of the expression is the last
  !===================================================================!

  pure integer function root(this)

    class(expression), intent(in) :: this

    root = this % num_vertices()

  end function root

  !===================================================================!
  ! Returns the vertex table as values, in evaluation order, for a
  ! view
  !===================================================================!

  function vertices(this) result(v)

    class(expression), intent(in)        :: this
    type(expression_vertex), allocatable :: v(:)

    integer :: i

    allocate(v(this % num_vertices()))
    do i = 1, size(v)
       v(i) = expression_vertex(this % kind(i), this % first(i), this % second(i), this % position(i), &
            & this % field(i), this % order(i), this % along(i), this % mixed_order(i), this % coefficient(i), &
            & this % cross(1:findloc(this % cross(:, i) > 0, .true., dim=1, back=.true.), i))
    end do

  end function vertices

  !===================================================================!
  ! Returns the component a coordinate and an order name. The first
  ! coordinate's orders run from zero and every later one's from one,
  ! since order zero is the state itself and is named once. A mixed
  ! order names the component of that order along the first coordinate
  ! too.
  !===================================================================!

  pure integer function component_at(this, coordinate, order, field, mixed_order) result(at)

    class(expression), intent(in)           :: this
    integer          , intent(in)           :: coordinate, order
    integer          , intent(in), optional :: field, mixed_order

    integer :: f

    f = 1
    if (present(field)) f = field
    at = this % offset_of_field(f) + this % order_at(f, coordinate, order, mixed_order)

  end function component_at

  !===================================================================!
  ! Returns the component a multi-index names, its order along each
  ! coordinate, the first coordinate's first: the same component
  ! component_at names for a derivative along the first coordinate
  ! and at most one later one, and a cross component for several
  ! later ones
  !
  !      indexed_at([0, 1, 1])   u_xy, with t the first
  !===================================================================!

  pure integer function indexed_at(this, index, field) result(at)

    class(expression), intent(in)           :: this
    integer          , intent(in)           :: index(:)
    integer          , intent(in), optional :: field

    integer :: f, c

    f = 1
    if (present(field)) f = field
    at = this % offset_of_field(f)
    select case (count(index(FIRST_COORDINATE + 1:) > 0))
    case (0)
       at = at + this % order_at(f, FIRST_COORDINATE, index(FIRST_COORDINATE))
    case (1)
       c  = FIRST_COORDINATE + findloc(index(FIRST_COORDINATE + 1:) > 0, .true., dim=1)
       at = at + this % order_at(f, c, index(c), index(FIRST_COORDINATE))
    case default
       at = at + this % cross_at(f, index(FIRST_COORDINATE + 1:), index(FIRST_COORDINATE))
    end select

  end function indexed_at

  !===================================================================!
  ! Returns whether the tuple stores the component of a field that a
  ! multi-index names, as indexed_at names it
  !===================================================================!

  pure logical function stores_index(this, index, field) result(stored)

    class(expression), intent(in) :: this
    integer          , intent(in) :: index(:), field

    integer :: c, k

    stored = .false.
    if (field < 1 .or. field > this % fields) return
    select case (count(index(FIRST_COORDINATE + 1:) > 0))
    case (0)
       stored = index(FIRST_COORDINATE) <= this % field_degree(field)
    case (1)
       c = FIRST_COORDINATE + findloc(index(FIRST_COORDINATE + 1:) > 0, .true., dim=1)
       if (c > size(this % degrees)) return
       stored = index(c) <= this % degrees(c) .and. index(FIRST_COORDINATE) <= this % mixed_degree_of_field(field)
    case default
       if (.not. allocated(this % cross_set)) return
       do k = 1, size(this % cross_set, 2)
          if (same_orders(this % cross_set(:, k), index(FIRST_COORDINATE + 1:))) &
               & stored = index(FIRST_COORDINATE) <= this % mixed_degree_of_field(field)
       end do
    end select

  end function stores_index

  !===================================================================!
  ! Returns the multi-indices along the coordinates after the first
  ! that the tuple stores along several of them, one column each, in
  ! their order in the tuple; none when no leaf names one
  !===================================================================!

  pure function cross_indices(this) result(set)

    class(expression), intent(in) :: this
    integer          , allocatable :: set(:,:)

    if (allocated(this % cross_set)) then
       set = this % cross_set
    else
       allocate(set(0, 0))
    end if

  end function cross_indices

  !===================================================================!
  ! Returns the orders along every coordinate of the one leaf of an
  ! expression that is a leaf alone, the first coordinate's first, as
  ! leaf_field
  !===================================================================!

  pure function leaf_orders(this) result(index)

    class(expression), intent(in) :: this
    integer          , allocatable :: index(:)

    if (this % root() /= 1) error stop 'operation_expression: the leaf named is an expression of several vertices'
    if (this % kind(1) /= VERTEX_LEAF) error stop 'operation_expression: the vertex named is not a leaf'
    index = this % leaf_index(1, this % num_coordinates())

  end function leaf_orders

  !===================================================================!
  ! Returns the orders along the coordinates of the state leaf at i,
  ! the first coordinate's first, n of them at least; zeros for any
  ! other vertex
  !===================================================================!

  pure function leaf_index(this, i, n) result(index)

    class(expression), intent(in) :: this
    integer          , intent(in) :: i, n
    integer          , allocatable :: index(:)

    integer :: r

    r = size(this % cross, 1)
    allocate(index(max(n, FIRST_COORDINATE + r, this % along(i))), source=0)
    if (this % kind(i) /= VERTEX_LEAF .or. this % position(i) /= ARGUMENT_STATE) return
    if (this % along(i) == FIRST_COORDINATE) then
       index(FIRST_COORDINATE) = this % order(i)
    else if (this % along(i) > FIRST_COORDINATE) then
       index(FIRST_COORDINATE) = this % mixed_order(i)
       index(this % along(i))  = this % order(i)
    else
       index(FIRST_COORDINATE) = this % mixed_order(i)
       index(FIRST_COORDINATE + 1:FIRST_COORDINATE + r) = this % cross(:, i)
    end if

  end function leaf_index

  !===================================================================!
  ! Returns the multi-index over every coordinate of a vertex as a
  ! value, the first coordinate's first, n entries at least: its
  ! orders for a state leaf, zeros for any other vertex
  !===================================================================!

  pure function orders_of(v, n) result(index)

    type(expression_vertex), intent(in) :: v
    integer                , intent(in) :: n
    integer, allocatable                :: index(:)

    integer :: r

    r = 0
    if (allocated(v % cross)) r = size(v % cross)
    allocate(index(max(n, FIRST_COORDINATE + r, v % along)), source=0)
    if (v % kind /= VERTEX_LEAF .or. v % position /= ARGUMENT_STATE) return
    if (v % along == FIRST_COORDINATE) then
       index(FIRST_COORDINATE) = v % order
    else if (v % along > FIRST_COORDINATE) then
       index(FIRST_COORDINATE) = v % mixed_order
       index(v % along)        = v % order
    else
       index(FIRST_COORDINATE) = v % mixed_order
       index(FIRST_COORDINATE + 1:FIRST_COORDINATE + r) = v % cross
    end if

  end function orders_of

  !===================================================================!
  ! Returns the component of the tuple a state or multiplier leaf
  ! reads: the one formed with the domain, where it was
  !===================================================================!

  pure integer function leaf_at(this, i) result(at)

    class(expression), intent(in) :: this
    integer          , intent(in) :: i

    if (allocated(this % leaf_component)) then
       if (i <= size(this % leaf_component)) then
          at = this % leaf_component(i)
          if (at >= 0) return
       end if
    end if
    if (this % position(i) == ARGUMENT_STATE .and. this % along(i) == ALONG_SEVERAL) then
       at = this % field_offset(this % field(i)) + this % cross_at(this % field(i), this % cross(:, i), &
            & this % mixed_order(i))
       return
    end if
    at = this % stored_at(this % position(i), this % field(i), this % along(i), this % order(i), &
         & this % mixed_order(i))

  end function leaf_at

  !===================================================================!
  ! Returns the first component of a field in the tuple the rule
  ! reads, which stores the state fields alone. A multiplier stops the
  ! program.
  !===================================================================!

  pure integer function offset_of_field(this, field) result(at)

    class(expression), intent(in) :: this
    integer          , intent(in) :: field

    if (field < 1 .or. field > this % fields + this % multipliers) then
       error stop 'operation_expression: this component names a field the rule does not read'
    end if
    if (field > this % fields) then
       error stop 'operation_expression: this component names a multiplier, which is not stored &
            &in the tuple'
    end if
    at = this % field_offset(field)

  end function offset_of_field

  !===================================================================!
  ! Returns the same component in the tuple the rule evaluates, which
  ! stores every state field and then the multipliers, one value each
  !
  !      [ field 1 | field 2 | ... | lambda_1  lambda_2 ... ]
  !                                  ^ num_components()
  !===================================================================!

  pure integer function stored_at(this, position, field, coordinate, order, mixed_order) result(at)

    class(expression), intent(in)           :: this
    integer          , intent(in)           :: position, field, coordinate, order
    integer          , intent(in), optional :: mixed_order

    if (position == ARGUMENT_MULTIPLIER) then
       at = this % num_components() + field - 1
       return
    end if
    at = this % field_offset(field) + this % order_at(field, coordinate, order, mixed_order)

  end function stored_at

  !===================================================================!
  ! Returns the place of a component within its field's components:
  ! the orders along the first coordinate from zero, then one block of
  ! the later coordinates' orders for each mixed order from zero, the
  ! pure components first
  !
  !      u of degree 2 in t, degree 2 in x, mixed degree 1
  !
  !      place   0  1    2     3    4     5     6
  !              u  u_t  u_tt  u_x  u_xx  u_tx  u_txx
  !              along t       mixed 0    mixed 1
  !===================================================================!

  pure integer function order_at(this, field, coordinate, order, mixed_order) result(at)

    class(expression), intent(in)           :: this
    integer          , intent(in)           :: field, coordinate, order
    integer          , intent(in), optional :: mixed_order

    integer :: c, a

    a = 0
    if (present(mixed_order)) a = mixed_order

    if (coordinate < FIRST_COORDINATE .or. coordinate > this % num_coordinates()) then
       error stop 'operation_expression: this component names a coordinate the law does not read'
    end if
    if (coordinate > FIRST_COORDINATE .and. order < 1) then
       error stop 'operation_expression: this component names order zero away from the first &
            &coordinate, where only a positive order is named'
    end if
    if (order < 0 .or. order > merge(this % field_degree(field), this % degrees(coordinate), &
         & coordinate == FIRST_COORDINATE)) then
       error stop 'operation_expression: this component names an order the coordinate does not store'
    end if
    if (a < 0 .or. a > this % mixed_degree_of_field(field) .or. (a > 0 .and. coordinate == FIRST_COORDINATE)) then
       error stop 'operation_expression: this component names a mixed order the field does not store'
    end if

    at = order
    if (coordinate == FIRST_COORDINATE) return
    at = this % field_degree(field) + 1 + a * sum(this % degrees(FIRST_COORDINATE + 1:))
    do c = FIRST_COORDINATE + 1, coordinate - 1
       at = at + this % degrees(c)
    end do
    at = at + order - 1

  end function order_at

  !===================================================================!
  ! Returns the place of a component along several coordinates after
  ! the first within its field's components: after every component
  ! along at most one of them, one block of the cross multi-indices
  ! for each order a along the first coordinate from zero
  !
  !      u of degree 1 in t, degrees 2 in x and y, cross degree 3
  !
  !      place   0  1    2    3     4    5     6     7      8
  !              u  u_t  u_x  u_xx  u_y  u_yy  u_xy  u_xyy  u_xxy
  !===================================================================!

  pure integer function cross_at(this, field, beta, a) result(at)

    class(expression), intent(in) :: this
    integer          , intent(in) :: field, beta(:), a

    integer :: k, n

    n = 0
    if (allocated(this % cross_set)) n = size(this % cross_set, 2)
    do k = 1, n
       if (same_orders(this % cross_set(:, k), beta)) exit
    end do
    if (k > n) then
       error stop 'operation_expression: this component names a derivative along several coordinates the &
            &tuple does not store'
    end if
    if (a < 0 .or. a > this % mixed_degree_of_field(field)) then
       error stop 'operation_expression: this component names a mixed order the field does not store'
    end if
    at = this % field_degree(field) + 1 + (1 + this % mixed_degree_of_field(field)) &
         & * sum(this % degrees(FIRST_COORDINATE + 1:)) + a * n + k - 1

  end function cross_at

  !===================================================================!
  ! Returns how many components one field stores at a point: its own
  ! orders along the first coordinate including zero, and each later
  ! coordinate's orders from one and the multi-indices along several,
  ! once for each mixed order from zero
  !===================================================================!

  pure integer function components_per_field(this, field)

    class(expression), intent(in) :: this
    integer          , intent(in) :: field

    integer :: n

    n = 0
    if (allocated(this % cross_set)) n = size(this % cross_set, 2)
    components_per_field = this % field_degree(field) + 1 &
         & + (1 + this % mixed_degree_of_field(field)) * (sum(this % degrees(FIRST_COORDINATE + 1:)) + n)

  end function components_per_field

  !===================================================================!
  ! Returns a field's highest order along the first coordinate among
  ! its mixed components; zero when it has none
  !===================================================================!

  pure integer function mixed_degree(this, field)

    class(expression), intent(in) :: this
    integer          , intent(in) :: field

    if (field < 1 .or. field > this % fields) then
       error stop 'operation_expression: the mixed degree is of a field the rule reads'
    end if
    mixed_degree = this % mixed_degree_of_field(field)

  end function mixed_degree

  !===================================================================!
  ! Returns how many components one point of the state stores: every
  ! state field, the multipliers excluded
  !===================================================================!

  pure integer function num_components(this)

    class(expression), intent(in) :: this

    integer :: f

    if (allocated(this % field_offset)) then
       num_components = this % field_offset(size(this % field_offset))
       return
    end if
    num_components = 0
    do f = 1, this % fields
       num_components = num_components + this % components_per_field(f)
    end do

  end function num_components

  !===================================================================!
  ! Returns the fields of the rule: the state fields and then the
  ! multipliers
  !===================================================================!

  pure integer function num_fields(this)

    class(expression), intent(in) :: this

    num_fields = this % fields + this % multipliers

  end function num_fields

  !===================================================================!
  ! Returns the degree along a coordinate: the first field's along the
  ! first coordinate, every field's along a later one
  !===================================================================!

  pure integer function degree_along(this, coordinate) result(degree)

    class(expression), intent(in) :: this
    integer          , intent(in) :: coordinate

    if (coordinate < FIRST_COORDINATE .or. coordinate > size(this % degrees)) then
       error stop 'operation_expression: this degree names a coordinate the law does not read'
    end if
    degree = this % degrees(coordinate)

  end function degree_along

  !===================================================================!
  ! Returns the count of multipliers
  !===================================================================!

  pure integer function num_multipliers(this)

    class(expression), intent(in) :: this

    num_multipliers = this % multipliers

  end function num_multipliers

  !===================================================================!
  ! Returns the count of designs a point stores for the rule
  !===================================================================!

  pure integer function num_designs(this)

    class(expression), intent(in) :: this

    num_designs = this % designs

  end function num_designs

  !===================================================================!
  ! Returns the arguments of the steps that read the design, each the
  ! expression g of its step H(g), in the order of the vertices
  !===================================================================!

  function design_step_arguments(this) result(arguments)

    class(expression), intent(in) :: this
    type(expression), allocatable :: arguments(:)

    logical :: reads_design(this % num_vertices())
    integer :: i, n

    ! whether each vertex's subtree reads a design coordinate
    do i = 1, this % num_vertices()
       select case (this % kind(i))
       case (VERTEX_LEAF)
          reads_design(i) = this % position(i) == ARGUMENT_DESIGN
       case (VERTEX_CONSTANT)
          reads_design(i) = .false.
       case default
          reads_design(i) = .false.
          if (this % first(i) > 0) reads_design(i) = reads_design(this % first(i))
          if (this % second(i) > 0) reads_design(i) = reads_design(i) .or. reads_design(this % second(i))
       end select
    end do

    ! the steps among them, and their arguments
    n = 0
    do i = 1, this % num_vertices()
       if (is_design_step(i)) n = n + 1
    end do
    allocate(arguments(n))
    n = 0
    do i = 1, this % num_vertices()
       if (.not. is_design_step(i)) cycle
       n = n + 1
       arguments(n) = subtree(this, this % first(i))
    end do

  contains

    logical function is_design_step(i)
      integer, intent(in) :: i
      is_design_step = .false.
      if (this % kind(i) /= VERTEX_FUNCTION) return
      if (this % order(i) /= UNIT_STEP) return
      is_design_step = reads_design(this % first(i))
    end function is_design_step

  end function design_step_arguments

  !===================================================================!
  ! Returns the field of the one leaf of an expression that is a leaf
  ! alone (u, or u % derivative([t])). An expression of several
  ! vertices, or one whose vertex is not a leaf, stops the program.
  !===================================================================!

  pure integer function leaf_field(this)

    class(expression), intent(in) :: this

    if (this % root() /= 1) error stop 'operation_expression: the leaf named is an expression of several vertices'
    if (this % kind(1) /= VERTEX_LEAF) error stop 'operation_expression: the vertex named is not a leaf'
    leaf_field = this % field(1)

  end function leaf_field

  !===================================================================!
  ! Returns the order of the one leaf, as leaf_field
  !===================================================================!

  pure integer function leaf_order(this)

    class(expression), intent(in) :: this

    if (this % root() /= 1) error stop 'operation_expression: the leaf named is an expression of several vertices'
    if (this % kind(1) /= VERTEX_LEAF) error stop 'operation_expression: the vertex named is not a leaf'
    leaf_order = this % order(1)

  end function leaf_order

  !===================================================================!
  ! Returns the coordinate the one leaf's derivative follows, as
  ! leaf_field
  !===================================================================!

  pure integer function leaf_along(this)

    class(expression), intent(in) :: this

    if (this % root() /= 1) error stop 'operation_expression: the leaf named is an expression of several vertices'
    if (this % kind(1) /= VERTEX_LEAF) error stop 'operation_expression: the vertex named is not a leaf'
    leaf_along = this % along(1)

  end function leaf_along

  !===================================================================!
  ! Returns a field's degree along the first coordinate; a
  ! multiplier's is zero
  !===================================================================!

  pure integer function degree_of_field(this, field) result(degree)

    class(expression), intent(in) :: this
    integer          , intent(in) :: field

    if (field < 1 .or. field > this % fields + this % multipliers) then
       error stop 'operation_expression: this degree names a field the rule does not read'
    end if
    degree = 0
    if (field <= this % fields) degree = this % field_degree(field)

  end function degree_of_field

  !===================================================================!
  ! Returns the coordinates a rule reads from the position of a point:
  ! the highest index named, zero when the rule reads none
  !===================================================================!

  pure integer function num_position_coordinates(this)

    class(expression), intent(in) :: this

    num_position_coordinates = this % position_coordinates

  end function num_position_coordinates

  !===================================================================!
  ! Returns the count of coordinates the state is declared over
  !===================================================================!

  pure integer function num_coordinates(this)

    class(expression), intent(in) :: this

    num_coordinates = size(this % degrees)

  end function num_coordinates

  !===================================================================!
  ! Returns the degree of the equation: the first field's along the
  ! first coordinate
  !===================================================================!

  pure integer function equation_degree(this)

    class(expression)     , intent(in) :: this

    equation_degree = this % degrees(FIRST_COORDINATE)

  end function equation_degree

  !===================================================================!
  ! Applies the rule at every point of the graph, emitting the
  ! coefficient of the full subset: the value with no directions, the
  ! mixed partial with n
  !===================================================================!

  subroutine expression_evaluate(this, input_graph, q, nu, output, positions)

    class(expression)        , intent(in)           :: this
    class(directed_graph)    , intent(in)           :: input_graph
    type(derivative_terms)   , intent(in)           :: q(:), nu(:)
    class(field), allocatable, intent(inout)        :: output
    real(dp)                 , intent(in), optional :: positions(:)

    real(dp), allocatable :: values(:)
    integer               :: k, nd, base, ndesign, coordinates
    character(len=250)    :: message

    nd      = this % num_components()
    ndesign = this % designs

    if (size(q) /= input_graph % num_vertices() * nd) then
       write(message,'(a,i0,a,i0,a,i0)') 'operation_expression: the state does not store one &
            &component per law component per point; size(q) = ', size(q), &
            & ', num_vertices = ', input_graph % num_vertices(), ', components per point = ', nd
       error stop trim(message)
    end if
    if (size(nu) /= input_graph % num_vertices() * ndesign) then
       write(message,'(a,i0,a,i0,a,i0)') 'operation_expression: the design does not store one value &
            &per design per point; size(nu) = ', size(nu), ', num_vertices = ', input_graph % num_vertices(), &
            & ', designs = ', ndesign
       error stop trim(message)
    end if

    coordinates = this % position_coordinates
    if (present(positions)) then
       if (size(positions) /= input_graph % num_vertices() * coordinates) then
          write(message,'(a,i0,a,i0,a,i0)') 'operation_expression: the positions do not store one &
               &value per coordinate read per point; size(positions) = ', size(positions), &
               & ', num_vertices = ', input_graph % num_vertices(), ', coordinates read = ', coordinates
          error stop trim(message)
       end if
    end if

    allocate(values(input_graph % num_vertices()))

    do k = 1, input_graph % num_vertices()
       base = (k - 1) * nd
       if (present(positions)) then
          values(k) = mixed_partial(this % at_instant(q(base + 1:base + nd), &
               & nu((k - 1) * ndesign + 1:k * ndesign), positions((k - 1) * coordinates + 1:k * coordinates)))
       else
          values(k) = mixed_partial(this % at_instant(q(base + 1:base + nd), &
               & nu((k - 1) * ndesign + 1:k * ndesign)))
       end if
    end do

    call emit_real(this % name(), input_graph % vertex_set(), &
         & input_graph % num_vertices(), values, output)

  end subroutine expression_evaluate

  !===================================================================!
  ! Applies the rule: its partial action of order zero
  !===================================================================!

  subroutine expression_apply(this, input_graph, inputs, output)

    class(expression)        , intent(in)           :: this
    class(directed_graph)    , intent(in)           :: input_graph
    type(binding)            , intent(in), optional :: inputs(:)
    class(field), allocatable, intent(inout)        :: output

    call this % value_by_partial_action(input_graph, inputs, output)

  end subroutine expression_apply

  !===================================================================!
  ! Applies the partial action: the state and the design as derivative
  ! terms, read from bindings by argument identity, each seeded by the
  ! variations naming it. A variation naming neither stops the program.
  !===================================================================!

  subroutine expression_partial_action(this, input_graph, inputs, variations, output)

    class(expression)        , intent(in)    :: this
    class(directed_graph)    , intent(in)    :: input_graph
    type(binding)            , intent(in)    :: inputs(:)
    type(variation)          , intent(in)    :: variations(:)
    class(field), allocatable, intent(inout) :: output

    type(derivative_terms), allocatable :: q(:), nu(:)
    real(dp), allocatable               :: positions(:)
    integer                             :: on_state, on_design
    character(len=250)                  :: message

    call this % require_variations(variations)
    call seeded_argument(this, inputs, variations, ARGUMENT_STATE , q , on_state)
    call seeded_argument(this, inputs, variations, ARGUMENT_DESIGN, nu, on_design)
    ! the positions, the third argument of a rule that reads a coordinate
    if (this % position_coordinates > 0) call bound_real_vector(inputs, this % argument(3), positions)
    if (on_state + on_design < size(variations)) then
       write(message,'(a,i0,a,i0,a,i0)') 'operation_expression: a variation names neither the &
            &state nor the design; on_state = ', on_state, ', on_design = ', on_design, &
            & ', size(variations) = ', size(variations)
       error stop trim(message)
    end if
    ! unallocated when the rule reads no coordinate, and then absent
    call this % evaluate(input_graph, q, nu, output, positions)

  end subroutine expression_partial_action

  !===================================================================!
  ! Returns the highest degree along the first coordinate of the
  ! first nf fields of a rule
  !===================================================================!

  pure integer function top_degree(this, nf)

    class(expression), intent(in) :: this
    integer          , intent(in) :: nf

    integer :: f

    top_degree = 0
    do f = 1, nf
       top_degree = max(top_degree, this % degree_of_field(f))
    end do

  end function top_degree

  !===================================================================!
  ! Returns whether a law reads a component of top degree along time of
  ! one of the nf fields: the field's degree in the rule
  !===================================================================!

  pure logical function reads_top_degree(this, rule, nf)

    class(expression), intent(in) :: this, rule
    integer          , intent(in) :: nf
    integer                       :: f

    reads_top_degree = .false.
    do f = 1, nf
       if (this % highest_order_read(f) == rule % degree_of_field(f)) reads_top_degree = .true.
    end do

  end function reads_top_degree

  !===================================================================!
  ! Returns an expression as an affine function of the components of
  ! the unknowns it reads at one point, at zero state, given = -x
  ! there:
  !
  !      slopes(1) q_1 + slopes(2) q_2 + ...  - given
  !
  ! leaves(:, k) the field, the coordinate and the order of the
  ! component k, and its order along the first coordinate too for a
  ! derivative along space; for a derivative along several coordinates
  ! after the first (ALONG_SEVERAL) its total order and then its orders
  ! along them, leaves(5:, k); in the order of the expression's own
  ! tuple
  !===================================================================!

  subroutine affine_part(this, values, position, slopes, given, leaves)

    class(expression)         , intent(in)  :: this
    real(dp)                  , intent(in)  :: values(:), position(:)
    real(dp), allocatable     , intent(out) :: slopes(:)
    real(dp)                  , intent(out) :: given
    integer , allocatable     , intent(out) :: leaves(:,:)

    call this % affine_slopes(values, position, slopes, given)
    call this % affine_leaves(leaves)

  end subroutine affine_part

  !===================================================================!
  ! Returns the slopes and the given value of an expression's affine
  ! part at one point, in the order of its leaves (affine_part): the
  ! part that changes from point to point
  !===================================================================!

  subroutine affine_slopes(this, values, position, slopes, given)

    class(expression)         , intent(in)  :: this
    real(dp)                  , intent(in)  :: values(:), position(:)
    real(dp), allocatable     , intent(out) :: slopes(:)
    real(dp)                  , intent(out) :: given

    integer , allocatable :: reads(:)
    real(dp), allocatable :: q(:), grad(:)
    real(dp)              :: value

    call this % read_components(reads)
    allocate(q(0:this % num_components() - 1), grad(0:this % num_components() - 1), source=0.0_dp)
    call this % gradient_at(q, values, value, grad, position)
    given  = -value
    slopes = grad(reads)

  end subroutine affine_slopes

  !===================================================================!
  ! Returns the leaves of an expression's affine part (affine_part):
  ! the part the expression alone fixes, the same at every point
  !===================================================================!

  subroutine affine_leaves(this, leaves)

    class(expression)         , intent(in)  :: this
    integer , allocatable     , intent(out) :: leaves(:,:)

    type(expression_vertex), allocatable :: v(:)
    integer , allocatable                :: reads(:)
    integer                              :: k, i, along

    call this % read_components(reads)
    v = this % vertices()
    allocate(leaves(4 + max(this % num_coordinates() - FIRST_COORDINATE, 0), size(reads)), source=0)
    do k = 1, size(reads)
       do i = 1, size(v)
          if (v(i) % kind /= VERTEX_LEAF .or. v(i) % position /= ARGUMENT_STATE) cycle
          if (v(i) % along == ALONG_SEVERAL) then
             if (this % indexed_at(orders_of(v(i), this % num_coordinates()), v(i) % field) /= reads(k)) cycle
             leaves(1:4, k) = [v(i) % field, ALONG_SEVERAL, v(i) % order, v(i) % mixed_order]
             leaves(5:4 + size(v(i) % cross), k) = v(i) % cross
             exit
          end if
          along = merge(FIRST_COORDINATE, v(i) % along, v(i) % order == 0)
          if (this % component_at(along, v(i) % order, v(i) % field, v(i) % mixed_order) /= reads(k)) cycle
          leaves(1:4, k) = [v(i) % field, along, v(i) % order, v(i) % mixed_order]
          exit
       end do
    end do

  end subroutine affine_leaves

end module operation_expression
