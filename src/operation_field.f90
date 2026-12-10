!=====================================================================!
! Module that states the fields on a manifold, continuous and
! discrete.
!
! Continuous and discrete. A continuous field is a function on a
! manifold, stored as an expression graph per component: a coordinate
! function, an unknown function of the manifold, or a formula in these
! and in constants. A discrete field is the same function on the
! points of a discretization of the manifold: one value per point per
! component. The one map between them, discretize, samples the
! continuous field at the points; the residual, defined elsewhere,
! solves for an unknown there instead.
!
!      continuous field on M   --discretize-->   discrete field on M_h
!      an expression per                         a value per point
!      component                                 and component
!
!      residual on M_h   --solve-->   discrete field and its jet
!
! Supports. The manifolds themselves are defined above this module. A
! field sees its manifold through the two abstract supports below:
! the continuous one by its identity, the discrete one by its points,
! their positions and their measure. A manifold extends the first, its
! discretization the second.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module operation_field

  use util_precision       , only : dp
  use token_identity       , only : token, next_token
  use util_derivative_terms, only : derivative_terms, coefficient, symmetric_terms, leibniz_parts
  use operation_expansion  , only : expansion
  use operation_expression , only : expression, unknown, constant, coordinate, component, component_along, design
  use operation_expression , only : component_of, partial_in_component
  use operation_expression , only : derivative, jet_form
  use operation_expression , only : partial_in_design, partial_in_coordinate, total_derivative, stationarity
  use operation_expression , only : boundary_terms
  use operation_expression , only : FIRST_COORDINATE
  use operation_expression , only : expression_vertex, VERTEX_CONSTANT
  use operation_expression , only : operator(+), operator(-), operator(*), operator(/), operator(**)
  use operation_expression , only : sin, cos, exp, log, sqrt, heaviside, max
  use view_expression      , only : expression_view
  use relation_correspondence, only : one_to_one

  implicit none

  private
  public :: continuous_support, discrete_support
  public :: continuous_field, discrete_field, restriction, prolongation, monitor, tuple_evaluation
  public :: unknown_field, coordinate_field, integral, maximum, representation
  public :: united, union_at, union_shares, points_matched
  public :: WHOLE, TIME_FACE, TIME_FACTOR, SPACE_FACTOR, DESIGN_FACTOR, SPACE_FACE

  ! The parts a support can be of another
  !
  !      WHOLE           the support itself
  !      TIME_FACE       the face at an instant
  !      TIME_FACTOR     the time factor
  !      SPACE_FACTOR    the space factor
  !      DESIGN_FACTOR   the design factor
  !      SPACE_FACE      the face at a value of a space coordinate
  integer, parameter :: WHOLE = 0, TIME_FACE = 1, TIME_FACTOR = 2, SPACE_FACTOR = 3, DESIGN_FACTOR = 4, &
       & SPACE_FACE = 5
  public :: operator(+), operator(-), operator(*), operator(/), operator(**)
  public :: sin, cos, exp, log, sqrt, heaviside, max

  !-------------------------------------------------------------------!
  ! Type that models a continuous support, known to a field by its
  ! identity alone, and by the part of another support it is
  !-------------------------------------------------------------------!

  type, abstract :: continuous_support

     type(token) :: identity
     ! the part of another support this one is (the whole, the face at
     ! an instant, the face at a value of a space coordinate, the time
     ! factor, the space factor, the design factor), the identity of
     ! that parent, and for a face the coordinate it is taken along and
     ! the coordinate's value there
     integer     :: part = WHOLE
     type(token) :: parent
     integer     :: face_axis  = 0
     real(dp)    :: face_value = 0.0_dp
     ! of the intersection of faces of space, the further faces it lies
     ! on, their coordinates and values; none for a face alone
     integer , allocatable :: meets_axis(:)
     real(dp), allocatable :: meets_value(:)

   contains

     procedure :: same_support

  end type continuous_support

  !-------------------------------------------------------------------!
  ! Type that models a discrete support, known to a field by its
  ! points, their positions and their measure
  !-------------------------------------------------------------------!

  type, abstract :: discrete_support

     type(token) :: identity        ! of the continuous support discretized
     ! the discrete image of the design: the expansion of an order at
     ! the design values, of order zero and no seed without a design
     type(expansion) :: expansion

   contains

     procedure(count_interface)       , deferred :: num_points
     procedure(count_interface)       , deferred :: num_coordinates
     procedure(position_interface)    , deferred :: position
     procedure(measure_interface)     , deferred :: measure
     procedure(factor_interface)      , deferred :: design_factor
     procedure(face_measure_interface), deferred :: measure_on_face
     procedure                                  :: cell_ends => support_cell_ends

  end type discrete_support

  abstract interface

     !----------------------------------------------------------------!
     ! Interface for the discretization of the design factor of the
     ! support: the point a functional of the solution takes its
     ! values on, with the expansion along the design
     !----------------------------------------------------------------!

     function factor_interface(this) result(factor)
       import :: discrete_support
       class(discrete_support), intent(in)  :: this
       class(discrete_support), allocatable :: factor
     end function factor_interface

     !----------------------------------------------------------------!
     ! Interface for the measure of point p within the face at the
     ! instant given: zero for a point not on the face
     !----------------------------------------------------------------!

     pure real(dp) function face_measure_interface(this, p, time)
       import :: discrete_support, dp
       class(discrete_support), intent(in) :: this
       integer                , intent(in) :: p
       real(dp)               , intent(in) :: time
     end function face_measure_interface

     !----------------------------------------------------------------!
     ! Interface for a count: of the points, or of the coordinates
     !----------------------------------------------------------------!

     pure integer function count_interface(this)
       import :: discrete_support
       class(discrete_support), intent(in) :: this
     end function count_interface

     !----------------------------------------------------------------!
     ! Interface for the coordinates of point p
     !----------------------------------------------------------------!

     pure function position_interface(this, p) result(x)
       import :: discrete_support, dp
       class(discrete_support), intent(in) :: this
       integer                , intent(in) :: p
       real(dp), allocatable                :: x(:)
     end function position_interface

     !----------------------------------------------------------------!
     ! Interface for the share of the manifold's measure at point p
     !----------------------------------------------------------------!

     pure real(dp) function measure_interface(this, p)
       import :: discrete_support, dp
       class(discrete_support), intent(in) :: this
       integer                , intent(in) :: p
     end function measure_interface

  end interface

  !-------------------------------------------------------------------!
  ! Type that models the continuous field: one expression per
  ! component, on one support.
  !
  !      kind                 what it stores
  !      unknown              the field number of each component on
  !                           its manifold, and its arguments, the
  !                           names of the coordinates it is a
  !                           function of
  !      multiplier           an unknown, and its declaration, the
  !                           identity which every copy of it shares
  !      coordinate function  the coordinate it is, and itself as its
  !                           argument; the design coordinate reads
  !                           the design of the point, not a position
  !      integral             the identity of the factor it runs over,
  !                           which part of its parent that factor is,
  !                           and the parent's identity
  !-------------------------------------------------------------------!

  type :: continuous_field

     ! The support, the name, the arguments and one expression per
     ! component, with the field number of each, zero for none
     type(token)                   :: on
     character(len=:), allocatable :: name
     character(len=8), allocatable :: argument(:)
     type(expression), allocatable :: component(:)
     integer         , allocatable :: index(:)
     ! The declaration of an unknown, a multiplier among them, one
     ! token for every copy and every pullback of it, so that two
     ! pairings read one multiplier where their declarations match and
     ! a join reads a pullback as the unknown it pulls back; of a smooth
     ! maximum, one token for every piece of the union it is a piece of
     ! (united), so that a join reads the pieces as one functional;
     ! undeclared for every other field, a field formed from an unknown
     ! among them
     type(token)                   :: declaration
     ! The coordinate a coordinate function is, and whether it is of
     ! the design. A parameter of the region's chart names faces of the
     ! region alone: no derivative is along it. A component of the
     ! outward normal of a face is data of a natural condition there,
     ! numbered after the chart's parameters: no derivative is along it.
     integer                       :: coordinate = 0
     logical                       :: design_coordinate = .false.
     logical                       :: chart_coordinate = .false.
     logical                       :: normal_component = .false.
     ! A direction in the design: its vector over the design
     ! coordinates
     real(dp)        , allocatable :: direction(:)
     ! Of an integral: the factor, its part, its parent, and the
     ! instant of a face at an instant
     type(token)                   :: integrated_over
     integer                       :: integrated_part = WHOLE
     type(token)                   :: integrated_parent
     real(dp)                      :: integrated_time = 0.0_dp
     ! The weight of a smooth maximum over the factor; zero for an
     ! integral
     real(dp)                      :: weight = 0.0_dp
     ! Of a functional, an integral that leaves a number on the design:
     ! the constant added to the integral, so that sums of functionals
     ! over one factor, and numbers times, plus or minus them, stay
     ! functionals
     !
     !      x (integral of f + c) + y = integral of (x f) + (x c + y)
     real(dp)                      :: constant_term = 0.0_dp
     ! Of a functional over a window of time: the integral over the
     ! times from window_from to window_to alone, the steps of the march
     ! within them weighed by their rules, a step an end cuts by its
     ! rule's interpolant over the part within, so that the functional
     ! moves continuously with the ends, wherever they fall
     !
     !      integral of f from a to b = sum over the steps within of h w_j f_j
     !                                  + the cut step's h int_cut l_j f_j
     logical                       :: windowed    = .false.
     real(dp)                      :: window_from = 0.0_dp
     real(dp)                      :: window_to   = 0.0_dp
     ! A field of time with an integral over the region, on a manifold
     ! of time and space: its value the component plus the integral
     ! over the region of the integrand, the sum of a field and of
     ! integrals over the space factor; such an integral enters a field
     ! linearly, times fields of time alone
     type(expression), allocatable :: integrand(:)

   contains

     ! The derivatives, the partials and the stationarity
     procedure :: derivative     => field_derivative
     procedure, private :: jet_component => field_jet_component
     procedure :: jet_form       => field_jet_form
     procedure :: partial        => field_partial
     procedure :: total_derivative => field_total_derivative
     procedure :: dot            => field_dot
     procedure, private :: field_stationarity, field_stationarity_along
     generic   :: stationarity   => field_stationarity, field_stationarity_along
     procedure :: boundary_terms => field_boundary_terms

     ! The discrete image and the functionals of a solution
     procedure :: discretize     => field_discretize
     procedure :: at             => field_at
     procedure :: on_tuple       => field_on_tuple
     procedure :: prepared_on    => field_prepared_on
     procedure :: differential   => field_differential
     procedure :: functional     => functional_over
     procedure :: peak           => maximum_peak

     ! The queries
     procedure :: num_components => field_num_components
     procedure :: graph          => field_graph
     procedure :: is_unknown
     procedure :: is_coordinate
     procedure :: is_integral
     procedure :: constant_zero
     procedure :: mark_reads

     procedure, private, non_overridable :: field_on_points
     procedure, private, non_overridable :: maximum_over
     procedure, private, non_overridable :: maximum_parts
  end type continuous_field

  interface continuous_field
     module procedure create_tuple
     module procedure create_constants
  end interface continuous_field

  !-------------------------------------------------------------------!
  ! Type that models a scalar field prepared for evaluation on tuples a
  ! rule lays out: its jet form, its execution planned, and the slots of
  ! the tuple it reads, formed once, so that each evaluation reads the
  ! slots and executes the plan, with no symbolic work.
  !
  !      e = f % prepared_on(rule)       once
  !      v = e % value(tuple, position, design)       at every point
  !-------------------------------------------------------------------!

  type :: tuple_evaluation
     type(expression)     :: form
     integer, allocatable :: slot(:)
   contains
     procedure :: value => tuple_evaluation_value
  end type tuple_evaluation

  !-------------------------------------------------------------------!
  ! Type that models the restriction of a field of one statement from
  ! another's: the field restricted, by its name, and the field it is
  ! restricted from, on the other statement's manifold.
  !
  !      restriction(of=c, from=(m1*x1 + m2*x2)/(m1 + m2))
  !
  ! A predictor's field that the statement it predicts does not have is
  ! begun at each block from such a restriction, evaluated with its
  ! derivatives along time on the statement's history.
  !-------------------------------------------------------------------!

  type :: restriction
     character(len=32)      :: name = ''
     type(continuous_field) :: field
     ! the field and its derivatives along time, prepared on the tuple
     ! it is evaluated on at the first block it is read
     type(tuple_evaluation), allocatable :: jet(:)
  end type restriction

  interface restriction
     module procedure restriction_of
  end interface restriction

  !-------------------------------------------------------------------!
  ! Type that models the prolongation of a field of one statement from
  ! another's, the mirror of a restriction: the field prolonged, by its
  ! name, and the field it is prolonged from, on the other statement's
  ! manifold.
  !
  !      prolongation(of=x1, from=c + d1)
  !
  ! A field of the statement a predictor predicts is begun at each
  ! block from such a prolongation, evaluated with its derivatives along
  ! time on the predictor's solution at each instant and stage of the
  ! block, so that the predictor need not have the field.
  !-------------------------------------------------------------------!

  type :: prolongation
     character(len=32)      :: name = ''
     type(continuous_field) :: field
     ! the field and its derivatives along time, prepared on the tuple
     ! it is evaluated on at the first block it is read
     type(tuple_evaluation), allocatable :: jet(:)
  end type prolongation

  interface prolongation
     module procedure prolongation_of
  end interface prolongation

  !-------------------------------------------------------------------!
  ! Type that models a monitor of a march: a scalar field of its
  ! manifold, named, whose rate over each block is followed at each
  ! iterate of the block's minimizer,
  !
  !      monitor(of=E - W, named='power of the scheme')
  !
  !      rate = (phi(t_b) - phi(t_a)) / (t_b - t_a)
  !
  ! phi summed over the cells of an instant, t_a the last instant of
  ! the block's history and t_b its last own instant. Of the defect of
  ! the work-energy theorem, E - W, the rate at the converged iterate
  ! is the power the scheme gives the block, and before it, the scheme's
  ! and the iteration's together.
  !-------------------------------------------------------------------!

  type :: monitor
     character(len=64)      :: name = ''
     type(continuous_field) :: field
     ! the field, prepared on the tuple it is evaluated on at the first
     ! block it is read
     type(tuple_evaluation), allocatable :: jet
  end type monitor

  interface monitor
     module procedure monitor_of
  end interface monitor

  !-------------------------------------------------------------------!
  ! Type that models the discrete field: its support, and one value
  ! per point and component.
  !
  ! The jet. The solution of a residual also stores the jet at every
  ! point, the value and the derivatives of every unknown as the
  ! residual's rule lays them out, in every column of the expansion
  ! along the design, so that a functional of the solution reads the
  ! derivatives the residual formed; slot(j) is the row of the jet
  ! component j reads, zero for a component with no jet.
  !
  !      jet(row, p, c + 1)   row of the rule's tuple, at point p, in
  !                           column c
  !      column 0             the value
  !      column(d, o)         the derivative of order o along the
  !                           expansion d
  !
  ! The derivative along a design coordinate is the field of the next
  ! column along it, which retains the columns of that expansion
  ! alone, from the derivative's own on, the expansion recorded in
  ! along: a mixed derivative along two coordinates is not stored.
  !
  ! The quadrature nodes. The solution of a residual stores, beside its
  ! points, the nodes of the families' own quadrature: every instant at
  ! every cell with the weight the multistep rules give it, and every
  ! stage of a staged family's steps with the tableau's weight.
  !
  !      node_jet(:, n, c + 1)   the jet at node n, in column c
  !      node_weight(n)          its weight, the sum of its steps'
  !                              shares
  !      node_position(:, n)     its position
  !      node_face_weight(n)     its weight within the face of its
  !                              instant: zero for a stage, and for an
  !                              instant of history
  !
  ! A functional of the solution is the sum over the nodes, so that the
  ! objective is discretized by the scheme that marches the state, not
  ! by a rule of the points.
  !-------------------------------------------------------------------!

  type :: discrete_field

     class(discrete_support), allocatable :: on
     character(len=32)      , allocatable :: name(:)
     real(dp)               , allocatable :: value(:,:)
     real(dp)               , allocatable :: jet(:,:,:)
     integer                , allocatable :: slot(:)
     integer                              :: along = 0
     type(expression)       , allocatable :: rule
     real(dp)               , allocatable :: node_jet(:,:,:)
     ! the values of the fields at the nodes, in field order as value
     ! is at the points: node_value(n, f) of field f at node n, the
     ! nodes in the order a solution writes them, the points first, at
     ! node_position(:, n). An estimate that gives them begins the
     ! stages of a family that marches by stages from them, the stages'
     ! other components as the march begins them
     real(dp)               , allocatable :: node_value(:,:)
     ! the layout of the nodes' jets where it is not the rule's: under
     ! a projection on the cells, the flux's, with the derivatives
     ! along space its basis forms at the quadrature points
     type(expression)       , allocatable :: node_rule
     real(dp)               , allocatable :: node_weight(:)
     ! the steps' shares of the nodes' weights, for a functional over a
     ! window of time: share i adds step_measure(i) to the weight of
     ! node step_node(i), from the step over the times step_from(i) to
     ! step_to(i) at a cell of volume step_volume(i), the step and cell
     ! numbered step_group(i), at a stage of the step where
     ! step_staged(i)
     integer                , allocatable :: step_node(:), step_group(:)
     real(dp)               , allocatable :: step_measure(:), step_from(:), step_to(:), step_volume(:)
     logical                , allocatable :: step_staged(:)
     ! where an expansion moves the instants: the derivative of each
     ! node's weight in each column above zero,
     ! node_weight_derivative(n, c) of the column c's order along its
     ! expansion
     real(dp)               , allocatable :: node_weight_derivative(:,:)
     ! where the instants are pinned: node_instant(l, n) the l-th
     ! instant node n's weight depends on, zero past the last, and
     ! node_instant_weight(l, n, c) the derivative in it of the
     ! weight's column c; pinned_instants the instants' count
     integer                , allocatable :: node_instant(:,:)
     real(dp)               , allocatable :: node_instant_weight(:,:,:)
     integer                              :: pinned_instants = 0
     ! where the instants move or are pinned: the time of node n is the
     ! sum over l of node_time_share(l, n) times the instant
     ! node_time_instant(l, n), (1 - c_i) t_(k-1) + c_i t_k at a stage,
     ! t_k at an instant; node_time_rate(n, d) its derivative along the
     ! expansion d, where the instants move
     integer                , allocatable :: node_time_instant(:,:)
     real(dp)               , allocatable :: node_time_share(:,:)
     real(dp)               , allocatable :: node_time_rate(:,:)
     ! where the points of the elements move with the design:
     ! node_weight_rate(n, l) the rate of node n's weight in the design
     ! coordinate l, and node_position_rate(a, n, l) the rate of its
     ! coordinate a along space
     real(dp)               , allocatable :: node_weight_rate(:,:)
     real(dp)               , allocatable :: node_position_rate(:,:,:)
     real(dp)               , allocatable :: node_position(:,:)
     real(dp)               , allocatable :: node_face_weight(:)
     ! the image that owns the node: a functional sums its owned nodes
     ! and the images' sums once
     integer                , allocatable :: node_image(:)
     ! whether the nodes are divided among the images, as the points of
     ! a region over several images, each image's sum over its owned
     ! nodes then summed over the images; otherwise every image owns
     ! every node, and a functional sums them all on its own image
     logical                              :: nodes_divided = .false.
     ! the identity onto one member every image names alike, along which
     ! a functional sums the images' sums over their owned nodes: of the
     ! discretization that forms the nodes, made once with it, and given
     ! to the field wherever nodes_divided is given
     type(one_to_one)                     :: over_images
     ! a solution whose stages were retained over checkpoints alone
     ! integrates the objective of its residual and no other
     ! functional: the value and its derivatives along the design,
     ! summed segment by segment, and the objective's formula
     real(dp)               , allocatable :: objective_value(:)
     character(len=:)       , allocatable :: objective_formula

   contains

     procedure :: values
     procedure :: fields
     procedure :: partition      => field_partition
     procedure :: derivative     => discrete_derivative
     procedure :: norm
     procedure :: num_points     => discrete_num_points
     procedure :: num_components => discrete_num_components
     procedure :: instant        => discrete_instant
     procedure :: node_values    => discrete_node_values

     procedure, private, non_overridable :: jet_expansion
     procedure, private, non_overridable :: stored_component
  end type discrete_field

  interface discrete_field
     module procedure create_discrete
  end interface discrete_field

  ! The operators on scalar continuous fields, and the difference of
  ! two discrete fields
  interface operator(+)
     module procedure plus, real_plus, plus_real
  end interface operator(+)

  interface operator(-)
     module procedure minus, real_minus, minus_real, negated, discrete_minus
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

  interface max
     module procedure larger_of_number_and_field
  end interface max

  interface heaviside
     module procedure step_of
  end interface heaviside

contains


  !===================================================================!
  ! Returns whether the support is the one of the identity given
  !===================================================================!

  pure logical function same_support(this, other)

    class(continuous_support), intent(in) :: this
    type(token)              , intent(in) :: other

    same_support = this % identity % matches(other)

  end function same_support

  !===================================================================!
  ! Creates an unknown of a manifold: one expression leaf per
  ! component, numbered from first, a function of the coordinates
  ! named by its arguments
  !
  !      unknown_field(M, 'u', 3, 2, ['t', 'x'])
  !        components   unknown(3), unknown(4)
  !        arguments    t, x
  !===================================================================!

  function unknown_field(on, name, first, components, arguments) result(this)

    class(continuous_support), intent(in) :: on
    character(len=*)         , intent(in) :: name
    integer                  , intent(in) :: first, components
    character(len=*)         , intent(in) :: arguments(:)
    type(continuous_field)                :: this

    integer :: k

    this % on   = on % identity
    this % name = name
    allocate(this % component(components), this % index(components))
    do k = 1, components
       this % index(k)     = first + k - 1
       this % component(k) = unknown(first + k - 1)
    end do
    allocate(this % argument(size(arguments)))
    do k = 1, size(arguments)
       this % argument(k) = arguments(k)
    end do

  end function unknown_field

  !===================================================================!
  ! Creates the coordinate function of the coordinate c, of the design
  ! where of_design, a parameter of the region's chart where of_chart,
  ! a component of the outward normal of a face where of_normal: its
  ! own argument, of no field number
  !===================================================================!

  function coordinate_field(on, name, c, of_design, of_chart, of_normal) result(this)

    class(continuous_support), intent(in)           :: on
    character(len=*)         , intent(in)           :: name
    integer                  , intent(in)           :: c
    logical                  , intent(in), optional :: of_design, of_chart, of_normal
    type(continuous_field)                          :: this

    this % on         = on % identity
    this % name       = name
    this % coordinate = c
    this % index      = [0]
    if (present(of_design)) this % design_coordinate = of_design
    if (present(of_chart)) this % chart_coordinate = of_chart
    if (present(of_normal)) this % normal_component = of_normal
    if (this % design_coordinate) then
       ! a direction, of index zero, is no leaf of an expression
       this % component = [design(max(c, 1))]
    else
       this % component = [coordinate(c)]
    end if
    allocate(this % argument(1))
    this % argument(1) = name

  end function coordinate_field

  !===================================================================!
  ! Creates a tuple of fields on one support, each of one component:
  ! component k is the k-th field's. A field on another support, or of
  ! several components, stops the program.
  !===================================================================!

  function create_tuple(on, fields) result(this)

    class(continuous_support), intent(in) :: on
    type(continuous_field)   , intent(in) :: fields(:)
    type(continuous_field)                :: this

    integer            :: k
    character(len=250) :: message

    this % on   = on % identity
    this % name = ''
    allocate(this % component(size(fields)), this % index(size(fields)))
    do k = 1, size(fields)
       if (.not. on % same_support(fields(k) % on)) then
          write(message,'(a,i0,a)') 'operation_field: a tuple requires every field on the support &
               &given; field ', k, ' is on another'
          error stop trim(message)
       end if
       if (size(fields(k) % component) /= 1) then
          write(message,'(a,i0,a,i0)') 'operation_field: a tuple requires fields of one component; &
               &field ', k, ' has ', size(fields(k) % component)
          error stop trim(message)
       end if
       this % component(k) = fields(k) % component(1)
       this % index(k)     = fields(k) % index(1)
    end do

  end function create_tuple

  !===================================================================!
  ! Creates the restriction of a field, an unknown of one statement,
  ! from a scalar field of another's manifold. Invalid input: a field
  ! restricted that is not an unknown, or restricted from a field that
  ! is not scalar.
  !===================================================================!

  function restriction_of(of, from) result(this)

    class(continuous_field), intent(in) :: of
    class(continuous_field), intent(in) :: from
    type(restriction)                   :: this

    if (size(of % component) /= 1 .or. size(from % component) /= 1) then
       error stop 'operation_field: a restriction restricts a scalar unknown from a scalar field'
    end if
    if (.not. allocated(of % name)) error stop 'operation_field: a restriction restricts an unknown, named'
    if (len_trim(of % name) == 0 .or. of % index(1) <= 0) then
       error stop 'operation_field: a restriction restricts an unknown, named'
    end if
    this % name  = of % name
    this % field = from

  end function restriction_of

  !===================================================================!
  ! Creates the prolongation of a field, an unknown of one statement,
  ! from a scalar field of another's manifold. Invalid input: a field
  ! prolonged that is not an unknown, or prolonged from a field that is
  ! not scalar.
  !===================================================================!

  function prolongation_of(of, from) result(this)

    class(continuous_field), intent(in) :: of
    class(continuous_field), intent(in) :: from
    type(prolongation)                  :: this

    if (size(of % component) /= 1 .or. size(from % component) /= 1) then
       error stop 'operation_field: a prolongation prolongs a scalar unknown from a scalar field'
    end if
    if (.not. allocated(of % name)) error stop 'operation_field: a prolongation prolongs an unknown, named'
    if (len_trim(of % name) == 0 .or. of % index(1) <= 0) then
       error stop 'operation_field: a prolongation prolongs an unknown, named'
    end if
    this % name  = of % name
    this % field = from

  end function prolongation_of

  !===================================================================!
  ! Creates the monitor of a scalar field, named. Invalid input: a
  ! field that is not scalar.
  !===================================================================!

  function monitor_of(of, named) result(this)

    class(continuous_field), intent(in) :: of
    character(len=*)       , intent(in) :: named
    type(monitor)                       :: this

    if (size(of % component) /= 1) error stop 'operation_field: a monitor follows a scalar field'
    this % name  = named
    this % field = of

  end function monitor_of

  !===================================================================!
  ! Creates constants, one per component
  !===================================================================!

  function create_constants(on, values) result(this)

    class(continuous_support), intent(in) :: on
    real(dp)                 , intent(in) :: values(:)
    type(continuous_field)                :: this

    integer :: k

    this % on   = on % identity
    this % name = ''
    allocate(this % component(size(values)), this % index(size(values)))
    do k = 1, size(values)
       this % component(k) = constant(values(k))
       this % index(k)     = 0
    end do

  end function create_constants

  !===================================================================!
  ! Returns the integral of a field over a factor of its manifold: the
  ! field, marked with the factor's identity, its part and its parent.
  ! The discrete residual sums it over the points of that factor. With
  ! from and to, the integral over the window of time between them
  ! alone, each step of the march within it by its rule and a step an
  ! end cuts by its rule's interpolant over the part within (windowed).
  !
  !      integral(f, over=omega, from=a, to=b) = int_a^b f dt
  !===================================================================!

  function integral(f, over, from, to) result(this)

    type(continuous_field)   , intent(in)           :: f
    class(continuous_support), intent(in)           :: over
    real(dp)                 , intent(in), optional :: from, to
    type(continuous_field)                          :: this

    this = f
    this % declaration       = undeclared()
    this % integrated_over   = over % identity
    this % integrated_part   = over % part
    this % integrated_parent = over % parent
    this % integrated_time   = over % face_value
    if (present(from) .neqv. present(to)) then
       error stop 'operation_field: a window of time is given by both its ends, from and to'
    end if
    if (present(from)) then
       if (.not. to > from) error stop 'operation_field: a window of time runs from an earlier time to a later'
       if (over % part == TIME_FACE .or. over % part == SPACE_FACTOR) then
          error stop 'operation_field: a window of time is of an integral over a manifold of time'
       end if
       this % windowed    = .true.
       this % window_from = from
       this % window_to   = to
    end if

  end function integral

  !===================================================================!
  ! Returns the smooth maximum of the n components of a field over a
  ! factor of its manifold of measure V, of the weight rho > 0, the
  ! aggregate of Kreisselmeier and Steinhauser as a mean:
  !
  !      log( integral of (exp(rho f_1) + ... + exp(rho f_n)) / (n V) )
  !        / rho,
  !
  ! at most the largest f_i over the factor and tending to it as rho
  ! grows, the same in any unit of the factor's measure and for any
  ! count of components. On a solution it is
  !
  !      m + log( integral of (exp(rho (f_1 - m)) + ...
  !        + exp(rho (f_n - m))) / (n V) ) / rho,
  !
  ! m the largest f_i at the nodes, so that no exponential exceeds one,
  ! V the integral of one by the same rule; along the design, the
  ! derivative of the logarithm, V fixed.
  !===================================================================!

  function maximum(f, over, weight) result(this)

    type(continuous_field)   , intent(in) :: f
    class(continuous_support), intent(in) :: over
    real(dp)                 , intent(in) :: weight
    type(continuous_field)                :: this

    if (.not. weight > 0.0_dp) error stop 'operation_field: the weight of a smooth maximum is positive'
    if (allocated(f % integrand)) error stop 'operation_field: a smooth maximum is of a field with no integral'
    this = integral(f, over)
    this % weight = weight

  end function maximum

  !===================================================================!
  ! Returns functionals as the pieces of their union, each J_p over a
  ! factor of a manifold of its own. Of integrals, the integral over
  ! the union of the factors, the sum of the pieces:
  !
  !      U = J_1 + ... + J_P,
  !
  ! each piece with its constant term. Of smooth maxima of the weight
  ! rho,
  !
  !      U = log( (exp(rho J_1) + ... + exp(rho J_P)) / P ) / rho,
  !
  ! the smooth maximum over the union of the factors where these are of
  ! one measure and the pieces of one count of components, and the
  ! mean of the pieces' means otherwise. The pieces share one
  ! declaration, which no other field has, so that a join reads them as
  ! one functional: the objective of its parts, or one law of them.
  ! Invalid input: no piece, a field that is no functional, integrals
  ! and smooth maxima together, or smooth maxima of different weights.
  !===================================================================!

  function united(pieces) result(these)

    type(continuous_field), intent(in) :: pieces(:)
    type(continuous_field)             :: these(size(pieces))

    type(token) :: declaration
    integer     :: p

    if (size(pieces) == 0) error stop 'operation_field: a union has a piece at least'
    declaration = next_token()
    do p = 1, size(pieces)
       if (.not. is_functional(pieces(p))) then
          error stop 'operation_field: the pieces of a union are functionals, integrals or smooth maxima'
       end if
       if ((pieces(p) % weight > 0.0_dp) .neqv. (pieces(1) % weight > 0.0_dp)) then
          error stop 'operation_field: the pieces of a union are integrals alone, or smooth maxima alone'
       end if
       if (pieces(p) % weight /= pieces(1) % weight) then
          error stop 'operation_field: the pieces of a union are smooth maxima of one weight'
       end if
       these(p) = pieces(p)
       these(p) % declaration = declaration
    end do

  end function united

  !===================================================================!
  ! Returns the union of integrals, of the weight zero, from the values
  ! of its pieces: their sum in every column, each piece's share one
  ! and of no derivative along the expansion,
  !
  !      U = J_1 + ... + J_P,   pi_p = 1,   pi_p' = 0.
  !
  ! Returns the union of smooth maxima of the weight rho from the
  ! values of its pieces, value(p, 1 + c) the piece p's in the column c
  ! of the expansion, of order one, and the share of each piece in the
  ! union's differential, share(p, 1 + c):
  !
  !      U     = M + log( (exp(rho (J_1 - M)) + ...) / P ) / rho,
  !                                          M the largest J_p
  !      pi_p  = exp(rho (J_p - M)) / (exp(rho (J_1 - M)) + ...)
  !      along each expansion:
  !      U'    = pi_1 J_1' + ... + pi_P J_P'
  !      pi_p' = rho pi_p (J_p' - U')
  !
  ! so that dU = pi_1 dJ_1 + ... + pi_P dJ_P, and along each expansion
  ! (dU)' is the sum over the pieces of pi_p (dJ_p)' + pi_p' dJ_p
  !===================================================================!

  pure subroutine union_shares(weight, value, union, share)

    real(dp)             , intent(in)  :: weight, value(:,:)
    real(dp), allocatable, intent(out) :: union(:), share(:,:)

    real(dp), allocatable :: e(:)
    real(dp)              :: m
    integer               :: c

    allocate(union(size(value, 2)), share(size(value, 1), size(value, 2)))
    if (.not. weight > 0.0_dp) then
       union       = sum(value, dim=1)
       share       = 0.0_dp
       share(:, 1) = 1.0_dp
       return
    end if
    m = maxval(value(:, 1))
    e = exp(weight * (value(:, 1) - m))
    share(:, 1) = e / sum(e)
    union(1)    = m + log(sum(e) / real(size(value, 1), dp)) / weight
    do c = 2, size(value, 2)
       union(c)    = dot_product(share(:, 1), value(:, c))
       share(:, c) = weight * share(:, 1) * (value(:, c) - union(c))
    end do

  end subroutine union_shares

  !===================================================================!
  ! Returns the union of functionals on the solutions of their
  ! manifolds, each piece evaluated on the solution of its own: a field
  ! of the design factor, of one point and one component per column of
  ! the expansion, as at returns a functional. Invalid input: no piece,
  ! pieces of no one union (united), or a piece whose manifold has no
  ! solution among those given.
  !===================================================================!

  function union_at(pieces, solutions) result(functional)

    type(continuous_field), intent(in) :: pieces(:)
    type(discrete_field)  , intent(in) :: solutions(:)
    type(discrete_field)               :: functional

    type(discrete_field)  :: piece
    real(dp), allocatable :: value(:,:), union(:), share(:,:)
    integer               :: p, q

    if (size(pieces) == 0) error stop 'operation_field: a union has a piece at least'
    do p = 1, size(pieces)
       if (.not. (is_functional(pieces(p)) .and. pieces(p) % declaration % declared())) then
          error stop 'operation_field: the pieces evaluated are the pieces of one union'
       end if
       if (.not. pieces(p) % declaration % matches(pieces(1) % declaration)) then
          error stop 'operation_field: the pieces evaluated are the pieces of one union'
       end if
       do q = 1, size(solutions)
          if (pieces(p) % on % matches(solutions(q) % on % identity)) exit
       end do
       if (q > size(solutions)) then
          error stop 'operation_field: each piece of a union is evaluated on the solution of its manifold'
       end if
       piece = pieces(p) % at(solutions(q))
       if (p == 1) allocate(value(size(pieces), size(piece % value, 2)))
       value(p, :) = piece % value(1, :)
    end do
    call union_shares(pieces(1) % weight, value, union, share)
    functional = piece
    functional % value(1, :) = union

  end function union_at

  !===================================================================!
  ! Returns the value of a functional on a solution: the integral over
  ! the points of the support, with their measure, of the integrand
  ! evaluated on the jet at each point, or the smooth maximum. It is a
  ! field on the design factor of the support: one point, and one
  ! component per column of the expansion.
  !
  !      component   1        1 + column(d, o)
  !      name        J        'expansion d order o'
  !      value       J        the derivative of order o along d
  !
  ! A field that is not an integral is evaluated on the jet at every
  ! point, at the design the jet is expanded about: a field of the
  ! solution's support, one value per point and component. Invalid
  ! input: an integral of several components, a solution without a
  ! jet, or a field reading a derivative the rule does not store.
  !===================================================================!

  function field_at(this, solution) result(functional)

    class(continuous_field), intent(in) :: this
    type(discrete_field)   , intent(in) :: solution
    type(discrete_field)                :: functional

    real(dp), allocatable          :: total(:), gradient(:,:,:), partial(:,:)
    character(len=32), allocatable :: names(:)
    integer                        :: d, o

    if (.not. this % is_integral()) then
       functional = this % field_on_points(solution)
       return
    end if
    if (this % weight > 0.0_dp) then
       total = this % maximum_over(solution)
    else
       call functional_over(this, solution, total, gradient, partial)
    end if
    ! the constant term, of no derivative along the design
    total(1) = total(1) + this % constant_term
    allocate(names(size(total)))
    names(1) = ''
    if (allocated(this % name)) names(1) = this % name
    associate (expanded => solution % on % expansion)
      do d = 1, expanded % num_expansions()
         do o = 1, expanded % order
            write(names(1 + expanded % column(d, o)), '(a,i0,a,i0)') 'expansion ', d, ' order ', o
         end do
      end do
    end associate
    functional = discrete_field(solution % on % design_factor(), reshape(total, [1, size(total)]), names)

  end function field_at

  !===================================================================!
  ! Returns each component of a field that is not an integral evaluated
  ! on one tuple a rule lays out, at a position and design: the jet of
  ! the rule's fields at one point. Where stored is given, a component
  ! that reads a slot of the tuple not stored is invalid input, as is a
  ! field that reads a design coordinate the design does not have.
  !
  !      tuple   x1  x1_t  x1_tt | x2  x2_t  x2_tt
  !      field   (x1 + x2)/2      -->  one value
  !===================================================================!

  function field_on_tuple(this, tuple, rule, position, design, stored) result(values)

    class(continuous_field), intent(in)           :: this
    real(dp)               , intent(in)           :: tuple(:)
    type(expression)       , intent(in)           :: rule
    real(dp)               , intent(in)           :: position(:)
    real(dp)               , intent(in)           :: design(:)
    logical                , intent(in), optional :: stored(:)
    real(dp), allocatable                         :: values(:)

    type(expression)      :: g
    integer , allocatable :: slot(:)
    real(dp), allocatable :: q(:), gradient(:), gd(:)
    integer               :: j, k

    allocate(values(size(this % component)), gd(size(design)))
    do j = 1, size(this % component)
       g = jet_form(this % component(j))
       if (size(design) < g % num_designs()) then
          error stop 'operation_field: the field reads a design coordinate the manifold does not have'
       end if
       call jet_slots(g, rule, slot)
       if (present(stored)) then
          if (.not. all(stored(slot))) then
             error stop 'operation_field: a field evaluated on a tuple of values reads a derivative, which the &
                  &tuple does not store'
          end if
       end if
       if (allocated(q)) deallocate(q, gradient)
       allocate(q(0:size(slot) - 1), gradient(0:size(slot) - 1))
       do k = 0, size(slot) - 1
          q(k) = tuple(slot(k))
       end do
       call g % gradient_at(q, design, values(j), gradient, position, gd)
    end do

  end function field_on_tuple

  !===================================================================!
  ! Returns a scalar field that is not an integral prepared for
  ! evaluation on the tuples a rule lays out. Invalid input: a field of
  ! more than one component.
  !===================================================================!

  function field_prepared_on(this, rule) result(prepared)

    class(continuous_field), intent(in) :: this
    type(expression)       , intent(in) :: rule
    type(tuple_evaluation)              :: prepared

    if (size(this % component) /= 1) error stop 'operation_field: a field prepared on tuples is scalar'
    prepared % form = jet_form(this % component(1))
    call jet_slots(prepared % form, rule, prepared % slot)
    ! its execution planned once, as the laws' are, rather than its
    ! graph interpreted at every point
    call prepared % form % prepare_execution()

  end function field_prepared_on

  !===================================================================!
  ! Returns a prepared field's value on one tuple, at a position and
  ! design, and when present its derivatives by the slots it reads,
  ! derivatives(k) by tuple(slot(k - 1)), the slots numbered from zero.
  ! Invalid input: a design without a coordinate the field reads.
  !===================================================================!

  real(dp) function tuple_evaluation_value(this, tuple, position, design, derivatives) result(value)

    class(tuple_evaluation), intent(in)            :: this
    real(dp)               , intent(in)            :: tuple(:)
    real(dp)               , intent(in)            :: position(:)
    real(dp)               , intent(in)            :: design(:)
    real(dp), allocatable  , intent(out), optional :: derivatives(:)

    real(dp), allocatable :: q(:), gradient(:), gd(:)
    integer               :: k

    if (size(design) < this % form % num_designs()) then
       error stop 'operation_field: the field reads a design coordinate the manifold does not have'
    end if
    allocate(q(0:size(this % slot) - 1), gd(size(design)))
    ! a slot the form does not depend on has derivative zero
    allocate(gradient(0:size(this % slot) - 1), source=0.0_dp)
    do k = 0, size(this % slot) - 1
       q(k) = tuple(this % slot(k))
    end do
    call this % form % gradient_at(q, design, value, gradient, position, gd)
    ! numbered from one, derivatives(k) by tuple(slot(k - 1))
    if (present(derivatives)) then
       allocate(derivatives(size(gradient)))
       derivatives(:) = gradient(:)
    end if

  end function tuple_evaluation_value

  !===================================================================!
  ! Returns a field that is not an integral, each component evaluated
  ! on the jet at every point of the solution
  !===================================================================!

  function field_on_points(this, solution) result(on_points)

    class(continuous_field), intent(in) :: this
    type(discrete_field)   , intent(in) :: solution
    type(discrete_field)                :: on_points

    type(expression)               :: g
    type(expansion)                :: expanded
    integer , allocatable          :: slot(:)
    real(dp), allocatable          :: q(:), gradient(:), gd(:), designs(:), values(:,:)
    character(len=32), allocatable :: names(:)
    integer                        :: j, p, k

    if (.not. (allocated(solution % rule) .and. allocated(solution % jet))) then
       error stop 'operation_field: a field is evaluated on the solution of a residual, which stores the jet &
            &at every point'
    end if
    expanded = solution % jet_expansion()
    designs  = expanded % values()
    allocate(values(size(solution % jet, 2), size(this % component)))
    allocate(names(size(this % component)))
    names = ''
    if (allocated(this % name)) names = this % name
    do j = 1, size(this % component)
       g = jet_form(this % component(j))
       call jet_slots(g, solution % rule, slot)
       if (size(designs) < g % num_designs()) then
          error stop 'operation_field: the field reads a design coordinate the manifold does not have'
       end if
       if (allocated(q)) deallocate(q, gradient, gd)
       allocate(q(0:size(slot) - 1), gradient(0:size(slot) - 1), gd(size(designs)))
       do p = 1, size(solution % jet, 2)
          do k = 0, size(slot) - 1
             q(k) = solution % jet(slot(k), p, 1)
          end do
          call g % gradient_at(q, designs, values(p, j), gradient, solution % on % position(p), gd)
       end do
    end do
    on_points = discrete_field(solution % on, values, names)

  end function field_on_points

  !===================================================================!
  ! Returns the ends of the support's cells along its one dimension of
  ! space, ascending, one more than the cells; none where the support
  ! has no cells of one dimension
  !===================================================================!

  pure function support_cell_ends(this) result(ends)

    class(discrete_support), intent(in) :: this
    real(dp), allocatable               :: ends(:)

    allocate(ends(0))

  end function support_cell_ends

  !===================================================================!
  ! Returns the differential of a functional on a solution: its
  ! gradient in the jet at every point, in the layout of the
  ! solution's rule, the source of the adjoint equation, and its
  ! partial in the design coordinates, in every column. density(p),
  ! when present, is the derivative of the functional in the weight of
  ! node p: the field there for an integral; for a smooth maximum the
  ! sum over i of exp(rho (f_i - m)), over rho I.
  !
  !      smooth maximum    J  = m + log(I) / rho
  !                        dJ = dI / (rho I)
  !      along d           (dJ)' = (dI)' / (rho I) - dI I' / (rho I^2)
  !===================================================================!

  subroutine field_differential(this, solution, gradient, partial, density, density_jet)

    class(continuous_field), intent(in)            :: this
    type(discrete_field)   , intent(in)            :: solution
    real(dp), allocatable  , intent(out)           :: gradient(:,:,:)
    real(dp), allocatable  , intent(out)           :: partial(:,:)
    real(dp), allocatable  , intent(out), optional :: density(:)
    real(dp), allocatable  , intent(out), optional :: density_jet(:,:)

    real(dp), allocatable :: total(:)
    real(dp)              :: m, scale
    integer               :: c

    if (this % weight > 0.0_dp) then
       if (present(density_jet)) then
          error stop 'operation_field: the density of a smooth maximum is formed in column zero alone'
       end if
       ! of the smooth maximum m + log(I) / rho: the differential of I
       ! over rho I, and along each expansion the derivative of that
       ! quotient, I's own derivative read in its value's column
       call this % maximum_parts(solution, m, total, gradient, partial, density)
       scale = 1.0_dp / (this % weight * total(1))
       if (present(density)) density = density * scale
       gradient(:, :, 0) = gradient(:, :, 0) * scale
       partial(:, 0)     = partial(:, 0) * scale
       do c = 1, ubound(gradient, 3)
          gradient(:, :, c) = gradient(:, :, c) * scale - gradient(:, :, 0) * (total(1 + c) / total(1))
          partial(:, c)     = partial(:, c) * scale - partial(:, 0) * (total(1 + c) / total(1))
       end do
       return
    end if
    call functional_over(this, solution, total, gradient, partial, density, density_jet)

  end subroutine field_differential

  !===================================================================!
  ! Returns the value of the functional in every column of the
  ! expansion, its gradient in the jet at every node or point, and its
  ! partial in each design coordinate.
  !
  !      total(c + 1)        the value in column c: the value, then for
  !                          each expansion d its derivatives of order
  !                          1 to the order
  !      gradient(:, p, c)   the gradient of the value in the jet at p,
  !                          and its derivatives along d in d's columns
  !      partial(i, c)       the partial in the design coordinate i at
  !                          fixed state, by the reverse pass, and its
  !                          derivatives along d; where the instants
  !                          are pinned, the partials in each instant
  !                          after
  !      density(p)          the field at node p, of any measure, zero
  !                          at a node of another image
  !      density_jet(p, c)   the field at node p, in every column
  !
  ! By the jet arithmetic each component of the point's tuple enters as
  ! the quantity whose k-th derivative along d is the solution's column
  ! of order k along d, the coordinates as the quantities with the
  ! seed's derivatives. The derivatives of the gradient and of the
  ! partial come from one more direction, seeded on the component or
  ! the coordinate varied.
  !
  !      direction    1 ... order        order + 1
  !      seeded by    the expansion d    a component, or a coordinate
  !
  !      coefficient(r, 2**o - 1)              order o along d
  !      coefficient(r, 2**o - 1 + 2**order)   order o along d, and
  !                                            once along the seed
  !
  ! The sum runs over the quadrature nodes where the solution stores
  ! them, each with its weight, and over the points with their measure
  ! otherwise. Over a face at an instant the measure is the point's
  ! within the face, zero off it: J = u(T)^2 / 2 is the integral of
  ! that field over the face at T. Where an expansion moves the
  ! instants, the node's weight moves with them, and each derivative is
  ! of the product. Where the points of the elements move with the
  ! design, each node's weight and position move, and the partial in
  ! the design coordinate l adds the field times the weight's rate and
  ! the measure times the field's partial in the position along the
  ! motion v of the node:
  !
  !      partial(l, 0) += f dw/ds_l + w (df/dx . v_l)
  !
  ! The field then reads no derivative along space of the state, whose
  ! rate is not formed, and the functional is not over a face at an
  ! instant. A solution retained over checkpoints alone returns the
  ! value of its residual's objective, and integrates no other
  ! functional.
  !===================================================================!

  subroutine functional_over(this, solution, total, gradient, partial, density, density_jet)

    class(continuous_field), intent(in)            :: this
    type(discrete_field)   , intent(in)            :: solution
    real(dp), allocatable  , intent(out)           :: total(:)
    real(dp), allocatable  , intent(out)           :: gradient(:,:,:)
    real(dp), allocatable  , intent(out)           :: partial(:,:)
    real(dp), allocatable  , intent(out), optional :: density(:)
    real(dp), allocatable  , intent(out), optional :: density_jet(:,:)

    real(dp), allocatable               :: q(:), g(:), gd(:), values(:), unit(:), seed(:), position(:), gx(:)
    integer , allocatable               :: slot(:)
    type(derivative_terms), allocatable :: jets(:), varied(:), nu(:), along(:), design(:)
    type(derivative_terms)              :: r, time, time_varied
    type(expansion)                     :: expanded
    real(dp)                            :: value, measure
    integer                             :: p, k, o, i, d, order, ns, nnodes, stride, first, nv, npin, l, first_space
    logical                             :: over_nodes, moving, points_move, reads_time
    real(dp)                            :: rate
    type(expression_view)               :: view
    type(expression)                    :: integrand
    type(expression), allocatable       :: steps(:)
    real(dp), allocatable               :: sums(:), window(:)
    real(dp), allocatable :: dq(:), gq(:), gqt(:), gdz(:), gdt(:)
    logical :: admitted

    if (.not. this % is_integral()) then
       error stop 'operation_field: a functional is the integral of a field over its manifold'
    end if
    if (size(this % component) /= 1) then
       error stop 'operation_field: a functional is a scalar field'
    end if
    if (this % weight > 0.0_dp) then
       error stop 'operation_field: a smooth maximum is not the integral of its field; at evaluates it'
    end if
    integrand = jet_form(this % component(1))
    if (.not. allocated(solution % rule)) then
       error stop 'operation_field: a functional is evaluated on the solution of a residual, which &
            &stores the jet at every point'
    end if
    ! a solution retained over checkpoints: the objective's value,
    ! summed by its residual segment by segment; no other functional
    if (allocated(solution % objective_value) .and. this % windowed) then
       error stop 'operation_field: a solution retained over checkpoints integrates its objective over the whole &
            &march, not over a window of time'
    end if
    if (allocated(solution % objective_value)) then
       view = expression_view(integrand)
       if (view % formula() /= solution % objective_formula) then
          error stop 'operation_field: the solution retained its stages over checkpoints alone, so the &
               &only functional it integrates is the objective of the residual that formed it'
       end if
       if (present(density)) then
          error stop 'operation_field: a solution retained its stages over checkpoints stores the value of its &
               &objective, not the field at its nodes'
       end if
       total = solution % objective_value
       allocate(gradient(0, 0, 0), partial(0, 0))
       return
    end if
    if (.not. (allocated(solution % jet) .or. allocated(solution % node_jet))) then
       error stop 'operation_field: a functional is evaluated on the solution of a residual, which &
            &stores the jet at every point'
    end if
    ! over the quadrature nodes of the solution when it stores them,
    ! the families' own rule, their jets in the columns of the
    ! support's expansion; over the points with their measure
    ! otherwise
    over_nodes = allocated(solution % node_weight)
    ! over a window of time: each node's weight within it, of a march
    ! whose instants and points stay
    if (this % windowed) then
       if (.not. over_nodes) then
          error stop 'operation_field: a functional over a window of time is integrated over the nodes of a march'
       end if
       if (present(density) .or. present(density_jet)) then
          error stop 'operation_field: a functional over a window of time gives no density at the nodes'
       end if
       if (allocated(solution % node_weight_derivative) .or. allocated(solution % node_instant) .or. &
            & allocated(solution % node_weight_rate)) then
          error stop 'operation_field: a functional over a window of time is of a march whose instants and points &
               &do not move'
       end if
       window = windowed_weights(solution, this % window_from, this % window_to)
    end if
    if (over_nodes) then
       stride   = size(solution % node_jet, 1)
       nnodes   = size(solution % node_weight)
       expanded = solution % on % expansion
    else
       stride   = size(solution % jet, 1)
       nnodes   = size(solution % jet, 2)
       expanded = solution % jet_expansion()
    end if
    order  = expanded % order
    values = expanded % values()
    if (size(values) < integrand % num_designs()) then
       error stop 'operation_field: the functional reads a design coordinate the manifold does not have'
    end if
    if (over_nodes .and. allocated(solution % node_rule)) then
       call jet_slots(integrand, solution % node_rule, slot)
    else
       call jet_slots(integrand, solution % rule, slot)
    end if
    ns = size(slot)
    allocate(q(0:ns - 1), g(0:ns - 1), gd(size(values)), jets(0:ns - 1), varied(0:ns - 1))
    allocate(dq(0:ns - 1), gq(0:ns - 1), gqt(0:ns - 1), gdz(size(values)), gdt(size(values)))
    allocate(nu(size(values)), along(size(values)), design(size(values)))
    allocate(gradient(stride, nnodes, 0:expanded % num_columns() - 1), source=0.0_dp)
    ! the partial in each design coordinate, and where the instants are
    ! pinned, after them in each instant: the node weights' derivatives
    ! in it times the field
    nv   = size(values)
    npin = 0
    if (over_nodes .and. this % integrated_part /= TIME_FACE) then
       if (allocated(solution % node_instant)) npin = solution % pinned_instants
    end if
    ! where the points of the elements move with the design, the
    ! field's gradient in the position, of which the coordinates along
    ! space begin at first_space
    points_move = over_nodes .and. allocated(solution % node_weight_rate)
    if (points_move) then
       if (this % integrated_part == TIME_FACE) then
          error stop 'operation_field: where the points move with the design, a functional is integrated over the &
               &manifold or its region, not over a face at an instant'
       end if
       first_space = size(solution % node_position, 1) - size(solution % node_position_rate, 1) + 1
       if (integrand % total_order_from(first_space) > 0) then
          error stop 'operation_field: where the points move with the design, a functional reads no derivative &
               &along space of the state'
       end if
       allocate(gx(size(solution % node_position, 1)))
    end if
    ! the gradient in the position where the integrand reads the time
    ! at nodes whose times move with the instants or are pinned
    if (.not. allocated(gx) .and. over_nodes .and. integrand % num_position_coordinates() > 0) then
       if (allocated(solution % node_time_instant)) allocate(gx(size(solution % node_position, 1)))
    end if
    allocate(total(expanded % num_columns()), partial(nv + npin, 0:expanded % num_columns() - 1), source=0.0_dp)
    allocate(unit(order), source=0.0_dp)
    if (order > 0) unit(1) = 1.0_dp
    if (present(density)) allocate(density(nnodes), source=0.0_dp)
    if (present(density_jet)) allocate(density_jet(nnodes, 0:expanded % num_columns() - 1), source=0.0_dp)

    ! a step that reads the design: the sum cut at the roots of its
    ! argument in each cell, and the derivative of that sum
    steps = integrand % design_step_arguments()
    if (size(steps) > 0) then
       if (this % windowed) then
          error stop 'operation_field: a step that reads the design is integrated over the whole manifold, not &
               &over a window of time'
       end if
       call cut_sum()
       return
    end if

    do p = 1, nnodes
       if (over_nodes) then
          if (solution % node_image(p) /= this_image()) cycle
          measure  = solution % node_weight(p)
          if (this % windowed) measure = window(p)
          position = solution % node_position(:, p)
          if (this % integrated_part == TIME_FACE) measure = face_weight(solution, p, this % integrated_time)
       else
          measure  = solution % on % measure(p)
          position = solution % on % position(p)
          if (this % integrated_part == TIME_FACE) measure = solution % on % measure_on_face(p, this % integrated_time)
       end if
       ! where the expansion moves the instants the node's weight moves
       ! with them, and each derivative is of the product
       moving = .false.
       if (over_nodes .and. this % integrated_part /= TIME_FACE) moving = allocated(solution % node_weight_derivative)
       ! an integrand that reads the time, at nodes whose times move
       ! with the instants or whose instants are pinned: its partial in
       ! the time enters with each node's time
       reads_time = .false.
       if (over_nodes .and. this % integrated_part /= TIME_FACE) then
          reads_time = integrand % num_position_coordinates() > 0 .and. allocated(solution % node_time_instant)
       end if
       if (measure == 0.0_dp .and. .not. (present(density) .or. present(density_jet) .or. moving .or. npin > 0)) cycle
       ! the value, its gradient in the jet and in the design, and where
       ! the points move, in the position
       do k = 0, ns - 1
          q(k) = jet_of(slot(k), p, 0)
       end do
       call integrand % gradient_at(q, values, value, g, position, gd, gx)
       if (present(density)) density(p) = value
       if (present(density_jet)) density_jet(p, 0) = value
       if (measure == 0.0_dp .and. .not. (present(density_jet) .or. moving .or. npin > 0)) cycle
       total(1) = total(1) + measure * value
       do k = 0, ns - 1
          gradient(slot(k), p, 0) = gradient(slot(k), p, 0) + measure * g(k)
       end do
       partial(1:nv, 0) = partial(1:nv, 0) + measure * gd
       if (points_move) partial(1:nv, 0) = partial(1:nv, 0) + value * solution % node_weight_rate(p, :) &
            & + measure * matmul(gx(first_space:), solution % node_position_rate(:, p, :))
       if (npin > 0) then
          do l = 1, size(solution % node_instant, 1)
             if (solution % node_instant(l, p) < 1) cycle
             partial(nv + solution % node_instant(l, p), 0) = partial(nv + solution % node_instant(l, p), 0) &
                  & + value * solution % node_instant_weight(l, p, 0)
          end do
          ! the integrand's partial in the time, the node's time a share
          ! of each of its instants
          if (reads_time) then
             do l = 1, 2
                if (solution % node_time_instant(l, p) < 1) cycle
                partial(nv + solution % node_time_instant(l, p), 0) = partial(nv + solution % node_time_instant(l, p), 0) &
                     & + measure * gx(1) * solution % node_time_share(l, p)
             end do
          end if
       end if
       if (order == 0) cycle
       ! along each expansion d, whose columns begin at first: the jets
       ! over the order's directions, and over one more, the last,
       ! seeded on a component or on a coordinate
       do d = 1, expanded % num_expansions()
          seed  = expanded % seed(d)
          first = expanded % column(d, 1)
          do i = 1, size(values)
             nu(i)    = symmetric_terms(values(i), seed(i) * unit, order)
             along(i) = symmetric_terms(values(i), seed(i) * unit, order + 1)
          end do
          do k = 0, ns - 1
             jets(k)   = symmetric_terms(q(k), [(jet_of(slot(k), p, first + o - 1), o = 1, order)], order)
             varied(k) = symmetric_terms(q(k), [(jet_of(slot(k), p, first + o - 1), o = 1, order)], order + 1)
          end do
          ! the node's time along d, which moves where the instants do
          if (reads_time) then
             rate = 0.0_dp
             if (allocated(solution % node_time_rate)) rate = solution % node_time_rate(p, d)
             time        = symmetric_terms(position(1), [rate, (0.0_dp, o = 2, order)], order)
             time_varied = symmetric_terms(position(1), [rate, (0.0_dp, o = 2, order)], order + 1)
             r = integrand % at_instant(jets, nu, position, time_jet=time)
          else
             r = integrand % at_instant(jets, nu, position)
          end if
          if (present(density_jet)) then
             do o = 1, order
                density_jet(p, first + o - 1) = coefficient(r, 2**o - 1)
             end do
          end if
          ! the instants' partials along d: the derivatives of the
          ! weight's derivative in the instant times those of the field
          if (npin > 0) then
             do l = 1, size(solution % node_instant, 1)
                if (solution % node_instant(l, p) < 1) cycle
                partial(nv + solution % node_instant(l, p), first:first + order - 1) = &
                     & partial(nv + solution % node_instant(l, p), first:first + order - 1) + leibniz( &
                     & [solution % node_instant_weight(l, p, 0), &
                     &  solution % node_instant_weight(l, p, first:first + order - 1)], &
                     & [value, (coefficient(r, 2**o - 1), o = 1, order)])
             end do
             call pinned_time_partial()
          end if
          if (moving) then
             total(first + 1:first + order) = total(first + 1:first + order) + weighted(value, r, 0)
          else
             do o = 1, order
                total(first + o) = total(first + o) + measure * coefficient(r, 2**o - 1)
             end do
          end if
          ! at order one, without moving instants and without a time
          ! read along d, the partials in every design coordinate and
          ! every component and their derivatives along d from one pass
          ! (tangent_gradient_at), where the integrand admits it
          if (order == 1 .and. .not. moving .and. .not. reads_time) then
             do k = 0, ns - 1
                dq(k) = jet_of(slot(k), p, first)
             end do
             call integrand % tangent_gradient_at(q, dq, values, seed, gq, gdz, gqt, gdt, position, admitted)
             if (admitted) then
                partial(1:nv, first) = partial(1:nv, first) + measure * gdt(1:nv)
                do k = 0, ns - 1
                   gradient(slot(k), p, first) = gradient(slot(k), p, first) + measure * gqt(k)
                end do
                cycle
             end if
          end if
          do i = 1, size(values)
             design = along
             call design(i) % set_coefficient(2**order, 1.0_dp)
             if (reads_time) then
                r = integrand % at_instant(varied, design, position, time_jet=time_varied)
             else
                r = integrand % at_instant(varied, design, position)
             end if
             if (moving) then
                partial(i, first:first + order - 1) = partial(i, first:first + order - 1) &
                     & + weighted(gd(i), r, 2**order)
                cycle
             end if
             do o = 1, order
                partial(i, first + o - 1) = partial(i, first + o - 1) + measure * coefficient(r, 2**o - 1 + 2**order)
             end do
          end do
          do k = 0, ns - 1
             call varied(k) % set_coefficient(2**order, 1.0_dp)
             if (reads_time) then
                r = integrand % at_instant(varied, along, position, time_jet=time_varied)
             else
                r = integrand % at_instant(varied, along, position)
             end if
             call varied(k) % set_coefficient(2**order, 0.0_dp)
             if (moving) then
                gradient(slot(k), p, first:first + order - 1) = gradient(slot(k), p, first:first + order - 1) &
                     & + weighted(g(k), r, 2**order)
                cycle
             end if
             do o = 1, order
                gradient(slot(k), p, first + o - 1) = gradient(slot(k), p, first + o - 1) &
                     & + measure * coefficient(r, 2**o - 1 + 2**order)
             end do
          end do
       end do
    end do
    ! the sums over the owned nodes, summed over the images once: each
    ! array one value of its own width on a member every image names
    if (over_nodes .and. solution % nodes_divided) then
       call solution % over_images % co_sum([total], into=total, proportions=[1.0_dp])
       sums = [gradient]
       call solution % over_images % co_sum([gradient], into=sums, proportions=[1.0_dp])
       gradient = reshape(sums, shape(gradient))
       sums = [partial]
       call solution % over_images % co_sum([partial], into=sums, proportions=[1.0_dp])
       partial = reshape(sums, shape(partial))
    end if

  contains

    !-----------------------------------------------------------------!
    ! Sums a functional whose integrand has steps that read the design,
    ! on a manifold of one dimension of space. In each cell the cell's
    ! rule is mapped onto each interval between the roots of the
    ! steps' arguments that lie in it, so that each step is constant on
    ! each interval and the sum is exact where the rule is. Its partial
    ! in the design is the derivative of that sum, the roots moving
    ! with the design, xi*' = -g_s / g_xi, and each step constant
    ! within its interval; its terms at the roots are the coarea
    ! formula of the steps' derivatives,
    !
    !      d/ds int F H(g) = int F_s H(g) + sum over the roots of
    !                        F g_s / |g_xi|
    !
    ! A root lies in the cell over whose ends H(g) changes, so that a
    ! root at the end two cells share is counted once.
    !-----------------------------------------------------------------!

    subroutine cut_sum()

      real(dp), allocatable :: cells(:), ends(:), ends_rate(:,:), at(:), fd(:), fx(:), root_rate(:)
      real(dp)              :: a, b, x, xhat, width, f, share, root
      integer               :: space, c, j, m, n_ends
      logical               :: found

      ! the setups of the cut: one dimension of space, an integrand of
      ! the coordinates and the design, to the first order, on points
      ! that do not move with the design
      cells = solution % on % cell_ends()
      if (size(cells) < 2) then
         error stop 'operation_field: a step that reads the design is integrated on a manifold of one dimension of &
              &space, where its level sets are points'
      end if
      if (integrand % reads_state()) then
         error stop 'operation_field: the integrand of a step that reads the design reads the coordinates and the &
              &design alone'
      end if
      if (order > 0) then
         error stop 'operation_field: a step that reads the design is differentiated to the first order, under an &
              &expansion of order zero'
      end if
      if (points_move .or. npin > 0) then
         error stop 'operation_field: a step that reads the design is integrated on points and instants that do not &
              &move with the design'
      end if
      if (over_nodes) then
         if (allocated(solution % node_weight_derivative)) then
            error stop 'operation_field: a step that reads the design is integrated on instants that do not move'
         end if
      end if
      if (this % integrated_part == TIME_FACE) then
         error stop 'operation_field: a step that reads the design is integrated over the manifold or its region'
      end if
      if (present(density) .or. present(density_jet)) then
         error stop 'operation_field: a step that reads the design has no density at the nodes; its integral is cut'
      end if
      allocate(fd(nv), root_rate(nv))

      do p = 1, nnodes

         ! the node's weight and position, and its cell
         if (over_nodes) then
            if (solution % node_image(p) /= this_image()) cycle
            measure  = solution % node_weight(p)
            position = solution % node_position(:, p)
         else
            measure  = solution % on % measure(p)
            position = solution % on % position(p)
         end if
         if (measure == 0.0_dp) cycle
         space = size(position)
         if (.not. allocated(fx)) allocate(fx(space))
         x     = position(space)
         c     = containing_cell(cells, x)
         a     = cells(c)
         b     = cells(c + 1)
         xhat  = (x - a) / (b - a)
         share = measure / (b - a)

         ! the cell's ends and the roots within it, ascending, each with
         ! its rate in the design
         ends = [a]
         if (allocated(ends_rate)) deallocate(ends_rate)
         allocate(ends_rate(nv, size(steps) + 2), source=0.0_dp)
         n_ends = 1
         do j = 1, size(steps)
            call root_in_cell(steps(j), a, b, root, root_rate, found)
            if (.not. found) cycle
            m = n_ends
            do while (m > 1)
               if (ends(m) <= root) exit
               m = m - 1
            end do
            ends = [ends(1:m), root, ends(m + 1:n_ends)]
            ends_rate(:, m + 2:n_ends + 1) = ends_rate(:, m + 1:n_ends)
            ends_rate(:, m + 1) = root_rate
            n_ends = n_ends + 1
         end do
         ends = [ends, b]
         ends_rate(:, n_ends + 1) = 0.0_dp
         n_ends = n_ends + 1

         ! the rule mapped onto each interval, its value and its
         ! derivative in the design
         do m = 1, n_ends - 1
            width = ends(m + 1) - ends(m)
            at = position
            at(space) = ends(m) + xhat * width
            call integrand % gradient_at(q, values, f, g, at, fd, fx)
            total(1) = total(1) + share * width * f
            partial(1:nv, 0) = partial(1:nv, 0) + share * ((ends_rate(:, m + 1) - ends_rate(:, m)) * f &
                 & + width * (fd + fx(space) * (ends_rate(:, m) + xhat * (ends_rate(:, m + 1) - ends_rate(:, m)))))
         end do

      end do

      ! the sums over the owned nodes, summed over the images once
      if (over_nodes .and. solution % nodes_divided) then
         call solution % over_images % co_sum([total], into=total, proportions=[1.0_dp])
         sums = [partial]
         call solution % over_images % co_sum([partial], into=sums, proportions=[1.0_dp])
         partial = reshape(sums, shape(partial))
      end if

    end subroutine cut_sum

    !-----------------------------------------------------------------!
    ! Returns the cell that contains the position x along space, from
    ! the cells' ascending ends, by bisection
    !-----------------------------------------------------------------!

    pure integer function containing_cell(cells, x) result(c)

      real(dp), intent(in) :: cells(:), x

      integer :: low, high, middle

      low  = 1
      high = size(cells) - 1
      do while (low < high)
         middle = (low + high + 1) / 2
         if (cells(middle) <= x) then
            low = middle
         else
            high = middle - 1
         end if
      end do
      c = low

    end function containing_cell

    !-----------------------------------------------------------------!
    ! Returns the root of a step's argument g within the cell [a, b]
    ! at the node's other coordinates, where H(g) changes over the
    ! cell's ends, and its rate in the design, -g_s / g_xi: Newton's
    ! steps on g confined to the bracket, a bisection where a step
    ! leaves it, to the resolution of the arithmetic
    !-----------------------------------------------------------------!

    subroutine root_in_cell(argument, a, b, root, rate, found)

      type(expression), intent(in)  :: argument
      real(dp)        , intent(in)  :: a, b
      real(dp)        , intent(out) :: root, rate(:)
      logical         , intent(out) :: found

      real(dp), allocatable :: here(:), slope(:), none(:)
      real(dp)              :: low, high, g_low, g_high, g_here, next
      integer               :: space

      ! the argument at the cell's ends
      space = size(position)
      allocate(slope(space), none(0:ns - 1))
      here = position
      here(space) = a
      call argument % gradient_at(q, values, g_low, none, here, rate, slope)
      here(space) = b
      call argument % gradient_at(q, values, g_high, none, here, rate, slope)
      found = (g_low >= 0.0_dp) .neqv. (g_high >= 0.0_dp)
      if (.not. found) return

      ! the root, from the secant of the ends
      low  = a
      high = b
      root = a
      if (g_low /= 0.0_dp) then
         root = a - g_low * (b - a) / (g_high - g_low)
         do
            here(space) = root
            call argument % gradient_at(q, values, g_here, none, here, rate, slope)
            if (g_here == 0.0_dp) exit
            if ((g_here >= 0.0_dp) .eqv. (g_low >= 0.0_dp)) then
               low = root
            else
               high = root
            end if
            if (high - low <= 2.0_dp * epsilon(1.0_dp) * max(abs(low), abs(high))) exit
            next = 0.5_dp * (low + high)
            if (slope(space) /= 0.0_dp) next = root - g_here / slope(space)
            if (.not. (next > low .and. next < high)) next = 0.5_dp * (low + high)
            if (next == root) exit
            root = next
         end do
      end if

      ! its rate in the design
      here(space) = root
      call argument % gradient_at(q, values, g_here, none, here, rate, slope)
      if (slope(space) == 0.0_dp) then
         error stop 'operation_field: a step that reads the design has a root of zero slope along space, where its &
              &level set is not a point'
      end if
      rate = -rate / slope(space)

    end subroutine root_in_cell

    !-----------------------------------------------------------------!
    ! Returns the jet at a node or a point, in the column c
    !-----------------------------------------------------------------!

    pure real(dp) function jet_of(row, n, c)

      integer, intent(in) :: row, n, c

      if (over_nodes) then
         jet_of = solution % node_jet(row, n, c + 1)
      else
         jet_of = solution % jet(row, n, c + 1)
      end if

    end function jet_of

    !-----------------------------------------------------------------!
    ! Adds to the partials in the pinned instants the derivatives of
    ! orders 1 to the order, along the expansion whose columns begin at
    ! first, of node p's weight times the integrand's partial in the
    ! time, times the share of each instant in the node's time
    !
    !      d^o ( w_p dF/dt (t_p) ) dt_p/dt_a
    !-----------------------------------------------------------------!

    subroutine pinned_time_partial()

      type(derivative_terms) :: seeded, rt
      real(dp)               :: derivatives(order)
      integer                :: l, o

      if (.not. reads_time) return
      seeded = time_varied
      call seeded % set_coefficient(2**order, 1.0_dp)
      rt = integrand % at_instant(varied, along, position, time_jet=seeded)
      if (moving) then
         derivatives = weighted(gx(1), rt, 2**order)
      else
         derivatives = [(measure * coefficient(rt, 2**o - 1 + 2**order), o = 1, order)]
      end if
      do l = 1, 2
         if (solution % node_time_instant(l, p) < 1) cycle
         partial(nv + solution % node_time_instant(l, p), first:first + order - 1) = &
              & partial(nv + solution % node_time_instant(l, p), first:first + order - 1) &
              & + solution % node_time_share(l, p) * derivatives
      end do

    end subroutine pinned_time_partial

    !-----------------------------------------------------------------!
    ! Returns the derivatives of orders 1 to the order, along the
    ! expansion whose columns begin at first, of node p's weight times
    ! the quantity of value base whose k-th derivative is the
    ! coefficient of r on the first k directions with the subset shift
    !-----------------------------------------------------------------!

    function weighted(base, r, shift) result(derivatives)

      real(dp)              , intent(in) :: base
      type(derivative_terms), intent(in) :: r
      integer               , intent(in) :: shift
      real(dp)                           :: derivatives(order)

      integer :: o

      derivatives = leibniz([measure, solution % node_weight_derivative(p, first:first + order - 1)], &
           & [base, (coefficient(r, 2**o - 1 + shift), o = 1, order)])

    end function weighted

    !-----------------------------------------------------------------!
    ! Returns the derivatives of orders 1 to the order of the product
    ! of two quantities whose derivatives of orders 0 to the order are
    ! w and f: the Leibniz sum, the parts of the product of the two
    ! seeded symmetrically on o directions, summed
    !
    !      (w f)^(o) = C(o, 0) w(0) f(o) + C(o, 1) w(1) f(o - 1) + ...
    !                + C(o, o) w(o) f(0)
    !-----------------------------------------------------------------!

    pure function leibniz(w, f) result(derivatives)

      real(dp), intent(in) :: w(0:), f(0:)
      real(dp)             :: derivatives(order)

      integer :: o

      derivatives = [(sum(leibniz_parts(symmetric_terms(w(0), w(1:o), o), symmetric_terms(f(0), f(1:o), o))), &
           & o = 1, order)]

    end function leibniz

  end subroutine functional_over

  !===================================================================!
  ! Returns the smooth maximum on a solution in every column of the
  ! expansion of order one: m the largest component at the nodes, or
  ! at the points, of nonzero measure; I the integral of the sum of
  ! exp(rho (f_i - m)), in every column; the value m + log(I) / rho and
  ! its derivative along each expansion I' / (rho I)
  !===================================================================!

  function maximum_over(this, solution) result(total)

    class(continuous_field), intent(in) :: this
    type(discrete_field)   , intent(in) :: solution
    real(dp), allocatable               :: total(:)

    real(dp), allocatable :: gradient(:,:,:), partial(:,:)
    real(dp)              :: m

    call this % maximum_parts(solution, m, total, gradient, partial)
    total(2:) = total(2:) / (this % weight * total(1))
    total(1)  = m + log(total(1)) / this % weight

  end function maximum_over

  !===================================================================!
  ! Returns the peak of a smooth maximum on a solution: the largest of
  ! its components at the nodes, or at the points, of nonzero measure,
  ! which the smooth maximum approaches from below as its weight grows
  !===================================================================!

  function maximum_peak(this, solution) result(m)

    class(continuous_field), intent(in) :: this
    type(discrete_field)   , intent(in) :: solution
    real(dp)                            :: m

    real(dp), allocatable :: total(:), gradient(:,:,:), partial(:,:)

    if (.not. this % weight > 0.0_dp) error stop 'operation_field: a peak is of a smooth maximum'
    call this % maximum_parts(solution, m, total, gradient, partial)

  end function maximum_peak

  !===================================================================!
  ! Returns the largest component m, and the integral I of the shifted
  ! exponentials with its differential, in every column; density, the
  ! shifted exponentials at the nodes. The largest is taken over the
  ! images.
  !===================================================================!

  subroutine maximum_parts(this, solution, m, total, gradient, partial, density)

    class(continuous_field), intent(in)            :: this
    type(discrete_field)   , intent(in)            :: solution
    real(dp)               , intent(out)           :: m
    real(dp), allocatable  , intent(out)           :: total(:), gradient(:,:,:), partial(:,:)
    real(dp), allocatable  , intent(out), optional :: density(:)

    type(continuous_field) :: shifted
    type(expression)       :: summed, g
    real(dp), allocatable  :: q(:), w(:), values(:), gd(:), position(:), window(:)
    integer , allocatable  :: slot(:)
    real(dp)               :: value, measure, volume, reduced(1)
    integer                :: i, p, k, nnodes
    logical                :: over_nodes

    if (solution % on % expansion % order > 1) then
       error stop 'operation_field: a smooth maximum is evaluated along the design to the first order'
    end if
    if (allocated(solution % node_weight_derivative) .or. allocated(solution % node_instant)) then
       error stop 'operation_field: a smooth maximum is evaluated where the instants are neither moved nor pinned'
    end if
    if (.not. (allocated(solution % rule) .and. (allocated(solution % jet) .or. allocated(solution % node_jet)))) then
       error stop 'operation_field: a smooth maximum is evaluated on the solution of a residual, which stores &
            &the jet at every point'
    end if
    ! the largest component, at the nodes of the families' rule or at
    ! the points
    over_nodes = allocated(solution % node_weight)
    if (over_nodes) then
       nnodes = size(solution % node_weight)
    else
       nnodes = size(solution % jet, 2)
    end if
    ! over a window of time, the largest within it and its measure
    if (this % windowed) then
       if (.not. over_nodes) then
          error stop 'operation_field: a smooth maximum over a window of time is over the nodes of a march'
       end if
       window = windowed_weights(solution, this % window_from, this % window_to)
    end if
    values = solution % on % expansion % values()
    m      = -huge(1.0_dp)
    volume = 0.0_dp
    do i = 1, size(this % component)
       g = jet_form(this % component(i))
       if (over_nodes .and. allocated(solution % node_rule)) then
          call jet_slots(g, solution % node_rule, slot)
       else
          call jet_slots(g, solution % rule, slot)
       end if
       if (allocated(q)) deallocate(q, w, gd)
       allocate(q(0:size(slot) - 1), w(0:size(slot) - 1), gd(size(values)))
       do p = 1, nnodes
          if (over_nodes) then
             if (solution % node_image(p) /= this_image()) cycle
             measure  = solution % node_weight(p)
             if (this % windowed) measure = window(p)
             position = solution % node_position(:, p)
             if (this % integrated_part == TIME_FACE) measure = face_weight(solution, p, this % integrated_time)
             do k = 0, size(slot) - 1
                q(k) = solution % node_jet(slot(k), p, 1)
             end do
          else
             measure  = solution % on % measure(p)
             position = solution % on % position(p)
             if (this % integrated_part == TIME_FACE) measure = solution % on % measure_on_face(p, this % integrated_time)
             do k = 0, size(slot) - 1
                q(k) = solution % jet(slot(k), p, 1)
             end do
          end if
          if (measure == 0.0_dp) cycle
          if (i == 1) volume = volume + measure
          call g % gradient_at(q, values, value, w, position, gd)
          m = max(m, value)
       end do
    end do
    if (over_nodes .and. solution % nodes_divided) then
       call solution % over_images % co_max([m], into=reduced)
       m = reduced(1)
       call solution % over_images % co_sum([volume], into=reduced, proportions=[1.0_dp])
       volume = reduced(1)
    end if

    ! the integral of the shifted exponentials, and the logarithm
    summed = exp(this % weight * (this % component(1) - m))
    do i = 2, size(this % component)
       summed = summed + exp(this % weight * (this % component(i) - m))
    end do
    summed  = summed / (size(this % component) * volume)
    shifted = this
    shifted % weight    = 0.0_dp
    shifted % component = [summed]
    shifted % index     = [0]
    call functional_over(shifted, solution, total, gradient, partial, density)

  end subroutine maximum_parts

  !===================================================================!
  ! Returns the expansion a field's jet is along: the support's, to
  ! the order the jet stores; for the derivative along one expansion,
  ! that expansion alone, from the derivative's own column on
  !===================================================================!

  function jet_expansion(this) result(expanded)

    class(discrete_field), intent(in) :: this
    type(expansion)                  :: expanded

    real(dp), allocatable :: seed(:)

    expanded = this % on % expansion
    if (this % along /= 0) then
       seed = expanded % seed(this % along)
       expanded % along = reshape(seed, [size(seed), 1])
    end if
    expanded % order = (size(this % jet, 3) - 1) / max(1, expanded % num_expansions())

  end function jet_expansion

  !===================================================================!
  ! Copies the quadrature nodes of a solution, and the objective a
  ! solution retained over checkpoints stores, to a field read from it
  !===================================================================!

  subroutine nodes_copied(from, to)

    type(discrete_field), intent(in)    :: from
    type(discrete_field), intent(inout) :: to

    if (allocated(from % node_weight)) then
       to % node_jet      = from % node_jet
       if (allocated(from % node_rule)) to % node_rule = from % node_rule
       to % node_weight   = from % node_weight
       if (allocated(from % step_node)) then
          to % step_node    = from % step_node
          to % step_group   = from % step_group
          to % step_measure = from % step_measure
          to % step_from    = from % step_from
          to % step_to      = from % step_to
          to % step_volume  = from % step_volume
          to % step_staged  = from % step_staged
       end if
       if (allocated(from % node_weight_derivative)) to % node_weight_derivative = from % node_weight_derivative
       if (allocated(from % node_instant)) then
          to % node_instant        = from % node_instant
          to % node_instant_weight = from % node_instant_weight
          to % pinned_instants     = from % pinned_instants
       end if
       if (allocated(from % node_time_instant)) then
          to % node_time_instant = from % node_time_instant
          to % node_time_share   = from % node_time_share
       end if
       if (allocated(from % node_time_rate)) to % node_time_rate = from % node_time_rate
       if (allocated(from % node_weight_rate)) then
          to % node_weight_rate   = from % node_weight_rate
          to % node_position_rate = from % node_position_rate
       end if
       to % node_position    = from % node_position
       to % node_face_weight = from % node_face_weight
       to % node_image       = from % node_image
       to % nodes_divided    = from % nodes_divided
       to % over_images      = from % over_images
    end if
    if (allocated(from % objective_value)) then
       to % objective_value   = from % objective_value
       to % objective_formula = from % objective_formula
    end if

  end subroutine nodes_copied

  !===================================================================!
  ! Returns the weight of node p within the face at the instant given:
  ! its weight within the face of its own instant where its time is
  ! the instant, to a relative 1e-12, zero elsewhere
  !===================================================================!

  pure real(dp) function face_weight(solution, p, time)

    type(discrete_field), intent(in) :: solution
    integer             , intent(in) :: p
    real(dp)            , intent(in) :: time

    face_weight = 0.0_dp
    if (abs(solution % node_position(1, p) - time) <= 1.0e-12_dp * max(1.0_dp, abs(time))) then
       face_weight = solution % node_face_weight(p)
    end if

  end function face_weight

  !===================================================================!
  ! Returns the weight of every node within the window of time from a
  ! to b: each step's share of the node's weight where the step lies
  ! within the window, none where it lies outside, and where an end
  ! cuts the step, its rule's interpolant integrated over the part
  ! within, the share of instant j the integral of its Lagrange
  ! polynomial l_j over the instants the rule weighs, times the cell's
  ! volume. The shares sum to the node weights over a window of the
  ! whole march, and move continuously with the ends.
  !
  !      the step [t0, t1]   within         h w_j V
  !                          outside        0
  !                          cut at a, b    V int_max(a,t0)^min(b,t1) l_j(t) dt
  !
  ! A step by stages an end cuts stops the program: its stages have no
  ! interpolant across the step.
  !===================================================================!

  function windowed_weights(solution, a, b) result(weights)

    type(discrete_field), intent(in) :: solution
    real(dp)            , intent(in) :: a, b
    real(dp), allocatable            :: weights(:)

    integer , allocatable :: first(:), member(:), place(:)
    logical , allocatable :: cut(:)
    real(dp), allocatable :: u(:), integral_cut(:), integral_whole(:)
    real(dp)              :: lo, hi, h, scale
    integer               :: i, j, g, ng, n

    if (.not. allocated(solution % step_node)) then
       error stop 'operation_field: a functional over a window of time is integrated on the solution of a march, &
            &which keeps its steps'' shares of the nodes'' weights'
    end if
    allocate(weights(size(solution % node_weight)), source=0.0_dp)

    ! the shares of each step and cell, in order, and which an end cuts
    ng = maxval([0, solution % step_group])
    allocate(first(ng + 1), source=0)
    do i = 1, size(solution % step_node)
       first(solution % step_group(i) + 1) = first(solution % step_group(i) + 1) + 1
    end do
    first(1) = 1
    do g = 1, ng
       first(g + 1) = first(g + 1) + first(g)
    end do
    allocate(member(size(solution % step_node)), place(ng), cut(ng))
    place = first(1:ng)
    cut   = .false.
    do i = 1, size(solution % step_node)
       g = solution % step_group(i)
       member(place(g)) = i
       place(g) = place(g) + 1
    end do

    do i = 1, size(solution % step_node)
       lo = max(a, solution % step_from(i))
       hi = min(b, solution % step_to(i))
       if (.not. hi > lo) cycle
       if (lo == solution % step_from(i) .and. hi == solution % step_to(i)) then
          weights(solution % step_node(i)) = weights(solution % step_node(i)) + solution % step_measure(i)
          cycle
       end if
       if (solution % step_staged(i)) then
          error stop 'operation_field: an end of a window of time falls within a step by stages, whose stages have &
               &no interpolant across the step; put the end at an instant'
       end if
       cut(solution % step_group(i)) = .true.
    end do

    ! each step an end cuts: its rule's interpolant over the part
    ! within, in the step's own coordinate u = (t - t0) / h
    do g = 1, ng
       if (.not. cut(g)) cycle
       n  = first(g + 1) - first(g)
       i  = member(first(g))
       h  = solution % step_to(i) - solution % step_from(i)
       lo = (max(a, solution % step_from(i)) - solution % step_from(i)) / h
       hi = (min(b, solution % step_to(i)) - solution % step_from(i)) / h
       u  = [((solution % node_position(1, solution % step_node(member(j))) - solution % step_from(i)) / h, &
            & j = first(g), first(g + 1) - 1)]
       integral_cut   = lagrange_integrals(u, lo, hi)
       integral_whole = lagrange_integrals(u, 0.0_dp, 1.0_dp)
       ! the rule interpolatory on the instants it weighs: its shares
       ! the integrals of their polynomials over the whole step
       scale = maxval(abs([(solution % step_measure(member(j)), j = first(g), first(g + 1) - 1)]))
       do j = 1, n
          i = member(first(g) + j - 1)
          if (abs(h * solution % step_volume(i) * integral_whole(j) - solution % step_measure(i)) > &
               & 1.0e-9_dp * scale) then
             error stop 'operation_field: a window of time cuts a step whose rule is not the interpolant of the &
                  &instants it weighs; put the end at an instant'
          end if
          weights(solution % step_node(i)) = weights(solution % step_node(i)) + &
               & h * solution % step_volume(i) * integral_cut(j)
       end do
    end do

  end function windowed_weights

  !===================================================================!
  ! Returns the integral from lo to hi of each Lagrange polynomial of
  ! the nodes u, l_j(u_k) = 1 where k = j and 0 elsewhere: each
  ! polynomial's coefficients multiplied out, then integrated term by
  ! term
  !
  !      l_j(u) = prod_(k /= j) (u - u_k) / (u_j - u_k)
  !===================================================================!

  pure function lagrange_integrals(u, lo, hi) result(integrals)

    real(dp), intent(in)  :: u(:), lo, hi
    real(dp), allocatable :: integrals(:)

    real(dp), allocatable :: c(:)
    integer               :: j, k, m, n

    n = size(u)
    allocate(integrals(n), c(0:n - 1))
    do j = 1, n
       c    = 0.0_dp
       c(0) = 1.0_dp
       m    = 0
       do k = 1, n
          if (k == j) cycle
          ! times (u - u_k) / (u_j - u_k)
          m = m + 1
          c(1:m) = c(0:m - 1) - u(k) * c(1:m)
          c(0)   = -u(k) * c(0)
          c(0:m) = c(0:m) / (u(j) - u(k))
       end do
       integrals(j) = sum([(c(m) * (hi**(m + 1) - lo**(m + 1)) / real(m + 1, dp), m = 0, n - 1)])
    end do

  end function lagrange_integrals

  !===================================================================!
  ! Returns the derivative along time and space of an unknown read
  ! from a solution: the component its jet stores of the orders the
  ! multi-index names along the first coordinate and along at most one
  ! later coordinate, with its columns along the design. Nothing is
  ! computed.
  !
  !      [t, t]   the row of u_tt in the rule's tuple
  !      [t, x]   the row of the mixed u_tx
  !      [x, y]   refused: two later coordinates
  !
  ! Invalid input: a field of several components, or not read from a
  ! solution, or a multiplier; a solution under a checkpoint or
  ! snapshot schedule, whose jet keeps the values alone; two later
  ! coordinates; an order the jet does not store.
  !===================================================================!

  function stored_component(this, along) result(d)

    class(discrete_field)  , intent(in) :: this
    type(continuous_field) , intent(in) :: along(:)
    type(discrete_field)                :: d

    integer           :: k, f, field, first, later, coordinate, row
    character(len=32) :: name

    if (size(this % value, 2) /= 1) then
       error stop 'operation_field: a derivative along time or space is read of one unknown'
    end if
    if (.not. (allocated(this % jet) .and. allocated(this % slot) .and. allocated(this % rule))) then
       error stop 'operation_field: a derivative along time or space is read from the jet of a solution'
    end if
    if (this % along /= 0) then
       error stop 'operation_field: a derivative along time or space is read before those along the design'
    end if
    if (allocated(this % objective_value)) then
       error stop 'operation_field: under a checkpoint or snapshot schedule the jet of a solution keeps the &
            &values alone'
    end if
    field = 0
    ! the unknowns of the state, the multipliers the rule reads after
    ! them having no row of the tuple
    do f = 1, this % rule % num_fields() - this % rule % num_multipliers()
       if (this % rule % offset_of_field(f) + 1 == this % slot(1)) field = f
    end do
    if (field == 0) then
       error stop 'operation_field: a derivative along time or space is read of an unknown, whose jet the &
            &solution stores'
    end if
    first      = 0
    later      = 0
    coordinate = 0
    name       = trim(this % name(1)) // '_'
    do k = 1, size(along)
       name = trim(name) // trim(along(k) % name)
       if (along(k) % coordinate == FIRST_COORDINATE) then
          first = first + 1
          cycle
       end if
       if (coordinate /= 0 .and. along(k) % coordinate /= coordinate) then
          error stop 'operation_field: the jet stores the derivatives along one later coordinate at a time'
       end if
       coordinate = along(k) % coordinate
       later      = later + 1
    end do
    if (later == 0) then
       if (first > this % rule % degree_of_field(field)) then
          error stop 'operation_field: the jet does not store this derivative along the first coordinate'
       end if
       row = this % rule % component_at(FIRST_COORDINATE, first, field) + 1
    else
       if (later > this % rule % degree_along(coordinate) .or. first > this % rule % mixed_degree(field)) then
          error stop 'operation_field: the jet does not store this derivative'
       end if
       row = this % rule % component_at(coordinate, later, field, first) + 1
    end if

    allocate(d % on, source=this % on)
    allocate(d % name(1))
    d % name(1) = name
    d % value   = reshape(this % jet(row, :, 1), [size(this % jet, 2), 1])
    d % jet     = this % jet
    d % slot    = [row]
    d % rule    = this % rule
    d % along   = 0
    call nodes_copied(this, d)

  end function stored_component

  !===================================================================!
  ! Returns the derivative of a discrete field along a multi-index.
  !
  ! Along time and space, the component the jet of a solution stores,
  ! read and not computed; the entries of the multi-index along time
  ! and space come before those along the design, which are then read
  ! from that component's columns, as below.
  !
  ! Along the design, the multi-index names design coordinates or
  ! directions, and the derivative is read from the columns stored:
  ! along the expansion whose seed is the coordinate's unit vector or
  ! the direction's vector, for a multi-index repeating one entry, the
  ! field whose values are the column of that order, with the columns
  ! of that expansion after it and those of the other expansions
  ! dropped.
  !
  !      [nu, nu]   value  column(e, 2) of the expansion e along e_nu
  !                 jet    column(e, 2) ... column(e, order)
  !
  ! A mixed derivative along two coordinates is the polarization of the
  ! second derivatives along nu, mu and w = nu + mu, and requires the
  ! expansions along all three; its jet is the polarized jet alone, of
  ! no column along the design.
  !
  !      [nu, mu]   u_numu = (u_ww - u_nunu - u_mumu) / 2
  !
  ! Invalid input: an entry that is not a design coordinate or
  ! direction, an expansion not stored, a coordinate other than the one
  ! the field is already a derivative along, an order past the
  ! expansion's, a mixed derivative of an order other than two, or a
  ! component with no jet.
  !===================================================================!

  recursive function discrete_derivative(this, along) result(d)

    class(discrete_field)  , intent(in) :: this
    type(continuous_field) , intent(in) :: along(:)
    type(discrete_field)                :: d

    type(expansion)       :: expanded
    real(dp), allocatable :: seed(:), other(:), both(:)
    integer               :: n, k, order, npts, e, second, third, c, m
    logical               :: mixed
    character(len=250)    :: message

    ! along time and space: the stored component, then its columns
    ! along the design
    if (any(along % chart_coordinate .or. along % normal_component)) then
       error stop 'operation_field: a discrete field is differentiated along a coordinate of time, space or the &
            &design'
    end if
    m = count(.not. along % design_coordinate)
    if (m > 0) then
       if (any(along(1:m) % design_coordinate)) then
          error stop 'operation_field: a multi-index names the coordinates of time and space before those of &
               &the design'
       end if
       d = this % stored_component(along(1:m))
       if (m < size(along)) d = d % derivative(along(m + 1:))
       return
    end if

    n = size(along)
    do k = 1, n
       if (.not. along(k) % design_coordinate) then
          error stop 'operation_field: a discrete field is differentiated along a design coordinate or a &
               &direction in the design; its derivatives along time and space are the residual''s to form'
       end if
    end do
    if (.not. (allocated(this % jet) .and. allocated(this % slot))) then
       error stop 'operation_field: the derivative along the design is read from the solution of a &
            &residual discretized with an expansion along the design'
    end if
    expanded = this % jet_expansion()
    order = expanded % order
    npts  = size(this % value, 1)
    seed  = seed_of(along(1))

    ! the mixed derivative along two coordinates, by polarization
    mixed = .false.
    if (n == 2) mixed = .not. same_seed(seed, seed_of(along(2)))
    if (mixed) then
       if (this % along /= 0) then
          error stop 'operation_field: a mixed derivative is read from the solution, not from a derivative of it'
       end if
       if (order < 2) then
          error stop 'operation_field: a mixed derivative along two coordinates requires an expansion of order two'
       end if
       other  = seed_of(along(2))
       both   = seed + other
       e      = expansion_of(seed)
       second = expansion_of(other)
       third  = expansion_of(both)
       call require_columns(e, second, third)
       allocate(d % on, source=this % on)
       d % name  = this % name
       d % slot  = this % slot
       d % along = 0
       allocate(d % value(npts, size(this % value, 2)))
       do k = 1, size(this % value, 2)
          call require_jet(k)
          d % value(:, k) = (this % jet(this % slot(k), :, expanded % column(third, 2) + 1) &
               & - this % jet(this % slot(k), :, expanded % column(e, 2) + 1) &
               & - this % jet(this % slot(k), :, expanded % column(second, 2) + 1)) / 2.0_dp
       end do
       allocate(d % jet(size(this % jet, 1), npts, 1))
       d % jet(:, :, 1) = (this % jet(:, :, expanded % column(third, 2) + 1) - this % jet(:, :, expanded % column(e, 2) + 1) &
            & - this % jet(:, :, expanded % column(second, 2) + 1)) / 2.0_dp
       if (allocated(this % rule)) d % rule = this % rule
       call nodes_copied(this, d)
       return
    end if

    do k = 2, n
       if (.not. same_seed(seed, seed_of(along(k)))) then
          error stop 'operation_field: a mixed derivative is along two coordinates, of order two; the &
               &multi-index otherwise repeats one coordinate or direction'
       end if
    end do
    if (this % along /= 0) then
       if (.not. same_seed(seed, this % on % expansion % seed(this % along))) then
          error stop 'operation_field: the field is a derivative along one expansion, and its jet along &
               &another is not stored'
       end if
       e = 1
    else
       e = expansion_of(seed)
       if (e == 0) then
          error stop 'operation_field: no expansion of the solution is along the coordinate or direction named; &
               &state it in expansion(order, along=...)'
       end if
    end if
    if (n > order) then
       write(message,'(a,i0,a,i0)') 'operation_field: the derivative of order ', n, ' along the design &
            &exceeds the order of the expansion, ', order
       error stop trim(message)
    end if
    allocate(d % on, source=this % on)
    d % name  = this % name
    d % slot  = this % slot
    d % along = merge(this % along, e, this % along /= 0)
    ! the column of the derivative, and the columns of its expansion
    ! after it
    c = expanded % column(e, n)
    allocate(d % value(npts, size(this % value, 2)))
    do k = 1, size(this % value, 2)
       call require_jet(k)
       d % value(:, k) = this % jet(this % slot(k), :, c + 1)
    end do
    allocate(d % jet(size(this % jet, 1), npts, order - n + 1))
    d % jet = this % jet(:, :, c + 1:c + 1 + order - n)
    if (allocated(this % rule)) d % rule = this % rule
    call nodes_copied(this, d)

  contains

    !-----------------------------------------------------------------!
    ! Returns the seed a coordinate or a direction names: the unit
    ! vector of the coordinate over the design coordinates, or the
    ! vector
    !-----------------------------------------------------------------!

    function seed_of(entry) result(s)

      type(continuous_field), intent(in) :: entry
      real(dp), allocatable              :: s(:)

      integer :: nd

      if (allocated(entry % direction)) then
         s = entry % direction
         return
      end if
      nd = this % on % expansion % num_designs()
      allocate(s(nd), source=0.0_dp)
      if (entry % coordinate < 1 .or. entry % coordinate > nd) then
         error stop 'operation_field: the design coordinate named is not one of the solution''s manifold'
      end if
      s(entry % coordinate) = 1.0_dp

    end function seed_of

    !-----------------------------------------------------------------!
    ! Returns whether two seeds are equal, to a relative 1e-12
    !-----------------------------------------------------------------!

    pure logical function same_seed(a, b)

      real(dp), intent(in) :: a(:), b(:)

      same_seed = size(a) == size(b)
      if (same_seed) same_seed = all(abs(a - b) <= 1.0e-12_dp * max(1.0_dp, maxval(abs(a))))

    end function same_seed

    !-----------------------------------------------------------------!
    ! Returns the expansion stored along a seed, zero when none is; one
    ! that moves the instants is along no direction in the design alone
    !-----------------------------------------------------------------!

    integer function expansion_of(s)

      real(dp), intent(in) :: s(:)

      integer :: e

      expansion_of = 0
      do e = 1, this % on % expansion % num_expansions()
         if (allocated(this % on % expansion % instants)) then
            if (any(this % on % expansion % instants(:, e) /= 0.0_dp)) cycle
         end if
         if (same_seed(s, this % on % expansion % seed(e))) expansion_of = e
      end do

    end function expansion_of

    !-----------------------------------------------------------------!
    ! Requires the three expansions a mixed derivative polarizes
    !-----------------------------------------------------------------!

    subroutine require_columns(a, b, c)

      integer, intent(in) :: a, b, c

      if (a == 0 .or. b == 0 .or. c == 0) then
         error stop 'operation_field: a mixed derivative along nu and mu requires the expansions along nu, &
              &along mu and along nu + mu: expansion(order=2, along=[e_nu, e_mu, e_nu + e_mu])'
      end if

    end subroutine require_columns

    !-----------------------------------------------------------------!
    ! Requires a jet of the component k
    !-----------------------------------------------------------------!

    subroutine require_jet(k)

      integer, intent(in) :: k

      if (this % slot(k) == 0) then
         error stop 'operation_field: component ' // trim(this % name(k)) // ' has no jet along the design'
      end if

    end subroutine require_jet

  end function discrete_derivative

  !===================================================================!
  ! Returns the slot in the rule's jet of each component an expression
  ! reads: the value and the derivatives along the first coordinate of
  ! each field, then its derivatives along each later coordinate, the
  ! two expressions laying their tuples out by their own degrees.
  !
  !      g's tuple      u  u_t  u_tt        | v  v_t
  !      rule's tuple   u  u_t  u_tt  u_ttt | v  v_t  v_tt
  !      slot           1  2    3           | 5  6
  !
  ! A field or a derivative the expression reads and the rule does not
  ! store is invalid input.
  !===================================================================!

  subroutine jet_slots(g, rule, slot)

    type(expression)    , intent(in)  :: g, rule
    integer, allocatable, intent(out) :: slot(:)

    integer            :: f, d, c, o, a, fields
    character(len=250) :: message

    allocate(slot(0:g % num_components() - 1), source=0)
    fields = rule % num_fields() - rule % num_multipliers()
    do f = 1, g % num_fields() - g % num_multipliers()
       if (f > fields) then
          write(message,'(a,i0,a,i0)') 'operation_field: the functional reads unknown ', f, &
               & ' and the rule stores ', fields
          error stop trim(message)
       end if
       if (g % degree_of_field(f) > rule % degree_of_field(f)) then
          write(message,'(a,i0,a,i0,a,i0)') 'operation_field: the functional reads the derivative of order ', &
               & g % degree_of_field(f), ' of unknown ', f, ' along the first coordinate, and the rule &
               &stores the order ', rule % degree_of_field(f)
          error stop trim(message)
       end if
       do d = 0, g % degree_of_field(f)
          slot(g % offset_of_field(f) + d) = rule % offset_of_field(f) + d + 1
       end do
       do c = FIRST_COORDINATE + 1, g % num_coordinates()
          if (c > rule % num_coordinates()) then
             write(message,'(a,i0)') 'operation_field: the functional reads a derivative along coordinate ', c
             error stop trim(message) // ', which the rule does not read'
          end if
          if (g % degree_along(c) > rule % degree_along(c)) then
             write(message,'(a,i0,a,i0,a,i0)') 'operation_field: the functional reads the derivative of order ', &
                  & g % degree_along(c), ' along coordinate ', c, ', and the rule stores the order ', &
                  & rule % degree_along(c)
             error stop trim(message)
          end if
          if (g % mixed_degree(f) > rule % mixed_degree(f)) then
             write(message,'(a,i0,a,i0)') 'operation_field: the functional reads a mixed derivative of order ', &
                  & g % mixed_degree(f), ' along the first coordinate, and the rule stores the order ', &
                  & rule % mixed_degree(f)
             error stop trim(message)
          end if
          do a = 0, g % mixed_degree(f)
             do o = 1, g % degree_along(c)
                slot(g % component_at(c, o, f, a)) = rule % component_at(c, o, f, a) + 1
             end do
          end do
       end do
    end do

  end subroutine jet_slots

  !===================================================================!
  ! Returns the count of components
  !===================================================================!

  pure integer function field_num_components(this)

    class(continuous_field), intent(in) :: this

    field_num_components = size(this % component)

  end function field_num_components

  !===================================================================!
  ! Returns the expression of the k-th component
  !===================================================================!

  function field_graph(this, k) result(g)

    class(continuous_field), intent(in) :: this
    integer                , intent(in) :: k
    type(expression)                    :: g

    g = this % component(k)

  end function field_graph

  !===================================================================!
  ! Returns whether every component is an unknown of the manifold
  !===================================================================!

  pure logical function is_unknown(this)

    class(continuous_field), intent(in) :: this

    is_unknown = all(this % index > 0)

  end function is_unknown

  !===================================================================!
  ! Returns whether the field is a coordinate function
  !===================================================================!

  pure logical function is_coordinate(this)

    class(continuous_field), intent(in) :: this

    is_coordinate = this % coordinate > 0

  end function is_coordinate

  !===================================================================!
  ! Returns whether the field is an integral over a factor
  !===================================================================!

  pure logical function is_integral(this)

    class(continuous_field), intent(in) :: this

    is_integral = this % integrated_over % declared()

  end function is_integral

  !===================================================================!
  ! Returns whether an equation is the constant zero: one component,
  ! one vertex, a constant of value zero, and no integral
  !===================================================================!

  logical function constant_zero(this)

    class(continuous_field), intent(in) :: this

    type(expression_vertex), allocatable :: vertices(:)

    constant_zero = .false.
    if (allocated(this % integrand) .or. this % is_integral()) return
    if (size(this % component) /= 1) return
    vertices = this % component(1) % vertices()
    if (size(vertices) /= 1) return
    constant_zero = vertices(1) % kind == VERTEX_CONSTANT .and. vertices(1) % coefficient == 0.0_dp

  end function constant_zero

  !===================================================================!
  ! Marks the unknowns a field reads, numbered as its manifold declares
  ! them: reads(f) where the f-th is read and f is within reads, and
  ! highest raised to the highest read, within reads or past it. Its
  ! components are read, and of an integral or a smooth maximum the
  ! integrand.
  !===================================================================!

  subroutine mark_reads(this, reads, highest)

    class(continuous_field), intent(in)    :: this
    logical                , intent(inout) :: reads(:)
    integer                , intent(inout) :: highest

    integer :: c

    do c = 1, size(this % component)
       call marked(this % component(c))
    end do
    if (allocated(this % integrand)) then
       do c = 1, size(this % integrand)
          call marked(this % integrand(c))
       end do
    end if

  contains

    subroutine marked(form)

      type(expression), intent(in) :: form

      integer :: f

      do f = 1, form % num_fields()
         if (form % highest_order_read(f) < 0) cycle
         highest = max(highest, f)
         if (f <= size(reads)) reads(f) = .true.
      end do

    end subroutine marked

  end subroutine mark_reads

  !===================================================================!
  ! Returns the derivative along a multi-index of coordinate
  ! functions: each entry one order along that coordinate, an operator
  ! stored in the law until jet_form replaces it by the jet components
  ! it denotes. An unknown along a coordinate it is not a function of
  ! has the zero derivative. Of a field with an integral over the
  ! region, along time, the derivative of its terms and the integral of
  ! the integrand's.
  !
  !      u % derivative([t, x])  =  D_x D_t u,   replaced by u_tx
  !
  ! A field of several components: each component differentiated.
  ! Invalid input: an empty multi-index, an entry that is not a time or
  ! space coordinate of the field's manifold, or a field of several
  ! components with an integral over the region.
  !===================================================================!

  function field_derivative(this, along) result(d)

    class(continuous_field), intent(in) :: this
    type(continuous_field) , intent(in) :: along(:)
    type(continuous_field)              :: d

    integer :: k, j

    if (size(along) < 1) then
       error stop 'operation_field: derivative requires one coordinate at least'
    end if
    do k = 1, size(along)
       if (along(k) % design_coordinate .or. along(k) % chart_coordinate .or. along(k) % normal_component .or. &
            & along(k) % coordinate < 1) then
          error stop 'operation_field: the derivative of a field is along a coordinate of time or space'
       end if
       if (.not. along(k) % on % matches(this % on)) then
          error stop 'operation_field: the derivative is along a coordinate of the field''s manifold'
       end if
    end do
    ! a scalar unknown along a coordinate it is not a function of: zero
    if (size(this % component) == 1 .and. this % index(1) >= 1 .and. allocated(this % argument)) then
       if (any([(.not. any(this % argument == along(k) % name), k = 1, size(along))])) then
          d = this % jet_component(along)
          return
       end if
    end if
    ! the operator, one order per entry of the multi-index, replaced by
    ! jet components when the law is discretized
    d = this
    d % index         = [(0, j = 1, size(this % component))]
    d % declaration   = undeclared()
    d % constant_term = 0.0_dp
    do j = 1, size(this % component)
       do k = 1, size(along)
          d % component(j) = derivative(d % component(j), along(k) % coordinate, 1)
       end do
    end do
    ! of a field with an integral over the region, along time: the
    ! derivative of its terms and the integral of the integrand's
    if (allocated(this % integrand)) then
       if (size(this % component) /= 1) then
          error stop 'operation_field: a field with an integral over the region is of one component'
       end if
       if (any([(along(k) % name /= 't', k = 1, size(along))])) then
          error stop 'operation_field: a field with an integral over the region is differentiated along time alone'
       end if
       do k = 1, size(along)
          d % integrand = [derivative(d % integrand(1), along(k) % coordinate, 1)]
       end do
    end if

  end function field_derivative

  !===================================================================!
  ! Returns the field with every derivative operator of its components
  ! and its integrand replaced by the jet components it denotes
  !===================================================================!

  function field_jet_form(this) result(form)

    class(continuous_field), intent(in) :: this
    type(continuous_field)              :: form

    integer :: k

    form = this
    do k = 1, size(this % component)
       form % component(k) = jet_form(this % component(k))
    end do
    if (allocated(this % integrand)) then
       do k = 1, size(this % integrand)
          form % integrand(k) = jet_form(this % integrand(k))
       end do
    end if

  end function field_jet_form

  !===================================================================!
  ! Returns the jet component of an unknown along a multi-index of
  ! coordinate functions: each entry one order along that coordinate.
  ! Along a coordinate the unknown is not a function of, one outside
  ! its arguments, the component is the zero field. A multi-index of
  ! the first coordinate and later coordinates names a mixed
  ! component, the entries commuting.
  !
  !      [t, t]      u_tt    component(u, 2)
  !      [x, t, x]   u_txx   component_along(u, x, 2, 1)
  !      [y, x, y]   u_xyy   component_of(u, [0, 1, 2])
  !
  ! Invalid input: a field that is not a scalar unknown, or an entry
  ! that is not a coordinate of the same manifold.
  !===================================================================!

  function field_jet_component(this, along) result(d)

    class(continuous_field), intent(in) :: this
    type(continuous_field) , intent(in) :: along(:)
    type(continuous_field)              :: d

    integer, allocatable :: orders(:)
    integer              :: k, j, c, mixed_order
    character(len=250)   :: message

    if (size(this % component) /= 1 .or. this % index(1) < 1) then
       error stop 'operation_field: jet_component requires a scalar unknown'
    end if
    if (size(along) < 1) then
       error stop 'operation_field: jet_component requires one coordinate at least'
    end if
    c = maxval([(along(k) % coordinate, k = 1, size(along))])
    mixed_order = count([(along(k) % coordinate == FIRST_COORDINATE, k = 1, size(along))])
    if (c == FIRST_COORDINATE) mixed_order = 0
    do k = 1, size(along)
       if (along(k) % design_coordinate) then
          error stop 'operation_field: the derivative of a continuous field along the design coordinate &
               &is not stated; the derivatives along the design are read from the discrete solution, &
               &component([nu]) on a discrete field'
       end if
       if (along(k) % coordinate < 1 .or. along(k) % chart_coordinate .or. along(k) % normal_component) then
          write(message,'(a,i0,a)') 'operation_field: entry ', k, ' of the multi-index is not a coordinate of &
               &time or space'
          error stop trim(message)
       end if
       if (.not. along(k) % on % matches(this % on)) then
          write(message,'(a,i0,a)') 'operation_field: entry ', k, ' of the multi-index is a coordinate &
               &of another manifold'
          error stop trim(message)
       end if
    end do
    ! the order along each coordinate
    orders = [(count([(along(j) % coordinate == k, j = 1, size(along))]), k = 1, c)]

    d % on    = this % on
    d % name  = this % name
    d % index = [0]
    if (allocated(this % argument)) then
       if (any([(.not. any(this % argument == along(k) % name), k = 1, size(along))])) then
          d % component = [constant(0.0_dp)]
          return
       end if
    end if
    if (c == FIRST_COORDINATE) then
       d % component = [component(this % component(1), size(along))]
    else if (count(orders(FIRST_COORDINATE + 1:) > 0) == 1) then
       d % component = [component_along(this % component(1), c, size(along) - mixed_order, mixed_order)]
    else
       d % component = [component_of(this % component(1), orders)]
    end if

  end function field_jet_component

  !===================================================================!
  ! Returns the representation laws of an unknown along a coordinate,
  ! to an order: for k = 1 to the order, the derivative of order k of
  ! u less the component of its jet the derivative denotes,
  ! d^k u - u_(k). The concretion along the coordinate states each as
  ! its rows; stated as a residual, each is paired with a multiplier.
  !
  !      order 2 along t   [ D_t u - u_(1),  D_t D_t u - u_(2) ]
  !
  ! Invalid input: an order below one.
  !===================================================================!

  function representation(u, along, order) result(laws)

    type(continuous_field), intent(in)  :: u, along
    integer               , intent(in)  :: order
    type(continuous_field), allocatable :: laws(:)

    integer :: k, j

    if (order < 1) error stop 'operation_field: a representation is of order one or more'
    allocate(laws(order))
    do k = 1, order
       laws(k) = u % derivative([(along, j = 1, k)]) - u % jet_component([(along, j = 1, k)])
    end do

  end function representation

  !===================================================================!
  ! Returns the partial derivative of a field in a component of the jet
  ! of an unknown (u, or u % derivative([t])), in a design coordinate,
  ! or in a coordinate of position, its explicit occurrence (of
  ! u - d sin(w t) in t, -d w cos(w t)), every other leaf unchanged:
  ! the symbolic derivative as a field on the same manifold, of as many
  ! components as the field, each the partial of its own. Invalid
  ! input: an argument of several components, or one that is none of
  ! these.
  !===================================================================!

  function field_partial(this, in) result(d)

    class(continuous_field), intent(in) :: this
    type(continuous_field) , intent(in) :: in
    type(continuous_field)              :: d

    type(expression) :: leaf
    integer          :: k

    if (size(in % component) /= 1) then
       error stop 'operation_field: the partial derivative is in a scalar component'
    end if
    d = this
    d % index       = [(0, k = 1, size(this % component))]
    d % declaration = undeclared()

    ! in a design coordinate
    if (in % design_coordinate) then
       if (allocated(in % direction)) then
          error stop 'operation_field: the partial derivative is in a design coordinate, not a direction'
       end if
       do k = 1, size(this % component)
          d % component(k) = partial_in_design(jet_form(this % component(k)), in % coordinate)
       end do
       return
    end if

    ! in a coordinate of position, its explicit occurrence
    if (in % coordinate >= 1) then
       do k = 1, size(this % component)
          d % component(k) = partial_in_coordinate(jet_form(this % component(k)), in % coordinate)
       end do
       return
    end if

    ! a derivative of an unknown is the component of its jet it denotes
    leaf = jet_form(in % component(1))
    if (leaf % num_vertices() /= 1 .or. .not. leaf % reads_state()) then
       error stop 'operation_field: the partial derivative is in an unknown or a derivative of one, &
            &u or u % derivative([t]), or in a coordinate'
    end if
    do k = 1, size(this % component)
       d % component(k) = partial_in_component(jet_form(this % component(k)), leaf % leaf_field(), leaf % leaf_orders())
    end do

  end function field_partial

  !===================================================================!
  ! Returns the total derivative of a field along a coordinate of
  ! position along a motion: its partial in the coordinate, its
  ! explicit occurrence, and its partial in each component of the jet
  ! of each unknown that moves times the rate of that component, the
  ! derivatives commuting. The rate of the unknown of index f is read
  ! as the unknown of index rate_field(f), of rate_order(f) more orders
  ! along the coordinate; an unknown of rate_field zero, or beyond its
  ! entries, does not move. One differentiation of each component in
  ! its jet form,
  !
  !      q, v, w, f of indices 1, 2, 3, 4
  !      e % total_derivative(t, [2, 3, 0, 4], [0, 0, 0, 1])
  !         =  de/dt + de/dq v + de/dv w + de/df f_t + de/df_t f_tt
  !            + de/df_x f_xt + ...
  !
  ! Invalid input: a coordinate that is not one of position, or as many
  ! rate fields as rate orders.
  !===================================================================!

  function field_total_derivative(this, along, rate_field, rate_order) result(d)

    class(continuous_field), intent(in) :: this
    type(continuous_field) , intent(in) :: along
    integer                , intent(in) :: rate_field(:), rate_order(:)
    type(continuous_field)              :: d

    integer, allocatable :: fields(:), orders(:)
    integer              :: k, n

    if (along % coordinate < 1) error stop 'operation_field: a total derivative is along a coordinate of position'
    if (size(rate_field) /= size(rate_order)) error stop 'operation_field: each rate field of a total derivative has its order'

    ! an entry for every unknown the components read
    n = maxval([size(rate_field), [(this % component(k) % num_fields(), k = 1, size(this % component))]])
    allocate(fields(n), orders(n), source=0)
    fields(:size(rate_field)) = rate_field
    orders(:size(rate_order)) = rate_order

    d = this
    d % index       = [(0, k = 1, size(this % component))]
    d % declaration = undeclared()
    do k = 1, size(this % component)
       d % component(k) = total_derivative(jet_form(this % component(k)), along % coordinate, fields, orders)
    end do

  end function field_total_derivative

  !===================================================================!
  ! Returns the inner product of two fields of as many components on
  ! one manifold, the sum of the products of their components: a
  ! scalar field
  !
  !      a % dot(b)  =  a_1 b_1 + ... + a_n b_n
  !
  ! Invalid input: fields of different numbers of components, or a
  ! field with an integral over the region.
  !===================================================================!

  function field_dot(this, b) result(product)

    class(continuous_field), intent(in) :: this
    type(continuous_field) , intent(in) :: b
    type(continuous_field)              :: product

    type(expression) :: total
    integer          :: k

    if (size(this % component) /= size(b % component)) then
       error stop 'operation_field: an inner product is of two fields of as many components'
    end if
    if (this % is_integral() .or. b % is_integral() .or. allocated(this % integrand) .or. allocated(b % integrand)) then
       error stop 'operation_field: an inner product is of fields without an integral over the region'
    end if
    call require_one_manifold(this, b, 'dot')

    ! the sum of the products of the components
    total = this % component(1) * b % component(1)
    do k = 2, size(this % component)
       total = total + this % component(k) * b % component(k)
    end do
    product = composed(this, total)

  end function field_dot

  !===================================================================!
  ! Returns the stationarity of a scalar field in an unknown along a
  ! coordinate: the Euler-Lagrange derivative, the sum over the orders
  ! o of (-1)^o times the o-th total derivative along the coordinate of
  ! the partial in the component of order o; the interior equation of
  ! the stationarity of the integral of the field, the boundary terms
  ! of the integration by parts aside.
  !
  !      E_u(f) = df/du - D (df/du_(1)) + D^2 (df/du_(2)) - ...
  !
  ! Invalid input: a field of several components, an argument that is
  ! not a scalar unknown, or a coordinate that is not of the manifold.
  !===================================================================!

  function field_stationarity(this, in, along) result(d)

    class(continuous_field), intent(in) :: this
    type(continuous_field) , intent(in) :: in, along
    type(continuous_field)              :: d

    if (size(this % component) /= 1) then
       error stop 'operation_field: the stationarity is of a scalar field'
    end if
    if (size(in % component) /= 1 .or. in % index(1) < 1) then
       error stop 'operation_field: the stationarity is in a scalar unknown of the manifold'
    end if
    if (along % design_coordinate .or. along % chart_coordinate .or. along % normal_component .or. &
         & along % coordinate < 1) then
       error stop 'operation_field: the stationarity integrates by parts along a coordinate of time or space'
    end if
    d = this
    d % index       = [0]
    d % declaration = undeclared()
    d % component   = [stationarity(jet_form(this % component(1)), in % index(1), along % coordinate)]

  end function field_stationarity

  !===================================================================!
  ! Returns the stationarity along several coordinates: the partial in
  ! the value, and for each coordinate and each order o the density
  ! reads along it, (-1)^o times the o-th derivative along it of the
  ! partial in the component of that order; then for each component
  ! the density reads along several of the coordinates, of the
  ! multi-index alpha, (-1)^|alpha| times the derivative of alpha of
  ! the partial in it. Each derivative is an operator of the field,
  ! replaced when the law is discretized, so that a projection on the
  ! cells reads the outer derivatives along space as fluxes.
  !
  !      along [t, x]      df/du - D_t (df/du_t) - D_x (df/du_x)
  !                              + D_x D_x (df/du_xx) + ...
  !      along [x, y]      ... + D_x D_y (df/du_xy)
  !
  ! Invalid input as for one coordinate.
  !===================================================================!

  function field_stationarity_along(this, in, along) result(d)

    class(continuous_field), intent(in) :: this
    type(continuous_field) , intent(in) :: in, along(:)
    type(continuous_field)              :: d

    type(continuous_field)              :: term
    type(continuous_field), allocatable :: entries(:)
    type(expression)                    :: form
    integer, allocatable                :: indices(:,:)
    integer                             :: k, o, top, j, c, n

    if (size(this % component) /= 1) then
       error stop 'operation_field: the stationarity is of a scalar field'
    end if
    if (size(in % component) /= 1 .or. in % index(1) < 1) then
       error stop 'operation_field: the stationarity is in a scalar unknown of the manifold'
    end if
    form = jet_form(this % component(1))
    d = this % partial(in)
    do k = 1, size(along)
       if (along(k) % design_coordinate .or. along(k) % chart_coordinate .or. along(k) % normal_component .or. &
            & along(k) % coordinate < 1) then
          error stop 'operation_field: the stationarity integrates by parts along a coordinate of time or space'
       end if
       top = form % highest_degree_along(along(k) % coordinate, in % index(1))
       do o = 1, top
          term = this % partial(in % derivative(spread(along(k), 1, o)))
          term = term % derivative(spread(along(k), 1, o))
          if (mod(o, 2) == 0) then
             d = d + term
          else
             d = d - term
          end if
       end do
    end do
    ! along several of the coordinates
    indices = form % read_indices(in % index(1))
    do j = 1, size(indices, 2)
       if (count(indices(:, j) > 0) < 2) cycle
       if (any([(indices(c, j) > 0 .and. .not. any([(along(k) % coordinate == c, k = 1, size(along))]), &
            & c = 1, size(indices, 1))])) cycle
       allocate(entries(0))
       do c = 1, size(indices, 1)
          n = indices(c, j)
          if (n == 0) cycle
          entries = [entries, spread(along(findloc([(along(k) % coordinate, k = 1, size(along))], c, dim=1)), 1, n)]
       end do
       term = this % partial(in % derivative(entries))
       term = term % derivative(entries)
       if (mod(size(entries), 2) == 0) then
          d = d + term
       else
          d = d - term
       end if
       deallocate(entries)
    end do

  end function field_stationarity_along

  !===================================================================!
  ! Returns the boundary terms of the stationarity of a scalar field in
  ! an unknown along a coordinate: the fields whose vanishing at the
  ! far end of the coordinate are the natural conditions of the
  ! stationarity of the integral, one per order of the unknown below
  ! the highest, terms(k + 1) the coefficient of the variation of the
  ! k-th derivative.
  !
  !      f(u, u_t, u_tt)
  !        terms(1) = df/du_t - D (df/du_tt)   coefficient of delta u
  !        terms(2) = df/du_tt                 coefficient of delta u_t
  !
  ! Invalid input as for the stationarity.
  !===================================================================!

  function field_boundary_terms(this, in, along) result(terms)

    class(continuous_field), intent(in)  :: this
    type(continuous_field) , intent(in)  :: in, along
    type(continuous_field) , allocatable :: terms(:)

    type(expression), allocatable :: graphs(:)
    integer                       :: k

    if (size(this % component) /= 1) then
       error stop 'operation_field: the boundary terms are of a scalar field'
    end if
    if (size(in % component) /= 1 .or. in % index(1) < 1) then
       error stop 'operation_field: the boundary terms are in a scalar unknown of the manifold'
    end if
    if (along % design_coordinate .or. along % chart_coordinate .or. along % normal_component .or. &
         & along % coordinate < 1) then
       error stop 'operation_field: the boundary terms are along a coordinate of time or space'
    end if
    graphs = boundary_terms(jet_form(this % component(1)), in % index(1), along % coordinate)
    allocate(terms(size(graphs)))
    do k = 1, size(graphs)
       terms(k) = this
       terms(k) % index = [0]
       terms(k) % component = [graphs(k)]
    end do

  end function field_boundary_terms

  !===================================================================!
  ! Returns the discrete image: the field sampled at the points.
  ! Invalid input: a discretization of another manifold, or a field
  ! that reads an unknown, which has no value to sample.
  !
  !      value(p, k) = component k at position(p)
  !===================================================================!

  function field_discretize(this, on) result(sampled)

    class(continuous_field), intent(in) :: this
    class(discrete_support), intent(in) :: on
    type(discrete_field)                :: sampled

    integer :: p, k

    if (.not. on % identity % matches(this % on)) then
       error stop 'operation_field: discretize requires the discretization of the field''s own manifold'
    end if
    allocate(sampled % on, source=on)
    allocate(sampled % name(size(this % component)))
    sampled % name = this % name
    allocate(sampled % value(on % num_points(), size(this % component)))
    do p = 1, on % num_points()
       do k = 1, size(this % component)
          sampled % value(p, k) = this % component(k) % value_at(on % position(p))
       end do
    end do

  end function field_discretize

  !===================================================================!
  ! Creates the discrete field from values: value(p, k) at point p,
  ! component k, named per component
  !===================================================================!

  function create_discrete(on, value, name) result(this)

    class(discrete_support), intent(in)           :: on
    real(dp)               , intent(in)           :: value(:,:)
    character(len=*)       , intent(in), optional :: name(:)
    type(discrete_field)                          :: this

    character(len=250) :: message

    if (size(value, 1) /= on % num_points()) then
       write(message,'(a,i0,a,i0)') 'operation_field: one row of values is required per point; &
            &size(value, 1) = ', size(value, 1), ', num_points = ', on % num_points()
       error stop trim(message)
    end if
    allocate(this % on, source=on)
    this % value = value
    allocate(this % name(size(value, 2)))
    this % name = ''
    if (present(name)) this % name = name

  end function create_discrete

  !===================================================================!
  ! Returns the field on each image of a partition of its support
  ! (discrete_partition), its restriction to the parts: at each point
  ! of an image the value at the point of this field's support at the
  ! same position, to the rounding of the generated positions
  ! Invalid input: a point of an image at no point of the support.
  !===================================================================!

  function field_partition(this, images) result(parts)

    class(discrete_field)  , intent(in)  :: this
    class(discrete_support), intent(in)  :: images(:)
    type(discrete_field)   , allocatable :: parts(:)

    integer, allocatable :: at(:)
    integer              :: p

    allocate(parts(size(images)))
    do p = 1, size(images)
       at = points_matched(this % on, images(p))
       if (any(at == 0)) then
          error stop 'operation_field: each point of the image of a part lies at a point of the field''s support'
       end if
       parts(p) = create_discrete(images(p), this % value(at, :), this % name)
    end do

  end function field_partition

  !===================================================================!
  ! Returns, for each point of an image, the point of a support at the
  ! same position, to the rounding of the generated positions, and zero
  ! where no point of the support lies there: the relation between the
  ! points of a whole and of a part of its partition, by which a field
  ! passes from one to the other
  !===================================================================!

  function points_matched(support, image) result(at)

    class(discrete_support), intent(in) :: support, image
    integer, allocatable                :: at(:)

    real(dp), allocatable :: positions(:,:), here(:)
    real(dp)              :: tolerance
    integer               :: i, j

    allocate(positions(support % num_coordinates(), support % num_points()))
    do i = 1, support % num_points()
       positions(:, i) = support % position(i)
    end do
    tolerance = 4.0_dp * epsilon(1.0_dp) * max(1.0_dp, maxval(abs(positions)))
    allocate(at(image % num_points()), source=0)
    do j = 1, image % num_points()
       here = image % position(j)
       i    = minloc(sum((positions - spread(here, 2, size(positions, 2)))**2, dim=1), 1)
       if (norm2(positions(:, i) - here) <= tolerance) at(j) = i
    end do

  end function points_matched

  !===================================================================!
  ! Returns the count of points
  !===================================================================!

  pure integer function discrete_num_points(this)

    class(discrete_field), intent(in) :: this

    discrete_num_points = size(this % value, 1)

  end function discrete_num_points

  !===================================================================!
  ! Returns the count of components
  !===================================================================!

  pure integer function discrete_num_components(this)

    class(discrete_field), intent(in) :: this

    discrete_num_components = size(this % value, 2)

  end function discrete_num_components

  !===================================================================!
  ! Returns the instant of point p: its first coordinate, time on a
  ! manifold of time, at the points the field was solved on
  !===================================================================!
  ! Returns the values of the fields at the nodes of a solution, in
  ! field order, the nodes in its order, the points first: the
  ! node_value an estimate gives to begin the stages of a march from
  ! them. Invalid input: a field without nodes.
  !
  !      values(n, f)    the value of field f at node n
  !===================================================================!

  function discrete_node_values(this) result(values)

    class(discrete_field), intent(in) :: this
    real(dp), allocatable             :: values(:,:)

    integer :: f

    if (.not. allocated(this % node_jet)) then
       error stop 'operation_field: the values at the nodes are those of a solution, which stores its nodes'
    end if
    allocate(values(size(this % node_jet, 2), size(this % value, 2)))
    do f = 1, size(this % value, 2)
       if (allocated(this % node_rule)) then
          values(:, f) = this % node_jet(this % node_rule % offset_of_field(f) + 1, :, 1)
       else
          values(:, f) = this % node_jet(this % rule % offset_of_field(f) + 1, :, 1)
       end if
    end do

  end function discrete_node_values

  !===================================================================!

  pure real(dp) function discrete_instant(this, p)

    class(discrete_field), intent(in) :: this
    integer              , intent(in) :: p

    real(dp), allocatable :: x(:)

    x = this % on % position(p)
    discrete_instant = x(1)

  end function discrete_instant

  !===================================================================!
  ! Returns the values in v in the order of the points, each point's
  ! components together. An array of another size than points times
  ! components is invalid input.
  !
  !      v = [ value(1, 1) ... value(1, nc) | value(2, 1) ... | ... ]
  !===================================================================!

  subroutine values(this, v)

    class(discrete_field), intent(in)  :: this
    real(dp)             , intent(out) :: v(:)

    character(len=250) :: message

    if (size(v) /= size(this % value)) then
       write(message,'(a,i0,a,i0)') 'operation_field: the values array has one entry per point and &
            &component; size = ', size(v), ', required = ', size(this % value)
       error stop trim(message)
    end if

    ! Each point's components together, point after point
    v = reshape(transpose(this % value), [size(v)])

  end subroutine values

  !===================================================================!
  ! Returns the components named, in the order named, every component
  ! of a name in its order: the components of a multiplier share its
  ! name. The jet is retained. A design coordinate of the support that
  ! no component is named after is read as the component whose value
  ! at every point is the design the support is at, and whose jet, a
  ! row after the field's, is that of the coordinate: its value, the
  ! entry of each seed at order one, zero above. A name present as
  ! neither stops the program.
  !
  !      fields(['u', 'lambda', 'nu'])   u, every component of the
  !                                      multiplier lambda, and the
  !                                      design coordinate nu
  !===================================================================!

  function fields(this, names) result(chosen)

    class(discrete_field), intent(in) :: this
    character(len=*)     , intent(in) :: names(:)
    type(discrete_field)              :: chosen

    integer, allocatable :: slot(:), design(:)
    integer              :: k, j, count, nrow, d

    allocate(chosen % on, source=this % on)
    count = 0
    do k = 1, size(names)
       if (count_named(names(k)) == 0 .and. design_index(names(k)) == 0) then
          error stop 'operation_field: fields names a component the field does not have: ' // trim(names(k))
       end if
       count = count + max(count_named(names(k)), 1)
    end do
    allocate(chosen % name(count), chosen % value(size(this % value, 1), count), slot(count))
    allocate(design(0))
    nrow = 0
    if (allocated(this % jet)) nrow = size(this % jet, 1)
    count = 0
    do k = 1, size(names)
       if (count_named(names(k)) == 0) then
          if (this % along /= 0) then
             error stop 'operation_field: the design is read from the solution, not from a derivative of it'
          end if
          count  = count + 1
          design = [design, design_index(names(k))]
          chosen % name(count)     = names(k)
          chosen % value(:, count) = this % on % expansion % at(design(size(design)))
          slot(count) = nrow + size(design)
          cycle
       end if
       do j = 1, size(this % name)
          if (trim(this % name(j)) == trim(names(k))) then
             count = count + 1
             chosen % name(count)     = this % name(j)
             chosen % value(:, count) = this % value(:, j)
             if (allocated(this % slot)) slot(count) = this % slot(j)
          end if
       end do
    end do
    if (allocated(this % jet)) then
       allocate(chosen % jet(nrow + size(design), size(this % jet, 2), size(this % jet, 3)), source=0.0_dp)
       chosen % jet(1:nrow, :, :) = this % jet
       associate (expanded => this % on % expansion)
         do k = 1, size(design)
            chosen % jet(nrow + k, :, 1) = expanded % at(design(k))
            if (expanded % order < 1) cycle
            do d = 1, expanded % num_expansions()
               chosen % jet(nrow + k, :, 1 + expanded % column(d, 1)) = expanded % along(design(k), d)
            end do
         end do
       end associate
    end if
    if (allocated(this % rule)) chosen % rule = this % rule
    chosen % along = this % along
    call nodes_copied(this, chosen)
    if (allocated(this % slot)) chosen % slot = slot

  contains

    !-----------------------------------------------------------------!
    ! Returns the count of the components of a name
    !-----------------------------------------------------------------!

    pure integer function count_named(name)

      character(len=*), intent(in) :: name

      integer :: j

      count_named = 0
      do j = 1, size(this % name)
         if (trim(this % name(j)) == trim(name)) count_named = count_named + 1
      end do

    end function count_named

    !-----------------------------------------------------------------!
    ! Returns the design coordinate of the support named so, zero for
    ! none
    !-----------------------------------------------------------------!

    pure integer function design_index(name)

      character(len=*), intent(in) :: name

      integer :: i

      design_index = 0
      if (.not. allocated(this % on % expansion % name)) return
      do i = 1, size(this % on % expansion % name)
         if (trim(this % on % expansion % name(i)) == trim(name)) design_index = i
      end do

    end function design_index

  end function fields

  !===================================================================!
  ! Returns the root mean square over the manifold: the sum over the
  ! points of the measure at the point times the sum of the squares of
  ! the components, divided by the total measure, under the root
  !
  !      norm^2 = (m_1 |v_1|^2 + m_2 |v_2|^2 + ...) / (m_1 + m_2 + ...)
  !===================================================================!

  pure real(dp) function norm(this)

    class(discrete_field), intent(in) :: this

    real(dp) :: weighted, total
    integer  :: p

    weighted = 0.0_dp
    total    = 0.0_dp
    do p = 1, size(this % value, 1)
       weighted = weighted + this % on % measure(p) * sum(this % value(p, :)**2)
       total    = total    + this % on % measure(p)
    end do
    norm = sqrt(weighted / total)

  end function norm

  !===================================================================!
  ! Returns the difference of two discrete fields on one support with
  ! equal extents; the names are the left field's
  !===================================================================!

  function discrete_minus(a, b) result(d)

    type(discrete_field), intent(in) :: a, b
    type(discrete_field)             :: d

    if (.not. a % on % identity % matches(b % on % identity)) then
       error stop 'operation_field: a difference requires discrete fields of one manifold'
    end if
    if (size(a % value, 2) /= size(b % value, 2) .or. size(a % value, 1) /= size(b % value, 1)) then
       error stop 'operation_field: a difference requires discrete fields of equal extent'
    end if
    allocate(d % on, source=a % on)
    d % name  = a % name
    d % value = a % value - b % value

  end function discrete_minus

  !===================================================================!
  ! Requires a scalar operand: the operators act on scalar fields of
  ! one manifold, and a tuple as an operand stops the program
  !===================================================================!

  subroutine require_scalar(a, symbol)

    type(continuous_field), intent(in) :: a
    character(len=*)      , intent(in) :: symbol

    if (size(a % component) /= 1) then
       error stop 'operation_field: ' // symbol // ' requires fields of one component'
    end if

  end subroutine require_scalar

  !===================================================================!
  ! Requires operands of one manifold
  !===================================================================!

  subroutine require_one_manifold(a, b, symbol)

    type(continuous_field), intent(in) :: a, b
    character(len=*)      , intent(in) :: symbol

    if (.not. a % on % matches(b % on)) then
       error stop 'operation_field: ' // symbol // ' requires fields of one manifold'
    end if

  end subroutine require_one_manifold

  !===================================================================!
  ! Returns the undeclared token, which matches nothing: the
  ! declaration of a field formed from another, as a derivative or an
  ! integral of an unknown, which is not that unknown
  !===================================================================!

  type(token) function undeclared()

    type(token) :: none

    undeclared = none

  end function undeclared

  !===================================================================!
  ! Returns the field of one expression on the support of a
  !===================================================================!

  function composed(a, g) result(this)

    type(continuous_field), intent(in) :: a
    type(expression)      , intent(in) :: g
    type(continuous_field)             :: this

    call require_no_functional(a, 'a function of the points')
    this % on        = a % on
    this % name      = ''
    this % component = [g]
    this % index     = [0]

  end function composed

  !===================================================================!
  ! Returns whether a field is a functional: an integral that leaves a
  ! number on the design, over any part of its manifold but the space
  ! factor, whose integral leaves a field of time (with_integral)
  !===================================================================!

  pure logical function is_functional(a)

    type(continuous_field), intent(in) :: a

    is_functional = a % is_integral() .and. a % integrated_part /= SPACE_FACTOR

  end function is_functional

  !===================================================================!
  ! Requires a field that is no functional: a functional enters
  ! arithmetic affinely, added to functionals over its factor and
  ! numbers times, plus or minus it, and no other operator takes it
  !===================================================================!

  subroutine require_no_functional(a, symbol)

    type(continuous_field), intent(in) :: a
    character(len=*)      , intent(in) :: symbol

    if (is_functional(a)) then
       error stop 'operation_field: ' // symbol // ' takes no functional; a functional is added to functionals &
            &over its factor, and numbers times, plus or minus it'
    end if

  end subroutine require_no_functional

  !===================================================================!
  ! Returns the functional over the factor of a of the components g:
  ! its integrand, or for a smooth maximum its fields, of a's factor,
  ! weight and constant term
  !===================================================================!

  function functional_of(a, g) result(this)

    type(continuous_field), intent(in) :: a
    type(expression)      , intent(in) :: g(:)
    type(continuous_field)             :: this

    integer :: k

    if (a % declaration % declared()) then
       error stop 'operation_field: a piece of a union takes no arithmetic; form each piece, then unite them'
    end if
    this % on                = a % on
    this % name              = ''
    this % component         = g
    this % index             = [(0, k = 1, size(g))]
    this % integrated_over   = a % integrated_over
    this % integrated_part   = a % integrated_part
    this % integrated_parent = a % integrated_parent
    this % integrated_time   = a % integrated_time
    this % weight            = a % weight
    this % constant_term     = a % constant_term
    this % windowed          = a % windowed
    this % window_from       = a % window_from
    this % window_to         = a % window_to

  end function functional_of

  !===================================================================!
  ! Returns the functional a times x: its integrand and its constant
  ! term times x. A smooth maximum stops the program: its weight sets
  ! its sharpness in the units of its fields.
  !
  !      x (integral of f + c) = integral of (x f) + x c
  !===================================================================!

  function scaled_functional(a, x) result(this)

    type(continuous_field), intent(in) :: a
    real(dp)              , intent(in) :: x
    type(continuous_field)             :: this

    if (a % weight > 0.0_dp) then
       error stop 'operation_field: a smooth maximum is shifted by numbers, not scaled; its weight sets its &
            &sharpness in the units of its fields'
    end if
    this = functional_of(a, [x * a % component(1)])
    this % constant_term = x * a % constant_term

  end function scaled_functional

  !===================================================================!
  ! Returns the functional a plus x: its constant term plus x; of a
  ! smooth maximum, each of its fields plus x, which shifts it by x
  !
  !      (integral of f + c) + x   = integral of f + (c + x)
  !      smooth maximum of f + x   = smooth maximum of (f + x)
  !===================================================================!

  function shifted_functional(a, x) result(this)

    type(continuous_field), intent(in) :: a
    real(dp)              , intent(in) :: x
    type(continuous_field)             :: this

    integer :: k

    if (a % weight > 0.0_dp) then
       this = functional_of(a, [(a % component(k) + x, k = 1, size(a % component))])
       return
    end if
    this = functional_of(a, a % component)
    this % constant_term = a % constant_term + x

  end function shifted_functional

  !===================================================================!
  ! Returns the sum, or the difference, of functionals over one factor
  ! of one manifold: the sum of their integrands and of their constant
  ! terms. A field of the points, smooth maxima, or functionals over
  ! different factors stop the program: functionals over several
  ! manifolds are the pieces of a union.
  !
  !      (integral of f + c) + (integral of g + d)
  !                = integral of (f + g) + (c + d)
  !===================================================================!

  function summed_functionals(a, b, subtracted) result(this)

    type(continuous_field), intent(in) :: a, b
    logical               , intent(in) :: subtracted
    type(continuous_field)             :: this

    if (.not. (is_functional(a) .and. is_functional(b))) then
       error stop 'operation_field: a functional is added to a functional over its factor or to a number; a &
            &field of the points is no number on the design'
    end if
    if (a % weight > 0.0_dp .or. b % weight > 0.0_dp) then
       error stop 'operation_field: a smooth maximum is shifted by numbers alone; a sum of smooth maxima is no &
            &smooth maximum'
    end if
    if (.not. (a % integrated_over % matches(b % integrated_over) .and. &
         & a % integrated_part == b % integrated_part .and. a % integrated_time == b % integrated_time)) then
       error stop 'operation_field: functionals added are over one factor of one manifold; functionals over &
            &several are the pieces of a union'
    end if
    if ((a % windowed .neqv. b % windowed) .or. a % window_from /= b % window_from .or. &
         & a % window_to /= b % window_to) then
       error stop 'operation_field: functionals added are over one window of time; over several, each is a law &
            &of its own'
    end if
    if (subtracted) then
       this = functional_of(a, [a % component(1) - b % component(1)])
       this % constant_term = a % constant_term - b % constant_term
    else
       this = functional_of(a, [a % component(1) + b % component(1)])
       this % constant_term = a % constant_term + b % constant_term
    end if

  end function summed_functionals

  !===================================================================!
  ! Returns whether a scalar field has an integral over the region:
  ! the integral over the space factor of a manifold of time and
  ! space, or a field with such an integral, composed of both parts
  !
  !      a = terms(t) + integral over the region of integrand(t, x)
  !===================================================================!

  logical function with_integral(a)

    type(continuous_field), intent(in) :: a

    with_integral = allocated(a % integrand) .or. (a % is_integral() .and. a % integrated_part == SPACE_FACTOR)

  end function with_integral

  !===================================================================!
  ! Returns the two parts of a scalar field: its terms of time and the
  ! integrand over the region
  !
  !      a field with an integral   terms        integrand
  !      the integral alone         0            the field
  !      a field with no integral   the field    0
  !===================================================================!

  subroutine parts(a, terms, integrand)

    type(continuous_field), intent(in)  :: a
    type(expression)      , intent(out) :: terms, integrand

    if (allocated(a % integrand)) then
       terms     = a % component(1)
       integrand = a % integrand(1)
    else if (with_integral(a)) then
       terms     = constant(0.0_dp)
       integrand = a % component(1)
    else
       terms     = a % component(1)
       integrand = constant(0.0_dp)
    end if

  end subroutine parts

  !===================================================================!
  ! Returns the field of two parts on the support of a
  !===================================================================!

  function composed_parts(a, terms, integrand) result(this)

    type(continuous_field), intent(in) :: a
    type(expression)      , intent(in) :: terms, integrand
    type(continuous_field)             :: this

    this = composed(a, terms)
    this % integrand = [integrand]

  end function composed_parts

  !===================================================================!
  ! Requires a field with no integral over the region: such an
  ! integral enters a field linearly, and no other operator takes it
  !===================================================================!

  subroutine require_linear(a, symbol)

    type(continuous_field), intent(in) :: a
    character(len=*)      , intent(in) :: symbol

    if (with_integral(a)) then
       error stop 'operation_field: an integral over the region enters a field linearly, not through ' // symbol
    end if

  end subroutine require_linear

  !===================================================================!
  ! Returns a + b, part by part where either has an integral
  !
  !      (ta + I ia) + (tb + I ib) = (ta + tb) + I (ia + ib)
  !===================================================================!

  function plus(a, b) result(this)

    type(continuous_field), intent(in) :: a, b
    type(continuous_field)             :: this

    type(expression) :: ta, ia, tb, ib

    call require_scalar(a, '+'); call require_scalar(b, '+'); call require_one_manifold(a, b, '+')
    if (is_functional(a) .or. is_functional(b)) then
       this = summed_functionals(a, b, subtracted=.false.)
       return
    end if
    if (with_integral(a) .or. with_integral(b)) then
       call parts(a, ta, ia); call parts(b, tb, ib)
       this = composed_parts(a, ta + tb, ia + ib)
       return
    end if
    this = composed(a, a % component(1) + b % component(1))

  end function plus

  !===================================================================!
  ! Returns x + b
  !===================================================================!

  function real_plus(x, b) result(this)

    real(dp)              , intent(in) :: x
    type(continuous_field), intent(in) :: b
    type(continuous_field)             :: this

    type(expression) :: tb, ib

    call require_scalar(b, '+')
    if (is_functional(b)) then
       this = shifted_functional(b, x)
       return
    end if
    if (with_integral(b)) then
       call parts(b, tb, ib)
       this = composed_parts(b, x + tb, ib)
       return
    end if
    this = composed(b, x + b % component(1))

  end function real_plus

  !===================================================================!
  ! Returns a + x
  !===================================================================!

  function plus_real(a, x) result(this)

    type(continuous_field), intent(in) :: a
    real(dp)              , intent(in) :: x
    type(continuous_field)             :: this

    call require_scalar(a, '+')
    if (is_functional(a)) then
       this = shifted_functional(a, x)
       return
    end if
    this = real_plus(x, a)
    if (.not. with_integral(a)) this = composed(a, a % component(1) + x)

  end function plus_real

  !===================================================================!
  ! Returns a - b, part by part where either has an integral
  !===================================================================!

  function minus(a, b) result(this)

    type(continuous_field), intent(in) :: a, b
    type(continuous_field)             :: this

    type(expression) :: ta, ia, tb, ib

    call require_scalar(a, '-'); call require_scalar(b, '-'); call require_one_manifold(a, b, '-')
    if (is_functional(a) .or. is_functional(b)) then
       this = summed_functionals(a, b, subtracted=.true.)
       return
    end if
    if (with_integral(a) .or. with_integral(b)) then
       call parts(a, ta, ia); call parts(b, tb, ib)
       this = composed_parts(a, ta - tb, ia - ib)
       return
    end if
    this = composed(a, a % component(1) - b % component(1))

  end function minus

  !===================================================================!
  ! Returns x - b
  !===================================================================!

  function real_minus(x, b) result(this)

    real(dp)              , intent(in) :: x
    type(continuous_field), intent(in) :: b
    type(continuous_field)             :: this

    type(expression) :: tb, ib

    call require_scalar(b, '-')
    if (is_functional(b)) then
       this = shifted_functional(scaled_functional(b, -1.0_dp), x)
       return
    end if
    if (with_integral(b)) then
       call parts(b, tb, ib)
       this = composed_parts(b, x - tb, -ib)
       return
    end if
    this = composed(b, x - b % component(1))

  end function real_minus

  !===================================================================!
  ! Returns a - x
  !===================================================================!

  function minus_real(a, x) result(this)

    type(continuous_field), intent(in) :: a
    real(dp)              , intent(in) :: x
    type(continuous_field)             :: this

    type(expression) :: ta, ia

    call require_scalar(a, '-')
    if (is_functional(a)) then
       this = shifted_functional(a, -x)
       return
    end if
    if (with_integral(a)) then
       call parts(a, ta, ia)
       this = composed_parts(a, ta - x, ia)
       return
    end if
    this = composed(a, a % component(1) - x)

  end function minus_real

  !===================================================================!
  ! Returns -a
  !===================================================================!

  function negated(a) result(this)

    type(continuous_field), intent(in) :: a
    type(continuous_field)             :: this

    type(expression) :: ta, ia

    call require_scalar(a, '-')
    if (is_functional(a)) then
       this = scaled_functional(a, -1.0_dp)
       return
    end if
    if (with_integral(a)) then
       call parts(a, ta, ia)
       this = composed_parts(a, -ta, -ia)
       return
    end if
    this = composed(a, -a % component(1))

  end function negated

  !===================================================================!
  ! Returns a * b: a field with an integral times a field of time
  ! alone, both parts times it; two fields with integrals stop the
  ! program
  !
  !      (ta + I ia) g = (ta g) + I (ia g)
  !===================================================================!

  function times(a, b) result(this)

    type(continuous_field), intent(in) :: a, b
    type(continuous_field)             :: this

    type(expression) :: ta, ia

    call require_scalar(a, '*'); call require_scalar(b, '*'); call require_one_manifold(a, b, '*')
    call require_no_functional(a, 'a product of fields'); call require_no_functional(b, 'a product of fields')
    if (with_integral(a) .and. with_integral(b)) call require_linear(a, '*')
    if (with_integral(a)) then
       call parts(a, ta, ia)
       this = composed_parts(a, ta * b % component(1), ia * b % component(1))
       return
    else if (with_integral(b)) then
       call parts(b, ta, ia)
       this = composed_parts(b, a % component(1) * ta, a % component(1) * ia)
       return
    end if
    this = composed(a, a % component(1) * b % component(1))

  end function times

  !===================================================================!
  ! Returns x * b
  !===================================================================!

  function real_times(x, b) result(this)

    real(dp)              , intent(in) :: x
    type(continuous_field), intent(in) :: b
    type(continuous_field)             :: this

    type(expression) :: tb, ib

    call require_scalar(b, '*')
    if (is_functional(b)) then
       this = scaled_functional(b, x)
       return
    end if
    if (with_integral(b)) then
       call parts(b, tb, ib)
       this = composed_parts(b, x * tb, x * ib)
       return
    end if
    this = composed(b, x * b % component(1))

  end function real_times

  !===================================================================!
  ! Returns a * x
  !===================================================================!

  function times_real(a, x) result(this)

    type(continuous_field), intent(in) :: a
    real(dp)              , intent(in) :: x
    type(continuous_field)             :: this

    type(expression) :: ta, ia

    call require_scalar(a, '*')
    if (is_functional(a)) then
       this = scaled_functional(a, x)
       return
    end if
    if (with_integral(a)) then
       call parts(a, ta, ia)
       this = composed_parts(a, ta * x, ia * x)
       return
    end if
    this = composed(a, a % component(1) * x)

  end function times_real

  !===================================================================!
  ! Returns a / b; a divisor with an integral stops the program
  !===================================================================!

  function over(a, b) result(this)

    type(continuous_field), intent(in) :: a, b
    type(continuous_field)             :: this

    type(expression) :: ta, ia

    call require_scalar(a, '/'); call require_scalar(b, '/'); call require_one_manifold(a, b, '/')
    call require_no_functional(a, 'a quotient of fields'); call require_no_functional(b, 'a quotient of fields')
    call require_linear(b, '/')
    if (with_integral(a)) then
       call parts(a, ta, ia)
       this = composed_parts(a, ta / b % component(1), ia / b % component(1))
       return
    end if
    this = composed(a, a % component(1) / b % component(1))

  end function over

  !===================================================================!
  ! Returns x / b
  !===================================================================!

  function real_over(x, b) result(this)

    real(dp)              , intent(in) :: x
    type(continuous_field), intent(in) :: b
    type(continuous_field)             :: this

    call require_scalar(b, '/'); call require_linear(b, '/'); call require_no_functional(b, 'a divisor')
    this = composed(b, x / b % component(1))

  end function real_over

  !===================================================================!
  ! Returns a / x
  !===================================================================!

  function over_real(a, x) result(this)

    type(continuous_field), intent(in) :: a
    real(dp)              , intent(in) :: x
    type(continuous_field)             :: this

    type(expression) :: ta, ia

    call require_scalar(a, '/')
    if (is_functional(a)) then
       this = scaled_functional(a, 1.0_dp / x)
       return
    end if
    if (with_integral(a)) then
       call parts(a, ta, ia)
       this = composed_parts(a, ta / x, ia / x)
       return
    end if
    this = composed(a, a % component(1) / x)

  end function over_real

  !===================================================================!
  ! Returns a ** n
  !===================================================================!

  function to_integer(a, n) result(this)

    type(continuous_field), intent(in) :: a
    integer               , intent(in) :: n
    type(continuous_field)             :: this

    call require_scalar(a, '**'); call require_linear(a, '**')
    this = composed(a, a % component(1) ** n)

  end function to_integer

  !===================================================================!
  ! Returns a ** p
  !===================================================================!

  function to_real(a, p) result(this)

    type(continuous_field), intent(in) :: a
    real(dp)              , intent(in) :: p
    type(continuous_field)             :: this

    call require_scalar(a, '**'); call require_linear(a, '**')
    this = composed(a, a % component(1) ** p)

  end function to_real

  !===================================================================!
  ! Returns sin(a)
  !===================================================================!

  function sine_of(a) result(this)

    type(continuous_field), intent(in) :: a
    type(continuous_field)             :: this

    call require_scalar(a, 'sin'); call require_linear(a, 'sin')
    this = composed(a, sin(a % component(1)))

  end function sine_of

  !===================================================================!
  ! Returns cos(a)
  !===================================================================!

  function cosine_of(a) result(this)

    type(continuous_field), intent(in) :: a
    type(continuous_field)             :: this

    call require_scalar(a, 'cos'); call require_linear(a, 'cos')
    this = composed(a, cos(a % component(1)))

  end function cosine_of

  !===================================================================!
  ! Returns exp(a)
  !===================================================================!

  function exponential_of(a) result(this)

    type(continuous_field), intent(in) :: a
    type(continuous_field)             :: this

    call require_scalar(a, 'exp'); call require_linear(a, 'exp')
    this = composed(a, exp(a % component(1)))

  end function exponential_of

  !===================================================================!
  ! Returns log(a)
  !===================================================================!

  function logarithm_of(a) result(this)

    type(continuous_field), intent(in) :: a
    type(continuous_field)             :: this

    call require_scalar(a, 'log'); call require_linear(a, 'log')
    this = composed(a, log(a % component(1)))

  end function logarithm_of

  !===================================================================!
  ! Returns sqrt(a)
  !===================================================================!

  function root_of(a) result(this)

    type(continuous_field), intent(in) :: a
    type(continuous_field)             :: this

    call require_scalar(a, 'sqrt'); call require_linear(a, 'sqrt')
    this = composed(a, sqrt(a % component(1)))

  end function root_of

  !===================================================================!
  ! Returns max(c, a), the larger of the number c and a
  !===================================================================!

  function larger_of_number_and_field(c, a) result(this)

    real(dp)              , intent(in) :: c
    type(continuous_field), intent(in) :: a
    type(continuous_field)             :: this

    call require_scalar(a, 'max'); call require_linear(a, 'max')
    this = composed(a, max(c, a % component(1)))

  end function larger_of_number_and_field

  !===================================================================!
  ! Returns the step H(a), of the coordinates alone
  !===================================================================!

  function step_of(a) result(this)

    type(continuous_field), intent(in) :: a
    type(continuous_field)             :: this

    call require_scalar(a, 'heaviside'); call require_linear(a, 'heaviside')
    this = composed(a, heaviside(a % component(1)))

  end function step_of

end module operation_field
