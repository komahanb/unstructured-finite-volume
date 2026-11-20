!=====================================================================!
! The catalogue of the distribution Lagrangian: the design variables
! that span its design space, and the objectives and the constraints
! on the manifold of an image, from which a partition Lagrangian's minimization
! statement is written
!
!      minimize over the design variables x   J(x) = sum of int f
!      subject to                             c(x) = 0, c(x) <= 0
!
!      L_r = sum over objectives of int f + sum over constraints of lambda c
!
! An objective is a functional, J = int f over the image's manifold,
! and the catalogue states its integrand f. A constraint is a function
! on the manifold, c = 0 or c <= 0, and the catalogue states c, the
! images it restricts and the name of its multiplier. The uniform
! distribution is itself in the catalogue, its objective and its
! constraint; each partition Lagrangian of a machine or a program
! adds others.
!
! A design variable is classified on four orthogonal axes: its value
! set (continuous, integer, an assignment, a permutation, a category),
! its support (the statement, an image, a cut, a point, an instant),
! what it varies (sizing, shape, topology, trajectory, control, or
! nothing, an auxiliary variable of an epigraph) and the stage at which
! it is chosen (before the run, at its start, during it). What the
! statement does not choose is no design variable: the density n is
! the state, the speeds measured are random inputs, N and the bodies'
! ends are data.
!
!      design variable     coordinates     value set    support   varies      stage
!      cut_position        s_1 .. s_(P-1)  continuous   cut       shape       start
!      incidence_share     f_kr, r < P     continuous   point     topology    start
!      time_bound          T               continuous   statement auxiliary   start
!      image_frequency     f_1 .. f_P      continuous   image     sizing      start
!      round_count         K               integer      statement trajectory  start
!      move_bound          C               continuous   statement auxiliary   start
!
! The rate of image r is c_r, times f_r where the frequencies are
! design variables.
!
! The partition is the incidence of the points and the images, the
! share f_kr of point k's degrees of freedom on image r; the cuts and
! the images' loads are its views. A partition design states them on
! each image (state_partition): cut_position the ordered incidence of
! one axis, its coordinates the cuts, the loads their differences;
! incidence_share the incidence itself, image P's share of each point
! the rest, 1 - sum of f_kr, the load n_r = sum of w_k f_kr and the
! cuts the cumulative loads, the monotone plan of those loads. The
! quantity an image owns is the cumulative density between its cuts
! on the axis, and sum of q_k w_k f_kr of the incidence.
!
!      objective           f on image r
!      load_energy         n^2 / (2 c_r f_r)
!      makespan            T / P, the sum over the images T
!      exchange_volume     alpha s_r, each cut
!      migration_cost      a (s_r - s_r^0)^2 / 2, each cut
!      phase_energy        beta (V(s_r) - V(s_(r-1)))^2 / (2 c_r)
!      edge_exposure       alpha_e sum over edges of (1 / P - f_kr f_(k+1)r)
!      move_time           C / (S P), the sum over the images C / S
!
!      constraint          c on image r                           multiplier
!      density_law         n - (s_r - s_(r-1)) = 0                lambda_r
!      share_bound         -f_kr <= 0, of the incidence           nu_share_r
!      share_support       f_kr <= 0 beyond one step, of the      nu_support_r
!                          incidence, with the bound zero: r holds
!                          neither k nor a neighbour of k in the
!                          plan before, the uniform one at first
!      pinned_cut          s_k - S = 0                            kappa
!      memory_capacity     M(s_r) - M(s_(r-1)) - M_r <= 0          mu_memory_r
!      undivided_body      s_(b-1) - B_1 <= 0, B_2 - s_b <= 0      mu_body_r
!                          1 - f_kb <= 0 of its points, of the incidence
!      absent_image        s_a - s_(a-1) <= 0                      mu_absent_a
!      image_time          (s_r - s_(r-1)) / (c_r f_r) - T <= 0    mu_time_r
!      power_cap           sum of k f_r^3 - W <= 0                 mu_power
!      link_time           alpha d_r K + beta b B_r - C <= 0       mu_link_r, two
!                          components, B_r sent and B_r received
!      transit_memory      b A_r - K sigma_r <= 0                  mu_transit_r
!      round_bound         1 - K <= 0                              mu_rounds
!
! The last three, with the rounds K, the bound C and the move's time,
! state the move Lagrangian: the least time of the move from the cuts
! before to the cuts now, in K rounds that end on every image
! together. Beside the load energy, whose derivative along a cut is
! the jump of the images' times there, the move's time divided by the
! S steps the partition serves gives the partition its cost of
! reaching it, so that one solve weighs balance against the move. Image r sends and receives the degrees of freedom of the
! pieces it shares with the other images, B_r the larger and A_r those
! it receives, one message a round to each of its d_r partners, and
! receives in a round at most its free memory sigma_r, its memory less
! what it owned before.
!
! Each entry pairs a demand of the program (distribution_program) with
! a supply of the machine (distribution_machine), and its multiplier is
! the rate at which the one is exchanged for the other. An entry reads
! both from the image it is stated on, so that it contains no data of
! either side:
!
!      entry               the program's demand          the machine's supply
!      load_energy         the load n                    the rate c_r f_r
!      memory_capacity     memory per degree of freedom  the memory M_r of image r
!      exchange_volume     the values a cut exposes      the time of one value, stated or by the byte time
!      migration_cost      the cuts of its previous run, the time of one degree of freedom moved, stated
!                          the bytes b of a degree of    or the byte time beta measured, times b
!                          freedom moved
!      phase_energy        second-phase work per dof     the rate c_r
!      undivided_body      the ends of a body            -
!      pinned_cut          a preferred cut               -
!      absent_image        -                             an image without capacity
!      image_time          the load                      the rate, under the bound T
!      power_cap           -                             the power k f_r^3 under the cap W
!      link_time           the bytes b of a degree of    the latency alpha and the byte time beta
!                          freedom moved, the cuts before
!      transit_memory      b, the memory owned before    the memory M_r of image r
!
! Each entry is verified by its partition Lagrangian in rank_distribution, whose
! cuts equal the closed form of the conditions of Karush, Kuhn and
! Tucker. Each describes itself, the text a telemetry layer exposes,
! and reports the quantity it states.
!=====================================================================!

module distribution_catalogue

  use util_precision      , only : dp
  use operation_manifold  , only : continuous_manifold
  use operation_field     , only : continuous_field, discrete_field, max
  use operation_field     , only : operator(+), operator(-), operator(*), operator(/)
  use operation_lagrangian, only : continuous_residual
  use distribution_program, only : program_demand
  use distribution_machine, only : machine_supply

  implicit none

  private
  public :: ranked_image, objective, constraint, any_objective, any_constraint
  public :: design_variable, any_design, classification
  public :: cut_position, incidence_share, time_bound, image_frequency, round_count, move_bound
  public :: load_energy, exchange_volume, migration_cost, phase_energy, makespan, edge_exposure, move_time
  public :: level_set_cuts, rounded_owners, point_weights, partners_in_move
  public :: density_law, share_bound, share_support, pinned_cut, memory_capacity, undivided_body, absent_image, image_time, power_cap
  public :: link_time, transit_memory, round_bound

  !-------------------------------------------------------------------!
  ! The axes of the classification of a design variable, each a finite
  ! choice
  !-------------------------------------------------------------------!

  ! its value set
  integer, parameter, public :: VALUE_CONTINUOUS = 1, VALUE_INTEGER = 2, VALUE_ASSIGNMENT = 3, &
       &                        VALUE_PERMUTATION = 4, VALUE_CATEGORY = 5

  ! its support
  integer, parameter, public :: SUPPORT_STATEMENT = 1, SUPPORT_IMAGE = 2, SUPPORT_CUT = 3, &
       &                        SUPPORT_POINT = 4, SUPPORT_INSTANT = 5

  ! what it varies
  integer, parameter, public :: VARIES_SIZING = 1, VARIES_SHAPE = 2, VARIES_TOPOLOGY = 3, &
       &                        VARIES_TRAJECTORY = 4, VARIES_CONTROL = 5, VARIES_NOTHING = 6

  ! the stage at which it is chosen
  integer, parameter, public :: STAGE_BEFORE = 1, STAGE_START = 2, STAGE_RUN = 3

  character(len=11), parameter :: VALUE_NAMES(5)   = [character(len=11) :: 'continuous', 'integer', &
       &                                               'assignment', 'permutation', 'category']
  character(len=9) , parameter :: SUPPORT_NAMES(5) = [character(len=9) :: 'statement', 'image', 'cut', &
       &                                               'point', 'instant']
  character(len=10), parameter :: VARIES_NAMES(6)  = [character(len=10) :: 'sizing', 'shape', 'topology', &
       &                                               'trajectory', 'control', 'auxiliary']
  character(len=6) , parameter :: STAGE_NAMES(3)   = [character(len=6) :: 'before', 'start', 'run']

  type :: classification
     integer :: value_set = VALUE_CONTINUOUS
     integer :: support   = SUPPORT_STATEMENT
     integer :: varies    = VARIES_SIZING
     integer :: stage     = STAGE_START
  end type classification

  !-------------------------------------------------------------------!
  ! Image r of P: its manifold [r - 1, r], its density n, its rate,
  ! the cuts as fields of its design, and the program and the machine
  ! whose demand and supply its entries pair
  !-------------------------------------------------------------------!

  type :: ranked_image
     integer                             :: r = 0
     integer                             :: P = 0
     type(program_demand)                :: program
     type(machine_supply)                :: machine
     type(continuous_manifold)           :: omega
     type(continuous_field)              :: density
     type(continuous_field)              :: rate      ! c_r, times f_r where it is a design variable
     type(continuous_field), allocatable :: s(:)
     type(continuous_field), allocatable :: share(:)  ! f_kr of each point k, where the incidence is the design
   contains
     procedure :: load
     procedure :: name_with_rank
  end type ranked_image

  !-------------------------------------------------------------------!
  ! A design variable: the coordinates it adds to the design space,
  ! their start, and its classification
  !-------------------------------------------------------------------!

  type, abstract :: design_variable
   contains
     procedure(design_declare_coordinates), deferred    :: declare_coordinates
     procedure(design_classification_axes), deferred    :: classification_axes
     procedure(design_description), deferred            :: description
     procedure                                          :: scale_image_rate
     procedure                                          :: state_partition
     procedure                                          :: cuts_of_values
     procedure                                          :: expansion_order
     procedure                                          :: print_stated_quantity         => design_print_values
     procedure                                          :: classification_description
  end type design_variable

  !-------------------------------------------------------------------!
  ! An objective, the functional J = int f over the image's manifold
  !-------------------------------------------------------------------!

  type, abstract :: objective
   contains
     procedure(objective_integrand), deferred           :: integrand
     procedure(objective_description), deferred         :: description
     procedure                                          :: print_stated_quantity         => objective_print_values
     procedure                                          :: measures_step                 => objective_measures_step
  end type objective

  !-------------------------------------------------------------------!
  ! A constraint, the function c = 0 or c <= 0 on the image's manifold,
  ! paired in the Lagrangian with its multiplier
  !-------------------------------------------------------------------!

  type, abstract :: constraint
   contains
     procedure(constraint_restricts_image), deferred    :: restricts_image
     procedure(constraint_function_interface), deferred :: constraint_function
     procedure(constraint_multiplier_name), deferred    :: multiplier_name
     procedure(constraint_description), deferred        :: description
     procedure                                          :: move_design_start
     procedure                                          :: print_stated_quantity         => constraint_print_values
  end type constraint

  abstract interface

     ! the names of its coordinates and their start, for the program's
     ! degrees of freedom on the machine's images
     subroutine design_declare_coordinates(this, program, machine, names, starts)
       import :: design_variable, program_demand, machine_supply, dp
       class(design_variable)        , intent(in)  :: this
       type(program_demand)          , intent(in)  :: program
       type(machine_supply)          , intent(in)  :: machine
       character(len=16), allocatable, intent(out) :: names(:)
       real(dp)         , allocatable, intent(out) :: starts(:)
     end subroutine design_declare_coordinates

     ! its value set, support, variation and stage
     function design_classification_axes(this) result(axes)
       import :: design_variable, classification
       class(design_variable), intent(in) :: this
       type(classification)               :: axes
     end function design_classification_axes

     ! the design variable, as text
     function design_description(this) result(text)
       import :: design_variable
       class(design_variable), intent(in) :: this
       character(len=:), allocatable      :: text
     end function design_description

     ! the integrand f of the objective on the image
     function objective_integrand(this, image) result(f)
       import :: objective, ranked_image, continuous_field
       class(objective)  , intent(in) :: this
       type(ranked_image), intent(in) :: image
       type(continuous_field)         :: f
     end function objective_integrand

     ! the objective and its data, read from the program and the machine, as text
     function objective_description(this, program, machine) result(text)
       import :: objective, program_demand, machine_supply
       class(objective), intent(in)  :: this
       type(program_demand), intent(in) :: program
       type(machine_supply), intent(in) :: machine
       character(len=:), allocatable :: text
     end function objective_description

     ! whether the constraint restricts the image
     logical function constraint_restricts_image(this, image)
       import :: constraint, ranked_image
       class(constraint) , intent(in) :: this
       type(ranked_image), intent(in) :: image
     end function constraint_restricts_image

     ! the function c of the constraint on the image
     function constraint_function_interface(this, image) result(c)
       import :: constraint, ranked_image, continuous_residual
       class(constraint) , intent(in) :: this
       type(ranked_image), intent(in) :: image
       type(continuous_residual)      :: c
     end function constraint_function_interface

     ! the name of its multiplier on the image
     function constraint_multiplier_name(this, image) result(text)
       import :: constraint, ranked_image
       class(constraint) , intent(in) :: this
       type(ranked_image), intent(in) :: image
       character(len=:), allocatable  :: text
     end function constraint_multiplier_name

     ! the constraint and its data, read from the program and the machine, as text
     function constraint_description(this, program, machine) result(text)
       import :: constraint, program_demand, machine_supply
       class(constraint), intent(in) :: this
       type(program_demand), intent(in) :: program
       type(machine_supply), intent(in) :: machine
       character(len=:), allocatable :: text
     end function constraint_description

  end interface

  ! any objective, and any constraint, of a partition Lagrangian's list: the
  ! entries of a list are of different types
  type :: any_objective
     class(objective), allocatable :: entry
  end type any_objective

  type :: any_constraint
     class(constraint), allocatable :: entry
  end type any_constraint

  type :: any_design
     class(design_variable), allocatable :: entry
  end type any_design

  !-------------------------------------------------------------------!
  ! The design variables
  !-------------------------------------------------------------------!

  ! the cuts between the images, s_1 < ... < s_(P-1), started uniform
  type, extends(design_variable) :: cut_position
   contains
     procedure :: declare_coordinates        => cut_declare_coordinates
     procedure :: classification_axes        => cut_classification_axes
     procedure :: description                => cut_description
  end type cut_position

  ! the incidence of the points and the images, f_kr for r < P,
  ! started at the monotone plan of the uniform cuts
  type, extends(design_variable) :: incidence_share
     real(dp), allocatable :: before(:, :)   ! the plan at the step before, the partition's own state
   contains
     procedure :: declare_coordinates        => share_declare_coordinates
     procedure :: classification_axes        => share_classification_axes
     procedure :: description                => share_description
     procedure :: state_partition            => share_state_partition
     procedure :: cuts_of_values             => share_cuts_of_values
     procedure :: expansion_order            => share_expansion_order
     procedure :: print_stated_quantity      => share_print_values
  end type incidence_share

  ! a bound T on every image's time, the epigraph of the makespan,
  ! started at the largest time of the uniform cuts
  type, extends(design_variable) :: time_bound
   contains
     procedure :: declare_coordinates        => bound_declare_coordinates
     procedure :: classification_axes        => bound_classification_axes
     procedure :: description                => bound_description
     procedure :: print_stated_quantity               => bound_print_values
  end type time_bound

  ! the frequency f_r of each image's cores, its rate c_r f_r
  type, extends(design_variable) :: image_frequency
     real(dp) :: start = 1.0_dp
   contains
     procedure :: declare_coordinates        => frequency_declare_coordinates
     procedure :: classification_axes        => frequency_classification_axes
     procedure :: description                => frequency_description
     procedure :: scale_image_rate           => frequency_scale_image_rate
     procedure :: print_stated_quantity               => frequency_print_values
  end type image_frequency

  ! the number of rounds K of a move from the cuts before, each round
  ! ending on every image together, started at one
  type, extends(design_variable) :: round_count
   contains
     procedure :: declare_coordinates        => round_declare_coordinates
     procedure :: classification_axes        => round_classification_axes
     procedure :: description                => round_description
     procedure :: print_stated_quantity      => round_print_values
  end type round_count

  ! a bound C on every image's time in a move, the epigraph of the move's
  ! time, started at zero
  type, extends(design_variable) :: move_bound
   contains
     procedure :: declare_coordinates        => move_bound_declare_coordinates
     procedure :: classification_axes        => move_bound_classification_axes
     procedure :: description                => move_bound_description
     procedure :: print_stated_quantity      => move_bound_print_values
  end type move_bound

  !-------------------------------------------------------------------!
  ! The objectives
  !-------------------------------------------------------------------!

  ! the energy of the load, n^2 / (2 c_r): its least value makes the
  ! time of every image the same
  type, extends(objective) :: load_energy
   contains
     procedure :: integrand                  => energy_integrand
     procedure :: description                => energy_description
  end type load_energy

  ! the makespan, the bound T on every image's time: T / P on each image
  type, extends(objective) :: makespan
   contains
     procedure :: integrand                  => makespan_integrand
     procedure :: description                => makespan_description
     procedure :: measures_step              => makespan_measures_step
  end type makespan

  ! the time of the values exchanged at each cut: the program's values
  ! exposed times the machine's time of one value
  type, extends(objective) :: exchange_volume
   contains
     procedure :: integrand                  => exchange_integrand
     procedure :: description                => exchange_description
  end type exchange_volume

  ! the degrees of freedom moved from the cuts before, a (s_r - s_r^0)^2 / 2
  type, extends(objective) :: migration_cost
     real(dp), allocatable :: before(:)   ! the cuts at the previous instant, the partition's own state
   contains
     procedure :: integrand                  => migration_integrand
     procedure :: description                => migration_description
  end type migration_cost

  ! the time of a move, the bound C, over the S steps the partition
  ! serves: C / (S P) on each image
  type, extends(objective) :: move_time
     real(dp) :: steps = 1.0_dp
   contains
     procedure :: integrand                  => move_time_integrand
     procedure :: description                => move_time_description
  end type move_time

  ! the energy of a second phase of other work V, beta V^2 / (2 c_r)
  type, extends(objective) :: phase_energy
     real(dp)              :: beta = 1.0_dp
     real(dp), allocatable :: work(:)     ! the solver's second-phase work per degree of freedom, by body
   contains
     procedure :: integrand                  => phase_integrand
     procedure :: description                => phase_description
     procedure :: print_stated_quantity               => phase_print_values
  end type phase_energy

  ! the values the incidence exposes across the program's edges, the
  ! time alpha_e of one edge whose ends lie on different images
  type, extends(objective) :: edge_exposure
     real(dp) :: weight = 0.0_dp
   contains
     procedure :: integrand                  => exposure_integrand
     procedure :: description                => exposure_description
  end type edge_exposure

  !-------------------------------------------------------------------!
  ! The constraints
  !-------------------------------------------------------------------!

  ! the density of the image its load: n - (s_r - s_(r-1)) = 0
  type, extends(constraint) :: density_law
   contains
     procedure :: restricts_image            => law_restricts_image
     procedure :: constraint_function        => law_constraint_function
     procedure :: multiplier_name            => law_multiplier_name
     procedure :: description                => law_description
  end type density_law

  ! the shares of the incidence never negative, image P's the rest
  type, extends(constraint) :: share_bound
   contains
     procedure :: restricts_image            => bound_restricts_image
     procedure :: constraint_function        => bound_constraint_function
     procedure :: multiplier_name            => bound_multiplier_name
     procedure :: description                => share_bound_description
  end type share_bound

  ! the support of the incidence: a point shared only among the images
  ! within one step of it, those holding it or a neighbour of it in the
  ! starting plan, so that an image holds the shares of its own points
  ! and the solve moves work between neighbours alone
  type, extends(constraint) :: share_support
     real(dp), allocatable :: before(:, :)   ! the plan at the step before, the centre of the support
   contains
     procedure :: restricts_image            => support_restricts_image
     procedure :: constraint_function        => support_constraint_function
     procedure :: multiplier_name            => support_multiplier_name
     procedure :: description                => share_support_description
     procedure, private, non_overridable :: support_centre
  end type share_support

  ! a cut pinned at a value: s_k - S = 0
  type, extends(constraint) :: pinned_cut
     integer  :: cut = 1
     real(dp) :: at  = 0.0_dp
   contains
     procedure :: restricts_image            => pin_restricts_image
     procedure :: constraint_function        => pin_constraint_function
     procedure :: multiplier_name            => pin_multiplier_name
     procedure :: description                => pin_description
     procedure :: move_design_start          => pin_move_design_start
     procedure :: print_stated_quantity               => pin_print_values
  end type pinned_cut

  ! the memory of each image at most its capacity: M(s_r) - M(s_(r-1))
  ! - M_r <= 0, M the cumulative memory, piecewise along the bodies
  type, extends(constraint) :: memory_capacity
   contains
     procedure :: restricts_image            => memory_restricts_image
     procedure :: constraint_function        => memory_constraint_function
     procedure :: multiplier_name            => memory_multiplier_name
     procedure :: description                => memory_description
     procedure :: print_stated_quantity               => memory_print_values
  end type memory_capacity

  ! a body of the program undivided on image b: its ends B_1 and B_2
  ! within [s_(b-1), s_b]
  type, extends(constraint) :: undivided_body
     integer :: body  = 1
     integer :: image = 1
   contains
     procedure :: restricts_image            => body_restricts_image
     procedure :: constraint_function        => body_constraint_function
     procedure :: multiplier_name            => body_multiplier_name
     procedure :: description                => body_description
  end type undivided_body

  ! the time of each image at most the bound: (s_r - s_(r-1)) / rate - T <= 0
  type, extends(constraint) :: image_time
   contains
     procedure :: restricts_image            => time_restricts_image
     procedure :: constraint_function        => time_constraint_function
     procedure :: multiplier_name            => time_multiplier_name
     procedure :: description                => time_description
  end type image_time

  ! the power of the images at most a cap: sum of k f_r^3 - W <= 0,
  ! stated once, the frequencies being the one design's
  type, extends(constraint) :: power_cap
   contains
     procedure :: restricts_image            => power_restricts_image
     procedure :: constraint_function        => power_constraint_function
     procedure :: multiplier_name            => power_multiplier_name
     procedure :: description                => power_description
  end type power_cap

  ! an image the machine reports without capacity: its load at most zero
  type, extends(constraint) :: absent_image
   contains
     procedure :: restricts_image            => absent_restricts_image
     procedure :: constraint_function        => absent_constraint_function
     procedure :: multiplier_name            => absent_multiplier_name
     procedure :: description                => absent_description
  end type absent_image

  ! the time of each image's links in a move from the cuts before at
  ! most the bound: alpha d_r K + beta b B_r - C <= 0, d_r its partners
  ! and B_r the larger of the degrees of freedom it sends and receives,
  ! stated as two laws, the sent and the received each at most the
  ! bound, so that the epigraph replaces the corner of the larger
  type, extends(constraint) :: link_time
     real(dp), allocatable :: before(:)     ! the cuts the move begins from, the partition's state before
     integer , allocatable :: partners(:)   ! d_r, the other images each image shares a piece with
   contains
     procedure :: restricts_image            => link_restricts_image
     procedure :: constraint_function        => link_constraint_function
     procedure :: multiplier_name            => link_multiplier_name
     procedure :: description                => link_description
     procedure :: print_stated_quantity      => link_print_values
  end type link_time

  ! the memory in transit of each image in a round at most its free
  ! memory: b A_r - K sigma_r <= 0, A_r the degrees of freedom it
  ! receives and sigma_r its memory less what it owned before
  type, extends(constraint) :: transit_memory
     real(dp), allocatable :: before(:)     ! the cuts the move begins from
   contains
     procedure :: restricts_image            => transit_restricts_image
     procedure :: constraint_function        => transit_constraint_function
     procedure :: multiplier_name            => transit_multiplier_name
     procedure :: description                => transit_description
  end type transit_memory

  ! at least one round: 1 - K <= 0, stated once
  type, extends(constraint) :: round_bound
   contains
     procedure :: restricts_image            => rounds_restricts_image
     procedure :: constraint_function        => rounds_constraint_function
     procedure :: multiplier_name            => rounds_multiplier_name
     procedure :: description                => rounds_description
  end type round_bound

contains

  !===================================================================!
  ! The image: its load s_r - s_(r-1), with s_0 = 0 and s_P = N, and
  ! the name of a multiplier on it
  !===================================================================!

  function load(this) result(d)

    class(ranked_image), intent(in) :: this
    type(continuous_field)          :: d

    if (this % r == 1) then
       d = this % s(1) - 0.0_dp
    else if (this % r == this % P) then
       d = this % program % degrees_of_freedom() - this % s(this % P - 1)
    else
       d = this % s(this % r) - this % s(this % r - 1)
    end if

  end function load

  function name_with_rank(this, prefix) result(text)
    class(ranked_image), intent(in) :: this
    character(len=*)   , intent(in) :: prefix
    character(len=:), allocatable   :: text
    character(len=12)               :: digits
    write(digits, '(i0)') this % r
    text = prefix // '_' // trim(digits)
  end function name_with_rank

  !===================================================================!
  ! The defaults: the start of the design unchanged, and nothing to
  ! report beyond the cuts
  !===================================================================!

  subroutine objective_print_values(this, cut, program, machine, solution)
    class(objective)    , intent(in) :: this
    real(dp)            , intent(in) :: cut(0:)
    type(program_demand), intent(in) :: program
    type(machine_supply), intent(in) :: machine
    type(discrete_field), intent(in) :: solution
  end subroutine objective_print_values

  ! whether the objective measures the step itself, the balance the load
  ! energy of the uniform distribution measures otherwise: none but the
  ! makespan does
  logical function objective_measures_step(this)
    class(objective), intent(in) :: this
    objective_measures_step = .false.
  end function objective_measures_step

  logical function makespan_measures_step(this)
    class(makespan), intent(in) :: this
    makespan_measures_step = .true.
  end function makespan_measures_step

  subroutine constraint_print_values(this, cut, program, machine, solution)
    class(constraint)   , intent(in) :: this
    real(dp)            , intent(in) :: cut(0:)
    type(program_demand), intent(in) :: program
    type(machine_supply), intent(in) :: machine
    type(discrete_field), intent(in) :: solution
  end subroutine constraint_print_values

  subroutine move_design_start(this, program, names, starts)
    class(constraint)   , intent(in)    :: this
    type(program_demand), intent(in)    :: program
    character(len=*)    , intent(in)    :: names(:)
    real(dp)            , intent(inout) :: starts(:)
  end subroutine move_design_start

  !===================================================================!
  ! The defaults of a design variable: the rate unchanged, nothing to
  ! report beyond the cuts, and its classification as text
  !===================================================================!

  subroutine scale_image_rate(this, image)
    class(design_variable), intent(in)    :: this
    type(ranked_image)    , intent(inout) :: image
  end subroutine scale_image_rate

  !===================================================================!
  ! A partition design: the cuts, and the shares where they are its
  ! coordinates, as fields of the design on the image's manifold; the
  ! cuts from the values of its coordinates; and the order of the
  ! design's expansion, two terms by default. A design that is no
  ! partition has none of them.
  !===================================================================!

  subroutine state_partition(this, image)
    class(design_variable), intent(in)    :: this
    type(ranked_image)    , intent(inout) :: image
    integer                               :: k
    select type (this)
    type is (cut_position)
       allocate(image % s(image % P - 1))
       do k = 1, image % P - 1
          image % s(k) = image % omega % coordinate('s' // digits_of(k))
       end do
    class default
       error stop 'distribution_catalogue: the design is no partition of the points over the images'
    end select
  end subroutine state_partition

  function cuts_of_values(this, values, program, machine) result(cuts)
    class(design_variable), intent(in) :: this
    real(dp)              , intent(in) :: values(:)
    type(program_demand)  , intent(in) :: program
    type(machine_supply)  , intent(in) :: machine
    real(dp), allocatable              :: cuts(:)
    cuts = values(1:machine % image_count() - 1)
  end function cuts_of_values

  integer function expansion_order(this)
    class(design_variable), intent(in) :: this
    expansion_order = 1
  end function expansion_order

  subroutine design_print_values(this, program, P, solution)
    class(design_variable), intent(in) :: this
    type(program_demand)  , intent(in) :: program
    integer               , intent(in) :: P
    type(discrete_field)  , intent(in) :: solution
  end subroutine design_print_values

  function classification_description(this) result(text)
    class(design_variable), intent(in) :: this
    character(len=:), allocatable      :: text
    type(classification)               :: axes
    axes = this % classification_axes()
    text = trim(VALUE_NAMES(axes % value_set)) // ', ' // trim(SUPPORT_NAMES(axes % support)) // ', ' // &
         & trim(VARIES_NAMES(axes % varies)) // ', ' // trim(STAGE_NAMES(axes % stage))
  end function classification_description

  !===================================================================!
  ! The cut positions: shape variables of the images' shares, on the
  ! cuts, continuous, chosen at the start
  !===================================================================!

  subroutine cut_declare_coordinates(this, program, machine, names, starts)
    class(cut_position)           , intent(in)  :: this
    type(program_demand)          , intent(in)  :: program
    type(machine_supply)          , intent(in)  :: machine
    character(len=16), allocatable, intent(out) :: names(:)
    real(dp)         , allocatable, intent(out) :: starts(:)
    integer                                     :: k, P
    P = machine % image_count()
    allocate(names(P - 1), starts(P - 1))
    do k = 1, P - 1
       write(names(k), '(a,i0)') 's', k
       starts(k) = real(k, dp) * program % degrees_of_freedom() / real(P, dp)
    end do
  end subroutine cut_declare_coordinates

  function cut_classification_axes(this) result(axes)
    class(cut_position), intent(in) :: this
    type(classification)            :: axes
    axes = classification(VALUE_CONTINUOUS, SUPPORT_CUT, VARIES_SHAPE, STAGE_START)
  end function cut_classification_axes

  function cut_description(this) result(text)
    class(cut_position), intent(in) :: this
    character(len=:), allocatable   :: text
    text = 'cut position, s_1 .. s_(P-1)'
  end function cut_description

  !===================================================================!
  ! The incidence shares: the share f_kr of point k on image r, of the
  ! point, continuous (the relaxation of an assignment), varying the
  ! topology of the incidence, chosen at the start; started at the
  ! monotone plan of the uniform cuts, f_kr the part of point k's
  ! degrees of freedom [W_(k-1), W_k] in image r's [(r-1) N / P, r N / P]
  !===================================================================!

  subroutine share_declare_coordinates(this, program, machine, names, starts)
    class(incidence_share)        , intent(in)  :: this
    type(program_demand)          , intent(in)  :: program
    type(machine_supply)          , intent(in)  :: machine
    character(len=16), allocatable, intent(out) :: names(:)
    real(dp)         , allocatable, intent(out) :: starts(:)
    real(dp), allocatable                       :: f(:, :)
    integer                                     :: k, r, P, m
    P = machine % image_count()
    f = starting_shares(program, P)
    if (allocated(this % before)) f = this % before
    allocate(names(size(f, 1) * (P - 1)), starts(size(f, 1) * (P - 1)))
    do k = 1, size(f, 1)
       do r = 1, P - 1
          m         = (k - 1) * (P - 1) + r
          names(m)  = 'share_' // digits_of(k) // '_' // digits_of(r)
          starts(m) = f(k, r)
       end do
    end do
  end subroutine share_declare_coordinates

  ! the starting plan of the incidence: the share of each point on each
  ! image of equal loads, the uniform cuts of the whole
  pure function starting_shares(program, P) result(f)
    type(program_demand), intent(in) :: program
    integer             , intent(in) :: P
    real(dp), allocatable            :: f(:, :), w(:)
    real(dp)                         :: N, below, low, high
    integer                          :: k, r
    w = point_weights(program)
    N = sum(w)
    allocate(f(size(w), P))
    below = 0.0_dp
    do k = 1, size(w)
       do r = 1, P
          low     = real(r - 1, dp) * N / real(P, dp)
          high    = real(r, dp) * N / real(P, dp)
          f(k, r) = max(0.0_dp, min(below + w(k), high) - max(below, low)) / w(k)
       end do
       below = below + w(k)
    end do
  end function starting_shares

  ! the support of the incidence: whether image r may share point k,
  ! r holding k or a neighbour of k in the plan f
  pure function support_of(program, f) result(reachable)
    type(program_demand), intent(in) :: program
    real(dp)            , intent(in) :: f(:, :)
    logical, allocatable             :: reachable(:, :)
    integer, allocatable             :: edges(:, :)
    integer                          :: e
    reachable  = f > 0.0_dp
    edges = program % point_edges()
    do e = 1, size(edges, 2)
       reachable(edges(1, e), :) = reachable(edges(1, e), :) .or. f(edges(2, e), :) > 0.0_dp
       reachable(edges(2, e), :) = reachable(edges(2, e), :) .or. f(edges(1, e), :) > 0.0_dp
    end do
  end function support_of

  function share_classification_axes(this) result(axes)
    class(incidence_share), intent(in) :: this
    type(classification)               :: axes
    axes = classification(VALUE_CONTINUOUS, SUPPORT_POINT, VARIES_TOPOLOGY, STAGE_START)
  end function share_classification_axes

  function share_description(this) result(text)
    class(incidence_share), intent(in) :: this
    character(len=:), allocatable      :: text
    text = 'incidence share, f_kr of point k on image r'
  end function share_description

  ! the shares of each point on the image, image P's the rest, and the
  ! cuts the cumulative loads
  subroutine share_state_partition(this, image)
    class(incidence_share), intent(in)    :: this
    type(ranked_image)    , intent(inout) :: image
    type(continuous_field), allocatable   :: f(:, :)
    type(continuous_field)                :: rest
    real(dp), allocatable                 :: w(:)
    integer                               :: k, q, P
    P = image % P
    w = point_weights(image % program)
    allocate(f(size(w), P), image % s(P - 1))
    do k = 1, size(w)
       rest = 1.0_dp + 0.0_dp * image % omega % coordinate('share_1_1')
       do q = 1, P - 1
          f(k, q) = image % omega % coordinate('share_' // digits_of(k) // '_' // digits_of(q))
          rest    = rest - f(k, q)
       end do
       f(k, P) = rest
    end do
    image % share = f(:, image % r)
    rest = 0.0_dp * f(1, 1)
    do q = 1, P - 1
       do k = 1, size(w)
          rest = rest + w(k) * f(k, q)
       end do
       image % s(q) = rest
    end do
  end subroutine share_state_partition

  ! the cuts, the cumulative loads of the shares' values
  function share_cuts_of_values(this, values, program, machine) result(cuts)
    class(incidence_share), intent(in) :: this
    real(dp)              , intent(in) :: values(:)
    type(program_demand)  , intent(in) :: program
    type(machine_supply)  , intent(in) :: machine
    real(dp), allocatable              :: cuts(:), w(:), f(:, :)
    integer                            :: q, P
    P    = machine % image_count()
    w    = point_weights(program)
    f    = reshape(values(1:size(w) * (P - 1)), [P - 1, size(w)])
    cuts = [(sum(w * f(q, :)) , q = 1, P - 1)]
    do q = 2, P - 1
       cuts(q) = cuts(q - 1) + cuts(q)
    end do
  end function share_cuts_of_values

  ! the shares are many, one a point and an image: the design's
  ! expansion of one term, its iteration by the BFGS update
  integer function share_expansion_order(this)
    class(incidence_share), intent(in) :: this
    share_expansion_order = 0
  end function share_expansion_order

  ! the incidence read from the points, the field view: the image of
  ! each point's largest share, a point split where that share is below
  ! one by more than the resolution of the design's stop, the root of
  ! the arithmetic's; the points split, and the exposure sum over the
  ! program's edges (k, l) of 1 - sum over r of f_kr f_lr, on the chain
  ! one for each cut of an ordered plan
  subroutine share_print_values(this, program, P, solution)
    class(incidence_share), intent(in) :: this
    type(program_demand)  , intent(in) :: program
    integer               , intent(in) :: P
    type(discrete_field)  , intent(in) :: solution
    real(dp), allocatable              :: f(:, :)
    logical , allocatable              :: split(:)
    character(len=:), allocatable      :: owners
    integer , allocatable              :: edges(:, :)
    integer                            :: K, kk
    edges  = program % point_edges()
    f      = shares_found(solution, P)
    K      = size(f, 1)
    split  = maxval(f, dim=2) < 1.0_dp - sqrt(epsilon(1.0_dp))
    owners = ''
    do kk = 1, K
       owners = owners // merge('*', achar(iachar('0') + maxloc(f(kk, :), dim=1)), split(kk))
    end do
    write(*,'(a,a)')       '   image of each point        ', owners
    write(*,'(a,i0,a,i0)') '   points split, *            ', count(split), ' of ', K
    write(*,'(a,f10.4)')   '   exposure, edges            ', sum([(1.0_dp - sum(f(edges(1, kk), :) * f(edges(2, kk), :)), kk = 1, size(edges, 2))])
    write(*,'(a,es10.3)')  '   least share                ', minval(f)
  end subroutine share_print_values

  !===================================================================!
  ! The time bound: an auxiliary variable of the epigraph of the
  ! makespan, of the statement, continuous, chosen at the start
  !===================================================================!

  subroutine bound_declare_coordinates(this, program, machine, names, starts)
    class(time_bound)             , intent(in)  :: this
    type(program_demand)          , intent(in)  :: program
    type(machine_supply)          , intent(in)  :: machine
    character(len=16), allocatable, intent(out) :: names(:)
    real(dp)         , allocatable, intent(out) :: starts(:)
    names  = [character(len=16) :: 'T']
    starts = [program % degrees_of_freedom() / (real(machine % image_count(), dp) * minval(machine % speed))]
  end subroutine bound_declare_coordinates

  function bound_classification_axes(this) result(axes)
    class(time_bound), intent(in) :: this
    type(classification)          :: axes
    axes = classification(VALUE_CONTINUOUS, SUPPORT_STATEMENT, VARIES_NOTHING, STAGE_START)
  end function bound_classification_axes

  function bound_description(this) result(text)
    class(time_bound), intent(in) :: this
    character(len=:), allocatable :: text
    text = 'time bound, T'
  end function bound_description

  subroutine bound_print_values(this, program, P, solution)
    class(time_bound)   , intent(in) :: this
    type(program_demand)  , intent(in) :: program
    integer             , intent(in) :: P
    type(discrete_field), intent(in) :: solution
    type(discrete_field)             :: chosen
    chosen = solution % fields(['T'])
    write(*,'(a,f10.4)') '   time bound T              ', chosen % value(1, 1)
  end subroutine bound_print_values

  !===================================================================!
  ! The image frequencies: sizing variables of the images, continuous,
  ! chosen at the start, each multiplying its image's rate
  !===================================================================!

  subroutine frequency_declare_coordinates(this, program, machine, names, starts)
    class(image_frequency)        , intent(in)  :: this
    type(program_demand)          , intent(in)  :: program
    type(machine_supply)          , intent(in)  :: machine
    character(len=16), allocatable, intent(out) :: names(:)
    real(dp)         , allocatable, intent(out) :: starts(:)
    integer                                     :: r, P
    P = machine % image_count()
    allocate(names(P), starts(P))
    do r = 1, P
       write(names(r), '(a,i0)') 'f', r
    end do
    starts = this % start
  end subroutine frequency_declare_coordinates

  function frequency_classification_axes(this) result(axes)
    class(image_frequency), intent(in) :: this
    type(classification)               :: axes
    axes = classification(VALUE_CONTINUOUS, SUPPORT_IMAGE, VARIES_SIZING, STAGE_START)
  end function frequency_classification_axes

  function frequency_description(this) result(text)
    class(image_frequency), intent(in) :: this
    character(len=:), allocatable      :: text
    text = 'image frequency, f_1 .. f_P'
  end function frequency_description

  subroutine frequency_scale_image_rate(this, image)
    class(image_frequency), intent(in)    :: this
    type(ranked_image)    , intent(inout) :: image
    character(len=16)                     :: name
    write(name, '(a,i0)') 'f', image % r
    image % rate = image % rate * image % omega % coordinate(trim(name))
  end subroutine frequency_scale_image_rate

  subroutine frequency_print_values(this, program, P, solution)
    class(image_frequency), intent(in) :: this
    type(program_demand)  , intent(in) :: program
    integer               , intent(in) :: P
    type(discrete_field)  , intent(in) :: solution
    type(discrete_field)               :: chosen
    character(len=16)                  :: names(P)
    integer                            :: r
    do r = 1, P
       write(names(r), '(a,i0)') 'f', r
    end do
    chosen = solution % fields(names)
    write(*,'(a,*(f10.4))') '   frequency                 ', [(chosen % value(1, r), r = 1, P)]
  end subroutine frequency_print_values

  !===================================================================!
  ! The makespan: T / P on each image, T over the P images
  !===================================================================!

  function makespan_integrand(this, image) result(f)
    class(makespan)   , intent(in) :: this
    type(ranked_image), intent(in) :: image
    type(continuous_field)         :: f
    f = image % omega % coordinate('T') / real(image % P, dp)
  end function makespan_integrand

  function makespan_description(this, program, machine) result(text)
    class(makespan), intent(in) :: this
    type(program_demand), intent(in) :: program
    type(machine_supply), intent(in) :: machine
    character(len=:), allocatable :: text
    text = 'makespan, T'
  end function makespan_description

  !===================================================================!
  ! The time of each image at most the bound, on every image
  !===================================================================!

  logical function time_restricts_image(this, image)
    class(image_time) , intent(in) :: this
    type(ranked_image), intent(in) :: image
    time_restricts_image = .true.
  end function time_restricts_image

  function time_constraint_function(this, image) result(c)
    class(image_time) , intent(in) :: this
    type(ranked_image), intent(in) :: image
    type(continuous_residual)      :: c
    c = continuous_residual(image % omega % design(), &
         &                  [image % load() / image % rate - image % omega % coordinate('T')], inequality=.true.)
  end function time_constraint_function

  function time_multiplier_name(this, image) result(text)
    class(image_time) , intent(in) :: this
    type(ranked_image), intent(in) :: image
    character(len=:), allocatable  :: text
    text = image % name_with_rank('mu_time')
  end function time_multiplier_name

  function time_description(this, program, machine) result(text)
    class(image_time), intent(in) :: this
    type(program_demand), intent(in) :: program
    type(machine_supply), intent(in) :: machine
    character(len=:), allocatable :: text
    text = 'image time, (s_r - s_(r-1)) / (c_r f_r) <= T'
  end function time_description

  !===================================================================!
  ! The power cap, stated once on the first image
  !===================================================================!

  logical function power_restricts_image(this, image)
    class(power_cap)  , intent(in) :: this
    type(ranked_image), intent(in) :: image
    power_restricts_image = image % r == 1
  end function power_restricts_image

  function power_constraint_function(this, image) result(c)
    class(power_cap)  , intent(in) :: this
    type(ranked_image), intent(in) :: image
    type(continuous_residual)      :: c
    type(continuous_field)         :: power, f
    character(len=16)              :: name
    integer                        :: r
    do r = 1, image % P
       write(name, '(a,i0)') 'f', r
       f = image % omega % coordinate(trim(name))
       if (r == 1) then
          power = image % machine % power_scale * f * f * f
       else
          power = power + image % machine % power_scale * f * f * f
       end if
    end do
    c = continuous_residual(image % omega % design(), [power - image % machine % power_cap], inequality=.true.)
  end function power_constraint_function

  function power_multiplier_name(this, image) result(text)
    class(power_cap)  , intent(in) :: this
    type(ranked_image), intent(in) :: image
    character(len=:), allocatable  :: text
    text = 'mu_power'
  end function power_multiplier_name

  function power_description(this, program, machine) result(text)
    class(power_cap), intent(in) :: this
    type(program_demand), intent(in) :: program
    type(machine_supply), intent(in) :: machine
    character(len=:), allocatable :: text
    character(len=64)             :: line
    write(line, '(a,f0.4,a,f0.4)') 'power cap, sum of ', machine % power_scale, ' f_r^3 <= ', machine % power_cap
    text = trim(line)
  end function power_description

  !===================================================================!
  ! The energy of the load
  !===================================================================!

  function energy_integrand(this, image) result(f)
    class(load_energy), intent(in) :: this
    type(ranked_image), intent(in) :: image
    type(continuous_field)         :: f
    f = image % density * image % density / (2.0_dp * image % rate)
  end function energy_integrand

  function energy_description(this, program, machine) result(text)
    class(load_energy), intent(in) :: this
    type(program_demand), intent(in) :: program
    type(machine_supply), intent(in) :: machine
    character(len=:), allocatable  :: text
    text = 'load energy, n^2 / (2 c_r f_r)'
  end function energy_description

  !===================================================================!
  ! The volume exchanged: alpha s_r on the image below each cut, zero
  ! on the last
  !===================================================================!

  function exchange_integrand(this, image) result(f)
    class(exchange_volume), intent(in) :: this
    type(ranked_image)    , intent(in) :: image
    type(continuous_field)             :: f
    if (image % r < image % P) then
       f = image % machine % time_to_exchange(real(storage_size(0.0_dp) / 8, dp)) * image % program % exposed &
            & * image % s(image % r)
    else
       f = 0.0_dp * image % s(1)
    end if
  end function exchange_integrand

  function exchange_description(this, program, machine) result(text)
    class(exchange_volume), intent(in) :: this
    type(program_demand)  , intent(in) :: program
    type(machine_supply)  , intent(in) :: machine
    character(len=:), allocatable      :: text
    character(len=48)                  :: line
    write(line, '(a,f0.4)') 'exchange volume, alpha s_r, alpha = ', &
         & machine % time_to_exchange(real(storage_size(0.0_dp) / 8, dp)) * program % exposed
    text = trim(line)
  end function exchange_description

  !===================================================================!
  ! The cost of migration: a (s_r - s_r^0)^2 / 2 on the image below
  ! each cut, zero on the last
  !===================================================================!

  function migration_integrand(this, image) result(f)
    class(migration_cost), intent(in) :: this
    type(ranked_image)   , intent(in) :: image
    type(continuous_field)            :: f
    integer                           :: r
    r = image % r
    if (r < image % P) then
       f = image % machine % time_to_move(image % program % moved) * (image % s(r) - this % before(r)) &
            & * (image % s(r) - this % before(r)) / 2.0_dp
    else
       f = 0.0_dp * image % s(1)
    end if
  end function migration_integrand

  function migration_description(this, program, machine) result(text)
    class(migration_cost), intent(in) :: this
    type(program_demand) , intent(in) :: program
    type(machine_supply) , intent(in) :: machine
    character(len=:), allocatable     :: text
    character(len=96)                 :: line
    write(line, '(a,f0.4,a,*(f0.1,1x))') 'migration cost, a = ', machine % time_to_move(program % moved), ' from ', this % before
    text = trim(line)
  end function migration_description

  !===================================================================!
  ! The energy of a second phase, and each image's work at the cuts
  ! found
  !===================================================================!

  function phase_integrand(this, image) result(f)
    class(phase_energy), intent(in) :: this
    type(ranked_image) , intent(in) :: image
    type(continuous_field)          :: f
    type(continuous_field)          :: V
    V = quantity_owned(image, this % work)
    f = this % beta * V * V / (2.0_dp * image % rate)
  end function phase_integrand

  function phase_description(this, program, machine) result(text)
    class(phase_energy), intent(in) :: this
    type(program_demand), intent(in) :: program
    type(machine_supply), intent(in) :: machine
    character(len=:), allocatable   :: text
    character(len=48)               :: line
    write(line, '(a,f0.4)') 'phase energy, beta = ', this % beta
    text = trim(line)
  end function phase_description

  !===================================================================!
  ! The exposure of the incidence on the program's graph of points, the
  ! chain where it states none: an edge (k, l) exposes 1 - sum over r
  ! of f_kr f_lr, the part of its ends on different images, zero where
  ! both lie whole on one image; on the chain, one at each cut of an
  ! ordered plan, within a point or at its end; image r states its
  ! part, 1 / P - f_kr f_lr. Of the incidence alone: the cuts expose
  ! nothing else.
  !===================================================================!

  function exposure_integrand(this, image) result(f)
    class(edge_exposure), intent(in) :: this
    type(ranked_image)  , intent(in) :: image
    type(continuous_field)           :: f
    integer, allocatable             :: edges(:, :)
    integer                          :: e
    if (.not. allocated(image % share)) then
       error stop 'distribution_catalogue: the exposure of the edges reads the incidence, partition=incidence_share'
    end if
    edges = image % program % point_edges()
    f     = 0.0_dp * image % share(1)
    do e = 1, size(edges, 2)
       f = f + this % weight * (1.0_dp / real(image % P, dp) - image % share(edges(1, e)) * image % share(edges(2, e)))
    end do
  end function exposure_integrand

  function exposure_description(this, program, machine) result(text)
    class(edge_exposure), intent(in) :: this
    type(program_demand), intent(in) :: program
    type(machine_supply), intent(in) :: machine
    character(len=:), allocatable    :: text
    character(len=64)                :: line
    write(line, '(a,es10.3)') 'edge exposure, alpha_e = ', this % weight
    text = trim(line)
  end function exposure_description

  subroutine phase_print_values(this, cut, program, machine, solution)
    class(phase_energy) , intent(in) :: this
    real(dp)            , intent(in) :: cut(0:)
    type(program_demand), intent(in) :: program
    type(machine_supply), intent(in) :: machine
    type(discrete_field), intent(in) :: solution
    integer                          :: r
    write(*,'(a,*(f10.4))') '   second-phase work         ', &
         & quantity_by_image(cut, program, machine % image_count(), this % work, solution)
  end subroutine phase_print_values

  !===================================================================!
  ! The density law, on every image
  !===================================================================!

  logical function law_restricts_image(this, image)
    class(density_law), intent(in) :: this
    type(ranked_image), intent(in) :: image
    law_restricts_image = .true.
  end function law_restricts_image

  function law_constraint_function(this, image) result(c)
    class(density_law), intent(in) :: this
    type(ranked_image), intent(in) :: image
    type(continuous_residual)      :: c
    c = continuous_residual(image % omega, [image % density - image % load()])
  end function law_constraint_function

  function law_multiplier_name(this, image) result(text)
    class(density_law), intent(in) :: this
    type(ranked_image), intent(in) :: image
    character(len=:), allocatable  :: text
    text = image % name_with_rank('lambda')
  end function law_multiplier_name

  function law_description(this, program, machine) result(text)
    class(density_law), intent(in) :: this
    type(program_demand), intent(in) :: program
    type(machine_supply), intent(in) :: machine
    character(len=:), allocatable  :: text
    text = 'density law, n - (s_r - s_(r-1)) = 0'
  end function law_description

  !===================================================================!
  ! The bound of the incidence: each share of the image never negative,
  ! image P's share the rest of each point, on every image where the
  ! incidence is the design
  !===================================================================!

  logical function bound_restricts_image(this, image)
    class(share_bound), intent(in) :: this
    type(ranked_image), intent(in) :: image
    bound_restricts_image = allocated(image % share)
  end function bound_restricts_image

  function bound_constraint_function(this, image) result(c)
    class(share_bound), intent(in) :: this
    type(ranked_image), intent(in) :: image
    type(continuous_residual)      :: c
    integer                        :: k
    c = continuous_residual(image % omega % design(), [(0.0_dp - image % share(k), k = 1, size(image % share))], &
         &                  inequality=.true.)
  end function bound_constraint_function

  function bound_multiplier_name(this, image) result(text)
    class(share_bound), intent(in) :: this
    type(ranked_image), intent(in) :: image
    character(len=:), allocatable  :: text
    text = image % name_with_rank('nu_share')
  end function bound_multiplier_name

  function share_bound_description(this, program, machine) result(text)
    class(share_bound), intent(in) :: this
    type(program_demand), intent(in) :: program
    type(machine_supply), intent(in) :: machine
    character(len=:), allocatable  :: text
    text = 'share bound, -f_kr <= 0'
  end function share_bound_description

  !===================================================================!
  ! The support of the incidence: on each image, its share of every
  ! point beyond one step, a point neither it nor a neighbour of the
  ! point reachable in the starting plan, is at most zero, and with the
  ! share bound zero. Stated as a bound, it reads the last image's
  ! share, the rest of each point, as it reads every other: an
  ! equality on the design is a single coordinate pinned
  !===================================================================!

  logical function support_restricts_image(this, image)
    class(share_support), intent(in) :: this
    type(ranked_image)  , intent(in) :: image
    logical, allocatable             :: reachable(:, :)
    support_restricts_image = .false.
    if (.not. allocated(image % share)) return
    reachable = support_of(image % program, this % support_centre(image))
    support_restricts_image = .not. all(reachable(:, image % r))
  end function support_restricts_image

  function support_constraint_function(this, image) result(c)
    class(share_support), intent(in) :: this
    type(ranked_image)  , intent(in) :: image
    type(continuous_residual)        :: c
    logical, allocatable             :: reachable(:, :)
    integer, allocatable             :: beyond(:)
    integer                          :: k
    reachable   = support_of(image % program, this % support_centre(image))
    beyond = pack([(k, k = 1, size(image % share))], .not. reachable(:, image % r))
    c = continuous_residual(image % omega % design(), [(image % share(beyond(k)), k = 1, size(beyond))], &
         &                  inequality=.true.)
  end function support_constraint_function

  ! the plan the support is centred on: the plan before, or the uniform
  ! plan at the first step
  pure function support_centre(this, image) result(f)
    class(share_support), intent(in) :: this
    type(ranked_image)  , intent(in) :: image
    real(dp), allocatable            :: f(:, :)
    if (allocated(this % before)) then
       f = this % before
    else
       f = starting_shares(image % program, image % P)
    end if
  end function support_centre

  function support_multiplier_name(this, image) result(text)
    class(share_support), intent(in) :: this
    type(ranked_image)  , intent(in) :: image
    character(len=:), allocatable    :: text
    text = image % name_with_rank('nu_support')
  end function support_multiplier_name

  function share_support_description(this, program, machine) result(text)
    class(share_support), intent(in) :: this
    type(program_demand), intent(in) :: program
    type(machine_supply), intent(in) :: machine
    character(len=:), allocatable    :: text
    text = 'share support, f_kr <= 0 beyond one step of the plan before'
  end function share_support_description

  !===================================================================!
  ! A pinned cut: the one design is shared, so its pin is stated once,
  ! on the first image; the design started at it; kappa against its
  ! closed form -dE/ds_k, the difference of the times on either side.
  ! The pin of cut k names its multiplier kappa_k, so that pins of
  ! several cuts are several multipliers; the pin of the incidence, of
  ! image 1's shares, names its one multiplier of a component a point
  ! kappa
  !===================================================================!

  logical function pin_restricts_image(this, image)
    class(pinned_cut) , intent(in) :: this
    type(ranked_image), intent(in) :: image
    pin_restricts_image = image % r == 1
  end function pin_restricts_image

  function pin_constraint_function(this, image) result(c)
    class(pinned_cut) , intent(in) :: this
    type(ranked_image), intent(in) :: image
    type(continuous_residual)      :: c
    real(dp), allocatable          :: below(:)
    integer                        :: k
    if (allocated(image % share)) then
       if (this % cut /= 1) error stop 'distribution_catalogue: of the incidence, a pin is of the first cut, image 1''s shares'
       below = share_below(image % program, this % at)
       c     = continuous_residual(image % omega % design(), [(image % share(k) - below(k), k = 1, size(below))])
    else
       c = continuous_residual(image % omega % design(), [image % s(this % cut) - this % at])
    end if
  end function pin_constraint_function

  ! the part of each point's degrees of freedom below s
  pure function share_below(program, s) result(below)
    type(program_demand), intent(in) :: program
    real(dp)            , intent(in) :: s
    real(dp), allocatable            :: below(:), w(:)
    real(dp)                         :: first
    integer                          :: k
    w = point_weights(program)
    allocate(below(size(w)))
    first = 0.0_dp
    do k = 1, size(w)
       below(k) = min(max(s - first, 0.0_dp), w(k)) / w(k)
       first    = first + w(k)
    end do
  end function share_below

  function pin_multiplier_name(this, image) result(text)
    class(pinned_cut) , intent(in) :: this
    type(ranked_image), intent(in) :: image
    character(len=:), allocatable  :: text
    text = 'kappa'
    if (.not. allocated(image % share)) text = 'kappa_' // digits_of(this % cut)
  end function pin_multiplier_name

  function pin_description(this, program, machine) result(text)
    class(pinned_cut), intent(in) :: this
    type(program_demand), intent(in) :: program
    type(machine_supply), intent(in) :: machine
    character(len=:), allocatable :: text
    character(len=48)             :: line
    write(line, '(a,i0,a,f0.4)') 'pinned cut, s_', this % cut, ' = ', this % at
    text = trim(line)
  end function pin_description

  ! the design started at the pin: the cut at S, or of the incidence
  ! image 1's share of each point its part below S, the point's other
  ! shares scaled to the rest
  subroutine pin_move_design_start(this, program, names, starts)
    class(pinned_cut)   , intent(in)    :: this
    type(program_demand), intent(in)    :: program
    character(len=*)    , intent(in)    :: names(:)
    real(dp)            , intent(inout) :: starts(:)
    character(len=16)                   :: name
    real(dp), allocatable               :: below(:)
    real(dp)                            :: others
    integer                             :: k, q, first, P
    write(name, '(a,i0)') 's', this % cut
    where (names == name) starts = this % at
    if (count(index(names, 'share_') == 1) == 0) return
    below = share_below(program, this % at)
    P     = count(index(names, 'share_') == 1) / size(below) + 1
    do k = 1, size(below)
       first  = findloc(names, 'share_' // digits_of(k) // '_1', dim=1)
       others = 1.0_dp - starts(first)
       starts(first) = below(k)
       do q = 2, P - 1
          if (others > 0.0_dp) then
             starts(first + q - 1) = starts(first + q - 1) * (1.0_dp - below(k)) / others
          else
             starts(first + q - 1) = (1.0_dp - below(k)) / real(P - 1, dp)
          end if
       end do
    end do
  end subroutine pin_move_design_start

  subroutine pin_print_values(this, cut, program, machine, solution)
    class(pinned_cut)   , intent(in) :: this
    real(dp)            , intent(in) :: cut(0:)
    type(program_demand), intent(in) :: program
    type(machine_supply), intent(in) :: machine
    type(discrete_field), intent(in) :: solution
    type(discrete_field)             :: chosen
    integer                          :: k
    real(dp), allocatable            :: w(:)
    integer                          :: m
    k = this % cut
    if (any(solution % name == 'kappa_' // digits_of(k))) then
       chosen = solution % fields(['kappa_' // digits_of(k)])
       write(*,'(a,f10.4,a,f10.4)') '   kappa ', chosen % value(1, 1), ', its closed form ', &
            & -((cut(k) - cut(k - 1)) / machine % speed(k) - (cut(k + 1) - cut(k)) / machine % speed(k + 1))
    else
       chosen = solution % fields(['kappa'])
       w = point_weights(program)
       write(*,'(a,*(f9.3))') '   kappa_k / w_k  ', (chosen % value(1, m) / w(m), m = 1, size(w))
       write(*,'(a,f10.4)')   '   -(t_1 - t_P), each kappa_k / w_k where no bound is active ', &
            & -((cut(1) - cut(0)) / machine % speed(1) - (cut(size(cut) - 1) - cut(size(cut) - 2)) &
            &   / machine % speed(size(cut) - 1))
    end if
  end subroutine pin_print_values

  !===================================================================!
  ! The memory capacity, on every image, and each image's memory at
  ! the cuts found
  !===================================================================!

  logical function memory_restricts_image(this, image)
    class(memory_capacity), intent(in) :: this
    type(ranked_image)    , intent(in) :: image
    memory_restricts_image = .true.
  end function memory_restricts_image

  function memory_constraint_function(this, image) result(c)
    class(memory_capacity), intent(in) :: this
    type(ranked_image)    , intent(in) :: image
    type(continuous_residual)          :: c
    c = continuous_residual(image % omega % design(), &
         &                  [quantity_owned(image, image % program % memory) - image % machine % memory(image % r)], &
         &                  inequality=.true.)
  end function memory_constraint_function

  function memory_multiplier_name(this, image) result(text)
    class(memory_capacity), intent(in) :: this
    type(ranked_image)    , intent(in) :: image
    character(len=:), allocatable      :: text
    text = image % name_with_rank('mu_memory')
  end function memory_multiplier_name

  function memory_description(this, program, machine) result(text)
    class(memory_capacity), intent(in) :: this
    type(program_demand)  , intent(in) :: program
    type(machine_supply)  , intent(in) :: machine
    character(len=:), allocatable      :: text
    character(len=64)                  :: line
    write(line, '(a,es10.3)') 'memory capacity, M(s_r) - M(s_(r-1)) <= ', minval(machine % memory)
    text = trim(line)
  end function memory_description

  subroutine memory_print_values(this, cut, program, machine, solution)
    class(memory_capacity), intent(in) :: this
    real(dp)              , intent(in) :: cut(0:)
    type(program_demand)  , intent(in) :: program
    type(machine_supply)  , intent(in) :: machine
    type(discrete_field)  , intent(in) :: solution
    integer                            :: r
    write(*,'(a,*(es10.3))') '   memory                    ', &
         & quantity_by_image(cut, program, machine % image_count(), program % memory, solution)
  end subroutine memory_print_values

  !===================================================================!
  ! An undivided body on image b: the cut below it at most its first
  ! end, on image b - 1, and the cut above it at least its last, on
  ! image b
  !===================================================================!

  logical function body_restricts_image(this, image)
    class(undivided_body), intent(in) :: this
    type(ranked_image)   , intent(in) :: image
    if (allocated(image % share)) then
       body_restricts_image = image % r == this % image
    else
       body_restricts_image = image % r == this % image - 1 .or. (image % r == this % image .and. this % image < image % P)
    end if
  end function body_restricts_image

  function body_constraint_function(this, image) result(c)
    class(undivided_body), intent(in) :: this
    type(ranked_image)   , intent(in) :: image
    type(continuous_residual)         :: c
    real(dp)                          :: span(2)
    integer                           :: b
    b    = this % image
    span = image % program % body_span(this % body)
    if (allocated(image % share)) then
       c = whole_on_image(image, this % body)
    else if (image % r == b - 1) then
       c = continuous_residual(image % omega % design(), [image % s(b - 1) - span(1)], inequality=.true.)
    else
       c = continuous_residual(image % omega % design(), [span(2) - image % s(b)], inequality=.true.)
    end if
  end function body_constraint_function

  function body_multiplier_name(this, image) result(text)
    class(undivided_body), intent(in) :: this
    type(ranked_image)   , intent(in) :: image
    character(len=:), allocatable     :: text
    text = image % name_with_rank('mu_body')
  end function body_multiplier_name

  function body_description(this, program, machine) result(text)
    class(undivided_body), intent(in) :: this
    type(program_demand) , intent(in) :: program
    type(machine_supply) , intent(in) :: machine
    character(len=:), allocatable     :: text
    character(len=64)                 :: line
    real(dp)                          :: span(2)
    span = program % body_span(this % body)
    write(line, '(a,f0.1,a,f0.1,a,i0)') 'undivided body, [', span(1), ', ', span(2), '] on image ', this % image
    text = trim(line)
  end function body_description

  !===================================================================!
  ! Returns the body whole on the image, of the incidence: each of its
  ! points' shares on the image at least one, 1 - f_kr <= 0, the
  ! shares never negative and a point's summing to one
  !===================================================================!

  function whole_on_image(image, body) result(c)

    type(ranked_image), intent(in) :: image
    integer           , intent(in) :: body
    type(continuous_residual)      :: c

    integer, allocatable :: points(:)
    integer              :: k

    points = pack([(k, k = 1, size(image % share))], point_bodies(image % program) == body)
    c      = continuous_residual(image % omega % design(), [(1.0_dp - image % share(points(k)), k = 1, size(points))], &
         &                       inequality=.true.)

  end function whole_on_image

  !===================================================================!
  ! An absent image: its load at most zero
  !===================================================================!

  logical function absent_restricts_image(this, image)
    class(absent_image), intent(in) :: this
    type(ranked_image) , intent(in) :: image
    absent_restricts_image = image % machine % without_capacity(image % r)
  end function absent_restricts_image

  function absent_constraint_function(this, image) result(c)
    class(absent_image), intent(in) :: this
    type(ranked_image) , intent(in) :: image
    type(continuous_residual)       :: c
    c = continuous_residual(image % omega % design(), [image % load()], inequality=.true.)
  end function absent_constraint_function

  function absent_multiplier_name(this, image) result(text)
    class(absent_image), intent(in) :: this
    type(ranked_image) , intent(in) :: image
    character(len=:), allocatable   :: text
    text = image % name_with_rank('mu_absent')
  end function absent_multiplier_name

  function absent_description(this, program, machine) result(text)
    class(absent_image), intent(in) :: this
    type(program_demand), intent(in) :: program
    type(machine_supply), intent(in) :: machine
    character(len=:), allocatable   :: text
    character(len=32)               :: line
    integer                         :: r
    write(line, '(a,*(i0,1x))') 'absent image, ', pack([(r, r = 1, machine % image_count())], &
         &                                            [(machine % without_capacity(r), r = 1, machine % image_count())])
    text = trim(line)
  end function absent_description

  !===================================================================!
  ! Returns the quantity of a density of the program per degree of
  ! freedom that image r owns, X(s_r) - X(s_(r-1)), as a field of the
  ! cuts, the density changing at the ends of the program's bodies
  !===================================================================!

  function quantity_owned(image, density) result(d)

    type(ranked_image), intent(in) :: image
    real(dp)          , intent(in) :: density(:)
    type(continuous_field)         :: d

    real(dp), allocatable :: ends(:)
    integer               :: r

    r    = image % r
    ends = image % program % body_ends()
    if (allocated(image % share)) then
       d = owned_by_shares(image, density)
    else if (r == 1) then
       d = cumulative_field(image % s(1), density, ends)
    else if (r == image % P) then
       d = cumulative_value(image % program % degrees_of_freedom(), density, ends) &
         & - cumulative_field(image % s(r - 1), density, ends)
    else
       d = cumulative_field(image % s(r), density, ends) - cumulative_field(image % s(r - 1), density, ends)
    end if

  end function quantity_owned

  !===================================================================!
  ! Returns the quantity image r owns by the incidence, sum over the
  ! points of q_k w_k f_kr, q_k its body's density
  !===================================================================!

  function owned_by_shares(image, density) result(d)

    type(ranked_image), intent(in) :: image
    real(dp)          , intent(in) :: density(:)
    type(continuous_field)         :: d

    real(dp), allocatable :: w(:)
    integer , allocatable :: body(:)
    integer               :: k

    w    = point_weights(image % program)
    body = point_bodies(image % program)
    d    = 0.0_dp * image % share(1)
    do k = 1, size(w)
       d = d + density(body(k)) * w(k) * image % share(k)
    end do

  end function owned_by_shares

  !===================================================================!
  ! Returns the quantity each image owns at the stationary point: of
  ! the incidence where the solution has its shares, sum of q_k w_k
  ! f_kr, and between the cuts otherwise
  !===================================================================!

  function quantity_by_image(cut, program, P, density, solution) result(owned)

    real(dp)            , intent(in) :: cut(0:), density(:)
    type(program_demand), intent(in) :: program
    integer             , intent(in) :: P
    type(discrete_field), intent(in) :: solution
    real(dp)                         :: owned(P)

    real(dp), allocatable :: w(:), f(:, :)
    integer , allocatable :: body(:)
    integer               :: r

    f = shares_found(solution, P)
    if (size(f, 1) == 0) then
       owned = [(cumulative_value(cut(r), density, program % body_ends()) &
            &   - cumulative_value(cut(r - 1), density, program % body_ends()), r = 1, P)]
       return
    end if
    w     = point_weights(program)
    body  = point_bodies(program)
    owned = [(sum(density(body) * w * f(:, r)), r = 1, P)]

  end function quantity_by_image

  !===================================================================!
  ! Returns the cuts the field view reads: the incidence read from the
  ! points, each point's capacity rho_xi,k = sum over r of w_k f_kr /
  ! t_r, the part of each image's capacity its degrees of freedom take,
  ! rho its cumulative sum along the points, and the cut r the degrees
  ! of freedom below the level set rho = C_r, C_r = sum over q <= r of
  ! n_q / t_q. Of an ordered plan rho is the field form's, and its
  ! level sets the cuts, the one map read from either side; of a mixed
  ! plan they are not the plan's. An image of no load takes no capacity.
  !===================================================================!

  function level_set_cuts(program, f, time) result(cuts)

    type(program_demand), intent(in) :: program
    real(dp)            , intent(in) :: f(:, :), time(:)
    real(dp)                         :: cuts(size(time) - 1)

    real(dp), allocatable :: w(:), capacity(:), rho(:)
    real(dp)              :: level, below
    integer               :: k, r, P

    P = size(time)
    w = point_weights(program)
    allocate(capacity(size(w)), rho(0:size(w)))
    capacity = 0.0_dp
    do r = 1, P
       if (time(r) > 0.0_dp) capacity = capacity + w * f(:, r) / time(r)
    end do
    rho(0) = 0.0_dp
    do k = 1, size(w)
       rho(k) = rho(k - 1) + capacity(k)
    end do
    level = 0.0_dp
    do r = 1, P - 1
       if (time(r) > 0.0_dp) level = level + sum(w * f(:, r)) / time(r)
       below = 0.0_dp
       cuts(r) = sum(w)
       do k = 1, size(w)
          if (rho(k) >= level .and. capacity(k) > 0.0_dp) then
             cuts(r) = below + w(k) * (level - rho(k - 1)) / capacity(k)
             exit
          end if
          below = below + w(k)
       end do
    end do

  end function level_set_cuts

  !===================================================================!
  ! Returns the image of each point, the relaxation rounded: a point's
  ! place on the capacity axis is rho at its centre, (rho_(k-1) +
  ! rho_k) / 2, and its image the r whose half-open interval [C_(r-1),
  ! C_r) holds it, so that round o relax = id on a plan whose points
  ! lie whole on their images; a split point goes to the image of its
  ! centre. An image of no load has an empty interval and no point.
  !===================================================================!

  function rounded_owners(program, f, time) result(owner)

    type(program_demand), intent(in) :: program
    real(dp)            , intent(in) :: f(:, :), time(:)
    integer, allocatable             :: owner(:)

    real(dp), allocatable :: w(:), capacity(:), rho(:), level(:)
    integer               :: k, r, P

    ! each point's capacity and rho, its cumulative sum
    P = size(time)
    w = point_weights(program)
    allocate(capacity(size(w)), rho(0:size(w)), level(P - 1), owner(size(w)))
    capacity = 0.0_dp
    do r = 1, P
       if (time(r) > 0.0_dp) capacity = capacity + w * f(:, r) / time(r)
    end do
    rho(0) = 0.0_dp
    do k = 1, size(w)
       rho(k) = rho(k - 1) + capacity(k)
    end do

    ! the levels C_r, and the interval of each point's centre
    level = 0.0_dp
    do r = 1, P - 1
       level(r:) = level(r:) + merge(sum(w * f(:, r)) / time(r), 0.0_dp, time(r) > 0.0_dp)
    end do
    do k = 1, size(w)
       owner(k) = 1 + count(level <= (rho(k - 1) + rho(k)) / 2.0_dp)
    end do

  end function rounded_owners

  !===================================================================!
  ! Returns the shares f_kr the solution found, image P's the rest, from
  ! the names of its design; none where the incidence is not its design
  !===================================================================!

  function shares_found(solution, P) result(f)

    type(discrete_field), intent(in) :: solution
    integer             , intent(in) :: P
    real(dp), allocatable            :: f(:, :)

    type(discrete_field) :: chosen
    integer              :: K, kk, q

    K = 0
    if (allocated(solution % on % expansion % name)) &
         & K = count(index(solution % on % expansion % name, 'share_') == 1) / (P - 1)
    allocate(f(K, P))
    do kk = 1, K
       do q = 1, P - 1
          chosen   = solution % fields(['share_' // digits_of(kk) // '_' // digits_of(q)])
          f(kk, q) = chosen % value(1, 1)
       end do
       f(kk, P) = 1.0_dp - sum(f(kk, 1:P - 1))
    end do

  end function shares_found

  !===================================================================!
  ! Returns the degrees of freedom w_k of each point, and its body
  !===================================================================!

  pure function point_weights(program) result(w)
    type(program_demand), intent(in) :: program
    real(dp), allocatable            :: w(:)
    integer                          :: b
    allocate(w(0))
    do b = 1, size(program % counts)
       w = [w, spread(real(program % dofs(b), dp), 1, program % counts(b))]
    end do
  end function point_weights

  pure function point_bodies(program) result(body)
    type(program_demand), intent(in) :: program
    integer, allocatable             :: body(:)
    integer                          :: b
    allocate(body(0))
    do b = 1, size(program % counts)
       body = [body, spread(b, 1, program % counts(b))]
    end do
  end function point_bodies

  ! the digits of a count, its name's suffix
  pure function digits_of(k) result(text)
    integer, intent(in)           :: k
    character(len=:), allocatable :: text
    character(len=12)             :: line
    write(line, '(i0)') k
    text = trim(line)
  end function digits_of

  !===================================================================!
  ! Returns X(z), the quantity on the first z degrees of freedom, as a
  ! field of a cut z and as a number of a count. The density changes
  ! at the ends of the bodies, each change entering by the ramp
  ! (t + |t|) / 2 of the distance past its end
  !===================================================================!

  function cumulative_field(z, density, ends) result(X)

    type(continuous_field), intent(in) :: z
    real(dp)              , intent(in) :: density(:), ends(:)
    type(continuous_field)             :: X

    integer :: k

    X = density(1) * z
    do k = 1, size(ends)
       X = X + (density(k + 1) - density(k)) * ramp(z - ends(k))
    end do

  end function cumulative_field

  function ramp(t) result(h)
    type(continuous_field), intent(in) :: t
    type(continuous_field)             :: h
    h = max(0.0_dp, t)
  end function ramp

  pure real(dp) function cumulative_value(z, density, ends) result(X)
    real(dp), intent(in) :: z, density(:), ends(:)
    integer              :: k
    X = density(1) * z
    do k = 1, size(ends)
       X = X + (density(k + 1) - density(k)) * max(0.0_dp, z - ends(k))
    end do
  end function cumulative_value

  !===================================================================!
  ! The rounds of a move: an integer variable of the statement, a
  ! trajectory in the time of execution, chosen at the start, relaxed
  ! to the continuum and started at one round
  !===================================================================!

  subroutine round_declare_coordinates(this, program, machine, names, starts)
    class(round_count)            , intent(in)  :: this
    type(program_demand)          , intent(in)  :: program
    type(machine_supply)          , intent(in)  :: machine
    character(len=16), allocatable, intent(out) :: names(:)
    real(dp)         , allocatable, intent(out) :: starts(:)
    names  = [character(len=16) :: 'K']
    starts = [1.0_dp]
  end subroutine round_declare_coordinates

  function round_classification_axes(this) result(axes)
    class(round_count), intent(in) :: this
    type(classification)           :: axes
    axes = classification(VALUE_INTEGER, SUPPORT_STATEMENT, VARIES_TRAJECTORY, STAGE_START)
  end function round_classification_axes

  function round_description(this) result(text)
    class(round_count), intent(in) :: this
    character(len=:), allocatable  :: text
    text = 'rounds of the move, K'
  end function round_description

  subroutine round_print_values(this, program, P, solution)
    class(round_count)  , intent(in) :: this
    type(program_demand), intent(in) :: program
    integer             , intent(in) :: P
    type(discrete_field), intent(in) :: solution
    type(discrete_field)             :: chosen
    chosen = solution % fields(['K'])
    write(*,'(a,f10.4)') '   rounds K                  ', chosen % value(1, 1)
  end subroutine round_print_values

  !===================================================================!
  ! The bound of the move's time: an auxiliary variable of its
  ! epigraph, of the statement, continuous, chosen at the start, and
  ! started above the time of any move in one round, every other image
  ! a partner and every degree of freedom moved, alpha (P - 1) + beta b
  ! N, so that the start is feasible as the time bound's is
  !===================================================================!

  subroutine move_bound_declare_coordinates(this, program, machine, names, starts)
    class(move_bound)             , intent(in)  :: this
    type(program_demand)          , intent(in)  :: program
    type(machine_supply)          , intent(in)  :: machine
    character(len=16), allocatable, intent(out) :: names(:)
    real(dp)         , allocatable, intent(out) :: starts(:)
    names  = [character(len=16) :: 'C']
    starts = [machine % latency * real(machine % image_count() - 1, dp) &
         &    + machine % time_to_move(program % moved) * program % degrees_of_freedom()]
  end subroutine move_bound_declare_coordinates

  function move_bound_classification_axes(this) result(axes)
    class(move_bound), intent(in) :: this
    type(classification)          :: axes
    axes = classification(VALUE_CONTINUOUS, SUPPORT_STATEMENT, VARIES_NOTHING, STAGE_START)
  end function move_bound_classification_axes

  function move_bound_description(this) result(text)
    class(move_bound), intent(in) :: this
    character(len=:), allocatable :: text
    text = 'move bound, C'
  end function move_bound_description

  subroutine move_bound_print_values(this, program, P, solution)
    class(move_bound)   , intent(in) :: this
    type(program_demand), intent(in) :: program
    integer             , intent(in) :: P
    type(discrete_field), intent(in) :: solution
    type(discrete_field)             :: chosen
    chosen = solution % fields(['C'])
    write(*,'(a,f10.4)') '   move bound C              ', chosen % value(1, 1)
  end subroutine move_bound_print_values

  !===================================================================!
  ! The time of the move over the steps the partition serves: C / (S P)
  ! on each image, C / S over the P images
  !===================================================================!

  function move_time_integrand(this, image) result(f)
    class(move_time)  , intent(in) :: this
    type(ranked_image), intent(in) :: image
    type(continuous_field)         :: f
    f = image % omega % coordinate('C') / (this % steps * real(image % P, dp))
  end function move_time_integrand

  function move_time_description(this, program, machine) result(text)
    class(move_time)    , intent(in) :: this
    type(program_demand), intent(in) :: program
    type(machine_supply), intent(in) :: machine
    character(len=:), allocatable    :: text
    character(len=48)                :: line
    write(line, '(a,f0.2)') 'move time, C / S, S = ', this % steps
    text = trim(line)
  end function move_time_description

  !===================================================================!
  ! The time of each image's links in the move at most the bound, on
  ! every image: alpha d_r K + beta b B_r - C <= 0
  !===================================================================!

  logical function link_restricts_image(this, image)
    class(link_time)  , intent(in) :: this
    type(ranked_image), intent(in) :: image
    link_restricts_image = .true.
  end function link_restricts_image

  function link_constraint_function(this, image) result(c)
    class(link_time)  , intent(in) :: this
    type(ranked_image), intent(in) :: image
    type(continuous_residual)      :: c
    type(continuous_field), allocatable :: sending(:), receiving(:), sent(:), received(:), laws(:)
    type(continuous_field)              :: latency_time
    real(dp)                            :: a
    integer                             :: j

    ! the latency of the partners, alone where nothing moves, and with
    ! every subset of the parts sent and of the parts received
    call move_parts(image, this % before, sending, receiving)
    sent         = subset_sums(sending)
    received     = subset_sums(receiving)
    a            = image % machine % time_to_move(image % program % moved)
    latency_time = image % machine % latency * this % partners(image % r) * image % omega % coordinate('K') &
         &         - image % omega % coordinate('C')
    allocate(laws(1 + size(sent) + size(received)))
    laws(1) = latency_time
    do j = 1, size(sent)
       laws(1 + j) = latency_time + a * sent(j)
       laws(1 + size(sent) + j) = latency_time + a * received(j)
    end do
    c = continuous_residual(image % omega % design(), laws, inequality=.true.)

  end function link_constraint_function

  function link_multiplier_name(this, image) result(text)
    class(link_time)  , intent(in) :: this
    type(ranked_image), intent(in) :: image
    character(len=:), allocatable  :: text
    text = image % name_with_rank('mu_link')
  end function link_multiplier_name

  function link_description(this, program, machine) result(text)
    class(link_time)    , intent(in) :: this
    type(program_demand), intent(in) :: program
    type(machine_supply), intent(in) :: machine
    character(len=:), allocatable    :: text
    character(len=112)               :: line
    write(line, '(a,es9.2,a,es9.2,a,*(i0,1x))') 'link time, alpha d_r K + beta b B_r <= C, alpha = ', machine % latency, &
         & ', beta b = ', machine % time_to_move(program % moved), ', d_r = ', this % partners
    text = trim(line)
  end function link_description

  !===================================================================!
  ! Prints the move's closed form at the cuts found: the cells each
  ! image sends and receives, its free memory, the rounds and the time
  ! of the move, and the multipliers the closed form gives
  !===================================================================!

  subroutine link_print_values(this, cut, program, machine, solution)
    class(link_time)    , intent(in) :: this
    real(dp)            , intent(in) :: cut(0:)
    type(program_demand), intent(in) :: program
    type(machine_supply), intent(in) :: machine
    type(discrete_field), intent(in) :: solution
    real(dp), dimension(size(cut) - 1) :: sent, received, free, time, mu, mu_link, mu_transit
    real(dp), dimension(size(cut) - 1) :: sent_rate, received_rate, larger_rate
    real(dp)                           :: K, kappa(size(cut) - 2)
    integer                            :: r, r_t, r_m, j

    ! the cells moved, the free memory, the rounds and each image's time
    call moved_values(cut, this % before, sent, received)
    free = free_memory(this % before, program, machine)
    K    = max(1.0_dp, maxval(program % moved * received / free))
    time = [(machine % latency * this % partners(r) * K &
         &   + machine % time_to_move(program % moved) * max(sent(r), received(r)), r = 1, size(time))]

    ! the multipliers: one on the link of the bottleneck of time r_t,
    ! and on the transit of the image of least free memory r_m, where
    ! more than one round is needed, alpha d_(r_t) / sigma_(r_m); on
    ! the bound of one round, stated on image 1, alpha d_(r_t) where one
    ! round suffices, so that the stationarity in K holds
    r_t = maxloc(time, dim=1)
    r_m = maxloc(program % moved * received / free, dim=1)
    mu_link         = 0.0_dp
    mu_transit      = 0.0_dp
    mu_link(r_t)    = 1.0_dp
    if (K > 1.0_dp) mu_transit(r_m) = machine % latency * this % partners(r_t) / free(r_m)
    mu = mu_link + mu_transit
    if (K <= 1.0_dp) mu(1) = mu(1) + machine % latency * this % partners(r_t)

    ! each pin's multiplier, the derivative of the move's time along its
    ! cut through the laws that bind: kappa_j = -(sum of mu_link_r beta
    ! b dB_r/ds_j + sum of mu_transit_r b dA_r/ds_j), the derivatives
    ! from the right where a piece's end meets a cut
    do j = 1, size(kappa)
       call moved_rates(cut, this % before, j, sent_rate, received_rate, larger_rate)
       kappa(j) = -sum(mu_link * machine % time_to_move(program % moved) * larger_rate &
            &          + mu_transit * program % moved * received_rate)
    end do

    write(*,'(a,*(f10.4))')  '   dofs sent, closed form    ', sent
    write(*,'(a,*(f10.4))')  '   dofs received, closed form', received
    write(*,'(a,*(es10.3))') '   free memory sigma_r       ', free
    write(*,'(a,f10.4)')     '   rounds K, closed form     ', K
    write(*,'(a,f10.4)')     '   time of the move, closed  ', maxval(time)
    write(*,'(a,*(f10.4))')  '   mu, the move alone, closed', mu
    write(*,'(a,*(f10.4))')  '   kappa of the move, closed ', kappa
  end subroutine link_print_values

  !===================================================================!
  ! The memory in transit of each image at most its free memory in a
  ! round, on every image: b A_r - K sigma_r <= 0
  !===================================================================!

  logical function transit_restricts_image(this, image)
    class(transit_memory), intent(in) :: this
    type(ranked_image)   , intent(in) :: image
    transit_restricts_image = .true.
  end function transit_restricts_image

  function transit_constraint_function(this, image) result(c)
    class(transit_memory), intent(in) :: this
    type(ranked_image)   , intent(in) :: image
    type(continuous_residual)         :: c
    type(continuous_field), allocatable :: sending(:), receiving(:), received(:), laws(:)
    real(dp)                            :: free(image % P)
    integer                             :: j

    ! every subset of the parts received; the empty one, -K sigma_r <= 0,
    ! is implied by K >= 1 and left out
    call move_parts(image, this % before, sending, receiving)
    received = subset_sums(receiving)
    free     = free_memory(this % before, image % program, image % machine)
    allocate(laws(size(received)))
    do j = 1, size(received)
       laws(j) = image % program % moved * received(j) - free(image % r) * image % omega % coordinate('K')
    end do
    c = continuous_residual(image % omega % design(), laws, inequality=.true.)
  end function transit_constraint_function

  function transit_multiplier_name(this, image) result(text)
    class(transit_memory), intent(in) :: this
    type(ranked_image)   , intent(in) :: image
    character(len=:), allocatable     :: text
    text = image % name_with_rank('mu_transit')
  end function transit_multiplier_name

  function transit_description(this, program, machine) result(text)
    class(transit_memory), intent(in) :: this
    type(program_demand) , intent(in) :: program
    type(machine_supply) , intent(in) :: machine
    character(len=:), allocatable     :: text
    text = 'memory in transit, b A_r <= K sigma_r'
  end function transit_description

  !===================================================================!
  ! At least one round, stated once on the first image: 1 - K <= 0
  !===================================================================!

  logical function rounds_restricts_image(this, image)
    class(round_bound), intent(in) :: this
    type(ranked_image), intent(in) :: image
    rounds_restricts_image = image % r == 1
  end function rounds_restricts_image

  function rounds_constraint_function(this, image) result(c)
    class(round_bound), intent(in) :: this
    type(ranked_image), intent(in) :: image
    type(continuous_residual)      :: c
    c = continuous_residual(image % omega % design(), [1.0_dp - image % omega % coordinate('K')], inequality=.true.)
  end function rounds_constraint_function

  function rounds_multiplier_name(this, image) result(text)
    class(round_bound), intent(in) :: this
    type(ranked_image), intent(in) :: image
    character(len=:), allocatable  :: text
    text = 'mu_rounds'
  end function rounds_multiplier_name

  function rounds_description(this, program, machine) result(text)
    class(round_bound)  , intent(in) :: this
    type(program_demand), intent(in) :: program
    type(machine_supply), intent(in) :: machine
    character(len=:), allocatable    :: text
    text = 'at least one round, 1 <= K'
  end function rounds_description

  !===================================================================!
  ! The parts of the move of image r from its interval before, [a0, b0],
  ! to its interval now, [a, b], each affine in one cut: it sends
  ! (a - a0)^+ to the image below and (b0 - b)^+ to the image above,
  ! and receives (a0 - a)^+ and (b - b0)^+, wherever each interval now
  ! overlaps its interval before. A sum of positive parts is at most a
  ! bound exactly when the sum of every subset of them is, so that a law
  ! on what an image sends or receives is one smooth law a subset, and
  ! has no corner where a cut meets its place before, the move that
  ! moves nothing.
  !===================================================================!

  subroutine move_parts(image, before, sending, receiving)

    type(ranked_image)                 , intent(in)  :: image
    real(dp)                           , intent(in)  :: before(:)
    type(continuous_field), allocatable, intent(out) :: sending(:), receiving(:)

    integer :: r, j

    ! one part a cut the image has, below it and above it
    r = image % r
    allocate(sending(merge(1, 0, r > 1) + merge(1, 0, r < image % P)))
    allocate(receiving(size(sending)))
    j = 0
    if (r > 1) then
       j = j + 1
       sending(j)   = image % s(r - 1) - before(r - 1)
       receiving(j) = before(r - 1) - image % s(r - 1)
    end if
    if (r < image % P) then
       j = j + 1
       sending(j)   = before(r) - image % s(r)
       receiving(j) = image % s(r) - before(r)
    end if

  end subroutine move_parts

  ! the sum of every nonempty subset of the parts, the subset m the
  ! parts of its bits
  function subset_sums(parts) result(sums)
    type(continuous_field), intent(in)  :: parts(:)
    type(continuous_field), allocatable :: sums(:)
    logical                             :: first
    integer                             :: m, j
    allocate(sums(2**size(parts) - 1))
    do m = 1, size(sums)
       first = .true.
       do j = 1, size(parts)
          if (.not. btest(m, j - 1)) cycle
          if (first) then
             sums(m) = parts(j)
          else
             sums(m) = sums(m) + parts(j)
          end if
          first = .false.
       end do
    end do
  end function subset_sums

  pure subroutine moved_values(cut, before, sent, received)
    real(dp), intent(in)  :: cut(0:), before(:)
    real(dp), intent(out) :: sent(:), received(:)
    real(dp)              :: old(0:size(cut) - 1), shared
    integer               :: r
    old = [cut(0), before, cut(size(cut) - 1)]
    do r = 1, size(sent)
       shared      = max(0.0_dp, min(cut(r), old(r)) - max(cut(r - 1), old(r - 1)))
       sent(r)     = (old(r) - old(r - 1)) - shared
       received(r) = (cut(r) - cut(r - 1)) - shared
    end do
  end subroutine moved_values

  ! the derivatives of the degrees of freedom each image sends and
  ! receives, and of the larger of the two, along cut k: the rules of
  ! moved_values differentiated, the step H(0) = 1 where two ends meet
  pure subroutine moved_rates(cut, before, k, sent_rate, received_rate, larger_rate)
    real(dp), intent(in)  :: cut(0:), before(:)
    integer , intent(in)  :: k
    real(dp), intent(out) :: sent_rate(:), received_rate(:), larger_rate(:)
    real(dp)              :: old(0:size(cut) - 1), sent(size(sent_rate)), received(size(sent_rate))
    real(dp)              :: low, high, low_rate, high_rate, shared_rate
    integer               :: r
    old = [cut(0), before, cut(size(cut) - 1)]
    call moved_values(cut, before, sent, received)
    do r = 1, size(sent_rate)
       low       = max(cut(r - 1), old(r - 1))
       high      = min(cut(r), old(r))
       low_rate  = merge(1.0_dp, 0.0_dp, r - 1 == k .and. cut(r - 1) - old(r - 1) >= 0.0_dp)
       high_rate = merge(1.0_dp, 0.0_dp, r == k .and. cut(r) - old(r) < 0.0_dp)
       shared_rate = merge(high_rate - low_rate, 0.0_dp, high - low >= 0.0_dp)
       sent_rate(r)     = -shared_rate
       received_rate(r) = merge(1.0_dp, 0.0_dp, r == k) - merge(1.0_dp, 0.0_dp, r - 1 == k) - shared_rate
       larger_rate(r)   = received_rate(r) + merge(sent_rate(r) - received_rate(r), 0.0_dp, sent(r) - received(r) >= 0.0_dp)
    end do
  end subroutine moved_rates

  !===================================================================!
  ! Returns the memory each image has free during the move: its memory
  ! less what it holds of the program on its interval before
  !===================================================================!

  function free_memory(before, program, machine) result(free)
    real(dp)            , intent(in) :: before(:)
    type(program_demand), intent(in) :: program
    type(machine_supply), intent(in) :: machine
    real(dp)                         :: free(size(before) + 1)
    real(dp)                         :: old(0:size(before) + 1), ends(size(program % counts) - 1)
    integer                          :: r
    ends = program % body_ends()
    old  = [0.0_dp, before, program % degrees_of_freedom()]
    free = [(machine % memory(r) - (cumulative_value(old(r), program % memory, ends) &
         &   - cumulative_value(old(r - 1), program % memory, ends)), r = 1, size(free))]
  end function free_memory

  !===================================================================!
  ! Returns the partners of each image in a move from the cuts before
  ! to the cuts now: the other images with which it shares a piece of
  ! the common refinement
  !===================================================================!

  pure function partners_in_move(before, now, N) result(d)
    real(dp), intent(in) :: before(:), now(:), N
    integer              :: d(size(before) + 1)
    real(dp)             :: old(0:size(before) + 1), new(0:size(before) + 1)
    logical              :: shares(size(before) + 1, size(before) + 1)
    integer              :: h, i
    old = [0.0_dp, before, N]
    new = [0.0_dp, now, N]
    do h = 1, size(d)
       do i = 1, size(d)
          shares(h, i) = min(old(h), new(i)) - max(old(h - 1), new(i - 1)) > 0.0_dp .and. h /= i
       end do
    end do
    d = [(count(shares(h, :) .or. shares(:, h)), h = 1, size(d))]
  end function partners_in_move

end module distribution_catalogue
