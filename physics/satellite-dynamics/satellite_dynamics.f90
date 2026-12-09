!=====================================================================!
! THE FLIGHT OF A RIGID SPACECRAFT IN ORBIT whose geometry is NURBS,
! the mirror of flight_dynamics.
!
! The spacecraft (orbiting_spacecraft) is a bus, a tube of NURBS
! circles along its x axis, and two solar panels, sheets of control
! points along its y axis; its mass, its centre of mass and its inertia
! are integrals over them, with its point masses, the first its
! thruster, which thrusts along x at its place. It is one rigid body of
! a mechanism (multibody_dynamics) in the Earth's gravity
! (central_gravity): its coordinates are the displacement of its centre
! of mass and the Euler parameters of its rotation, in the axes of the
! Earth's centre - x toward the orbit's ascending node at the start, z
! along the pole - which do not turn with the Earth.
!
! ITS LAGRANGIAN is the body's, its kinetic energy less its potential
! energy in the planet's gravity - its mass's, J2's and the gravity
! gradient's, so that the torque that points a long body at the Earth
! is stated nowhere apart - with the virtual work of the load of the
! air and of the controls (mechanism % virtual_work),
!
!      L = L_body + W_load,   W_load = F . delta u + M . delta theta:
!
! the drag of the thin air on the bus and on every strip of the
! panels, in an atmosphere that turns with the Earth, of the density
! rho_0 sigma, sigma = exp(-(h - h_0) / H) at the height h above the
! equatorial radius; the torques of the torquers; and the thrust of the
! burn. The energy changes by the work of the load:
!
!      E(t) - E(0) = int_0^t (F . v + M . omega) dt.
!
! The controls are the torques about the body's x, y and z, each a
! pulse of an amplitude, a start and a length, sin^2 in its time, and
! the burn, a pulse of the thrust.
!
! THE REACTION WHEELS, three or none, along the body's x, y and z, are
! bodies of their own, each on a revolute joint to the bus about its
! axis, its motor's torque a pulse that turns the wheel one way and the
! bus the other, by virtual work on both. Each is its equivalent wheel
! (orbiting_spacecraft): its axial moment k times the wheel's and its
! spin k times slower, k the least that brings the wheels' fastest
! speed, their limit, to 0.05 rad a step, which moves the bus exactly
! as the wheel does. A wheel stated faster than its limit stops the
! program, and one driven past it is announced: the speeds recovered
! are as accurate as the march only within the limit.
! Its spin relative to the bus, its energy and its motor's power are
! the wheel's, recovered from its angular momentum h:
!
!      Omega = h / I_a - e . omega_bus,
!      E = E_march + sum of k (k - 1) I_a (e . omega_w)^2 / 2,
!      P = P_march + sum of (k - 1) tau (e . omega_w).
!
! A STORM raises the air's density by a factor, from a start over a
! rise, sin^2 in its time, the factor remaining after the rise.
!
! THE START: the spacecraft on the orbit of the elements stated about a
! spherical Earth - its perigee's altitude, its eccentricity e, its
! inclination i, the right ascension of its ascending node, the
! argument of its perigee and the true anomaly nu of the start - at
!
!      r = p / (1 + e cos nu),   v = sqrt(mu / p) (e sin nu r^ + (1 + e cos nu) t^),
!
! p = a (1 - e^2) its semi-latus rectum and t^ the direction along the
! track normal to r^; with J2 the orbit departs from that ellipse, the
! elements osculating at the start. Its attitude is turned from the
! local vertical - x along the track, z toward the Earth, y against
! the orbit's normal - by the yaw, the pitch and the roll, in turn
! about z, y and x, those of the trim or none; pointing at the Earth,
! turning with the local vertical at its rate sqrt(mu / p^3) (1 + e cos
! nu)^2 about -y, or turning among the stars at no rate; and turning
! besides at the body rates stated.
!
! THE TRIM, pointing at the Earth: the start at which nothing
! accelerates, so that the spacecraft turns with the local vertical and
! its wheels gather no momentum, the gravity gradient, the air's moment
! and the gyroscopic moments of the turning body and of its wheels'
! momenta balanced. It is one of two, as the entry trim states:
!
!   - torquers: the attitude is the pointing's, along the local
!     vertical, and the design s is the torquers' constant torques
!     tau, which then act through the whole flight beside their pulses,
!     as an aircraft's trimmed elevator does; its objective the
!     torquers' effort, J = |tau|^2 / 2;
!   - attitude: the torquers' torques are zero and the design s is the
!     yaw, the pitch and the roll of the start, the torque-equilibrium
!     attitude; its objective the drag D, the air's force against the
!     airspeed.
!
! Either is a Lagrangian on the first two steps of the flight, its laws
! that the bus's mean angular acceleration vanishes:
!
!      L_trim = J + pi . c(s) + L + W_load,
!      c = mean d omega / dt = 0,
!
! found by the design iteration from the local vertical and no torque,
! the body rates stated left out; pi_k is the price of the k-th law in
! J. Three laws fix three unknowns, so that the objective chooses
! nothing and prices them. The torquers' trim is linear in tau and
! always fixes it. The attitude's at 210 km meets its laws while its
! prices grow to 1e8 and 1e12 and the design iteration stops short of
! its tolerance. The flight then starts from the trim. Its reference
! configuration is the intact spacecraft with its centre of mass at
! the start's place, each phase's body centred at its own centre of
! mass in that placing.
!
! THE INCIDENTS: at a time stated, the spacecraft loses a stretch of a
! solar panel, a control fails or sticks on at the amplitude of its
! pulse, or a wheel's motor fails, the wheel then spinning free; a
! control stuck on at a zero amplitude stops the program, since it
! changes nothing. The flight is then a march in phases
! (incident_schedule), each a spacecraft of its own on its own interval
! of time, its motion continued from the motion the phase before ended
! with. The planet's potential has no datum, so the energy of every
! phase is on one scale, and its fall at an incident is the energy the
! part takes away:
!
!      E(t) - E(0) = int_0^t (F . v + M . omega) dt - E_departed(t).
!
! THE MARCH: each step by the scheme of the order chosen (scheme,
! order), dirk(4) by default, the first instant by dirk(2), which takes
! no step and bears the initial data, a multistep family started by
! the DIRK of its order (2 to 4) until it has the instants it reads,
! each phase beginning again;
! each instant a block solved by Newton's method, the tying rows
! eliminated and the rest by a dense LU. The laws of the load are
! checked at the end of each phase, their largest defect against the
! load's largest value, since the drag of the air is small beside the
! rows of the motion that the tolerance is relative to.
!
! THE PREDICTION (prediction): extrapolated by default, each block
! begun from the history extrapolated along time. lumped, with the
! wheels as rigid parts: each block begun from the solution of the
! lumped spacecraft, the whole as one body with the wheels' momenta as
! its fields, its history restricted from the parts' (the centre of
! mass and its velocity and acceleration weighted by the parts'
! masses, the attitude and rates the bus's, the wheels' attitudes
! relative to the bus) and its solution prolonged onto them (each
! part's place, velocity and acceleration from the whole's motion and
! the part's offset, each wheel's attitude the bus's times its
! relative attitude). The parts' residual composes the lumped
! spacecraft's, its coarser tier, through its constructor, so that one
! discretization forms both on the same instants and chain, and the
! minimizer is stated no predictor. The tolerance of a predicted block is relative
! to the residual of the start its history would have given, and the
! lumped spacecraft is solved to 1e-6 of its own first residual. Over
! 7800 s at 60 s, untrimmed at 210 km: one Newton step a block against
! six, the first residual 7e-2 against 1.4e6, and the flights agree to
! 3e-6 rad in attitude; the elapsed time 8.7 s against 7.3 s. Under the
! chord method the five steps saved are each a residual and a back
! substitution, beside the factorization both share; the prediction
! adds more than they cost, chiefly the prolongations evaluated at
! every instant and stage, the block formed again for the start the
! history gives, and the lumped spacecraft's own block and solve.
!
! THE STEP'S CONTROL: a block whose Newton iteration does not converge
! ends its phase's march, and the phase is marched again from its start
! on r times as many instants, r = 2, 4 and 8, each step divided into r;
! its instants are then those of the flight's and r - 1 between each
! two, so that the instants of the incidents and of the records are
! the same. Only the discretization changes: the scale of the
! equivalent wheels and the trim remain those of the step stated, and
! the work of the load is the trapezoids of its power at the instants
! of the flight. A phase that converges at the step stated is marched
! once, as before; one that converges at none of the four stops the
! program. A refined phase equals the phase flown directly at the finer
! step with the same scale of the wheels, at every instant to the last
! digit (untrimmed at 210 km, 7800 s at 60 s against 30 s). The scale
! of the equivalent wheels is the least the flight's fastest speed
! admits, near 1 for idle wheels: a scale chosen from their limit
! instead, 7.5e5 at 6000 rpm, made a block of an untrimmed flight at
! 210 km fail at 60 s where the scale 1 flies it unrefined (7800 s),
! and moved the bus's attitude by 3e-2 rad from the wheel itself.
!
! THE BURN'S STUDIES (study = sensitivity | burn) are posed on a
! manifold of the whole flight whose design is the burn's thrust over
! thrust_limit and its start and length over the duration. The burn's
! thrust is its sin^2 at a phase clamped to the arc by two positive
! parts (designed_burn), since a step whose jump moves with the design
! has a measure for its derivative, which the library refuses. The
! thrust and its rate vanish at either end, so that moving an end adds
! no term of the boundary and the clamp's derivative is exact; the clamp
! has no second derivative, so that the design iteration is BFGS's. The
! functional is the work of the load over the flight, W = int P dt, P
! the supply's power, by the scheme's own quadrature, the balance's
! supplied (its trapezoids ripple as an end of the arc crosses the
! instants, by as much as dW/ds near the perigee). sensitivity: W and
! its derivatives along the thrust, the start and the length, by the
! expansion of the motion along the design and by the reverse sweep,
! minus the multipliers of the design's pins. burn: the least impulse,
! the integral of the thrust, subject to W >= energy_gain, the thrust
! within its limit, the length within burn_lengths and the arc within
! the flight; the flight then flies the burn found.
!
! On an orbit of perigee 400 km and eccentricity 0.05, flown from apogee
! over one period (5997.8 s, 600 steps, one body), the air removes
! 7408 J. At a burn of 4 mN from 1500 s for 600 s the expansion and the
! reverse sweep agree to 3e-11 along each coordinate. Over 800 s about
! the perigee at 80 steps, central differences of the march's supplied
! agree with both to 3e-10 along the thrust and the length, and to 4e-7
! along the start, whose derivative there is small, 3.8e-2 J/s. An end
! of the arc on a stage of the scheme (Hairer and Wanner's SDIRK(4) has
! one at half the step) leaves W only once differentiable there, and
! central differences across it err in proportion to their step.
!
! The design moves the burn to the perigee. With thrust_limit 5 mN,
! begun at the limit from 1500 s for 600 s, the design iteration met the
! conditions of Karush, Kuhn and Tucker at its iterate 76 (388 s): the
! thrust at its limit, the start 2808.172 s, the length 376.656 s, the
! middle 2996.500 s (the speed peaks at 2995.5 s), the impulse
! 0.9416411 N s, the energy law's multiplier 0.950479 (the impulse a
! joule costs, times the circular speed of the orbit's semi-major axis),
! and the bound's 2.8e-4 (the impulse falls by 8.5e-5 N s per mN of a
! higher limit). An independent integration of the centre of mass
! (SciPy's DOP853 with J2, the drag of one fitted area, the
! thrust along the program's attitude) gives 0.9416379 N s, 376.655 s,
! the middle 2996.382 s and 0.950481. Begun at 4 mN, the iteration moves
! slowly along the split of the impulse between thrust and length, which
! changes the work only through the curvature of the speed about the
! perigee: at its cap of 100 iterates the thrust is 4.08 mN, the impulse
! 9.3e-5 N s above and the work 0.10 J short. The spacecraft starts with
! a pitch rate of 1.162e-4 rad/s beside the local vertical's, so that
! its libration crosses zero at perigee; at the local vertical's rate
! alone it pitches 4.1 deg there, and the reference then centres the
! burn 131 s after the perigee, at 5.5 per cent more impulse.
!
! Its records (satellite_dynamics.jsonl): the planet, its gravitational
! parameter, its equatorial radius, its J2, its rate of turning and its
! angle at the start, from which a page draws it; the spacecraft, its
! mass properties and each panel's area and span; the trim, its yaw,
! pitch and roll in radians, zero untrimmed; each instant, at most 601 at a
! stride, the place and the velocity of the centre of mass in the axes
! of the Earth's centre, the Euler parameters, the body's rates of
! turning, the altitude, the speed, the energy and the power of the
! load, the wheels' speeds, and with incidents the work of the load
! and the energy departed so far; each incident, the spacecraft after it and the
! energy departed; each phase marched on finer instants, its refinement:
! the phase, its start and end in s and r; then the energy's balance.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

program satellite_dynamics

  use util_precision        , only : dp
  use telemetry_link        , only : command, downlink
  use util_verbosity        , only : set_verbosity
  use operation_manifold    , only : continuous_manifold, discrete_manifold, interval, points, parameter, region
  use operation_placement   , only : placement
  use operation_expansion   , only : expansion
  use operation_field       , only : continuous_field, discrete_field, restriction, prolongation, sqrt, exp, sin, &
       &                             cos, heaviside, max, integral, operator(+), operator(-), operator(*), operator(/)
  use operation_lagrangian  , only : continuous_residual, continuous_lagrangian, operator(+), operator(*)
  use operation_family      , only : chain, family, dirk
  use multibody_dynamics    , only : rigid_body, mechanism, central_gravity, revolute
  use rigid_vehicle         , only : body_load, control_pulse, incident_schedule, energy_supply, time_march, &
       & ONE_BODY, RIGID_PARTS
  use orbiting_spacecraft   , only : spacecraft, solar_panel, reaction_wheel, CONTROL_TORQUE_X, CONTROL_TORQUE_Y, &
       &                             CONTROL_TORQUE_Z, CONTROL_THRUST
  use operation_newton      , only : newton
  use operation_elimination , only : elimination
  use operation_dense_direct, only : dense_direct
  use operation_minimization, only : discrete_minimizer

  implicit none

  real(dp), parameter :: pi = acos(-1.0_dp), earth_rate = 7.2921159e-5_dp

  type(command)               :: setup
  type(downlink)              :: link
  type(spacecraft)            :: craft
  type(energy_supply)         :: supply
  type(time_march)            :: march
  type(central_gravity)       :: planet
  type(continuous_manifold)   :: omega, domega
  type(discrete_manifold)     :: omega_h
  type(continuous_field)      :: t, f, airspeed(3), turning(3), load_unknowns(6), load_stated(6), motors(3)
  type(continuous_field)      :: energy, power, spin(3), axial(3), w_bus(3), momenta(3), supply_power
  type(discrete_field)        :: estimate, solution, f_h
  type(continuous_residual)   :: residual
  type(continuous_lagrangian) :: L
  type(discrete_minimizer)    :: M_h
  type(chain)                 :: families
  type(mechanism)             :: flight
  type(rigid_body)            :: b, wheel_bodies(3)
  type(rigid_body), allocatable :: parts(:)
  type(incident_schedule)     :: schedule
  real(dp), allocatable :: rows(:,:), x(:,:), e(:), p(:), times(:), sampled(:,:)
  real(dp), allocatable :: xs(:,:), es(:), ps(:), departed(:), ending(:), defect(:), size_of(:), ws(:), ss(:)
  real(dp) :: resumed(7, 4), resumed_rates(7, 4), ended(7, 4), rates_ended(7, 4), c_ended(3), placing(3)
  real(dp) :: places(2), radius, inclination, mean_motion, start(3), track(3), normal(3), axes(3,3)
  real(dp) :: duration, step, work, before, ta, tb, speeds(3), scale = 1.0_dp, reach
  real(dp) :: initial_momenta(3) = 0.0_dp, scheme_mean, scheme_largest
  real(dp) :: eccentricity, semi_latus, node, anomaly, latitude, orbit_rate, outward(3), orbit_velocity(3)
  real(dp) :: vertical(3,3), found(3) = 0.0_dp, prices(3), bus_rates(3), trim_torques(3) = 0.0_dp
  type(continuous_field)      :: designs(3), pitching(3), objective, pi_trim, torques(3)
  type(continuous_residual)   :: trimming
  logical :: predicted
  logical :: converged
  ! the burn's study: its design the burn's thrust over the thrust's
  ! limit and its start and length over the duration, the fractions,
  ! each a coordinate of the design of a manifold of the whole flight
  type(continuous_field)      :: burns(3), fractions(3), worked, impulse, mu_energy, mu_bounds, kappa
  type(continuous_field)      :: thrusting, thrusted
  ! the thrust f, the engine's axis e, the centre's speed |v|, e . v and
  ! the distance from the planet's centre; int f e.v dt and int f |v| dt
  type(continuous_field)      :: burn_force, burn_axis(3), burn_speed, burn_along, burn_radius
  type(continuous_field)      :: force_worked, speed_thrusted
  ! the torquers' power M_C . omega
  type(continuous_field)      :: torquing
  real(dp), allocatable       :: burn_rows(:,:)
  type(continuous_residual)   :: pins, shortfall, within
  real(dp) :: burn_begun(3), burn_found(3) = 0.0_dp, thrust_limit = 0.0_dp, burn_lengths(2) = 0.0_dp
  real(dp) :: impulse_scale = 0.0_dp, energy_scale = 0.0_dp, impulse_found = 0.0_dp, work_found = 0.0_dp
  real(dp) :: energy_multiplier = 0.0_dp, bound_multipliers(6) = 0.0_dp, work_expanded(4) = 0.0_dp
  real(dp) :: work_reversed(3) = 0.0_dp
  logical  :: burn_designed = .false., burn_studied = .false., design_converged = .false.
  ! the march of the burn's study: the instants and the chain, uniform
  ! or of the windows, and its stage solves
  type(points) :: marched_instants
  ! where the instants follow the burn: the fixed ends of the windows
  ! before and after it, between which its start and stop stay
  real(dp) :: window_before = 0.0_dp, window_after = 0.0_dp
  type(chain)  :: marched
  integer      :: marched_solves = 0
  character(len=*), parameter :: burn_names(3) = [character(len=11) :: 'burn_thrust', 'burn_start', 'burn_length']
  character(len=*), parameter :: design_names(3) = [character(len=5) :: 'yaw', 'pitch', 'roll']
  character(len=*), parameter :: torque_names(3) = [character(len=13) :: 'trim_torque_x', 'trim_torque_y', &
       &                                                                   'trim_torque_z']
  integer  :: phases, j, m, n, k, i, bodies, refine, mf
  character(len=1), parameter :: digit(3) = ['1', '2', '3']
  character(len=12) :: names(2)
  real(dp), parameter :: unit(3, 3) = reshape([1, 0, 0, 0, 1, 0, 0, 0, 1], [3, 3])
  character(len=*), parameter :: coordinates(4) = [character(len=8) :: 'x', 'y', 'z', 'weight']

  ! the setup: the geometry, the masses, the planet and its air, the
  ! orbit, the controls and the march
  call setup % declare('left_panel', 'geometry', '0.7 1.1 0 1, -0.7 1.1 0 1, 0.7 6 0 1, -0.7 6 0 1', &
       & 'the control points of the left solar panel, a row each: its place x y z in m and its weight. They go &
       &along the span from its root at the bus to its tip, at each station the leading edge first and the &
       &trailing edge second', &
       & columns=coordinates, choices=[character(len=1) :: '', '', '', ''], &
       & low=[-huge(1.0_dp), -huge(1.0_dp), -huge(1.0_dp), 0.0_dp], high=[(huge(1.0_dp), k = 1, 4)], &
       & least=4, most=40, whole=[(.false., k = 1, 4)])
  call setup % declare('right_panel', 'geometry', '0.7 -1.1 0 1, -0.7 -1.1 0 1, 0.7 -6 0 1, -0.7 -6 0 1', &
       & 'the control points of the right solar panel, as those of the left', &
       & columns=coordinates, choices=[character(len=1) :: '', '', '', ''], &
       & low=[-huge(1.0_dp), -huge(1.0_dp), -huge(1.0_dp), 0.0_dp], high=[(huge(1.0_dp), k = 1, 4)], &
       & least=4, most=40, whole=[(.false., k = 1, 4)])
  call setup % declare('bus', 'geometry', '0.8 0 1.1, -0.8 0 1.1', &
       & 'the sections of the bus from its front to its back, a row each: the place x and the height z of its &
       &centre and its radius, in m; each section is a NURBS circle', &
       & columns=[character(len=8) :: 'x', 'z', 'radius'], choices=[character(len=1) :: '', '', ''], &
       & low=[-huge(1.0_dp), -huge(1.0_dp), 0.0_dp], high=[(huge(1.0_dp), k = 1, 3)], &
       & least=2, most=40, whole=[(.false., k = 1, 3)])
  call setup % declare('bus_density', 'masses', 30.0_dp, 'the areal density of the bus''s skin, its structure &
       &and the equipment within it, in kg/m^2', low=0.0_dp)
  call setup % declare('panel_density', 'masses', 2.5_dp, 'the areal density of the solar panels, in kg/m^2', &
       & low=0.0_dp)
  call setup % declare('masses', 'masses', '150 -0.8 0.00265 -0.06688, 60 0 0 0.8, 15 0 0 -5.3', &
       & 'the point masses, a row each: the mass in kg and its place x y z in m; the first is the thruster, &
       &which thrusts along x at its place, by default on the line through the centre of mass of the bus and &
       &its wheels so that a burn turns nothing, then the payload, then the tip mass of a gravity-gradient boom &
       &toward the zenith, its mast without mass or drag. The default spacecraft is so stable in the gravity &
       &gradient, pointing at the Earth: I_x > I_z steadies its pitch, and the boom raises I_y near I_z, so &
       &that its roll and yaw lie in the region of DeBra and Delp', &
       & columns=[character(len=8) :: 'mass', 'x', 'y', 'z'], choices=[character(len=1) :: '', '', '', ''], &
       & low=[0.0_dp, -huge(1.0_dp), -huge(1.0_dp), -huge(1.0_dp)], high=[(huge(1.0_dp), k = 1, 4)], &
       & least=1, most=20, whole=[(.false., k = 1, 4)])
  call setup % declare('oblateness', 'planet', 'yes', [character(len=3) :: 'no', 'yes'], 'yes: the Earth''s &
       &J2, the flattening that turns an inclined orbit''s plane about the pole; no: a sphere')
  call setup % declare('air_density', 'planet', 3.0e-12_dp, 'the density of the air at the reference height, &
       &in kg/m^3', low=0.0_dp)
  call setup % declare('reference_height', 'planet', 400.0_dp, 'the reference height of the air''s density, in &
       &km above the equatorial radius', low=0.0_dp)
  call setup % declare('scale_height', 'planet', 60.0_dp, 'the height over which the air''s density falls by &
       &e, in km', low=0.0_dp, open_low=.true.)
  call setup % declare('drag_coefficient', 'planet', 2.2_dp, 'the drag coefficient of a solar panel''s plate in &
       &the free-molecular flow', low=0.0_dp)
  call setup % declare('bus_drag', 'planet', 8.36_dp, 'the drag area C_D A of the bus, in m^2', low=0.0_dp)
  call setup % declare('altitude', 'orbit', 400.0_dp, 'the altitude of the orbit''s perigee, in km above the &
       &equatorial radius, of an ellipse about a spherical Earth, a circle at no eccentricity; with J2 the orbit &
       &departs from that ellipse', low=0.0_dp, open_low=.true.)
  call setup % declare('eccentricity', 'orbit', 0.0_dp, 'the eccentricity of the orbit', low=0.0_dp, high=1.0_dp, &
       & open_high=.true.)
  call setup % declare('inclination', 'orbit', 51.6_dp, 'the inclination of the orbit, in degrees', &
       & low=0.0_dp, high=180.0_dp)
  call setup % declare('node', 'orbit', 0.0_dp, 'the right ascension of the ascending node, in degrees from &
       &the x of the Earth''s axes at the start', low=-360.0_dp, high=360.0_dp)
  call setup % declare('perigee', 'orbit', 0.0_dp, 'the argument of the perigee, in degrees from the ascending &
       &node', low=-360.0_dp, high=360.0_dp)
  call setup % declare('anomaly', 'orbit', 0.0_dp, 'the true anomaly at the start, in degrees from the perigee', &
       & low=-360.0_dp, high=360.0_dp)
  call setup % declare('pointing', 'orbit', 'nadir', [character(len=8) :: 'nadir', 'inertial'], 'nadir: the &
       &spacecraft turns with its orbit, its z toward the Earth; inertial: it holds its attitude among the stars')
  call setup % declare('trim', 'orbit', 'torquers', [character(len=8) :: 'no', 'torquers', 'attitude'], &
       & 'the start at which nothing accelerates: torquers, along the local vertical, the torquers'' constant &
       &torques solved, which then act through the flight beside their pulses; attitude, the torques zero, the &
       &yaw, pitch and roll from the local vertical solved (the torque-equilibrium attitude); no: along the &
       &local vertical, no torque', applies='pointing=nadir')
  call setup % declare('rates', 'orbit', reshape([0.0_dp, 0.0_dp, 0.0_dp], [3, 1]), 'the body''s rates of &
       &turning at the start about its x, y and z, in rad/s, beside its pointing''s', &
       & low=[(-huge(1.0_dp), k = 1, 3)], high=[(huge(1.0_dp), k = 1, 3)], least=1, most=1)
  call setup % declare('torque_x', 'controls', reshape([0.0_dp, 10.0_dp, 10.0_dp], [3, 1]), 'the pulse of the &
       &torquers about x: its amplitude in N m, its start and its length in s', &
       & low=[-huge(1.0_dp), 0.0_dp, 0.0_dp], high=[huge(1.0_dp), huge(1.0_dp), huge(1.0_dp)], least=1, most=1)
  call setup % declare('torque_y', 'controls', reshape([0.0_dp, 10.0_dp, 10.0_dp], [3, 1]), 'the pulse of the &
       &torquers about y, as about x', &
       & low=[-huge(1.0_dp), 0.0_dp, 0.0_dp], high=[huge(1.0_dp), huge(1.0_dp), huge(1.0_dp)], least=1, most=1)
  call setup % declare('torque_z', 'controls', reshape([0.0_dp, 10.0_dp, 10.0_dp], [3, 1]), 'the pulse of the &
       &torquers about z, as about x', &
       & low=[-huge(1.0_dp), 0.0_dp, 0.0_dp], high=[huge(1.0_dp), huge(1.0_dp), huge(1.0_dp)], least=1, most=1)
  call setup % declare('burn', 'controls', reshape([0.0_dp, 100.0_dp, 100.0_dp], [3, 1]), 'the burn of the &
       &thruster: its thrust in N, its start and its length in s', &
       & low=[0.0_dp, 0.0_dp, 0.0_dp], high=[huge(1.0_dp), huge(1.0_dp), huge(1.0_dp)], least=1, most=1)
  call setup % declare('reaction_wheels', 'wheels', 'yes', [character(len=3) :: 'no', 'yes'], 'yes: three &
       &reaction wheels along the body''s x, y and z, each a body on a revolute joint to the bus; no: none')
  call craft % declare_bodies(setup, group='wheels', default='parts', one='the spacecraft one rigid body, each &
       &wheel''s mass and moments among its own and each wheel''s angular momentum about its axis, known from its &
       &motor''s pulse, a load on it', parts='each wheel a rigid body of its own on a revolute joint to the bus', &
       & applies='reaction_wheels=yes')
  call setup % declare('wheels', 'wheels', '0.3 0 0 0, 0 0.3 0 0, 0 0 0.3 0', 'the wheels along x, y and z, a &
       &row each: the place x y z of its centre in m, and its speed relative to the bus at the start in rpm', &
       & columns=[character(len=8) :: 'x', 'y', 'z', 'rpm'], choices=[character(len=1) :: '', '', '', ''], &
       & low=[(-huge(1.0_dp), k = 1, 4)], high=[(huge(1.0_dp), k = 1, 4)], least=3, most=3, &
       & whole=[(.false., k = 1, 4)], applies='reaction_wheels=yes')
  call setup % declare('wheel_mass', 'wheels', 4.0_dp, 'the mass of a wheel, in kg', low=0.0_dp, open_low=.true., &
       & applies='reaction_wheels=yes')
  call setup % declare('wheel_axial', 'wheels', 0.08_dp, 'the moment of inertia of a wheel about its axis, in &
       &kg m^2', low=0.0_dp, open_low=.true., applies='reaction_wheels=yes')
  call setup % declare('wheel_transverse', 'wheels', 0.04_dp, 'the moment of inertia of a wheel about a &
       &diameter, in kg m^2', low=0.0_dp, open_low=.true., applies='reaction_wheels=yes')
  call setup % declare('wheel_limit', 'wheels', 6000.0_dp, 'the fastest speed of a wheel, in rpm: a wheel that &
       &starts faster stops the program, and one driven faster is reported', low=0.0_dp, open_low=.true., &
       & applies='reaction_wheels=yes')
  call setup % declare('wheel_x', 'controls', reshape([0.0_dp, 10.0_dp, 10.0_dp], [3, 1]), 'the pulse of the &
       &motor of the wheel along x: its torque on the wheel in N m, the bus turned the other way, its start and &
       &its length in s', low=[-huge(1.0_dp), 0.0_dp, 0.0_dp], high=[huge(1.0_dp), huge(1.0_dp), huge(1.0_dp)], &
       & least=1, most=1, applies='reaction_wheels=yes')
  call setup % declare('wheel_y', 'controls', reshape([0.0_dp, 10.0_dp, 10.0_dp], [3, 1]), 'the pulse of the &
       &motor of the wheel along y, as along x', low=[-huge(1.0_dp), 0.0_dp, 0.0_dp], &
       & high=[huge(1.0_dp), huge(1.0_dp), huge(1.0_dp)], least=1, most=1, applies='reaction_wheels=yes')
  call setup % declare('wheel_z', 'controls', reshape([0.0_dp, 10.0_dp, 10.0_dp], [3, 1]), 'the pulse of the &
       &motor of the wheel along z, as along x', low=[-huge(1.0_dp), 0.0_dp, 0.0_dp], &
       & high=[huge(1.0_dp), huge(1.0_dp), huge(1.0_dp)], least=1, most=1, applies='reaction_wheels=yes')
  call setup % declare('storm', 'planet', reshape([1.0_dp, 1000.0_dp, 600.0_dp], [3, 1]), 'the storm: the &
       &factor by which the air''s density rises, the start of its rise and the length of its rise in s, sin^2 &
       &in its time, the factor held after; 1: no storm', low=[0.0_dp, 0.0_dp, 0.0_dp], &
       & high=[huge(1.0_dp), huge(1.0_dp), huge(1.0_dp)], least=1, most=1)
  call setup % declare('incidents', 'flight', 'none 0 0 0', 'the incidents of the flight in turn, a row each: &
       &the part lost, a stretch of the left or the right solar panel; a control that fails, a torquer or the &
       &thruster, or that sticks on at the amplitude of its pulse, stuck_ before its name; or a wheel whose &
       &motor fails; the time of the loss, in s; and the two places along the panel''s span between which the &
       &stretch lies, in m, signed coordinates, y for both panels and so negative along the right panel; unread &
       &for a control or a wheel. none: no incident', &
       & columns=[character(len=8) :: 'part', 'time', 'from', 'to'], &
       & choices=[character(len=160) :: 'none|left_panel|right_panel|torque_x|torque_y|torque_z|thruster|&
       &stuck_torque_x|stuck_torque_y|stuck_torque_z|stuck_thruster|wheel_x|wheel_y|wheel_z', '', '', ''], &
       & low=[0.0_dp, 0.0_dp, -huge(1.0_dp), -huge(1.0_dp)], high=[0.0_dp, huge(1.0_dp), huge(1.0_dp), huge(1.0_dp)], &
       & least=1, most=3, whole=[(.false., k = 1, 4)])
  call setup % declare('duration', 'march', 5554.0_dp, 'the time flown, in s; one orbit at 400 km is 5554 s', &
       & low=0.0_dp, open_low=.true.)
  call setup % declare('steps', 'march', 200, 'the steps of the march', low=2)
  call march % declare(setup)
  call setup % declare('prediction', 'march', 'extrapolated', [character(len=12) :: 'extrapolated', 'lumped'], &
       & 'where Newton''s method begins each block of the march. extrapolated: at the last instant of the history, &
       &extrapolated along time; lumped: at the march of the lumped spacecraft, the spacecraft one rigid body &
       &(tier I) begun from the history of its parts, the bus and the wheels placed on it', &
       & applies='reaction_wheels=yes,bodies=parts')
  call setup % declare('study', 'design', 'flight', [character(len=11) :: 'flight', 'sensitivity', 'burn'], &
       & 'flight: the flight of the controls stated; sensitivity: before it, the work of the load over the flight &
       &and its derivatives along the burn''s thrust, start and length, by the expansion of the motion and by the &
       &reverse sweep; burn: before it, the burn of the least impulse whose work and the air''s give the flight at &
       &least energy_gain, its thrust within thrust_limit, its length within burn_lengths and its arc within the &
       &flight, begun from the burn stated, and the flight then flies it. Either study is of a flight without &
       &incidents, begun from a burn of some thrust and length')
  call setup % declare('thrust_limit', 'design', 0.005_dp, 'the largest thrust of the burn, in N, and the scale of &
       &its thrust as a coordinate of the design', low=0.0_dp, open_low=.true., applies='study=sensitivity|burn')
  call setup % declare('burn_lengths', 'design', reshape([100.0_dp, 2000.0_dp], [2, 1]), 'the shortest and the &
       &longest burn, in s', low=[0.0_dp, 0.0_dp], high=[huge(1.0_dp), huge(1.0_dp)], least=1, most=1, &
       & applies='study=burn')
  call setup % declare('energy_gain', 'design', 0.0_dp, 'the least energy the flight gains, in J: the work of the &
       &load over it, the burn''s and the air''s; 0 recovers what the air removes', applies='study=burn')
  call setup % declare('sensitivity_of', 'design', 'work', [character(len=8) :: 'work', 'impulse'], 'the &
       &functional the study sensitivity differentiates along the burn: work, the work W_nc of the load over &
       &the flight, or impulse, the impulse of the burn, the march''s quadrature of the thrust', &
       & applies='study=sensitivity')
  call setup % declare('newton_tolerance', 'design', 1.0e-12_dp, 'the balanced tolerance of Newton''s iteration &
       &in each block of the march of a study, |F| <= tol (|F_0| + || |J| |x| + |rhs| ||)', low=0.0_dp, &
       & open_low=.true., applies='study=sensitivity|burn')
  call setup % declare('design_iterations', 'design', 100, 'the most iterates of the design', low=1, &
       & applies='study=burn')
  call setup % declare('design_tolerance', 'design', 1.0e-8_dp, 'the tolerance of the design''s conditions of &
       &Karush, Kuhn and Tucker, relative to their first values', low=0.0_dp, open_low=.true., &
       & applies='study=burn')
  call setup % declare('norm_law', 'march', 'levels', [character(len=12) :: 'levels', 'acceleration', 'homogeneous'], &
       & 'the law of each body''s norm, the Euler parameters'' eta^2 + eps.eps - 1 = 0. levels: D^2 c, c and Dc, &
       &each with a multiplier, c and Dc kept at every moment, second order under DIRK(4). acceleration: D^2 c alone &
       &with its multiplier, the law of index one, the family''s order, c drifting at it. homogeneous: the rotation &
       &and the angular velocity those of q / |q|, of degree zero in q, so that |q| is a gauge that D^2 c alone fixes, &
       &its reaction zero, and the drift of c reaches no law')
  call setup % declare('march_placement', 'march', 'uniform', [character(len=8) :: 'uniform', 'windows', 'burn'], &
       & 'the instants and the families of the burn''s study. uniform: the steps and the scheme stated. windows: &
       &the march of the table windows. burn: the march of the table burn_windows, whose ends may be the burn''s &
       &start and stop, so that its instants follow the burn''s design', applies='study=sensitivity|burn')
  call setup % declare('burn_windows', 'march', 'dirk 4 60 time 2395.6, dirk 4 80 start 0, dirk 4 79 stop 0, &
       &dirk 4 80 time 3595.6, dirk 4 60 time 5997.788', 'the windows of the march in turn, a row each: its time &
       &integrator, the order of accuracy of the integrator, its count of equal steps, and where it ends: at a &
       &time (the end column, in s), at the burn''s start t_s, or at its stop t_s + dt. The first starts at &
       &t = 0 and each other where the one before it ends, and the last ends at the duration. The counts stay &
       &as stated whatever the design, so that every instant is affine in t_s and dt and moves with them, the &
       &instants pinned there to their places, t_k - tau_k(t_s, dt) = 0. A design at which a window has no &
       &positive length stops the program. A multistep family carries its history across the ends of the &
       &windows, and steps by DIRK(4) until it has it', &
       & columns=[character(len=8) :: 'scheme', 'order', 'count', 'end_at', 'end'], &
       & choices=[character(len=20) :: 'dirk|bdf|bdf_blend', '', '', 'time|start|stop', ''], &
       & low=[0.0_dp, 1.0_dp, 1.0_dp, 0.0_dp, 0.0_dp], high=[0.0_dp, 6.0_dp, huge(1.0_dp), 0.0_dp, huge(1.0_dp)], &
       & least=1, most=100, whole=[.false., .true., .true., .false., .false.], applies='march_placement=burn')
  call setup % declare('windows', 'march', 'dirk 4 40 2395.6, dirk 4 5 3595.6, dirk 4 40 5997.788', 'the &
       &windows of the march in turn, a row each: its time integrator, the order of accuracy of the integrator, &
       &its time step, and the time at which it ends. The first starts at t = 0 and each other where the one &
       &before it ends, and the last ends at the duration. Each window takes the step nearest its own that &
       &divides it. By default DIRK(4) at 40 s on the coast and at 5 s over the 1200 s about the perigee, the &
       &march the refinement of the burn''s optimum chose. A multistep family (bdf, or bdf_blend, the blend of BDF(p) and BDF(p + 1) cancelling the leading term of &
       &their dissipation) carries its history across the ends of the windows, and steps by DIRK(4) until it &
       &has it', columns=[character(len=8) :: 'scheme', 'order', 'step', 'end'], &
       & choices=[character(len=20) :: 'dirk|bdf|bdf_blend', '', '', ''], low=[0.0_dp, 1.0_dp, 0.0_dp, 0.0_dp], &
       & high=[0.0_dp, 6.0_dp, huge(1.0_dp), huge(1.0_dp)], least=1, most=100, &
       & whole=[.false., .true., .false., .false.], applies='march_placement=windows')
  call setup % receive('satellite_dynamics')

  ! the spacecraft: its panels and its bus from their control points,
  ! its point masses and its thruster
  allocate(craft % panels(2))
  craft % panels(1) = panel_of('left_panel', setup % points('left_panel'))
  craft % panels(2) = panel_of('right_panel', setup % points('right_panel'))
  call craft % bus % form_tube(through=setup % points('bus'))
  craft % bus % areal_density = setup % number('bus_density')
  craft % bus % drag_area     = setup % number('bus_drag')
  rows = setup % points('masses')
  craft % masses = rows(1, :)
  craft % places = rows(2:4, :)
  craft % engine_place = rows(2:4, 1)
  duration = setup % number('duration')
  n        = setup % whole('steps') + 1
  step     = duration / (n - 1)

  ! the reaction wheels along the body's axes, each the equivalent wheel
  ! of a scale chosen below, from the orbit
  allocate(craft % wheels(0))
  if (setup % word('reaction_wheels') == 'yes') then
     rows = setup % points('wheels')
     deallocate(craft % wheels)
     allocate(craft % wheels(3))
     do k = 1, 3
        craft % wheels(k) % name       = 'wheel_' // 'xyz'(k:k)
        craft % wheels(k) % axis       = unit(:, k)
        craft % wheels(k) % place      = rows(1:3, k)
        craft % wheels(k) % mass       = setup % number('wheel_mass')
        craft % wheels(k) % axial      = setup % number('wheel_axial')
        craft % wheels(k) % transverse = setup % number('wheel_transverse')
        speeds(k) = rows(4, k) * pi / 30.0_dp
        if (abs(rows(4, k)) > setup % number('wheel_limit')) then
           print '(a, f10.2, a, f10.2, a)', 'wheels: the wheel along ' // 'xyz'(k:k) // ' starts at ', rows(4, k), &
                & ' rpm, past their limit of ', setup % number('wheel_limit'), ' rpm'
           error stop 'satellite_dynamics: a wheel starts faster than the wheels'' limit: raise wheel_limit'
        end if
     end do
  end if
  bodies = 1 + size(craft % wheels)
  ! the fidelity: at one body (tier I) the wheels are among the
  ! spacecraft's mass and moments, their angular momenta a load
  ! without wheels the spacecraft is one body at either tier
  call craft % read_bodies(setup)
  if (size(craft % wheels) == 0) craft % bodies = RIGID_PARTS
  if (craft % bodies == ONE_BODY) then
     bodies = 1
     craft % wheels % scale = 1.0_dp
  end if

  ! the planet, and the orbit of the elements stated: the start's place
  ! and velocity, the local vertical's axes and their rate of turning
  planet = central_gravity()
  if (setup % word('oblateness') == 'no') planet % j2 = 0.0_dp
  radius       = (planet % equatorial_radius + 1000.0_dp * setup % number('altitude')) &
       &         / (1.0_dp - setup % number('eccentricity'))
  eccentricity = setup % number('eccentricity')
  semi_latus   = radius * (1.0_dp - eccentricity * eccentricity)
  inclination  = setup % number('inclination') * pi / 180.0_dp
  node         = setup % number('node') * pi / 180.0_dp
  anomaly      = setup % number('anomaly') * pi / 180.0_dp
  latitude     = setup % number('perigee') * pi / 180.0_dp + anomaly
  mean_motion  = sqrt(planet % gravitational_parameter / radius**3)
  orbit_rate   = sqrt(planet % gravitational_parameter / semi_latus**3) * (1.0_dp + eccentricity * cos(anomaly))**2

  ! THE SCALE of the equivalent wheels among rigid parts, the one that
  ! brings the fastest absolute speed the flight can reach to 0.05 rad
  ! a step, and 1 where that is slower. A wheel's angular momentum
  ! about its axis changes by its motor's torque alone, so that its
  ! absolute speed reaches at most |s_0| + |e . omega_0| + |tau| T / I_a:
  ! its speed stated, the bus's rate along its axis at the start, at
  ! most the rates stated and the local vertical's, and its pulse's
  ! impulse over its axial moment. An idle wheel is then of a scale near
  ! 1, nearly the wheel itself
  if (size(craft % wheels) > 0 .and. craft % bodies == RIGID_PARTS) then
     rows = setup % points('rates')
     reach = norm2(rows(:, 1))
     if (setup % word('pointing') == 'nadir') reach = reach + orbit_rate
     scale = 1.0_dp
     do k = 1, 3
        rows = setup % points('wheel_' // 'xyz'(k:k))
        scale = max(scale, (abs(speeds(k)) + reach + abs(rows(1, 1)) * rows(3, 1) / craft % wheels(k) % axial) &
             &             * step / 0.05_dp)
     end do
     craft % wheels % scale = scale
  end if
  track  = [cos(node), sin(node), 0.0_dp]
  normal = [-cos(inclination) * sin(node), cos(inclination) * cos(node), sin(inclination)]
  outward = cos(latitude) * track + sin(latitude) * normal
  track   = -sin(latitude) * [cos(node), sin(node), 0.0_dp] + cos(latitude) * normal
  normal  = [sin(inclination) * sin(node), -sin(inclination) * cos(node), cos(inclination)]
  start   = semi_latus / (1.0_dp + eccentricity * cos(anomaly)) * outward
  orbit_velocity = sqrt(planet % gravitational_parameter / semi_latus) &
       &           * (eccentricity * sin(anomaly) * outward + (1.0_dp + eccentricity * cos(anomaly)) * track)
  vertical(:, 1) = track
  vertical(:, 2) = -normal
  vertical(:, 3) = -outward
  placing = start - craft % centre()
  call start_at([0.0_dp, 0.0_dp, 0.0_dp])
  families = march % families(setup)

  ! THE TRIM, pointing at the Earth: the start at which nothing
  ! accelerates, its design the torquers' constant torques along the
  ! local vertical or the yaw, the pitch and the roll with no torque,
  ! each a coordinate of the design of a manifold of two steps of the
  ! flight; its objective the torquers' effort or the drag; its laws
  ! that the bus's mean angular acceleration vanishes
  if (setup % word('pointing') == 'nadir' .and. setup % word('trim') /= 'no') then
     if (setup % word('trim') == 'torquers') then
        omega = continuous_manifold(time=interval(0.0_dp, 2.0_dp * step), &
             &                      design=[(parameter(trim(torque_names(k)), 0.0_dp), k = 1, 3)])
     else
        omega = continuous_manifold(time=interval(0.0_dp, 2.0_dp * step), &
             &                      design=[(parameter(trim(design_names(k)), 0.0_dp), k = 1, 3)])
     end if
     domega  = omega % boundary(omega % coordinate('t'), 0.0_dp)
     omega_h = omega % discretize(time=points(3), design=expansion(order=0))
     t       = omega % coordinate('t')
     ta      = 0.0_dp
     if (setup % word('trim') == 'torquers') then
        torques = [(omega % coordinate(trim(torque_names(k))), k = 1, 3)]
        call state(omega, domega, flight, b, wheel_bodies, airspeed, turning, motors, momenta, supply_power, L, &
             &     load_unknowns, load_stated, vehicle=craft, name='spacecraft', start=resumed, &
             &     start_rates=resumed_rates, momenta_0=initial_momenta, supplying=supply, trims=torques)
        objective = integral((0.5_dp / (2.0_dp * step)) * (torques(1) * torques(1) + torques(2) * torques(2) &
             &                + torques(3) * torques(3)), over=omega)
     else
        designs = [(omega % coordinate(trim(design_names(k))), k = 1, 3)]
        call state(omega, domega, flight, b, wheel_bodies, airspeed, turning, motors, momenta, supply_power, L, &
             &     load_unknowns, load_stated, vehicle=craft, name='spacecraft', start=resumed, &
             &     start_rates=resumed_rates, momenta_0=initial_momenta, supplying=supply, angles=designs)
        objective = integral((-1.0_dp / (2.0_dp * step)) * (load_unknowns(1) * airspeed(1) + load_unknowns(2) &
             &                * airspeed(2) + load_unknowns(3) * airspeed(3)) &
             &                / sqrt(airspeed(1) * airspeed(1) + airspeed(2) * airspeed(2) + airspeed(3) * airspeed(3)), &
             &                over=omega)
     end if
     pitching  = b % angular_acceleration()
     trimming  = continuous_residual(omega % design(), [(integral(pitching(k) / (2.0_dp * step), over=omega), &
          &                                              k = 1, 3)])
     pi_trim   = trimming % multiplier('pi_trim')
     L         = objective + L + pi_trim * trimming
     associate (L_h => L % discretize(omega_h, time=families % extension(3)))
       estimate = motion_estimate(omega, t)
       M_h = discrete_minimizer(L_h, newton(elimination(dense_direct()), tolerance=1.0e-12_dp, chord=.true.), &
            &                   design_iterations=50)
       call set_verbosity(1)
       call L_h % minimize(estimate, solution, by=M_h, converged=converged)
       call set_verbosity(0)
     end associate
     if (.not. converged) error stop 'satellite_dynamics: the trim found no start at which nothing accelerates'
     f_h = solution % fields(['pi_trim'])
     prices = [(f_h % value(1, k), k = 1, 3)]
     if (setup % word('trim') == 'torquers') then
        f_h = solution % fields(torque_names)
        trim_torques = [(f_h % value(1, k), k = 1, 3)]
        print '(a, 3es16.8)', 'trim: the torquers'' torques about x, y, z (N m)', trim_torques
     else
        f_h = solution % fields(design_names)
        found = [(f_h % value(1, k), k = 1, 3)]
        print '(a, 3es16.8)', 'trim: yaw, pitch, roll angles of the attitude (deg)', found * 180.0_dp / pi
     end if
     print '(a, 3es16.8)', 'trim: the laws'' multipliers  ', prices
     allocate(es(3))
     do k = 1, 3
        f_h = pitching(k) % at(solution)
        call f_h % values(es)
        print '(a, i0, a, 3es12.4)', 'trim: angular acceleration ', k, ' at the instants', es
     end do
     deallocate(es)
     call start_at(found)
  end if

  ! one body: each wheel's angular momentum about its axis at the start,
  ! h = I_a (s + e . omega), s its speed relative to the bus stated
  if (craft % bodies == ONE_BODY) then
     associate (q => resumed(4:7, 1), dq => resumed_rates(4:7, 1))
       bus_rates = 2.0_dp * (q(1) * dq(2:4) - dq(1) * q(2:4) - cross(q(2:4), dq(2:4)))
     end associate
     do k = 1, size(craft % wheels)
        initial_momenta(k) = craft % wheels(k) % axial * (speeds(k) + dot_product(craft % wheels(k) % axis, bus_rates))
     end do
  end if

  ! the incidents in the order of their times, each at the instant of the
  ! march nearest its time
  schedule = incident_schedule(setup % words('incidents', 'part'), setup % column('incidents', 'time'), &
       & setup % column('incidents', 'from'), setup % column('incidents', 'to'), duration, n)
  phases = schedule % phases()

  ! THE BURN'S STUDY, on a manifold of the whole flight whose design is
  ! the burn's thrust over the thrust's limit and its start and length
  ! over the duration, begun at the burn stated, its thrust the burn's
  ! sin^2 at a phase clamped to the arc (designed_burn). sensitivity:
  ! the work of the load over the flight W, the design pinned, and its
  ! derivatives by the expansion of the motion along the design and by
  ! the reverse sweep, minus the pins' multipliers. burn: the least
  ! impulse, the integral of the thrust, whose W is at least the
  ! energy's gain, within the bounds, found by the design iteration of
  ! BFGS, since the clamp's derivative is a step that reads the design
  ! and no second derivative exists; the flight then flies it. The
  ! impulse is in units of the burn stated, and W in units of its
  ! impulse at the circular speed of the orbit's semi-major axis
  if (setup % word('study') /= 'flight') then
     if (phases > 1) error stop 'satellite_dynamics: a study of the burn is of a flight without incidents'
     rows = setup % points('burn')
     if (.not. (rows(1, 1) > 0.0_dp .and. rows(3, 1) > 0.0_dp)) error stop 'satellite_dynamics: a study of the &
          &burn begins from a burn of some thrust and length'
     thrust_limit = setup % number('thrust_limit')
     burn_begun   = [rows(1, 1) / thrust_limit, rows(2, 1) / duration, rows(3, 1) / duration]
     omega = continuous_manifold(time=interval(0.0_dp, duration), &
          &                      design=[(parameter(trim(burn_names(k)), burn_begun(k)), k = 1, 3)])
     domega    = omega % boundary(omega % coordinate('t'), 0.0_dp)
     t         = omega % coordinate('t')
     ta        = 0.0_dp
     fractions = [(omega % coordinate(trim(burn_names(k))), k = 1, 3)]
     burns     = [thrust_limit * fractions(1), duration * fractions(2), duration * fractions(3)]
     torques   = [(0.0_dp * t + trim_torques(k), k = 1, 3)]
     call state(omega, domega, flight, b, wheel_bodies, airspeed, turning, motors, momenta, supply_power, L, &
          &     load_unknowns, load_stated, vehicle=craft, name='spacecraft', start=resumed, &
          &     start_rates=resumed_rates, momenta_0=initial_momenta, supplying=supply, trims=torques, burns=burns, &
          &     thrust_power=thrusting, thrust_force=burn_force, thrust_axis=burn_axis, torquer_power=torquing)
     worked    = integral(supply_power, over=omega)
     thrusted  = integral(thrusting, over=omega)
     impulse = integral(designed_burn(t, burns), over=omega)
     call march_of_the_study(marched_instants, marched, marched_solves)
     if (setup % word('study') == 'sensitivity') then
        pins    = continuous_residual(omega % design(), [(fractions(k) - burn_begun(k), k = 1, 3)])
        kappa   = pins % multiplier('kappa')
        if (setup % word('sensitivity_of') == 'impulse') then
           L = impulse + L + kappa * pins
        else
           L = worked + L + kappa * pins
        end if
        omega_h = omega % discretize(time=marched_instants, design=expansion(order=1))
     else
        burn_lengths  = reshape(setup % points('burn_lengths'), [2])
        impulse_scale = 0.5_dp * rows(1, 1) * rows(3, 1)
        energy_scale  = impulse_scale * sqrt(planet % gravitational_parameter / radius)
        shortfall = continuous_residual(omega % design(), [integral((setup % number('energy_gain') / duration &
             &                          - supply_power) / energy_scale, over=omega)], inequality=.true.)
        within    = continuous_residual(omega % design(), [0.0_dp - fractions(1), fractions(1) - 1.0_dp, &
             &                          0.0_dp - fractions(2), fractions(2) + fractions(3) - 1.0_dp, &
             &                          burn_lengths(1) / duration - fractions(3), &
             &                          fractions(3) - burn_lengths(2) / duration], inequality=.true.)
        ! where the instants follow the burn, its start and stop within
        ! the windows' fixed ends, so that every step stays positive:
        ! these bounds in place of t_s >= 0 and t_s + dt <= T, which they
        ! imply and whose gradients are theirs
        if (setup % word('march_placement') == 'burn') then
           within = continuous_residual(omega % design(), [0.0_dp - fractions(1), fractions(1) - 1.0_dp, &
                &   window_before / duration - fractions(2), fractions(2) + fractions(3) - window_after / duration, &
                &   burn_lengths(1) / duration - fractions(3), fractions(3) - burn_lengths(2) / duration], &
                &   inequality=.true.)
        end if
        mu_energy = shortfall % multiplier('mu_energy')
        mu_bounds = within % multiplier('mu_bounds')
        L         = integral(designed_burn(t, burns) / impulse_scale, over=omega) + L + mu_energy * shortfall &
             &      + mu_bounds * within
        omega_h   = omega % discretize(time=marched_instants, design=expansion(order=0))
     end if
     associate (L_h => L % discretize(omega_h, time=marched))
       estimate = motion_estimate(omega, t)
       M_h = discrete_minimizer(L_h, newton(elimination(dense_direct()), &
            &                   tolerance=setup % number('newton_tolerance'), chord=.true.), &
            &                   design_iterations=setup % whole('design_iterations'), &
            &                   design_tolerance=setup % number('design_tolerance'))
       if (setup % word('study') == 'burn') call set_verbosity(1)
       call L_h % minimize(estimate, solution, continued=.true., by=M_h, converged=design_converged)
       call set_verbosity(0)
     end associate
     print '(a, i0, a, i0, a)', 'march: ', solution % num_points(), ' instants, ', marched_solves, ' stage solves'
     f_h = worked % at(solution)
     work_found = f_h % value(1, 1)
     f_h = impulse % at(solution)
     impulse_found = f_h % value(1, 1)
     f_h = thrusted % at(solution)
     print '(a, es24.16, a, es24.16, a)', 'march: the work of the thrust ', f_h % value(1, 1), &
          & ' J, of the rest of the supply (drag, torquers, motors) ', work_found - f_h % value(1, 1), ' J'
     call thrust_by_parts()
     if (setup % word('study') == 'sensitivity') then
        ! along the burn's thrust in N, its start and its length in s,
        ! of the functional differentiated
        f_h = worked % at(solution)
        if (setup % word('sensitivity_of') == 'impulse') f_h = impulse % at(solution)
        work_expanded = f_h % value(1, 1:4) / [1.0_dp, thrust_limit, duration, duration]
        f_h = solution % fields(['kappa'])
        work_reversed = -f_h % value(1, 1:3)
        ! where the instants follow the burn: less the pins' multipliers,
        ! -dW_h/dt_k, times the instants' rates in the design
        if (allocated(marched_instants % design_rate)) then
           f_h = solution % fields(['pin of the instants'])
           do k = 1, size(marched_instants % design_rate, 1)
              work_reversed = work_reversed - f_h % value(k, 1) * marched_instants % design_rate(k, :)
           end do
        end if
        work_reversed = work_reversed / [thrust_limit, duration, duration]
        print '(a, es24.16, a, es24.16, a)', 'sensitivity: the work of the load ', work_found, ' J, the impulse ', &
             & impulse_found, ' N s'
        if (setup % word('sensitivity_of') == 'impulse') then
           print '(a)', 'sensitivity: the impulse''s derivatives along the thrust (N s/N), the start and the length &
                &(N s/s), by the expansion, then by the reverse sweep'
        else
           print '(a)', 'sensitivity: the work''s derivatives along the thrust (J/N), the start and the length &
                &(J/s), by the expansion, then by the reverse sweep'
        end if
        print '(a, 3es24.16)', '   expansion ', work_expanded(2:4)
        print '(a, 3es24.16)', '   reverse   ', work_reversed
     else
        f_h = solution % fields(burn_names)
        burn_found = [thrust_limit * f_h % value(1, 1), duration * f_h % value(1, 2), duration * f_h % value(1, 3)]
        f_h = solution % fields(['mu_energy'])
        energy_multiplier = f_h % value(1, 1)
        f_h = solution % fields(['mu_bounds'])
        bound_multipliers = f_h % value(1, 1:6)
        if (setup % word('march_placement') == 'burn') then
           print '(a)', 'burn: the bounds of the start and the stop are those of the windows about the burn, &
                &t_s >= t_a and t_s + dt <= t_b'
        end if
        print '(a, 3es24.16)', 'burn: the thrust (N), the start and the length (s) found', burn_found
        print '(a, es24.16, a, es24.16, a)', 'burn: the impulse ', impulse_found, ' N s, the work of the load ', &
             & work_found, ' J'
        print '(a, es24.16)', 'burn: the middle of the arc (s)', burn_found(2) + 0.5_dp * burn_found(3)
        print '(a, es24.16)', 'burn: the multiplier of the energy''s law', energy_multiplier
        print '(a, 6es12.4)', 'burn: the multipliers of the bounds', bound_multipliers
        if (.not. design_converged) print '(a)', 'burn: the design iteration ended at its most iterates short of &
             &its tolerance; the burn flown is the last it accepted'
        burn_designed = .true.
     end if
     burn_studied = .true.
  end if

  ! THE FLIGHT, a phase at a time: the domain, the instants, and the
  ! spacecraft's Lagrangian with the virtual work of its load
  times = [((k - 1) * duration / (n - 1), k = 1, n)]
  allocate(e(n), p(n), departed(n), ending(phases), x(n, 18), ws(n), source=0.0_dp)
  departed = 0.0_dp
  do j = 1, phases
     ta = (schedule % first_instant(j) - 1) * step
     tb = (schedule % first_instant(j + 1) - 1) * step
     if (j == 1) ta = 0.0_dp
     if (j == phases) tb = duration
     m = schedule % first_instant(j + 1) - schedule % first_instant(j) + 1

     ! the incident that begins this phase: the spacecraft loses its part,
     ! and its motion continues where the body's point at its new centre
     ! of mass was; the wheels, whose centres do not move, continue as
     ! they ended
     if (j > 1) then
        c_ended = craft % centre()
        places  = schedule % stretch(j)
        call craft % lose(schedule % part(j), places(1), places(2))
        call refuse_stuck_at_rest(schedule % part(j))
        call craft % continue_motion(ended(:, 1), rates_ended(:, 1), from=c_ended, coordinates=resumed(:, 1), &
             &                       velocities=resumed_rates(:, 1))
        resumed(:, 2:bodies)       = ended(:, 2:bodies)
        resumed_rates(:, 2:bodies) = rates_ended(:, 2:bodies)
     end if

     omega   = continuous_manifold(time=interval(ta, tb))
     domega  = omega % boundary(omega % coordinate('t'), ta)
     t       = omega % coordinate('t')
     torques = [(0.0_dp * t + trim_torques(k), k = 1, 3)]
     call state(omega, domega, flight, b, wheel_bodies, airspeed, turning, motors, momenta, supply_power, L, &
          &     load_unknowns, load_stated, vehicle=craft, name='spacecraft', start=resumed, &
          &     start_rates=resumed_rates, momenta_0=initial_momenta, supplying=supply, trims=torques)
     parts = [b, wheel_bodies(1:bodies - 1)]
     residual = continuous_residual(L)
     ! among rigid parts, each block begun from the lumped spacecraft
     ! where the setup asks
     predicted = size(craft % wheels) > 0 .and. craft % bodies == RIGID_PARTS .and. &
          &      setup % word('prediction') == 'lumped'
     ! the parts' residual composing the lumped spacecraft's, its coarser
     ! tier, through its constructor: discretized with it on its instants
     ! and chain, and each block begun from the lumped spacecraft's
     ! solution there
     if (predicted) residual = composing_lumped_spacecraft(of=residual)

     ! the planet's and the spacecraft's records
     if (j == 1) then
        call link % open('satellite_dynamics.jsonl')
        call setup % send(link)
        call link % begin('planet')
        call link % put('gravitational_parameter', planet % gravitational_parameter)
        call link % put('equatorial_radius', planet % equatorial_radius)
        call link % put('j2', planet % j2)
        call link % put('rate', earth_rate)
        call link % put('angle', 0.0_dp)
        call link % send()
        call link % begin('spacecraft')
        call put_spacecraft()
        call link % send()
        call link % begin('trim')
        call link % put('yaw', found(1))
        call link % put('pitch', found(2))
        call link % put('roll', found(3))
        call link % put('torque_x', trim_torques(1))
        call link % put('torque_y', trim_torques(2))
        call link % put('torque_z', trim_torques(3))
        call link % send()
        if (burn_studied) call put_burn_study()
        print '(a, f9.2, a, 3f8.3, a)', 'the spacecraft: ', craft % mass(), ' kg, centre of mass', craft % centre(), ' m'
        axes = craft % inertia()
        print '(a, 3f12.3)', 'moments of inertia about x, y, z (kg m^2):', (axes(k, k), k = 1, 3)
        print '(a, 3f12.3)', 'products of inertia xy, xz, yz (kg m^2):  ', axes(1, 2), axes(1, 3), axes(2, 3)
        print '(a, 2f9.3)', 'left and right panel areas (m^2):', [(craft % panels(k) % area(), k = 1, 2)]
        if (size(craft % wheels) > 0 .and. craft % bodies == RIGID_PARTS) print '(a, i0, a, f7.2, a, es10.3)', &
             & 'the reaction wheels: ', size(craft % wheels), ' of ', craft % wheels(1) % mass, ' kg beside the bus, &
             &each the equivalent wheel of the scale ', craft % wheels(1) % scale
        if (size(craft % wheels) > 0 .and. craft % bodies == ONE_BODY) print '(a, i0, a, f7.2, a)', &
             & 'the reaction wheels: ', size(craft % wheels), ' of ', craft % wheels(1) % mass, ' kg among the &
             &spacecraft''s mass and moments, their angular momenta a load (one body)'
        print '(a, f10.3, a, f10.3, a)', 'the orbit: ', radius / 1000.0_dp, ' km from the centre, period ', &
             & 2.0_dp * pi / mean_motion, ' s'
     end if

     ! the march: dirk(2) on the first instant, then the scheme, on the
     ! phase's instants, or, where a block does not converge, on r times
     ! as many (the step's control)
     refine = 1
     do
        mf = refine * (m - 1) + 1
        omega_h = omega % discretize(time=points(mf))
        associate (R_h => residual % discretize(omega_h, time=families % extension(mf)))
          estimate = motion_estimate(omega, t)
          if (predicted) then
             ! the lumped spacecraft to 1e-6 of its first residual: the
             ! start it gives the parts is as near at 1e-6 as at 1e-12
             ! (their first residual 7.4e-2 against 7.2e-2), and in three
             ! steps a block rather than seven
             M_h = discrete_minimizer(R_h, newton(elimination(dense_direct()), tolerance=1.0e-12_dp, chord=.true.), &
                  & predictor_minimizer=newton(elimination(dense_direct()), tolerance=1.0e-6_dp, chord=.true.))
          else
             M_h = discrete_minimizer(R_h, newton(elimination(dense_direct()), tolerance=1.0e-12_dp, chord=.true.))
          end if
          call R_h % minimize(estimate, solution, continued=.true., by=M_h, converged=converged)
        end associate
        if (converged) exit
        if (refine == 8) then
           print '(a, i0, a, f10.2, a, f10.2, a, es10.3, a)', 'phase ', j, ' from ', ta, ' to ', tb, &
                & ' s: a block of the march did not converge at the step ', step / refine, ' s, an eighth of the stated'
           if (size(craft % wheels) > 0 .and. craft % bodies == RIGID_PARTS) print '(a, es10.3, a)', &
                & 'the equivalent wheels are of the scale ', &
                & craft % wheels(1) % scale, ', from the fastest speed the flight can reach'
           error stop 'satellite_dynamics: a block of the march did not converge at the step stated nor at a half, &
                &a quarter or an eighth of it'
        end if
        refine = 2 * refine
        print '(a, i0, a, f10.2, a, f10.2, a, i0, a, es10.3, a)', 'phase ', j, ' from ', ta, ' to ', tb, &
             & ' s: a block did not converge; the phase is marched again on ', refine, ' steps a step, of ', &
             & step / refine, ' s'
     end do
     if (refine > 1) then
        call link % begin('refinement')
        call link % put('phase', j)
        call link % put('from', ta)
        call link % put('to', tb)
        call link % put('factor', refine)
        call link % send()
     end if

     ! the laws of the load: their largest defect against the load
     allocate(defect(mf), size_of(mf))
     size_of = 0.0_dp
     work = 0.0_dp
     do i = 1, 6
        f   = load_unknowns(i) - load_stated(i)
        f_h = f % at(solution)
        call f_h % values(defect)
        work = max(work, maxval(abs(defect)))
        f_h = load_stated(i) % at(solution)
        call f_h % values(defect)
        size_of = max(size_of, abs(defect))
     end do
     print '(a, i0, a, es10.2, a, es10.2)', 'phase ', j, ': the laws of the load, largest defect ', work, &
          & ' against the load''s largest ', maxval(size_of)
     ! the conditions of the bodies' norms and of the wheels' hinges:
     ! their largest defect, in m for a hinge's place, round-off at the
     ! orbit's radius near 1e-9
     if (size(craft % wheels) > 0) then
        work = 0.0_dp
        do i = 1, size(flight % condition)
           f_h = flight % condition(i) % at(solution)
           call f_h % values(defect)
           work = max(work, maxval(abs(defect)))
        end do
        print '(a, i0, a, es10.2)', 'phase ', j, ': the norms and the hinges, largest defect ', work
     end if
     deallocate(defect, size_of)

     ! the place, the velocity, the attitude, the rates, the altitude, the
     ! speed, the energy and the power at every instant of the phase
     allocate(es(mf), ps(mf), xs(mf, 18), source=0.0_dp)
     do i = 1, 3
        f_h = b % u(i) % at(solution)
        call f_h % values(es)
        xs(:, i) = es + b % centre(i)
        f_h = b % velocity(i) % at(solution)
        call f_h % values(es)
        xs(:, 3 + i) = es
     end do
     f_h = b % eta % at(solution)
     call f_h % values(es)
     xs(:, 7) = es
     do i = 1, 3
        f_h = b % eps(i) % at(solution)
        call f_h % values(es)
        xs(:, 7 + i) = es
        f_h = turning(i) % at(solution)
        call f_h % values(es)
        xs(:, 10 + i) = es
     end do
     do k = 1, mf
        xs(k, 14) = norm2(xs(k, 1:3)) - planet % equatorial_radius
        xs(k, 15) = norm2(xs(k, 4:6))
     end do
     ! the wheels' speeds relative to the bus, and the energy and the
     ! power of the wheels themselves, from their angular momenta
     energy = 1.0_dp * flight % energy
     power  = 1.0_dp * supply_power
     w_bus  = b % angular_velocity()
     do k = 1, size(craft % wheels)
        if (craft % bodies == ONE_BODY) exit
        associate (wheel => craft % wheels(k))
          spin = wheel_bodies(k) % angular_velocity()
          axial(k) = wheel % axis(1) * spin(1) + wheel % axis(2) * spin(2) + wheel % axis(3) * spin(3)
          f = wheel % scale * axial(k) - (wheel % axis(1) * w_bus(1) + wheel % axis(2) * w_bus(2) &
               &                          + wheel % axis(3) * w_bus(3))
          f_h = f % at(solution)
          call f_h % values(es)
          xs(:, 15 + k) = es
          energy = energy + (wheel % scale * (wheel % scale - 1.0_dp) * wheel % axial / 2.0_dp) * axial(k) * axial(k)
        end associate
     end do
     ! one body: each wheel's speed relative to the bus h / I_a - e .
     ! omega, the energy of its spin h^2 / (2 I_a) and its rate, the
     ! motor's torque times h / I_a
     do k = 1, size(craft % wheels)
        if (craft % bodies == RIGID_PARTS) exit
        associate (wheel => craft % wheels(k))
          f = (1.0_dp / wheel % axial) * momenta(k) - (wheel % axis(1) * w_bus(1) + wheel % axis(2) * w_bus(2) &
               &                                       + wheel % axis(3) * w_bus(3))
          f_h = f % at(solution)
          call f_h % values(es)
          xs(:, 15 + k) = es
          energy = energy + (0.5_dp / wheel % axial) * momenta(k) * momenta(k)
        end associate
     end do
     ! the motion the phase ends with, from which the next continues
     do k = 1, bodies
        associate (body => parts(k))
          do i = 1, 7
             f_h = body % velocity(i) % at(solution)
             call f_h % values(ps)
             rates_ended(i, k) = ps(mf)
          end do
          do i = 1, 3
             f_h = body % u(i) % at(solution)
             call f_h % values(ps)
             ended(i, k) = ps(mf)
          end do
          f_h = body % eta % at(solution)
          call f_h % values(ps)
          ended(4, k) = ps(mf)
          do i = 1, 3
             f_h = body % eps(i) % at(solution)
             call f_h % values(ps)
             ended(4 + i, k) = ps(mf)
          end do
        end associate
     end do
     f_h = energy % at(solution)
     call f_h % values(es)
     f_h = power % at(solution)
     call f_h % values(ps)
     allocate(ss(mf))
     f_h = supply % work % at(solution)
     call f_h % values(ss)
     if (j > 1) then
        departed(schedule % first_instant(j):) = departed(schedule % first_instant(j)) + (before - es(1))
        call link % begin('incident')
        call link % put('part', schedule % part(j))
        call link % put('time', ta)
        call link % put('from', places(1))
        call link % put('to', places(2))
        call put_spacecraft()
        call link % put('energy_before', before)
        call link % put('energy_after', es(1))
        call link % put('departed', before - es(1))
        call link % send()
        print '(a, a, a, f10.2, a, f9.2, a, es14.6, a)', 'incident: the ', schedule % part(j), ' at ', ta, &
             & ' s; the spacecraft now ', craft % mass(), ' kg; the energy departed ', before - es(1), ' J'
     end if
     before = es(mf)
     ending(j) = ps(mf)
     ! one body: each wheel's angular momentum at the phase's end, from
     ! its motor's impulse over the phase unless the motor has failed
     if (craft % bodies == ONE_BODY) then
        do k = 1, size(craft % wheels)
           if (craft % wheels(k) % failed) cycle
           associate (pulse => control_pulse(setup % points('wheel_' // 'xyz'(k:k))))
             initial_momenta(k) = initial_momenta(k) + pulse % impulse_until(tb) - pulse % impulse_until(ta)
           end associate
        end do
     end if

     ! the phase's instants in the flight's, each but its last where a
     ! phase follows, whose first instant is the same time; on finer
     ! instants, every r-th
     do i = 1, m
        if (i == m .and. j < phases) exit
        k = schedule % first_instant(j) + i - 1
        x(k, :) = xs((i - 1) * refine + 1, :)
        e(k) = es((i - 1) * refine + 1)
        p(k) = ps((i - 1) * refine + 1)
        ws(k) = ss((i - 1) * refine + 1)
     end do
     ! the supply the next phase continues from
     supply % before = ss(mf)
     if (j == phases) ws(n) = ss(mf)
     deallocate(es, ps, xs, ss)
  end do

  ! the work of the load, the trapezoids of its power, in each phase
  allocate(sampled(n, 1))
  sampled(:, 1) = schedule % work(times, p, ending)

  ! at most 601 instants a run, at a stride, and the last
  do k = 1, n
     if (mod(k - 1, max(1, (n - 1) / 600)) /= 0 .and. k /= n) cycle
     call link % begin('instant')
     call link % put('t', times(k))
     call link % put('place', x(k, 1:3))
     call link % put('velocity', x(k, 4:6))
     call link % put('euler', x(k, 7:10))
     call link % put('rates', x(k, 11:13))
     call link % put('altitude', x(k, 14))
     call link % put('speed', x(k, 15))
     call link % put('energy', e(k))
     call link % put('power', p(k))
     call link % put('supplied', ws(k))
     call link % put('defect', e(k) - e(1) - ws(k) + departed(k))
     if (size(craft % wheels) > 0) call link % put('wheel_speeds', x(k, 16:18) * 30.0_dp / pi)
     if (phases > 1) then
        call link % put('work', sampled(k, 1))
        call link % put('departed', departed(k))
     end if
     call link % send()
  end do

  ! the energy's balance: its change against the work of the load and
  ! the energy departed
  work = sampled(n, 1)
  call link % begin('balance')
  call link % put('energy_change', e(n) - e(1))
  call link % put('work', work)
  call link % put('largest_difference', maxval(abs(e - e(1) - sampled(:, 1) + departed)))
  ! the work-energy theorem of the solution: E(t) - E(0) = W(t) - D(t),
  ! W the supply the march integrated, its largest defect, and the
  ! scales it is judged against, the energy's rounding and the supply's
  ! gross work
  call link % put('supplied', ws(n))
  call link % put('theorem_defect', supply % defect(e, ws, departed))
  call link % put('energy_rounding', supply % rounding(e))
  call link % put('gross_supply', sum(abs(p(2:) + p(:n - 1)) / 2.0_dp * (times(2:) - times(:n - 1))))
  ! the scheme's label: its power, mean and largest, beside the supply's
  call supply % scheme_power(e, ws, departed, times, scheme_mean, scheme_largest)
  call link % put('scheme_power', scheme_mean)
  call link % put('scheme_power_largest', scheme_largest)
  call link % put('supply_power_largest', maxval(abs(p)))
  if (phases > 1) call link % put('departed', departed(n))
  call link % send()
  call link % close()

  print '(a)', '        t    altitude(km)    speed(m/s)    rates(deg/s)                  wheels(rpm)'
  do k = 1, n, max(1, (n - 1) / 20)
     print '(f10.1, f14.4, f14.4, 3f10.5, 3f10.2)', times(k), x(k, 14) / 1000.0_dp, x(k, 15), &
          & x(k, 11:13) * 180.0_dp / pi, x(k, 16:15 + size(craft % wheels)) * 30.0_dp / pi
  end do
  print '(a, 2es14.6, a, es10.2)', 'energy change and work of the load (J):', e(n) - e(1), work, &
       & '   largest difference', maxval(abs(e - e(1) - sampled(:, 1) + departed))
  print '(a, es10.2, a, es10.2, a)', 'the work-energy theorem, E(t) - E(0) = W(t) - D(t), of the march''s own supply: &
       &largest defect ', supply % defect(e, ws, departed), ' J, the energy''s rounding ', supply % rounding(e), ' J'
  print '(a, a, a, es10.2, a, es10.2, a, es10.2, a)', 'the scheme''s power, ', march % name(setup), &
       & ': mean ', scheme_mean, ' W, largest ', scheme_largest, &
       & ' W; the supply''s largest ', maxval(abs(p)), ' W'
  if (phases > 1) print '(a, es14.6)', 'energy departed with the parts lost (J):', departed(n)
  if (size(craft % wheels) > 0) then
     if (maxval(abs(x(:, 16:18))) * 30.0_dp / pi > setup % number('wheel_limit')) &
          & print '(a, f10.2, a)', 'wheels: driven past their limit, to ', maxval(abs(x(:, 16:18))) * 30.0_dp / pi, &
          & ' rpm; the speeds past it are less accurate than the march: raise wheel_limit'
  end if

contains

  !-------------------------------------------------------------------!
  ! The thrust's work by its parts, on the march of the study: the work
  ! of its force, int f e.v dt, and int f |v| dt, by the march's own
  ! quadrature, and at each instant within ten seconds of the burn the
  ! time, f, the distance r from the planet's centre, |v|, e.v and |e|,
  ! from which the speed at the perigee and the angle there are read.
  ! With them the rate of e.v along the march, e.a + de/dt . v, a the
  ! centre's acceleration, its two parts' integrals against f, the
  ! integral of the torquers' power M_C . omega, and the energy of the
  ! bodies at the first and the last instant, whose change less the
  ! supply's work W closes the balance of Eq. (40)
  !-------------------------------------------------------------------!

  subroutine thrust_by_parts()

    type(discrete_field)  :: g_h
    type(continuous_field):: speeding, turning_axis, quantity
    real(dp), allocatable :: columns(:,:), es(:), places(:,:)
    real(dp)              :: torquer_work
    integer               :: i, n, unit

    burn_speed  = sqrt(b % velocity(1) * b % velocity(1) + b % velocity(2) * b % velocity(2) &
         &           + b % velocity(3) * b % velocity(3))
    burn_along  = burn_axis(1) * b % velocity(1) + burn_axis(2) * b % velocity(2) + burn_axis(3) * b % velocity(3)
    burn_radius = sqrt((b % u(1) + b % centre(1)) * (b % u(1) + b % centre(1)) &
         &           + (b % u(2) + b % centre(2)) * (b % u(2) + b % centre(2)) &
         &           + (b % u(3) + b % centre(3)) * (b % u(3) + b % centre(3)))
    force_worked   = integral(burn_force * burn_along, over=omega)
    speed_thrusted = integral(burn_force * burn_speed, over=omega)
    g_h = force_worked % at(solution)
    print '(a, es24.16, a)', 'march: the work of the thrust''s force, int f e.v dt ', g_h % value(1, 1), ' J'
    g_h = speed_thrusted % at(solution)
    print '(a, es24.16, a)', 'march: the thrust times the speed, int f |v| dt ', g_h % value(1, 1), ' J'
    speeding     = burn_axis(1) * b % acceleration(1) + burn_axis(2) * b % acceleration(2) &
         &       + burn_axis(3) * b % acceleration(3)
    turning_axis = burn_axis(1) % derivative([t]) * b % velocity(1) + burn_axis(2) % derivative([t]) * b % velocity(2) &
         &       + burn_axis(3) % derivative([t]) * b % velocity(3)
    quantity = integral(burn_force * speeding, over=omega)
    g_h = quantity % at(solution)
    print '(a, es24.16, a)', 'march: int f e.a dt ', g_h % value(1, 1), ' J/s'
    quantity = integral(burn_force * turning_axis, over=omega)
    g_h = quantity % at(solution)
    print '(a, es24.16, a)', 'march: int f (de/dt).v dt ', g_h % value(1, 1), ' J/s'
    quantity = integral(torquing, over=omega)
    g_h = quantity % at(solution)
    torquer_work = g_h % value(1, 1)
    print '(a, es24.16, a)', 'march: the torquers'' work, int M_C . omega dt ', torquer_work, ' J'
    ! the bus's norm: its largest departure from one over the instants,
    ! and the largest magnitude of the reaction of its law D^2 c
    quantity = b % norm_squared()
    g_h = quantity % at(solution)
    n   = g_h % num_points()
    allocate(es(n))
    call g_h % values(es)
    print '(a, es12.4, a, es12.4)', 'march: the bus''s |q|^2 - 1, largest ', maxval(abs(es - 1.0_dp)), &
         & ', at the last instant ', es(n) - 1.0_dp
    g_h = b % norm % at(solution)
    call g_h % values(es)
    print '(a, es12.4)', 'march: the reaction of the bus''s norm, largest magnitude ', maxval(abs(es))
    deallocate(es)
    g_h = flight % energy % at(solution)
    n   = g_h % num_points()
    allocate(es(n))
    call g_h % values(es)
    print '(a, 2es25.16, a)', 'march: the energy at the first and the last instant ', es(1), es(n), ' J'
    print '(a, es24.16, a, es24.16, a)', 'march: E(T) - E(0) - W ', es(n) - es(1) - work_found, &
         & ' J, with W less the torquers'' work ', es(n) - es(1) - (work_found - torquer_work), ' J'
    deallocate(es)
    g_h = t % at(solution)
    n   = g_h % num_points()
    allocate(columns(n, 8), es(n))
    call g_h % values(es)
    columns(:, 1) = es
    g_h = burn_force % at(solution)
    call g_h % values(es)
    columns(:, 2) = es
    g_h = burn_radius % at(solution)
    call g_h % values(es)
    columns(:, 3) = es
    g_h = burn_speed % at(solution)
    call g_h % values(es)
    columns(:, 4) = es
    g_h = burn_along % at(solution)
    call g_h % values(es)
    columns(:, 5) = es
    burn_along = sqrt(burn_axis(1) * burn_axis(1) + burn_axis(2) * burn_axis(2) + burn_axis(3) * burn_axis(3))
    g_h = burn_along % at(solution)
    call g_h % values(es)
    columns(:, 6) = es
    g_h = speeding % at(solution)
    call g_h % values(es)
    columns(:, 7) = es
    g_h = turning_axis % at(solution)
    call g_h % values(es)
    columns(:, 8) = es
    burn_rows = setup % points('burn')
    print '(a)', 'burn instant: t (s), f (N), r (m), |v| (m/s), e.v (m/s), |e|, e.a (m/s^2), (de/dt).v (m/s^2)'
    do i = 1, n
       if (columns(i, 1) < burn_rows(2, 1) - 10.0_dp .or. columns(i, 1) > burn_rows(2, 1) + burn_rows(3, 1) + 10.0_dp) cycle
       print '(a, 8es25.17)', 'burn instant: ', columns(i, :)
    end do

    ! every instant of the march, for the figure of the burn: the time,
    ! the centre's place in the ground's axes, the thrust and the
    ! energy of the bodies less its value at the first instant
    allocate(places(n, 4))
    do i = 1, 3
       quantity = b % u(i) + b % centre(i)
       g_h = quantity % at(solution)
       call g_h % values(es)
       places(:, i) = es
    end do
    g_h = flight % energy % at(solution)
    call g_h % values(es)
    places(:, 4) = es - es(1)
    open(newunit=unit, file='study_instants.csv', status='replace')
    write(unit, '(a)') 't_s,x_m,y_m,z_m,r_m,thrust_N,energy_less_initial_J'
    do i = 1, n
       write(unit, '(es24.16, 6(",", es24.16))') columns(i, 1), places(i, 1:3), columns(i, 3), columns(i, 2), &
            & places(i, 4)
    end do
    close(unit)

  end subroutine thrust_by_parts

  ! The march of the burn's study. uniform: the n instants and the
  ! chain of the scheme stated. windows: the instants of the windows in
  ! turn, each window's steps equal, and each step a block of its
  ! window's family, a multistep family by DIRK(4) until its history
  ! is in, carried across the windows' ends. The first instant, which
  ! takes no step, is by DIRK(4). solves: the stages of the steps
  subroutine march_of_the_study(instants, schemes, solves)

    type(points), intent(out) :: instants
    type(chain) , intent(out) :: schemes
    integer     , intent(out) :: solves

    character(len=:), allocatable :: names(:)
    real(dp)    , allocatable :: positions(:), steps(:), ends(:)
    integer     , allocatable :: orders(:)
    type(family), allocatable :: blocks(:)
    type(family) :: f
    real(dp) :: from
    integer  :: k, j, m

    if (setup % word('march_placement') == 'uniform') then
       instants = points(n)
       schemes  = families % extension(n)
       f = family(setup % word('scheme'), setup % whole('order'))
       solves = (n - 1) * f % num_stages()
       return
    end if
    if (setup % word('march_placement') == 'burn') then
       call march_following_the_burn(instants, schemes, solves)
       return
    end if
    names  = setup % words('windows', 'scheme')
    orders = nint(setup % column('windows', 'order'))
    steps  = setup % column('windows', 'step')
    ends   = setup % column('windows', 'end')
    ends(size(ends)) = duration
    positions = [0.0_dp]
    blocks    = [dirk(4)]
    from      = 0.0_dp
    solves    = 0
    do k = 1, size(names)
       if (ends(k) <= from) error stop 'satellite_dynamics: each window ends after the one before it, the last &
            &at the duration'
       m = max(1, nint((ends(k) - from) / steps(k)))
       positions = [positions, (from + j * (ends(k) - from) / m, j = 1, m - 1), ends(k)]
       do j = 1, m
          f = family(trim(names(k)), orders(k))
          if (f % history_depth(1) > size(blocks)) f = dirk(4)
          blocks = [blocks, f]
          solves = solves + f % num_stages()
       end do
       from = ends(k)
    end do
    instants = points(positions)
    schemes  = chain(blocks, from=[(k, k = 1, size(positions))])

  end subroutine march_of_the_study

  ! The march of the table burn_windows: each window of its count of
  ! equal steps between its ends, a time or the burn's start t_s or
  ! stop t_s + dt, so that instant j of m in the window [a, b] is
  ! a + (b - a) j / m, affine in t_s and dt. Its rate in the design
  ! coordinates, the thrust, the start and the length over their
  ! scales, is that of a and b by the shares 1 - j/m and j/m, times the
  ! duration. The admissible designs are those of every window of
  ! positive length: t_a < t_s, dt > 0 and t_s + dt < t_b about the
  ! burn's windows; the program states them and stops at a design
  ! outside them (instants_at_design).
  subroutine march_following_the_burn(instants, schemes, solves)

    type(points), intent(out) :: instants
    type(chain) , intent(out) :: schemes
    integer     , intent(out) :: solves

    character(len=:), allocatable :: names(:), ends_at(:)
    real(dp)    , allocatable :: positions(:), ends(:), rate(:,:), burn(:,:), end_rate(:,:), offset(:), end_offset(:)
    integer     , allocatable :: orders(:), counts(:)
    type(family), allocatable :: blocks(:)
    type(family) :: f
    real(dp) :: from, from_rate(3), from_offset, share, before, after
    integer  :: k, j, m

    names   = setup % words('burn_windows', 'scheme')
    ends_at = setup % words('burn_windows', 'end_at')
    orders  = nint(setup % column('burn_windows', 'order'))
    counts  = nint(setup % column('burn_windows', 'count'))
    ends    = setup % column('burn_windows', 'end')
    burn    = setup % points('burn')
    ends(size(ends)) = duration
    if (trim(ends_at(size(ends))) /= 'time') error stop 'satellite_dynamics: the last window ends at the duration'
    ! each end at the design stated, affine in the design coordinates
    ! over their scales: its offset, the end at design zero, and its rate
    allocate(end_rate(3, size(ends)), source=0.0_dp)
    end_offset = ends
    do k = 1, size(ends)
       select case (trim(ends_at(k)))
       case ('start')
          ends(k) = burn(2, 1)
          end_rate(2, k) = duration
          end_offset(k) = 0.0_dp
       case ('stop')
          ends(k) = burn(2, 1) + burn(3, 1)
          end_rate(2:3, k) = duration
          end_offset(k) = 0.0_dp
       end select
    end do
    positions = [0.0_dp]
    offset    = [0.0_dp]
    allocate(rate(3, 1), source=0.0_dp)
    blocks    = [dirk(4)]
    from        = 0.0_dp
    from_rate   = 0.0_dp
    from_offset = 0.0_dp
    solves      = 0
    do k = 1, size(names)
       if (ends(k) <= from) error stop 'satellite_dynamics: at the burn stated a window of burn_windows has no &
            &positive length'
       m = counts(k)
       do j = 1, m
          share     = real(j, dp) / real(m, dp)
          positions = [positions, from + share * (ends(k) - from)]
          offset    = [offset, (1.0_dp - share) * from_offset + share * end_offset(k)]
          rate      = reshape([rate, (1.0_dp - share) * from_rate + share * end_rate(:, k)], [3, size(rate, 2) + 1])
          f = family(trim(names(k)), orders(k))
          if (f % history_depth(1) > size(blocks)) f = dirk(4)
          blocks = [blocks, f]
          solves = solves + f % num_stages()
       end do
       from        = ends(k)
       from_rate   = end_rate(:, k)
       from_offset = end_offset(k)
    end do
    positions(size(positions)) = duration
    offset(size(offset))       = duration
    rate(:, size(rate, 2)) = 0.0_dp
    ! the library places the instants at every design, the one stated
    ! included, by the offset and the rate alone
    instants = points(positions, design_rate=transpose(rate), design_offset=offset)
    schemes  = chain(blocks, from=[(k, k = 1, size(positions))])
    ! the admissible designs: the fixed ends before and after the burn
    before = 0.0_dp
    after  = duration
    do k = 1, size(ends)
       if (trim(ends_at(k)) /= 'time') cycle
       if (ends(k) < burn(2, 1)) before = max(before, ends(k))
       if (ends(k) > burn(2, 1) + burn(3, 1)) after = min(after, ends(k))
    end do
    print '(a, f10.3, a, f10.3, a)', 'march: the instants follow the burn; admissible designs: ', before, &
         & ' s < t_s, dt > 0 s, t_s + dt < ', after, ' s'
    window_before = before
    window_after  = after

  end subroutine march_following_the_burn



  ! THE STATEMENT of the flight on a manifold: the spacecraft's bus a
  ! body in the planet's gravity, its centre of mass in the placing of
  ! the reference configuration, and each reaction wheel a body on a
  ! revolute joint to it about its axis through its centre, every body's
  ! motion continued from the coordinates and velocities resumed; the
  ! torquers' pulses and the burn, each a field, a control stuck on at
  ! its amplitude; each wheel's motor's torque, on the wheel along its
  ! axis and on the bus against it, unless its motor has failed; the
  ! airspeed - the velocity relative to the air that turns
  ! with the Earth - and the rate of turning in the body's axes and the
  ! load in them, unknowns of time with laws of their own; and its
  ! Lagrangian, the bodies' with the virtual work of the load and of the
  ! motors, the laws of the load and the initial data, each paired with
  ! its multiplier. The load's unknowns and the load they equal are
  ! returned, to check their laws on the solution, and the motors'
  ! torques, for their power.
  !
  ! One body (tier I): no wheel is a body. Each wheel's angular momentum
  ! about its axis e, absolute, is h = h_0 + P(t) - P(t_a), P its motor's
  ! impulse, since nothing else turns a symmetric wheel about its axis;
  ! the bus, of the inertia less the wheels' axial moments, then bears
  ! the moment -tau e - omega x h e in its axes, the motor's reaction and
  ! the turning of h with it, which tier II's hinges bear as reactions.
  ! The momenta are returned, for the wheels' speeds and their energy.
  subroutine state(omega, domega, flight, b, wheels, airspeed, turning, motors, momenta, supply_power, L, &
       &           unknowns, stated, vehicle, name, start, start_rates, momenta_0, supplying, angles, trims, &
       &           burns, thrust_power, thrust_force, thrust_axis, torquer_power)
    type(continuous_manifold)  , intent(inout) :: omega
    type(continuous_manifold)  , intent(in)    :: domega
    type(mechanism)            , intent(out)   :: flight
    type(rigid_body)           , intent(out)   :: b, wheels(3)
    type(continuous_field)     , intent(out)   :: airspeed(3), turning(3), motors(3), momenta(3), supply_power
    type(continuous_lagrangian), intent(out)   :: L
    type(continuous_field)     , intent(out)   :: unknowns(6), stated(6)
    type(spacecraft)           , intent(in)    :: vehicle
    character(len=*)           , intent(in)    :: name
    real(dp)                   , intent(in)    :: start(7, 4), start_rates(7, 4), momenta_0(3)
    type(energy_supply)        , intent(inout) :: supplying
    type(continuous_field)     , intent(in), optional :: angles(3), trims(3), burns(3)
    type(continuous_field)     , intent(out), optional :: thrust_power, thrust_force, thrust_axis(3), torquer_power
    type(continuous_field) :: coordinates(7, 4), velocities(7, 4)
    type(continuous_field) :: t, controls(4), force(3), moment(3), axes(3,3), w(3), turned(3), laws(12)
    type(continuous_field) :: place(3), relative(3), sigma, zero(3), torque(3), against(3), storm, w_start(3), gyro(3)
    type(continuous_residual) :: load_laws, start_laws
    type(continuous_field)    :: lambda_load, lambda_start, spun(3)
    type(control_pulse) :: pulses(4), turns(3)
    type(body_load) :: q
    real(dp), allocatable :: rise(:,:)
    real(dp) :: whole(3,3)
    integer :: i, k, bodies

    t = omega % coordinate('t')
    bodies = 1
    if (vehicle % bodies == RIGID_PARTS) bodies = 1 + size(vehicle % wheels)
    pulses(CONTROL_TORQUE_X) = control_pulse(setup % points('torque_x'))
    pulses(CONTROL_TORQUE_Y) = control_pulse(setup % points('torque_y'))
    pulses(CONTROL_TORQUE_Z) = control_pulse(setup % points('torque_z'))
    pulses(CONTROL_THRUST)   = control_pulse(setup % points('burn'))
    ! the burn a study found, flown in place of the burn stated
    if (burn_designed) pulses(CONTROL_THRUST) = control_pulse(reshape(burn_found, [3, 1]))
    ! each torquer's pulse beside its trimmed torque; a control stuck on
    ! at the amplitude of its pulse alone
    do i = 1, 4
       controls(i) = pulses(i) % value(at=t)
       if (present(trims) .and. i <= 3) controls(i) = controls(i) + trims(i)
       if (vehicle % stuck(i)) controls(i) = 0.0_dp * t + pulses(i) % amplitude
    end do
    ! the burn of a study, its thrust, start and length fields of the
    ! design
    if (present(burns)) controls(CONTROL_THRUST) = designed_burn(t, burns)

    ! the bus at its centre of mass in the placing, and each wheel at its
    ! centre on a revolute joint to the bus about its axis, every body
    ! continued from the motion start
    ! one body: the planet's gravity reads the whole inertia, the wheels'
    ! axial moments with it, which the bus's own leaves to their momenta
    flight = mechanism(t, planet=planet, norm_law=setup % word('norm_law'))
    whole = vehicle % inertia()
    if (vehicle % bodies == ONE_BODY) then
       do k = 1, size(vehicle % wheels)
          do i = 1, 3
             whole(:, i) = whole(:, i) + vehicle % wheels(k) % axial * vehicle % wheels(k) % axis &
                  &                     * vehicle % wheels(k) % axis(i)
          end do
       end do
    end if
    call flight % body(omega, b, name, placing + vehicle % centre(), vehicle % mass(), vehicle % inertia(), &
         & velocity=start_rates(1:3, 1), spread=whole)
    do k = 1, bodies - 1
       associate (wheel => vehicle % wheels(k))
         call flight % body(omega, wheels(k), wheel % name, placing + wheel % place, wheel % mass, &
              & wheel % inertia(), velocity=start_rates(1:3, 1 + k), spread=wheel % spread())
         call flight % joint(omega, wheel % name // '_hinge', revolute(b, placing + wheel % place, wheel % axis, &
              & wheels(k)))
       end associate
    end do
    call flight % resume(b, start(:, 1), start_rates(:, 1), at=ta)
    do k = 1, bodies - 1
       call flight % resume(wheels(k), start(:, 1 + k), start_rates(:, 1 + k), at=ta)
    end do
    ! or, for the trim, every body from the start the angles state, the
    ! guess the start along the local vertical
    if (present(angles)) then
       call designed_start(angles, t, coordinates, velocities, w_start)
       call flight % resume(b, coordinates(:, 1), velocities(:, 1))
       do k = 1, bodies - 1
          call flight % resume(wheels(k), coordinates(:, 1 + k), velocities(:, 1 + k))
       end do
    end if

    ! the airspeed is C (v - w_E z x x), the rate of turning the body's
    ! angular velocity, and the load that of the spacecraft at them, in
    ! the air of the density ratio at the centre's height
    do i = 1, 3
       airspeed(i) = omega % unknown('airspeed_' // digit(i), [t])
       turning(i)  = omega % unknown('turning_' // digit(i), [t])
       force(i)    = omega % unknown('force_' // digit(i), [t])
       moment(i)   = omega % unknown('moment_' // digit(i), [t])
       axes(:, i)  = b % direction(unit(:, i))
       place(i)    = b % u(i) + b % centre(i)
    end do
    relative(1) = b % velocity(1) + earth_rate * place(2)
    relative(2) = b % velocity(2) - earth_rate * place(1)
    relative(3) = 1.0_dp * b % velocity(3)
    ! the storm's factor on the density: 1 + (F - 1) sin^2(pi (t - s) /
    ! (2 r)) over its rise from s to s + r, F after
    rise  = setup % points('storm')
    storm = 0.0_dp * t + 1.0_dp
    if (rise(1, 1) /= 1.0_dp .and. rise(3, 1) > 0.0_dp) then
       storm = storm + (rise(1, 1) - 1.0_dp) &
            & * (sin((pi / (2.0_dp * rise(3, 1))) * (t - rise(2, 1))) &
            &    * sin((pi / (2.0_dp * rise(3, 1))) * (t - rise(2, 1))) &
            &    * (heaviside(t - rise(2, 1)) - heaviside(t - (rise(2, 1) + rise(3, 1)))) &
            &    + heaviside(t - (rise(2, 1) + rise(3, 1))))
    end if
    sigma = storm * exp((-1.0_dp / (1000.0_dp * setup % number('scale_height'))) &
         &      * (sqrt(place(1) * place(1) + place(2) * place(2) + place(3) * place(3)) &
         &         - (planet % equatorial_radius + 1000.0_dp * setup % number('reference_height'))))
    w = b % angular_velocity()
    q = vehicle % load(vehicle % centre(), airspeed, turning, setup % number('air_density'), controls, density_ratio=sigma)
    do i = 1, 3
       laws(i)     = airspeed(i) - (axes(1, i) * relative(1) + axes(2, i) * relative(2) + axes(3, i) * relative(3))
       laws(3 + i) = turning(i) - w(i)
       laws(6 + i) = force(i) - q % force(i)
       laws(9 + i) = moment(i) - q % moment(i)
       unknowns(i)     = force(i)
       unknowns(3 + i) = moment(i)
       stated(i)       = q % force(i)
       stated(3 + i)   = q % moment(i)
    end do

    ! the load's force turned to the ground's axes by C^T
    do i = 1, 3
       turned(i) = axes(i, 1) * force(1) + axes(i, 2) * force(2) + axes(i, 3) * force(3)
    end do
    load_laws    = continuous_residual(omega, laws)
    start_laws   = continuous_residual(domega, flight % initial)
    lambda_load  = load_laws % multiplier('lambda_load')
    lambda_start = start_laws % multiplier('lambda_start')
    L = flight % lagrangian() + flight % virtual_work(omega, b, turned, moment) &
         & + lambda_load * load_laws + lambda_start * start_laws

    ! the thrust's part of the load's power, F_T . v + M_T . omega, its
    ! force along the engine's axis turned to the ground's axes by C^T
    if (present(thrust_power)) then
       torque = vehicle % thrust_moment(vehicle % centre(), controls(CONTROL_THRUST))
       thrust_power = 0.0_dp * t
       if (.not. vehicle % failed(CONTROL_THRUST)) then
          do i = 1, 3
             thrust_power = thrust_power + (axes(i, 1) * vehicle % engine_axis(1) + axes(i, 2) &
                  &         * vehicle % engine_axis(2) + axes(i, 3) * vehicle % engine_axis(3)) &
                  &         * controls(CONTROL_THRUST) * b % velocity(i) + torque(i) * w(i)
          end do
       end if
    end if
    ! the thrust f, zero once the thruster has failed, and the engine's
    ! axis e in the ground's axes, C^T of its axis in the body's
    if (present(thrust_force)) then
       thrust_force = controls(CONTROL_THRUST)
       if (vehicle % failed(CONTROL_THRUST)) thrust_force = 0.0_dp * t
    end if
    ! the torquers' power M_C . omega, each torquer's moment along its
    ! body axis, zero once it has failed
    if (present(torquer_power)) then
       torquer_power = 0.0_dp * t
       do i = 1, 3
          if (.not. vehicle % failed(i)) torquer_power = torquer_power + controls(i) * w(i)
       end do
    end if
    if (present(thrust_axis)) then
       do i = 1, 3
          thrust_axis(i) = axes(i, 1) * vehicle % engine_axis(1) + axes(i, 2) * vehicle % engine_axis(2) &
               &         + axes(i, 3) * vehicle % engine_axis(3)
       end do
    end if

    ! each motor's torque, on its wheel along the axis and on the bus
    ! against it, zero once the motor has failed
    turns(1) = control_pulse(setup % points('wheel_x'))
    turns(2) = control_pulse(setup % points('wheel_y'))
    turns(3) = control_pulse(setup % points('wheel_z'))
    zero = 0.0_dp * t
    motors = zero
    momenta = zero
    do k = 1, size(vehicle % wheels)
       associate (wheel => vehicle % wheels(k))
         if (.not. wheel % failed) motors(k) = turns(k) % value(at=t)
         if (vehicle % bodies == RIGID_PARTS) then
            do i = 1, 3
               torque(i)  = wheel % axis(i) * motors(k)
               against(i) = (-wheel % axis(i)) * motors(k)
            end do
            L = L + flight % virtual_work(omega, wheels(k), zero, torque) &
                 & + flight % virtual_work(omega, b, zero, against)
            cycle
         end if
         ! one body: h = h_0 + P(t) - P(t_a), h_0 the momentum at the
         ! phase's start, or for the trim the start's, I_a (s + e . omega)
         momenta(k) = 0.0_dp * t + momenta_0(k)
         if (present(angles)) momenta(k) = wheel % axial * (speeds(k) + wheel % axis(1) * w_start(1) &
              &                            + wheel % axis(2) * w_start(2) + wheel % axis(3) * w_start(3))
         if (.not. wheel % failed) momenta(k) = momenta(k) + turns(k) % impulse(at=t) &
              &                                   - turns(k) % impulse_until(ta)
         do i = 1, 3
            torque(i) = momenta(k) * wheel % axis(i)
         end do
         gyro = cross_fields(w, torque)
         do i = 1, 3
            gyro(i) = (-wheel % axis(i)) * motors(k) - gyro(i)
         end do
         L = L + flight % virtual_work(omega, b, zero, gyro)
       end associate
    end do

    ! THE SUPPLY's power, of everything outside the unknowns' energy -
    ! the load and the motors, by virtual work - and of the wheels' spin
    ! that the bodies' energy leaves out: at B the scaled part,
    ! (k - 1) tau a, a the equivalent's spin; at A, tau h / I_a. Its
    ! integral W is an unknown of the march (energy_supply)
    supply_power = 1.0_dp * flight % power
    do k = 1, size(vehicle % wheels)
       associate (wheel => vehicle % wheels(k))
         if (vehicle % bodies == RIGID_PARTS) then
            spun = wheels(k) % angular_velocity()
            supply_power = supply_power + (wheel % scale - 1.0_dp) * motors(k) &
                 &          * (wheel % axis(1) * spun(1) + wheel % axis(2) * spun(2) + wheel % axis(3) * spun(3))
         else
            supply_power = supply_power + (1.0_dp / wheel % axial) * motors(k) * momenta(k)
         end if
       end associate
    end do
    L = L + supplying % lagrangian(omega, domega, supply_power)
  end subroutine state

  !===================================================================!
  !===================================================================!
  ! THE LUMPED SPACECRAFT, the predictor of each block among rigid
  ! parts: the spacecraft one rigid body (tier I) on a manifold of its
  ! own over the phase, its load and its wheels' angular momenta the
  ! same as at one body, begun at the phase's start from the motion of
  ! its parts - the centre of mass of the bus and the wheels, the bus's
  ! attitude and rates, each wheel's angular momentum about its axis
  ! k I_a (e . omega_w) of its equivalent wheel - and beside it each
  ! wheel's attitude relative to the bus q_r, which turns about the
  ! wheel's axis e at its spin relative to the bus, s = h / (k I_a) -
  ! e . omega:
  !
  !      q_r' = q_r (0, s e) / 2.
  !
  ! The bus and each wheel are prolonged from it (onto), at its centre's
  ! displacement and turned with it,
  !
  !      u_part = u + C(q) r - r,   r the part's centre less the whole's,
  !
  ! the bus at its attitude q, each wheel at q q_r, their velocities and
  ! accelerations those of their points of the body and the rates of
  ! their attitudes. Its own fields are restricted from the parts'
  ! history (by): its displacement, velocity and acceleration the
  ! mass-weighted mean of the parts', its attitude, its rates and its
  ! norm the bus's, and each wheel's relative attitude conj(q_bus)
  ! q_wheel. The fields it shares with the parts' statement, the load's
  ! and the supply's, begin from the history of the same name and are
  ! prolonged by name. Returns the parts' residual composing it as its
  ! coarser tier, with those restrictions and prolongations, so that
  ! the tier and its transfers are one object.
  !===================================================================!

  function composing_lumped_spacecraft(of) result(composed)
    type(continuous_residual), intent(in) :: of
    type(continuous_residual)             :: composed
    type(continuous_residual)       :: predictor
    type(restriction) , allocatable :: by(:)
    type(prolongation), allocatable :: onto(:)
    type(spacecraft)            :: lumped_craft
    type(continuous_manifold)   :: lumped, dlumped
    type(energy_supply)         :: its_supply
    type(mechanism)             :: whole
    type(rigid_body)            :: c, none(3)
    type(continuous_lagrangian) :: L_one
    type(continuous_field) :: tl, its_airspeed(3), its_turning(3), its_motors(3), h(3), its_power, its_unknowns(6)
    type(continuous_field) :: its_stated(6), its_torques(3), w(3), alpha(3), q(4), dq(4), ddq(4)
    type(continuous_field) :: qr(4), dqr(4), ddqr(4), qw(4), dqw(4), ddqw(4), cross_term(4), pqd(4), pqdd(4)
    type(continuous_field) :: turning_rate(4), spin, spun
    type(continuous_field), allocatable :: laws(:), data(:)
    real(dp) :: begun(7, 4), begun_rates(7, 4), h_0(3), mass, wq(3), e3(3), relative(4)
    character(len=4), parameter :: parameter_names(4) = [character(len=4) :: 'eta', 'eps1', 'eps2', 'eps3']
    type(continuous_manifold)           :: material
    type(rigid_body)                    :: on_material
    type(placement)                     :: whole_tier
    type(placement)       , allocatable :: placed_parts(:)
    type(continuous_field), allocatable :: places(:), velocities(:), accelerations(:), xi(:)
    type(continuous_field)              :: displaced(3), centred(3), still, frame(3, 3)
    real(dp)                            :: r0(3)
    integer :: i, k

    ! the spacecraft at one body, and its start from the parts'
    lumped_craft = craft
    lumped_craft % bodies = ONE_BODY
    lumped_craft % wheels % scale = 1.0_dp
    mass = craft % mass() + sum(craft % wheels % mass)
    begun = 0.0_dp
    begun_rates = 0.0_dp
    begun(1:3, 1)       = craft % mass() * resumed(1:3, 1)
    begun_rates(1:3, 1) = craft % mass() * resumed_rates(1:3, 1)
    do k = 1, size(craft % wheels)
       associate (wheel => craft % wheels(k), qk => resumed(4:7, 1 + k), dqk => resumed_rates(4:7, 1 + k))
         begun(1:3, 1)       = begun(1:3, 1) + wheel % mass * resumed(1:3, 1 + k)
         begun_rates(1:3, 1) = begun_rates(1:3, 1) + wheel % mass * resumed_rates(1:3, 1 + k)
         wq = 2.0_dp * (qk(1) * dqk(2:4) - dqk(1) * qk(2:4) - cross(qk(2:4), dqk(2:4)))
         h_0(k) = wheel % scale * wheel % axial * dot_product(wheel % axis, wq)
       end associate
    end do
    begun(1:3, 1)       = begun(1:3, 1) / mass
    begun_rates(1:3, 1) = begun_rates(1:3, 1) / mass
    begun(4:7, 1)       = resumed(4:7, 1)
    begun_rates(4:7, 1) = resumed_rates(4:7, 1)
    its_supply = supply
    lumped  = continuous_manifold(time=interval(ta, tb))
    dlumped = lumped % boundary(lumped % coordinate('t'), ta)
    tl      = lumped % coordinate('t')
    its_torques = [(0.0_dp * tl + trim_torques(k), k = 1, 3)]
    call state(lumped, dlumped, whole, c, none, its_airspeed, its_turning, its_motors, h, its_power, L_one, &
         &     its_unknowns, its_stated, vehicle=lumped_craft, name='lumped_spacecraft', start=begun, &
         &     start_rates=begun_rates, momenta_0=h_0, supplying=its_supply, trims=its_torques)

    ! the bus and the wheels placed on it
    w     = c % angular_velocity()
    alpha = c % angular_acceleration()
    q     = [1.0_dp * c % eta, c % eps]
    dq    = c % velocity(4:7)
    ddq   = c % acceleration(4:7)
    allocate(laws(0), data(0), onto(0))
    call place(onto, b, craft % centre() - lumped_craft % centre(), q, dq, ddq, c)
    do k = 1, size(craft % wheels)
       associate (wheel => craft % wheels(k))
         e3 = wheel % axis
         do i = 1, 4
            qr(i) = lumped % unknown(trim(wheel % name) // '_relative_' // trim(parameter_names(i)), [tl])
         end do
         ! its spin relative to the bus and that spin's rate, the motor's
         ! torque the rate of h
         spin = (1.0_dp / (wheel % scale * wheel % axial)) * h(k) - (e3(1) * w(1) + e3(2) * w(2) + e3(3) * w(3))
         spun = (1.0_dp / (wheel % scale * wheel % axial)) * its_motors(k) &
              & - (e3(1) * alpha(1) + e3(2) * alpha(2) + e3(3) * alpha(3))
         turning_rate = [0.0_dp * tl, e3(1) * spin, e3(2) * spin, e3(3) * spin]
         dqr  = product_of_fields(qr, turning_rate)
         ddqr = product_of_fields(dqr, turning_rate)
         qw   = product_of_fields(qr, [0.0_dp * tl, e3(1) * spun, e3(2) * spun, e3(3) * spun])
         do i = 1, 4
            dqr(i)  = 0.5_dp * dqr(i)
            ddqr(i) = 0.5_dp * (0.5_dp * ddqr(i) + qw(i))
         end do
         do i = 1, 4
            laws = [laws, qr(i) % derivative([tl]) - dqr(i)]
         end do
         ! at the phase's start, conj(q_bus) q_wheel resumed
         associate (qb => resumed(4:7, 1), qk => resumed(4:7, 1 + k))
           relative(1)   = qb(1) * qk(1) + dot_product(qb(2:4), qk(2:4))
           relative(2:4) = qb(1) * qk(2:4) - qk(1) * qb(2:4) - cross(qb(2:4), qk(2:4))
         end associate
         data = [data, (qr(i) - relative(i), i = 1, 4)]
         ! the wheel at q q_r, its rates those of the product
         qw    = product_of_fields(q, qr)
         dqw   = product_of_fields(dq, qr)
         ddqw  = product_of_fields(ddq, qr)
         cross_term = product_of_fields(dq, dqr)
         pqd   = product_of_fields(q, dqr)
         pqdd  = product_of_fields(q, ddqr)
         do i = 1, 4
            dqw(i)  = dqw(i) + pqd(i)
            ddqw(i) = ddqw(i) + 2.0_dp * cross_term(i) + pqdd(i)
         end do
         call place(onto, wheel_bodies(k), wheel % place - lumped_craft % centre(), qw, dqw, ddqw, c)
         ! its relative attitude restricted from the parts': conj(q_bus) q_wheel
         associate (wb => wheel_bodies(k))
           by = [by_or_none(by), &
                & restriction(of=qr(1), from=b % eta * wb % eta + b % eps(1) * wb % eps(1) + b % eps(2) * wb % eps(2) &
                &                            + b % eps(3) * wb % eps(3)), &
                & restriction(of=qr(2), from=b % eta * wb % eps(1) - wb % eta * b % eps(1) &
                &                            - (b % eps(2) * wb % eps(3) - b % eps(3) * wb % eps(2))), &
                & restriction(of=qr(3), from=b % eta * wb % eps(2) - wb % eta * b % eps(2) &
                &                            - (b % eps(3) * wb % eps(1) - b % eps(1) * wb % eps(3))), &
                & restriction(of=qr(4), from=b % eta * wb % eps(3) - wb % eta * b % eps(3) &
                &                            - (b % eps(1) * wb % eps(2) - b % eps(2) * wb % eps(1)))]
         end associate
       end associate
    end do
    predictor = continuous_residual(L_one) + continuous_residual(lumped, laws) + continuous_residual(dlumped, data)

    ! the lumped spacecraft's translation restricted from the parts': the
    ! projection onto its tier, r0 + u + (X - r0) about the whole's
    ! centre r0, of the parts' places, velocities and accelerations, each
    ! part placed over its own measure, rated by its velocities and
    ! accelerations; the projection of a place is r0 + u
    material = continuous_manifold(time=interval(ta, tb), space=region('spacecraft'))
    allocate(placed_parts(1 + size(wheel_bodies)))
    on_material     = b % pulled_back(onto=material)
    placed_parts(1) = on_material % placed(on=material)
    do k = 1, size(wheel_bodies)
       on_material         = wheel_bodies(k) % pulled_back(onto=material)
       placed_parts(1 + k) = on_material % placed(on=material)
    end do
    allocate(places(size(placed_parts)), velocities(size(placed_parts)), accelerations(size(placed_parts)))
    do k = 1, size(placed_parts)
       places(k)        = placed_parts(k) % continuous_field
       velocities(k)    = placed_parts(k) % velocity()
       accelerations(k) = placed_parts(k) % acceleration()
    end do
    r0    = lumped_craft % centre()
    still = continuous_field(material, [0.0_dp])
    frame = still
    do i = 1, 3
       frame(i, i)  = continuous_field(material, [1.0_dp])
       displaced(i) = material % pullback(c % u(i))
       centred(i)   = displaced(i) + r0(i)
    end do
    whole_tier = placement(material, placed_parts(1) % region, centred, axes=frame, at=r0, in=displaced)
    xi = whole_tier % projection(of=places, over=placed_parts)
    by = [by_or_none(by), (restriction(of=c % u(i), from=omega % descent(of=xi(i) - r0(i), from=material)), i = 1, 3), &
         & restriction(of=c % eta, from=1.0_dp * b % eta), (restriction(of=c % eps(i), from=1.0_dp * b % eps(i)), i = 1, 3)]
    xi = whole_tier % projection(of=velocities, over=placed_parts)
    by = [by, (restriction(of=c % velocity(i), from=omega % descent(of=xi(i), from=material)), i = 1, 3), &
         & (restriction(of=c % velocity(i), from=1.0_dp * b % velocity(i)), i = 4, 7)]
    xi = whole_tier % projection(of=accelerations, over=placed_parts)
    by = [by, (restriction(of=c % acceleration(i), from=omega % descent(of=xi(i), from=material)), i = 1, 3), &
         & (restriction(of=c % acceleration(i), from=1.0_dp * b % acceleration(i)), i = 4, 7), &
         & restriction(of=c % norm, from=1.0_dp * b % norm)]
    ! the norm's mu and nu, where the norm law declares them
    if (allocated(b % norm_mu % component)) by = [by, restriction(of=c % norm_mu, from=1.0_dp * b % norm_mu), &
         &                                         restriction(of=c % norm_nu, from=1.0_dp * b % norm_nu)]
    composed = continuous_residual(of=of, coarser=predictor, restrictions=by, prolongations=onto)

  end function composing_lumped_spacecraft

  ! a part, prolonged from the lumped body c: its centre at r from the
  ! whole's in the body's axes, at the attitude q, its rate dq and its
  ! acceleration ddq; its velocity and its acceleration those of that
  ! point of the body,
  !
  !      v = v_c + C (omega x r),   a = a_c + C (alpha x r + omega x (omega x r))
  !
  subroutine place(onto, part, r, q, dq, ddq, c)
    type(prolongation), allocatable, intent(inout) :: onto(:)
    type(rigid_body)      , intent(in) :: part, c
    real(dp)              , intent(in) :: r(3)
    type(continuous_field), intent(in) :: q(4), dq(4), ddq(4)
    type(continuous_field) :: axes(3,3), w(3), alpha(3), wr(3), ar(3), wr_dot
    integer :: i
    do i = 1, 3
       axes(:, i) = c % direction(unit(:, i))
    end do
    w     = c % angular_velocity()
    alpha = c % angular_acceleration()
    ! omega x r, and alpha x r + omega (omega . r) - r (omega . omega)
    wr = [w(2) * r(3) - w(3) * r(2), w(3) * r(1) - w(1) * r(3), w(1) * r(2) - w(2) * r(1)]
    wr_dot = r(1) * w(1) + r(2) * w(2) + r(3) * w(3)
    do i = 1, 3
       ar(i) = wr_dot * w(i) - r(i) * (w(1) * w(1) + w(2) * w(2) + w(3) * w(3))
    end do
    ar(1) = ar(1) + (alpha(2) * r(3) - alpha(3) * r(2))
    ar(2) = ar(2) + (alpha(3) * r(1) - alpha(1) * r(3))
    ar(3) = ar(3) + (alpha(1) * r(2) - alpha(2) * r(1))
    do i = 1, 3
       onto = [onto, prolongation(of=part % u(i), from=c % u(i) + r(1) * axes(i, 1) + r(2) * axes(i, 2) &
            &                                          + r(3) * axes(i, 3) - r(i)), &
            &  prolongation(of=part % velocity(i), from=c % velocity(i) + axes(i, 1) * wr(1) + axes(i, 2) * wr(2) &
            &                                           + axes(i, 3) * wr(3)), &
            &  prolongation(of=part % acceleration(i), from=c % acceleration(i) + axes(i, 1) * ar(1) &
            &                                               + axes(i, 2) * ar(2) + axes(i, 3) * ar(3))]
    end do
    onto = [onto, prolongation(of=part % eta, from=q(1)), &
         &  (prolongation(of=part % eps(i), from=q(1 + i)), i = 1, 3), &
         &  (prolongation(of=part % velocity(3 + i), from=dq(i)), i = 1, 4), &
         &  (prolongation(of=part % acceleration(3 + i), from=ddq(i)), i = 1, 4)]
  end subroutine place

  ! the restrictions so far, none at first
  function by_or_none(by) result(so_far)
    type(restriction), allocatable, intent(in) :: by(:)
    type(restriction), allocatable :: so_far(:)
    if (allocated(by)) then
       so_far = by
    else
       allocate(so_far(0))
    end if
  end function by_or_none

  ! the product of two quaternions of fields, (a0, a)(b0, b) =
  ! (a0 b0 - a . b, a0 b + b0 a + a x b)
  function product_of_fields(a, b) result(c)
    type(continuous_field), intent(in) :: a(4), b(4)
    type(continuous_field) :: c(4), ab(3)
    ab = cross_fields(a(2:4), b(2:4))
    c(1) = a(1) * b(1) - (a(2) * b(2) + a(3) * b(3) + a(4) * b(4))
    c(2) = a(1) * b(2) + b(1) * a(2) + ab(1)
    c(3) = a(1) * b(3) + b(1) * a(3) + ab(2)
    c(4) = a(1) * b(4) + b(1) * a(4) + ab(3)
  end function product_of_fields

  ! THE START at the attitude turned from the local vertical by the
  ! angles, the yaw, the pitch and the roll, in turn about z, y and x:
  ! the bus at the start's place and velocity, its axes those of the
  ! local vertical turned, A = V Z(yaw) Y(pitch) X(roll), turning with
  ! the local vertical at its rate about -y, A^T V (0, -rate, 0) in its
  ! axes, or not, and at the rates stated besides; each wheel turned and
  ! moving with the bus, spinning about its axis e at the speed of its
  ! equivalent, h / (k I_a) - e . omega, h its angular momentum about
  ! its axis at the speed stated
  subroutine start_at(angles)
    real(dp), intent(in) :: angles(3)
    real(dp) :: turn(3,3), axes(3,3), w(3), spun(3), arm(3)
    real(dp), allocatable :: rows(:,:)
    integer :: k
    turn = matmul(matmul(about(3, angles(1)), about(2, angles(2))), about(1, angles(3)))
    axes = matmul(vertical, turn)
    rows = setup % points('rates')
    w = rows(:, 1)
    if (setup % word('pointing') == 'nadir') w = matmul(transpose(turn), [0.0_dp, -orbit_rate, 0.0_dp]) + w
    resumed(1:3, 1) = 0.0_dp
    resumed(4:7, 1) = parameters_of(axes)
    resumed_rates(1:3, 1) = orbit_velocity
    resumed_rates(4:7, 1) = parameter_rates(resumed(4:7, 1), w)
    axes = rotation_of(resumed(4:7, 1))
    do k = 1, size(craft % wheels)
       associate (wheel => craft % wheels(k))
         arm  = wheel % place - craft % centre()
         spun = w + (dot_product(wheel % axis, w) + speeds(k)) / wheel % scale * wheel % axis &
              &   - dot_product(wheel % axis, w) * wheel % axis
         resumed(1:3, 1 + k) = resumed(1:3, 1) + matmul(axes, arm) - arm
         resumed(4:7, 1 + k) = resumed(4:7, 1)
         resumed_rates(1:3, 1 + k) = resumed_rates(1:3, 1) + matmul(axes, cross(w, arm))
         resumed_rates(4:7, 1 + k) = parameter_rates(resumed(4:7, 1), spun)
       end associate
    end do
  end subroutine start_at

  ! the turn by an angle about the body's axis numbered, its columns the
  ! axes turned
  function about(axis, angle) result(r)
    integer , intent(in) :: axis
    real(dp), intent(in) :: angle
    real(dp) :: r(3,3)
    integer  :: i, j
    i = mod(axis, 3) + 1
    j = mod(axis + 1, 3) + 1
    r = unit
    r(i, i) = cos(angle)
    r(j, i) = sin(angle)
    r(i, j) = -sin(angle)
    r(j, j) = cos(angle)
  end function about

  ! the start of start_at as fields of the angles of a design, the
  ! rates stated left out: the turn's Euler parameters the product
  ! q_Z(yaw) q_Y(pitch) q_X(roll), each (cos(a/2), sin(a/2) e), the
  ! bus's those of the local vertical times the turn's, its angular
  ! velocity the local vertical's turned back, and each wheel's motion
  ! with it; the coordinates and their velocities of every body
  subroutine designed_start(angles, t, coordinates, velocities, rates)
    type(continuous_field), intent(in)  :: angles(3), t
    type(continuous_field), intent(out) :: coordinates(7, 4), velocities(7, 4)
    type(continuous_field), intent(out), optional :: rates(3)
    type(continuous_field) :: turn(4), q(4), w(3), spun(3), along, zero
    real(dp) :: arm(3), axis(3)
    integer  :: i, k
    zero = 0.0_dp * t
    turn = composed(composed(half_turn(angles(1), 3), half_turn(angles(2), 2)), half_turn(angles(3), 1))
    q    = composed([(zero + resumed_vertical(i), i = 1, 4)], turn)
    w    = turned([turn(1), (-1.0_dp) * turn(2), (-1.0_dp) * turn(3), (-1.0_dp) * turn(4)], &
         &        [zero, zero - orbit_rate, zero])
    do i = 1, 3
       coordinates(i, 1) = zero
       velocities(i, 1)  = zero + orbit_velocity(i)
    end do
    coordinates(4:7, 1) = q
    velocities(4:7, 1)  = rates_of_parameters(q, w)
    if (present(rates)) rates = w
    do k = 1, size(craft % wheels)
       associate (wheel => craft % wheels(k))
         arm  = wheel % place - craft % centre()
         axis = wheel % axis
         along = axis(1) * w(1) + axis(2) * w(2) + axis(3) * w(3)
         do i = 1, 3
            spun(i) = w(i) + axis(i) * ((1.0_dp / wheel % scale - 1.0_dp) * along + speeds(k) / wheel % scale)
         end do
         coordinates(1:3, 1 + k) = turned(q, [(zero + arm(i), i = 1, 3)])
         velocities(1:3, 1 + k)  = turned(q, cross_fields(w, [(zero + arm(i), i = 1, 3)]))
         do i = 1, 3
            coordinates(i, 1 + k) = coordinates(i, 1 + k) - arm(i)
            velocities(i, 1 + k)  = velocities(i, 1 + k) + orbit_velocity(i)
         end do
         coordinates(4:7, 1 + k) = q
         velocities(4:7, 1 + k)  = rates_of_parameters(q, spun)
       end associate
    end do
  end subroutine designed_start

  ! the Euler parameters of the local vertical
  function resumed_vertical(i) result(value)
    integer, intent(in) :: i
    real(dp) :: value, q(4)
    q = parameters_of(vertical)
    value = q(i)
  end function resumed_vertical

  ! the Euler parameters of the turn by an angle, a field, about the
  ! body's axis numbered
  function half_turn(angle, axis) result(q)
    type(continuous_field), intent(in) :: angle
    integer               , intent(in) :: axis
    type(continuous_field) :: q(4)
    integer :: i
    q(1) = cos(0.5_dp * angle)
    do i = 1, 3
       q(1 + i) = 0.0_dp * angle
    end do
    q(1 + axis) = sin(0.5_dp * angle)
  end function half_turn

  ! the product of two Euler parameters, whose rotation is the product
  ! of theirs: (a_0 b_0 - a . b, a_0 b + b_0 a + a x b)
  function composed(a, b) result(c)
    type(continuous_field), intent(in) :: a(4), b(4)
    type(continuous_field) :: c(4), across(3)
    integer :: i
    across = cross_fields(a(2:4), b(2:4))
    c(1) = a(1) * b(1) - a(2) * b(2) - a(3) * b(3) - a(4) * b(4)
    do i = 1, 3
       c(1 + i) = a(1) * b(1 + i) + b(1) * a(1 + i) + across(i)
    end do
  end function composed

  ! a vector turned by Euler parameters q: v + 2 eta eps x v + 2 eps x (eps x v)
  function turned(q, v) result(r)
    type(continuous_field), intent(in) :: q(4), v(3)
    type(continuous_field) :: r(3), once(3), twice(3)
    integer :: i
    once  = cross_fields(q(2:4), v)
    twice = cross_fields(q(2:4), once)
    do i = 1, 3
       r(i) = v(i) + 2.0_dp * (q(1) * once(i) + twice(i))
    end do
  end function turned

  ! the rates of Euler parameters q at the angular velocity w in the
  ! body's axes: eta' = -eps . w / 2, eps' = (eta w + eps x w) / 2
  function rates_of_parameters(q, w) result(r)
    type(continuous_field), intent(in) :: q(4), w(3)
    type(continuous_field) :: r(4), across(3)
    integer :: i
    across = cross_fields(q(2:4), w)
    r(1) = (-0.5_dp) * (q(2) * w(1) + q(3) * w(2) + q(4) * w(3))
    do i = 1, 3
       r(1 + i) = 0.5_dp * (q(1) * w(i) + across(i))
    end do
  end function rates_of_parameters

  ! a x b, of fields
  function cross_fields(a, b) result(c)
    type(continuous_field), intent(in) :: a(3), b(3)
    type(continuous_field) :: c(3)
    c(1) = a(2) * b(3) - a(3) * b(2)
    c(2) = a(3) * b(1) - a(1) * b(3)
    c(3) = a(1) * b(2) - a(2) * b(1)
  end function cross_fields

  ! a control stuck on at the amplitude of its pulse changes nothing
  ! where that amplitude is zero: the program stops, naming it, so that
  ! no incident is announced that changes nothing
  subroutine refuse_stuck_at_rest(part)
    character(len=*), intent(in) :: part
    character(len=*), parameter :: entries(4) = [character(len=8) :: 'torque_x', 'torque_y', 'torque_z', 'burn']
    real(dp), allocatable :: row(:,:)
    integer :: i
    do i = 1, 4
       if (part /= 'stuck_' // trim(merge('thruster', entries(i), i == CONTROL_THRUST))) cycle
       row = setup % points(trim(entries(i)))
       if (row(1, 1) /= 0.0_dp) return
       print '(a)', 'incident: ' // part // ' sticks on at the amplitude of ' // trim(entries(i)) // ', which is zero'
       error stop 'satellite_dynamics: a control stuck on at a zero amplitude changes nothing: state its pulse'
    end do
  end subroutine refuse_stuck_at_rest

  ! THE BURN DESIGNED: the thrust A sin^2(pi phi) at the burn's phase
  ! clamped to its arc, phi = (max(0, t - s) - max(0, t - s - l)) / l,
  ! of its thrust A, start s and length l, fields of the design. It
  ! equals the burn's pulse of the same numbers, whose step H(t - s)
  ! the library cannot differentiate along s, the derivative of a step
  ! along a coordinate its argument reads being a measure. The thrust
  ! and its rate vanish at either end of the arc, so that moving an end
  ! adds no term of the boundary, and the derivative along s and l is
  ! that of the arc between them, where the clamp is the identity: the
  ! clamp's derivative, a step, multiplies sin(pi phi) cos(pi phi),
  ! which is zero beyond the arc
  function designed_burn(t, burns) result(f)
    type(continuous_field), intent(in) :: t, burns(3)
    type(continuous_field) :: f, phase
    phase = (max(0.0_dp, t - burns(2)) - max(0.0_dp, t - burns(2) - burns(3))) / burns(3)
    f     = burns(1) * sin(pi * phase) * sin(pi * phase)
  end function designed_burn

  ! the burn's study, a record: the sensitivity's work and its
  ! derivatives, or the burn found, its impulse, the work, the
  ! multipliers and how the design iteration ended
  subroutine put_burn_study()
    call link % begin(trim(setup % word('study')))
    call link % put('coordinates', [character(len=11) :: 'thrust', 'start', 'length'])
    call link % put('thrust_limit', thrust_limit)
    call link % put('work', work_found)
    call link % put('impulse', impulse_found)
    if (setup % word('study') == 'sensitivity') then
       call link % put('burn', [thrust_limit * burn_begun(1), duration * burn_begun(2), duration * burn_begun(3)])
       call link % put('work_expansion', work_expanded(2:4))
       call link % put('work_reverse', work_reversed)
    else
       call link % put('burn', burn_found)
       call link % put('middle', burn_found(2) + 0.5_dp * burn_found(3))
       call link % put('burn_lengths', burn_lengths)
       call link % put('energy_gain', setup % number('energy_gain'))
       call link % put('impulse_scale', impulse_scale)
       call link % put('energy_scale', energy_scale)
       call link % put('mu_energy', energy_multiplier)
       call link % put('mu_bounds', bound_multipliers)
       call link % put('ended', trim(merge('tolerance    ', 'most_iterates', design_converged)))
    end if
    call link % send()
  end subroutine put_burn_study

  ! the estimate of a phase from its first instant ta: the mechanism's
  ! guess, its bodies' motion resumed and continued, then the airspeed and
  ! the rate of turning of the start and the load zero, in the order
  ! declared
  function motion_estimate(omega, t) result(guess)
    type(continuous_manifold), intent(in) :: omega
    type(continuous_field)   , intent(in) :: t
    type(discrete_field) :: guess
    type(continuous_field) :: fields(13), motion
    real(dp) :: rotation(3,3), place(3), relative(3), speed(3), turn(3)
    integer :: i
    rotation = rotation_of(resumed(4:7, 1))
    place    = placing + craft % centre() + resumed(1:3, 1)
    relative = resumed_rates(1:3, 1) - earth_rate * [-place(2), place(1), 0.0_dp]
    speed    = matmul(transpose(rotation), relative)
    turn     = 2.0_dp * (resumed(4, 1) * resumed_rates(5:7, 1) - resumed_rates(4, 1) * resumed(5:7, 1) &
         &                - cross(resumed(5:7, 1), resumed_rates(5:7, 1)))
    do i = 1, 3
       fields(4 * (i - 1) + 1) = 0.0_dp * t + speed(i)
       fields(4 * (i - 1) + 2) = 0.0_dp * t + turn(i)
       fields(4 * (i - 1) + 3) = 0.0_dp * t
       fields(4 * (i - 1) + 4) = 0.0_dp * t
    end do
    fields(13) = 0.0_dp * t + supply % before
    motion = continuous_field(omega, [flight % guess, fields])
    guess  = motion % discretize(omega_h)
  end function motion_estimate

  ! the spacecraft's mass properties and its panels, in the record begun
  subroutine put_spacecraft()
    integer :: k
    call link % put('mass', craft % mass())
    call link % put('centre', craft % centre())
    call link % put('inertia', reshape(craft % inertia(), [9]))
    do k = 1, size(craft % panels)
       names(k) = craft % panels(k) % name
    end do
    call link % put('panels', names(1:size(craft % panels)))
    call link % put('areas', [(craft % panels(k) % area(), k = 1, size(craft % panels))])
    call link % put('spans', [(craft % panels(k) % span(), k = 1, size(craft % panels))])
  end subroutine put_spacecraft

  ! a solar panel of a name, formed through its control points, of the
  ! areal density and the drag coefficient stated
  function panel_of(name, rows) result(f)
    character(len=*), intent(in) :: name
    real(dp)        , intent(in) :: rows(:,:)
    type(solar_panel) :: f
    f % name = name
    call f % form_sheet(through=rows)
    f % areal_density    = setup % number('panel_density')
    f % drag_coefficient = setup % number('drag_coefficient')
  end function panel_of

  ! the Euler parameters (eta, eps) of the rotation whose columns are the
  ! body's axes in the ground's, by the largest of the four squares
  ! (Shepperd), eta not negative
  function parameters_of(a) result(q)
    real(dp), intent(in) :: a(3,3)
    real(dp) :: q(4), s(4)
    integer :: k
    s = [1.0_dp + a(1,1) + a(2,2) + a(3,3), 1.0_dp + a(1,1) - a(2,2) - a(3,3), &
         & 1.0_dp - a(1,1) + a(2,2) - a(3,3), 1.0_dp - a(1,1) - a(2,2) + a(3,3)]
    k = maxloc(s, dim=1)
    q(k) = 0.5_dp * sqrt(s(k))
    select case (k)
    case (1)
       q(2:4) = [a(3,2) - a(2,3), a(1,3) - a(3,1), a(2,1) - a(1,2)] / (4.0_dp * q(1))
    case (2)
       q([1, 3, 4]) = [a(3,2) - a(2,3), a(1,2) + a(2,1), a(1,3) + a(3,1)] / (4.0_dp * q(2))
    case (3)
       q([1, 2, 4]) = [a(1,3) - a(3,1), a(1,2) + a(2,1), a(2,3) + a(3,2)] / (4.0_dp * q(3))
    case (4)
       q([1, 2, 3]) = [a(2,1) - a(1,2), a(1,3) + a(3,1), a(2,3) + a(3,2)] / (4.0_dp * q(4))
    end select
    if (q(1) < 0.0_dp) q = -q
  end function parameters_of

  ! the rates of the Euler parameters at the angular velocity w in the
  ! body's axes: eta' = - eps . w / 2, eps' = (eta w + eps x w) / 2
  function parameter_rates(q, w) result(r)
    real(dp), intent(in) :: q(4), w(3)
    real(dp) :: r(4)
    r(1)   = -0.5_dp * dot_product(q(2:4), w)
    r(2:4) = 0.5_dp * (q(1) * w + cross(q(2:4), w))
  end function parameter_rates

  ! the rotation of the Euler parameters, its columns the body's axes in
  ! the ground's: I + 2 eta eps^x + 2 eps^x eps^x
  function rotation_of(q) result(r)
    real(dp), intent(in) :: q(4)
    real(dp) :: r(3,3)
    integer :: k
    do k = 1, 3
       r(:, k) = unit(:, k) + 2.0_dp * (q(1) * cross(q(2:4), unit(:, k)) + cross(q(2:4), cross(q(2:4), unit(:, k))))
    end do
  end function rotation_of

  ! a x b
  pure function cross(a, b) result(c)
    real(dp), intent(in) :: a(3), b(3)
    real(dp) :: c(3)
    c = [a(2) * b(3) - a(3) * b(2), a(3) * b(1) - a(1) * b(3), a(1) * b(2) - a(2) * b(1)]
  end function cross

end program satellite_dynamics
