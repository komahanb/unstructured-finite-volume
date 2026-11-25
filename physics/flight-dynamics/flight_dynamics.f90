!=====================================================================!
! THE FLIGHT OF A RIGID AIRCRAFT whose geometry is NURBS.
!
! The aircraft (fixed_wing_aircraft) is a wing, a tailplane and a fin,
! each a sheet of control points, and a fuselage, a tube of NURBS
! circles; its mass, its centre of mass and its inertia are integrals
! over them, with the point masses of its engine, its pilot and its
! fuel. It is one rigid body of a mechanism (multibody_dynamics): its
! coordinates are the displacement of its centre of mass and the Euler
! parameters of its rotation.
!
! ITS LAGRANGIAN is the body's, its kinetic energy less its potential
! energy in gravity, with the virtual work of the load of the air and
! of the engine (mechanism % virtual_work),
!
!      L = L_body + W_load,   W_load = F . delta u + M . delta theta,
!
! the lift and the drag of every strip of the lifting surfaces and of
! the fuselage, and the thrust, which no potential gives. The engine's
! thrust supplies the energy the drag takes:
!
!      E(t) - E(0) = int_0^t (F . v + M . omega) dt.
!
! The controls are the deflections of the elevator, of the ailerons
! and of the rudder, each a pulse of an amplitude, a start and a
! length, sin^2 in its time, and the thrust, constant.
!
! THE TRIM: the aircraft starts flying along x at the speed stated,
! the ground's axes x forward, y to port, z up, pitched by theta_0
! about y, the elevator deflected by delta_0 beside its pulse, the
! engine at the thrust T. These three are the design s of a Lagrangian
! on the first two steps of the flight, its objective the thrust and
! its laws that nothing accelerates at the start:
!
!      L_trim = T + pi . c(s) + mu . b(s) + L + W_load,
!      c = (mean a_x, mean a_z, mean d Omega_y / dt) = 0,
!      b = (delta_0 - 1/2, -1/2 - delta_0, -T) <= 0,
!
! found by the design iteration from theta_0 = delta_0 = 0 and the
! thrust stated; pi_k is the price of the k-th law in thrust, pi_x
! nearly -m. The flight then starts from the trim.
!
! THE INCIDENTS: at a time stated, the aircraft loses a stretch of a
! lifting surface, or a control loses a stretch of its surface. The
! flight is then a march in phases, each an aircraft of its own on its
! own interval of time. The aircraft and the part it loses were two
! bodies welded together; at the incident the weld's law ends and the
! part's Lagrangian, sharing no unknown with the aircraft's, leaves the
! sum. Nothing is struck, so the aircraft's motion is continuous: each
! phase resumes from the place, the attitude and the velocities of the
! phase before it, its centre of mass where the body's point at the new
! centre was,
!
!      u_+ = c_- + u_- + R (c_+ - c_-) - c_+,
!      du_+/dt = du_-/dt + R (omega x (c_+ - c_-)),
!
! its Euler parameters and their rates unchanged, omega the angular
! velocity in the body's axes. The energy of the aircraft and the part
! together is conserved; the aircraft's energy falls by the part's, its
! kinetic energy and its potential energy, which leave with it. The
! energies are stated on the datum of the first phase,
!
!      E_k = T + V_k + m_k g . c_k - m_1 g . c_1,
!
! so that the fall at an incident is the energy departed, and
!
!      E(t) - E(0) = int_0^t (F . v + M . omega) dt - E_departed(t).
!
! Each phase begins its march again, by dirk(2) and the scheme's start
! (by default bdf(1) before bdf(2), entries scheme, start and order),
! since its laws differ from those before it; a phase of one step is
! cut short to its two instants.
!
! THE MINIMIZER M_h: each instant a block, solved by Newton's method;
! the tying rows eliminated, the rest by a dense LU.
!
! Its records (flight_dynamics.jsonl): the aircraft, its mass
! properties and each lifting surface's area, span and lift slope; each
! instant, at most 601 at a stride, the place of the centre of mass,
! the Euler parameters, the speed, the angle of attack, the energy and
! the power of the load, and with incidents the work of the load and
! the energy departed so far; each incident, the aircraft after it and
! the energy departed; then the energy's balance.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

program flight_dynamics

  use util_precision        , only : dp
  use util_verbosity        , only : set_verbosity
  use telemetry_link        , only : command, downlink
  use operation_manifold    , only : continuous_manifold, discrete_manifold, interval, points, parameter
  use operation_expansion   , only : expansion
  use operation_field       , only : continuous_field, discrete_field, sin, cos, heaviside, sqrt, integral, &
       &                             operator(+), operator(-), operator(*), operator(/)
  use operation_lagrangian  , only : continuous_residual, continuous_lagrangian, operator(+), operator(*)
  use operation_family      , only : family, chain, START_BY_DIRK, START_BY_LOWER_ORDERS
  use multibody_dynamics    , only : rigid_body, mechanism
  use rigid_vehicle         , only : body_load, control_pulse, incident_schedule, energy_supply
  use fixed_wing_aircraft   , only : aircraft, lifting_surface, CONTROL_ELEVATOR, CONTROL_AILERON, CONTROL_RUDDER
  use operation_newton      , only : newton
  use operation_elimination , only : elimination
  use operation_dense_direct, only : dense_direct
  use operation_minimization, only : discrete_minimizer

  implicit none

  real(dp), parameter :: pi = acos(-1.0_dp)

  type(command)               :: setup
  type(downlink)              :: link
  type(aircraft)              :: plane, intact
  type(continuous_manifold)   :: omega, domega
  type(discrete_manifold)     :: omega_h
  type(continuous_field)      :: t, speed, alpha, airspeed(3), designs(3), objective, pitching(3), pi_trim, mu_bounds
  type(discrete_field)        :: estimate, solution, f_h
  type(continuous_residual)   :: residual, trimming, bounds
  type(continuous_lagrangian) :: L
  type(discrete_minimizer)    :: M_h
  type(chain)                 :: families
  type(mechanism)             :: flight
  type(rigid_body)            :: b
  type(incident_schedule)     :: schedule
  real(dp), allocatable :: rows(:,:), x(:,:), e(:), p(:), times(:), sampled(:,:)
  real(dp), allocatable :: xs(:,:), es(:), ps(:), departed(:), ending(:), c_ended(:), ws(:), ss(:)
  real(dp) :: resumed(7), resumed_rates(7), ended(7), rates_ended(7), datum(3), before, ta, tb, places(2)
  integer  :: phases, j, m
  type(energy_supply)   :: supply
  real(dp) :: scheme_mean, scheme_largest
  real(dp) :: duration, work, scale, step, start(3), found(3), rates(3), trimmed(3)
  logical  :: converged
  character(len=*), parameter :: design_names(3) = [character(len=13) :: 'pitch', 'elevator_trim', 'thrust']
  integer  :: n, k, i
  character(len=*), parameter :: coordinates(4) = [character(len=8) :: 'x', 'y', 'z', 'weight']
  character(len=1), parameter :: digit(3) = ['1', '2', '3']
  character(len=12) :: names(3)
  real(dp), parameter :: unit(3, 3) = reshape([1, 0, 0, 0, 1, 0, 0, 0, 1], [3, 3])

  ! the setup: the geometry, the masses, the air, the controls and the
  ! march
  call setup % declare('wing', 'geometry', &
       & '0 -5 0.15 1, -1.0 -5 0.115 1, 0 -2.5 0.075 1, -1.3 -2.5 0.0295 1, 0 0 0 1, -1.6 0 -0.056 1, &
       &0 2.5 0.075 1, -1.3 2.5 0.0295 1, 0 5 0.15 1, -1.0 5 0.115 1', &
       & 'the control points of the wing, a row each: its place x y z in m and its weight. They go along the span &
       &from one tip to the other, at each station the leading edge first and the trailing edge second', &
       & columns=coordinates, choices=[character(len=1) :: '', '', '', ''], &
       & low=[-huge(1.0_dp), -huge(1.0_dp), -huge(1.0_dp), 0.0_dp], high=[(huge(1.0_dp), k = 1, 4)], &
       & least=4, most=40, whole=[(.false., k = 1, 4)])
  call setup % declare('tailplane', 'geometry', &
       & '-4.6 -1.7 0.25 1, -5.3 -1.7 0.262 1, -4.6 0 0.25 1, -5.5 0 0.266 1, -4.6 1.7 0.25 1, -5.3 1.7 0.262 1', &
       & 'the control points of the tailplane, as those of the wing', &
       & columns=coordinates, choices=[character(len=1) :: '', '', '', ''], &
       & low=[-huge(1.0_dp), -huge(1.0_dp), -huge(1.0_dp), 0.0_dp], high=[(huge(1.0_dp), k = 1, 4)], &
       & least=4, most=40, whole=[(.false., k = 1, 4)])
  call setup % declare('fin', 'geometry', '-4.4 0 0.3 1, -5.6 0 0.3 1, -5.0 0 1.6 1, -5.7 0 1.6 1', &
       & 'the control points of the fin, from its root to its tip, at each station the leading edge first', &
       & columns=coordinates, choices=[character(len=1) :: '', '', '', ''], &
       & low=[-huge(1.0_dp), -huge(1.0_dp), -huge(1.0_dp), 0.0_dp], high=[(huge(1.0_dp), k = 1, 4)], &
       & least=4, most=40, whole=[(.false., k = 1, 4)])
  call setup % declare('fuselage', 'geometry', &
       & '1.9 0 0.05, 1.6 0 0.45, 0.5 0 0.6, -1.5 0 0.55, -3.5 0.1 0.3, -5.4 0.25 0.08', &
       & 'the sections of the fuselage from its nose to its tail, a row each: the place x and the height z of its &
       &centre and its radius, in m; each section is a NURBS circle', &
       & columns=[character(len=8) :: 'x', 'z', 'radius'], choices=[character(len=1) :: '', '', ''], &
       & low=[-huge(1.0_dp), -huge(1.0_dp), 0.0_dp], high=[(huge(1.0_dp), k = 1, 3)], &
       & least=3, most=40, whole=[(.false., k = 1, 3)])
  call setup % declare('wing_density', 'masses', 9.0_dp, 'the areal density of the wing''s skin, in kg/m^2', &
       & low=0.0_dp)
  call setup % declare('tail_density', 'masses', 6.0_dp, 'the areal density of the tailplane''s and the fin''s &
       &skins, in kg/m^2', low=0.0_dp)
  call setup % declare('fuselage_density', 'masses', 7.0_dp, 'the areal density of the fuselage''s skin, in &
       &kg/m^2', low=0.0_dp)
  call setup % declare('masses', 'masses', '170 1.3 0 0, 90 -0.3 0 0.1, 80 -0.4 0 -0.1', &
       & 'the point masses, a row each: the mass in kg and its place x y z in m; the first is the engine, which thrusts along x at its place, then the pilot and the fuel', &
       & columns=[character(len=8) :: 'mass', 'x', 'y', 'z'], choices=[character(len=1) :: '', '', '', ''], &
       & low=[0.0_dp, -huge(1.0_dp), -huge(1.0_dp), -huge(1.0_dp)], high=[(huge(1.0_dp), k = 1, 4)], &
       & least=1, most=20, whole=[(.false., k = 1, 4)])
  call setup % declare('air_density', 'air', 1.225_dp, 'the density of the air, in kg/m^3', low=0.0_dp)
  call setup % declare('section_slope', 'air', 2.0_dp * pi, 'the lift slope of a section, per radian', low=0.0_dp, &
       & open_low=.true.)
  call setup % declare('zero_lift_angle', 'air', 0.035_dp, 'the zero-lift angle of the wing''s sections, in &
       &radians; positive for a cambered section, which lifts at zero angle of attack')
  call setup % declare('profile_drag', 'air', 0.01_dp, 'the profile drag coefficient of a section', low=0.0_dp)
  call setup % declare('fuselage_drag', 'air', 0.25_dp, 'the drag area C_D A of the fuselage, in m^2', low=0.0_dp)
  call setup % declare('speed', 'flight', 50.0_dp, 'the speed at the start, in m/s, along x', low=0.0_dp, &
       & open_low=.true.)
  call setup % declare('thrust', 'flight', 800.0_dp, 'the thrust of the engine, in N, along x at the first point &
       &mass, at which the trim begins its search; the flight is at the thrust of the trim', low=0.0_dp)
  call setup % declare('elevator', 'flight', reshape([0.0_dp, 1.0_dp, 1.0_dp], [3, 1]), 'the elevator''s pulse: &
       &its amplitude in radians, its start and its length in s', &
       & low=[-0.5_dp, 0.0_dp, 0.0_dp], high=[0.5_dp, huge(1.0_dp), huge(1.0_dp)], least=1, most=1)
  call setup % declare('aileron', 'flight', reshape([0.0_dp, 1.0_dp, 1.0_dp], [3, 1]), 'the ailerons'' pulse, as &
       &the elevator''s', low=[-0.5_dp, 0.0_dp, 0.0_dp], high=[0.5_dp, huge(1.0_dp), huge(1.0_dp)], least=1, most=1)
  call setup % declare('rudder', 'flight', reshape([0.0_dp, 1.0_dp, 1.0_dp], [3, 1]), 'the rudder''s pulse, as &
       &the elevator''s', low=[-0.5_dp, 0.0_dp, 0.0_dp], high=[0.5_dp, huge(1.0_dp), huge(1.0_dp)], least=1, most=1)
  call setup % declare('incidents', 'flight', 'none 0 0 0', 'the incidents of the flight in turn, a row each: &
       &the part lost, a stretch of the wing, the tailplane or the fin, or a stretch of the ailerons'', the &
       &elevator''s or the rudder''s surface that its control no longer deflects; the time of the loss, in s; and &
       &the two places along the span between which the stretch lies, in m, y for the wing, the tailplane, the &
       &ailerons and the elevator, z for the fin and the rudder. none: no incident', &
       & columns=[character(len=8) :: 'part', 'time', 'from', 'to'], &
       & choices=[character(len=48) :: 'none|wing|tailplane|fin|aileron|elevator|rudder', '', '', ''], &
       & low=[0.0_dp, 0.0_dp, -huge(1.0_dp), -huge(1.0_dp)], high=[0.0_dp, huge(1.0_dp), huge(1.0_dp), huge(1.0_dp)], &
       & least=1, most=3, whole=[(.false., k = 1, 4)])
  call setup % declare('duration', 'march', 60.0_dp, 'the time flown, in s', low=0.0_dp, open_low=.true.)
  call setup % declare('steps', 'march', 1200, 'the steps of the march', low=2)
  call setup % declare('scheme', 'march', 'bdf', [character(len=5) :: 'dirk', 'bdf', 'adams'], 'the family &
       &of each step: dirk, a diagonally implicit Runge-Kutta tableau; bdf, the backward differences; adams, &
       &Adams-Moulton. A multistep family is started as start states. Results labels the scheme by its power, &
       &the energy the march creates or destroys per second beside the power of the supply')
  call setup % declare('start', 'march', 'lower_orders', [character(len=12) :: 'dirk', 'lower_orders'], 'how a &
       &multistep scheme starts before it has the instants it reads: dirk, by the DIRK of its order (2 to 4); &
       &lower_orders, by its own lower orders, each the highest the instants admit', applies='scheme=bdf|adams')
  call setup % declare('order', 'march', 2, 'the order of accuracy of the scheme: 2 to 4 for dirk, 1 to 6 for &
       &bdf, 1 or 2 for adams', low=1, high=6)
  call setup % receive('flight_dynamics')
  if (trim(setup % word('scheme')) == 'adams' .and. setup % whole('order') > 2) error stop 'flight_dynamics: &
       &adams above order 2 is unstable on the algebraic laws (the norm, the load): its sigma has a root of &
       &modulus 1.72 at order 3 and 2.37 at order 4, so their rounding grows that much a step. Choose adams 1 or &
       &2, bdf or dirk'
  ! the march's chain: dirk(2) on the first instant, the start, then the
  ! scheme; by default bdf(2) after bdf(1), stated once for the trim
  ! and every phase
  families = chain(of=family(setup % word('scheme'), setup % whole('order')), &
       &           start=merge(START_BY_DIRK, START_BY_LOWER_ORDERS, trim(setup % word('start')) == 'dirk'))

  ! the aircraft: its lifting surfaces and its fuselage from their
  ! control points, its point masses and its engine
  allocate(plane % surfaces(3))
  plane % surfaces(1) = surface_of('wing', setup % points('wing'), setup % number('wing_density'))
  plane % surfaces(1) % zero_lift_angle = setup % number('zero_lift_angle')
  plane % surfaces(1) % control = CONTROL_AILERON
  plane % surfaces(1) % effectiveness = 0.15_dp
  plane % surfaces(2) = surface_of('tailplane', setup % points('tailplane'), setup % number('tail_density'))
  plane % surfaces(2) % control = CONTROL_ELEVATOR
  plane % surfaces(2) % effectiveness = 0.5_dp
  plane % surfaces(3) = surface_of('fin', setup % points('fin'), setup % number('tail_density'))
  plane % surfaces(3) % control = CONTROL_RUDDER
  plane % surfaces(3) % effectiveness = 0.5_dp
  do k = 1, 3
     plane % surfaces(k) % section_slope = setup % number('section_slope')
     plane % surfaces(k) % profile_drag  = setup % number('profile_drag')
  end do
  call plane % body % form_tube(through=setup % points('fuselage'))
  plane % body % areal_density = setup % number('fuselage_density')
  plane % body % drag_area     = setup % number('fuselage_drag')
  rows = setup % points('masses')
  plane % masses = rows(1, :)
  plane % places = rows(2:4, :)
  plane % engine_place = rows(2:4, 1)

  ! THE TRIM: the start from which the aircraft flies level at the
  ! speed stated, nothing accelerating. Its design is the pitch of the
  ! start, a constant deflection of the elevator and the thrust, each a
  ! coordinate of the design of a manifold of two steps of the flight;
  ! its objective the thrust, J = T. Its laws: nothing accelerates at
  ! the start, the centre neither along x nor along z, the body not in
  ! pitch, each the mean of the acceleration over the two steps; and the
  ! elevator within its travel, the thrust not negative.
  duration = setup % number('duration')
  n        = setup % whole('steps') + 1
  step     = duration / (n - 1)
  start    = [0.0_dp, 0.0_dp, setup % number('thrust')]
  omega    = continuous_manifold(time=interval(0.0_dp, 2.0_dp * step), &
       &                         design=[(parameter(trim(design_names(k)), start(k)), k = 1, 3)])
  domega   = omega % boundary(omega % coordinate('t'), 0.0_dp)
  omega_h  = omega % discretize(time=points(3), design=expansion(order=0))
  t        = omega % coordinate('t')
  designs  = [(omega % coordinate(trim(design_names(k))), k = 1, 3)]
  call state(omega, domega, designs(1), designs(2), designs(3), flight, b, airspeed, L)
  objective = integral(designs(3) / (2.0_dp * step), over=omega)
  pitching  = b % angular_acceleration()
  trimming  = continuous_residual(omega % design(), [integral(b % acceleration(1) / (2.0_dp * step), over=omega), &
       &                                             integral(b % acceleration(3) / (2.0_dp * step), over=omega), &
       &                                             integral(pitching(2) / (2.0_dp * step), over=omega)])
  bounds    = continuous_residual(omega % design(), [designs(2) - 0.5_dp, -0.5_dp - designs(2), -1.0_dp * designs(3)], &
       &                          inequality=.true.)
  pi_trim   = trimming % multiplier('pi_trim')
  mu_bounds = bounds % multiplier('mu_bounds')
  L         = objective + L + pi_trim * trimming + mu_bounds * bounds
  associate (L_h => L % discretize(omega_h, time=families % extension(3)))
    speed    = continuous_field(omega, [flight % guess, 0.0_dp * t + setup % number('speed'), (0.0_dp * t, i = 2, 12), &
       &                       0.0_dp * t + supply % before])
    estimate = speed % discretize(omega_h)
    M_h = discrete_minimizer(L_h, newton(elimination(dense_direct()), tolerance=1.0e-10_dp, chord=.true.), &
         &                   design_iterations=50)
    ! the design iterates printed, and the conditions it stopped at
    call set_verbosity(1)
    call L_h % minimize(estimate, solution, by=M_h, converged=converged)
    call set_verbosity(0)
  end associate
  f_h = solution % fields(design_names)
  found = [(f_h % value(1, k), k = 1, 3)]
  f_h = solution % fields(['pi_trim'])
  rates = [(f_h % value(1, k), k = 1, 3)]
  print '(a, 3es16.8)', 'trim: pitch, elevator, thrust', found
  print '(a, 3es16.8)', 'trim: the laws'' multipliers  ', rates
  do i = 1, 3
     if (i == 1) speed = b % acceleration(1)
     if (i == 2) speed = b % acceleration(3)
     if (i == 3) then
        designs = b % angular_acceleration()
        speed = designs(2)
     end if
     f_h = speed % at(solution)
     allocate(e(3))
     call f_h % values(e)
     print '(a, i0, a, 3es12.4)', 'trim: acceleration ', i, ' at the instants', e
     deallocate(e)
  end do
  trimmed = found
  intact  = plane

  ! THE INCIDENTS in the order of their times, each at the instant of the
  ! march nearest its time (incident_schedule)
  schedule = incident_schedule(setup % words('incidents', 'part'), setup % column('incidents', 'time'), &
       & setup % column('incidents', 'from'), setup % column('incidents', 'to'), duration, n)
  phases = schedule % phases()

  ! THE FLIGHT from the start trimmed, a phase at a time: the domain, the
  ! instants, and the aircraft's Lagrangian with the virtual work of its
  ! load
  times = [((k - 1) * duration / (n - 1), k = 1, n)]
  allocate(e(n), p(n), departed(n), ending(phases), c_ended(3), ws(n))
  allocate(x(n, 10))
  departed = 0.0_dp
  do j = 1, phases
     ta = (schedule % first_instant(j) - 1) * step
     tb = (schedule % first_instant(j + 1) - 1) * step
     if (j == 1) ta = 0.0_dp
     if (j == phases) tb = duration
     m = schedule % first_instant(j + 1) - schedule % first_instant(j) + 1

     ! the incident that begins this phase: the aircraft loses its part,
     ! and its motion resumes where the body's point at its new centre
     ! of mass was
     if (j > 1) then
        c_ended = plane % centre()
        places = schedule % stretch(j)
        call plane % lose(schedule % part(j), places(1), places(2))
        call plane % continue_motion(ended, rates_ended, from=c_ended, coordinates=resumed, velocities=resumed_rates)
     end if

     omega   = continuous_manifold(time=interval(ta, tb))
     domega  = omega % boundary(omega % coordinate('t'), ta)
     omega_h = omega % discretize(time=points(m))
     t       = omega % coordinate('t')
     if (j == 1) then
        call state(omega, domega, 0.0_dp * t + trimmed(1), 0.0_dp * t + trimmed(2), 0.0_dp * t + trimmed(3), &
             &     flight, b, airspeed, L)
     else
        call state(omega, domega, 0.0_dp * t + trimmed(1), 0.0_dp * t + trimmed(2), 0.0_dp * t + trimmed(3), &
             &     flight, b, airspeed, L, resumed, resumed_rates)
     end if
     residual = continuous_residual(L)

     ! the aircraft's records
     if (j == 1) then
        call link % open('flight_dynamics.jsonl')
        call setup % send(link)
        call link % begin('aircraft')
        call link % put('mass', plane % mass())
        call link % put('centre', plane % centre())
        call link % put('inertia', reshape(plane % inertia(), [9]))
        do k = 1, 3
           names(k) = plane % surfaces(k) % name
        end do
        call link % put('surfaces', names)
        call link % put('areas', [(plane % surfaces(k) % area(), k = 1, 3)])
        call link % put('spans', [(plane % surfaces(k) % span(), k = 1, 3)])
        call link % put('lift_slopes', [(plane % surfaces(k) % lift_slope(), k = 1, 3)])
        call link % send()
        call link % begin('trim')
        call link % put('pitch', trimmed(1))
        call link % put('elevator', trimmed(2))
        call link % put('thrust', trimmed(3))
        call link % put('multipliers', rates)
        call link % put('converged', merge(1, 0, converged))
        call link % send()
        print '(a, f9.2, a, 3f8.3, a)', 'the aircraft: ', plane % mass(), ' kg, centre of mass', plane % centre(), ' m'
        print '(a, 3f9.3)', 'wing, tailplane, fin areas (m^2):', [(plane % surfaces(k) % area(), k = 1, 3)]
        print '(a, 3f9.3)', 'spans (m):                       ', [(plane % surfaces(k) % span(), k = 1, 3)]
        print '(a, 3f9.3)', 'lift slopes (per radian):        ', [(plane % surfaces(k) % lift_slope(), k = 1, 3)]
        datum = plane % mass() * plane % centre()
     end if

     ! the march
     ! the families of the phase: dirk(2), the start, then the scheme,
     ! stated once and fitted to its instants, cut short for a phase of
     ! one step
     associate (R_h => residual % discretize(omega_h, time=families % extension(m)))
       ! the estimate: the body continuing its initial motion, the airspeed
       ! the initial speed along x, the rest zero, in the order declared
       speed    = continuous_field(omega, [flight % guess, 0.0_dp * t + setup % number('speed'), (0.0_dp * t, i = 2, 12), &
       &                       0.0_dp * t + supply % before])
       estimate = speed % discretize(omega_h)
       M_h = discrete_minimizer(R_h, newton(elimination(dense_direct()), tolerance=1.0e-10_dp, chord=.true.))
       call R_h % minimize(estimate, solution, continued=.true., by=M_h)
     end associate

     ! the place, the attitude, the speed, the angle of attack, the energy
     ! and the power at every instant of the phase
     allocate(es(m), ps(m), xs(m, 10))
     do i = 1, 3
        f_h = b % u(i) % at(solution)
        call f_h % values(es)
        xs(:, i) = es + b % centre(i)
     end do
     f_h = b % eta % at(solution)
     call f_h % values(es)
     xs(:, 4) = es
     do i = 1, 3
        f_h = b % eps(i) % at(solution)
        call f_h % values(es)
        xs(:, 4 + i) = es
     end do
     speed = sqrt(b % velocity(1) * b % velocity(1) + b % velocity(2) * b % velocity(2) &
          &       + b % velocity(3) * b % velocity(3))
     f_h = speed % at(solution)
     call f_h % values(es)
     xs(:, 8) = es
     alpha = (-1.0_dp) * airspeed(3) / sqrt(airspeed(1) * airspeed(1) + airspeed(2) * airspeed(2) &
          &                                + airspeed(3) * airspeed(3))
     f_h = alpha % at(solution)
     call f_h % values(es)
     xs(:, 9) = es
     ! the motion the phase ends with, from which the next resumes
     do i = 1, 7
        f_h = b % velocity(i) % at(solution)
        call f_h % values(ps)
        rates_ended(i) = ps(m)
     end do
     ended(1:3) = xs(m, 1:3) - b % centre
     ended(4:7) = xs(m, 4:7)
     f_h = flight % energy % at(solution)
     call f_h % values(es)
     f_h = flight % power % at(solution)
     call f_h % values(ps)
     allocate(ss(m))
     f_h = supply % work % at(solution)
     call f_h % values(ss)
     ! the energy on the datum of the first phase
     if (j > 1) then
        es = es + dot_product(-flight % gravity, plane % mass() * plane % centre() - datum)
        departed(schedule % first_instant(j):) = departed(schedule % first_instant(j)) + (before - es(1))
        call link % begin('incident')
        call link % put('part', schedule % part(j))
        call link % put('time', ta)
        call link % put('from', places(1))
        call link % put('to', places(2))
        call link % put('mass', plane % mass())
        call link % put('centre', plane % centre())
        call link % put('inertia', reshape(plane % inertia(), [9]))
        do k = 1, size(plane % surfaces)
           names(k) = plane % surfaces(k) % name
        end do
        call link % put('surfaces', names(1:size(plane % surfaces)))
        call link % put('areas', [(plane % surfaces(k) % area(), k = 1, size(plane % surfaces))])
        call link % put('spans', [(plane % surfaces(k) % span(), k = 1, size(plane % surfaces))])
        call link % put('lift_slopes', [(plane % surfaces(k) % lift_slope(), k = 1, size(plane % surfaces))])
        call link % put('energy_before', before)
        call link % put('energy_after', es(1))
        call link % put('departed', before - es(1))
        call link % send()
        print '(a, a, a, f9.3, a, f9.2, a, es14.6, a)', 'incident: the ', schedule % part(j), ' at ', ta, &
             & ' s; the aircraft now ', plane % mass(), ' kg; the energy departed ', before - es(1), ' J'
     end if
     before = es(m)
     ending(j) = ps(m)

     ! the phase's instants in the flight's, each but its last where a
     ! phase follows, whose first instant is the same time
     do i = 1, m
        if (i == m .and. j < phases) exit
        k = schedule % first_instant(j) + i - 1
        x(k, :) = xs(i, :)
        e(k) = es(i)
        p(k) = ps(i)
        ws(k) = ss(i)
     end do
     ! the supply the next phase continues from
     supply % before = ss(m)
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
     call link % put('euler', x(k, 4:7))
     call link % put('speed', x(k, 8))
     call link % put('alpha', x(k, 9))
     call link % put('energy', e(k))
     call link % put('power', p(k))
     call link % put('supplied', ws(k))
     call link % put('defect', e(k) - e(1) - ws(k) + departed(k))
     if (phases > 1) then
        call link % put('work', sampled(k, 1))
        call link % put('departed', departed(k))
     end if
     call link % send()
  end do

  ! the energy's balance: its change against the work of the load and
  ! the energy departed
  work  = sampled(n, 1)
  scale = maxval(abs(sampled(:, 1)))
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

  print '(a)', '      t        x         z      speed    alpha(deg)'
  do k = 1, n, max(1, (n - 1) / 20)
     print '(f8.2, 2f10.2, f9.3, f10.3)', times(k), x(k, 1), x(k, 3), x(k, 8), x(k, 9) * 180.0_dp / pi
  end do
  print '(a, 2es14.6, a, es10.2)', 'energy change and work of the load (J):', e(n) - e(1), work, &
       & '   largest difference', maxval(abs(e - e(1) - sampled(:, 1) + departed))
  print '(a, es10.2, a, es10.2, a)', 'the work-energy theorem, E(t) - E(0) = W(t) - D(t), of the march''s own supply: &
       &largest defect ', supply % defect(e, ws, departed), ' J, the energy''s rounding ', supply % rounding(e), ' J'
  print '(a, a, i0, a, es10.2, a, es10.2, a, es10.2, a)', 'the scheme''s power, ', trim(setup % word('scheme')), &
       & setup % whole('order'), ': mean ', scheme_mean, ' W, largest ', scheme_largest, &
       & ' W; the supply''s largest ', maxval(abs(p)), ' W'
  if (phases > 1) print '(a, es14.6)', 'energy departed with the parts lost (J):', departed(n)

contains

  ! THE STATEMENT of the flight on a manifold: the aircraft one body
  ! flying along x at the speed stated, oriented at the start by its
  ! pitch, or resumed from a motion stated, the elevator's pulse less the trim's constant deflection and
  ! the thrust, each a field; the airspeed and the rate of turning in
  ! the body's axes and the load in them, unknowns of time with laws of
  ! their own; and its Lagrangian, the body's with the virtual work of
  ! the load, the laws of the load and the initial data, each paired
  ! with its multiplier.
  subroutine state(omega, domega, pitch, trim, thrust, flight, b, airspeed, L, resumed, resumed_rates)
    type(continuous_manifold)  , intent(inout) :: omega
    type(continuous_manifold)  , intent(in)    :: domega
    type(continuous_field)     , intent(in)    :: pitch, trim, thrust
    type(mechanism)            , intent(out)   :: flight
    type(rigid_body)           , intent(out)   :: b
    type(continuous_field)     , intent(out)   :: airspeed(3)
    type(continuous_lagrangian), intent(out)   :: L
    real(dp)                   , intent(in), optional :: resumed(7), resumed_rates(7)
    type(continuous_field) :: t, controls(4), turning(3), force(3), moment(3), axes(3,3), w(3), turned(3), laws(12)
    type(continuous_residual) :: load_laws, start_laws
    type(continuous_field)    :: lambda_load, lambda_start
    type(body_load) :: q
    type(control_pulse) :: elevator, aileron, rudder
    integer :: i

    t = omega % coordinate('t')
    elevator = control_pulse(setup % points('elevator'))
    aileron  = control_pulse(setup % points('aileron'))
    rudder   = control_pulse(setup % points('rudder'))
    controls(CONTROL_ELEVATOR) = elevator % value(at=t) + trim
    controls(CONTROL_AILERON)  = aileron % value(at=t)
    controls(CONTROL_RUDDER)   = rudder % value(at=t)
    controls(4)                = thrust

    ! the body, pitched at the start about its y axis, nose up for a
    ! positive pitch: a turn of -pitch about y, which carries x to z
    flight = mechanism(t)
    call flight % body(omega, b, 'aircraft', plane % centre(), plane % mass(), plane % inertia(), &
         & velocity=[setup % number('speed'), 0.0_dp, 0.0_dp])
    call flight % orient(b, cos(0.5_dp * pitch), [0.0_dp * pitch, (-1.0_dp) * sin(0.5_dp * pitch), 0.0_dp * pitch])
    ! or, after an incident, resumed from the motion the phase before it
    ! ended with
    if (present(resumed)) call flight % resume(b, resumed, resumed_rates, at=ta)

    ! the airspeed is C v, the rate of turning the body's angular
    ! velocity, and the load that of the aircraft at them
    do i = 1, 3
       airspeed(i) = omega % unknown('airspeed_' // digit(i), [t])
       turning(i)  = omega % unknown('turning_' // digit(i), [t])
       force(i)    = omega % unknown('force_' // digit(i), [t])
       moment(i)   = omega % unknown('moment_' // digit(i), [t])
       axes(:, i)  = b % direction(unit(:, i))
    end do
    w = b % angular_velocity()
    q = plane % load(plane % centre(), airspeed, turning, setup % number('air_density'), controls)
    do i = 1, 3
       laws(i)     = airspeed(i) - (axes(1, i) * b % velocity(1) + axes(2, i) * b % velocity(2) &
            &                       + axes(3, i) * b % velocity(3))
       laws(3 + i) = turning(i) - w(i)
       laws(6 + i) = force(i) - q % force(i)
       laws(9 + i) = moment(i) - q % moment(i)
    end do

    ! the load's force turned to the ground's axes by C^T
    do i = 1, 3
       turned(i) = axes(i, 1) * force(1) + axes(i, 2) * force(2) + axes(i, 3) * force(3)
    end do
    load_laws  = continuous_residual(omega, laws)
    start_laws = continuous_residual(domega, flight % initial)
    lambda_load  = load_laws % multiplier('lambda_load')
    lambda_start = start_laws % multiplier('lambda_start')
    L = flight % lagrangian() + flight % virtual_work(omega, b, turned, moment) &
         & + lambda_load * load_laws + lambda_start * start_laws
    ! the supply W, the work of the load, an unknown of the march
    L = L + supply % lagrangian(omega, domega, flight % power)
  end subroutine state

  ! a lifting surface of a name and an areal density, formed through its
  ! control points, a row each of x y z weight, two a station along the
  ! span, leading edge first
  function surface_of(name, rows, density) result(f)
    character(len=*), intent(in) :: name
    real(dp)        , intent(in) :: rows(:,:)
    real(dp)        , intent(in) :: density
    type(lifting_surface) :: f
    f % name = name
    call f % form_sheet(through=rows)
    f % areal_density = density
  end function surface_of

end program flight_dynamics
