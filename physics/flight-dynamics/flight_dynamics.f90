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
! engine at the thrust T: one state of the motion, the pitch angle
! theta_0, and two controls, the elevator's deflection delta_0 and the
! thrust T. These three are the design s of a Lagrangian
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
! Each phase begins its march again, by dirk(2) and then the scheme
! (entries scheme, start and order, by default dirk(4)), since its
! laws differ from those before it; a phase of one step is cut short
! to its two instants.
!
! THE MINIMIZER M_h: each instant a block, solved by Newton's method;
! the tying rows eliminated, the rest by a dense LU.
!
! THE FIDELITY (entry bodies): at one body (tier I) a control's deflection
! changes the lift of its surface, a load on the one body. At rigid
! parts (tier II) each control surface - the elevator, the rudder and each
! aileron - is a rigid body of its own: the stretch of its lifting
! surface behind the hinge chord its effectiveness implies by
! thin-airfoil theory (fixed_wing_aircraft % control_parts), on a
! revolute joint along its hinge, turned to its deflection by a servo
! (hinge_driver), the condition sin(theta/2) = sin(delta/2) of the
! relative turn theta, whose multiplier lambda gives the hinge moment
! lambda cos(delta/2)/2 and whose power, that moment times the
! deflection's rate, joins the supply; the
! airframe is the aircraft less its parts. The air's load reads the
! deflection commanded at both tiers, the fuselage's drag at the
! aircraft's centre of mass of the reference configuration, a point of
! the airframe at both tiers. Each flap bears its share of the lift of
! the strips its control deflects, by thin-airfoil theory from the same
! hinge chord (aircraft % flap_shares), at the points of the reference
! configuration; the airframe bears the rest. The force system on the
! assembly is the load of one body, so that under the rigid servo,
! which makes the airframe and its flaps one assembly, the share moves
! the hinge moment and not the motion of the whole aircraft. Incidents
! are flown at one body.
!
! Tier I pitches the aircraft at the start about its centre of mass,
! tier II the airframe about its own, and tier II turns the flap by
! the trim's deflection, so that the assembly's centre starts 2.833e-4
! m higher: 3.083e-4 m from the 0.0343 m between the two centres turned
! by the pitch, less 2.50e-5 m from the flap's turn, as computed from
! the centres. Uniform gravity makes the offset a translation of the
! whole flight. The trim's laws read the airframe's acceleration, so
! that the multiplier of its pitch law differs by the arm r from the
! airframe's centre to the assembly's: pi_3(II) = pi_3(I) + pi_x r_z -
! pi_z r_x, 6.678 computed against 6.681 measured, from 9.339 at tier I.
! Measured on the default aircraft at 60 s, a path being the centre of
! mass's place and an attitude its Euler parameters:
!   - the airframe and its parts recompose the aircraft's mass, centre
!     and inertia at no deflection to 9e-13;
!   - the trims' pitch angle, elevator deflection and thrust agree to
!     9.6e-8, 2.3e-7 and 4e-9, relative;
!   - with no input after the trim the attitudes agree to 4.3e-10 and
!     the paths differ by the start's offset, changed by 5.6e-11 m;
!   - under the elevator's pulse of 0.05 rad the attitudes differ by
!     9.1e-6 and the paths by 1.34e-4 m beyond the offset, under half
!     of it by 4.5e-6 and 6.7e-5 m: linear in the deflection, the
!     flap's first moment about its hinge times its turn;
!   - the flight with each flap's thin-airfoil lift on the flap's body
!     and the flight with that lift on the airframe, under the same
!     inputs, agree in path to 4.2e-11 m and in attitude to 3.6e-14
!     (no pulse, the elevator's pulse, the ailerons' roll);
!   - the air's moment about the elevator's hinge is -4.58 N m at the
!     trim, up to 9.30 N m in the pulse; about each aileron's hinge
!     -8.3909e-2 N m at the trim, equal on the two sides;
!   - the elevator's servo does work up to 0.196 J at a power up to
!     0.881 W, the air on its turn up to 0.356 J; the servo's work at
!     the end, -0.0514 J, is that with the lift on the airframe,
!     -0.0814 J, less the air's, -0.0300 J;
!   - under the elevator's pulse the work-energy theorem's largest
!     defect is 1.54e-3 J (1.60e-3 J at tier I) against 2.7e-9 J of
!     rounding; its source is not yet measured;
!   - the wing's integrals along the span split at the root, where the
!     ailerons' deflection changes sign: against 24 Gauss points a
!     cell with the split, the roll's path differs at 3, 6, 12 and 24
!     points without it by 11.4, 1.56, 0.41 and 0.11 m, and with it by
!     3.5e-2 m at 3 points and 8e-11 m from 6.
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
  use operation_family      , only : chain
  use multibody_dynamics    , only : rigid_body, mechanism, revolute, hinge_driver
  use rigid_vehicle         , only : body_load, control_pulse, incident_schedule, energy_supply, time_march, &
       &                             RIGID_PARTS
  use fixed_wing_aircraft   , only : aircraft, lifting_surface, control_part, CONTROL_ELEVATOR, CONTROL_AILERON, &
       &                             CONTROL_RUDDER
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
  ! the fidelity: at rigid parts (tier II) the airframe, the aircraft less its
  ! control surfaces, and each control surface a body of its own
  type(control_part), allocatable :: parts(:)
  type(rigid_body)  , allocatable :: part_bodies(:)
  real(dp) :: frame_mass, frame_centre(3), frame_inertia(3,3)
  real(dp) :: recomposed_mass, recomposed_centre(3), recomposed_inertia(3,3), aircraft_inertia(3,3)
  real(dp), allocatable :: servo_power(:), servo_work(:)
  type(continuous_field) :: servo_rate
  ! each flap's share of the load, the air's moment about its hinge and
  ! the rate of its deflection
  type(body_load)       , allocatable :: shares(:)
  type(continuous_field), allocatable :: air_hinge(:), hinge_rate(:)
  real(dp), allocatable :: rows(:,:), x(:,:), e(:), p(:), times(:), sampled(:,:)
  real(dp), allocatable :: xs(:,:), es(:), ps(:), departed(:), ending(:), c_ended(:), ws(:), ss(:)
  real(dp) :: resumed(7), resumed_rates(7), ended(7), rates_ended(7), datum(3), before, ta, tb, places(2)
  integer  :: phases, j, m
  type(energy_supply)   :: supply
  type(time_march)      :: march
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
  call plane % declare_bodies(setup, group='flight', default='one', one='the aircraft one rigid body, a &
       &control''s deflection a change of the lift of its surface, a load on the one body', parts='each control &
       &surface, the elevator, the rudder and each aileron, a rigid body of its own on a revolute joint along its &
       &hinge, the stretch of its surface behind the hinge chord its effectiveness implies, turned to its &
       &deflection by a servo whose hinge moment does the servo''s work; the air''s load on the airframe')
  call setup % declare('duration', 'march', 60.0_dp, 'the time flown, in s', low=0.0_dp, open_low=.true.)
  call setup % declare('steps', 'march', 1200, 'the steps of the march', low=2)
  call march % declare(setup)
  call setup % receive('flight_dynamics')
  ! the march's chain: dirk(2) on the first instant, the start, then the
  ! scheme, by default dirk(4); stated once for the trim and every phase
  families = march % families(setup)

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

  ! THE FIDELITY: at rigid parts the control surfaces are parts of their
  ! own, the airframe the aircraft less them
  call plane % read_bodies(setup)
  if (plane % bodies == RIGID_PARTS) then
     parts = plane % control_parts()
     call plane % airframe(parts, frame_mass, frame_centre, frame_inertia)
     allocate(part_bodies(size(parts)), air_hinge(size(parts)), hinge_rate(size(parts)))
     if (any(setup % words('incidents', 'part') /= 'none')) error stop 'flight_dynamics: an incident befalls &
          &the aircraft of one body; at rigid parts its control surfaces are bodies of their own, which an &
          &incident would cut. Choose bodies = one for a flight with incidents'
     print '(a, f9.3, a, 3f8.3)', 'the airframe: ', frame_mass, ' kg, centre of mass', frame_centre
     do k = 1, size(parts)
        print '(a, a18, f8.3, a, 3f8.3, a, 3f8.3)', 'control part ', parts(k) % name, parts(k) % mass, &
             & ' kg, centre', parts(k) % centre, ', hinge axis', parts(k) % axis
     end do
     ! the recomposition at no deflection: the airframe and its parts,
     ! each central inertia moved to the aircraft's centre by the
     ! parallel axes, against the aircraft's mass properties
     recomposed_mass   = frame_mass + sum(parts % mass)
     recomposed_centre = frame_mass * frame_centre
     do k = 1, size(parts)
        recomposed_centre = recomposed_centre + parts(k) % mass * parts(k) % centre
     end do
     recomposed_centre  = recomposed_centre / recomposed_mass
     recomposed_inertia = frame_inertia + parallel_axes(frame_mass, frame_centre - plane % centre())
     do k = 1, size(parts)
        recomposed_inertia = recomposed_inertia + parts(k) % inertia &
             &             + parallel_axes(parts(k) % mass, parts(k) % centre - plane % centre())
     end do
     print '(a, es10.2, a, es10.2, a, es10.2, a)', 'the recomposition at no deflection: mass ', &
          & abs(recomposed_mass - plane % mass()), ' kg, centre ', maxval(abs(recomposed_centre - plane % centre())), &
          & ' m, inertia ', maxval(abs(recomposed_inertia - plane % inertia())), ' kg m^2 from the aircraft''s'
     aircraft_inertia = plane % inertia()
     print '(a, f9.2, a, f9.2, a)', 'pitch inertia: the aircraft ', aircraft_inertia(2, 2), ', the airframe ', &
          & frame_inertia(2, 2), ' kg m^2'
     print '(a, 3es24.16)', 'the centres, the aircraft''s ', plane % centre()
     print '(a, 3es24.16)', 'the centres, the airframe''s ', frame_centre
     do k = 1, size(parts)
        print '(a, a18, 9es24.16)', 'the part, its centre, hinge and axis ', parts(k) % name, parts(k) % centre, &
             & parts(k) % hinge, parts(k) % axis
     end do
  end if

  ! THE TRIM: the start from which the aircraft flies level at the
  ! speed stated, nothing accelerating. Its design is one state of the
  ! motion, the pitch angle of the start, and two controls, a constant
  ! deflection of the elevator and the thrust, each a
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
  print '(a, 3es16.8)', 'trim: pitch angle (rad), elevator deflection (rad), thrust (N)', found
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
     ! the place of the aircraft's centre of mass: at rigid parts the
     ! centre of the airframe and its parts
     do i = 1, 3
        f_h = b % u(i) % at(solution)
        call f_h % values(es)
        xs(:, i) = es + b % centre(i)
        if (plane % bodies == RIGID_PARTS) then
           xs(:, i) = frame_mass * xs(:, i)
           do k = 1, size(parts)
              f_h = part_bodies(k) % u(i) % at(solution)
              call f_h % values(es)
              xs(:, i) = xs(:, i) + parts(k) % mass * (es + part_bodies(k) % centre(i))
           end do
           xs(:, i) = xs(:, i) / plane % mass()
        end if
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

     ! each servo's work, the trapezoids of its power, a part of the
     ! supply's power the theorem reads
     if (plane % bodies == RIGID_PARTS) then
        allocate(servo_power(m), servo_work(m))
        do k = 1, size(parts)
           servo_rate = flight % rate_of_work(parts(k) % name // '_servo')
           f_h = servo_rate % at(solution)
           call f_h % values(servo_power)
           servo_work(1) = 0.0_dp
           do i = 2, m
              servo_work(i) = servo_work(i - 1) + 0.5_dp * (times(i) - times(i - 1)) &
                   &        * (servo_power(i) + servo_power(i - 1))
           end do
           print '(a, a18, a, es10.2, a, es10.2, a, es10.2, a)', 'servo of ', parts(k) % name, ': largest power ', &
                & maxval(abs(servo_power)), ' W, largest work ', maxval(abs(servo_work)), ' J, at the end ', &
                & servo_work(m), ' J'
           ! the air's moment about the hinge, and its work on the turn
           f_h = air_hinge(k) % at(solution)
           call f_h % values(servo_power)
           print '(a, a18, a, es12.4, a, es12.4, a)', 'air on the hinge of ', parts(k) % name, ': at the start ', &
                & servo_power(1), ' N m, largest ', maxval(abs(servo_power)), ' N m'
           servo_rate = air_hinge(k) * hinge_rate(k)
           f_h = servo_rate % at(solution)
           call f_h % values(servo_power)
           servo_work(1) = 0.0_dp
           do i = 2, m
              servo_work(i) = servo_work(i - 1) + 0.5_dp * (times(i) - times(i - 1)) &
                   &        * (servo_power(i) + servo_power(i - 1))
           end do
           print '(a, a18, a, es10.2, a, es10.2, a)', 'air''s work on the turn of ', parts(k) % name, ': largest ', &
                & maxval(abs(servo_work)), ' J, at the end ', servo_work(m), ' J'
        end do
        deallocate(servo_power, servo_work)
     end if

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
  print '(a, a, a, es10.2, a, es10.2, a, es10.2, a)', 'the scheme''s power, ', march % name(setup), &
       & ': mean ', scheme_mean, ' W, largest ', scheme_largest, &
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
    type(continuous_field) :: control_rates(3), control_accelerations(3), drag(3), arm(3)
    type(continuous_field) :: deflection, cd, sd, part_force(3), part_moment(3)
    type(continuous_residual) :: load_laws, start_laws
    type(continuous_field)    :: lambda_load, lambda_start
    type(body_load) :: q
    type(control_pulse) :: elevator, aileron, rudder
    integer :: i, k

    t = omega % coordinate('t')
    elevator = control_pulse(setup % points('elevator'))
    aileron  = control_pulse(setup % points('aileron'))
    rudder   = control_pulse(setup % points('rudder'))
    controls(CONTROL_ELEVATOR) = elevator % value(at=t) + trim
    controls(CONTROL_AILERON)  = aileron % value(at=t)
    controls(CONTROL_RUDDER)   = rudder % value(at=t)
    controls(4)                = thrust
    control_rates(CONTROL_ELEVATOR) = elevator % rate(at=t)
    control_rates(CONTROL_AILERON)  = aileron % rate(at=t)
    control_rates(CONTROL_RUDDER)   = rudder % rate(at=t)
    control_accelerations(CONTROL_ELEVATOR) = elevator % acceleration(at=t)
    control_accelerations(CONTROL_AILERON)  = aileron % acceleration(at=t)
    control_accelerations(CONTROL_RUDDER)   = rudder % acceleration(at=t)

    ! the body, pitched at the start about its y axis, nose up for a
    ! positive pitch: a turn of -pitch about y, which carries x to z
    flight = mechanism(t)
    if (plane % bodies == RIGID_PARTS) then
       ! the airframe, and each control surface on its hinge, turned by
       ! its servo to its deflection, side times its control's
       call flight % body(omega, b, 'aircraft', frame_centre, frame_mass, frame_inertia, &
            & velocity=[setup % number('speed'), 0.0_dp, 0.0_dp])
       do k = 1, size(parts)
          call flight % body(omega, part_bodies(k), parts(k) % name, parts(k) % centre, parts(k) % mass, &
               & parts(k) % inertia, velocity=[setup % number('speed'), 0.0_dp, 0.0_dp])
          call flight % joint(omega, parts(k) % name // '_hinge', revolute(b, parts(k) % hinge, parts(k) % axis, &
               & part_bodies(k)))
          call flight % joint(omega, parts(k) % name // '_servo', hinge_driver(b, parts(k) % axis, part_bodies(k), &
               & parts(k) % side * controls(parts(k) % control), parts(k) % side * control_rates(parts(k) % control), &
               & parts(k) % side * control_accelerations(parts(k) % control)))
       end do
    else
       call flight % body(omega, b, 'aircraft', plane % centre(), plane % mass(), plane % inertia(), &
            & velocity=[setup % number('speed'), 0.0_dp, 0.0_dp])
    end if
    call flight % orient(b, cos(0.5_dp * pitch), [0.0_dp * pitch, (-1.0_dp) * sin(0.5_dp * pitch), 0.0_dp * pitch])
    ! each part pitched with the airframe about its centre and turned on
    ! its hinge by its deflection at the start
    if (plane % bodies == RIGID_PARTS) then
       do k = 1, size(parts)
          call part_start(parts(k), part_bodies(k), pitch, parts(k) % side * controls(parts(k) % control))
       end do
    end if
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
    if (plane % bodies == RIGID_PARTS) then
       ! the fuselage's drag at the aircraft's centre of mass in its
       ! reference configuration, a point of the airframe, where the load
       ! of one body places it: its moment about the airframe's centre
       q = plane % load(frame_centre, airspeed, turning, setup % number('air_density'), controls)
       speed = sqrt(airspeed(1) * airspeed(1) + airspeed(2) * airspeed(2) + airspeed(3) * airspeed(3))
       do i = 1, 3
          drag(i) = (-setup % number('air_density') / 2.0_dp * plane % body % drag_area) * speed * airspeed(i)
       end do
       arm = plane % moment_of(drag, at=plane % centre() - frame_centre)
       do i = 1, 3
          q % moment(i) = q % moment(i) + arm(i)
       end do
       ! each flap's share of the lift on its part, at the points of the
       ! reference configuration: the airframe bears the load less the
       ! shares and less their moments
       shares = plane % flap_shares(frame_centre, airspeed, turning, setup % number('air_density'), controls, parts)
       do k = 1, size(parts)
          arm = plane % moment_of(shares(k) % force, at=parts(k) % hinge - frame_centre)
          do i = 1, 3
             q % force(i)  = q % force(i) - shares(k) % force(i)
             q % moment(i) = q % moment(i) - shares(k) % moment(i) - arm(i)
          end do
       end do
    else
       q = plane % load(plane % centre(), airspeed, turning, setup % number('air_density'), controls)
    end if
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
    ! each flap's share on its part: the force F turned to the ground's
    ! axes by the airframe's C^T; its moment about the part's centre in
    ! the part's axes, R^T N - (c - h) x R^T F, R the turn by the
    ! deflection d about the hinge, R^T v = v cos d - (e x v) sin d +
    ! e (e . v)(1 - cos d); and the air's moment about the hinge, e . N
    if (plane % bodies == RIGID_PARTS) then
       do k = 1, size(parts)
          associate (e => parts(k) % axis, f => shares(k) % force, n => shares(k) % moment)
            deflection = parts(k) % side * controls(parts(k) % control)
            cd = cos(deflection)
            sd = sin(deflection)
            part_force  = turned_back(f, e, cd, sd)
            part_moment = turned_back(n, e, cd, sd)
            arm = plane % moment_of(part_force, at=parts(k) % centre - parts(k) % hinge)
            do i = 1, 3
               part_moment(i) = part_moment(i) - arm(i)
               turned(i) = axes(i, 1) * f(1) + axes(i, 2) * f(2) + axes(i, 3) * f(3)
            end do
            L = L + flight % virtual_work(omega, part_bodies(k), turned, part_moment)
            air_hinge(k) = e(1) * n(1) + e(2) * n(2) + e(3) * n(3)
            hinge_rate(k) = parts(k) % side * control_rates(parts(k) % control)
          end associate
       end do
    end if
    ! the supply W, the work of the load, an unknown of the march
    L = L + supply % lagrangian(omega, domega, flight % power)
  end subroutine state

  ! a vector of the airframe's axes in a part's, turned back by the
  ! deflection about the hinge e: v cos d - (e x v) sin d + e (e . v)(1 - cos d)
  function turned_back(v, e, cd, sd) result(w)
    type(continuous_field), intent(in) :: v(3), cd, sd
    real(dp)              , intent(in) :: e(3)
    type(continuous_field) :: w(3), ev, exv(3)
    integer :: i
    ev = e(1) * v(1) + e(2) * v(2) + e(3) * v(3)
    exv(1) = e(2) * v(3) - e(3) * v(2)
    exv(2) = e(3) * v(1) - e(1) * v(3)
    exv(3) = e(1) * v(2) - e(2) * v(1)
    do i = 1, 3
       w(i) = v(i) * cd - exv(i) * sd + (e(i) * ev) * (1.0_dp - cd)
    end do
  end function turned_back

  ! the inertia of a mass m about a point d from its centre beyond its
  ! central inertia, m (|d|^2 I - d d^T)
  pure function parallel_axes(m, d) result(j)
    real(dp), intent(in) :: m, d(3)
    real(dp) :: j(3,3)
    integer  :: i
    do i = 1, 3
       j(:, i) = -m * d * d(i)
       j(i, i) = j(i, i) + m * dot_product(d, d)
    end do
  end function parallel_axes

  ! a control part at the start: pitched with the airframe, a turn of
  ! -pitch about y about the airframe's centre, after its turn by the
  ! deflection d about its hinge, both fields of the design; its place
  ! by Rodrigues' formula, R_h r = r cos d + (e x r) sin d + e (e . r)
  ! (1 - cos d), its Euler parameters the product q_p q_h, and its
  ! velocity the airframe's, nothing turning
  subroutine part_start(part, body, pitch, deflection)
    type(control_part)    , intent(in) :: part
    type(rigid_body)      , intent(in) :: body
    type(continuous_field), intent(in) :: pitch, deflection
    type(continuous_field) :: coordinates(7), velocities(7), turned(3), cd, sd, cp, sp, eh, ep(3), eps(3)
    real(dp) :: r(3), exr(3), er
    integer  :: i
    cd = cos(deflection)
    sd = sin(deflection)
    r   = part % centre - part % hinge
    exr = [part % axis(2) * r(3) - part % axis(3) * r(2), part % axis(3) * r(1) - part % axis(1) * r(3), &
         & part % axis(1) * r(2) - part % axis(2) * r(1)]
    er  = dot_product(part % axis, r)
    do i = 1, 3
       turned(i) = r(i) * cd + exr(i) * sd + (part % axis(i) * er) * (1.0_dp - cd) &
            &    + (part % hinge(i) - frame_centre(i))
    end do
    ! the turn of -pitch about y: x' = x cos p - z sin p, z' = x sin p + z cos p
    cp = cos(pitch)
    sp = sin(pitch)
    coordinates(1) = turned(1) * cp - turned(3) * sp + (frame_centre(1) - part % centre(1))
    coordinates(2) = turned(2) + (frame_centre(2) - part % centre(2))
    coordinates(3) = turned(1) * sp + turned(3) * cp + (frame_centre(3) - part % centre(3))
    ! q = q_p q_h: q_p = (cos(p/2), (0, -sin(p/2), 0)), q_h = (cos(d/2), e sin(d/2))
    eh = cos(0.5_dp * deflection)
    do i = 1, 3
       eps(i) = part % axis(i) * sin(0.5_dp * deflection)
    end do
    ep = [0.0_dp * pitch, (-1.0_dp) * sin(0.5_dp * pitch), 0.0_dp * pitch]
    coordinates(4) = cos(0.5_dp * pitch) * eh - ep(2) * eps(2)
    coordinates(5) = cos(0.5_dp * pitch) * eps(1) + ep(2) * eps(3)
    coordinates(6) = cos(0.5_dp * pitch) * eps(2) + eh * ep(2)
    coordinates(7) = cos(0.5_dp * pitch) * eps(3) - ep(2) * eps(1)
    velocities(1) = 0.0_dp * pitch + setup % number('speed')
    do i = 2, 7
       velocities(i) = 0.0_dp * pitch
    end do
    call flight % resume(body, coordinates, velocities)
  end subroutine part_start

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
