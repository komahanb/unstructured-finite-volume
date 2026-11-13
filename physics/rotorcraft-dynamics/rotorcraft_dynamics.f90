!=====================================================================!
! THE DYNAMICS OF A FOUR-BLADED ROTOR
!
! Consider changing the material thickness along a rotor blade. Its
! mass, resistance to deformation and capacity to carry load change
! together. To choose a thickness distribution, we need the blade's
! motion, the stresses it experiences whilst in motion, and their
! dependence on that distribution. We shall use the same rotor to
! examine these questions with a model chosen for each blade, then
! allow the beam blades to share their thicknesses or vary them
! separately.
!
! The rotor is the case of komahanb/rotorcraft-optimization
! (dissertation, section 5.4). With rigid blades it has 26 bodies and
! the 34 joints of collective.py, longitudinal_cyclic.py and
! lateral_cyclic.py, with a 35th joint, the rotating scissors. The hub
! turns at 109.12 rad/s about z. Three push rods move the lower
! swashplate along z by a sin(w t), w a quarter of the hub's rate.
! The upper swashplate hinges about z on the lower one; the scissors
! turns it with the hub. Through the lower and upper pitch links and
! the blade caps, this motion sets the pitch of the blades. The base
! plate is fixed, the sphere slides along the shaft's axis, and two
! horns hinge the lower swashplate to the base plate. The bodies
! begin at the velocities the drivers' rates require
! (multibody_dynamics, joint), the push rods' a w along z where
! rotor_bodies.txt states them at rest.
!
! Each blade extends along its cap's azimuth, 0, 90, 180 or 270
! degrees, with span 1.56 from radius 0.44 and chord 0.121. The
! material has density = 2500, modulus = 70e9 and poisson = 0.3.
! The setup key blades gives four models in that azimuth order:
! 'rigid', 'beam', 'plate' or 'solid'.
! If blades is not given, blade chooses the model of all four, as
! before. The flexible blades of one run are of one kind and share
! one manifold, of the dimension of their kind, since discrete
! Lagrangians are summed on the points of one manifold.
!
! To locate a blade's deformation, we need both an instant and a
! place in the blade. With any flexible blade present, omega is time
! x the blade's region: the span for a beam, the span x the chord for
! a plate, and the span x the chord x the thickness for a solid, with
! the design coordinates added when strips > 0. Each law is its
! elastic body's (operation_elasticity), written once: the beam's
! stretch, two bendings and twist, the plate's membrane of Green's
! strain with Kirchhoff's bending, and the solid of St Venant and
! Kirchhoff. method chooses the mesh independently of the law. By
! finite_element, a beam reads the span's points (Hermite's cubic), a
! plate the corners of the region's quadrangles (the vertex jets of
! Bogner, Fox and Schmit), and a solid the nodes of degree p of its
! hexahedra. By isogeometric, each reads a patch of degree p over its
! region. Each flexible blade is fixed at its root in its cap's axes.
! A rigid blade is a rigid body on the same omega, with the plate's
! mass and inertia at thickness(1). Its unknowns depend on time
! alone, and rigid_link joins it to its cap through cap_blade_<deg>,
! just as when all four blades are rigid. Only the flexible blades
! contribute fields over their regions and root conditions. With all
! blades rigid, omega is time alone. The bodies' kinetic energy in their velocities less
! their potential energy gives their equations of motion, and every
! joint condition is stated at its three levels, the positions, the
! velocities and the accelerations, each with a multiplier of its own;
! the beams add kinetic energy less strain and potential energies over
! the span. Each body, each flexible blade and each joint is a
! Lagrangian of its own (multibody_dynamics), the rotor's Lagrangian
! is their sum, and its laws are its stationarity in their
! multipliers. The initial data and the beams' root conditions
! complete the problem.
!
! Now let the beam thickness vary from one strip of the span to the
! next. With each_blade = .false., the design coordinates h1 through
! h<strips> give one distribution shared by every beam. With
! each_blade = .true., each beam has its own coordinates h<deg>_<k>,
! named by strip: for example, h90_1 through h270_8 for eight strips
! on the beams at 90, 180 and 270 degrees. Strip k of every beam
! begins at thickness(k). Without strips, every beam has the uniform
! thickness(1). The rigid blades keep their constant thickness and
! mass throughout the design calculation.
!
! To measure the cost of these thicknesses, mass integrates the
! beams' mass over the revolutions, in kg s; the rigid blades' mass
! is not counted. To measure their stress, ks is the smooth maximum
! (operation_field, maximum) of the failure index, the von Mises
! function, the square of the von Mises stress over the yield, over
! ks_bound^2, as TACS states it: at most one where the stress is
! within its bound. It is taken over all the beams, the corners and
! the middles of the long sides of their sections, and the
! revolutions, as a mean of the exponentials over them, so that it is
! at most the largest index and tends to it as ks_weight grows; the
! report prints that largest, at the nodes, beside it. With
! each_blade, blade_ks also gives each beam's own smooth maximum, in
! the order of flexible.
!
! We can first hold the thicknesses at their setup values and ask
! how these quantities change with each design coordinate. The
! expansion of the motion gives their derivatives. For a reverse
! sweep, every law is paired with its multiplier and ks is the
! objective; the multiplier kappa of the conditions fixing the
! thicknesses gives -kappa as the derivative of ks. This objective
! remains the smooth maximum over all beams with each_blade: a sum
! of smooth maxima is not a functional the library forms. The
! derivatives of each blade_ks are read from the expansion.
!
! To find thicknesses of least mass, optimize releases those fixed
! values and makes mass the objective. With shared strips, ks must
! be at most one. With each_blade, each beam's blade_ks must be at
! most one, and mu_ks has one component per beam. Every
! strip lies within bounds; smoothness limits the difference
! between adjacent strips of the same blade. Several scenarios
! retain one set of design coordinates: each scenario has its own
! motion and stress bounds, while the first states mass and the
! inequalities on thickness alone (minimize_together).
!
! THE SETUP, rotorcraft.nml:
!
!      blade        'rigid', 'beam', 'plate' or 'solid' for all
!                   blades if blades is not given
!      blades       four models at 0, 90, 180 and 270 degrees, of one
!                   flexible kind; omitted, every blade takes blade
!      method       of the flexible blades' mesh, 'finite_element'
!                   (by default) or 'isogeometric'
!      degree       of the shape functions; 0, 3 for a beam and a
!                   plate and 2 for a solid
!      chord_cells  of a plate's or a solid's chord, 2
!      thickness_cells of a solid's thickness, 1
!      scenario     collective, longitudinal or lateral: the push
!                   rods' amplitudes, 0.05 each, or 0.025, 0.025 and
!                   0.05, or 0.025, 0.05 and 0.025 at 90, 180 and 270
!                   degrees; several listed, each is stated on a
!                   manifold of its own and marched in turn
!      thickness    thickness(1) for a rigid blade or a beam without
!                   strips; with strips, thickness(k) initializes
!                   strip k of every beam
!      revolutions  of the hub
!      steps        per revolution
!      meshes       the directory of the bodies' surface meshes, the
!                   case's data/mesh; none, no drawing
!      every        the stride of the instants drawn
!      span_points  of a flexible blade along its span; by
!                   isogeometric, its span_points - 1 spans
!      strips       of each beam's span, each thickness a design
!                   coordinate; 0, thickness(1) throughout
!      each_blade   .false. by default: shared strips; .true., each
!                   beam's own strips and reported blade_ks, with
!                   optimize bounding each blade_ks separately
!      yield        the yield stress, 350e6
!      ks_weight    the weight of the smooth maximum of the failure
!                   index, 100
!      sensitivities with strips, the functions' derivatives along each
!                   thickness (.true.), or the functions alone
!      optimize     with strips, find the least mass under the stress,
!                   thickness and smoothness bounds (.false. by default)
!      ks_bound     the bound of the von Mises ratio, 0.25: the failure
!                   index is the ratio's square over its square, and
!                   its smooth maximum is at most one in each scenario
!      bounds       the least and the greatest thickness, 0.01 and 0.02
!      smoothness   the largest difference of adjacent strips of the
!                   same blade, 1e-3
!      order        of the backward differences of the march, 1 or 2
!                   (2), from one step of bdf(1)
!      blocks       'steps', each step a block solved alone (by
!                   default); or 'revolutions', each revolution a
!                   block, its instants divided among the images
!                   where there are several and the blades are rigid;
!                   with beam blades a block of the sweeps is a
!                   moment's whole line, factorised dense, 4.1 GB an
!                   instant at 9 span points
!      lagrangian   the statement of each scenario, its Lagrangian
!                   or its residual, written as a formula, one
!                   equation a line, to rotor_lagrangian.txt
!                   (.true.), or not (.false.)
!      monitors     the monitored quantities of each scenario
!                   (rotorcraft_monitors): the shaft's torque, power
!                   and force, the airframe's force, the drivers'
!                   power, the defects of the principle of virtual
!                   work, each pitch link's and each servo's force,
!                   the least and the greatest over the instants with
!                   the hub's angle at each, and the mean (.true.), or
!                   not (.false.)
!
! We can check the motion first with all blades rigid. At 360 steps
! of bdf(2), from one step of bdf(1), the energy is 4.99432169e5 J
! initially, 287.675 J above that of the table's rates because of the
! motion the push rods' rates require. At the end of a revolution it
! is 4.99120676e5; the hub's angle holds to 5.6e-17 at every instant
! printed. Only the drivers change the energy: the power of the
! reactions is -lambda dc/dt, other than zero for the drivers' alone
! (multibody_dynamics, mechanism), and the report gives their work to
! each instant by the trapezoid rule. The energy less its first value
! and that work differ by the error of the march and of the rule,
!
!      steps   E(T) - E(0)   the drivers' work   the difference
!       36     -5.690e+02      -3.0875e+02         -2.603e+02
!       72     -3.727e+02      -3.0895e+02         -6.376e+01
!      144     -3.247e+02      -3.0900e+02         -1.568e+01
!      288     -3.129e+02      -3.0901e+02         -3.881e+00
!      360     -3.115e+02      -3.0902e+02         -2.479e+00
!
! in J, falling at the second order, ratios 4.08, 4.07 and 4.04 on
! halving the step; extrapolated in its square from 288 and 360
! steps, the energy falls by 309.00 J over the revolution and the
! drivers do -309.02 J of work. The drivers' work is that to 0.09
! per cent at 36 steps: every level of the conditions is met at every
! instant, the drivers' reactions are loads from the first step on,
! and the difference is the march's dissipation of the energy. At 360
! steps it is -2.455 J at 30 degrees and -2.479 J at the end: the step
! of bdf(1) that begins the march makes nearly all of it. Under bdf(1)
! throughout the difference is -4.623e3 J at 36 steps and -573.3 J at
! 360, of the first order.
!
! The joints are an incidence of the bodies, as the faces of a mesh
! are of its cells (multibody_dynamics, mechanism): a joint of two
! bodies gives them equal and opposite forces, and the joints to the
! frame alone carry the external force. At every instant the forces of
! each joint of two bodies sum to zero exactly, and the bodies'
! momentum's rate less gravity is the frame's force, at most 1.095e4
! N, to 6.1e-15 of it at 36 steps, 5.9e-15 at 72 and 8.4e-15 at 360,
! the momentum's rate that of the bodies' accelerations. Without the
! scissors, as in TACS, the upper swashplate's turn is free, held to
! the hub by the pitch links alone as they tilt. Its lag after a
! revolution was the march's error in its rate, measured before the
! scissors and with the conditions' accelerations alone stated: 64.4
! degrees at 36 steps of bdf(1), 10.1 at 360, 8.60 at 36 steps of
! bdf(2) and 2.14 at 72, with pitch-link tilts of 43.3, 6.1, 5.09 and
! 0.77 degrees.
!
! What the assembly carries is monitored (rotorcraft_monitors), each
! quantity a field of time read from the reactions of the joints: the
! shaft's torque, power and force, the airframe's force, each pitch
! link's force along its axis and each servo's. The principle of
! virtual work certifies them at each instant (multibody_dynamics,
! defect): every level of the conditions is met there, and what the
! march leaves is the departure of the computed rates q_t and v_t
! from the velocities and accelerations the laws state, which the
! conditions' multipliers mu and nu correct; the defects are the
! reactions' work on it, zero for an exact motion. With all blades
! rigid at 360 steps of bdf(2), the shaft torque runs from -96.94 N m
! at 129 degrees to 43.51 N m at the end, its mean -54.84; at 36, 72,
! 144 and 288 steps its least and greatest are those to 2e-5 and its
! mean -53.45, -54.22, -54.60 and -54.80, and under bdf(1) at 36 steps
! its least and greatest are those to 1e-4. The defect on the rates
! is largest at the second instant, after the step of bdf(1): -8.28e6,
! -4.15e6, -2.08e6, -1.04e6 and -8.30e5 W at 36, 72, 144, 288 and 360
! steps, falling at the first order, and its mean -3.30e5, -7.05e4,
! -1.60e4, -3.81e3 and -2.41e3 W at the second; that on the
! accelerations is at most 9.23e7, 2.33e7, 5.83e6, 1.46e6 and 9.33e5
! W/s, at the second. Under bdf(1) the mean defect on the rates is
! -8.01e6 W at 36 steps and -8.27e5 at 360, of the first order. The
! pitch links are in compression, -1045 N on the mean and -1615 N at
! the end of the revolution; the servos at 90 and 270 degrees carry
! 1514 N at the first instant and -809 N at the end, that at 180
! degrees less than 12 N. The translation of every body balances to
! 1e-10 N.
!
! With all four blades as beams, the solve eliminates the rows that
! tie copies of unknowns of time alone, then solves the remaining
! rows directly. The blades begin in their equilibrium in the turning
! hub (multibody_dynamics, beam): at the first instant the tip of the
! blade at zero degrees has moved by 7.66025e-4 along the span, where
! the static stretch, the span integral of centrifugal stress
! rho w^2 (R^2 - r^2)/2 over modulus, is 7.6583e-4, and by -6.94414e-4
! along the thickness, its sag under gravity. At 30 degrees it is at
! 7.66022e-4 along the span at 72, 144 and 288 steps alike, and at
! -6.03e-6, -5.97e-6 and -5.96e-6 along the chord. Begun unstretched
! (21be6d9) the blades rang at their first axial frequency,
! sqrt(E/rho)/(4 L) = 848 Hz, 49 periods a revolution, the stretch at
! 30 degrees 7.71539e-4, 7.78121e-4 and 7.93722e-4 at the same steps,
! damped by bdf(2) the less as the step fell; with the conditions'
! accelerations alone stated (c88e810) the chord displacement was
! -2.137e-3, the drift of the root's conditions.
!
! For these four beams with shared strips, at 144 steps, 5 span
! points and eight strips at 2 cm, mass is 2.1737794328870783 kg s,
! TACS's 2.173779432887122. At ks_weight = 100, ks is
! 0.40137793947384537, measured on one image, and the largest failure
! index at the nodes 0.44157761899982023; at 72 and 288 steps
! 0.40137788014984394 and 0.40137798136899394, the largest 0.44154 and
! 0.44159. The stress of the turning blade is its centrifugal stress,
! 0.162 of the yield at the root at every uniform thickness, its
! square there 0.0262 and its failure index 0.42, with the bending of
! its sag beside it; begun unstretched (21be6d9) the largest was
! 0.70035, the excess the blades' ringing. On a coarser march, 6
! steps, 3 span points and two strips at 2 cm, ks is
! 0.39533104164054778 and its largest 0.42895268426378702; its
! derivative along the root strip is -25.343997674624678 by the
! expansion: thinning that strip leaves it carrying the outer strip's
! load. The reverse sweep agrees to 1.7e-12 along the root strip and
! 3.1e-12 along the other. Central differences with steps 5e-6, 1e-5
! and 2e-5 miss it by their own error, 2.395e-6, 9.581e-6 and
! 3.832e-5, extrapolated in the step's second and fourth powers to
! within 8.5e-11.
!
! At 144 steps and 5 span points, the design question has a simple
! answer. From eight shared strips at 2 cm, with ks_bound = 0.25, ks
! is below one at the uniform thicknesses of 2 and 1 cm, 0.40138 and
! 0.39640. optimize finds every strip at its bound of 1 cm in two
! iterations: mass is 1.0868897164435392 kg s, mu_ks is zero and each
! strip's bound has multiplier 13.586121455544628, its mass
! derivative, 4 rho c (L/8) 2 pi/w = 13.5861.
! At 36 steps of bdf(1) without the scissors, the smooth maximum was
! 1.676 at 2 cm, from the upper swashplate's lag; the least mass under
! the bound 1.25 in its place left the root strip at 1.02 cm.
!
! Suppose instead that the blade at zero degrees is rigid and the
! other three are beams, each with its own strips. The following
! measurements use coarse marches of bdf(2), from one step of
! bdf(1), with strips initially at 2 cm. Their loads are those of the
! motion: every level of the conditions is met from the first step,
! where with their accelerations alone stated (c88e810) the stress at
! 12 steps was near 200 times its value.
!
! With blades = 'rigid', 'beam', 'beam', 'beam' and
! each_blade = .true., at 6 steps, 3 span points and two strips, there
! are six design coordinates. The beams' mass is 1.6303345746653486
! kg s, three quarters of the four beams' 2.1737794328871329. Over the
! three beams ks is 0.39534695181098478; blade_ks at 90, 180 and 270
! degrees is 0.39530342427395915, 0.39538707624027675 and
! 0.39535017919657234, beside their largest indices 0.42866, 0.42830
! and 0.42859: a mean over the components and the measure, the smooth
! maximum of three like blades is that of one. The derivatives of ks
! by the expansion and the reverse sweep agree to 1.3e-13 relative
! along all six strips. Each blade_ks has derivative at most 4.1e-12
! in magnitude along another blade's strip, 1.6e-13 of its own: the
! hub and swashplates are driven, so one blade's thickness does not
! change another blade's motion.
!
! With optimize and ks_bound = 0.25, at 12 steps, 5 span points and
! eight strips, the same mixed rotor reaches every strip's bound of 1
! cm in two iterations: the beams' mass is 8.1516728733267363e-1 kg s,
! each blade_ks 0.396 against one and every component of mu_ks zero.
! At ks_bound = 0.16 each stress bound is active. At the five design
! iterates the three blade_ks values are above one by up to 3.32e-2,
! below it by up to 3.06e-2, then above it by up to 7.40e-4, 3.96e-7
! and 1.14e-13. In azimuth order the root strips are 1.00883747e-2,
! 1.00887762e-2 and 1.00887036e-2 m; every other strip is at 1 cm.
! The components of mu_ks are 1.4940025029787377e-2,
! 1.4946849862574546e-2 and 1.4942435510364695e-2, and the beams' mass
! is 8.1607027003710064e-1 kg s. The largest indices are 1.0432,
! 1.0421 and 1.0429: the peak exceeds the bound by 4.3 per cent at
! this weight, the gap of the mean that a larger ks_weight closes.
!
! To read these results, the title names the models in azimuth order
! when they differ, for example 'rigid, beam, beam, beam blades'.
! The motion report gives the rigid bodies' energy and the hub's angle.
! With beams, it adds the first beam's tip and its azimuth, and reports
! mass and ks, and with each_blade each blade_ks. The derivative
! table includes every design coordinate; with each_blade its name
! is the first column, followed by the mass derivative, the ks
! derivatives by expansion and reverse sweep, and each blade_ks
! derivative by expansion in azimuth order. The optimized report
! gives every thickness found and every component of mu_ks.
!
! The drawing lets us compare these thickness distributions with
! their motion. The table's rigid bodies use their surface meshes;
! a rigid blade uses a box at thickness(1), moved with the body.
! Each beam uses a box whose points move with their beam sections,
! with deflection stored as a vector at each point. The files are
! rotor_<instant>.vtu and rotor.pvd for ParaView, or
! rotor_<scenario>_... for several scenarios. With meshes and
! optimize, the initial design is marched, reported and drawn first
! as rotor_initial_*, then the design found as rotor_optimized_*.
! Each beam is drawn at the thicknesses found for its own strips
! with each_blade. This was also checked for the mixed rotor: both
! drawings contain the rigid blade's box and each beam's box.
! README.md gives the run and drawing instructions.
!
! With lagrangian, the statement is written as a formula before its
! march, one equation a line: the residual R where no law is paired,
! the Lagrangian L where the laws are paired with their multipliers.
! The all-rigid rotor is a residual of 1068 laws, the rows of its 182
! coordinates, of their velocities and of their accelerations, and
! its 174 conditions at their three levels, and 712 initial data for
! its 26 bodies: 1781 lines of 1.99 MB. The four beams with eight
! shared strips and sensitivities are a Lagrangian, ks and the
! pairings of every body, elastic part and joint, of the initial data
! and of the design, each equation times its multiplier's component:
! 6341 lines of 5.3 MB. The tree is not written.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

program rotorcraft_dynamics

  use util_precision    , only : dp
  use util_verbosity    , only : set_verbosity
  use operation_manifold, only : continuous_manifold, discrete_manifold, interval, region, points, parameter
  use operation_expansion, only : expansion
  use operation_field   , only : continuous_field, discrete_field, integral, maximum, heaviside, &
       &                         operator(+), operator(-), operator(*)
  use operation_lagrangian, only : continuous_residual, discrete_residual, continuous_lagrangian, &
       &                           discrete_lagrangian, operator(+), operator(*), minimize_together
  use operation_family  , only : family, dirk, bdf, chain
  use operation_elasticity  , only : elastic_body, elastic_beam, elastic_plate, elastic_solid, &
       &                             BODY_BEAM, BODY_PLATE, BODY_SOLID
  use shelf                 , only : body_mesh
  use multibody_dynamics, only : rigid_body, mechanism, body_table, surface, spherical, revolute, &
       &                         cylindrical, fixed, rigid_link, revolute_driver, motion_driver, scissors
  use rotorcraft_monitors, only : monitored, rotor_monitors
  use view_bdf_loader   , only : bdf_surface
  use view_residual     , only : formula, tree
  use operation_newton      , only : newton
  use operation_elimination , only : elimination
  use operation_dense_direct, only : dense_direct
  use operation_gmres       , only : gmres
  use operation_gauss_seidel, only : gauss_seidel
  use operation_minimization, only : discrete_minimizer

  implicit none

  real(dp), parameter :: pi = acos(-1.0_dp), speed = 109.12_dp
  real(dp), parameter :: ex(3) = [1.0_dp, 0.0_dp, 0.0_dp], ey(3) = [0.0_dp, 1.0_dp, 0.0_dp], &
       &                 ez(3) = [0.0_dp, 0.0_dp, 1.0_dp], origin(3) = 0.0_dp
  real(dp), parameter :: density = 2500.0_dp, root = 0.44_dp, tip = 2.0_dp, chord = 0.121_dp, height = 0.9_dp
  real(dp), parameter :: modulus = 70.0e9_dp, poisson = 0.3_dp

  ! the setup
  character(len=16)  :: blade = 'rigid', blades(4) = '', scenario(3) = [character(len=16) :: 'collective', '', '']
  character(len=16)  :: blocks = 'steps'
  character(len=256) :: meshes = ''
  real(dp)           :: thickness(48) = 0.02_dp, yield = 350.0e6_dp, ks_weight = 100.0_dp
  real(dp)           :: ks_bound = 0.25_dp, bounds(2) = [0.01_dp, 0.02_dp], smoothness = 1.0e-3_dp
  integer            :: revolutions = 1, steps = 360, every = 10, span_points = 9, strips = 0, order = 2
  character(len=16)  :: method = 'finite_element'
  integer            :: degree = 0, chord_cells = 2, thickness_cells = 1
  logical            :: sensitivities = .true., optimize = .false., lagrangian = .false., each_blade = .false.
  logical            :: monitors = .true.
  namelist /setup/ blade, blades, scenario, thickness, revolutions, steps, meshes, every, span_points, strips, &
       & yield, ks_weight, sensitivities, optimize, ks_bound, bounds, smoothness, order, lagrangian, each_blade, &
       & monitors, blocks, method, degree, chord_cells, thickness_cells

  type(discrete_manifold) :: omega_h
  type(discrete_residual)   :: R_h(size(scenario))
  type(discrete_lagrangian) :: L_h(size(scenario))
  type(discrete_field)    :: estimates(size(scenario)), solutions(size(scenario))
  type(mechanism)         :: rotors(size(scenario))
  type(continuous_field)  :: masses(size(scenario)), kss(size(scenario)), blade_kss(4, size(scenario))
  integer, allocatable :: flexible(:)
  character(len=8), allocatable :: designs(:)
  character(len=:), allocatable :: models
  integer :: unit, j, ns, num_instants, np, sets, k, tip_point
  logical :: optimizing, continued
  type(discrete_minimizer) :: M_h
  type(newton)             :: block_minimizer
  logical                  :: lagrangian_stated

  open(newunit=unit, file='rotorcraft.nml', status='old', action='read')
  read(unit, nml=setup)
  close(unit)

  ! Choose the models at 0, 90, 180 and 270 degrees. With blades
  ! omitted, blade retains its choice for all four. flexible lists the
  ! beams in azimuth order; models names the choice in the run's titles.
  if (all(len_trim(blades) == 0)) blades = blade
  do k = 1, 4
     if (all(trim(blades(k)) /= [character(len=5) :: 'rigid', 'beam', 'plate', 'solid'])) &
          & error stop 'rotorcraft_dynamics: the blade model is rigid, beam, plate or solid'
  end do
  if (trim(blocks) /= 'steps' .and. trim(blocks) /= 'revolutions') &
       & error stop 'rotorcraft_dynamics: the blocks of the march are steps or revolutions'
  flexible = pack([(k, k = 1, 4)], blades /= 'rigid')
  ! the flexible blades share one manifold, of the dimension of their
  ! kind; a solid's thickness is its region's, which the strips do
  ! not design
  if (size(flexible) > 0) then
     if (any(blades(flexible) /= blades(flexible(1)))) &
          & error stop 'rotorcraft_dynamics: flexible blades of different kinds lie on manifolds of different &
          &dimensions, and discrete Lagrangians are summed on the points of one manifold'
     if (trim(blades(flexible(1))) == 'solid' .and. strips > 0) &
          & error stop 'rotorcraft_dynamics: the strips design the thickness of a beam or a plate; a solid''s &
          &thickness is its region''s'
  end if
  models   = trim(blades(1))
  if (any(blades /= blades(1))) models = trim(blades(1)) // ', ' // trim(blades(2)) // ', ' // trim(blades(3)) &
       & // ', ' // trim(blades(4))

  ! To vary thickness, give every beam the shared h1..h<strips>, or
  ! with each_blade give each beam its own h<deg>_<k> through strip.
  ! designs orders the strips from root to tip, then the beams by
  ! azimuth. Rigid blades add no design coordinates.
  sets = 1
  if (each_blade) sets = size(flexible)
  allocate(designs(0))
  if (strips > 0 .and. size(flexible) > 0) then
     if (each_blade) then
        designs = [((strip(flexible(j), k), k = 1, strips), j = 1, sets)]
     else
        designs = [(numbered('h', k), k = 1, strips)]
     end if
  end if

  ! the scenarios listed, each on a manifold of its own
  ns = count(len_trim(scenario) > 0)
  if (ns == 0) error stop 'rotorcraft_dynamics: the setup lists a scenario at least'
  num_instants = revolutions * steps + 1
  np = 1
  tip_point = 1
  optimizing = strips > 0 .and. optimize .and. size(flexible) > 0

  ! the convergence of every solve and of the design's iteration
  ! printed by image 1
  if (this_image() == 1) call set_verbosity(1)

  ! THE MINIMIZER M_h, paired with each L_h once L_h is stated
  ! (operation_minimization).
  ! Each block of instants is solved by Newton's method to 1e-13.
  ! The chord method reuses the first jacobian of a block for every
  ! Newton step of that block.
  ! Each step is a block by default (blocks = 'steps').
  ! Its Newton step first eliminates the tying rows.
  ! A tying row fixes one unknown from unknowns before it: by the
  ! history, by the relations of the time scheme, or as a copy.
  ! A dense LU solve gives the remaining unknowns.
  ! For blades on cells, the rows mix positions, rotations and
  ! reactions, of different units.
  ! The LU solve then scales the rows, then the columns, to a largest
  ! entry of one (equilibrated).
  ! Each step starts from the history's Taylor extrapolation (continued).
  !
  ! With blocks = 'revolutions', each revolution is a block.
  ! GMRES solves its linear system, preconditioned by one Gauss-Seidel
  ! sweep (operation_gauss_seidel).
  ! The sweep relaxes the instants in the order they read each other.
  ! Each instant then meets its rows from the instants before it.
  ! On one image, GMRES takes one direction.
  ! Over several images, with rigid blades, the instants of a
  ! revolution are divided among the images (operation_lagrangian).
  ! Each image sweeps its own instants, every image at once.
  ! GMRES then takes at most as many directions as there are images.
  ! With beam blades a block of the sweep is the whole line at one moment.
  ! Its dense factors take the square of the moment's unknowns.
  ! At 9 span points a moment has 22608 unknowns, 4.1 GB an instant.
  ! A revolution starts from the program's estimate, the rigid rotation.
  ! The history's Taylor extrapolation estimates a step, not a revolution.
  continued = trim(blocks) == 'steps'
  if (continued) then
     block_minimizer = newton(elimination(dense_direct(equilibrated=size(flexible) > 0)), tolerance=1.0e-13_dp, &
          &                   chord=.true.)
  else
     block_minimizer = newton(gmres(gauss_seidel(1), restart=60, tolerance=1.0e-10_dp), tolerance=1.0e-13_dp, &
          &                   chord=.true.)
  end if

  ! to optimize with the bodies drawn, the initial design marched,
  ! reported and drawn first, beside the design found
  if (optimizing .and. len_trim(meshes) > 0) then
     do j = 1, ns
        call stated(scenario(j), j == 1, R_h(j), L_h(j), lagrangian_stated, estimates(j), rotors(j), masses(j), &
             & kss(j), blade_kss(:, j), omega_h, initial=.true.)
        if (this_image() == 1) print '(a, a, a, a, a)', 'the march of the rotor, ', models, ' blades, ', &
             & trim(scenario(j)), ', the initial design'
        M_h = discrete_minimizer(R_h(j), block_minimizer)
        call R_h(j) % minimize(estimates(j), solutions(j), continued=continued, by=M_h)
        call reported(scenario(j), ns == 1, rotors(j), masses(j), kss(j), blade_kss(:, j), solutions(j), 'initial')
     end do
  end if
  do j = 1, ns
     call stated(scenario(j), j == 1, R_h(j), L_h(j), lagrangian_stated, estimates(j), rotors(j), masses(j), &
          & kss(j), blade_kss(:, j), omega_h)
  end do

  ! the minimizer of every block: the march over the blocks, and the
  ! minimizer of a block, of the Lagrangian or of the residual stated
  if (lagrangian_stated) then
     M_h = discrete_minimizer(L_h(1), block_minimizer)
  else
     M_h = discrete_minimizer(R_h(1), block_minimizer)
  end if
  if (this_image() == 1) print '(a)', tree(M_h)

  ! each marched in turn; to optimize, the one design of them all
  if (optimizing) then
     if (this_image() == 1) print '(*(a))', 'the design of the rotor, ', models, ' blades, of the scenarios', &
          & (' ' // trim(scenario(j)), j = 1, ns)
     call minimize_together(L_h(1:ns), estimates(1:ns), solutions(1:ns), continued=continued, by=M_h)
     do j = 1, ns
        call reported(scenario(j), ns == 1, rotors(j), masses(j), kss(j), blade_kss(:, j), solutions(j), 'optimized')
     end do
  else
     do j = 1, ns
        if (this_image() == 1) print '(a, a, a, a)', 'the march of the rotor, ', models, ' blades, ', &
             & trim(scenario(j))
        if (lagrangian_stated) then
           call L_h(j) % minimize(estimates(j), solutions(j), continued=continued, by=M_h)
        else
           call R_h(j) % minimize(estimates(j), solutions(j), continued=continued, by=M_h)
        end if
     end do
     do j = 1, ns
        call reported(scenario(j), ns == 1, rotors(j), masses(j), kss(j), blade_kss(:, j), solutions(j))
     end do
  end if

contains

  !===================================================================!
  ! ONE SCENARIO STATED on a manifold of its own: the revolutions, the
  ! bodies, the blades and the joints with the push rods' amplitudes of
  ! the scenario, the functions, the statement discretized and the
  ! estimate. The statement is a Lagrangian, L_h, where the laws are
  ! paired with their multipliers, for the sensitivities or the
  ! optimization of strips of beams, and a residual, R_h, otherwise;
  ! lagrangian_stated tells which. To optimize, every scenario bounds
  ! ks, or with each_blade each blade_ks; the first states mass and the
  ! inequalities on the thicknesses alone. initial requests a march at
  ! the setup's thicknesses so that its motion can be compared with the
  ! design found.
  !===================================================================!

  subroutine stated(name, first, R_h, L_h, lagrangian_stated, estimate, rotor, mass, ks, blade_ks, omega_h, initial)

    character(len=*)       , intent(in)  :: name
    logical                , intent(in)  :: first
    type(discrete_residual), intent(out) :: R_h
    type(discrete_lagrangian), intent(out) :: L_h
    logical                , intent(out) :: lagrangian_stated
    type(discrete_field)   , intent(out) :: estimate
    type(mechanism)        , intent(out) :: rotor
    type(continuous_field) , intent(out) :: mass, ks, blade_ks(4)
    type(discrete_manifold), intent(out) :: omega_h
    logical                , intent(in), optional :: initial

    type(continuous_manifold) :: omega, domega, left
    type(region)              :: area
    type(body_mesh)           :: blade_mesh
    real(dp)                  :: root_corner(3), tip_corner(3), corner(3), nearest
    real(dp), allocatable     :: place(:)
    integer                   :: cells(3), p, body, ni
    character(len=:), allocatable :: kind
    type(continuous_field), allocatable :: extra(:)
    type(continuous_field)    :: y, z, along(4), level
    type(continuous_field)    :: t, x, motion, h(4), lambda, nu, kappa, mu_ks, mu_bounds, mu_smooth, mass_density
    type(continuous_field), allocatable :: stresses(:), thicknesses(:), limits(:), bounded(:)
    type(continuous_residual)   :: r, g, b, d, stressed, within, smooth, residual
    type(continuous_lagrangian) :: L, motion_lagrangian
    type(chain)               :: march
    type(body_table)          :: table
    type(rigid_body), allocatable :: part(:)
    type(rigid_body)          :: rigid(4)
    type(elastic_body)        :: elastic_blades(4)
    real(dp)                  :: amplitude(3)
    type(points)              :: instants
    character(len=:), allocatable :: file
    integer :: k, s, o, lower, upper, cap, rod, unit
    logical :: marched

    marched = .false.
    if (present(initial)) marched = initial
    lagrangian_stated = .false.

    select case (trim(name))
    case ('collective');   amplitude = [0.05_dp, 0.05_dp, 0.05_dp]
    case ('longitudinal'); amplitude = [0.025_dp, 0.025_dp, 0.05_dp]
    case ('lateral');      amplitude = [0.025_dp, 0.05_dp, 0.025_dp]
    case default
       error stop 'rotorcraft_dynamics: the scenario is collective, longitudinal or lateral'
    end select

    ! A flexible blade's motion needs an instant and a place in its
    ! space: along its span for a beam, over its span and chord for a
    ! plate, and through its thickness too for a solid, in the axes of
    ! its cap, x from its root, y across the chord from its middle and
    ! z across the thickness from its middle. With any flexible blade,
    ! omega is time x that space, with design coordinates for the
    ! strips; otherwise it is time alone. The rigid bodies retain
    ! unknowns of time alone on this same manifold. The space is
    ! discretized by the method of the setup: the elements of degree 3
    ! of the vertex jets for a beam and a plate (Hermite's cubic,
    ! Bogner, Fox and Schmit's) and the values of the degree for a
    ! solid (2), or a patch of splines of the degree (3 for a beam and
    ! a plate, 2 for a solid), span_points - 1 spans along the span,
    ! chord_cells across the chord and thickness_cells through the
    ! thickness.
    instants = points(num_instants)

    if (size(flexible) == 0) then
       omega   = continuous_manifold(time=interval(0.0_dp, revolutions * 2.0_dp * pi / speed))
       omega_h = omega % discretize(time=instants)
    else
       kind  = trim(blades(flexible(1)))
       p     = degree
       if (p == 0) p = merge(2, 3, kind == 'solid')
       root_corner = [0.0_dp, -chord / 2.0_dp, -thickness(1) / 2.0_dp]
       tip_corner  = [tip - root, chord / 2.0_dp, thickness(1) / 2.0_dp]
       cells = [span_points - 1, chord_cells, thickness_cells]
       body = merge(BODY_BEAM, merge(BODY_PLATE, BODY_SOLID, kind == 'plate'), kind == 'beam')
       if (body == BODY_BEAM) then
          area = region(interval(0.0_dp, tip - root))
       else
          area = region('blade')
       end if
       ! the blade's mesh by the method, its points and its shape
       ! functions, C0 for a solid and C1 for a beam and a plate
       ! (body_mesh, the shelf)
       blade_mesh = body_mesh(method, body, root_corner(1:body), tip_corner(1:body), p, cells(1:body))
       if (strips > 0) then
          ! Repeat thickness(k) for strip k of each blade when its
          ! thicknesses are separate; the shared set uses it once.
          omega = continuous_manifold(time=interval(0.0_dp, revolutions * 2.0_dp * pi / speed), space=area, &
               &                      design=[(parameter(designs(k), thickness(1 + mod(k - 1, strips))), &
               &                               k = 1, size(designs))])
          ! the derivatives by the expansion of order one; to optimize, by
          ! the reverse sweeps alone, the hessian by its BFGS update
          if (sensitivities .and. .not. optimize) then
             omega_h = omega % discretize(time=instants, space=blade_mesh % points, design=expansion(order=1))
          else
             omega_h = omega % discretize(time=instants, space=blade_mesh % points, design=expansion(order=0))
          end if
       else
          omega   = continuous_manifold(time=interval(0.0_dp, revolutions * 2.0_dp * pi / speed), space=area)
          omega_h = omega % discretize(time=instants, space=blade_mesh % points)
       end if
       x    = omega % coordinate('x')
       if (body >= BODY_PLATE) y = omega % coordinate('y')
       if (body == BODY_SOLID) z = omega % coordinate('z')
       left = omega % boundary(x, 0.0_dp)
       ! the points of an instant, and the one at the corner of the tip
       ! at the leading edge and the lower face, whose value the mesh
       ! states there
       np = omega_h % num_cells()
       corner = [tip_corner(1), root_corner(2), root_corner(3)]
       tip_point = 1
       nearest   = huge(1.0_dp)
       do k = 1, np
          place = omega_h % position(omega_h % point_of(1, k))
          if (sum((place(2:1 + body) - corner(1:body))**2) < nearest) then
             nearest   = sum((place(2:1 + body) - corner(1:body))**2)
             tip_point = k
          end if
       end do
    end if
    domega  = omega % boundary(omega % coordinate('t'), 0.0_dp)
    t       = omega % coordinate('t')

    ! THE BODIES: the table's, each turning at its rate about z
    rotor = mechanism(t)
    table = body_table('rotor_bodies.txt')
    allocate(part(size(table % name)))
    do k = 1, size(table % name)
       call rotor % body(omega, part(k), trim(table % name(k)), table % centre(:, k), table % mass(k), &
            & table % inertia(:, :, k), angular_velocity=table % rate(k) * ez)
    end do

    ! Build the thickness of a beam or a plate along the span before
    ! stating its motion. h(1) is shared by every flexible blade unless
    ! each_blade gives each its own h(s), in flexible order. Without strips it is thickness(1).
    ! Within each set, h = h_1 + sum over j > 1 of
    ! (h_j - h_(j-1)) H(x - x_j), with x_j the inner edge of strip j.
    if (size(flexible) > 0) then
       if (strips > 0) then
          do s = 1, sets
             o = (s - 1) * strips
             h(s) = omega % coordinate(designs(o + 1))
             do k = 2, strips
                h(s) = h(s) + (omega % coordinate(designs(o + k)) - omega % coordinate(designs(o + k - 1))) &
                     & * heaviside(x - real(k - 1, dp) * (tip - root) / real(strips, dp))
             end do
          end do
       else
          h(1) = continuous_field(omega, [thickness(1)])
       end if
    end if
    ! Each blade lies along its cap's azimuth, with chord across it and
    ! thickness along z. A rigid blade keeps thickness(1), its plate
    ! mass and inertia, and unknowns of time alone. A flexible blade
    ! is an elastic body (operation_elasticity) of its kind, fixed to
    ! its cap: it adds the fields of its space and the conditions fixing
    ! its root to its cap.
    s = 0
    do k = 1, 4
       select case (trim(blades(k)))
       case ('rigid')
          call rotor % body(omega, rigid(k), 'blade_' // trim(degrees(k - 1)), &
               & turned([(root + tip) / 2.0_dp, 0.0_dp, height], k - 1), &
               & density * thickness(1) * (tip - root) * chord, plate(k - 1), angular_velocity=speed * ez)
       case ('beam')
          if (each_blade .and. strips > 0) s = s + 1
          elastic_blades(k) = elastic_beam(omega, 'blade_' // trim(degrees(k - 1)), x, density, modulus, poisson, chord, &
               & h(max(s, 1)))
       case ('plate')
          if (each_blade .and. strips > 0) s = s + 1
          elastic_blades(k) = elastic_plate(omega, 'blade_' // trim(degrees(k - 1)), x, y, density, modulus, poisson, &
               & h(max(s, 1)))
       case ('solid')
          elastic_blades(k) = elastic_solid(omega, 'blade_' // trim(degrees(k - 1)), x, y, z, density, modulus, poisson)
       end select
       select case (trim(blades(k)))
       case ('beam', 'plate', 'solid')
          call rotor % elastic(omega, elastic_blades(k), part(table % row('cap_' // trim(degrees(k - 1)))), &
               & turned([root, 0.0_dp, height], k - 1), reshape([turned(ex, k - 1), turned(ey, k - 1), ez], [3, 3]))
       end select
    end do

    ! THE JOINTS
    associate (hub => part(table % row('hub')), lsp => part(table % row('lower_swashplate')), &
         &     usp => part(table % row('upper_swashplate')), sphere => part(table % row('sphere')), &
         &     bsp => part(table % row('base_plate')), lph => part(table % row('lower_horn')), &
         &     uph => part(table % row('upper_horn')))

      ! the shaft turns at its rate; the swashplates hinge about z, the
      ! upper one turned with the shaft by the rotating scissors, the
      ! lower one on the sphere, which slides along the shaft's axis
      call rotor % joint(omega, 'hub_driver', revolute_driver(hub, ez, speed, t))
      call rotor % joint(omega, 'swashplates', revolute(lsp, [0.0_dp, 0.0_dp, 0.4_dp], ez, usp))
      call rotor % joint(omega, 'scissors', scissors(hub, ez, usp))
      call rotor % joint(omega, 'swashplate_sphere', spherical(lsp, [0.0_dp, 0.0_dp, 0.4_dp], sphere))
      call rotor % joint(omega, 'sphere_shaft', cylindrical(sphere, [0.0_dp, 0.0_dp, 0.4_dp], ez))

      ! At each azimuth, the pitch links connect the swashplate, shaft
      ! and cap. Every rigid blade is attached by cap_blade_<deg> using
      ! rigid_link, also when flexible blades share omega; a flexible
      ! blade's attachment is already stated by its root conditions.
      do k = 1, 4
         lower = table % row('lower_link_' // trim(degrees(k - 1, 30)))
         upper = table % row('upper_link_' // trim(degrees(k - 1, 30)))
         cap   = table % row('cap_' // trim(degrees(k - 1)))
         call rotor % joint(omega, 'swashplate_link_' // trim(degrees(k - 1)), &
              & spherical(usp, turned([0.278167359696_dp, 0.1606_dp, 0.43_dp], k - 1), part(lower)))
         call rotor % joint(omega, 'links_' // trim(degrees(k - 1)), &
              & spherical(part(lower), turned([0.278167359696_dp, 0.1606_dp, height], k - 1), part(upper)))
         call rotor % joint(omega, 'shaft_link_' // trim(degrees(k - 1)), &
              & revolute(hub, turned([0.231_dp, 0.0_dp, height], k - 1), abs(turned(ex, k - 1)), part(upper)))
         call rotor % joint(omega, 'link_cap_' // trim(degrees(k - 1)), rigid_link(part(upper), part(cap)))
         if (trim(blades(k)) == 'rigid') call rotor % joint(omega, 'cap_blade_' // trim(degrees(k - 1)), &
              & rigid_link(part(cap), rigid(k)))
      end do

      ! the push rods on the lower swashplate, driven along z
      do k = 1, 3
         rod = table % row('push_rod_' // trim(degrees(k)))
         call rotor % joint(omega, 'rod_swashplate_' // trim(degrees(k)), &
              & spherical(part(rod), turned([0.4004_dp, 0.0_dp, 0.38_dp], k), lsp))
         call rotor % joint(omega, 'rod_driver_' // trim(degrees(k)), &
              & motion_driver(part(rod), amplitude(k) * ez, speed / 4.0_dp, t))
      end do

      ! the base plate fixed, the horns hinged to it and to each other
      ! about y, the upper horn on the lower swashplate
      call rotor % joint(omega, 'base', fixed(bsp))
      call rotor % joint(omega, 'base_horn', revolute(lph, [0.4004_dp, 0.0_dp, 0.05_dp], ey, bsp))
      call rotor % joint(omega, 'horns', revolute(lph, [0.5654_dp, 0.0_dp, 0.215_dp], ey, uph))
      call rotor % joint(omega, 'horn_swashplate', spherical(uph, [0.4004_dp, 0.0_dp, 0.38_dp], lsp))

    end associate

    ! Draw the table's bodies with their meshes and each blade with a
    ! box: thickness(1) for a rigid blade, the initial strip thicknesses
    ! for a flexible blade. reported replaces the flexible blades'
    ! surfaces at the design found.
    if (len_trim(meshes) > 0) then
       do k = 1, size(table % name)
          call rotor % draw_with(part(k), mesh_surface(trim(meshes) // '/' // trim(table % mesh(k))))
       end do
       do k = 1, 4
          if (trim(blades(k)) == 'rigid') then
             call rotor % draw_with(rigid(k), plate_surface(k - 1, thickness(1:1)))
          else
             call rotor % draw_elastic_with(elastic_blades(k), plate_surface(k - 1, thickness(1:max(strips, 1))))
          end if
       end do
    end if

    ! To compare thickness distributions, mass integrates the flexible
    ! blades' mass density over their regions and the revolutions. A
    ! rigid blade's constant mass is excluded.
    ! ks measures the smooth maximum of the flexible blades' failure
    ! index, the von Mises function over ks_bound^2, at most one where
    ! the stress is within its bound, over their regions and the
    ! revolutions. A beam contributes six indices, at the corners and
    ! middles of the long sides of its section, a plate two, at its
    ! faces, and a solid one; with each_blade, blade_ks(s) reduces
    ! those of flexible(s) alone. The report prints each beside its peak, the
    ! largest index at the nodes.
    if (size(flexible) > 0) then
       if (each_blade .and. strips > 0) then
          mass_density = elastic_blades(flexible(1)) % mass
          do s = 2, sets
             mass_density = mass_density + elastic_blades(flexible(s)) % mass
          end do
          mass = integral(mass_density, over=omega)
       else
          mass = integral(real(size(flexible), dp) * elastic_blades(flexible(1)) % mass, over=omega)
       end if
       stresses = [(elastic_blades(flexible(s)) % stress(yield), s = 1, size(flexible))]
       ni = size(stresses) / size(flexible)
       do k = 1, size(stresses)
          stresses(k) = (1.0_dp / ks_bound**2) * stresses(k)
       end do
       ks       = maximum(continuous_field(omega, stresses), over=omega, weight=ks_weight)
       if (each_blade) then
          do s = 1, size(flexible)
             blade_ks(s) = maximum(continuous_field(omega, stresses(ni * (s - 1) + 1:ni * s)), over=omega, &
                  & weight=ks_weight)
          end do
       end if
    end if

    ! the march: bdf of the setup's order, from one step of bdf(1), each
    ! step a block, or each revolution; the first revolution starts
    ! after the steps of a lower order
    if (trim(blocks) == 'steps') then
       if (order == 1) then
          march = chain([dirk(2), (bdf(1), k = 2, num_instants)], from=[(k, k = 1, num_instants)])
       else
          march = chain([dirk(2), bdf(1), (bdf(order), k = 3, num_instants)], from=[(k, k = 1, num_instants)])
       end if
    else
       if (order == 1) then
          march = chain([dirk(2), (bdf(1), k = 1, revolutions)], &
               &        from=[1, (max(2, (k - 1) * steps + 2), k = 1, revolutions)])
       else
          march = chain([dirk(2), bdf(1), (bdf(order), k = 1, revolutions)], &
               &        from=[1, 2, (max(3, (k - 1) * steps + 2), k = 1, revolutions)])
       end if
    end if

    ! The motion laws r, those of the rotor's Lagrangian, and initial data
    ! g apply to the whole mechanism; b contains only the flexible blades'
    ! root conditions. For sensitivities, d fixes every strip at its setup
    ! thickness. The rotor's Lagrangian with these laws paired with their
    ! multipliers and ks as objective gives -kappa as its derivative
    ! along each design coordinate. To optimize, release d and minimize
    ! mass under stress, thickness and smoothness bounds.
    motion_lagrangian = rotor % lagrangian()
    r = continuous_residual(motion_lagrangian)
    g = continuous_residual(domega, rotor % initial)
    if (size(flexible) == 0) then
       residual = r + g
       R_h      = residual % discretize(omega_h, time=march)
    else
       b = continuous_residual(left, rotor % root)
       ! the vertex jets of a plate's elements on its clamped root fix
       ! the derivatives along the root of what the clamp fixes there:
       ! u_y, v_y, w_y and w_xy, at each level
       if (kind == 'plate' .and. trim(method) == 'finite_element') then
          allocate(extra(0))
          do o = 0, 2
             do s = 1, size(flexible)
                along = [elastic_blades(flexible(s)) % u % derivative([y]), elastic_blades(flexible(s)) % v % derivative([y]), &
                     &   elastic_blades(flexible(s)) % w % derivative([y]), elastic_blades(flexible(s)) % w % derivative([x, y])]
                do k = 1, 4
                   level = along(k)
                   if (o == 1) level = along(k) % derivative([t])
                   if (o == 2) level = along(k) % derivative([t, t])
                   extra = [extra, level]
                end do
             end do
          end do
          b = b + continuous_residual(left, extra)
       end if
       if (strips > 0) then
          thicknesses = [(omega % coordinate(designs(k)), k = 1, size(designs))]
          d = continuous_residual(omega % design(), [(thicknesses(k) - thickness(1 + mod(k - 1, strips)), &
               &                                      k = 1, size(designs))])
       end if
       if (strips > 0 .and. optimize .and. .not. marched) then
          allocate(limits(size(stresses)))
          do k = 1, size(stresses)
             limits(k) = stresses(k) - 1.0_dp
          end do
          if (each_blade) then
             ! One stress inequality per flexible blade: blade_ks(s) <= 1.
             ! mu_ks consequently has one component for each flexible(s).
             bounded = [(maximum(continuous_field(omega, limits(ni * (s - 1) + 1:ni * s)), over=omega, &
                  &      weight=ks_weight), s = 1, size(flexible))]
          else
             bounded = [maximum(continuous_field(omega, limits), over=omega, weight=ks_weight)]
          end if
          stressed = continuous_residual(omega % design(), bounded, inequality=.true.)
          lambda   = g % multiplier('lambda')
          nu       = b % multiplier('nu')
          mu_ks    = stressed % multiplier('mu_ks')
          L = motion_lagrangian + lambda*g + nu*b + mu_ks*stressed
          lagrangian_stated = .true.
          if (first) then
             ! Bound every strip, but compare neighbours only within
             ! its own set. No smoothness condition joins two blades.
             within    = continuous_residual(omega % design(), [(bounds(1) - thicknesses(k), k = 1, size(designs)), &
                  &                                           (thicknesses(k) - bounds(2), k = 1, size(designs))], &
                  &                          inequality=.true.)
             smooth    = continuous_residual(omega % design(), &
                  & [((thicknesses(o + k) - thicknesses(o + k + 1) - smoothness, k = 1, strips - 1), &
                  & o = 0, size(designs) - strips, strips), &
                  &((thicknesses(o + k + 1) - thicknesses(o + k) - smoothness, k = 1, strips - 1), &
                  & o = 0, size(designs) - strips, strips)], inequality=.true.)
             mu_bounds = within % multiplier('mu_bounds')
             mu_smooth = smooth % multiplier('mu_smooth')
             L = mass + L + mu_bounds*within + mu_smooth*smooth
          end if
       else if (strips > 0 .and. sensitivities .and. .not. marched) then
          ! ks over all flexible blades is the one sensitivity objective.
          ! The library does not form a sum of smooth maxima as a
          ! functional; each blade_ks derivative comes from the expansion.
          lambda  = g % multiplier('lambda')
          nu      = b % multiplier('nu')
          kappa   = d % multiplier('kappa')
          L = ks + motion_lagrangian + lambda*g + nu*b + kappa*d
          lagrangian_stated = .true.
       else if (strips > 0) then
          residual = r + g + b + d
       else
          residual = r + g + b
       end if
       if (lagrangian_stated) then
          L_h = L % discretize(omega_h, time=march, space=blade_mesh % shape_functions)
       else
          R_h = residual % discretize(omega_h, time=march, space=blade_mesh % shape_functions)
       end if
    end if

    ! THE STATEMENT, with lagrangian: the Lagrangian, the objective and
    ! every law with its multiplier, or the residual, one equation a
    ! line, written by image 1 to rotor_lagrangian.txt, the scenario's
    ! name between where several are listed
    if (lagrangian .and. .not. marched .and. this_image() == 1) then
       file = 'rotor_lagrangian'
       if (ns > 1) file = file // '_' // trim(name)
       open(newunit=unit, file=file // '.txt', status='replace', action='write')
       if (lagrangian_stated) then
          write(unit, '(a)') formula(L)
       else
          write(unit, '(a)') formula(residual)
       end if
       close(unit)
    end if

    motion   = rotor % estimate(omega)
    estimate = motion % discretize(omega_h)

  end subroutine stated

  !===================================================================!
  ! ONE SCENARIO REPORTED: the models, the rigid bodies' energy and
  ! hub's angle, then the first flexible blade's tip identified by
  ! azimuth and the functions. With each_blade, report each blade_ks
  ! and name every design coordinate in the derivative table. Draw the
  ! time history with the scenario's name where several are listed,
  ! and with initial or optimized when comparing designs.
  !===================================================================!

  subroutine reported(name, alone, rotor, mass, ks, blade_ks, solution, design)

    character(len=*)      , intent(in) :: name
    logical               , intent(in) :: alone
    type(mechanism)       , intent(in) :: rotor
    type(continuous_field), intent(in) :: mass, ks, blade_ks(4)
    type(discrete_field)  , intent(in) :: solution
    character(len=*)      , intent(in), optional :: design

    type(continuous_field) :: energy, power
    type(discrete_field)   :: energy_h, power_h, sampled, hub_h, tip_h, mass_h, ks_h, kappa_h, found
    type(discrete_field), allocatable :: blade_ks_h(:)
    type(mechanism)        :: drawn
    type(monitored)        :: watched
    real(dp), allocatable  :: e(:), p(:), work(:), a(:), b(:), c(:), hub_eps(:), found_thickness(:), v(:), w(:)
    real(dp)               :: pairs, balance, frame
    character(len=32), allocatable :: names(:)
    character(len=:), allocatable :: drawing, tip
    integer :: k, n, s, o

    ! The rigid bodies' energy includes rigid blades; it excludes the
    ! flexible blades. Read it and the hub's angle at the first point of
    ! each instant. flexible(1) chooses the first flexible blade's tip,
    ! whose azimuth
    ! is printed whether or not each_blade is set.
    energy   = rotor % energy
    energy_h = energy % at(solution)
    allocate(e(num_instants * np), hub_eps(num_instants * np))
    call energy_h % values(e)
    hub_h = solution % fields(['hub_eps3'])
    call hub_h % values(hub_eps)
    if (present(design)) then
       print '(a, a, a, a, a, i0, a, a, a)', 'the rotor, ', models, ' blades, ', trim(name), ', ', &
            & num_instants, ' instants, the ', design, ' design:'
    else
       print '(a, a, a, a, a, i0, a)', 'the rotor, ', models, ' blades, ', trim(name), ', ', num_instants, &
            & ' instants:'
    end if
    n = max(1, (num_instants - 1) / (12 * revolutions))
    if (size(flexible) == 0) then
       ! The drivers' work to each instant, the trapezoid rule on their
       ! power (multibody_dynamics, mechanism): the energy less its
       ! value at the first instant less that work is the error of the
       ! march and of the rule, zero as the steps refine.
       power   = rotor % power
       power_h = power % at(solution)
       allocate(p(num_instants), work(num_instants))
       call power_h % values(p)
       work(1) = 0.0_dp
       do k = 2, num_instants
          work(k) = work(k - 1) + (omega_h % instant(k) - omega_h % instant(k - 1)) * (p(k) + p(k - 1)) / 2.0_dp
       end do
       print '(a)', '   angle         energy   hub eps3 - sin(w t/2)   drivers'' work   energy - E(0) - work'
       do k = 1, num_instants, n
          print '(f8.1, es16.8, es14.3, es16.8, es14.3)', speed * omega_h % instant(k) * 180.0_dp / pi, e(k), &
               & hub_eps(k) - sin(speed * omega_h % instant(k) / 2.0_dp), work(k), e(k) - e(1) - work(k)
       end do
       print '(a, 3es16.8)', '   at the end: the energy less its first value, the drivers'' work, their difference ', &
            & e(num_instants) - e(1), work(num_instants), e(num_instants) - e(1) - work(num_instants)
       ! The joints' forces along each direction (multibody_dynamics,
       ! mechanism): those of each joint of two bodies cancel, and the
       ! bodies' momentum's rate less gravity is the frame's force, at
       ! every instant.
       pairs = 0.0_dp
       balance = 0.0_dp
       frame = 0.0_dp
       allocate(a(num_instants), b(num_instants), c(num_instants))
       do o = 1, 3
          sampled = rotor % pairs(o) % at(solution)
          call sampled % values(a)
          sampled = rotor % momentum(o) % at(solution)
          call sampled % values(b)
          sampled = rotor % frame(o) % at(solution)
          call sampled % values(c)
          pairs   = max(pairs, maxval(abs(a)))
          balance = max(balance, maxval(abs(b - c)))
          frame   = max(frame, maxval(abs(c)))
       end do
       print '(a, es12.3, a)', '   the joints'' forces: the frame''s at most ', frame, ' N, and relative to it at most'
       print '(a, 2es12.3)', '   the forces of each joint of two bodies summed, the momentum''s rate less gravity &
            &less the frame''s force ', pairs / frame, balance / frame
    else
       tip   = 'blade_' // trim(degrees(flexible(1) - 1))
       names = [character(len=32) :: tip // '_u', tip // '_v', tip // '_w']
       if (trim(blades(flexible(1))) == 'beam') names = [character(len=32) :: names, tip // '_phi']
       tip_h = solution % fields(names)
       if (trim(blades(flexible(1))) == 'beam') then
          print '(a, a, a)', '   angle   bodies'' energy   hub eps3 - sin(w t/2)    the tip of the blade at ', &
               & trim(degrees(flexible(1) - 1)), ': u, v, w, phi'
       else
          print '(a, a, a)', '   angle   bodies'' energy   hub eps3 - sin(w t/2)    the corner of the tip of the &
               &blade at ', trim(degrees(flexible(1) - 1)), ': u, v, w'
       end if
       do k = 1, num_instants, n
          print '(f8.1, es16.8, es14.3, 4es14.5)', speed * omega_h % instant(k) * 180.0_dp / pi, e((k - 1) * np + 1), &
               & hub_eps((k - 1) * np + 1) - sin(speed * omega_h % instant(k) / 2.0_dp), &
               & tip_h % value((k - 1) * np + tip_point, :)
       end do

       ! Report mass and ks over the flexible blades, each beside the largest
       ! failure index at the nodes, then with each_blade the
       ! individual blade_ks values in flexible order. Their expansion
       ! derivatives follow the mass and the two ks derivatives in each
       ! row of the table; designs supplies every coordinate's name.
       mass_h = mass % at(solution)
       ks_h   = ks % at(solution)
       print '(a, es24.16)', '   the blades'' mass over the revolutions, kg s     ', mass_h % value(1, 1)
       print '(a, es24.16)', '   the smooth maximum of their failure index      ', ks_h % value(1, 1)
       print '(a, es24.16)', '   the largest failure index at the nodes         ', ks % peak(solution)
       if (each_blade) then
          allocate(blade_ks_h(size(flexible)))
          do s = 1, size(flexible)
             blade_ks_h(s) = blade_ks(s) % at(solution)
             print '(a, a, a, 2es24.16)', '   the smooth maximum and the largest of the blade at ', &
                  & degrees(flexible(s) - 1), '  ', blade_ks_h(s) % value(1, 1), blade_ks(s) % peak(solution)
          end do
       end if
       if (strips > 0 .and. optimize) then
          if (present(design)) then
             if (design == 'optimized') then
                names = designs
                found = solution % fields(names)
                found_thickness = found % value(1, :)
                print '(a)', '   the thickness found, strip by strip, and the multiplier of the stress'
                print '(8es16.8)', found_thickness
                ! One component for the shared stress bound, or one
                ! per flexible blade in flexible order with each_blade.
                found = solution % fields(['mu_ks'])
                print '(a, *(es24.16))', '   mu_ks ', found % value(1, :)
             end if
          end if
       else if (strips > 0 .and. sensitivities) then
          kappa_h = solution % fields(['kappa'])
          print '(a)', '   along the thickness of each strip: the mass''s, the smooth maximum''s by the expansion and &
               &by the reverse sweep'
          do k = 1, size(designs)
             if (each_blade) then
                print '(a8, *(es24.16))', designs(k), mass_h % value(1, 1 + k), ks_h % value(1, 1 + k), &
                     & -kappa_h % value(1, k), (blade_ks_h(s) % value(1, 1 + k), s = 1, size(flexible))
             else
                print '(i8, 3es24.16)', k, mass_h % value(1, 1 + k), ks_h % value(1, 1 + k), -kappa_h % value(1, k)
             end if
          end do
       end if
    end if

    ! The monitored quantities (rotorcraft_monitors), fields of time
    ! read at the first span point of each instant: the least and the
    ! hub's angle in degrees where it is, the mean, and the greatest
    ! and its angle, over the instants
    if (monitors) then
       watched = rotor_monitors(rotor, speed)
       allocate(v(num_instants * np))
       print '(a)', '   the monitored quantities over the instants: the least and its angle, the mean, the greatest &
            &and its angle'
       do k = 1, size(watched % field)
          sampled = watched % field(k) % at(solution)
          call sampled % values(v)
          w = v(1::np)
          print '(3x, a30, a5, es15.6, f8.1, es15.6, es15.6, f8.1)', watched % name(k), watched % unit(k), &
               & minval(w), speed * omega_h % instant(minloc(w, 1)) * 180.0_dp / pi, sum(w) / size(w), &
               & maxval(w), speed * omega_h % instant(maxloc(w, 1)) * 180.0_dp / pi
       end do
    end if

    ! Draw each flexible blade with its own strips at the design found.
    ! flexible locates its azimuth, and o locates its set in
    ! found_thickness; without each_blade all of them use the shared set. The rigid blade
    ! surfaces retain thickness(1).
    if (len_trim(meshes) > 0) then
       drawing = 'rotor'
       if (.not. alone) drawing = drawing // '_' // trim(name)
       if (present(design)) drawing = drawing // '_' // design
       drawn = rotor
       if (allocated(found_thickness)) then
          do k = 1, size(drawn % part_surfaces)
             o = 0
             if (each_blade) o = (k - 1) * strips
             drawn % part_surfaces(k) = plate_surface(flexible(k) - 1, found_thickness(o + 1:o + strips))
          end do
       end if
       call drawn % draw(solution, drawing, every)
    end if

  end subroutine reported

  ! the surface of a body's mesh
  function mesh_surface(file) result(s)
    character(len=*), intent(in) :: file
    type(surface) :: s
    call bdf_surface(file, s % points, s % corners, s % count, s % kinds)
  end function mesh_surface

  ! the surface of the plate of the blade of k quarter turns: the box
  ! of its span, chord and thickness, 48 cells along the span and 4
  ! along the chord on each face, its thickness at each point that of
  ! the strip of the span it lies in, h(1) to h(size(h)) from the root
  function plate_surface(k, h) result(s)
    integer , intent(in) :: k
    real(dp), intent(in) :: h(:)
    type(surface) :: s
    integer, parameter :: ns = 48, nc = 4
    real(dp) :: x(3, 8), corner(3), y(3)
    integer :: i, j, f, face(4, 6), n1, n2, p, c, m
    ! the corners of the box along the azimuth zero, of unit thickness,
    ! and its faces
    do i = 1, 8
       corner = [merge(tip, root, btest(i - 1, 0)), merge(chord, -chord, btest(i - 1, 1)) / 2.0_dp, &
            & height + merge(1.0_dp, -1.0_dp, btest(i - 1, 2)) / 2.0_dp]
       x(:, i) = corner
    end do
    face = reshape([1, 2, 4, 3,  5, 6, 8, 7,  1, 2, 6, 5,  3, 4, 8, 7,  1, 3, 7, 5,  2, 4, 8, 6], [4, 6])
    allocate(s % points(3, 0), s % corners(4, 0), s % count(0), s % kinds(0))
    do f = 1, 6
       ! the faces of the span and the chord, of the span and the
       ! thickness, of the chord and the thickness
       n1 = merge(ns, nc, f <= 4)
       n2 = merge(nc, 1, f <= 2)
       p = size(s % points, 2)
       do j = 0, n2
          do i = 0, n1
             y = x(:, face(1, f)) + (x(:, face(2, f)) - x(:, face(1, f))) * real(i, dp) / n1 &
                  & + (x(:, face(4, f)) - x(:, face(1, f))) * real(j, dp) / n2
             m    = max(1, min(size(h), 1 + int((y(1) - root) / (tip - root) * size(h))))
             y(3) = height + (y(3) - height) * h(m)
             s % points = reshape([s % points, turned(y, k)], [3, size(s % points, 2) + 1])
          end do
       end do
       do j = 1, n2
          do i = 1, n1
             c = p + (j - 1) * (n1 + 1) + i
             s % corners = reshape([s % corners, c, c + 1, c + n1 + 2, c + n1 + 1], [4, size(s % count) + 1])
             s % count   = [s % count, 4]
             s % kinds   = [s % kinds, 3]
          end do
       end do
    end do
  end function plate_surface

  ! the inertia of the blade of the azimuth of k quarter turns about its
  ! centre of mass: a plate of the span, the chord and the thickness
  function plate(k) result(inertia)
    integer, intent(in) :: k
    real(dp) :: inertia(3,3), mass, span
    span    = tip - root
    mass    = density * thickness(1) * span * chord
    inertia = 0.0_dp
    inertia(1, 1) = mass * (chord**2 + thickness(1)**2) / 12.0_dp
    inertia(2, 2) = mass * (span**2 + thickness(1)**2) / 12.0_dp
    inertia(3, 3) = mass * (span**2 + chord**2) / 12.0_dp
    if (mod(k, 2) == 1) inertia(1:2, 1:2) = reshape([inertia(2, 2), 0.0_dp, 0.0_dp, inertia(1, 1)], [2, 2])
  end function plate

  ! the point x turned about z by k quarter turns
  function turned(x, k) result(y)
    real(dp), intent(in) :: x(3)
    integer , intent(in) :: k
    real(dp) :: y(3)
    integer :: i
    y = x
    do i = 1, modulo(k, 4)
       y = [-y(2), y(1), y(3)]
    end do
  end function turned

  ! the azimuth of k quarter turns in degrees, offset by the degrees
  ! given, as the bodies are named
  function degrees(k, offset) result(name)
    integer, intent(in) :: k
    integer, intent(in), optional :: offset
    character(len=8) :: name
    integer :: angle
    angle = 90 * k
    if (present(offset)) angle = angle + offset
    write(name, '(i0)') angle
  end function degrees

  ! a name and a number: the design coordinate of strip k
  function numbered(prefix, k) result(name)
    character(len=*), intent(in) :: prefix
    integer         , intent(in) :: k
    character(len=8) :: name
    write(name, '(a, i0)') prefix, k
  end function numbered

  ! Name strip k by its blade's azimuth: h<deg>_<k>, with b the blade
  ! index at b - 1 quarter turns (for example strip(2, 1) is h90_1).
  function strip(b, k) result(name)
    integer, intent(in) :: b, k
    character(len=8) :: name
    write(name, '(a, a, a, i0)') 'h', trim(degrees(b - 1)), '_', k
  end function strip

end program rotorcraft_dynamics
