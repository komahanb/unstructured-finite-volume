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
! degrees, with span 1.56 from radius 0.44 and chord 0.121, or a
! beam's chord strip by strip as the setup's chord states it. The
! material has density = 2500, modulus = 70e9 and poisson = 0.3.
! The setup's blade_0, blade_90, blade_180 and blade_270 give the
! model of the blade at each azimuth, rigid, beam, plate or solid, in
! any combination. Each flexible blade is stated on a manifold of its
! own and discretized by its own method, and the discretizations are
! joined.
!
! To locate a blade's deformation, we need both an instant and a
! place in the blade. The time of the revolutions, omega_0, bears the
! bodies of the table, the rigid blades and the joints. The s-th
! flexible blade lies on omega_s, that time x the blade's region: the
! span for a beam, the span x the chord for a plate, and the span x
! the chord x the thickness for a solid. With a beam or a plate every
! manifold has the design coordinates, which the parts of the join
! share. Each law is its elastic body's (operation_elasticity),
! written once: the beam's stretch, two bendings and twist, the
! plate's membrane of Green's strain with Kirchhoff's bending, and the
! solid of St Venant and Kirchhoff. method_<deg> chooses each blade's
! mesh independently of its law. By finite_element, a beam reads the
! span's points (Hermite's cubic), a plate the corners of the region's
! quadrangles (the vertex jets of Bogner, Fox and Schmit), and a solid
! the nodes of degree p of its hexahedra. By isogeometric, each reads
! a patch of degree p over its region. Each flexible blade is fixed at
! its root in its cap's axes, and reads its cap by the pullbacks of
! the cap's coordinates, velocities and accelerations: unknowns of
! time alone on the blade's manifold, which the join identifies with
! the cap's own. A rigid blade is a rigid body on omega_0, with the
! plate's mass and inertia at thickness(1), and rigid_link joins it to
! its cap through cap_blade_<deg>, just as when all four blades are
! rigid. With all blades rigid, omega_0 is the only manifold. The
! bodies' kinetic energy in their velocities less their potential
! energy gives their equations of motion, and every joint condition
! is stated at its three levels, the positions, the velocities and the
! accelerations, each with a multiplier of its own; a flexible blade
! adds kinetic energy less strain and potential energies over its
! region, and its reactions in the rows of its cap's motion. Each
! body, each flexible blade and each joint is a Lagrangian of its own
! (multibody_dynamics); the rotor's Lagrangian on each manifold is the
! sum of those stated there, and its laws are its stationarity in
! their multipliers. The initial data and the flexible blades' root
! conditions complete the problem. Each manifold is discretized on its
! own points, along the same instants and by the same march, and the
! statement solved is the join of the discretizations (joined_residual
! and joined_lagrangian): each part's own unknowns are numbered after
! those of the parts before it, and at the first point of each moment
! a pullback is the unknown it pulls back, its row added into that
! unknown's row.
!
! Now let the thickness of the beams and the plates vary from one
! strip of the span to the next. With each_blade = no, the design
! coordinates h1 through h<strips> give one distribution shared by
! every beam and plate. With each_blade = yes, each has its own
! coordinates h<deg>_<k>, named by strip: for example, h90_1 through
! h270_8 for eight strips on the blades at 90, 180 and 270 degrees.
! Strip k begins at thickness(k). One strip, the default, is the
! uniform blade, its thickness(1) one design coordinate. A solid's thickness is its region's,
! thickness(1), and the rigid blades keep their constant thickness and
! mass throughout the design calculation.
!
! To measure the cost of these thicknesses, mass integrates each
! flexible blade's mass over its region and the revolutions, on its
! own manifold, in kg s, and sums the blades'; the rigid blades' mass
! is not counted. To measure their stress, each flexible blade has the
! smooth maximum (operation_field, maximum) of its failure index, the
! von Mises function, the square of the von Mises stress over the
! yield, over ks_bound^2, as TACS states it: at most one where the
! stress is within its bound. A beam gives the index at the corners
! and the middles of the long sides of its sections, a plate at its
! two faces and a solid at its points; the smooth maximum is taken
! over these and the revolutions, as a mean of the exponentials over
! them, so that it is at most the largest index and tends to it as
! ks_weight grows. ks is the union of the blades' smooth maxima
! (united), of the weight w = ks_weight over the P flexible blades,
!
!      ks = (1/w) log((exp(w ks_1) + ... + exp(w ks_P)) / P),
!
! which over blades of one kind is the smooth maximum over the union
! of their regions; the report prints the largest index at the nodes
! beside it. With each_blade, blade_ks also gives each flexible
! blade's own smooth maximum, in the order of flexible.
!
! We can first hold the thicknesses at their setup values and ask
! how these quantities change with each design coordinate. The
! expansion of the motion gives their derivatives. For a reverse
! sweep, every law is paired with its multiplier and ks is the
! objective, its derivative pi_1 dks_1 + ... + pi_P dks_P, pi_s the
! fraction exp(w ks_s) / sum_t exp(w ks_t), so that the reverse sweep of
! each blade's manifold begins from its fraction. The conditions fixing the
! thicknesses are stated on every manifold, and minus the sum of
! their multipliers kappa over the manifolds is the derivative of ks.
! The derivatives of each blade_ks are read from the expansion.
!
! To find thicknesses of least mass, the optimization releases those fixed
! values and makes mass the objective. On the manifold of each
! flexible blade, the smooth maximum of its failure index less one is
! at most zero. With shared strips these bounds are the pieces of one
! union, one bound over every blade with one multiplier mu_ks, its
! gradient the pieces' gradients weighted by their fractions; with
! each_blade each is a bound of its own, and mu_ks has one component
! per blade. Every strip lies within bounds, and smoothness limits the
! difference between adjacent strips of the same blade, on the time
! of the revolutions. Several scenarios retain one set of design
! coordinates: each scenario has its own motion and stress bounds,
! while the first states mass and the inequalities on thickness alone
! (minimize_together, the scenarios' joins iterated together).
!
! THE AIR. With aerodynamics = blade_element each flexible beam bears
! the loads of the blade element with the inflow of hover's momentum
! theory, of low cost and of low fidelity (Leishman, Principles of
! Helicopter Aerodynamics, ch. 3). On each annulus the inflow ratio is
! lambda = (sigma a / 16) (sqrt(1 + 32 theta rbar / (sigma a)) - 1),
! sigma = 4 c / (pi R) the local solidity of the four blades and theta
! = pitch + twist (rbar - 0.75) the section's pitch, to which
! blade_pitch = cap adds the pitch the swashplate gives the cap and
! elastic_twist = yes the beam's twist phi, and
! the air moves down the shaft at lambda Omega R. The velocity of the
! air relative to a section is that velocity less the velocity of the
! section's point on the elastic axis, the rate of its placement where
! the cap and the beam move it, so that the turning, the precone and
! the beam's own rates enter it. On the cap's axes it comes toward the
! leading edge at U_T and down through the section at U_P, at the
! inflow angle phi_i, the arctangent of U_P / U_T. The angle of attack
! is alpha = theta - phi_i, theta here without the cap's pitch, which
! turns the cap's axes and so enters alpha through phi_i. The lift L'
! = (1/2) rho_air U^2 c a alpha acts across the relative velocity and
! the drag D' = (1/2) rho_air U^2 c (d0 + d1 alpha + d2 alpha^2) along
! it, U^2 = U_T^2 + U_P^2, so that on the cap's axes the load is (L'
! U_T - D' U_P) / U up the flap and (L' U_P + D' U_T) / U on the lag
! against the rotation, the same force whatever the cap's pitch. By
! default the beam's own twist enters neither alpha nor the inflow,
! since without the moment of the air about the elastic axis the twist
! that the turning gives a pretwisted beam would change the lift alone.
! With elastic_twist = yes the twist phi, nose up, enters alpha = theta
! + phi - phi_i and the annulus's theta, and the air's moment about
! the elastic axis, (1/2) rho_air U^2 c^2 C_m - e L', C_m the
! section's moment coefficient about the quarter chord and e =
! axis_lead the axis's lead of it, loads the twist and, through the
! beam's root, the cap, its pitch link and the hub (multibody_dynamics,
! elastic: a beam's moment about its span). C_m is pitching_moment, or
! with moment_coefficient = table the table's C_m(alpha, M) at the
! section's angle of attack and Mach number M = U / a, linear in each
! between the rows and the columns and constant beyond them (by
! default DLR's NACA 23012, its C81 table; moment_coefficient). The
! thrust is the integral of the force along the shaft, and
! the power Omega times the integral of minus the force's moment about
! the shaft, over the span and the revolutions, functions of the
! design and of the motion. With zero_lift alpha_0 the lift is a
! (alpha - alpha_0) and theta - alpha_0 replaces theta in lambda. The
! airfoil begins at the caps' outer face, 0.44, HART-II's root
! cut-out: a beam of stations from inside it bears no load of the air
! there. The blade element loads a beam of either laws, the written and
! the generated. To optimize, the
! mean thrust of each flexible beam is at least thrust, and with
! power_rate the objective is the mass and the power at that rate, the
! integral of m + power_rate P over the revolutions, so that the chord
! the design chooses trades the power against the mass.
! The loads on the flap and on the lag are a load on each beam's
! placement (multibody_dynamics, elastic), a force along the cap's
! axes at the beam's elastic axis that turns with the cap, whose work
! on a virtual motion of the point, of the cap and the beam together,
! joins the variation. The cap's rows bear it, and through the hub and
! the shaft, and the pitch links, the swashplates and the servos, the
! frame bears it: the monitored shaft torque and power, the airframe's
! force and the drivers' power include the air (rotorcraft_monitors).
! The load reads the motion, the cap's and the beam's, so that the air
! damps the beam's flap and lag.
!
! FORWARD FLIGHT. With advance_ratio mu > 0 the free stream blows along
! +x at V = mu Omega R, so that a blade is aft at azimuth 0 and
! advancing at 90 degrees, HART-II's convention, and the shaft tilts
! aft by shaft_angle alpha_s: on the hub's axes the stream is V (cos
! alpha_s, 0, sin alpha_s), up through the disc in descent. The air's
! velocity at a section is the stream less the induced inflow lambda_i
! Omega R down the shaft, and the velocity of the section's point is
! taken from it as in hover. The induced inflow is the momentum theory
! of forward flight over the disc (Glauert), lambda_i = C_T / (2
! sqrt(mu_x^2 + lambda^2)), lambda = lambda_i - mu_z, mu_x = mu cos
! alpha_s, mu_z = mu sin alpha_s, C_T of the thrust inflow_thrust,
! uniform, or linear in the hub's plane as Drees states it, lambda_i (1
! + k_x x / R + k_y y / R), k_x = (4/3) (1 - cos chi - 1.8 mu_x^2) / sin
! chi, k_y = -2 mu_x, chi = arctan(mu_x / lambda) the skew of the wake
! (Glauert 1926; Drees 1949; both in Leishman, Principles of Helicopter
! Aerodynamics); x and y are the coordinates of the
! section's point in the hub's plane, so that the inflow is fixed in
! the stream while the blades turn through it. With sound_speed the
! lift slope rises with the section's Mach number by Prandtl and
! Glauert, a sqrt(1 - M_a^2) / sqrt(1 - M^2), M_a = slope_mach the Mach
! number at which lift_slope is stated. The inflow angle is the
! arctangent of U_P / U_T with the ratio halved twice, t / (1 + sqrt(1 +
! t^2)), and the series to the fifth power of the quarter angle, within
! 1.7e-7 rad up to 0.5 and 6.9e-6 rad up to 1, where U_T falls on the
! retreating side. The setting's pitch at the blade's azimuth psi is
! pitch + cyclic_cosine cos psi + cyclic_sine sin psi, HART-II's theta_0,
! theta_1c and theta_1s, psi = Omega t and the blade's azimuth at the
! start. With onset > 0 the free stream, the cyclic pitch and the
! induced inflow, from hover's sqrt(C_T / 2) over the disc, rise
! together by the smoothstep of degree 7 over onset revolutions, so that
! the march begins from hover's equilibrium and the light damping of the
! first lag mode is not excited by a step.
! With hover = yes, the hover marched first states the objective, and
! collective, longitudinal and lateral after it add their bounds on
! the stress and the thrust, a design of several points.
!
! THE SETUP is declared entry by entry (telemetry_link, command): its
! group on the page, its kind, its default, its bounds or choices and
! its meaning. rotorcraft_dynamics --describe writes the entries as
! one JSON object, from which a page draws its panel; a run reads
! name=value arguments, or a file of such lines, each value checked
! against its entry, and an entry no line names takes its default.
! A name the program does not declare, a value of another kind, a
! value past a bound and a word that is not a choice stop the program
! with the reason before anything is computed.
!
!   blades
!      blade_<deg>  the model of the blade at 0, 90, 180 or 270
!                   degrees: rigid (by default), beam, plate or solid
!      method_<deg> of that blade's mesh where it is flexible,
!                   finite_element (by default) or isogeometric
!      degree_<deg> of its shape functions; 0, 3 for a beam and a
!                   plate and 2 for a solid
!      laws         of the flexible blades: written (by default), the
!                   strain energy of each kind written by hand
!                   (operation_elasticity); generated, each kind a
!                   hypothesis on the displacement of one placement of
!                   the blade's box, its strain energy, mass, moments
!                   and stress generated from Green's strain of the
!                   placement and its kinetic energy from the rate of
!                   the placement (elastic_hypotheses), a beam's
!                   manifold the box's with its section integrated out
!      span_points  of a flexible blade along its span, 9; by
!                   isogeometric, its span_points - 1 spans
!      chord_cells  of a plate's or a solid's chord, 2
!      thickness_cells of a solid's thickness, 1
!      thickness    a list of thicknesses, each above zero, 0.02:
!                   thickness(1) for a rigid blade and a solid;
!                   thickness(k) initializes strip k of every beam
!                   and plate, a strip beyond the list at 0.02
!      chord        a list of chords, each above zero, 0.121:
!                   chord(1) for a rigid blade, a plate, a solid
!                   and a beam of the written laws; chord(k) is
!                   strip k of every beam of the generated laws,
!                   and with chords its start, a strip beyond the
!                   list at 0.121
!      section      of a beam of the written laws: rectangle (by
!                   default), the solid rectangle of the chord and
!                   the thickness; stations, the constants of a built
!                   section tabulated along the span, linear between
!                   the stations, with a point of the mesh at each
!      stations     a row a station: its radius, the mass per unit
!                   length, the stiffnesses of the axis, the flap,
!                   the lag and the twist, the flapwise and edgewise
!                   moments of the mass about the elastic axis, the
!                   offset of the centre of mass toward the leading
!                   edge and the pretwist; HART-II's by default
!      bearing      the radius of the pitch bearing, 0.075: the arm
!                   inside it is the hub's and does not pitch
!      control_stiffness the pitch control's stiffness at the bearing,
!                   400 N m/rad, the energy k phi^2 / 2 of the twist
!                   there; 0, a rigid control
!      root, tip    the radii of the blades' root, 0.44, the caps'
!                   outer face, down to 0 for a beam of stations
!                   whose arm from the hub is part of its span; and
!                   of their tip, 2.0
!      precone      the rise of every blade's span out of the hub's
!                   plane about its root, 0 degrees; HART-II's 2.5
!   scenarios
!      speed        the hub's rate of turning, 109.12 rad/s; the
!                   bodies the table turns with the shaft start at
!                   this rate
!      advance_ratio the free stream's speed over the tip's, 0 in
!                   hover; HART-II's 0.15
!      shaft_angle  the shaft's tilt aft, 0 degrees; HART-II's 5.3 in
!                   the tunnel, 4.5 after the tunnel's correction
!      rod_rate     the rate of the push rods' sine over the hub's,
!                   0.25: in one revolution a rod rises from zero to
!                   its amplitude
!      hover, collective, longitudinal, lateral, custom
!                   yes or no, no, yes, no, no and no by default: the
!                   push rods still, or their amplitudes 0.05 each, or
!                   0.025, 0.025 and 0.05, or 0.025, 0.05 and 0.025, or
!                   rod_amplitude at 90, 180 and 270 degrees; each of
!                   yes is stated on manifolds of its own and marched
!                   in turn, in this order, the first stating the
!                   objective; one at least
!      rod_amplitude the three amplitudes of custom, in m, 0.05 each
!      rod_motion   sine (by default), each rod by its amplitude times
!                   sin(w t); or rise, each rod to its amplitude over
!                   onset revolutions by the smoothstep of degree 7,
!                   and still after it, a steady swashplate
!      onset        the revolutions of the rise, 8: of the push rods
!                   with rise, and of the free stream, the induced
!                   inflow and the cyclic pitch of the blade element;
!                   0, the free stream and the cyclic pitch at once
!   march, cut into intervals in turn, each of its own scheme, order,
!   revolutions and steps
!      intervals    a row each, as many as the march has: its scheme,
!                   bdf, adams or dirk; the order of the scheme, bdf
!                   and adams of 1 to 6 and dirk of 2 to 4; the
!                   revolutions of the hub, a fraction where it holds a
!                   whole number of steps; and the steps a revolution.
!                   Each follows the one before it, the revolutions of
!                   them all a whole number; by default one, bdf 2 1 360
!      start        the instants near t = 0 whose history is shorter
!                   than their scheme reads: dirk (by default), a
!                   DIRK of the scheme's order, at least two, so that
!                   the first rates hold the scheme's order; or
!                   lower_orders, the scheme at the order the history
!                   admits, bdf(1) then bdf(2) for bdf(2)
!      blocks       steps, each step a block solved alone (by
!                   default); or revolutions, each revolution a
!                   block, its instants divided among the images
!                   where there are several and the blades are rigid;
!                   with beam blades a block of the sweeps is a
!                   moment's whole line, factorized dense, 4.1 GB an
!                   instant at 9 span points
!   material, of the blades
!      density      2500 kg/m^3; a rigid blade's mass reads it
!      modulus      Young's modulus, 70e9 Pa
!      poisson      Poisson's ratio, 0.3
!   solver, of each block of the march
!      newton_tolerance of Newton's method, 1e-13
!      newton_chord the jacobian of a block's first step for its
!                   steps after (yes), or formed at each step (no)
!      newton_chord_across with the chord method, the jacobian last
!                   formed for the next block's first step (yes), or
!                   formed at each block's first step (no)
!      newton_chord_halving with the chord method, the jacobian formed
!                   again after a step that does not halve the
!                   residual (yes), or only where the residual is
!                   below half its digits (no)
!      newton_chord_tangents with the chord method across blocks, the
!                   expansions along the design solved against the
!                   chord's factors, refined by the exact jacobian's
!                   products, its own factors where that stalls
!                   (yes, measured 9% less time for the
!                   march, the design's step the same to 5e-10), or
!                   the exact jacobian factorised for them at each
!                   block (no)
!      newton_order of Newton's corrections: 1, Newton's method, 2,
!                   Chebyshev's; above one refused with the chord method
!      newton_explicit with blocks of revolutions, the jacobian
!                   stored as a matrix (yes), or a product alone (no)
!      continued    with blocks of steps, each block starts from the
!                   history's extrapolation after the first instant,
!                   the block after it from the estimate (yes), or
!                   every block from the estimate (no)
!      extrapolation of a continued block, its unknowns of time alone
!                   through the history (history), or by Taylor's
!                   polynomial of their rates (taylor), the top read
!                   too (taylor_top)
!      extrapolation_of_space of a continued block, its fields of space
!                   the last instant's (copy), or through the history
!                   (history)
!      equilibrated with blocks of steps, the rows and the columns
!                   of the dense LU scaled to a largest entry of one:
!                   flexible (by default), where a blade is flexible;
!                   yes; no
!      singular_tolerance with blocks of steps, the least pivot of
!                   the dense LU, spacing(1.0)
!      block_triangular with blocks of steps, the diagonal blocks of
!                   the block triangular form alone factorized (yes),
!                   or the whole (no)
!      gmres_restart, gmres_tolerance
!                   with blocks of revolutions, of GMRES, 60 and 1e-10
!   functions
!      yield        the yield stress, 350e6
!      ks_bound     the bound of the von Mises ratio, 0.25: the failure
!                   index is the ratio's square over its square, and
!                   its smooth maximum is at most one in each scenario
!      ks_weight    the weight of the smooth maximum of the failure
!                   index, 100
!   design
!      strips       of each beam's and plate's span, each thickness a
!                   design coordinate; 1 by default, the uniform blade
!      each_blade   no by default: shared strips; yes, each beam's and
!                   plate's own strips and each flexible blade's
!                   reported blade_ks, the optimization bounding each
!                   blade_ks separately
!      study        what is attached to the laws: physics (the
!                   default), the laws alone, each strip's thickness
!                   pinned at its value; sensitivity, the pins kept and
!                   the functions attached, the multiplier of each pin
!                   the derivative along its thickness; optimization,
!                   the pins removed and the mass attached as the
!                   objective, with the stress, thickness and
!                   smoothness bounds. sensitivity and optimization
!                   read the strips of a beam or a plate
!      least_thickness, greatest_thickness
!                   to optimize, the bounds of every strip, 0.01 and
!                   0.02
!      smoothness   to optimize, the largest difference of adjacent
!                   strips of the same blade, 1e-3
!   output
!      monitors     the monitored quantities of each scenario
!                   (rotorcraft_monitors): the shaft's torque, power
!                   and force, the airframe's force, the drivers'
!                   power, the defects of the principle of virtual
!                   work, each pitch link's and each servo's force,
!                   the least and the greatest over the instants with
!                   the hub's angle at each, and the mean (yes), or
!                   not (no)
!      lagrangian   the statement of each scenario, its Lagrangian
!                   or its residual on each manifold in turn, written
!                   as a formula, one equation a line, to
!                   rotor_lagrangian.txt (yes), or not (no)
!      meshes       the directory of the bodies' surface meshes, the
!                   case's data/mesh; none, no drawing
!      every        the stride of the instants drawn, 10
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
! tie the pullbacks of each blade's manifold at its points other than
! the first to those at the first, then solves the remaining rows
! directly. The blades begin in their equilibrium in the turning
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
! 0.70035, the excess the blades' free vibration. These measurements at 72
! steps and more are those of 6a4f844, with the blades on one
! manifold. On a coarser march, 6 steps, 3 span points and two strips
! at 2 cm, each beam on a manifold of its own, ks is
! 0.39533104164064042 and its largest 0.42895268426401711; its
! derivative along the root strip is -25.340533998200051 by the
! expansion: thinning that strip leaves it carrying the outer strip's
! load. The reverse sweep agrees to 1.9e-14 of it along the root strip
! and 3.7e-14 along the other, and the four beams on one manifold
! (9663c85) give every value of the report to 2.0e-14 of it. Central
! differences of the join's marches with steps 5e-6, 1e-5 and 2e-5
! miss the derivative by their own error, 2.395e-6, 9.580e-6 and
! 3.832e-5, extrapolated in the step's second and fourth powers to
! within 5.0e-12.
!
! At 144 steps and 5 span points, the design question has a simple
! answer. From eight shared strips at 2 cm, with ks_bound = 0.25, ks
! is below one at the uniform thicknesses of 2 and 1 cm, 0.40138 and
! 0.39640. The optimization finds every strip at its bound of 1 cm in two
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
! With blade_0 rigid, blade_90, blade_180 and blade_270 beams and
! each_blade = yes, at 6 steps, 3 span points and two strips, there
! are six design coordinates. The beams' mass is 1.6303345746653497
! kg s, three quarters of the four beams' 2.1737794328871329. Over the
! three beams ks is 0.39534695181108215; blade_ks at 90, 180 and 270
! degrees is 0.39530342427405685, 0.39538707624037389 and
! 0.39535017919666959, beside their largest indices 0.42866, 0.42830
! and 0.42859: a mean over the components and the measure, the smooth
! maximum of three like blades is that of one. The derivatives of ks
! by the expansion and the reverse sweep agree to 1.6e-13 relative
! along all six strips. Each blade_ks has derivative at most 3.5e-12
! in magnitude along another blade's strip, 1.4e-13 of its own: the
! hub and swashplates are driven, so one blade's thickness does not
! change another blade's motion. The three beams on one manifold
! (9663c85) give the same table to 5.9e-14 of the largest entry of
! each of its rows.
!
! With study = optimization and ks_bound = 0.25, at 12 steps, 5 span points and
! eight strips, the same mixed rotor reaches every strip's bound of 1
! cm in two iterations: the beams' mass is 8.1516728733267496e-1 kg s,
! each blade_ks 0.396 against one and every component of mu_ks zero.
! At ks_bound = 0.16 each stress bound is active. At the five design
! iterates the three blade_ks values are above one by up to 3.32e-2,
! below it by up to 3.06e-2, then above it by up to 7.41e-4, 3.96e-7
! and 1.14e-13. In azimuth order the root strips are 1.00883856e-2,
! 1.00887863e-2 and 1.00887143e-2 m; every other strip is at 1 cm.
! The components of mu_ks are 1.4941858971506673e-2,
! 1.4948560970141914e-2 and 1.4944235432292761e-2, and the beams' mass
! is 8.1607037779041636e-1 kg s. The largest indices are 1.0432,
! 1.0421 and 1.0429: the peak exceeds the bound by 4.3 per cent at
! this weight, the gap of the mean that a larger ks_weight closes.
! With shared strips the three bounds are one, the union of the
! blades' smooth maxima at most one, with one multiplier: at
! ks_bound = 0.16, after five iterates ks is one within 1.2e-13, the
! root strip of every blade 1.00886290e-2 m, mu_ks
! 4.4834677774402830e-2, the three components above summing to
! 4.4834655e-2 for blades so nearly alike, and the mass
! 8.1607038107549301e-1 kg s. In each of the three optimizations the
! blades on one manifold (9663c85) give the same iterates, J to
! 2.5e-15 and every inequality to 5.3e-14, and the reports to 4.0e-14
! of each value, in 565, 1361 and 838 s where the join takes 252, 608
! and 599 s.
!
! The thickness and the chord of eight shared strips, under the blade
! element theory in the three maneuvers, at pitch = 3, ks_bound = 0.5,
! thrust = 617.6 and intervals = dirk 2 0.3333333333333333 36, bdf 2
! 0.3333333333333333 36, dirk 2 0.3333333333333333 36, with 9 span
! points: from strips of 2 cm and 0.121 m the optimization converges in
! 14 design iterates, its stationarity 13.4 to 1.8e-7 and its
! inequalities met to 3e-9, the mass 2.1737794328871014 to
! 8.6176893720655612e-1 kg s. The strips are 12.26, 11.26 and 10.26 mm
! thick at the root and 1 cm beyond; their chords 121, 111, 101, 91,
! 81.0, 82.9, 72.9 and 62.9 mm. Sixteen inequalities are active, as
! many as the coordinates: ks of the longitudinal maneuver, mu_ks
! 0.348, the thrust of the blade at 90 degrees in the lateral one,
! mu_thrust 1.335, the bounds and the differences of adjacent strips.
! From the seventh iterate J changes by less than 3e-4 of itself
! while the chord moves between the fifth and the sixth strips, whose
! sum alone the mass reads, until the fifth is 1 cm narrower than the
! fourth. The largest failure index is 1.105: the mean of the smooth
! maximum lies below the peak. Each iterate takes about 16 minutes.
!
! The blades need not be of one kind or of one method. With blade_0
! rigid, blade_90 a beam, blade_180 a plate and blade_270 a beam,
! method_90 and method_180 isogeometric and each_blade = yes, at 6
! steps, 3 span points and one cell across the chord, the beam by
! splines at 90 degrees, the plate by splines at 180 and the beam by
! Hermite cubics at 270 each lie on a manifold of its own, and each
! moves as it moves alone at its azimuth: the first beam's tip is at
! every instant the tip it has alone, and blade_ks is
! 0.39413915321738757, 0.3431200439014836 and 0.39535017919667059,
! those of the blades alone to 6.5e-15, 2.1e-12 and 7.0e-16 of them,
! the plate's at the tolerance of its solve. ks, 0.39073688093336489,
! is the union of the three to 1.4e-16, and the mass,
! 1.6303345746653493 kg s, the sum of the blades' alone to 1.4e-16.
! At these coarse marches the blades at different azimuths differ by
! up to 2.1e-4 in their smooth maxima. A plate or a solid by finite
! elements, and a solid by splines, converge slowly in the first
! Newton steps of each block: at 24 steps a revolution, beside three
! rigid blades, a plate takes 40 to 88 Newton steps a block and a
! solid about 100, the line search shortening most of them to between
! 1/16 and 1/128 of the Newton step, where with every blade on one
! manifold (9663c85) a plate takes 24 to 45 and a solid 20 to 29; at
! 6 steps a solid by splines beside a beam and a plate takes 404 in
! its second block.
!
! To read these results, the title names the models in azimuth order
! when they differ, for example 'rigid, beam, plate, solid blades'.
! The motion report gives the rigid bodies' energy and the hub's
! angle, read from the solution on the time of the revolutions. With
! flexible blades, it adds the tip of the first flexible blade and its
! azimuth, read from the solution on that blade's manifold, the corner
! of the tip at the leading edge and the lower face for a plate or a
! solid, and reports mass and ks, and with each_blade each blade_ks.
! The derivative table includes every design coordinate; with
! each_blade its name is the first column, followed by the mass
! derivative, the ks derivatives by expansion and reverse sweep, and
! each blade_ks derivative by expansion in azimuth order. The
! optimized report gives every thickness found and every component of
! mu_ks.
!
! Image 1 writes these numbers as records as well (telemetry_link,
! downlink), one JSON object a line, to rotorcraft_dynamics.jsonl,
! each flushed as it is written, so that a page reads them through
! the service while the run proceeds. The first record is the setup
! received. Each report then writes, with its scenario and, where
! designs are compared, initial or optimized: the march, the hub's
! angle, the energy and the hub's defect at every instant, with rigid
! blades the drivers' work, the energy less its first value and that
! work, the frame's largest force and the defects of the joints'
! pairs and of the balance relative to it, and with flexible blades
! the tip of the first flexible blade at every instant; the functions;
! a record of derivatives a design coordinate; the design found; and
! a record a monitored quantity, its value at every instant beside
! its least, its mean and its greatest. Each value is the one the
! report prints, before its format.
!
! The drawing lets us compare these thickness distributions with
! their motion, each body read from the solution on its manifold and
! each flexible blade, with its cap, from the solution on the blade's.
! The table's rigid bodies use their surface meshes; a rigid blade and
! a solid use a box at thickness(1), and a beam and a plate a box with
! the thickness of each strip. The points of a beam by Hermite cubics
! move with their beam sections, with deflection stored as a vector at
! each point; a beam by splines, whose solution stores the
! coefficients of its basis and not the slopes of its fields along the
! span, a plate and a solid move with their caps, their deflection not
! drawn. The files are rotor_<instant>.vtu and rotor.pvd for ParaView,
! or rotor_<scenario>_... for several scenarios. With meshes and
! the optimization, the initial design is marched, reported and drawn first
! as rotor_initial_*, then the design found as rotor_optimized_*.
! Each beam and plate is drawn at the thicknesses found for its own
! strips with each_blade. At 6 steps and 3 span points, a rigid blade
! and a beam by Hermite cubics are drawn on the join's solutions as on
! one manifold (9663c85), every point to 4.1e-14 m and every
! deflection to 4.0e-16 m. Drawn together, the rigid blade, the beams
! by splines and by Hermite cubics and the plate by splines place the
! table's bodies and the rigid blade at the points of that drawing to
! 3.3e-14 m, the beam by Hermite cubics deflected by up to 7.7e-4 m
! and the others not at all. Optimized with two strips of their own,
! the rigid blade and three beams are drawn as 26 bodies at both
! designs, each beam's box 2.07 cm high at the first instant at the
! initial design and 1.07 cm at the design found, its strips at 2 and
! at 1 cm and its chord pitched. README.md gives the run and drawing
! instructions.
!
! With lagrangian, the statement is written as a formula before its
! march, one equation a line: the residual R where no law is paired,
! the Lagrangian L where the laws are paired with their multipliers.
! The all-rigid rotor is a residual of 1068 laws, the rows of its 182
! coordinates, of their velocities and of their accelerations, and
! its 174 conditions at their three levels, and 712 initial data for
! its 26 bodies: 1781 lines of 1.99 MB, the same bytes as on one
! manifold (9663c85). The four beams with eight shared strips and
! sensitivities are a Lagrangian on each of five manifolds, the time
! of the revolutions and each beam's, written in turn: ks and the
! pairings of every body, elastic part and joint, of the initial data
! and of the design, each equation times its multiplier's component,
! 6436 lines of 5.3 MB, where the beams on one manifold were 6341. The
! tree is not written.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

program rotorcraft_dynamics

  use util_precision    , only : dp
  use util_verbosity    , only : set_verbosity
  use operation_manifold, only : continuous_manifold, discrete_manifold, interval, region, points, parameter
  use operation_expansion, only : expansion
  use operation_expression, only : expression, jet_form, FIRST_COORDINATE
  use operation_field   , only : continuous_field, discrete_field, integral, maximum, heaviside, united, union_at, &
       &                         operator(+), operator(-), operator(*), operator(/), exp, sqrt, sin, cos, max
  use operation_lagrangian, only : continuous_residual, discrete_residual, continuous_lagrangian, &
       &                           discrete_lagrangian, operator(+), operator(*), minimize_together, &
       &                           joined_lagrangian, joined_residual, START_HISTORY, START_TAYLOR, &
       &                           START_TAYLOR_TOP, START_COPY
  use operation_family  , only : family, dirk, bdf, adams, chain
  use operation_elasticity  , only : elastic_body, elastic_beam, elastic_plate, elastic_solid, beam_section, &
       &                             BODY_BEAM, BODY_PLATE, BODY_SOLID
  use shelf                 , only : body_mesh
  use elastic_hypotheses    , only : elastic_hypothesis
  use multibody_dynamics, only : rigid_body, mechanism, body_table, surface, spherical, revolute, &
       &                         cylindrical, fixed, rigid_link, revolute_driver, motion_driver, scissors, &
       &                         term_variation, travel_driver
  use rotorcraft_monitors, only : monitored, rotor_monitors
  use rotor_wake        , only : prescribed_wake
  use operation_finite_element, only : finite_element
  use view_bdf_loader   , only : bdf_surface
  use view_residual     , only : formula, tree
  use view_read_write   , only : bipartite_digraph, FIRST_PART
  use operation_newton      , only : newton
  use operation_elimination , only : elimination
  use operation_dense_direct, only : dense_direct
  use operation_gmres       , only : gmres
  use operation_gauss_seidel, only : gauss_seidel
  use operation_minimization, only : discrete_minimizer
  use telemetry_link        , only : command, downlink
  use util_generalized_eigenproblem           , only : generalized_eigenpairs

  implicit none

  real(dp), parameter :: pi = acos(-1.0_dp)
  real(dp), parameter :: ex(3) = [1.0_dp, 0.0_dp, 0.0_dp], ey(3) = [0.0_dp, 1.0_dp, 0.0_dp], &
       &                 ez(3) = [0.0_dp, 0.0_dp, 1.0_dp], origin(3) = 0.0_dp
  real(dp), parameter :: height = 0.9_dp
  ! the lower pitch link's spherical joints at zero azimuth, on the
  ! upper swashplate and on the upper link
  real(dp), parameter :: link_foot(3) = [0.278167359696_dp, 0.1606_dp, 0.43_dp], &
       &                 link_head(3) = [0.278167359696_dp, 0.1606_dp, height]
  ! the radius of the caps' outer face, where every blade is clamped to
  ! its cap: the surface of cap_0 (bcap0.bdf) spans 0.418 to 0.44 m
  ! along its axis, to HART-II's root cut-out, where its aerofoil
  ! begins; HART-II's blade is bolted to its hub at 0.15 m (DLR's rotor
  ! definition data). The blades' root is that face, so that no blade
  ! begins inside the hub
  real(dp), parameter :: cap_face = 0.44_dp
  ! the radii of the blades' root and of their tip, from the setup
  real(dp) :: root = cap_face, tip = 2.0_dp
  ! HART-II's blade as DLR tabulates it (structprop-hart2 of the rotor
  ! definition data), a row a station: the radius, the mass per unit
  ! length, the stiffnesses of the axis, the flap, the lag and the
  ! twist, the flapwise and the edgewise moments of the mass about the
  ! elastic axis, the offset of the centre of mass toward the leading
  ! edge, and the pretwist in degrees. Their sum is DLR's polar moment
  ! at every station.
  character(len=*), parameter :: hart_ii_stations = &
       & '0.0 3.67 1.26e8 3000 14000 380 0.0004 0.0004 0.0 4.24; ' // &
       & '0.075 3.67 1.26e8 3000 14000 380 0.0004 0.0004 0.0 4.24; ' // &
       & '0.15 1.57 2.11e7 675 3390 380 0.000052 0.00029 0.0 4.24; ' // &
       & '0.19 1.57 2.11e7 675 4420 442 0.000052 0.00029 0.0 4.24; ' // &
       & '0.24 1.72 2.11e7 675 5370 500 0.000052 0.00041 0.0006 4.24; ' // &
       & '0.29 1.71 2.05e7 594 5930 460 0.000045 0.00045 0.0018 4.24; ' // &
       & '0.34 1.67 2.11e7 480 6610 390 0.000035 0.00046 0.0019 4.24; ' // &
       & '0.39 1.47 1.87e7 400 5710 320 0.00003 0.00053 0.0044 4.24; ' // &
       & '0.415 1.45 1.69e7 290 5710 280 0.000024 0.00069 0.0029 4.24; ' // &
       & '0.44 0.95 1.17e7 250 5200 160 0.000017 0.00073 -0.0055 4.24; ' // &
       & '2.0 0.95 1.17e7 250 5200 160 0.000017 0.00073 -0.0055 -2.0'
  ! HART-II's NACA 23012, its moment coefficient about the quarter chord
  ! as DLR tabulates it (C81, NACA23012.C81 of the HART-II data): a row
  ! an angle of attack in degrees, its rows from -4 to 16 degrees and
  ! the row of -16, then C_m at the Mach numbers 0 and 0.2 to 0.8
  character(len=*), parameter :: hart_ii_moments = &
       & '-16 0.105 0.105 0.105 0.105 0.105 0.105 0.105 0.105; ' // &
       & '-4 -0.0075 -0.0075 -0.0075 -0.0075 -0.0065 -0.0105 -0.018 0.0238; ' // &
       & '-3 -0.0067 -0.0068 -0.007 -0.0072 -0.0073 -0.0089 -0.0124 0.0118; ' // &
       & '-2 -0.0069 -0.007 -0.0072 -0.0073 -0.0071 -0.0073 -0.0097 0; ' // &
       & '-1 -0.0071 -0.0073 -0.0074 -0.0075 -0.0077 -0.0081 -0.0067 -0.0107; ' // &
       & '0 -0.0074 -0.0075 -0.0077 -0.0077 -0.0084 -0.0089 -0.0043 -0.0217; ' // &
       & '1 -0.0079 -0.008 -0.0082 -0.0082 -0.0088 -0.0091 -0.003 -0.0311; ' // &
       & '2 -0.0083 -0.0085 -0.0087 -0.0087 -0.0092 -0.0093 -0.0035 -0.0426; ' // &
       & '3 -0.0089 -0.0091 -0.0093 -0.0093 -0.0093 -0.0079 -0.01 -0.055; ' // &
       & '4 -0.0095 -0.0096 -0.0099 -0.0099 -0.0094 -0.0054 -0.0224 -0.0682; ' // &
       & '5 -0.0092 -0.0093 -0.0096 -0.0096 -0.0085 -0.0003 -0.0387 -0.08; ' // &
       & '6 -0.0088 -0.009 -0.0092 -0.0092 -0.0075 0.0037 -0.0554 -0.09; ' // &
       & '7 -0.0081 -0.0083 -0.0085 -0.0084 -0.0039 0.002 -0.0669 -0.1027; ' // &
       & '8 -0.0073 -0.0074 -0.0076 -0.0076 -0.0003 -0.0055 -0.0784 -0.113; ' // &
       & '9 -0.0058 -0.0058 -0.006 -0.005 0.006 -0.0221 -0.0899 -0.1258; ' // &
       & '10 -0.0042 -0.0041 -0.0037 -0.0014 0.0124 -0.04 -0.0989 -0.138; ' // &
       & '11 -0.0017 -0.0012 -0.0001 0.0042 0.015 -0.0592 -0.1091 -0.15; ' // &
       & '12 0.0019 0.0033 0.0048 0.0103 0.0038 -0.0759 -0.1181 -0.162; ' // &
       & '13 0.0047 0.007 0.0086 0.0107 -0.0221 -0.0899 -0.1283 -0.175; ' // &
       & '14 0.0027 0.0035 -0.0047 -0.022 -0.0567 -0.1027 -0.1398 -0.186; ' // &
       & '15 -0.013 -0.0289 -0.0422 -0.0575 -0.0786 -0.113 -0.1501 -0.2; ' // &
       & '16 -0.0498 -0.0597 -0.0684 -0.0791 -0.0967 -0.1245 -0.1616 -0.21'
  ! the section of the beams of the written laws, the rectangle or the
  ! stations; the radius of the pitch bearing and the stiffness of the
  ! control there
  logical  :: sectioned
  real(dp) :: bearing, control_stiffness

  ! the setup, each entry declared once, and the records of the run
  ! (telemetry_link); the scenarios in the order they are marched
  type(command)      :: setup
  type(downlink)     :: link, vibration
  logical            :: vibration_opened = .false.
  character(len=12), parameter :: scenarios(5) = [character(len=12) :: 'hover', 'collective', 'longitudinal', &
       &                                           'lateral', 'custom']
  character(len=16)  :: blades(4), methods(4), scenario(5) = '', blocks
  character(len=:), allocatable :: meshes
  real(dp)           :: thickness(64) = 0.02_dp, yield, ks_weight, ks_bound, bounds(2), smoothness
  real(dp)           :: chord_bounds(2), chord_smoothness
  ! the chord of each strip of a beam of the generated laws, the first
  ! the chord of every other blade
  real(dp)           :: strip_chords(64) = 0.121_dp, chord = 0.121_dp
  integer            :: thickness_designs = 0, design_iterations, span_strips, chord_strips
  real(dp), allocatable :: given(:,:)
  integer            :: revolutions, every, span_points, strips, degrees(4), chord_cells, thickness_cells
  logical            :: sensitivities, optimize, lagrangian, pattern, each_blade, monitors, generated, chords
  logical            :: stiffness_fractions, frequencies

  ! the drivers: the hub's rate, the push rods' rate over it and the
  ! amplitudes of the custom scenario; the material of the blades
  real(dp) :: speed, rod_rate, rod_scale, rod_amplitude(3), density, modulus, poisson, lift_coefficient
  ! the push rods' motion, a sine or a rise to the scenario's amplitudes
  ! that then stays, and the revolutions of the rise
  character(len=8) :: rod_motion
  real(dp)         :: onset
  real(dp), parameter :: air_density = 1.225_dp
  ! gravity along -z, and the rate the flexible blades are given at the
  ! first instant, zero for their equilibrium
  real(dp) :: gravity, perturbation

  ! the air of the blade element: its pitch at three quarters of the
  ! radius and its twist in degrees, the slope of the lift, the drag
  ! polar; to optimize, the least thrust of each flexible beam, the
  ! rate of the power in the objective and the tolerance of the design
  logical  :: blade_element, pitch_of_cap, design_converged = .true.
  real(dp) :: pitch, twist, lift_slope, drag_polar(3), thrust_required, power_rate, design_tolerance
  ! the trim: the setting's pitch and cyclic pitch are the design, and the
  ! airframe's thrust and its moments about x and y meet their targets,
  ! each the mean over the window from trim_from to trim_to
  logical  :: trimming = .false.
  real(dp) :: trim_thrust, trim_moment_x, trim_moment_y, trim_from, trim_to
  type(discrete_field) :: trim_found
  character(len=8), parameter :: trim_controls(3) = [character(len=8) :: 'pitch', 'cyc_cos', 'cyc_sin']
  ! the angle of zero lift of the blade element and the precone of the
  ! blades, in radians
  real(dp) :: zero_lift, precone
  ! the beam's twist in the angle of attack, with the air's moment about
  ! the elastic axis: the section's moment coefficient about the quarter
  ! chord and the elastic axis's lead of the quarter chord, in m; with
  ! the table, its angles in degrees, its Mach numbers and its
  ! coefficients, a row an angle and a column a Mach number
  logical  :: elastic_twist, moment_tabulated
  ! Theodorsen's quasi-steady terms of the pitch rate in the blade element
  logical  :: quasi_steady
  real(dp) :: pitching_moment, axis_lead
  real(dp), parameter   :: moment_machs(8) = [0.0_dp, 0.2_dp, 0.3_dp, 0.4_dp, 0.5_dp, 0.6_dp, 0.7_dp, 0.8_dp]
  real(dp), allocatable :: moment_angles(:), moment_values(:,:)
  ! forward flight: the free stream's speed over the tip's, the shaft's
  ! tilt aft in radians and the stream's velocity on the hub's axes; the
  ! inflow of the blade element, on each annulus by the momentum theory
  ! of hover or over the disc by that of forward flight, uniform or
  ! linear in the hub's plane, the latter's mean induced ratio and its
  ! gradients along x and y over the radius; the speed of sound and the
  ! Mach number at which the lift slope is stated
  character(len=8) :: inflow_model
  real(dp) :: advance_ratio, shaft_angle, free_stream(3), inflow_mean, inflow_gradient(2)
  real(dp) :: sound_speed, slope_mach
  ! the setting's cyclic pitch, the coefficients of cos psi and sin psi
  ! in radians, and the induced inflow of hover over the disc, from
  ! which the inflow rises with the free stream
  real(dp) :: cyclic(2), inflow_hover
  ! the prescribed wake of inflow = vortices: its panels, its sheet and
  ! the laws of its circulations and inflows (rotor_wake)
  type(prescribed_wake) :: wake
  logical :: vortices = .false.
  ! the inflow of a wake, a row a radius: the radius, then the mean and
  ! the coefficients of cos n psi and sin n psi up to the harmonic
  ! wake_harmonics of the blade's azimuth, the table's columns so named
  integer, parameter :: wake_harmonics = 20
  character(len=8)   :: wake_columns(2 * wake_harmonics + 2)

  ! the march's intervals in turn, each of its scheme, its order, its
  ! revolutions, its steps a revolution and the steps it holds; and the
  ! start of the march
  character(len=32), allocatable :: schemes(:)
  character(len=12)              :: start
  real(dp)         , allocatable :: turns(:)
  integer          , allocatable :: steps(:), orders(:), interval_steps(:)
  integer                        :: num_intervals

  type(discrete_manifold) :: time_h
  type(discrete_residual)   :: R_h(size(scenario))
  type(discrete_lagrangian) :: L_h(size(scenario))
  type(discrete_field), allocatable :: estimates(:,:), solutions(:,:), scenario_estimates(:), scenario_solutions(:)
  type(mechanism)         :: rotors(size(scenario))
  type(continuous_field)  :: masses(4, size(scenario)), kss(4, size(scenario))
  type(continuous_field)  :: thrusts(4, size(scenario)), powers(4, size(scenario))
  type(continuous_field)  :: loads(4, size(scenario)), sections(4, size(scenario)), rises(4, size(scenario))
  integer, allocatable :: flexible(:), designed(:), np(:), tip_point(:)
  character(len=8), allocatable :: designs(:)
  character(len=:), allocatable :: models
  integer :: j, ns, num_instants, sets, k
  logical :: optimizing, continued, scene_sent = .false.
  integer :: extrapolation, extrapolation_of_space
  type(discrete_minimizer) :: M_h
  type(newton)             :: block_minimizer
  type(dense_direct)       :: direct
  logical                  :: lagrangian_stated

  ! THE SETUP, each entry declared once (telemetry_link): the model of
  ! each blade, its mesh and its thickness; the scenarios; the march;
  ! the functions; the design of the strips; and what is written. With
  ! --describe the program writes these entries as JSON and stops; else
  ! it reads name=value arguments or a file of such lines, each value
  ! checked against its entry, an entry no argument names at its
  ! default.
  wake_columns(1:2) = [character(len=8) :: 'radius', 'mean']
  do k = 1, wake_harmonics
     write (wake_columns(2 * k + 1), '(a, i0)') 'cos_', k
     write (wake_columns(2 * k + 2), '(a, i0)') 'sin_', k
  end do
  do k = 1, 4
     call setup % declare('blade_' // trim(azimuth(k - 1)), 'blades', 'rigid', &
          & [character(len=5) :: 'rigid', 'beam', 'plate', 'solid'], 'the model of the blade at ' // &
          & trim(azimuth(k - 1)) // ' degrees: rigid, a beam, a plate or a solid, each flexible blade on a &
          &manifold of its own')
     call setup % declare('method_' // trim(azimuth(k - 1)), 'blades', 'finite_element', &
          & [character(len=14) :: 'finite_element', 'isogeometric'], 'the mesh of the blade at ' // &
          & trim(azimuth(k - 1)) // ' degrees, independent of its law. finite_element: Hermite''s cubics &
          &along a beam''s span, the vertex jets of Bogner, Fox and Schmit on a plate''s quadrangles and the &
          &nodes of the degree in a solid''s hexahedra. isogeometric: a patch of splines of the degree', &
          & applies='blade_' // trim(azimuth(k - 1)) // '=beam|plate|solid')
     call setup % declare('degree_' // trim(azimuth(k - 1)), 'blades', 0, 'the degree of the shape functions &
          &of the blade at ' // trim(azimuth(k - 1)) // ' degrees; 0, 3 for a beam and a plate and 2 for a &
          &solid', low=0, applies='blade_' // trim(azimuth(k - 1)) // '=beam|plate|solid')
  end do
  call setup % declare('laws', 'blades', 'written', [character(len=9) :: 'written', 'generated'], 'the laws &
       &of the flexible blades. written: the strain energy of each kind written by hand (operation_elasticity); &
       &generated: each kind a hypothesis on the displacement of one placement of the blade''s box, its strain &
       &energy, mass, moments and stress generated from Green''s strain of the placement and its kinetic energy &
       &from the rate of the placement (elastic_hypotheses)', &
       & applies=any_blade('beam|plate|solid'))
  call setup % declare('span_points', 'blades', 9, 'the points of a flexible blade along its span; by &
       &isogeometric, span_points - 1 spans', low=2, applies=any_blade('beam|plate|solid'))
  call setup % declare('chord_cells', 'blades', 2, 'the cells across the chord of a plate or a solid', low=1, &
       & applies=any_blade('plate|solid'))
  call setup % declare('thickness_cells', 'blades', 1, 'the cells through the thickness of a solid', low=1, &
       & applies=any_blade('solid'))
  call setup % declare('thickness', 'blades', reshape([0.02_dp], [1, 1]), 'the thickness in m, each above &
       &zero: its first point for a rigid blade and a solid; its k-th point begins strip k of every beam and &
       &plate, a strip beyond its points at 0.02', &
       & low=[0.0_dp], high=[huge(1.0_dp)], least=1, most=64)
  call setup % declare('chord', 'blades', reshape([0.121_dp], [1, 1]), 'the chord in m, each above zero: its &
       &first point for a rigid blade, a plate, a solid and a beam of the written laws; its k-th point is strip k &
       &of every beam of the generated laws, and with chords its start, a strip beyond its points at 0.121', &
       & low=[0.0_dp], high=[huge(1.0_dp)], least=1, most=64)
  call setup % declare('section', 'blades', 'rectangle', [character(len=9) :: 'rectangle', 'stations'], 'the &
       &section of a beam of the written laws. rectangle: the solid rectangle of the chord and the thickness, of &
       &density, modulus and poisson; stations: the constants of a built section tabulated along the span in &
       &stations, linear between them, the beam''s mass at its centre of mass (operation_elasticity, beam_section)', &
       & applies=any_blade('beam'))
  call setup % declare('stations', 'blades', hart_ii_stations, 'the constants of the section along the span, a &
       &row a station, the radii ascending: the radius in m; the mass per unit length in kg/m; the stiffness &
       &of the axis in N, of the flap and of the lag in N m^2, about the chord and about the thickness, and of &
       &the twist in N m^2; the flapwise and the edgewise moments of the mass per unit length about the elastic &
       &axis, in kg m, about the chord and about the thickness; the offset of the centre of mass from the &
       &elastic axis toward the leading edge, in m; and the pretwist, the angle of the principal axes, in &
       &degrees, nose up. By default HART-II''s blade as DLR tabulates it (structprop-hart2), the hub''s arm &
       &from the shaft''s axis to the pitch bearing at 0.075 m included', &
       & columns=[character(len=12) :: 'radius', 'mass', 'axial', 'flap', 'lag', 'torsion', 'flapwise', 'edgewise', &
       &          'offset', 'pretwist'], choices=[character(len=1) :: '', '', '', '', '', '', '', '', '', ''], &
       & low=[0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, -huge(1.0_dp), -90.0_dp], &
       & high=[huge(1.0_dp), huge(1.0_dp), huge(1.0_dp), huge(1.0_dp), huge(1.0_dp), huge(1.0_dp), huge(1.0_dp), &
       &       huge(1.0_dp), huge(1.0_dp), 90.0_dp], least=2, most=100, applies='section=stations')
  call setup % declare('bearing', 'blades', 0.075_dp, 'the radius of the pitch bearing in m, HART-II''s 0.075: &
       &the arm inside it, from the root, belongs to the hub and does not pitch, so that it bears no moment of &
       &inertia about the span', low=0.0_dp, applies='section=stations')
  call setup % declare('control_stiffness', 'blades', 400.0_dp, 'the stiffness of the pitch control at the &
       &bearing, in N m/rad, AFDD''s 400 for HART-II: the energy k phi^2 / 2 of the twist at the bearing, the &
       &twist free at the root; 0 for a rigid control, the twist clamped at the root', low=0.0_dp, &
       & applies='section=stations')
  call setup % declare('root', 'blades', cap_face, 'the radius of the blades'' root in m, where each blade is &
       &clamped to its cap: 0.44, the outer face of the caps and HART-II''s root cut-out; down to 0, the shaft''s &
       &axis, for a beam of stations whose arm from the hub is part of its span', low=0.0_dp, high=cap_face)
  call setup % declare('tip', 'blades', 2.0_dp, 'the radius of the blades'' tip in m, beyond the root: &
       &HART-II''s 2.0', low=cap_face, open_low=.true.)
  call setup % declare('precone', 'blades', 0.0_dp, 'the precone in degrees: every blade''s span rises out of &
       &the hub''s plane by this angle about its root, the beam''s axes and a rigid blade''s placement turned &
       &with it; HART-II''s 2.5', low=-10.0_dp, high=10.0_dp)
  call setup % declare('speed', 'scenarios', 109.12_dp, 'the hub''s rate of turning, in rad/s; the bodies the &
       &table turns with the shaft start at this rate', low=0.0_dp, open_low=.true.)
  call setup % declare('advance_ratio', 'scenarios', 0.0_dp, 'the free stream''s speed over the tip''s, $\mu = &
       &V/(\Omega R)$: 0 in hover; HART-II''s 0.15. The stream blows along +x, so that a blade is aft at azimuth 0 &
       &and advancing at 90 degrees, and it needs inflow = uniform or linear', low=0.0_dp, high=0.5_dp, &
       & applies='aerodynamics=blade_element')
  call setup % declare('shaft_angle', 'scenarios', 0.0_dp, 'the shaft''s tilt aft out of the normal to the free &
       &stream, $\alpha_s$, in degrees: the stream on the hub''s axes is $V(\cos\alpha_s, 0, \sin\alpha_s)$, up &
       &through the disc when the shaft tilts aft, as in descent; HART-II''s 5.3 in the tunnel, 4.5 after the &
       &tunnel''s correction', low=-30.0_dp, high=30.0_dp, applies='aerodynamics=blade_element')
  call setup % declare('rod_rate', 'scenarios', 0.25_dp, 'the rate of the push rods'' sine over the hub''s rate: &
       &at 0.25 a rod rises from zero to its amplitude in one revolution', low=0.0_dp, open_low=.true.)
  call setup % declare('rod_motion', 'scenarios', 'sine', [character(len=8) :: 'sine', 'rise'], 'the push &
       &rods'' motion in each scenario of push rods. sine: each rod moves by its amplitude times sin(w t), w &
       &rod_rate times the hub''s rate. rise: each rod rises to its amplitude over onset revolutions by the &
       &smoothstep of degree 7, $35\tau^4 - 84\tau^5 + 70\tau^6 - 20\tau^7$, $\tau = t/T$, whose rate and &
       &acceleration vanish at both ends, and stays there: a steady swashplate, its collective and cyclic &
       &pitch', applies='collective=yes,longitudinal=yes,lateral=yes,custom=yes')
  call setup % declare('onset', 'scenarios', 8.0_dp, 'the revolutions of the rise by the smoothstep of degree 7: &
       &of the push rods with rod_motion = rise, and of the blade element''s free stream, cyclic pitch and induced &
       &inflow, which rise together from hover''s, so that the march begins from hover''s equilibrium; over 8 a &
       &step leaves 2.4e-4 of its change in free vibration in a mode of 0.785 per revolution damped by 0.85 per cent, &
       &HART-II''s first lag in the air. 0: the free stream and the cyclic pitch at once, and no rise of the &
       &rods', low=0.0_dp, applies='rod_motion=rise,aerodynamics=blade_element')
  call setup % declare('rod_scale', 'scenarios', 1.0_dp, 'the scale of the push rods'' amplitudes in the &
       &collective, longitudinal and lateral scenarios: 1, their amplitudes as stated, by which the collective &
       &turns the caps by 18.1 degrees in a revolution, beyond the linear range of the blade element; a fraction, &
       &such as 0.15, for manoeuvres of a few degrees', low=0.0_dp)
  call setup % declare('hover', 'scenarios', 'no', [character(len=3) :: 'no', 'yes'], 'yes: the push rods &
       &still, the rotor in hover, marched before every other scenario, so that to optimize hover states the &
       &objective and the manoeuvres that follow add their own bounds')
  call setup % declare('collective', 'scenarios', 'yes', [character(len=3) :: 'no', 'yes'], 'yes: the push &
       &rods at 90, 180 and 270 degrees move along z by 0.05 sin(w t) m each, w the push rods'' rate. Each &
       &scenario of yes is stated on manifolds of its own and marched in turn, hover, collective, longitudinal, &
       &lateral and custom in this order, the first stating the objective; one at least')
  call setup % declare('longitudinal', 'scenarios', 'no', [character(len=3) :: 'no', 'yes'], 'yes: the push &
       &rods move by 0.025, 0.025 and 0.05 m at 90, 180 and 270 degrees')
  call setup % declare('lateral', 'scenarios', 'no', [character(len=3) :: 'no', 'yes'], 'yes: the push rods &
       &move by 0.025, 0.05 and 0.025 m at 90, 180 and 270 degrees')
  call setup % declare('custom', 'scenarios', 'no', [character(len=3) :: 'no', 'yes'], 'yes: the push rods &
       &move by the amplitudes of rod_amplitude at 90, 180 and 270 degrees')
  call setup % declare('rod_amplitude', 'scenarios', reshape([0.05_dp, 0.05_dp, 0.05_dp], [1, 3]), 'the &
       &amplitudes of the push rods at 90, 180 and 270 degrees in the custom scenario, in m', &
       & low=[-huge(1.0_dp)], high=[huge(1.0_dp)], least=3, most=3, applies='custom=yes')
  call setup % declare('gravity', 'scenarios', 9.81_dp, 'the acceleration of gravity along -z, in m/s^2: &
       &9.81 on the earth; 0 for the turning blades alone, as the benchmarks state them', low=0.0_dp)
  call setup % declare('intervals', 'march', 'bdf 2 1 360', 'the intervals of the march in turn, a row each: &
       &its scheme, the backward differences, Adams-Moulton, or a diagonally implicit Runge-Kutta tableau, stiffly &
       &accurate; the order of the scheme, bdf and adams of 1 to 6, dirk of 2 to 4; the revolutions of the hub, &
       &a fraction where it holds a whole number of steps, such as 0.3333333333333333 at 360; and the steps a &
       &revolution. Each follows the one before it, and the revolutions of them all are a whole number', &
       & columns=[character(len=12) :: 'scheme', 'order', 'revolutions', 'steps'], &
       & choices=[character(len=16) :: 'bdf|adams|dirk', '', '', ''], &
       & low=[0.0_dp, 1.0_dp, 0.0_dp, 1.0_dp], high=[0.0_dp, 6.0_dp, huge(1.0_dp), huge(1.0_dp)], &
       & least=1, most=100, whole=[.false., .true., .false., .true.])
  call setup % declare('start', 'march', 'dirk', [character(len=12) :: 'dirk', 'lower_orders'], 'the &
       &instants near t = 0 whose history is shorter than their scheme reads. dirk: a DIRK of the scheme''s order, &
       &at least two, so that the first rates hold the scheme''s order. lower_orders: the scheme at the order the &
       &history admits, bdf(1) then bdf(2) for bdf(2), the first rates of first order. The first instant bears the &
       &initial data')
  call setup % declare('blocks', 'march', 'steps', [character(len=11) :: 'steps', 'revolutions'], 'steps: &
       &each step a block solved alone. revolutions: each revolution a block, solved by GMRES with one &
       &Gauss-Seidel sweep, its instants divided among the images where there are several and the blades &
       &are rigid')
  call setup % declare('kick', 'march', 0.0_dp, 'the rate given the flexible blades at the first instant, in &
       &m/s: kick (x/L)^2 along each axis of a blade, x from its root and L its span, and of a beam''s twist &
       &(kick/c) (x/L)^2 in rad/s, c its chord at the root. 0: each blade starts at rest at its equilibrium in &
       &the turning cap. Above 0: the blades vibrate freely about that equilibrium, and the run writes each flexible &
       &blade''s values at its points, the coefficients by isogeometric, and their first two rates at every &
       &instant and every digit to rotorcraft_free_vibration.jsonl, the free vibration from which its natural &
       &frequencies are read; 1e-4 keeps the vibration within the linear range', low=0.0_dp, &
       & applies=any_blade('beam|plate|solid'))
  call setup % declare('density', 'material', 2500.0_dp, 'the density of the blades, in kg/m^3', low=0.0_dp, &
       & open_low=.true.)
  call setup % declare('modulus', 'material', 70.0e9_dp, 'Young''s modulus of the blades, in Pa', low=0.0_dp, &
       & open_low=.true.)
  call setup % declare('poisson', 'material', 0.3_dp, 'Poisson''s ratio of the blades', low=-1.0_dp, &
       & high=0.5_dp, open_low=.true., open_high=.true.)
  call setup % declare('newton_tolerance', 'solver', 1.0e-13_dp, 'the tolerance of Newton''s method on each &
       &block; Newton also ends at the rounding of the residual, where no halving of the step decreases it', &
       & low=0.0_dp, open_low=.true.)
  call setup % declare('newton_chord', 'solver', 'yes', [character(len=3) :: 'no', 'yes'], 'yes: the jacobian &
       &of a block''s first Newton step for the steps after it, formed again after a step the line search &
       &shortens; no: formed at every step')
  call setup % declare('newton_chord_across', 'solver', 'yes', [character(len=3) :: 'no', 'yes'], 'with the &
       &chord method, yes: the jacobian last formed for the first step of the next block, formed again after a &
       &step that does not halve the residual, and a step against it that no halving decreases withdrawn, as &
       &where the block before was of another family, the start''s dirk before bdf; no: formed at the first step &
       &of each block')
  call setup % declare('newton_chord_tangents', 'solver', 'yes', [character(len=3) :: 'no', 'yes'], 'with the &
       &chord method across blocks, yes: the expansions along the design solved against the chord''s factors, &
       &refined by the exact jacobian''s products to the tolerance; no: each block''s exact jacobian factorised &
       &for them')
  call setup % declare('newton_chord_halving', 'solver', 'yes', [character(len=3) :: 'no', 'yes'], 'with the &
       &chord method, yes: the jacobian formed again after a step that does not halve the residual; no: only &
       &where the residual is below half its digits')
  call setup % declare('newton_order', 'solver', 1, 'the order of the iteration''s corrections, each a &
       &further solve against the same jacobian: 1, Newton''s method; 2, Chebyshev''s; the statement''s &
       &highest degree bounds it, and the chord method refuses an order above one', low=1, high=3)
  call setup % declare('newton_explicit', 'solver', 'yes', [character(len=3) :: 'no', 'yes'], 'yes: the &
       &jacobian stored as a matrix; no: a product with no stored matrix, which GMRES iterates', &
       & applies='blocks=revolutions')
  call setup % declare('continued', 'solver', 'yes', [character(len=3) :: 'no', 'yes'], 'yes: each block &
       &starts from the history''s extrapolation to its instants, read after the first instant, which bears &
       &the initial data, and the block after it from the estimate; no: from the program''s estimate, the &
       &rigid rotation', applies='blocks=steps')
  call setup % declare('extrapolation', 'solver', 'history', [character(len=10) :: 'history', 'taylor', 'taylor_top'], &
       & 'of a continued block, its unknowns of time alone: history, every component through the history''s &
       &instants; taylor, the value and the rates below the top by Taylor''s polynomial of the rates above &
       &them; taylor_top, the same reading the top rate', applies='blocks=steps')
  call setup % declare('extrapolation_of_space', 'solver', 'copy', [character(len=7) :: 'copy', 'history'], &
       & 'of a continued block, its fields of space: copy, the last instant''s; history, every component &
       &through the history''s instants', applies='blocks=steps')
  call setup % declare('equilibrated', 'solver', 'flexible', [character(len=8) :: 'flexible', 'yes', 'no'], &
       & 'the rows, then the columns, of the dense LU scaled to a largest entry of one, for rows of different &
       &units: flexible, where a blade is flexible; yes, always; no, no global scaling. Schur factors are locally &
       &scaled independently', applies='blocks=steps')
  call setup % declare('singular_tolerance', 'solver', spacing(1.0_dp), 'the least pivot of the dense LU, below &
       &which the matrix is singular', low=0.0_dp, open_low=.true., applies='blocks=steps')
  call setup % declare('block_triangular', 'solver', 'no', [character(len=3) :: 'no', 'yes'], 'yes: the &
       &matrix permuted to its block triangular form and its diagonal blocks alone factorized, for a scheme of &
       &several stages each reading the stages before it; no: the whole', applies='blocks=steps')
  call setup % declare('nested_dissection', 'solver', 'no', [character(len=3) :: 'no', 'yes'], &
       & 'yes: discover incidence separators and solve exact Schur complements, delaying unsafe local &
       &pivots to the shared solve; no: the direct solve without separators', applies='blocks=steps')
  call setup % declare('gmres_restart', 'solver', 60, 'the Krylov vectors of GMRES before it restarts', low=1, &
       & applies='blocks=revolutions')
  call setup % declare('gmres_tolerance', 'solver', 1.0e-10_dp, 'the tolerance of GMRES, relative to its first &
       &residual', low=0.0_dp, open_low=.true., applies='blocks=revolutions')
  call setup % declare('yield', 'functions', 350.0e6_dp, 'the yield stress, in Pa', low=0.0_dp, &
       & open_low=.true., applies=any_blade('beam|plate|solid'))
  call setup % declare('ks_bound', 'functions', 0.25_dp, 'the bound of the von Mises ratio: the failure index &
       &is the ratio''s square over its square, its smooth maximum at most one where the stress is within &
       &its bound', low=0.0_dp, open_low=.true., applies=any_blade('beam|plate|solid'))
  call setup % declare('lift_coefficient', 'scenarios', 0.0_dp, 'with the generated laws, the lift coefficient of &
       &each beam and plate: the work of the pressure (1/2) rho_air (Omega r)^2 C_L on its flap, at rho_air = &
       &1.225, across a plate''s chord as 3 (1 - eta)^2 from its leading edge, its centre at the quarter chord, &
       &and along a beam its chord times that; 0, no lift', low=0.0_dp, applies='laws=generated')
  call setup % declare('aerodynamics', 'aerodynamics', 'lift_coefficient', [character(len=16) :: &
       & 'lift_coefficient', 'blade_element'], 'the loads of the air on each flexible beam. lift_coefficient: &
       &under the generated laws the pressure of lift_coefficient alone, none where it is 0, and none under the &
       &written laws. blade_element: the &
       &blade element and momentum theory, of low cost and of low fidelity, on a beam of either laws: with &
       &inflow = annulus, in hover, on each annulus the inflow ratio &
       &$\lambda = (\sigma a/16)(\sqrt{1 + 32(\theta - \alpha_0)\bar r/(\sigma a)} - 1)$, $\sigma = 4c/(\pi R)$ the &
       &local solidity, $\theta$ the pitch of the setting and, with blade_pitch = cap, of the cap, and with &
       &elastic_twist = yes the beam''s twist more; uniform or &
       &linear over the disc in forward flight, as the entry inflow states; the velocity &
       &of the air relative to the section, the free stream less the inflow $\lambda\Omega R$ down the shaft and &
       &less the rate of the &
       &section''s point on the elastic axis, resolved on the cap''s axes into $U_T$ toward the leading edge and &
       &$U_P$ down through the section; the angle of attack $\alpha = \theta_s - \arctan(U_P/U_T)$, $\theta_s$ the &
       &pitch of the setting, the cap''s own pitch entering through its axes; the lift &
       &$L'' = \tfrac12\rho U^2 c\,a\,(\alpha - \alpha_0)$ across that velocity and the drag &
       &$D'' = \tfrac12\rho U^2 c\,(d_0 + d_1\alpha + d_2\alpha^2)$ along it, $U^2 = U_T^2 + U_P^2$ and $\alpha_0$ the &
       &angle of zero lift, $a$ by Prandtl and Glauert where sound_speed is stated, which give $(L''U_T - &
       &D''U_P)/U$ up the flap and $(L''U_P + D''U_T)/U$ on the lag; the &
       &thrust, the integral of the force along the shaft, and the power, $\Omega$ times the moment of the force &
       &about the shaft, of each flexible beam reported (Leishman, Principles of Helicopter Aerodynamics, ch. 3). &
       &The beam''s own twist enters the angle of attack and the annulus''s inflow with elastic_twist = yes, and &
       &never the disc''s. The &
       &airfoil begins at the caps'' &
       &outer face, 0.44, HART-II''s root cut-out', applies='laws=generated,' // any_blade('beam'))
  call setup % declare('pitch', 'aerodynamics', 8.0_dp, 'the pitch of the blade element at three quarters of &
       &the radius, in degrees: a setting, to which the cap''s own pitch adds through the cap''s axes. The &
       &setting''s pitch and its cyclic pitch turn a beam of stations about its span with its pretwist, so that &
       &its moments of inertia and its stiffness turn with the pitch the air reads', &
       & applies='aerodynamics=blade_element')
  call setup % declare('cyclic_cosine', 'aerodynamics', 0.0_dp, 'the cyclic pitch of the setting, the &
       &coefficient of $\cos\psi$, in degrees: the setting''s pitch at the blade''s azimuth $\psi$ is pitch + &
       &cyclic_cosine $\cos\psi$ + cyclic_sine $\sin\psi$, $\psi = 0$ with the blade aft; HART-II''s &
       &$\theta_{1c}$, 1.92 in the baseline case', low=-20.0_dp, high=20.0_dp, &
       & applies='aerodynamics=blade_element')
  call setup % declare('cyclic_sine', 'aerodynamics', 0.0_dp, 'the cyclic pitch of the setting, the &
       &coefficient of $\sin\psi$, in degrees, $\psi = 90$ on the advancing side; HART-II''s $\theta_{1s}$, &
       &-1.34 in the baseline case', low=-20.0_dp, high=20.0_dp, applies='aerodynamics=blade_element')
  call setup % declare('blade_pitch', 'aerodynamics', 'cap', [character(len=8) :: 'cap', 'setting'], 'the pitch &
       &of the annulus''s inflow. cap: the setting''s pitch and the pitch the swashplate gives the blade''s cap, &
       &read from the cap''s turning; setting: the setting''s pitch alone. In either the cap''s pitch enters the &
       &angle of attack through the cap''s axes, on which the velocity of the air is resolved, so that the push &
       &rods change the loads of the air', applies='aerodynamics=blade_element')
  call setup % declare('twist', 'aerodynamics', -8.0_dp, 'the linear twist of the blade element over the radius, &
       &in degrees: the pitch at $\bar r = r/R$ is pitch + twist $(\bar r - 0.75)$', &
       & applies='aerodynamics=blade_element')
  call setup % declare('lift_slope', 'aerodynamics', 5.73_dp, 'the slope $a$ of the section''s lift, per &
       &radian', low=0.0_dp, open_low=.true., applies='aerodynamics=blade_element')
  call setup % declare('zero_lift', 'aerodynamics', 0.0_dp, 'the section''s angle of zero lift $\alpha_0$, in &
       &degrees: the lift is $a(\alpha - \alpha_0)$; 0, a symmetric section; HART-II''s NACA 23012, from DLR''s &
       &C81 table at Mach 0.48, -1.10', low=-10.0_dp, high=10.0_dp, applies='aerodynamics=blade_element')
  call setup % declare('elastic_twist', 'aerodynamics', 'no', [character(len=8) :: 'no', 'yes'], 'the beam''s &
       &own twist in the blade element. yes: the twist $\phi$, nose up, enters the angle of attack, $\alpha = &
       &\theta + \phi - \phi_i$, and the annulus''s pitch, and the air''s moment about the elastic axis loads it, &
       &$\frac12\rho U^2 c^2 C_m - e L''$ per unit span, $C_m$ about the quarter chord and $e$ the elastic axis''s &
       &lead of it, so that the lift behind the axis turns the section nose down; the moment reaches the cap, its &
       &pitch link and the hub. It needs the beam of stations, whose torsion, offsets and control spring are DLR''s. &
       &no: neither, the twist out of the loads', applies='aerodynamics=blade_element')
  call setup % declare('moment_coefficient', 'aerodynamics', 'constant', [character(len=8) :: 'constant', &
       & 'table'], 'the section''s moment coefficient about the quarter chord, $C_m$. constant: pitching_moment at &
       &every angle of attack and Mach number; table: moment_table''s $C_m(\alpha, M)$ at the section''s angle of &
       &attack and Mach number $M = U / a$, a the sound_speed', applies='elastic_twist=yes')
  call setup % declare('pitching_moment', 'aerodynamics', 0.0_dp, 'the section''s moment coefficient about the &
       &quarter chord, $C_m$, nose up positive, with moment_coefficient = constant; HART-II''s NACA 23012, from &
       &DLR''s C81 table at Mach 0.4808 from -4 to 8 degrees, -0.0078, within 0.0046 of the table', low=-0.5_dp, &
       & high=0.5_dp, applies='elastic_twist=yes')
  call setup % declare('unsteady', 'aerodynamics', 'none', [character(len=12) :: 'none', 'quasi_steady'], 'the &
       &section''s unsteady aerodynamics. none: the loads of the angle of attack alone. quasi_steady: Theodorsen''s &
       &terms of the pitch rate with his lift deficiency C(k) = 1, $\dot\theta$ the rate of the section''s pitch and &
       &the beam''s twist: the angle of attack at three quarters of the chord, $\alpha + (c/2 + e)\dot\theta/U$, $e$ &
       &the elastic axis''s lead of the quarter chord, so that the lift, the drag and $C_m$ read it; and the apparent &
       &mass''s lift $\pi\rho (c/2)^2 U\dot\theta$ at three quarters of the chord, its moment about the elastic axis &
       &$-(c/2 + e)$ times it, the pitch''s damping. The terms of the plunge''s and the pitch''s accelerations are &
       &left out: HART-II''s apparent mass $\pi\rho (c/2)^2$ is 1.5 per cent of the section''s mass and its apparent &
       &polar moment 3 per cent of the section''s', applies='elastic_twist=yes')
  call setup % declare('moment_table', 'aerodynamics', hart_ii_moments, 'the section''s moment coefficient &
       &about the quarter chord, $C_m$, nose up positive, a row an angle of attack, the angles ascending: the &
       &angle in degrees, then $C_m$ at the Mach numbers 0, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7 and 0.8. $C_m$ is linear &
       &in the angle between the rows and in the Mach number between the columns, and constant beyond them, so &
       &that above Mach 0.8 the column of 0.8 applies. By default HART-II''s NACA 23012 as DLR tabulates it (C81), &
       &its rows from -4 to 16 degrees and the row of -16', &
       & columns=[character(len=8) :: 'angle', 'mach_0', 'mach_0.2', 'mach_0.3', 'mach_0.4', 'mach_0.5', &
       &          'mach_0.6', 'mach_0.7', 'mach_0.8'], choices=[character(len=1) :: '', '', '', '', '', '', '', &
       &          '', ''], low=[-180.0_dp, spread(-1.0_dp, 1, 8)], high=[180.0_dp, spread(1.0_dp, 1, 8)], &
       & least=2, most=64, applies='moment_coefficient=table')
  call setup % declare('axis_lead', 'aerodynamics', 0.0_dp, 'the elastic axis''s lead of the quarter chord, in &
       &m, toward the leading edge; HART-II''s 0.00535 outboard of 0.44 m (DLR''s structprop-hart2)', &
       & low=-0.1_dp, high=0.1_dp, applies='elastic_twist=yes')
  call setup % declare('drag_polar', 'aerodynamics', reshape([0.0081_dp, -0.0216_dp, 0.4_dp], [1, 3]), 'the &
       &section''s drag coefficient $d_0 + d_1\alpha + d_2\alpha^2$, $\alpha$ in radians, as $d_0$, $d_1$, $d_2$; &
       &by default the NACA 0012''s', low=[-huge(1.0_dp)], high=[huge(1.0_dp)], least=3, most=3, &
       & applies='aerodynamics=blade_element')
  call setup % declare('inflow', 'aerodynamics', 'annulus', [character(len=8) :: 'annulus', 'uniform', 'linear', &
       & 'wake', 'vortices'], &
       & 'the induced inflow of the blade element. annulus: the momentum theory of hover on each annulus, from &
       &the section''s pitch, for hover alone. uniform: the momentum theory of forward flight over the disc &
       &(Glauert), $\lambda_i = C_T/(2\sqrt{\mu_x^2 + \lambda^2})$, $\lambda = \lambda_i - \mu_z$, $\mu_x = \mu &
       &\cos\alpha_s$, $\mu_z = \mu\sin\alpha_s$, $C_T = T/(\rho\pi R^2(\Omega R)^2)$ of the thrust &
       &inflow_thrust. linear: that mean varied in the hub''s plane as Drees states it, $\lambda_i(1 + k_x x/R + &
       &k_y y/R)$, $k_x = \tfrac43(1 - \cos\chi - 1.8\mu_x^2)/\sin\chi$, $k_y = -2\mu_x$, $\chi = &
       &\arctan(\mu_x/\lambda)$ the skew of the wake, x and y the section''s point in the hub''s plane. wake: &
       &wake_inflow''s table over the radius and the blade''s azimuth, the inflow the blades'' wake induces, &
       &a prescribed wake''s from a march''s lift. vortices: the inflow of the &
       &blades'' prescribed wake as laws (rotor_wake): each blade''s bound circulation from its lift by Kutta and &
       &Joukowski, $\rho U \Gamma = L''$, and its panels'' circulations, the integrals of each panel''s tent times &
       &it, the wakes'' circulations travelling along the age on a sheet of their own, and the &
       &inflow they induce at the panels'' middles by Biot and Savart, every law paired with its multiplier', &
       & applies='aerodynamics=blade_element')
  call setup % declare('wake_panels', 'aerodynamics', 8, 'the panels of each lifting line of inflow = vortices, &
       &from the caps'' outer face to the tip, half as wide at the tip as at the face', low=2, &
       & applies='inflow=vortices')
  call setup % declare('wake_ages', 'aerodynamics', 2, 'the revolutions of age of the wake of inflow = &
       &vortices. The wake is placed in the flight after the rise of onset, and at the start every age bears &
       &the circulation of the start, so a revolution of the march is free of both when it follows the rise by &
       &more revolutions than these', low=1, applies='inflow=vortices')
  call setup % declare('wake_grading', 'aerodynamics', 0.0_dp, 'the grading c of the ages of inflow = &
       &vortices, phi(s) = Phi (s + c s^2) / (1 + c) of the sheet''s coordinate s, its elements at the blade 1 + &
       &2c times shorter than at the oldest age; 0 spaces the ages equally', low=0.0_dp, &
       & applies='inflow=vortices')
  call setup % declare('inflow_thrust', 'aerodynamics', 3300.0_dp, 'the thrust that sets the inflow of uniform and &
       &linear by momentum theory, and hover''s inflow from which wake rises, in N, and the inflow that places &
       &the vortices'' wake; HART-II''s trimmed 3300', &
       & low=0.0_dp, open_low=.true., applies='inflow=uniform|linear|wake|vortices')
  call setup % declare('trim', 'aerodynamics', 'no', [character(len=3) :: 'no', 'yes'], 'the trim of the setting: yes &
       &makes its pitch, cyclic_cosine and cyclic_sine the design, and the airframe''s thrust and its moments about x &
       &and y meet trim_thrust, trim_moment_x and trim_moment_y, each the mean over the window from trim_from to trim_to; &
       &it needs aerodynamics = blade_element and inflow = vortices, and no strips or chords designed with it')
  call setup % declare('trim_thrust', 'aerodynamics', 3300.0_dp, 'the airframe''s thrust the trim meets, in N: minus the &
       &mean of its force along z over the window; HART-II''s 3300', low=0.0_dp, open_low=.true., applies='trim=yes')
  call setup % declare('trim_moment_x', 'aerodynamics', 0.0_dp, 'the airframe''s moment about x the trim meets, about the &
       &hub''s centre at its height, in N m; HART-II''s 20', applies='trim=yes')
  call setup % declare('trim_moment_y', 'aerodynamics', 0.0_dp, 'the airframe''s moment about y the trim meets, about the &
       &hub''s centre at its height, in N m; HART-II''s 20', applies='trim=yes')
  call setup % declare('trim_from', 'aerodynamics', -1.0_dp, 'the start of the window of the trim, in revolutions: a value &
       &above zero counts from the march''s start, one at or below zero from its end, so -1 is the last revolution', &
       &applies='trim=yes')
  call setup % declare('trim_to', 'aerodynamics', 0.0_dp, 'the end of the window of the trim, in revolutions, counted as &
       &trim_from: 0 is the march''s end', applies='trim=yes')
  call setup % declare('wake_inflow', 'aerodynamics', '0 ' // repeat('0 ', 2 * wake_harmonics + 1), 'the &
       &induced inflow of inflow = wake, $\lambda_i$, down the shaft over $\Omega R$, a row a radius, the radii &
       &ascending: the radius in m, then the mean and the coefficients of $\cos n\psi$ and $\sin n\psi$ for n of &
       &1 to 20, $\lambda_i = \lambda_0 + \sum_n (\lambda_{nc}\cos n\psi + \lambda_{ns}\sin n\psi)$, $\psi$ the &
       &blade''s azimuth, aft at 0. Each is linear in the radius between the rows and constant beyond them', &
       & columns=wake_columns, choices=spread(' ', 1, 2 * wake_harmonics + 2), &
       & low=[0.0_dp, spread(-huge(1.0_dp), 1, 2 * wake_harmonics + 1)], &
       & high=spread(huge(1.0_dp), 1, 2 * wake_harmonics + 2), least=1, most=100, applies='inflow=wake')
  call setup % declare('sound_speed', 'aerodynamics', 0.0_dp, 'the speed of sound, in m/s, for the lift slope''s &
       &rise with the section''s Mach number by Prandtl and Glauert, $a\sqrt{1 - M_a^2}/\sqrt{1 - M^2}$, $M$ the &
       &section''s speed relative to the air over it and $M_a$ slope_mach; 0, the slope lift_slope at every Mach &
       &number. Lim et al.''s hover tip Mach number for HART-II, 0.641, gives 340.1 at 218 m/s', low=0.0_dp, &
       & applies='aerodynamics=blade_element')
  call setup % declare('slope_mach', 'aerodynamics', 0.0_dp, 'the Mach number at which lift_slope is stated: &
       &0.4808 for the fit of DLR''s C81 table at three quarters of HART-II''s tip Mach number', low=0.0_dp, &
       & high=0.9_dp, applies='aerodynamics=blade_element')
  call setup % declare('thrust', 'aerodynamics', 0.0_dp, 'to optimize, the least thrust of each flexible beam, &
       &its mean over the revolutions, in N; 0, no bound', low=0.0_dp, applies='aerodynamics=blade_element')
  call setup % declare('power_rate', 'aerodynamics', 0.0_dp, 'to optimize, the mass a watt of the power costs, &
       &in kg/W, such as the fuel of a mission per watt of its power: the objective is $\int (m + r_P P)\,dt$ over &
       &the revolutions, so that the design trades the power against the mass; 0, the mass alone', low=0.0_dp, &
       & applies='aerodynamics=blade_element')
  call setup % declare('ks_weight', 'functions', 100.0_dp, 'the weight of the smooth maximum of the failure &
       &index, which tends to the largest index as the weight grows', low=0.0_dp, open_low=.true., &
       & applies=any_blade('beam|plate|solid'))
  call setup % declare('strips', 'design', 1, 'the strips of each beam''s and plate''s span, the thickness of &
       &each a design coordinate; 1, the uniform blade, one thickness over the span. 32 or 64 strips on 33 &
       &span_points fall evenly on the points of the span''s quadrature, two or one a strip', low=1, high=64, &
       & applies=any_blade('beam|plate'))
  call setup % declare('chord_strips', 'design', 1, 'the strips across each plate''s chord, each strip of the &
       &span divided into a row of them, the thickness of each a design coordinate, h1..h<strips x chord_strips> &
       &across the chord first; strips x chord_strips at most 48', low=1, high=48, applies=any_blade('plate'))
  call setup % declare('each_blade', 'design', 'no', [character(len=3) :: 'no', 'yes'], 'with strips, no: the &
       &beams and the plates share their strips; yes: each has its own, and each flexible blade''s smooth &
       &maximum is reported and, to optimize, bounded alone', applies=any_blade('beam|plate'))
  call setup % declare('study', 'design', 'physics', [character(len=12) :: 'physics', 'sensitivity', &
       & 'optimization'], 'what is attached to the laws: physics, the laws alone, each strip''s thickness &
       &pinned at its value; sensitivity, the pins kept and the functions attached, the multiplier of each pin &
       &the derivative of the mass and of the smooth maximum along its thickness; optimization, the pins &
       &removed and the mass attached as the objective, the stress within its bound in each scenario, each &
       &strip within the least and the greatest thickness and adjacent strips of a blade at most smoothness &
       &apart; sensitivity and optimization read the strips of a beam or a plate', applies=any_blade('beam|plate'))
  call setup % declare('least_thickness', 'design', 0.01_dp, 'the least thickness of a strip, in m', &
       & low=0.0_dp, open_low=.true., applies='study=optimization')
  call setup % declare('greatest_thickness', 'design', 0.02_dp, 'the greatest thickness of a strip, in m', &
       & low=0.0_dp, open_low=.true., applies='study=optimization')
  call setup % declare('smoothness', 'design', 1.0e-3_dp, 'the largest difference of adjacent strips of the &
       &same blade, in m', low=0.0_dp, applies='study=optimization')
  call setup % declare('chords', 'design', 'no', [character(len=3) :: 'no', 'yes'], 'with strips and the &
       &generated laws, yes: the chord of each beam''s strip a design coordinate too, c1..c<strips> or with &
       &each_blade c<deg>_<k>, the planform of the blade; no: the chord fixed', applies='laws=generated')
  call setup % declare('design_iterations', 'design', 50, 'to optimize, the most iterates of the design''s &
       &iteration', low=1, applies='study=optimization')
  call setup % declare('design_tolerance', 'design', 1.0e-10_dp, 'to optimize, the tolerance of the design''s &
       &iteration, relative to its first stationarity and to its first objective. Where the iteration ends at its &
       &most iterates short of it, the run reports the last design it accepted, with ended = most_iterates', &
       & low=0.0_dp, open_low=.true., applies='study=optimization')
  call setup % declare('least_chord', 'design', 0.06_dp, 'the least chord of a strip, in m', low=0.0_dp, &
       & open_low=.true., applies='chords=yes')
  call setup % declare('greatest_chord', 'design', 0.121_dp, 'the greatest chord of a strip, in m', low=0.0_dp, &
       & open_low=.true., applies='chords=yes')
  call setup % declare('chord_smoothness', 'design', 1.0e-2_dp, 'the largest difference of the chords of &
       &adjacent strips of the same blade, in m', low=0.0_dp, applies='chords=yes')
  call setup % declare('monitors', 'output', 'yes', [character(len=3) :: 'no', 'yes'], 'yes: the monitored &
       &quantities of each scenario, the shaft''s torque, power and force, the airframe''s force, the &
       &drivers'' power, the defects of the principle of virtual work and each pitch link''s and servo''s &
       &force, with their least, mean and greatest over the instants')
  call setup % declare('lagrangian', 'output', 'no', [character(len=3) :: 'no', 'yes'], 'yes: the statement &
       &of each scenario, its Lagrangian or its residual on each manifold in turn, written as a formula, one &
       &equation a line, to rotor_lagrangian.txt')
  call setup % declare('jacobian_pattern', 'output', 'no', [character(len=3) :: 'no', 'yes'], 'yes: the pattern &
       &of the jacobian of each scenario, a record: the laws and the unknowns each reads along the fields, and &
       &the entries of the linearization of the second block of the march (the first where it is the only &
       &one), each column with its unknown and its manifold')
  call setup % declare('modes', 'output', 'no', [character(len=3) :: 'no', 'yes'], 'yes: in hover, the natural &
       &frequencies of the assembly up to 16 times 109.12 rad/s, a record: the march linearized at its last &
       &instant, each relation of its family read as the rate of a mode, u'' = (lambda + Omega G) u, G the &
       &rotation about the shaft of the bodies that turn with the hub and none of the others, gives the generalized &
       &eigenproblem (A + lambda B) x = 0, whose eigenpairs nearest shifts along the imaginary axis are found by Arnoldi''s &
       &method (util_generalized_eigenproblem); each mode with its frequency, its decay, the fraction of its kinetic energy in &
       &each body and in each field of a flexible blade, and the residual of its eigenpair', applies='hover=yes')
  call setup % declare('stiffness_fractions', 'output', 'no', [character(len=3) :: 'no', 'yes'], 'yes: with kick above 0, &
       &each beam''s and solid''s free-vibration record also writes the second variation of each term of its Lagrangian, &
       &its kinetic, potential and gravitational energies, at the nodes of the first instant (multibody_dynamics, &
       &second_variation) and its jet at those nodes at every instant, from which the stiffness of each of its &
       &modes is divided among the terms; about 24 MB more a blade and a scenario &
       &at 33 span points and 641 instants. A plate''s strain energy reads w_xy, its derivative along the span and &
       &the chord, which its solution does not store at the nodes, and a plate is refused', &
       & applies=any_blade('beam|solid'))
  call setup % declare('meshes', 'output', '', 'the directory of the bodies'' surface meshes, the case''s &
       &data/mesh; none, no drawing')
  call setup % declare('every', 'output', 10, 'the stride of the instants drawn', low=1)
  call setup % receive('rotorcraft_dynamics')

  ! the values received: the models, methods and degrees in azimuth
  ! order, the scenarios of yes in the order of scenarios, and the
  ! thicknesses given, the strips beyond them at 0.02
  do k = 1, 4
     blades(k)  = setup % word('blade_' // trim(azimuth(k - 1)))
     methods(k) = setup % word('method_' // trim(azimuth(k - 1)))
     degrees(k) = setup % whole('degree_' // trim(azimuth(k - 1)))
  end do
  j = 0
  do k = 1, size(scenarios)
     if (setup % word(scenarios(k)) == 'no') cycle
     j = j + 1
     scenario(j) = scenarios(k)
  end do
  given = setup % points('thickness')
  thickness(1:size(given, 2)) = given(1, :)
  if (any(thickness <= 0.0_dp)) error stop 'rotorcraft_dynamics: each thickness is above zero'
  given = setup % points('chord')
  strip_chords(1:size(given, 2)) = given(1, :)
  if (any(strip_chords <= 0.0_dp)) error stop 'rotorcraft_dynamics: each chord is above zero'
  chord = strip_chords(1)
  span_points     = setup % whole('span_points')
  chord_cells     = setup % whole('chord_cells')
  thickness_cells = setup % whole('thickness_cells')
  blocks          = setup % word('blocks')
  yield           = setup % number('yield')
  ks_bound        = setup % number('ks_bound')
  ks_weight       = setup % number('ks_weight')
  span_strips     = setup % whole('strips')
  chord_strips    = setup % whole('chord_strips')
  strips          = span_strips * chord_strips
  each_blade      = setup % word('each_blade') == 'yes'
  generated       = setup % word('laws') == 'generated'
  sensitivities   = setup % word('study') == 'sensitivity'
  optimize        = setup % word('study') == 'optimization'
  bounds          = [setup % number('least_thickness'), setup % number('greatest_thickness')]
  smoothness      = setup % number('smoothness')
  chords          = setup % word('chords') == 'yes'
  design_iterations = setup % whole('design_iterations')
  design_tolerance  = setup % number('design_tolerance')
  chord_bounds    = [setup % number('least_chord'), setup % number('greatest_chord')]
  chord_smoothness = setup % number('chord_smoothness')
  monitors        = setup % word('monitors') == 'yes'
  lagrangian      = setup % word('lagrangian') == 'yes'
  pattern         = setup % word('jacobian_pattern') == 'yes'
  stiffness_fractions = setup % word('stiffness_fractions') == 'yes'
  frequencies     = setup % word('modes') == 'yes'
  meshes          = setup % word('meshes')
  every           = setup % whole('every')

  ! the drivers and the material of the blades
  speed         = setup % number('speed')
  lift_coefficient = setup % number('lift_coefficient')
  blade_element   = setup % word('aerodynamics') == 'blade_element'
  pitch           = setup % number('pitch')
  cyclic          = (pi / 180.0_dp) * [setup % number('cyclic_cosine'), setup % number('cyclic_sine')]
  trimming        = setup % word('trim') == 'yes'
  trim_thrust     = setup % number('trim_thrust')
  trim_moment_x   = setup % number('trim_moment_x')
  trim_moment_y   = setup % number('trim_moment_y')
  trim_from       = setup % number('trim_from')
  trim_to         = setup % number('trim_to')
  pitch_of_cap    = blade_element .and. setup % word('blade_pitch') == 'cap'
  twist           = setup % number('twist')
  zero_lift       = (pi / 180.0_dp) * setup % number('zero_lift')
  elastic_twist   = blade_element .and. setup % word('elastic_twist') == 'yes'
  pitching_moment = setup % number('pitching_moment')
  axis_lead       = setup % number('axis_lead')
  lift_slope      = setup % number('lift_slope')
  given           = setup % points('drag_polar')
  drag_polar      = given(1, :)
  thrust_required = setup % number('thrust')
  power_rate      = setup % number('power_rate')
  rod_rate      = setup % number('rod_rate')
  rod_motion    = setup % word('rod_motion')
  onset         = setup % number('onset')
  if (rod_motion == 'rise' .and. .not. onset > 0.0_dp) error stop 'rotorcraft_dynamics: the push rods rise &
       &over onset revolutions; onset > 0'
  rod_scale     = setup % number('rod_scale')
  given         = setup % points('rod_amplitude')
  rod_amplitude = given(1, :)
  density       = setup % number('density')
  modulus       = setup % number('modulus')
  poisson       = setup % number('poisson')
  root          = setup % number('root')
  tip           = setup % number('tip')
  precone       = (pi / 180.0_dp) * setup % number('precone')
  if (.not. tip > root) error stop 'rotorcraft_dynamics: the tip lies beyond the root; tip > root'
  ! forward flight: the free stream on the hub's axes, and the induced
  ! inflow over the disc by momentum theory where it is not each
  ! annulus's of hover
  advance_ratio   = setup % number('advance_ratio')
  shaft_angle     = (pi / 180.0_dp) * setup % number('shaft_angle')
  inflow_model    = setup % word('inflow')
  sound_speed     = setup % number('sound_speed')
  slope_mach      = setup % number('slope_mach')
  ! the moment coefficient of the twist's air, the constant or the
  ! table's, a row an angle and a column a Mach number
  moment_tabulated = elastic_twist .and. setup % word('moment_coefficient') == 'table'
  quasi_steady     = elastic_twist .and. setup % word('unsteady') == 'quasi_steady'
  if (moment_tabulated) then
     given         = setup % points('moment_table')
     moment_angles = given(1, :)
     moment_values = transpose(given(2:, :))
     if (any(moment_angles(2:) <= moment_angles(:size(moment_angles) - 1))) error stop 'rotorcraft_dynamics: &
          &the angles of moment_table ascend'
     if (.not. sound_speed > 0.0_dp) error stop 'rotorcraft_dynamics: the table of the moment coefficient reads &
          &the Mach number; sound_speed > 0'
  end if
  free_stream     = (advance_ratio * speed * tip) * [cos(shaft_angle), 0.0_dp, sin(shaft_angle)]
  inflow_mean     = 0.0_dp
  inflow_gradient = 0.0_dp
  inflow_hover    = 0.0_dp
  if (blade_element) then
     if (advance_ratio > 0.0_dp .and. inflow_model == 'annulus') error stop 'rotorcraft_dynamics: the inflow of &
          &each annulus is hover''s; in forward flight, inflow = uniform or linear'
     if (inflow_model /= 'annulus') call disc_inflow(setup % number('inflow_thrust'))
     vortices = inflow_model == 'vortices'
     if (vortices) then
        ! the panels from the caps' outer face to the tip, half as wide at
        ! the tip as at the face, r_c + (R - r_c) (0.6 s + 0.4 sin(pi s /
        ! 2)) at s of 0 to 1 in equal steps, and the wake placed in the
        ! flight by Glauert's inflow of inflow_thrust
        block
          integer :: n, j
          n = setup % whole('wake_panels')
          call wake % place([(cap_face + (tip - cap_face) * (0.6_dp * j / real(n, dp) + 0.4_dp &
               &              * sin(0.5_dp * pi * j / real(n, dp))), j = 0, n)], speed=speed, chord=chord, &
               &            precone=precone, advance_ratio=advance_ratio, shaft_angle=shaft_angle, &
               &            thrust=setup % number('inflow_thrust'), density=air_density, &
               &            age=2.0_dp * pi * setup % whole('wake_ages'), viscosity=1.5e-5_dp, &
               &            grading=setup % number('wake_grading'))
        end block
     end if
  end if
  ! a beam of stations: of the written laws, Hermite's cubics with a
  ! point at every station, no strips to design and no stress, since
  ! the stations do not state the section's fibres
  sectioned         = setup % word('section') == 'stations' .and. any(blades == 'beam')
  if (elastic_twist .and. .not. (sectioned .and. setup % word('laws') == 'written')) error stop &
       & 'rotorcraft_dynamics: the twist in the blade element needs the beam of stations, section = stations and &
       &laws = written'
  bearing           = setup % number('bearing')
  control_stiffness = setup % number('control_stiffness')
  if (sectioned) then
     associate (radii => setup % column('stations', 'radius'))
       if (any(radii(2:) <= radii(:size(radii) - 1))) error stop 'rotorcraft_dynamics: the radii of the stations &
            &ascend'
     end associate
     if (generated) error stop 'rotorcraft_dynamics: a beam of stations is of the written laws; laws = written'
     if (any(blades == 'plate' .or. blades == 'solid')) error stop 'rotorcraft_dynamics: the stations state a &
          &beam''s section; with a plate or a solid flexible, section = rectangle'
     if (any(blades == 'beam' .and. methods /= 'finite_element')) error stop 'rotorcraft_dynamics: a beam of &
          &stations has a point at every station, by Hermite''s cubics; method = finite_element'
     if (strips > 1) error stop 'rotorcraft_dynamics: a beam of stations has no thickness to design; strips = 1'
     if (sensitivities .or. optimize) error stop 'rotorcraft_dynamics: the stations do not state the section''s &
          &fibres, so the stress the study bounds is not stated; study = physics'
     if (control_stiffness > 0.0_dp .and. .not. (bearing > root .and. bearing < tip)) error stop &
          & 'rotorcraft_dynamics: the control''s spring acts at the bearing, within the span; root < bearing < tip, &
          &or control_stiffness = 0 for a rigid control'
  end if
  if (root < cap_face .and. .not. sectioned) error stop 'rotorcraft_dynamics: a blade begins at the caps'' outer &
       &face, 0.44, unless a flexible beam of stations takes in the arm from the hub; root = 0.44, or section = &
       &stations with a beam'
  gravity       = setup % number('gravity')
  perturbation  = setup % number('kick')
  if (stiffness_fractions .and. perturbation > 0.0_dp .and. any(blades == 'plate')) error stop 'rotorcraft_dynamics: &
       &stiffness_fractions divides the stiffness of a beam''s or a solid''s modes; a plate''s strain energy reads w_xy, its derivative &
       &along the span and the chord, which its solution does not store at the nodes (multibody_dynamics, &
       &second_variation)'

  ! the march's intervals, each after the one before it, and its start;
  ! each interval holds a whole number of steps, its revolutions times
  ! its steps a revolution, and revolutions counts the revolutions of
  ! them all, a whole number
  schemes        = setup % words('intervals', 'scheme')
  orders         = nint(setup % column('intervals', 'order'))
  turns          = setup % column('intervals', 'revolutions')
  steps          = nint(setup % column('intervals', 'steps'))
  num_intervals  = size(schemes)
  interval_steps = nint(turns * real(steps, dp))
  if (any(interval_steps < 1 .or. abs(turns * real(steps, dp) - real(interval_steps, dp)) > 1.0e-9_dp)) &
       & error stop 'rotorcraft_dynamics: each interval of the march holds a whole number of steps, its &
       &revolutions times its steps a revolution, one at least'
  if (abs(sum(turns) - real(nint(sum(turns)), dp)) > 1.0e-9_dp .or. nint(sum(turns)) < 1) &
       & error stop 'rotorcraft_dynamics: the intervals of the march cover a whole number of revolutions'
  if (any(schemes(1:num_intervals) == 'dirk' .and. orders(1:num_intervals) < 2)) error stop &
       & 'rotorcraft_dynamics: a DIRK of the march is tabulated at orders 2, 3 and 4'
  if (any(schemes(1:num_intervals) == 'dirk' .and. orders(1:num_intervals) > 4)) error stop &
       & 'rotorcraft_dynamics: a DIRK of the march is tabulated at orders 2, 3 and 4'
  revolutions = nint(sum(turns(1:num_intervals)))
  start       = setup % word('start')
  if (setup % whole('newton_order') > 1 .and. setup % word('newton_chord') == 'yes') error stop &
       & 'rotorcraft_dynamics: an order above one reads the derivatives of the jacobian at each step, which &
       &the chord method does not form; newton_chord = no for newton_order above one'

  ! the records, written by image 1 as the run proceeds, the setup
  ! received first
  if (this_image() == 1) then
     call link % open('rotorcraft_dynamics.jsonl')
     call setup % send(link)
  end if

  ! flexible lists the flexible blades in azimuth order, each on a
  ! manifold of its own, and designed those of them the strips design:
  ! the beams and the plates, a solid's thickness being its region's.
  ! Each flexible blade is discretized by its own method and degree, a
  ! degree of zero 2 for a solid and 3 for a beam or a plate; models
  ! names the choice in the run's titles.
  flexible = pack([(k, k = 1, 4)], blades /= 'rigid')
  designed = pack([(k, k = 1, 4)], blades == 'beam' .or. blades == 'plate')
  if (strips > 1 .and. size(flexible) > 0 .and. size(designed) == 0) &
       & error stop 'rotorcraft_dynamics: the strips design the thickness of a beam or a plate; a solid''s &
       &thickness is its region''s'
  where (degrees == 0 .and. blades == 'solid') degrees = 2
  where (degrees == 0) degrees = 3
  models   = trim(blades(1))
  if (any(blades /= blades(1))) models = trim(blades(1)) // ', ' // trim(blades(2)) // ', ' // trim(blades(3)) &
       & // ', ' // trim(blades(4))

  ! To vary thickness, give every beam and plate the shared
  ! h1..h<strips>, or with each_blade give each its own h<deg>_<k>
  ! through strip. designs orders the strips from root to tip, then the
  ! blades by azimuth. Rigid blades and solids add no design coordinates.
  sets = 1
  if (each_blade) sets = size(designed)
  allocate(designs(0))
  if (strips > 0 .and. size(designed) > 0) then
     if (each_blade) then
        designs = [((strip('h', designed(j), k), k = 1, strips), j = 1, sets)]
     else
        designs = [(numbered('h', k), k = 1, strips)]
     end if
  end if
  thickness_designs = size(designs)
  ! with chords, the chord of every strip after the thicknesses, in
  ! the same order: a beam's section is the box's, which the generated
  ! laws integrate; a plate's chord is its mesh's
  if (chord_strips > 1 .and. (any(blades == 'beam') .or. strips > 48)) error stop 'rotorcraft_dynamics: &
       &chord_strips divide a plate''s chord, and a beam has none; strips x chord_strips at most 48'
  if (chords) then
     if (.not. generated) error stop 'rotorcraft_dynamics: chords vary the section the generated laws &
          &integrate; laws = generated'
     if (any(blades == 'plate')) error stop 'rotorcraft_dynamics: chords vary a beam''s section; a plate''s &
          &chord is its mesh''s'
     if (each_blade) then
        designs = [designs, ((strip('c', designed(j), k), k = 1, strips), j = 1, sets)]
     else
        designs = [designs, (numbered('c', k), k = 1, strips)]
     end if
  end if
  ! the trim takes the controls as its design: the strips and chords
  ! stay at their setup values
  if (trimming) then
     if (sensitivities .or. optimize) error stop 'rotorcraft_dynamics: a trim is neither a sensitivity nor an &
          &optimization'
     if (.not. blade_element .or. .not. vortices) error stop 'rotorcraft_dynamics: the trim needs aerodynamics = &
          &blade_element and inflow = vortices'
     designs = trim_controls
  end if
  ! a sensitivity or an optimization attaches its terms to the pins of
  ! the strips, which a setup without them does not have
  if ((sensitivities .or. optimize) .and. size(designs) == 0) &
       & error stop 'rotorcraft_dynamics: a sensitivity or an optimization study reads the strips of a beam or a &
       &plate blade'

  ! the scenarios listed, each on manifolds of its own: the time of the
  ! revolutions, and the product of that time with the region of each
  ! flexible blade, one estimate and one solution on each
  ns = count(len_trim(scenario) > 0)
  if (ns == 0) error stop 'rotorcraft_dynamics: the setup lists a scenario at least'
  num_instants = sum(interval_steps(1:num_intervals)) + 1
  allocate(np(size(flexible)), tip_point(size(flexible)))
  allocate(estimates(1 + size(flexible) + merge(1, 0, vortices), size(scenario)), &
       &   solutions(1 + size(flexible) + merge(1, 0, vortices), size(scenario)))
  optimizing = strips > 0 .and. optimize .and. size(designed) > 0

  ! the convergence of every solve and of the design's iteration
  ! printed by image 1
  if (this_image() == 1) call set_verbosity(1)

  ! THE MINIMIZER M_h, paired with each L_h once L_h is stated
  ! (operation_minimization).
  ! Each block of instants is solved by Newton's method, by default to
  ! 1e-13.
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
  ! The history's extrapolation estimates a step, not a revolution.
  ! The setup's solver entries choose each of these: Newton's
  ! tolerance, its chord method within and across blocks, its order and
  ! its stored jacobian; the LU's equilibration, its least pivot and its
  ! block triangular form; GMRES's restart and tolerance; and whether a
  ! step is continued, and from which start.
  continued = trim(blocks) == 'steps' .and. setup % word('continued') == 'yes'
  select case (setup % word('extrapolation'))
  case ('taylor')
     extrapolation = START_TAYLOR
  case ('taylor_top')
     extrapolation = START_TAYLOR_TOP
  case default
     extrapolation = START_HISTORY
  end select
  extrapolation_of_space = START_COPY
  if (setup % word('extrapolation_of_space') == 'history') extrapolation_of_space = START_HISTORY
  if (trim(blocks) == 'steps') then
     select case (setup % word('equilibrated'))
     case ('flexible')
        direct = dense_direct(equilibrated=size(flexible) > 0, block_triangular=setup % word('block_triangular') &
             &                == 'yes')
     case default
        direct = dense_direct(equilibrated=setup % word('equilibrated') == 'yes', &
             &                block_triangular=setup % word('block_triangular') == 'yes')
     end select
     direct % nested_dissection = setup % word('nested_dissection') == 'yes'
     direct % singular_tolerance = setup % number('singular_tolerance')
     block_minimizer = newton(elimination(direct), tolerance=setup % number('newton_tolerance'), &
          &                   chord=setup % word('newton_chord') == 'yes', &
          &                   chord_across_blocks=setup % word('newton_chord_across') == 'yes', &
          &                   chord_halving=setup % word('newton_chord_halving') == 'yes', &
          &                   chord_tangents=setup % word('newton_chord_tangents') == 'yes')
  else
     block_minimizer = newton(gmres(gauss_seidel(1), restart=setup % whole('gmres_restart'), &
          &                         tolerance=setup % number('gmres_tolerance')), &
          &                   tolerance=setup % number('newton_tolerance'), chord=setup % word('newton_chord') == 'yes', &
          &                   chord_across_blocks=setup % word('newton_chord_across') == 'yes', &
          &                   chord_halving=setup % word('newton_chord_halving') == 'yes')
     block_minimizer % explicit = setup % word('newton_explicit') == 'yes'
  end if
  block_minimizer % higher_order_jacobian_product = setup % whole('newton_order')

  ! to optimize with the bodies drawn, the initial design marched,
  ! reported and drawn first, beside the design found
  if (optimizing .and. len_trim(meshes) > 0) then
     do j = 1, ns
        call stated(scenario(j), j == 1, R_h(j), L_h(j), lagrangian_stated, estimates(:, j), rotors(j), &
             & masses(:, j), kss(:, j), thrusts(:, j), powers(:, j), loads(:, j), sections(:, j), rises(:, j), &
             & time_h, initial=.true.)
        if (.not. scene_sent) call scene_record(rotors(j))
        scene_sent = .true.
        if (this_image() == 1) print '(a, a, a, a, a)', 'the march of the rotor, ', models, ' blades, ', &
             & trim(scenario(j)), ', the initial design'
        M_h = discrete_minimizer(R_h(j), block_minimizer)
        call R_h(j) % minimize(estimates(:, j), solutions(:, j), continued=continued, &
             & start=extrapolation, start_of_space=extrapolation_of_space, by=M_h)
        call reported(scenario(j), ns == 1, rotors(j), masses(:, j), kss(:, j), thrusts(:, j), powers(:, j), &
             & loads(:, j), sections(:, j), rises(:, j), solutions(:, j), 'initial')
     end do
  end if
  do j = 1, ns
     call stated(scenario(j), j == 1, R_h(j), L_h(j), lagrangian_stated, estimates(:, j), rotors(j), masses(:, j), &
          & kss(:, j), thrusts(:, j), powers(:, j), loads(:, j), sections(:, j), rises(:, j), time_h)
  end do
  if (.not. scene_sent) call scene_record(rotors(1))

  ! the minimizer of every block: the march over the blocks, and the
  ! minimizer of a block, of the Lagrangian or of the residual stated
  if (lagrangian_stated) then
     M_h = discrete_minimizer(L_h(1), block_minimizer, design_iterations=design_iterations, &
          &                   design_tolerance=design_tolerance)
  else
     M_h = discrete_minimizer(R_h(1), block_minimizer, design_iterations=design_iterations, &
          &                   design_tolerance=design_tolerance)
  end if
  if (this_image() == 1) print '(a)', tree(M_h)

  ! each marched in turn; to optimize, the one design of them all
  if (optimizing) then
     if (this_image() == 1) print '(*(a))', 'the design of the rotor, ', models, ' blades, of the scenarios', &
          & (' ' // trim(scenario(j)), j = 1, ns)
     ! the estimates and the solutions of the scenarios' joins, one on
     ! the manifold of each part, scenario by scenario
     k = size(estimates, 1)
     allocate(scenario_estimates(k * ns), scenario_solutions(k * ns))
     do j = 1, ns
        scenario_estimates((j - 1) * k + 1:j * k) = estimates(:, j)
     end do
     call minimize_together(L_h(1:ns), scenario_estimates, scenario_solutions, continued=continued, &
          & start=extrapolation, start_of_space=extrapolation_of_space, by=M_h, converged=design_converged)
     if (this_image() == 1 .and. .not. design_converged) print '(a)', 'the design iteration ended at its most &
          &iterates short of its tolerance; the design reported is the last it accepted'
     do j = 1, ns
        solutions(:, j) = scenario_solutions((j - 1) * k + 1:j * k)
     end do
     do j = 1, ns
        call reported(scenario(j), ns == 1, rotors(j), masses(:, j), kss(:, j), thrusts(:, j), powers(:, j), &
             & loads(:, j), sections(:, j), rises(:, j), solutions(:, j), 'optimized')
     end do
  else
     do j = 1, ns
        if (this_image() == 1) print '(a, a, a, a)', 'the march of the rotor, ', models, ' blades, ', &
             & trim(scenario(j))
        if (lagrangian_stated) then
           call L_h(j) % minimize(estimates(:, j), solutions(:, j), continued=continued, &
                & start=extrapolation, start_of_space=extrapolation_of_space, by=M_h)
        else
           call R_h(j) % minimize(estimates(:, j), solutions(:, j), continued=continued, &
                & start=extrapolation, start_of_space=extrapolation_of_space, by=M_h)
        end if
     end do
     do j = 1, ns
        call reported(scenario(j), ns == 1, rotors(j), masses(:, j), kss(:, j), thrusts(:, j), powers(:, j), &
             & loads(:, j), sections(:, j), rises(:, j), solutions(:, j))
     end do
     if (frequencies .and. this_image() == 1) then
        do j = 1, ns
           if (trim(scenario(j)) /= 'hover') cycle
           block
             integer          , allocatable :: rows(:), columns(:), parts(:)
             real(dp)         , allocatable :: weights(:)
             character(len=32), allocatable :: unknowns(:)
             if (lagrangian_stated) then
                call L_h(j) % block_linearization(L_h(j) % num_blocks(), solutions(:, j), rows, columns, &
                     & weights, unknowns, parts)
             else
                call R_h(j) % block_linearization(R_h(j) % num_blocks(), solutions(:, j), rows, columns, &
                     & weights, unknowns, parts)
             end if
             call natural_modes(scenario(j), rows, columns, weights, unknowns, solutions(1, j))
           end block
        end do
     end if
     if (trimming .and. this_image() == 1) then
        trim_found = solutions(1, 1) % fields(trim_controls)
        print '(a, 3es24.16)', 'trim: pitch, cyclic cosine, cyclic sine, in degrees = ', trim_found % value(1, :)
     end if
  end if
  if (this_image() == 1) call link % close()
  if (this_image() == 1 .and. vibration_opened) call vibration % close()

contains

  ! The condition that one blade at least is of one of the models, the
  ! models separated by |: an entry of the flexible blades applies
  ! where one is flexible
  function any_blade(models) result(condition)
    character(len=*), intent(in)  :: models
    character(len=:), allocatable :: condition
    integer :: k
    condition = ''
    do k = 0, 3
       if (k > 0) condition = condition // ','
       condition = condition // 'blade_' // trim(azimuth(k)) // '=' // models
    end do
  end function any_blade

  ! The induced inflow over the disc by the momentum theory of forward
  ! flight (Glauert): the net ratio lambda, positive down through the
  ! disc, that solves lambda + mu_z = C_T / (2 sqrt(mu_x^2 + lambda^2)),
  ! by Newton's method from hover's sqrt(C_T / 2); its induced part the
  ! mean; and with inflow = linear Drees's gradients along x and y over
  ! the radius from the skew of the wake, chi = arctan(mu_x / lambda),
  ! none in hover, where the skew vanishes. Invalid input: linear with
  ! the net inflow up through the disc, where the skew passes 90 degrees
  ! and Drees's gradients are not stated
  subroutine disc_inflow(inflow_thrust)
    real(dp), intent(in) :: inflow_thrust
    real(dp) :: coefficient, along, through, ratio, step, skew
    integer  :: k
    coefficient = inflow_thrust / (air_density * pi * tip**2 * (speed * tip)**2)
    along       = advance_ratio * cos(shaft_angle)
    through     = advance_ratio * sin(shaft_angle)
    ratio       = sqrt(coefficient / 2.0_dp)
    inflow_hover = ratio
    do k = 1, 60
       step  = (ratio + through - coefficient / (2.0_dp * sqrt(along**2 + ratio**2))) &
            & / (1.0_dp + coefficient * ratio / (2.0_dp * (along**2 + ratio**2)**1.5_dp))
       ratio = ratio - step
       if (abs(step) <= 1.0e-15_dp * max(abs(ratio), 1.0e-3_dp)) exit
    end do
    if (abs(step) > 1.0e-12_dp) error stop 'rotorcraft_dynamics: the momentum theory of forward flight found no &
         &inflow; state another inflow_thrust or shaft_angle'
    inflow_mean = coefficient / (2.0_dp * sqrt(along**2 + ratio**2))
    if (inflow_model == 'linear' .and. along > 0.0_dp) then
       if (.not. ratio > 0.0_dp) error stop 'rotorcraft_dynamics: Drees''s linear inflow is stated for a net &
            &inflow down through the disc; here the stream''s rise through it exceeds the induced inflow'
       skew            = atan2(along, ratio)
       inflow_gradient = [(4.0_dp / 3.0_dp) * (1.0_dp - cos(skew) - 1.8_dp * along**2) / sin(skew), &
            &             -2.0_dp * along]
    end if
  end subroutine disc_inflow

  !===================================================================!
  ! ONE SCENARIO STATED on manifolds of its own: the time of the
  ! revolutions, which bears the bodies, the rigid blades and the
  ! joints, and the product of that time with the region of each
  ! flexible blade, which bears that blade alone and reads its cap by
  ! the pullbacks of the cap's unknowns; the push rods' amplitudes of
  ! the scenario, the functions, the statement of each manifold
  ! discretized by the method of its blade, the join of the
  ! discretizations, and the estimate on each manifold. The statement
  ! is a Lagrangian, L_h, where the laws are paired with their
  ! multipliers, for the sensitivities or the optimization of strips
  ! of beams and plates, and a residual, R_h, otherwise;
  ! lagrangian_stated tells which. To optimize, every scenario bounds
  ! ks, or with each_blade each blade's ks; the first states mass and
  ! the inequalities on the thicknesses alone. initial requests a march
  ! at the setup's thicknesses so that its motion can be compared with
  ! the design found.
  !===================================================================!

  subroutine stated(name, first, R_h, L_h, lagrangian_stated, estimates, rotor, masses, kss, thrusts, powers, &
       &            loads, sections, rises, time_h, initial)

    character(len=*)         , intent(in)  :: name
    logical                  , intent(in)  :: first
    type(discrete_residual)  , intent(out) :: R_h
    type(discrete_lagrangian), intent(out) :: L_h
    logical                  , intent(out) :: lagrangian_stated
    type(discrete_field)     , intent(out) :: estimates(:)
    type(mechanism)          , intent(out) :: rotor
    type(continuous_field)   , intent(out) :: masses(4), kss(4), thrusts(4), powers(4)
    type(continuous_field)   , intent(out) :: loads(4), sections(4), rises(4)
    type(discrete_manifold)  , intent(out) :: time_h
    logical                  , intent(in), optional :: initial

    type(continuous_manifold)   :: omegas(0:4), starts(0:4), left(4)
    type(discrete_manifold)     :: omegas_h(0:4)
    type(region)                :: area
    type(body_mesh)             :: blade_mesh(4)
    type(expansion)             :: along_design
    real(dp)                    :: root_corner(3), tip_corner(3), corner(3), nearest
    real(dp), allocatable       :: place(:)
    integer                     :: cells(3), body, nf
    type(continuous_field), allocatable :: extra(:)
    type(continuous_field)      :: x(4), y(4), z(4), h(4), jets(4), level, chord_along(4), pressure
    type(continuous_field)      :: t, motion, lambda, nu, kappa, mu_ks, mu_bounds, mu_smooth, pieces(4)
    ! the trim: the three means of the airframe over the window of time,
    ! their law with its multiplier, and the window's ends
    type(continuous_field)      :: thrust_mean, moment_x_mean, moment_y_mean, mu_trim
    type(continuous_residual)   :: trim_law
    real(dp)                    :: window_start, window_end
    type(continuous_field), allocatable :: stresses(:), coordinates_of_design(:), limits(:)
    type(continuous_residual)   :: r, g, b, d, stressed, within, smooth
    type(continuous_residual)   :: residuals(0:5)
    type(continuous_lagrangian) :: motion_lagrangian, statements(0:5)
    ! with inflow = vortices, each blade's laws of the wake and their
    ! multiplier, the sheet's image, its coordinates, its faces and the
    ! laws there with theirs
    type(continuous_residual)   :: wake_laws(4), sheet_laws, edge_laws, start_laws
    type(continuous_field)      :: lambda_wake, lambda_sheet, lambda_edge, lambda_start, sheet_t, sheet_s
    type(continuous_manifold)   :: sheet_edge, sheet_start
    type(discrete_manifold)     :: sheet_h
    integer                     :: parts
    ! the air's unknowns on the s-th flexible blade's manifold, the lift,
    ! the drag and the moment about the elastic axis per unit of span;
    ! the laws of the blade element that state them, and their multiplier
    type(continuous_field)      :: lift_of(4), drag_of(4), moment_of(4), lambda_air
    ! with inflow = vortices, the bound circulation per unit of span on
    ! the s-th flexible blade's manifold, an unknown with its law of
    ! Kutta and Joukowski, which the panels' circulations integrate
    type(continuous_field)      :: bound_of(4)
    ! the loads of the air on the beam per unit of span, the air's
    ! unknowns times the airfoil's step at the caps' face
    type(continuous_field)      :: lift_load, drag_load, moment_load
    type(continuous_field)      :: lift_law(4), drag_law(4), moment_law(4)
    type(continuous_residual)   :: air_laws(4)
    logical                     :: aerodynamic(4)
    type(discrete_residual)     :: residual_parts(0:5)
    type(discrete_lagrangian)   :: lagrangian_parts(0:5)
    type(chain)                 :: march
    type(body_table)            :: table
    real(dp)                    :: settled(4)
    type(surface)               :: drawn_surface
    type(rigid_body), allocatable :: part(:)
    type(rigid_body)            :: rigid(4)
    type(elastic_body)          :: elastic_blades(4)
    type(elastic_hypothesis)    :: hypotheses(4)
    type(continuous_field)      :: section
    type(continuous_field)      :: radius, rbar, pitch_at, sigma, inflow, attack, dynamic, lift_per, drag_per, lag_per
    type(continuous_field)      :: chord_axis(3), rise, perturbed_rate
    type(continuous_field)      :: on_line(3), placed_point(3), elastic_point(3), point_rate(3), cap_axes(3,3)
    type(continuous_field)      :: air_velocity(3), force_of_air(3), section_pitch, tangential, perpendicular
    type(continuous_field)      :: speed_ratio, inflow_angle, speed_squared, relative_speed, flap_per
    type(continuous_field)      :: pitch_rate, apparent_lift
    type(continuous_field)      :: half_tangent, quarter_tangent, slope_of_lift, moment_per
    type(continuous_field)      :: rod_levels(3), stream_levels(3), stream_rise
    logical                     :: rising
    type(mechanism)             :: blade_frame
    real(dp)                    :: hub_root(3)
    type(continuous_field), allocatable :: rates(:)
    type(continuous_field), allocatable :: air(:)
    type(rigid_body)            :: cap_on_blade
    logical                     :: pulled_cap
    type(continuous_field)      :: airfoil
    real(dp)                    :: axes(3,3), blade_centre(3), blade_mass, blade_inertia(3,3)
    type(continuous_field)      :: mu_thrust, lift_density(4), power_density(4), costs(4), shortfalls(4)
    type(continuous_residual)   :: lifted
    real(dp)                    :: amplitude(3)
    type(points)                :: instants
    character(len=:), allocatable :: file
    integer :: k, s, o, i, j, lower, upper, cap, rod, unit
    logical :: marched

    marched = .false.
    if (present(initial)) marched = initial
    lagrangian_stated = .false.
    aerodynamic       = .false.
    nf = size(flexible)

    select case (trim(name))
    case ('hover')
       amplitude = [0.0_dp, 0.0_dp, 0.0_dp]
    case ('collective')
       amplitude = rod_scale * [0.05_dp, 0.05_dp, 0.05_dp]
    case ('longitudinal')
       amplitude = rod_scale * [0.025_dp, 0.025_dp, 0.05_dp]
    case ('lateral')
       amplitude = rod_scale * [0.025_dp, 0.05_dp, 0.025_dp]
    case ('custom')
       amplitude = rod_amplitude
    case default
       error stop 'rotorcraft_dynamics: the scenario is hover, collective, longitudinal, lateral or custom'
    end select

    ! THE MANIFOLDS. The time of the revolutions, omegas(0), bears the
    ! unknowns of the rigid bodies. A flexible blade's motion needs an
    ! instant and a place in its space: along its span for a beam, over
    ! its span and chord for a plate, and through its thickness too for
    ! a solid, in the axes of its cap, x from its root, y across the
    ! chord from its middle and z across the thickness from its middle.
    ! The s-th flexible blade lies on omegas(s), that time times its
    ! space, and on no other manifold. With strips every manifold has
    ! the design coordinates, which the parts of a join share. Each space
    ! is discretized by its blade's method and degree: the elements of
    ! degree 3 of the vertex jets for a beam and a plate (Hermite's
    ! cubic, Bogner, Fox and Schmit's) and the values of the degree for
    ! a solid (2), or a patch of splines of the degree (3 for a beam and
    ! a plate, 2 for a solid), span_points - 1 spans along the span,
    ! chord_cells across the chord and thickness_cells through the
    ! thickness.
    ! the instants of the march: equally spaced where every interval
    ! has the same steps a revolution, else each interval's own
    if (all(steps(1:num_intervals) == steps(1))) then
       instants = points(num_instants)
    else
       instants = points(instant_positions())
    end if
    ! the derivatives by the expansion of order one; to optimize, by the
    ! reverse sweeps alone, the hessian by its BFGS update
    if ((sensitivities .and. .not. optimize) .or. trimming) then
       along_design = expansion(order=1)
    else
       along_design = expansion(order=0)
    end if
    omegas(0) = over_time()
    if (size(designs) > 0) then
       omegas_h(0) = omegas(0) % discretize(time=instants, design=along_design)
    else
       omegas_h(0) = omegas(0) % discretize(time=instants)
    end if
    time_h      = omegas_h(0)
    root_corner = [0.0_dp, -chord / 2.0_dp, -thickness(1) / 2.0_dp]
    tip_corner  = [tip - root, chord / 2.0_dp, thickness(1) / 2.0_dp]
    corner      = [tip_corner(1), root_corner(2), root_corner(3)]
    cells       = [span_points - 1, chord_cells, thickness_cells]
    do s = 1, nf
       k    = flexible(s)
       body = kind_of(blades(k))
       if (body == BODY_BEAM .and. .not. generated) then
          area = region(interval(0.0_dp, tip - root))
       else
          area = region('blade')
       end if
       ! the blade's mesh by its method, its points and its shape
       ! functions, C0 for a solid and C1 for a beam and a plate
       ! (body_mesh, the shelf); a beam of stations with a point at
       ! every station
       if (body == BODY_BEAM .and. sectioned) then
          blade_mesh(s) = body_mesh(methods(k), body, root_corner(1:body), tip_corner(1:body), degrees(k), &
               & cells(1:body), at=station_points())
       else
          blade_mesh(s) = body_mesh(methods(k), body, root_corner(1:body), tip_corner(1:body), degrees(k), &
               & cells(1:body))
       end if
       omegas(s) = over_time(area)
       if (size(designs) > 0) then
          omegas_h(s) = omegas(s) % discretize(time=instants, space=blade_mesh(s) % points, design=along_design)
       else
          omegas_h(s) = omegas(s) % discretize(time=instants, space=blade_mesh(s) % points)
       end if
       x(s) = omegas(s) % coordinate('x')
       if (body >= BODY_PLATE) y(s) = omegas(s) % coordinate('y')
       if (body == BODY_SOLID) z(s) = omegas(s) % coordinate('z')
       left(s) = omegas(s) % boundary(x(s), 0.0_dp)
       ! the points of an instant, and the one at the corner of the tip
       ! at the leading edge and the lower face, whose value the mesh
       ! states there
       np(s)        = omegas_h(s) % num_cells()
       tip_point(s) = 1
       nearest      = huge(1.0_dp)
       do j = 1, np(s)
          place = omegas_h(s) % position(omegas_h(s) % point_of(1, j))
          if (sum((place(2:1 + body) - corner(1:body))**2) < nearest) then
             nearest      = sum((place(2:1 + body) - corner(1:body))**2)
             tip_point(s) = j
          end if
       end do
    end do
    do j = 0, nf
       starts(j) = omegas(j) % boundary(omegas(j) % coordinate('t'), 0.0_dp)
    end do
    t = omegas(0) % coordinate('t')

    ! THE BODIES: the table's, those of a rate turning with the shaft at
    ! the hub's speed about z, the others at rest, on the
    ! time of the revolutions
    rotor = mechanism(t, gravity=[0.0_dp, 0.0_dp, -gravity])
    table = settled_table(settled)
    if (first .and. this_image() == 1) print '(a, 4f10.5, a)', ' the lower pitch links settled about their joints'' &
         &line by', settled, ' rad'
    allocate(part(size(table % name)))
    do k = 1, size(table % name)
       call rotor % body(omegas(0), part(k), trim(table % name(k)), table % centre(:, k), table % mass(k), &
            & table % inertia(:, :, k), angular_velocity=merge(speed, 0.0_dp, table % rate(k) /= 0.0_dp) * ez)
    end do
    ! the rise of each cap's chord axis out of the plane of the hub,
    ! sin(theta) of its pitch theta as the hub turns about z alone, on
    ! the time of the revolutions (pitch_record)
    do k = 1, 4
       chord_axis = part(table % row('cap_' // trim(azimuth(k - 1)))) % direction(turned(ey, k - 1))
       rises(k)   = chord_axis(3)
    end do

    ! Build the thickness of each beam and plate along its span, on its
    ! own manifold, before stating its motion: the shared h1..h<strips>,
    ! or with each_blade its own set, in the order of designed; without
    ! strips thickness(1). Within each set, h = h_1 + sum over j > 1 of
    ! (h_j - h_(j-1)) H(x - x_j), with x_j the inner edge of strip j.
    do s = 1, nf
       k = flexible(s)
       if (kind_of(blades(k)) == BODY_SOLID) cycle
       if (strips > 0) then
          o = 0
          if (each_blade) o = (findloc(designed, k, 1) - 1) * strips
          if (chord_strips == 1) then
             h(s) = omegas(s) % coordinate(designs(o + 1))
             do j = 2, strips
                h(s) = h(s) + (omegas(s) % coordinate(designs(o + j)) &
                     & - omegas(s) % coordinate(designs(o + j - 1))) &
                     & * heaviside(x(s) - real(j - 1, dp) * (tip - root) / real(strips, dp))
             end do
          else
             h(s) = thickness_on_grid(omegas(s), x(s), y(s), o)
          end if
       else
          h(s) = continuous_field(omegas(s), [thickness(1)])
       end if
       ! the chord along the span, of the same strips after the
       ! thicknesses, or the setup's: a beam's strip by strip, a step
       ! only where a strip's chord differs from the one before it
       chord_along(s) = continuous_field(omegas(s), [chord])
       if (.not. chords .and. kind_of(blades(k)) == BODY_BEAM) then
          do j = 2, strips
             if (strip_chords(j) == strip_chords(j - 1)) cycle
             chord_along(s) = chord_along(s) + (strip_chords(j) - strip_chords(j - 1)) &
                  & * heaviside(x(s) - real(j - 1, dp) * (tip - root) / real(strips, dp))
          end do
       end if
       if (chords) then
          o = thickness_designs
          if (each_blade) o = o + (findloc(designed, k, 1) - 1) * strips
          chord_along(s) = omegas(s) % coordinate(designs(o + 1))
          do j = 2, strips
             chord_along(s) = chord_along(s) + (omegas(s) % coordinate(designs(o + j)) &
                  & - omegas(s) % coordinate(designs(o + j - 1))) &
                  & * heaviside(x(s) - real(j - 1, dp) * (tip - root) / real(strips, dp))
          end do
       end if
    end do
    ! Each blade lies along its cap's azimuth, with chord across it and
    ! thickness along z. A rigid blade keeps thickness(1), its plate
    ! mass and inertia, and unknowns of time alone. A flexible blade is
    ! an elastic body (operation_elasticity) of its kind on its own
    ! manifold, fixed to its cap: it adds the fields of its space, the
    ! pullbacks of its cap's unknowns and the conditions fixing its root
    ! to its cap.
    do k = 1, 4
       s = findloc(flexible, k, 1)
       pulled_cap = .false.
       if (allocated(air)) deallocate(air)
       select case (trim(blades(k)))
       case ('rigid')
          if (precone == 0.0_dp .and. .not. sectioned) then
             call rotor % body(omegas(0), rigid(k), 'blade_' // trim(azimuth(k - 1)), &
                  & turned([(root + tip) / 2.0_dp, 0.0_dp, height], k - 1), &
                  & density * thickness(1) * (tip - root) * chord, plate(k - 1), angular_velocity=speed * ez)
          else
             ! risen by the precone, or of the stations' mass and moments
             call rigid_blade(k - 1, blade_centre, blade_mass, blade_inertia)
             call rotor % body(omegas(0), rigid(k), 'blade_' // trim(azimuth(k - 1)), blade_centre, blade_mass, &
                  & blade_inertia, angular_velocity=speed * ez)
          end if
          cycle
       case default
          if (generated) then
             ! the hypothesis of the kind on one placement of the box, the
             ! laws generated (elastic_hypotheses); a solid's thickness is
             ! its region's
             section = continuous_field(omegas(s), [thickness(1)])
             if (kind_of(blades(k)) /= BODY_SOLID) section = h(s)
             hypotheses(k) = elastic_hypothesis(omegas(s), 'blade_' // trim(azimuth(k - 1)), kind_of(blades(k)), &
                  & interval(0.0_dp, tip - root), chord_along(s), section, density, modulus, poisson)
             elastic_blades(k) = hypotheses(k) % elastic(chord)

             ! the lift on the flap, a load the blade's mass does not
             ! scale, on the blade's placement so that its cap bears it
             ! too (multibody_dynamics, elastic): the pressure of the air
             ! at the speed of the section, its centre at the quarter
             ! chord, the leading edge at y = c/2 (the blade element
             ! follows the laws)
             if (.not. blade_element .and. lift_coefficient > 0.0_dp) then
                if (kind_of(blades(k)) == BODY_SOLID) error stop 'rotorcraft_dynamics: the lift acts on a beam''s &
                     &or a plate''s flap; a solid has no lift'
                pressure = (0.5_dp * air_density * speed**2 * lift_coefficient) * (x(s) + root) * (x(s) + root)
                if (kind_of(blades(k)) == BODY_PLATE) then
                   pressure = pressure * (3.0_dp / chord**2) * (y(s) + chord / 2.0_dp) * (y(s) + chord / 2.0_dp)
                else
                   pressure = pressure * chord_along(s)
                end if
                air = [continuous_field(omegas(s), [0.0_dp]), continuous_field(omegas(s), [0.0_dp]), pressure]
             end if
          else if (trim(blades(k)) == 'beam' .and. sectioned) then
             ! the section of the stations, turned with its pretwist by the
             ! setting's pitch the blade element reads, its collective and
             ! its cyclic pitch, so that the moments of inertia and the
             ! stiffness turn with the blade's pitch; with the control's
             ! spring the energy k phi^2 / 2 of the twist at the bearing,
             ! spread over the element that ends there, and the twist free
             ! at the root
             if (blade_element) then
                elastic_blades(k) = elastic_beam(omegas(s), 'blade_' // trim(azimuth(k - 1)), x(s), &
                     & stated_section(omegas(s), x(s), setting_pitch(omegas(s), k)))
             else
                elastic_blades(k) = elastic_beam(omegas(s), 'blade_' // trim(azimuth(k - 1)), x(s), &
                     & stated_section(omegas(s), x(s)))
             end if
             if (control_stiffness > 0.0_dp) then
                elastic_blades(k) % energy = elastic_blades(k) % energy &
                     & + (control_stiffness / (2.0_dp * spring_width())) &
                     & * (heaviside(x(s) - (bearing - spring_width() - root)) - heaviside(x(s) - (bearing - root))) &
                     & * elastic_blades(k) % phi * elastic_blades(k) % phi
                elastic_blades(k) % clamp = [elastic_blades(k) % clamp(1:3), elastic_blades(k) % clamp(5:6)]
             end if
          else if (trim(blades(k)) == 'beam') then
             elastic_blades(k) = elastic_beam(omegas(s), 'blade_' // trim(azimuth(k - 1)), x(s), density, &
                  & modulus, poisson, chord, h(s))
          else if (trim(blades(k)) == 'plate') then
             elastic_blades(k) = elastic_plate(omegas(s), 'blade_' // trim(azimuth(k - 1)), x(s), y(s), density, &
                  & modulus, poisson, h(s))
          else
             elastic_blades(k) = elastic_solid(omegas(s), 'blade_' // trim(azimuth(k - 1)), x(s), y(s), z(s), &
                  & density, modulus, poisson)
          end if
          ! the blade element on a beam of either laws, of the velocity of
          ! the air relative to each section where the cap and the beam
          ! move it: the inflow of the annulus, the angle of attack, the
          ! lift across that velocity and the drag along it, on the cap's
          ! axes; the thrust along the shaft and the drivers' power against
          ! the air's moment about it, over the span and the revolutions
          if (blade_element) then
             if (kind_of(blades(k)) /= BODY_BEAM) error stop 'rotorcraft_dynamics: the blade element loads a &
                  &beam, its lift on the flap and its drag on the lag'
             ! the cap pulled back onto the blade's manifold, which the air
             ! reads here and the blade then reads (multibody_dynamics,
             ! elastic: host_pullback), and the frame there, which forms the
             ! rates of the blade's fields along the motion
             cap_on_blade = part(table % row('cap_' // trim(azimuth(k - 1)))) % pulled_back(omegas(s))
             pulled_cap   = .true.
             ! THE AIR'S UNKNOWNS, fields of the blade's manifold per unit
             ! of its span: the lift L', the drag D' and, with the twist,
             ! the moment M' about the elastic axis. Each has its law of
             ! the blade element, and the beam's laws read them as its
             ! load. Declared after the cap's pullback, so that the laws of
             ! the air follow the rows of the blade and of its cap in the
             ! order of the unknowns
             aerodynamic(s) = .true.
             lift_of(s)     = omegas(s) % unknown('blade_' // trim(azimuth(k - 1)) // '_lift')
             drag_of(s)     = omegas(s) % unknown('blade_' // trim(azimuth(k - 1)) // '_drag')
             if (elastic_twist) moment_of(s) = omegas(s) % unknown('blade_' // trim(azimuth(k - 1)) // '_moment')
             ! with inflow = vortices, the wake's unknowns on the blade,
             ! after the air's: the bound circulation per unit of span,
             ! then, of time alone, its panels' circulations and its
             ! stations' inflows (rotor_wake)
             if (vortices) then
                bound_of(s) = omegas(s) % unknown('blade_' // trim(azimuth(k - 1)) // '_bound')
                call wake % declare_on(omegas(s), k, 'blade_' // trim(azimuth(k - 1)))
             end if
             blade_frame  = rotor % part_frame(omegas(s), cap_on_blade, elastic_blades(k) % unknowns)
             ! the point of the elastic axis, X + d on the reference line,
             ! where the cap moves it, its velocity and the cap's axes, each
             ! in the ground's axes
             axes     = blade_axes(k - 1)
             hub_root = turned([root, 0.0_dp, height], k - 1)
             on_line  = [elastic_blades(k) % coordinate(1) + elastic_blades(k) % u, elastic_blades(k) % v, &
                  &      elastic_blades(k) % w]
             do j = 1, 3
                placed_point(j) = hub_root(j) + axes(j, 1) * on_line(1) + axes(j, 2) * on_line(2) &
                     &          + axes(j, 3) * on_line(3)
             end do
             elastic_point = cap_on_blade % moved(placed_point)
             do j = 1, 3
                point_rate(j)  = blade_frame % rate_of(elastic_point(j))
                cap_axes(:, j) = cap_on_blade % direction(axes(:, j))
             end do
             if (root < cap_face) then
                ! the airfoil from the caps' outer face: a section inside
                ! it is read at that face, and its loads vanish
                airfoil = heaviside(x(s) - (cap_face - root))
                radius  = airfoil * (x(s) + root) + (1.0_dp - airfoil) * cap_face
             else
                radius  = x(s) + root
             end if
             rbar          = (1.0_dp / tip) * radius
             ! the rise of the free stream, the cyclic pitch and the inflow
             ! from hover's over onset revolutions, or none
             rising = onset > 0.0_dp .and. (advance_ratio > 0.0_dp .or. any(cyclic /= 0.0_dp) .or. trimming)
             if (rising) then
                stream_levels = rise_of(omegas(s) % coordinate('t'), onset * 2.0_dp * pi / speed)
                stream_rise   = stream_levels(1)
             end if
             ! the element's twist over the radius and the setting's pitch,
             ! its collective and its cyclic pitch at the blade's azimuth,
             ! which turns a beam of stations too
             section_pitch = ((pi / 180.0_dp) * twist) * (rbar - 0.75_dp) + setting_pitch(omegas(s), k)
             pitch_at      = section_pitch
             if (pitch_of_cap) then
                ! the pitch the swashplate gives the cap, which the annulus
                ! reads: the cap turns about its span axis, which the
                ! precone b raises out of the plane of the hub, so that its
                ! chord axis rises out of that plane by sin(theta) cos b, as
                ! the hub turns about z; theta by the arcsine's series to
                ! the fifth power, within 4e-6 rad at 15 degrees
                rise     = (1.0_dp / cos(precone)) * cap_axes(3, 2)
                pitch_at = pitch_at + rise * (1.0_dp + rise * rise * (1.0_dp / 6.0_dp &
                     &   + (3.0_dp / 40.0_dp) * rise * rise))
             end if
             if (inflow_model == 'annulus') then
                ! the inflow ratio of the annulus from the pitch less the
                ! angle of zero lift, the air moving down the shaft at lambda
                ! Omega R; with elastic_twist the section's pitch is the
                ! beam's twist more, as in the angle of attack, so that the
                ! annulus's momentum and its blade element read one pitch
                sigma  = (4.0_dp / (pi * tip)) * chord_along(s)
                if (elastic_twist) then
                   inflow = (lift_slope / 16.0_dp) * sigma * (sqrt(1.0_dp + (32.0_dp / lift_slope) &
                        &   * (pitch_at + elastic_blades(k) % phi - zero_lift) * rbar / sigma) - 1.0_dp)
                else
                   inflow = (lift_slope / 16.0_dp) * sigma * (sqrt(1.0_dp + (32.0_dp / lift_slope) &
                        &   * (pitch_at - zero_lift) * rbar / sigma) - 1.0_dp)
                end if
             else if (inflow_model == 'wake') then
                ! the inflow the wake induces at the section's radius and the
                ! blade's azimuth, risen from hover's with the free stream
                inflow = wake_inflow_at(omegas(s), x(s), k)
                if (rising) inflow = (1.0_dp - stream_rise) * inflow_hover + stream_rise * inflow
             else if (vortices) then
                ! the inflow the vortices induce, the stations' unknowns
                ! linear in the radius between the stations (rotor_wake),
                ! risen from hover's with the free stream, so that the march
                ! begins from hover's equilibrium and the rise excites no free vibration
                ! the lag; the wake's laws run from the start
                inflow = wake % inflow_along(k, radius)
                if (rising) inflow = (1.0_dp - stream_rise) * inflow_hover + stream_rise * inflow
             else
                ! the induced inflow over the disc, uniform or linear in the
                ! hub's plane at the section's point, fixed in the stream
                ! while the blades turn through it
                inflow = inflow_mean * (1.0_dp + (inflow_gradient(1) / tip) * elastic_point(1) &
                     &   + (inflow_gradient(2) / tip) * elastic_point(2))
                if (rising) inflow = (1.0_dp - stream_rise) * inflow_hover + stream_rise * inflow
             end if
             ! the velocity of the air relative to the section, the free
             ! stream's and the inflow's less the point's, and on the cap's
             ! axes its speeds toward the leading edge and down through the
             ! section, U_T and U_P
             do j = 1, 3
                if (rising) then
                   air_velocity(j) = free_stream(j) * stream_rise - point_rate(j)
                else
                   air_velocity(j) = free_stream(j) - point_rate(j)
                end if
             end do
             air_velocity(3) = air_velocity(3) - (speed * tip) * inflow
             tangential    = (-1.0_dp) * (air_velocity(1) * cap_axes(1, 2) + air_velocity(2) * cap_axes(2, 2) &
                  &        + air_velocity(3) * cap_axes(3, 2))
             perpendicular = (-1.0_dp) * (air_velocity(1) * cap_axes(1, 3) + air_velocity(2) * cap_axes(2, 3) &
                  &        + air_velocity(3) * cap_axes(3, 3))
             ! the inflow angle on the cap's axes, the arctangent of U_P /
             ! U_T: the ratio halved twice, t / (1 + sqrt(1 + t^2)) the
             ! tangent of half the angle, and four times the series to the
             ! fifth power of the quarter angle, within 1.7e-7 rad up to 0.5
             ! and 6.9e-6 rad up to 1; and the angle of attack, the
             ! section's pitch less it
             speed_ratio     = perpendicular / tangential
             half_tangent    = speed_ratio / (1.0_dp + sqrt(1.0_dp + speed_ratio * speed_ratio))
             quarter_tangent = half_tangent / (1.0_dp + sqrt(1.0_dp + half_tangent * half_tangent))
             inflow_angle    = 4.0_dp * quarter_tangent * (1.0_dp - quarter_tangent * quarter_tangent &
                  &          * (1.0_dp / 3.0_dp - 0.2_dp * quarter_tangent * quarter_tangent))
             if (elastic_twist) then
                attack     = section_pitch + elastic_blades(k) % phi - inflow_angle
             else
                attack     = section_pitch - inflow_angle
             end if
             speed_squared  = tangential * tangential + perpendicular * perpendicular
             relative_speed = sqrt(speed_squared)
             ! with inflow = vortices, the wake's laws on the blade: the
             ! bound circulation by Kutta and Joukowski, rho U Gamma = L',
             ! then the laws of the panels' circulations, which integrate
             ! it, and of the stations' inflows
             if (vortices) wake_laws(s) = continuous_residual(omegas(s), [(air_density * relative_speed) &
                  & * bound_of(s) - lift_of(s), wake % blade_laws(omegas(s), k, radius, bound_of(s))])
             if (quasi_steady) then
                ! Theodorsen's terms of the pitch rate, C(k) = 1: the pitch's
                ! rate turns the air at three quarters of the chord, c/2 + e
                ! behind the elastic axis, by (c/2 + e) theta_t / U; and the
                ! apparent mass's lift pi rho (c/2)^2 U theta_t, there too
                pitch_rate    = blade_frame % rate_of(section_pitch + elastic_blades(k) % phi)
                attack        = attack + ((0.5_dp * chord_along(s) + axis_lead) * pitch_rate) / relative_speed
                apparent_lift = ((0.25_dp * pi * air_density) * chord_along(s) * chord_along(s)) &
                     &        * relative_speed * pitch_rate
             end if
             dynamic       = (0.5_dp * air_density) * speed_squared
             if (sound_speed > 0.0_dp) then
                ! the lift slope at the section's Mach number, by Prandtl and
                ! Glauert from the slope stated at slope_mach
                slope_of_lift = (lift_slope * sqrt(1.0_dp - slope_mach**2)) &
                     &        / sqrt(1.0_dp - (1.0_dp / sound_speed**2) * speed_squared)
                lift_per      = dynamic * chord_along(s) * (slope_of_lift * (attack - zero_lift))
             else
                lift_per      = dynamic * chord_along(s) * (lift_slope * (attack - zero_lift))
             end if
             drag_per      = dynamic * chord_along(s) * (drag_polar(1) + drag_polar(2) * attack &
                  &        + drag_polar(3) * attack * attack)
             ! THE LAWS OF THE AIR, each unknown less the blade element's
             ! statement of it: the lift L' - lift_per and the drag D' -
             ! drag_per, and with the twist the moment M' - moment_per
             ! about the elastic axis, nose up: the section's about the
             ! quarter chord less the lift L' there, behind the axis by its
             ! lead e; the section's coefficient the constant or the table's
             ! at the angle of attack and the Mach number; with Theodorsen's
             ! terms, less the apparent lift's at three quarters of the
             ! chord, behind the axis by c/2 + e, the pitch's damping. The
             ! laws are stated on the blade's manifold when the statement
             ! is assembled, each paired with its multiplier lambda_air.
             ! Each states the section's loads where the section is read,
             ! continuous along the span; the airfoil's step at the caps'
             ! face multiplies them in the load on the beam. Under elements
             ! each law is tested against each basis function, so that its
             ! unknown is the projection of the statement onto the blade's
             ! basis, which represents a continuous field and not a step
             lift_law(s) = lift_of(s) - lift_per
             drag_law(s) = drag_of(s) - drag_per
             if (elastic_twist) then
                if (moment_tabulated) then
                   moment_per = (dynamic * chord_along(s) * chord_along(s)) &
                        &     * moment_coefficient(omegas(s), attack, (1.0_dp / sound_speed) * relative_speed) &
                        &     - axis_lead * lift_of(s)
                else
                   moment_per = (dynamic * chord_along(s) * chord_along(s)) * pitching_moment - axis_lead * lift_of(s)
                end if
                if (quasi_steady) moment_per = moment_per - (0.5_dp * chord_along(s) + axis_lead) * apparent_lift
                moment_law(s) = moment_of(s) - moment_per
             end if
             ! the lift across the relative velocity and the drag along it,
             ! on the cap's axes: up the flap (L' U_T - D' U_P) / U and on
             ! the lag against the rotation (L' U_P + D' U_T) / U, a load on
             ! the beam's placement, so that its cap, the hub, the shaft and
             ! the frame bear it (multibody_dynamics, elastic); the load
             ! reads the air's unknowns
             if (quasi_steady) then
                flap_per = ((lift_of(s) + apparent_lift) * tangential - drag_of(s) * perpendicular) / relative_speed
                lag_per  = ((lift_of(s) + apparent_lift) * perpendicular + drag_of(s) * tangential) / relative_speed
             else
                flap_per = (lift_of(s) * tangential - drag_of(s) * perpendicular) / relative_speed
                lag_per  = (lift_of(s) * perpendicular + drag_of(s) * tangential) / relative_speed
             end if
             lift_load = lift_of(s)
             drag_load = drag_of(s)
             if (elastic_twist) moment_load = moment_of(s)
             if (root < cap_face) then
                flap_per  = airfoil * flap_per
                lag_per   = airfoil * lag_per
                lift_load = airfoil * lift_load
                drag_load = airfoil * drag_load
                if (elastic_twist) moment_load = airfoil * moment_load
             end if
             if (elastic_twist) then
                air = [continuous_field(omegas(s), [0.0_dp]), (-1.0_dp) * lag_per, flap_per, moment_load]
             else
                air = [continuous_field(omegas(s), [0.0_dp]), (-1.0_dp) * lag_per, flap_per]
             end if
             ! the force in the ground's axes: the thrust its part along the
             ! shaft, and the drivers' power Omega times minus its moment
             ! about the shaft
             do j = 1, 3
                force_of_air(j) = flap_per * cap_axes(j, 3) - lag_per * cap_axes(j, 2)
             end do
             lift_density(s)  = force_of_air(3)
             power_density(s) = (-speed) * (elastic_point(1) * force_of_air(2) - elastic_point(2) * force_of_air(1))
             ! the pitch, the angle of attack and the inflow angle on the
             ! plane of the hub, the lift, the drag and the loads on the lag
             ! and up the flap, and with the twist the air's moment about the
             ! elastic axis (loads_record), the air's unknowns among them
             if (elastic_twist) then
                loads(s) = continuous_field(omegas(s), [pitch_at, attack, inflow_angle + (pitch_at - section_pitch), &
                     &     lift_load, drag_load, lag_per, flap_per, moment_load])
             else
                loads(s) = continuous_field(omegas(s), [pitch_at, attack, inflow_angle + (pitch_at - section_pitch), &
                     &     lift_load, drag_load, lag_per, flap_per])
             end if
          end if
       end select
       ! the rates the kick gives the blade at the first instant, of each
       ! displacement and of a beam's twist, which vanish with their
       ! slopes at the clamped root; none without a kick
       if (allocated(rates)) deallocate(rates)
       if (perturbation > 0.0_dp) then
          perturbed_rate = (perturbation / (tip - root)**2) * x(s) * x(s)
          rates          = [(perturbed_rate, j = 1, size(elastic_blades(k) % unknowns))]
          if (size(rates) == 4) rates(4) = (1.0_dp / chord) * perturbed_rate
       end if
       ! a blade of the generated laws has its kinetic energy generated
       ! from its placement too, by the integral of its strain energy
       ! (multibody_dynamics, elastic, generated); the cap is pulled back
       ! where the blade element reads it. The blade's axes
       ! turn with its azimuth and rise by the precone (blade_axes)
       axes = blade_axes(k - 1)
       if (pulled_cap .and. generated) then
          call rotor % elastic(omegas(s), elastic_blades(k), part(table % row('cap_' // trim(azimuth(k - 1)))), &
               & turned([root, 0.0_dp, height], k - 1), axes, host_pullback=cap_on_blade, initial_rates=rates, &
               & generated=hypotheses(k), load=air)
       else if (pulled_cap) then
          call rotor % elastic(omegas(s), elastic_blades(k), part(table % row('cap_' // trim(azimuth(k - 1)))), &
               & turned([root, 0.0_dp, height], k - 1), axes, host_pullback=cap_on_blade, initial_rates=rates, &
               & load=air)
       else if (generated) then
          call rotor % elastic(omegas(s), elastic_blades(k), part(table % row('cap_' // trim(azimuth(k - 1)))), &
               & turned([root, 0.0_dp, height], k - 1), axes, initial_rates=rates, generated=hypotheses(k), &
               & load=air)
       else
          call rotor % elastic(omegas(s), elastic_blades(k), part(table % row('cap_' // trim(azimuth(k - 1)))), &
               & turned([root, 0.0_dp, height], k - 1), axes, initial_rates=rates, load=air)
       end if
       ! the estimate of the air's unknowns, after those of the blade
       ! and of its cap in the order declared: zero, which the first
       ! Newton step of the first block corrects, the laws of the air
       ! being linear in them
       if (aerodynamic(s)) then
          rotor % guess = [rotor % guess, continuous_field(omegas(s), [0.0_dp]), &
               &           continuous_field(omegas(s), [0.0_dp])]
          if (elastic_twist) rotor % guess = [rotor % guess, continuous_field(omegas(s), [0.0_dp])]
          if (vortices) rotor % guess = [rotor % guess, (continuous_field(omegas(s), [0.0_dp]), &
               &                         i = 1, 1 + 2 * wake % panels)]
       end if
    end do

    ! THE WAKE'S SHEET, with inflow = vortices: a manifold of the march's
    ! time and of the space [0, 1] of the graded age, after every
    ! blade's unknowns; its pullbacks of the blades' unknowns of time
    ! alone and the wakes' circulations (rotor_wake), zero at first, as
    ! many elements along the age as the march has steps over it, and
    ! its faces at the blades and at the start
    parts = nf
    if (vortices) then
       if (nf /= 4 .or. .not. all(aerodynamic)) error stop 'rotorcraft_dynamics: the vortices'' wake reads the &
            &lift of four flexible blades'
       parts = nf + 1
       call wake % declare_sheet(over_time(region(interval(0.0_dp, 1.0_dp))), &
            &                    [character(len=9) :: 'blade_0', 'blade_90', 'blade_180', 'blade_270'])
       sheet_t = wake % sheet % coordinate('t')
       sheet_s = wake % sheet % coordinate('x')
       if (size(designs) > 0) then
          sheet_h = wake % sheet % discretize(time=instants, space=points(steps(1) * setup % whole('wake_ages') &
               &                              + 1), design=along_design)
       else
          sheet_h = wake % sheet % discretize(time=instants, space=points(steps(1) * setup % whole('wake_ages') + 1))
       end if
       sheet_edge  = wake % sheet % boundary(sheet_s, 0.0_dp)
       sheet_start = wake % sheet % boundary(sheet_t, 0.0_dp)
       rotor % guess = [rotor % guess, (continuous_field(wake % sheet, [0.0_dp]), i = 1, 12 * wake % panels)]
    end if

    ! THE JOINTS, on the time of the revolutions
    associate (hub => part(table % row('hub')), lsp => part(table % row('lower_swashplate')), &
         &     usp => part(table % row('upper_swashplate')), sphere => part(table % row('sphere')), &
         &     bsp => part(table % row('base_plate')), lph => part(table % row('lower_horn')), &
         &     uph => part(table % row('upper_horn')))

      ! the shaft turns at its rate; the swashplates hinge about z, the
      ! upper one turned with the shaft by the rotating scissors, the
      ! lower one on the sphere, which slides along the shaft's axis
      call rotor % joint(omegas(0), 'hub_driver', revolute_driver(hub, ez, speed, t))
      call rotor % joint(omegas(0), 'swashplates', revolute(lsp, [0.0_dp, 0.0_dp, 0.4_dp], ez, usp))
      call rotor % joint(omegas(0), 'scissors', scissors(hub, ez, usp))
      call rotor % joint(omegas(0), 'swashplate_sphere', spherical(lsp, [0.0_dp, 0.0_dp, 0.4_dp], sphere))
      call rotor % joint(omegas(0), 'sphere_shaft', cylindrical(sphere, [0.0_dp, 0.0_dp, 0.4_dp], ez))

      ! At each azimuth, the pitch links connect the swashplate, shaft
      ! and cap. Every rigid blade is attached by cap_blade_<deg> using
      ! rigid_link; a flexible blade's attachment is stated by its root
      ! conditions on its own manifold.
      do k = 1, 4
         lower = table % row('lower_link_' // trim(azimuth(k - 1, 30)))
         upper = table % row('upper_link_' // trim(azimuth(k - 1, 30)))
         cap   = table % row('cap_' // trim(azimuth(k - 1)))
         call rotor % joint(omegas(0), 'swashplate_link_' // trim(azimuth(k - 1)), &
              & spherical(usp, turned(link_foot, k - 1), part(lower)))
         call rotor % joint(omegas(0), 'links_' // trim(azimuth(k - 1)), &
              & spherical(part(lower), turned(link_head, k - 1), part(upper)))
         call rotor % joint(omegas(0), 'shaft_link_' // trim(azimuth(k - 1)), &
              & revolute(hub, turned([0.231_dp, 0.0_dp, height], k - 1), abs(turned(ex, k - 1)), part(upper)))
         call rotor % joint(omegas(0), 'link_cap_' // trim(azimuth(k - 1)), rigid_link(part(upper), part(cap)))
         if (trim(blades(k)) == 'rigid') call rotor % joint(omegas(0), 'cap_blade_' // trim(azimuth(k - 1)), &
              & rigid_link(part(cap), rigid(k)))
      end do

      ! the push rods on the lower swashplate, driven along z by a sine,
      ! or risen to their amplitudes by the smoothstep of degree 7 over
      ! onset revolutions, T, and still after it: s, s' and s'' stated as
      ! fields, the step at T read by the mechanism through them
      if (rod_motion == 'rise') rod_levels = rise_of(t, onset * 2.0_dp * pi / speed)
      do k = 1, 3
         rod = table % row('push_rod_' // trim(azimuth(k)))
         call rotor % joint(omegas(0), 'rod_swashplate_' // trim(azimuth(k)), &
              & spherical(part(rod), turned([0.4004_dp, 0.0_dp, 0.38_dp], k), lsp))
         if (rod_motion == 'rise') then
            call rotor % joint(omegas(0), 'rod_driver_' // trim(azimuth(k)), &
                 & travel_driver(part(rod), amplitude(k) * ez, rod_levels(1), rod_levels(2), rod_levels(3)))
         else
            call rotor % joint(omegas(0), 'rod_driver_' // trim(azimuth(k)), &
                 & motion_driver(part(rod), amplitude(k) * ez, rod_rate * speed, t))
         end if
      end do

      ! the base plate fixed, the horns hinged to it and to each other
      ! about y, the upper horn on the lower swashplate
      call rotor % joint(omegas(0), 'base', fixed(bsp))
      call rotor % joint(omegas(0), 'base_horn', revolute(lph, [0.4004_dp, 0.0_dp, 0.05_dp], ey, bsp))
      call rotor % joint(omegas(0), 'horns', revolute(lph, [0.5654_dp, 0.0_dp, 0.215_dp], ey, uph))
      call rotor % joint(omegas(0), 'horn_swashplate', spherical(uph, [0.4004_dp, 0.0_dp, 0.38_dp], lsp))

    end associate

    ! Draw the table's bodies with their meshes and each blade with a
    ! box: thickness(1) for a rigid blade and a solid, whose thickness is
    ! its region's, the initial strip thicknesses for a beam and a plate.
    ! reported replaces the surfaces of the beams and plates at the
    ! design found.
    if (len_trim(meshes) > 0) then
       do k = 1, size(table % name)
          drawn_surface = mesh_surface(trim(meshes) // '/' // trim(table % mesh(k)))
          drawn_surface % points = table % placed_points(k, drawn_surface % points)
          call rotor % draw_with(part(k), drawn_surface)
       end do
       do k = 1, 4
          if (trim(blades(k)) == 'rigid') then
             call rotor % draw_with(rigid(k), plate_surface(k - 1, thickness(1:1)))
          else if (kind_of(blades(k)) == BODY_SOLID) then
             call rotor % draw_elastic_with(elastic_blades(k), plate_surface(k - 1, thickness(1:1)))
          else
             call rotor % draw_elastic_with(elastic_blades(k), plate_surface(k - 1, thickness(1:max(strips, 1))))
          end if
       end do
    end if

    ! THE FUNCTIONS of each flexible blade, on its own manifold: its mass
    ! density integrated over its region and the revolutions, masses(s),
    ! a rigid blade's constant mass excluded, and the smooth maximum of
    ! its failure index, the von Mises function over ks_bound^2, at most
    ! one where the stress is within its bound, over its region and the
    ! revolutions, kss(s). A beam contributes six indices, at the corners
    ! and middles of the long sides of its section, a plate two, at its
    ! faces, and a solid one. The bound of the stress on the blade's
    ! manifold is the smooth maximum of its index less one, pieces(s).
    ! The blades' smooth maxima are the pieces of one union (united),
    ! the smooth maximum over every blade, the objective of the
    ! sensitivities; without each_blade the bounds are too, one bound
    ! over every blade, with one multiplier.
    do s = 1, nf
       k = flexible(s)
       masses(s) = integral(elastic_blades(k) % mass, over=omegas(s))
       ! the blade element's thrust and power, and to optimize the
       ! objective of the mass and the power at its rate and the
       ! shortfall of the thrust from its least, 1 - T / T_least, each
       ! one integral over the span and the revolutions
       if (blade_element) then
          thrusts(s) = integral(lift_density(s), over=omegas(s))
          powers(s)  = integral(power_density(s), over=omegas(s))
          costs(s)   = integral(elastic_blades(k) % mass + power_rate * power_density(s), over=omegas(s))
          if (thrust_required > 0.0_dp) shortfalls(s) = integral((1.0_dp / (march_time() * (tip - root))) &
               & - (1.0_dp / (thrust_required * march_time())) * lift_density(s), over=omegas(s))
       end if
       if (generated) then
          stresses = hypotheses(k) % stress(yield)
       else if (sectioned) then
          ! the stations do not state the section's fibres: no stress,
          ! and none reported
          stresses = [continuous_field(omegas(s), [0.0_dp])]
       else
          stresses = elastic_blades(k) % stress(yield)
       end if
       ! the failure index at each point of the section (stress_record)
       sections(s) = continuous_field(omegas(s), stresses)
       limits    = stresses
       do j = 1, size(stresses)
          stresses(j) = (1.0_dp / ks_bound**2) * stresses(j)
          limits(j)   = stresses(j) - 1.0_dp
       end do
       kss(s)    = maximum(continuous_field(omegas(s), stresses), over=omegas(s), weight=ks_weight)
       pieces(s) = maximum(continuous_field(omegas(s), limits), over=omegas(s), weight=ks_weight)
    end do
    if (nf > 0) then
       kss(1:nf) = united(kss(1:nf))
       if (.not. each_blade) pieces(1:nf) = united(pieces(1:nf))
    end if

    ! the march: the first instant bears the initial data; each step
    ! after it the scheme of its interval, near t = 0 at the start the
    ! setup chooses; each step a block, or each revolution
    march = marched_chain()

    ! THE LAWS of each manifold, each discretized on its points. On the
    ! time of the revolutions: those of the rotor's Lagrangian there,
    ! of the bodies, the rigid blades and the joints, and the initial
    ! data g. On the manifold of a flexible blade: those of the rotor's
    ! Lagrangian there, of the blade's deformation and of its reactions
    ! in the rows of its cap's motion, read by the pullbacks, its initial
    ! data g and its root conditions b. With strips, d fixes every strip
    ! at its setup thickness on every manifold, each manifold's
    ! multiplier kappa its reaction, so that the derivative along each
    ! design coordinate is minus the sum of the manifolds' kappa. For
    ! the sensitivities, the laws paired with their multipliers and ks,
    ! the union of the blades' smooth maxima, the objective. To
    ! optimize, the laws paired with their multipliers and d released:
    ! on each flexible blade's manifold the bound of its stress, with
    ! the first scenario its mass the objective, the join's being the
    ! sum of the blades'; on the time of the revolutions, with the first
    ! scenario, the bounds of the strips and of their differences. The
    ! statement is the join of the discretizations.
    do j = 0, nf
       motion_lagrangian = rotor % lagrangian(omegas(j))
       r = continuous_residual(motion_lagrangian)
       g = continuous_residual(starts(j), rotor % initial_data(omegas(j)))
       residuals(j) = r + g
       if (j > 0) then
          k = flexible(j)
          b = continuous_residual(left(j), rotor % root_conditions(omegas(j)))
          ! the vertex jets of a plate's elements on its clamped root fix
          ! the derivatives along the root of what the clamp fixes there:
          ! u_y, v_y, w_y and w_xy, at each level
          if (trim(blades(k)) == 'plate' .and. trim(methods(k)) == 'finite_element') then
             allocate(extra(0))
             do o = 0, 2
                jets = [elastic_blades(k) % u % derivative([y(j)]), elastic_blades(k) % v % derivative([y(j)]), &
                     &  elastic_blades(k) % w % derivative([y(j)]), elastic_blades(k) % w % derivative([x(j), y(j)])]
                do i = 1, 4
                   level = jets(i)
                   if (o == 1) level = jets(i) % derivative([omegas(j) % coordinate('t')])
                   if (o == 2) level = jets(i) % derivative([omegas(j) % coordinate('t'), omegas(j) % coordinate('t')])
                   extra = [extra, level]
                end do
             end do
             b = b + continuous_residual(left(j), extra)
             deallocate(extra)
          end if
          residuals(j) = residuals(j) + b
          ! the laws of the air on the blade's manifold, after the rows of
          ! the blade and of its cap, as their unknowns are declared
          if (aerodynamic(j)) then
             if (elastic_twist) then
                air_laws(j) = continuous_residual(omegas(j), [lift_law(j), drag_law(j), moment_law(j)])
             else
                air_laws(j) = continuous_residual(omegas(j), [lift_law(j), drag_law(j)])
             end if
             residuals(j) = residuals(j) + air_laws(j)
             if (vortices) residuals(j) = residuals(j) + wake_laws(j)
          end if
       end if
       if (size(designs) > 0 .and. .not. trimming) then
          coordinates_of_design = [(omegas(j) % coordinate(designs(i)), i = 1, size(designs))]
          d = continuous_residual(omegas(j) % design(), [(coordinates_of_design(i) - design_start(i), &
               &                                         i = 1, size(designs))])
          residuals(j) = residuals(j) + d
       end if
       if (size(designs) > 0 .and. optimize .and. .not. marched) then
          lambda = g % multiplier('lambda')
          if (j == 0) then
             statements(j) = motion_lagrangian + lambda*g
             if (first) then
                ! every strip within bounds, and its neighbours within
                ! its own set at most smoothness apart, on the design of
                ! the time of the revolutions
                within = continuous_residual(omegas(j) % design(), &
                     & [(design_bound(i, 1) - coordinates_of_design(i), i = 1, size(designs)), &
                     &  (coordinates_of_design(i) - design_bound(i, 2), i = 1, size(designs))], &
                     & inequality=.true.)
                smooth = continuous_residual(omegas(j) % design(), &
                     & [((coordinates_of_design(o + i) - coordinates_of_design(o + i + 1) &
                     &    - design_smoothness(o + i), i = 1, strips - 1), o = 0, size(designs) - strips, strips), &
                     &  ((coordinates_of_design(o + i + 1) - coordinates_of_design(o + i) &
                     &    - design_smoothness(o + i), i = 1, strips - 1), o = 0, size(designs) - strips, strips)], &
                     & inequality=.true.)
                mu_bounds = within % multiplier('mu_bounds')
                mu_smooth = smooth % multiplier('mu_smooth')
                statements(j) = statements(j) + mu_bounds*within + mu_smooth*smooth
             end if
          else
             nu       = b % multiplier('nu')
             stressed = continuous_residual(omegas(j) % design(), pieces(j:j), inequality=.true.)
             mu_ks    = stressed % multiplier('mu_ks')
             if (aerodynamic(j)) then
                lambda_air    = air_laws(j) % multiplier('lambda_air')
                statements(j) = motion_lagrangian + lambda_air*air_laws(j) + lambda*g + nu*b + mu_ks*stressed
                if (vortices) then
                   lambda_wake   = wake_laws(j) % multiplier('lambda_wake')
                   statements(j) = statements(j) + lambda_wake*wake_laws(j)
                end if
             else
                statements(j) = motion_lagrangian + lambda*g + nu*b + mu_ks*stressed
             end if
             ! the mean thrust of the beam at least thrust, scaled to one
             if (blade_element .and. thrust_required > 0.0_dp) then
                lifted    = continuous_residual(omegas(j) % design(), shortfalls(j:j), inequality=.true.)
                mu_thrust = lifted % multiplier('mu_thrust')
                statements(j) = statements(j) + mu_thrust*lifted
             end if
             if (first) then
                if (blade_element .and. power_rate > 0.0_dp) then
                   statements(j) = costs(j) + statements(j)
                else
                   statements(j) = masses(j) + statements(j)
                end if
             end if
          end if
          lagrangian_stated = .true.
       else if (size(designs) > 0 .and. sensitivities .and. .not. marched) then
          lambda = g % multiplier('lambda')
          kappa  = d % multiplier('kappa')
          if (j == 0) then
             statements(j) = motion_lagrangian + lambda*g + kappa*d
          else
             nu = b % multiplier('nu')
             if (aerodynamic(j)) then
                lambda_air    = air_laws(j) % multiplier('lambda_air')
                statements(j) = kss(j) + motion_lagrangian + lambda_air*air_laws(j) + lambda*g + nu*b + kappa*d
                if (vortices) then
                   lambda_wake   = wake_laws(j) % multiplier('lambda_wake')
                   statements(j) = statements(j) + lambda_wake*wake_laws(j)
                end if
             else
                statements(j) = kss(j) + motion_lagrangian + lambda*g + nu*b + kappa*d
             end if
          end if
          lagrangian_stated = .true.
       else if (trimming .and. .not. marched) then
          lambda = g % multiplier('lambda')
          if (j == 0) then
             ! the window in revolutions, compared there exactly, and in
             ! time by march_time's own formula
             window_start = merge(revolutions + trim_from, trim_from, trim_from <= 0.0_dp)
             window_end   = merge(revolutions + trim_to, trim_to, trim_to <= 0.0_dp)
             if (window_start < 0.0_dp .or. window_end <= window_start .or. window_end > revolutions) then
                error stop 'rotorcraft_dynamics: the window of the trim runs from trim_from to trim_to, within the &
                     &march, to a later time'
             end if
             window_start = window_start * 2.0_dp * pi / speed
             window_end   = window_end * 2.0_dp * pi / speed
             ! the window means less their targets, functionals of the
             ! state on the design, each the integral over the window of
             ! time alone
             thrust_mean   = integral(-rotor % frame(3), over=omegas(0), from=window_start, to=window_end) &
                  &        / (window_end - window_start) - trim_thrust
             moment_x_mean = integral(rotor % frame_moment(1) + height * rotor % frame(2), over=omegas(0), &
                  &                   from=window_start, to=window_end) / (window_end - window_start) - trim_moment_x
             moment_y_mean = integral(rotor % frame_moment(2) - height * rotor % frame(1), over=omegas(0), &
                  &                   from=window_start, to=window_end) / (window_end - window_start) - trim_moment_y
             trim_law      = continuous_residual(omegas(0) % design(), [thrust_mean, moment_x_mean, moment_y_mean])
             mu_trim       = trim_law % multiplier('mu_trim')
             statements(j) = motion_lagrangian + lambda*g + mu_trim*trim_law
          else
             nu = b % multiplier('nu')
             if (aerodynamic(j)) then
                lambda_air    = air_laws(j) % multiplier('lambda_air')
                statements(j) = motion_lagrangian + lambda_air*air_laws(j) + lambda*g + nu*b
                if (vortices) then
                   lambda_wake   = wake_laws(j) % multiplier('lambda_wake')
                   statements(j) = statements(j) + lambda_wake*wake_laws(j)
                end if
             else
                statements(j) = motion_lagrangian + lambda*g + nu*b
             end if
          end if
          lagrangian_stated = .true.
       end if
       if (j == 0) then
          if (lagrangian_stated) then
             lagrangian_parts(j) = statements(j) % discretize(omegas_h(j), time=march)
          else
             residual_parts(j) = residuals(j) % discretize(omegas_h(j), time=march)
          end if
       else
          if (lagrangian_stated) then
             lagrangian_parts(j) = statements(j) % discretize(omegas_h(j), time=march, &
                  &                                           space=blade_mesh(j) % shape_functions)
          else
             residual_parts(j) = residuals(j) % discretize(omegas_h(j), time=march, space=blade_mesh(j) % shape_functions)
          end if
       end if
    end do
    ! the sheet's laws, at the blades and at the start, its part after
    ! the blades', with their multipliers when a Lagrangian is stated
    if (vortices) then
       sheet_laws = continuous_residual(wake % sheet, wake % sheet_laws())
       edge_laws  = continuous_residual(sheet_edge, wake % edge_laws())
       start_laws = continuous_residual(sheet_start, wake % start_laws())
       if (lagrangian_stated) then
          lambda_sheet = sheet_laws % multiplier('lambda_sheet')
          lambda_edge  = edge_laws % multiplier('lambda_edge')
          lambda_start = start_laws % multiplier('lambda_start')
          statements(parts) = lambda_sheet*sheet_laws + lambda_edge*edge_laws + lambda_start*start_laws
          lagrangian_parts(parts) = statements(parts) % discretize(sheet_h, time=march, &
               &                                                   space=finite_element(degree=1))
       else
          residuals(parts) = sheet_laws + edge_laws + start_laws
          residual_parts(parts) = residuals(parts) % discretize(sheet_h, time=march, space=finite_element(degree=1))
       end if
    end if
    if (nf == 0) then
       R_h = residual_parts(0)
    else if (lagrangian_stated) then
       L_h = joined_lagrangian(lagrangian_parts(0:parts))
    else
       R_h = joined_residual(residual_parts(0:parts))
    end if

    ! THE STATEMENT, with lagrangian: the Lagrangian, the objective and
    ! every law with its multiplier, or the residual, one equation a
    ! line, of each manifold in turn, written by image 1 to
    ! rotor_lagrangian.txt, the scenario's name between where several
    ! are listed
    if (lagrangian .and. .not. marched .and. this_image() == 1) then
       file = 'rotor_lagrangian'
       if (ns > 1) file = file // '_' // trim(name)
       open(newunit=unit, file=file // '.txt', status='replace', action='write')
       do j = 0, parts
          if (lagrangian_stated) then
             write(unit, '(a)') formula(statements(j))
          else
             write(unit, '(a)') formula(residuals(j))
          end if
       end do
       close(unit)
    end if

    ! the estimate on each manifold
    do j = 0, nf
       motion = rotor % estimate(omegas(j))
       estimates(1 + j) = motion % discretize(omegas_h(j))
    end do
    if (vortices) then
       motion = rotor % estimate(wake % sheet)
       estimates(1 + parts) = motion % discretize(sheet_h)
    end if

    ! THE PATTERN, with jacobian_pattern: along the fields, each law
    ! and the unknowns it reads, the i-th law the row of the i-th
    ! unknown; along the points, the entries of the linearization of
    ! the second block at the estimates, each column's unknown and the
    ! manifold whose own it is, written by image 1 as a record
    if (pattern .and. .not. marched .and. this_image() == 1) then
       block
         type(bipartite_digraph)        :: laws
         character(len=32), allocatable :: unknowns(:), column_unknowns(:)
         integer          , allocatable :: rows(:), columns(:), column_manifolds(:), near(:), law(:), read(:)
         integer                        :: b, i

         ! the statement's own incidence and pattern
         if (lagrangian_stated) then
            b = min(2, L_h % num_blocks())
            call L_h % law_incidence(laws, unknowns)
            call L_h % jacobian_pattern(b, estimates, rows, columns, column_unknowns, column_manifolds)
         else
            b = min(2, R_h % num_blocks())
            call R_h % law_incidence(laws, unknowns)
            call R_h % jacobian_pattern(b, estimates, rows, columns, column_unknowns, column_manifolds)
         end if

         ! each law's arcs, the unknowns it reads
         allocate(law(0), read(0))
         do i = 1, size(unknowns)
            call laws % in_neighbourhood(FIRST_PART, i, near)
            law  = [law, spread(i, 1, size(near))]
            read = [read, near]
         end do

         ! one record of the scenario
         call scenario_record('pattern', name)
         call link % put('unknowns', unknowns)
         call link % put('law', law)
         call link % put('reads', read)
         call link % put('block', b)
         call link % put('ordering', 'moment outer, cell inner, unknowns as declared')
         call link % put('rows', rows)
         call link % put('columns', columns)
         call link % put('column_unknowns', column_unknowns)
         call link % put('column_manifolds', column_manifolds - 1)
         call link % send()
       end block
    end if

  end subroutine stated

  !===================================================================!
  ! ONE SCENARIO REPORTED: the models, the rigid bodies' energy and
  ! hub's angle from the solution on the time of the revolutions, then
  ! the first flexible blade's tip, identified by azimuth, from the
  ! solution on its own manifold, and the functions over the flexible
  ! blades. With each_blade, report each blade's ks and name every
  ! design coordinate in the derivative table. Draw the time history
  ! with the scenario's name where several are listed, and with initial
  ! or optimized when comparing designs. Image 1 writes what is printed
  ! as records as well, each with the scenario's name and the design
  ! compared: the march, every instant's hub angle in degrees, energy
  ! and hub's defect, and the drivers' work and the joints' forces with
  ! rigid blades or the first flexible blade's tip; the functions; a
  ! record a design coordinate of the derivatives; the design found;
  ! and a record a monitored quantity, its value at every instant.
  !===================================================================!

  subroutine reported(name, alone, rotor, masses, kss, thrusts, powers, loads, sections, rises, solutions, design)

    character(len=*)      , intent(in) :: name
    logical               , intent(in) :: alone
    type(mechanism)       , intent(in) :: rotor
    type(continuous_field), intent(in) :: masses(4), kss(4), thrusts(4), powers(4)
    type(continuous_field), intent(in) :: loads(4), sections(4), rises(4)
    type(discrete_field)  , intent(in) :: solutions(:)
    character(len=*)      , intent(in), optional :: design

    type(continuous_field) :: energy, power
    type(discrete_field)   :: energy_h, power_h, sampled, hub_h, tip_h, found, measured
    type(mechanism)        :: drawn
    type(monitored)        :: watched
    real(dp), allocatable  :: e(:), p(:), work(:), a(:), b(:), c(:), hub_eps(:), found_thickness(:), v(:)
    real(dp), allocatable  :: mass(:), ks(:), blade_ks(:,:), kappa(:), multipliers(:)
    real(dp), allocatable  :: angle(:), defect(:), blade_peak(:), thrust_mean(:), power_mean(:), lifts(:)
    real(dp)               :: pairs, balance, frame, peak
    character(len=32), allocatable :: names(:)
    character(len=:), allocatable :: drawing, tip
    integer :: k, n, s, o, nf

    nf = size(flexible)
    ! The rigid bodies' energy includes rigid blades; it excludes the
    ! flexible blades. Read it and the hub's angle at each instant, on
    ! the time of the revolutions. flexible(1) chooses the first
    ! flexible blade's tip, whose azimuth is printed whether or not
    ! each_blade is set.
    energy   = rotor % energy
    energy_h = energy % at(solutions(1))
    allocate(e(num_instants), hub_eps(num_instants))
    call energy_h % values(e)
    hub_h = solutions(1) % fields(['hub_eps3'])
    call hub_h % values(hub_eps)
    ! the hub's angle in degrees and its defect at every instant, as the
    ! tables print them. The defect is of the size of round-off, and
    ! the loop is not vectorized: at -O3 a vectorized loop calls the
    ! vector sine of the system's library, a few units in the last
    ! place from the sine, which would be the whole of the defect.
    angle = [(speed * time_h % instant(k) * 180.0_dp / pi, k = 1, num_instants)]
    allocate(defect(num_instants))
    !GCC$ novector
    do k = 1, num_instants
       defect(k) = hub_eps(k) - sin(speed * time_h % instant(k) / 2.0_dp)
    end do
    if (present(design)) then
       print '(a, a, a, a, a, i0, a, a, a)', 'the rotor, ', models, ' blades, ', trim(name), ', ', &
            & num_instants, ' instants, the ', design, ' design:'
    else
       print '(a, a, a, a, a, i0, a)', 'the rotor, ', models, ' blades, ', trim(name), ', ', num_instants, &
            & ' instants:'
    end if
    n = max(1, (num_instants - 1) / (12 * revolutions))
    if (nf == 0) then
       ! The drivers' work to each instant, the trapezoid rule on their
       ! power (multibody_dynamics, mechanism): the energy less its
       ! value at the first instant less that work is the error of the
       ! march and of the rule, zero as the steps refine.
       power   = rotor % power
       power_h = power % at(solutions(1))
       allocate(p(num_instants), work(num_instants))
       call power_h % values(p)
       work(1) = 0.0_dp
       do k = 2, num_instants
          work(k) = work(k - 1) + (time_h % instant(k) - time_h % instant(k - 1)) * (p(k) + p(k - 1)) / 2.0_dp
       end do
       print '(a)', '   angle         energy   hub eps3 - sin(w t/2)   drivers'' work   energy - E(0) - work'
       do k = 1, num_instants, n
          print '(f8.1, es16.8, es14.3, es16.8, es14.3)', angle(k), e(k), defect(k), work(k), e(k) - e(1) - work(k)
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
          sampled = rotor % pairs(o) % at(solutions(1))
          call sampled % values(a)
          sampled = rotor % momentum(o) % at(solutions(1))
          call sampled % values(b)
          sampled = rotor % frame(o) % at(solutions(1))
          call sampled % values(c)
          pairs   = max(pairs, maxval(abs(a)))
          balance = max(balance, maxval(abs(b - c)))
          frame   = max(frame, maxval(abs(c)))
       end do
       print '(a, es12.3, a)', '   the joints'' forces: the frame''s at most ', frame, ' N, and relative to it at most'
       print '(a, 2es12.3)', '   the forces of each joint of two bodies summed, the momentum''s rate less gravity &
            &less the frame''s force ', pairs / frame, balance / frame
       if (this_image() == 1) then
          call scenario_record('march', name, design)
          call link % put('models', models)
          call link % put('angle', angle)
          call link % put('energy', e)
          call link % put('hub_defect', defect)
          call link % put('drivers_work', work)
          call link % put('energy_less_work', e - e(1) - work)
          call link % put('frame', frame)
          call link % put('pairs', pairs / frame)
          call link % put('balance', balance / frame)
          call link % send()
       end if
    else
       tip   = 'blade_' // trim(azimuth(flexible(1) - 1))
       names = [character(len=32) :: tip // '_u', tip // '_v', tip // '_w']
       if (trim(blades(flexible(1))) == 'beam') names = [character(len=32) :: names, tip // '_phi']
       tip_h = solutions(2) % fields(names)
       if (trim(blades(flexible(1))) == 'beam') then
          print '(a, a, a)', '   angle   bodies'' energy   hub eps3 - sin(w t/2)    the tip of the blade at ', &
               & trim(azimuth(flexible(1) - 1)), ': u, v, w, phi'
       else
          print '(a, a, a)', '   angle   bodies'' energy   hub eps3 - sin(w t/2)    the corner of the tip of the &
               &blade at ', trim(azimuth(flexible(1) - 1)), ': u, v, w'
       end if
       do k = 1, num_instants, n
          print '(f8.1, es16.8, es14.3, 4es14.5)', angle(k), e(k), defect(k), &
               & tip_h % value((k - 1) * np(1) + tip_point(1), :)
       end do
       if (this_image() == 1) then
          call scenario_record('march', name, design)
          call link % put('models', models)
          call link % put('angle', angle)
          call link % put('energy', e)
          call link % put('hub_defect', defect)
          call link % put('tip_blade', trim(azimuth(flexible(1) - 1)))
          do o = 1, size(names)
             call link % put('tip_' // trim(names(o)(len(tip) + 2:)), &
                  & [(tip_h % value((k - 1) * np(1) + tip_point(1), o), k = 1, num_instants)])
          end do
          call link % send()
       end if

       ! THE FUNCTIONS over the flexible blades, each blade on its own
       ! manifold, with their derivatives along the design where it is
       ! expanded. The mass is the sum of the blades' masses. The smooth
       ! maximum of the failure index over every blade is the union of
       ! the blades' own (union_at), of the weight w over the P flexible
       ! blades,
       !
       !      ks = (1/w) log((exp(w ks_1) + ... + exp(w ks_P)) / P),
       !
       ! which over blades of one kind is the smooth maximum over the
       ! union of their regions, and its derivative is
       ! pi_1 dks_1 + ... + pi_P dks_P, with pi_s the fraction
       ! exp(w ks_s) / sum_t exp(w ks_t). The largest failure index at the nodes is
       ! the largest of the blades'. With each_blade, each blade's own
       ! follows in flexible order. Their expansion derivatives follow
       ! the mass and the two ks derivatives in each row of the table;
       ! designs supplies every coordinate's name.
       do s = 1, nf
          measured = masses(s) % at(solutions(1 + s))
          if (s == 1) allocate(mass(size(measured % value, 2)), blade_ks(size(measured % value, 2), nf), source=0.0_dp)
          mass = mass + measured % value(1, :)
          measured = kss(s) % at(solutions(1 + s))
          blade_ks(:, s) = measured % value(1, :)
       end do
       measured   = union_at(kss(1:nf), solutions(2:1 + nf))
       ks         = measured % value(1, :)
       blade_peak = [(kss(s) % peak(solutions(1 + s)), s = 1, nf)]
       peak       = maxval(blade_peak)
       ! the blade element's mean thrust and power of each flexible beam
       if (blade_element) then
          allocate(thrust_mean(nf), power_mean(nf))
          do s = 1, nf
             measured = thrusts(s) % at(solutions(1 + s))
             thrust_mean(s) = measured % value(1, 1) / march_time()
             measured = powers(s) % at(solutions(1 + s))
             power_mean(s) = measured % value(1, 1) / march_time()
          end do
          print '(a, *(es24.16))', '   the mean thrust of each flexible beam, N        ', thrust_mean
          print '(a, *(es24.16))', '   the mean power of each flexible beam, W         ', power_mean
       end if
       print '(a, es24.16)', '   the blades'' mass over the revolutions, kg s     ', mass(1)
       if (sectioned) then
          print '(a)', '   no failure index: the stations do not state the section''s fibres'
       else
          print '(a, es24.16)', '   the smooth maximum of their failure index      ', ks(1)
          print '(a, es24.16)', '   the largest failure index at the nodes         ', peak
       end if
       if (each_blade .and. .not. sectioned) then
          do s = 1, nf
             print '(a, a, a, 2es24.16)', '   the smooth maximum and the largest of the blade at ', &
                  & azimuth(flexible(s) - 1), '  ', blade_ks(1, s), blade_peak(s)
          end do
       end if
       if (this_image() == 1) then
          call scenario_record('functions', name, design)
          call link % put('mass', mass(1))
          if (.not. sectioned) then
             call link % put('ks', ks(1))
             call link % put('peak', peak)
          end if
          if (blade_element) then
             call link % put('thrust', thrust_mean)
             call link % put('power', power_mean)
          end if
          if (each_blade .and. .not. sectioned) then
             call link % put('blades', [(azimuth(flexible(s) - 1), s = 1, nf)])
             call link % put('blade_ks', blade_ks(1, :))
             call link % put('blade_peak', blade_peak)
          end if
          call link % send()
       end if
       if (strips > 0 .and. optimize) then
          if (present(design)) then
             if (design == 'optimized') then
                names = designs
                found = solutions(1) % fields(names)
                found_thickness = found % value(1, :)
                print '(a)', '   the thickness found, strip by strip, then with chords the chord, and the &
                     &multiplier of the stress'
                print '(8es16.8)', found_thickness
                ! the multiplier of the bound over every blade, that of
                ! the first blade's manifold, each manifold's being the
                ! union's, or with each_blade the multiplier of each
                ! blade's bound on its manifold, in flexible order
                allocate(multipliers(0))
                do s = 1, merge(nf, 1, each_blade)
                   found = solutions(1 + s) % fields(['mu_ks'])
                   multipliers = [multipliers, found % value(1, 1)]
                end do
                print '(a, *(es24.16))', '   mu_ks ', multipliers
                allocate(lifts(0))
                if (blade_element .and. thrust_required > 0.0_dp) then
                   do s = 1, nf
                      found = solutions(1 + s) % fields(['mu_thrust'])
                      lifts = [lifts, found % value(1, 1)]
                   end do
                   print '(a, *(es24.16))', '   mu_thrust ', lifts
                end if
                if (this_image() == 1) then
                   call scenario_record('design', name, design)
                   call link % put('coordinates', designs)
                   call link % put('thickness', found_thickness)
                   call link % put('mu_ks', multipliers)
                   if (size(lifts) > 0) call link % put('mu_thrust', lifts)
                   call link % put('ended', trim(merge('tolerance    ', 'most_iterates', design_converged)))
                   call link % send()
                end if
             end if
          end if
       else if (strips > 0 .and. sensitivities) then
          ! every manifold fixes the design, and the derivative along each
          ! design coordinate is minus the sum of the multipliers of its
          ! pins
          allocate(kappa(size(designs)), source=0.0_dp)
          do s = 1, size(solutions)
             found = solutions(s) % fields(['kappa'])
             kappa = kappa + found % value(1, 1:size(designs))
          end do
          print '(a)', '   along the thickness of each strip: the mass''s, the smooth maximum''s by the expansion and &
               &by the reverse sweep'
          do k = 1, size(designs)
             if (each_blade) then
                print '(a8, *(es24.16))', designs(k), mass(1 + k), ks(1 + k), -kappa(k), (blade_ks(1 + k, s), s = 1, nf)
             else
                print '(i8, 3es24.16)', k, mass(1 + k), ks(1 + k), -kappa(k)
             end if
             if (this_image() == 1) then
                call scenario_record('sensitivity', name, design)
                call link % put('coordinate', trim(designs(k)))
                call link % put('mass', mass(1 + k))
                call link % put('ks_expansion', ks(1 + k))
                call link % put('ks_reverse', -kappa(k))
                if (each_blade) call link % put('blade_ks', blade_ks(1 + k, :))
                call link % send()
             end if
          end do
       end if
    end if

    ! the motion of every body, the loads of every joint and the fields
    ! of every flexible blade, at every instant
    call motion_records(rotor, solutions(1), name, design)
    do s = 1, nf
       call field_record(rotor, s, solutions(1 + s), name, design)
    end do
    ! the pitch of every cap; the loads of the air and the stress along
    ! the span of every flexible blade, at the nodes; and where kicked,
    ! its free vibration at every digit
    call pitch_record(rises, solutions(1), name, design)
    do s = 1, nf
       if (blade_element) call loads_record(s, loads(s), solutions(1 + s), name, design)
       if (.not. sectioned) call stress_record(s, sections(s), solutions(1 + s), name, design)
       if (perturbation > 0.0_dp) call free_vibration_record(rotor, s, solutions(1 + s), name, design)
    end do

    ! The monitored quantities (rotorcraft_monitors), fields of the
    ! time of the revolutions: the least and the hub's angle in degrees
    ! where it is, the mean, and the greatest and its angle, over the
    ! instants
    if (monitors) then
       watched = rotor_monitors(rotor, speed, [0.0_dp, 0.0_dp, height])
       allocate(v(num_instants))
       print '(a)', '   the monitored quantities over the instants: the least and its angle, the mean, the greatest &
            &and its angle'
       do k = 1, size(watched % field)
          sampled = watched % field(k) % at(solutions(1))
          call sampled % values(v)
          print '(3x, a30, a5, es15.6, f8.1, es15.6, es15.6, f8.1)', watched % name(k), watched % unit(k), &
               & minval(v), angle(minloc(v, 1)), sum(v) / size(v), maxval(v), angle(maxloc(v, 1))
          if (this_image() == 1) then
             call scenario_record('monitor', name, design)
             call link % put('name', trim(watched % name(k)))
             call link % put('unit', trim(watched % unit(k)))
             call link % put('least', minval(v))
             call link % put('least_at', angle(minloc(v, 1)))
             call link % put('mean', sum(v) / size(v))
             call link % put('greatest', maxval(v))
             call link % put('greatest_at', angle(maxloc(v, 1)))
             call link % put('values', v)
             call link % send()
          end if
       end do
    end if

    ! Draw each beam and plate with its own strips at the design found,
    ! o locating its set in found_thickness; without each_blade all of
    ! them use the shared set. The solids and the rigid blades retain
    ! their surfaces.
    if (len_trim(meshes) > 0) then
       drawing = 'rotor'
       if (.not. alone) drawing = drawing // '_' // trim(name)
       if (present(design)) drawing = drawing // '_' // design
       drawn = rotor
       if (allocated(found_thickness)) then
          do k = 1, size(drawn % part_surfaces)
             if (kind_of(blades(flexible(k))) == BODY_SOLID) cycle
             o = 0
             if (each_blade) o = (findloc(designed, flexible(k), 1) - 1) * strips
             drawn % part_surfaces(k) = plate_surface(flexible(k) - 1, found_thickness(o + 1:o + strips))
          end do
       end if
       call drawn % draw(solutions, drawing, every)
    end if

  end subroutine reported

  !===================================================================!
  ! THE SCENE of the run, once, before the march: each body with its
  ! centre in the reference configuration, its mass and the mesh of
  ! its surface in rotor_bodies.txt, none for a blade; each blade's
  ! model and the corners of its box at thickness(1), in the order of
  ! plate_surface; each elastic part with the body it is fixed to, its
  ! root and its axes, span, chord and thickness; each joint with its
  ! bodies and the kind of each condition, p on a point, its reaction a
  ! force, and d on a direction or a rotation, its reaction a moment;
  ! and the root and the tip of each blade, each on the body that
  ! bears it, the blade or, where flexible, its cap.
  !===================================================================!

  subroutine scene_record(rotor)

    type(mechanism), intent(in) :: rotor

    type(body_table) :: table
    character(len=32), allocatable :: words(:), meshes_of(:), on(:), other(:), kinds(:), carriers(:), marks(:)
    real(dp), allocatable :: centres(:,:), masses_of(:), corners(:,:), roots(:,:), axes(:,:), places(:,:)
    real(dp), allocatable :: mesh_turns(:,:)
    real(dp) :: tilted(3,3)
    character(len=32) :: letters
    integer :: b, j, k, i, c, n, row_of

    if (this_image() /= 1) return
    table = settled_table()
    n = size(rotor % bodies)
    allocate(words(n), meshes_of(n), centres(3, n), masses_of(n), mesh_turns(12, n))
    do b = 1, n
       words(b)      = rotor % bodies(b) % name
       centres(:, b) = rotor % bodies(b) % centre
       masses_of(b)  = rotor % bodies(b) % mass
       meshes_of(b)  = ''
       mesh_turns(:, b) = [1.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, 0.0_dp, &
            & 0.0_dp]
       do row_of = 1, size(table % name)
          if (table % name(row_of) /= words(b)) cycle
          meshes_of(b)     = table % mesh(row_of)
          mesh_turns(:, b) = [reshape(transpose(table % turn(:, :, row_of)), [9]), table % shift(:, row_of)]
       end do
    end do
    call link % begin('scene')
    call link % put('bodies', words)
    call link % put('centres', centres)
    call link % put('masses', masses_of)
    call link % put('mesh_turns', mesh_turns)
    call link % put('meshes', meshes_of)
    ! the blades: their models, and the corners of each box
    deallocate(words)
    allocate(words(4), corners(3, 32), carriers(8), places(3, 8), marks(8))
    do k = 1, 4
       words(k) = azimuth(k - 1)
       do i = 1, 8
          if (precone == 0.0_dp) then
             corners(:, 8 * (k - 1) + i) = turned([merge(tip, root, btest(i - 1, 0)), &
                  & merge(chord, -chord, btest(i - 1, 1)) / 2.0_dp, &
                  & height + merge(1.0_dp, -1.0_dp, btest(i - 1, 2)) * thickness(1) / 2.0_dp], k - 1)
          else
             tilted = blade_axes(k - 1)
             corners(:, 8 * (k - 1) + i) = turned([root, 0.0_dp, height], k - 1) &
                  & + merge(tip - root, 0.0_dp, btest(i - 1, 0)) * tilted(:, 1) &
                  & + (merge(chord, -chord, btest(i - 1, 1)) / 2.0_dp) * tilted(:, 2) &
                  & + (merge(1.0_dp, -1.0_dp, btest(i - 1, 2)) * thickness(1) / 2.0_dp) * tilted(:, 3)
          end if
       end do
       if (trim(blades(k)) == 'rigid') then
          carriers(2 * k - 1:2 * k) = 'blade_' // trim(azimuth(k - 1))
       else
          carriers(2 * k - 1:2 * k) = 'cap_' // trim(azimuth(k - 1))
       end if
       places(:, 2 * k - 1) = turned([root, 0.0_dp, height], k - 1)
       if (precone == 0.0_dp) then
          places(:, 2 * k)  = turned([tip, 0.0_dp, height], k - 1)
       else
          tilted = blade_axes(k - 1)
          places(:, 2 * k)  = turned([root, 0.0_dp, height], k - 1) + (tip - root) * tilted(:, 1)
       end if
       marks(2 * k - 1)     = 'root of blade_' // trim(words(k))
       marks(2 * k)         = 'tip of blade_' // trim(words(k))
    end do
    call link % put('blades', words)
    call link % put('models', blades)
    call link % put('boxes', corners)
    call link % put('marks', marks)
    call link % put('mark_bodies', carriers)
    call link % put('mark_points', places)
    ! the elastic parts
    n = size(rotor % parts)
    deallocate(words)
    allocate(words(n), on(n), roots(3, n), axes(3, 3 * n))
    do j = 1, n
       words(j)    = rotor % parts(j) % body % name
       on(j)       = rotor % parts(j) % base % name
       roots(:, j) = rotor % parts(j) % root
       axes(:, 3 * j - 2:3 * j) = rotor % parts(j) % axes
    end do
    call link % put('parts', words)
    call link % put('part_bodies', on)
    call link % put('part_roots', roots)
    call link % put('part_axes', axes)
    ! the joints, and the kind of each condition by its rate at the
    ! first instant: a condition on a point moves with the velocity of
    ! a body's centre, one on a direction or a rotation does not
    n = size(rotor % joints)
    deallocate(words, on)
    allocate(words(n), on(n), other(n), kinds(n))
    c = 0
    do j = 1, n
       associate (g => rotor % joints(j))
         words(j) = g % name
         on(j)    = rotor % bodies(g % body(1)) % name
         other(j) = ''
         if (g % body(2) > 0) other(j) = rotor % bodies(g % body(2)) % name
         letters = ''
         do i = 1, size(g % condition)
            c = c + 1
            if (any(rotor % rate(1:3, c) /= 0.0_dp) .or. any(rotor % rate(7:9, c) /= 0.0_dp)) then
               letters = trim(letters) // 'p'
            else
               letters = trim(letters) // 'd'
            end if
         end do
         kinds(j) = letters
       end associate
    end do
    call link % put('joints', words)
    call link % put('joint_bodies', on)
    call link % put('joint_others', other)
    call link % put('joint_kinds', kinds)
    call link % send()

  end subroutine scene_record

  !===================================================================!
  ! THE MOTION of each body and the loads of each joint at every
  ! instant, on the time of the revolutions. Of a body: the
  ! displacement u of its centre, its velocity v and acceleration a, in
  ! the frame's axes; its Euler parameters e, eta then eps; its angular
  ! velocity w and acceleration dw, in its own axes; its kinetic and
  ! potential energies; where the solution is a Lagrangian's, the
  ! multiplier of its motion's rows, its adjoint; and where the design
  ! is expanded, the derivatives of u and e along each design
  ! coordinate. Of a joint: its force on its first body in the frame's
  ! axes, its rate of work, and the reaction of each condition.
  !===================================================================!

  subroutine motion_records(rotor, solution, name, design)

    type(mechanism)     , intent(in) :: rotor
    type(discrete_field), intent(in) :: solution
    character(len=*)    , intent(in) :: name
    character(len=*)    , intent(in), optional :: design

    type(continuous_field) :: w(3), f(3)
    real(dp), allocatable :: series(:,:)
    character(len=32), allocatable :: names(:), multipliers_of(:)
    integer :: b, d, j, k, columns

    if (this_image() /= 1) return
    columns = 0
    if (allocated(solution % jet)) columns = size(solution % jet, 3) - 1
    allocate(series(num_instants, 7))
    do b = 1, size(rotor % bodies)
       associate (body => rotor % bodies(b))
         call scenario_record('body', name, design)
         call link % put('name', body % name)
         names = [character(len=32) :: body % name // '_u1', body % name // '_u2', body % name // '_u3', &
              & body % name // '_eta', body % name // '_eps1', body % name // '_eps2', body % name // '_eps3']
         call stored(solution, names, 0, series)
         call link % put('u', series(:, 1:3))
         call link % put('e', series(:, 4:7))
         do d = 1, 3
            series(:, d)     = sampled(body % velocity(d), solution)
            series(:, 3 + d) = sampled(body % acceleration(d), solution)
         end do
         call link % put('v', series(:, 1:3))
         call link % put('a', series(:, 4:6))
         w = body % angular_velocity()
         do d = 1, 3
            series(:, d) = sampled(w(d), solution)
         end do
         w = body % angular_acceleration()
         do d = 1, 3
            series(:, 3 + d) = sampled(w(d), solution)
         end do
         call link % put('w', series(:, 1:3))
         call link % put('dw', series(:, 4:6))
         series(:, 1) = sampled(body % kinetic_energy(), solution)
         series(:, 2) = sampled(body % potential_energy(rotor % gravity), solution)
         call link % put('T', series(:, 1))
         call link % put('V', series(:, 2))
         if (count(solution % name == body % name // '_motion') == 7) then
            multipliers_of = [character(len=32) :: (body % name // '_motion', d = 1, 7)]
            call stored(solution, multipliers_of, 0, series)
            call link % put('motion_multiplier', series)
         end if
         do k = 1, min(columns, size(designs))
            call stored(solution, names, k, series)
            call link % put('u_along_' // trim(designs(k)), series(:, 1:3))
            call link % put('e_along_' // trim(designs(k)), series(:, 4:7))
         end do
         call link % send()
       end associate
    end do
    do j = 1, size(rotor % joints)
       associate (g => rotor % joints(j))
         call scenario_record('joint', name, design)
         call link % put('name', g % name)
         f = rotor % force(g % name, rotor % bodies(g % body(1)) % name)
         do d = 1, 3
            series(:, d) = sampled(f(d), solution)
         end do
         call link % put('f', series(:, 1:3))
         series(:, 1) = sampled(rotor % rate_of_work(g % name), solution)
         call link % put('P', series(:, 1))
         deallocate(series)
         allocate(series(num_instants, size(g % reaction)))
         do k = 1, size(g % reaction)
            series(:, k) = sampled(g % reaction(k), solution)
         end do
         call link % put('l', series)
         deallocate(series)
         allocate(series(num_instants, 7))
         call link % send()
       end associate
    end do

  end subroutine motion_records

  ! the components of a solution of time named, in order, at every
  ! instant, in the column given of the jet, 0 the value and k the
  ! derivative along the k-th design coordinate; a name repeated reads
  ! its next component
  subroutine stored(solution, named, column, out)
    type(discrete_field), intent(in)    :: solution
    character(len=*)    , intent(in)    :: named(:)
    integer             , intent(in)    :: column
    real(dp)            , intent(inout) :: out(:,:)
    integer :: i, m, left, c
    do i = 1, size(named)
       left = count(named(1:i) == named(i))
       c = 0
       do m = 1, size(solution % name)
          if (solution % name(m) /= named(i)) cycle
          left = left - 1
          if (left == 0) then
             c = m
             exit
          end if
       end do
       if (c == 0) error stop 'rotorcraft_dynamics: a record reads a component the solution does not have: ' &
            & // trim(named(i))
       if (column == 0) then
          out(:, i) = solution % value(:, c)
       else
          out(:, i) = solution % jet(solution % slot(c), :, 1 + column)
       end if
    end do
  end subroutine stored

  ! a field of the time of the revolutions at every instant
  function sampled(field, solution) result(v)
    type(continuous_field), intent(in) :: field
    type(discrete_field)  , intent(in) :: solution
    real(dp) :: v(num_instants)
    type(discrete_field) :: at
    at = field % at(solution)
    call at % values(v)
  end function sampled

  !===================================================================!
  ! THE FIELDS of the s-th flexible blade at every instant, on its own
  ! manifold. The blade's model, method and degree; the body it is
  ! fixed to, its root and its axes; the coordinates of its region,
  ! along the span from its root, then across the chord and the
  ! thickness from their middles; the positions of its points and of
  ! the nodes of the quadrature of one instant. Its fields, u, v and w
  ! along its axes and, of a beam, phi the twist about its span, at
  ! the nodes, the values its method forms there, and at the points,
  ! the values its method stores, the coefficients of the basis by
  ! splines; where the design is expanded, the derivative of each
  ! along each design coordinate at both; and where the solution is a
  ! Lagrangian's, the multiplier of the blade's deformation at the
  ! points, its adjoint, each component the multiplier of the rows of
  ! one field. Each is a list over the instants of its values at the
  ! points, or at the nodes. With inflow = vortices, the wake's panels'
  ! edges and middles, and over the instants each panel's circulation
  ! and the inflow at its middle, unknowns of time alone (rotor_wake).
  !===================================================================!

  subroutine field_record(rotor, s, solution, name, design)

    type(mechanism)     , intent(in) :: rotor
    integer             , intent(in) :: s
    type(discrete_field), intent(in) :: solution
    character(len=*)    , intent(in) :: name
    character(len=*)    , intent(in), optional :: design

    character(len=4), parameter :: suffix(4) = ['u   ', 'v   ', 'w   ', 'phi ']
    character(len=32), allocatable :: fields_of(:), coordinates_of(:), short(:), adjoint(:), units(:)
    character(len=:), allocatable :: blade
    real(dp), allocatable :: points(:,:), nodes(:,:), at_points(:,:), at_nodes(:,:), at_instants(:,:)
    integer , allocatable :: slot_of(:), row_of(:), node_of(:,:)
    integer :: k, body, nf_, j, c, m, i, part, columns, nn, column, f
    character(len=12) :: numeral
    character(len=11), parameter :: wake_kinds(2) = ['circulation', 'inflow     ']

    if (this_image() /= 1) return
    k     = flexible(s)
    body  = kind_of(blades(k))
    blade = 'blade_' // trim(azimuth(k - 1))
    nf_   = merge(4, 3, body == BODY_BEAM)
    part  = 0
    do j = 1, size(rotor % parts)
       if (rotor % parts(j) % body % name == blade) part = j
    end do
    columns = 0
    if (allocated(solution % jet)) columns = min(size(solution % jet, 3) - 1, size(designs))
    call scenario_record('field', name, design)
    call link % put('blade', trim(azimuth(k - 1)))
    call link % put('model', trim(blades(k)))
    call link % put('method', trim(methods(k)))
    call link % put('degree', degrees(k))
    call link % put('host', rotor % parts(part) % base % name)
    call link % put('root', rotor % parts(part) % root)
    call link % put('axes', rotor % parts(part) % axes)
    coordinates_of = [character(len=32) :: 'x', 'y', 'z']
    call link % put('coordinates', coordinates_of(1:body))
    ! the points of one instant, and the nodes of one instant: those at
    ! the time of the first instant of nonzero weight in its face
    select type (on => solution % on)
    type is (discrete_manifold)
       allocate(points(body, np(s)))
       do j = 1, np(s)
          associate (x => on % position(on % point_of(1, j)))
            points(:, j) = x(2:1 + body)
          end associate
       end do
    end select
    call node_places(s, solution, nodes, node_of)
    nn = size(nodes, 2)
    call link % put('points', points)
    call link % put('nodes', nodes)
    call link % put('stored', merge('coefficients', 'values      ', trim(methods(k)) == 'isogeometric'))
    fields_of = [character(len=32) :: (blade // '_' // trim(suffix(j)), j = 1, nf_)]
    short     = [character(len=32) :: (trim(suffix(j)), j = 1, nf_)]
    units     = [character(len=32) :: 'm', 'm', 'm', 'rad']
    call link % put('fields', short)
    call link % put('units', units(1:nf_))
    ! the slot of each field in the rule of the points, and its row in
    ! the rule of the nodes, by the number of its field in both
    allocate(slot_of(nf_), row_of(nf_))
    do j = 1, nf_
       c = findloc(solution % name, fields_of(j), 1)
       if (c == 0) error stop 'rotorcraft_dynamics: a blade''s solution has no component ' // trim(fields_of(j))
       slot_of(j) = solution % slot(c)
       row_of(j)  = 0
       do f = 1, solution % rule % num_fields()
          if (solution % rule % offset_of_field(f) + 1 /= slot_of(j)) cycle
          if (allocated(solution % node_rule)) then
             row_of(j) = solution % node_rule % offset_of_field(f) + 1
          else
             row_of(j) = slot_of(j)
          end if
       end do
       if (row_of(j) == 0) error stop 'rotorcraft_dynamics: a blade''s field has no row at the nodes: ' &
            & // trim(fields_of(j))
    end do
    allocate(at_points(np(s), num_instants), at_nodes(nn, num_instants))
    do column = 0, columns
       do j = 1, nf_
          do i = 1, num_instants
             at_points(:, i) = solution % jet(slot_of(j), (i - 1) * np(s) + 1:i * np(s), 1 + column)
             at_nodes(:, i)  = solution % node_jet(row_of(j), node_of(:, i), 1 + column)
          end do
          if (column == 0) then
             call link % put('points_' // trim(suffix(j)), at_points)
             call link % put('nodes_' // trim(suffix(j)), at_nodes)
          else
             call link % put('points_' // trim(suffix(j)) // '_along_' // trim(designs(column)), at_points)
             call link % put('nodes_' // trim(suffix(j)) // '_along_' // trim(designs(column)), at_nodes)
          end if
       end do
    end do
    if (columns > 0) call link % put('designs', designs(1:columns))
    ! the wake's panels and its unknowns of time alone, at each instant's
    ! first point, every point of an instant bearing the same values
    if (vortices) then
       call link % put('wake_edges', wake % edges)
       call link % put('wake_middles', wake % middles)
       allocate(at_instants(wake % panels, num_instants))
       do m = 1, 2
          do j = 1, wake % panels
             write(numeral, '(i0)') j
             c = findloc(solution % name, blade // '_' // trim(wake_kinds(m)) // '_' // trim(numeral), 1)
             if (c == 0) error stop 'rotorcraft_dynamics: a blade''s solution has no component ' // blade // '_' &
                  & // trim(wake_kinds(m)) // '_' // trim(numeral)
             do i = 1, num_instants
                at_instants(j, i) = solution % jet(solution % slot(c), (i - 1) * np(s) + 1, 1)
             end do
          end do
          call link % put('wake_' // trim(wake_kinds(m)), at_instants)
       end do
    end if
    ! the multiplier of the deformation, at the points
    if (count(solution % name == blade // '_deformation') == nf_) then
       c = 0
       do m = 1, size(solution % name)
          if (solution % name(m) /= blade // '_deformation') cycle
          c = c + 1
          do i = 1, num_instants
             at_points(:, i) = solution % value((i - 1) * np(s) + 1:i * np(s), m)
          end do
          call link % put('points_deformation_' // trim(suffix(c)), at_points)
       end do
       adjoint = [character(len=32) :: ('deformation_' // trim(suffix(j)), j = 1, nf_)]
       call link % put('adjoint', adjoint)
    end if
    call link % send()

  end subroutine field_record

  !===================================================================!
  ! THE NODES of the s-th flexible blade's solution: the places of the
  ! nodes of one instant, those of nonzero weight in their faces at
  ! the time of the first node, and the node of each instant at the
  ! place of each of them, the nodes of nonzero weight in their faces
  ! read in order, the instants increasing
  !===================================================================!

  subroutine node_places(s, solution, nodes, node_of)

    integer              , intent(in)  :: s
    type(discrete_field) , intent(in)  :: solution
    real(dp), allocatable, intent(out) :: nodes(:,:)
    integer , allocatable, intent(out) :: node_of(:,:)

    ! two coordinates x formed by the same arithmetic are one place
    ! where they differ by less than round_off (1 + |x|), far beneath
    ! the distance between two nodes
    real(dp), parameter   :: round_off = 1.0e-12_dp
    integer , allocatable :: chosen(:)
    integer               :: body, nn, i, m, n, q
    real(dp)              :: t

    body   = kind_of(blades(flexible(s)))
    t      = solution % node_position(1, 1)
    chosen = pack([(n, n = 1, size(solution % node_face_weight))], &
         & solution % node_position(1, :) == t .and. solution % node_face_weight > 0.0_dp)
    nn     = size(chosen)
    nodes  = solution % node_position(2:1 + body, chosen)
    allocate(node_of(nn, num_instants), source=0)
    i = 1
    do q = 1, size(solution % node_face_weight)
       if (solution % node_face_weight(q) <= 0.0_dp) cycle
       do while (i < num_instants .and. solution % node_position(1, q) > time_h % instant(i) &
            & + round_off * (1.0_dp + abs(time_h % instant(i))))
          i = i + 1
       end do
       if (abs(solution % node_position(1, q) - time_h % instant(i)) > round_off * (1.0_dp + abs(time_h % instant(i)))) &
            & cycle
       do m = 1, nn
          if (all(abs(solution % node_position(2:1 + body, q) - nodes(:, m)) <= round_off * (1.0_dp + abs(nodes(:, m))))) then
             if (node_of(m, i) == 0) node_of(m, i) = q
             exit
          end if
       end do
    end do
    if (any(node_of == 0)) error stop 'rotorcraft_dynamics: an instant of a blade has no node at the place of a node &
         &of the first'

  end subroutine node_places

  !===================================================================!
  ! A field's components at every node of a solution, values(n, c),
  ! each read on the jet at the node as the library reads a smooth
  ! maximum there (operation_field, maximum_parts), so that the values
  ! are exact at the nodes where the points store the coefficients of
  ! splines. The slots of the jet the field reads are laid out as the
  ! library's jet_slots lays them out (jet_slots_of)
  !===================================================================!

  function at_nodes(field, solution) result(values)

    type(continuous_field), intent(in) :: field
    type(discrete_field)  , intent(in) :: solution
    real(dp), allocatable              :: values(:,:)

    type(expression)      :: g
    integer , allocatable :: slot(:)
    real(dp), allocatable :: q(:), w(:), gd(:), designs(:)
    integer               :: c, p, k

    if (.not. (allocated(solution % node_jet) .and. allocated(solution % rule))) error stop &
         & 'rotorcraft_dynamics: a field is read at the nodes of a solution that stores its jet there'
    designs = solution % on % expansion % values()
    allocate(values(size(solution % node_jet, 2), size(field % component)))
    do c = 1, size(field % component)
       g = jet_form(field % component(c))
       if (allocated(solution % node_rule)) then
          call jet_slots_of(g, solution % node_rule, slot)
       else
          call jet_slots_of(g, solution % rule, slot)
       end if
       if (allocated(q)) deallocate(q, w, gd)
       allocate(q(0:size(slot) - 1), w(0:size(slot) - 1), gd(size(designs)))
       do p = 1, size(values, 1)
          do k = 0, size(slot) - 1
             q(k) = solution % node_jet(slot(k), p, 1)
          end do
          call g % gradient_at(q, designs, values(p, c), w, solution % node_position(:, p), gd)
       end do
    end do

  end function at_nodes

  !===================================================================!
  ! The slot of the rule's jet of each component an expression reads:
  ! the value and the derivatives along the first coordinate of each
  ! field, then its derivatives along each later coordinate, as the
  ! library's jet_slots, which its module keeps private, lays them out
  !===================================================================!

  subroutine jet_slots_of(g, rule, slot)

    type(expression)    , intent(in)  :: g, rule
    integer, allocatable, intent(out) :: slot(:)

    integer :: f, d, c, o, a

    allocate(slot(0:g % num_components() - 1), source=0)
    do f = 1, g % num_fields() - g % num_multipliers()
       if (f > rule % num_fields() - rule % num_multipliers()) error stop 'rotorcraft_dynamics: a field read at &
            &the nodes reads an unknown the solution does not store'
       if (g % degree_of_field(f) > rule % degree_of_field(f)) error stop 'rotorcraft_dynamics: a field read at &
            &the nodes reads a rate the solution does not store'
       do d = 0, g % degree_of_field(f)
          slot(g % offset_of_field(f) + d) = rule % offset_of_field(f) + d + 1
       end do
       do c = FIRST_COORDINATE + 1, g % num_coordinates()
          if (c > rule % num_coordinates()) error stop 'rotorcraft_dynamics: a field read at the nodes reads a &
               &coordinate the solution does not'
          if (g % degree_along(c) > rule % degree_along(c) .or. g % mixed_degree(f) > rule % mixed_degree(f)) &
               & error stop 'rotorcraft_dynamics: a field read at the nodes reads a derivative the solution does &
               &not store'
          do a = 0, g % mixed_degree(f)
             do o = 1, g % degree_along(c)
                slot(g % component_at(c, o, f, a)) = rule % component_at(c, o, f, a) + 1
             end do
          end do
       end do
    end do

  end subroutine jet_slots_of

  ! the order of places along the span, the nearest the root first
  function along_span(x) result(order)
    real(dp), intent(in) :: x(:)
    integer, allocatable :: order(:)
    integer :: i, j, t
    order = [(i, i = 1, size(x))]
    do i = 2, size(x)
       t = order(i)
       j = i - 1
       do while (j >= 1)
          if (x(order(j)) <= x(t)) exit
          order(j + 1) = order(j)
          j = j - 1
       end do
       order(j + 1) = t
    end do
  end function along_span

  !===================================================================!
  ! THE PITCH of each cap over the instants, in degrees: the arcsine of
  ! the rise of its chord axis out of the plane of the hub, the angle
  ! the blade element reads by its series, at a stride that writes at
  ! most 721 instants. In hover the push rods are still, and each cap
  ! keeps the pitch of its rest.
  !===================================================================!

  subroutine pitch_record(rises, solution, name, design)

    type(continuous_field), intent(in) :: rises(4)
    type(discrete_field)  , intent(in) :: solution
    character(len=*)      , intent(in) :: name
    character(len=*)      , intent(in), optional :: design

    real(dp)              :: v(num_instants), pitches(num_instants, 4)
    integer , allocatable :: picked(:)
    integer               :: k, i, stride

    do k = 1, 4
       v = sampled(rises(k), solution)
       pitches(:, k) = asin(max(-1.0_dp, min(1.0_dp, v))) * (180.0_dp / pi)
    end do
    if (this_image() /= 1) return
    print '(a)', '   the pitch of each cap over the instants, in degrees: the least, the mean and the greatest'
    do k = 1, 4
       print '(3x, a, a4, 3es18.9)', 'cap_', azimuth(k - 1), minval(pitches(:, k)), &
            & sum(pitches(:, k)) / num_instants, maxval(pitches(:, k))
    end do
    stride = max(1, ceiling(real(num_instants - 1, dp) / 720.0_dp))
    picked = [(i, i = 1, num_instants, stride)]
    call scenario_record('pitch', name, design)
    call link % put('angle', [(speed * time_h % instant(picked(i)) * 180.0_dp / pi, i = 1, size(picked))])
    call link % put('blades', [(azimuth(k - 1), k = 1, 4)])
    do k = 1, 4
       call link % put('pitch_' // trim(azimuth(k - 1)), pitches(picked, k))
    end do
    if (stride > 1) call link % put('stride', stride)
    call link % send()

  end subroutine pitch_record

  !===================================================================!
  ! THE LOADS of the air on the s-th flexible beam along its span, at
  ! the nodes of the quadrature of one instant in order from the root:
  ! the pitch theta, the angle of attack alpha and the inflow angle
  ! phi_i on the plane of the hub in degrees, the lift L' across the
  ! relative velocity and the drag D' along it, and the loads on the
  ! cap's axes, on the lag against the rotation and up the flap, in
  ! N/m, and with the twist the air's moment about the elastic axis,
  ! nose up, in N m/m, each the least, the mean and the greatest over
  ! the instants. In a steady hover the three are one at every node;
  ! they follow the cap's pitch and the beam's motion.
  !===================================================================!

  subroutine loads_record(s, loads, solution, name, design)

    integer               , intent(in) :: s
    type(continuous_field), intent(in) :: loads
    type(discrete_field)  , intent(in) :: solution
    character(len=*)      , intent(in) :: name
    character(len=*)      , intent(in), optional :: design

    character(len=8), parameter :: quantities(8) = [character(len=8) :: 'theta', 'alpha', 'inflow', 'lift', &
         &                                           'drag', 'lag', 'flap', 'moment']
    character(len=8), parameter :: units(8) = [character(len=8) :: 'deg', 'deg', 'deg', 'N/m', 'N/m', 'N/m', &
         &                                      'N/m', 'N m/m']
    real(dp), allocatable :: values(:,:), nodes(:,:), series(:), least(:), mean(:), greatest(:)
    integer , allocatable :: node_of(:,:), order(:)
    real(dp)              :: scale
    integer               :: c, m, nn, nq

    values = at_nodes(loads, solution)
    call node_places(s, solution, nodes, node_of)
    if (this_image() /= 1) return
    nn    = size(nodes, 2)
    nq    = size(values, 2)
    order = along_span(nodes(1, :))
    allocate(least(nn), mean(nn), greatest(nn))
    call scenario_record('loads', name, design)
    call link % put('blade', trim(azimuth(flexible(s) - 1)))
    call link % put('nodes', nodes(1, order))
    call link % put('radius', nodes(1, order) + root)
    call link % put('quantities', quantities(:nq))
    call link % put('units', units(:nq))
    do c = 1, nq
       scale = merge(180.0_dp / pi, 1.0_dp, c <= 3)
       do m = 1, nn
          series      = scale * values(node_of(order(m), :), c)
          least(m)    = minval(series)
          mean(m)     = sum(series) / size(series)
          greatest(m) = maxval(series)
       end do
       call link % put(trim(quantities(c)) // '_least', least)
       call link % put(trim(quantities(c)) // '_mean', mean)
       call link % put(trim(quantities(c)) // '_greatest', greatest)
    end do
    call link % send()

  end subroutine loads_record

  !===================================================================!
  ! THE STRESS of the s-th flexible blade at the nodes of the
  ! quadrature of one instant, at each point of the section where its
  ! failure index is formed (elastic_hypotheses and operation_elasticity,
  ! stress): von Mises' stress, yield sqrt(index), in Pa, the greatest
  ! and the mean over the instants, and every value at the instant of
  ! the greatest of all. A beam's six points lie at the corners and the
  ! middles of the long sides of its section, a plate's two on its
  ! faces, each across the chord and through the thickness as a
  ! fraction of each from the middle; a solid's stress is at the node.
  !===================================================================!

  subroutine stress_record(s, sections, solution, name, design)

    integer               , intent(in) :: s
    type(continuous_field), intent(in) :: sections
    type(discrete_field)  , intent(in) :: solution
    character(len=*)      , intent(in) :: name
    character(len=*)      , intent(in), optional :: design

    real(dp), parameter   :: across(6)  = [0.5_dp, -0.5_dp, 0.5_dp, -0.5_dp, 0.0_dp, 0.0_dp]
    real(dp), parameter   :: through(6) = [0.5_dp, 0.5_dp, -0.5_dp, -0.5_dp, 0.5_dp, -0.5_dp]
    real(dp), allocatable :: values(:,:), nodes(:,:), greatest(:,:), mean(:,:), at_peak(:,:), section(:,:)
    integer , allocatable :: node_of(:,:), order(:)
    real(dp)              :: peak, largest
    integer               :: body, nn, np_, c, m, i, at

    values = at_nodes(sections, solution)
    values = yield * sqrt(max(values, 0.0_dp))
    call node_places(s, solution, nodes, node_of)
    if (this_image() /= 1) return
    body = kind_of(blades(flexible(s)))
    nn   = size(nodes, 2)
    np_  = size(values, 2)
    if (body == BODY_BEAM) then
       order = along_span(nodes(1, :))
    else
       order = [(m, m = 1, nn)]
    end if
    allocate(greatest(np_, nn), mean(np_, nn), at_peak(np_, nn))
    do m = 1, nn
       do c = 1, np_
          greatest(c, m) = maxval(values(node_of(order(m), :), c))
          mean(c, m)     = sum(values(node_of(order(m), :), c)) / num_instants
       end do
    end do
    peak = -1.0_dp
    at   = 1
    do i = 1, num_instants
       largest = maxval(values(node_of(:, i), :))
       if (largest > peak) then
          peak = largest
          at   = i
       end if
    end do
    do m = 1, nn
       at_peak(:, m) = values(node_of(order(m), at), :)
    end do
    print '(a, a, a, es16.8, a, f9.2, a)', '   the greatest von Mises stress of the blade at ', &
         & trim(azimuth(flexible(s) - 1)), ', Pa ', peak, ' at ', speed * time_h % instant(at) * 180.0_dp / pi, &
         & ' degrees'
    call scenario_record('stress', name, design)
    call link % put('blade', trim(azimuth(flexible(s) - 1)))
    call link % put('model', trim(blades(flexible(s))))
    call link % put('nodes', nodes(:, order))
    select case (body)
    case (BODY_BEAM)
       section = reshape([(across(c), through(c), c = 1, 6)], [2, 6])
       call link % put('section', section)
    case (BODY_PLATE)
       section = reshape([0.0_dp, -0.5_dp, 0.0_dp, 0.5_dp], [2, 2])
       call link % put('section', section)
    end select
    call link % put('yield', yield)
    call link % put('greatest', greatest)
    call link % put('mean', mean)
    call link % put('peak', peak)
    call link % put('peak_angle', speed * time_h % instant(at) * 180.0_dp / pi)
    call link % put('at_peak', at_peak)
    call link % send()

  end subroutine stress_record

  !===================================================================!
  ! THE FREE VIBRATION of the s-th flexible blade, which the kick starts
  ! about its equilibrium: at every instant, the values its method
  ! stores at each point of one instant, the coefficients of splines by
  ! isogeometric, of each field, and their first and second rates, at
  ! every digit, to rotorcraft_free_vibration.jsonl, one record a blade and a
  ! scenario. At each instant after the first the blade's law of motion
  ! holds among the three, so that they are the data from which its
  ! natural frequencies about its equilibrium are read.
  !
  ! With stiffness_fractions, the record also writes the second variation of each
  ! term of the blade's Lagrangian at the nodes of the first instant
  ! (multibody_dynamics, second_variation): the terms, the rows of the
  ! jet the terms read named by their field and orders (w_xt the rate of
  ! w_x), the places and the weights of the nodes, the pairs of rows a
  ! <= b in which some node's Hessian is not zero, numbered from one,
  ! and each term's Hessian in those pairs at each node, at the equilibrium
  ! and at rest, a list over the pairs of the values at the nodes; and
  ! the blade's jet at those nodes in each row of its places at every
  ! instant, a list over the instants. Each mode is a sum of the centred
  ! instants, so that its jet at the nodes is the same sum of theirs,
  ! and its stiffness divides among the terms.
  !===================================================================!

  subroutine free_vibration_record(rotor, s, solution, name, design)

    type(mechanism)     , intent(in) :: rotor
    integer             , intent(in) :: s
    type(discrete_field), intent(in) :: solution
    character(len=*)    , intent(in) :: name
    character(len=*)    , intent(in), optional :: design

    character(len=4), parameter :: suffix(4) = ['u   ', 'v   ', 'w   ', 'phi ']
    character(len=3), parameter :: rate(0:2) = ['   ', '_t ', '_tt']
    character(len=1), parameter :: along(3) = ['x', 'y', 'z']
    character(len=:), allocatable :: blade
    character(len=16), allocatable :: labels(:)
    type(term_variation) :: variation
    real(dp), allocatable :: points(:,:), at(:,:), nodes(:,:), hessian(:,:)
    integer , allocatable :: node_of(:,:), pair(:,:)
    logical , allocatable :: nonzero(:,:)
    integer :: k, body, nf_, j, c, f, slot, degree, o, i, part, a, b, m, nh, nn

    if (this_image() /= 1) return
    k     = flexible(s)
    body  = kind_of(blades(k))
    blade = 'blade_' // trim(azimuth(k - 1))
    nf_   = merge(4, 3, body == BODY_BEAM)
    if (.not. vibration_opened) then
       call vibration % open('rotorcraft_free_vibration.jsonl')
       vibration_opened = .true.
    end if
    select type (on => solution % on)
    type is (discrete_manifold)
       allocate(points(body, np(s)))
       do j = 1, np(s)
          associate (x => on % position(on % point_of(1, j)))
            points(:, j) = x(2:1 + body)
          end associate
       end do
    end select
    call vibration % begin('free_vibration')
    call vibration % put('scenario', trim(name))
    if (present(design)) call vibration % put('design', design)
    call vibration % put('blade', trim(azimuth(k - 1)))
    call vibration % put('model', trim(blades(k)))
    call vibration % put('method', trim(methods(k)))
    call vibration % put('degree', degrees(k))
    call vibration % put('laws', trim(merge('generated', 'written  ', generated)))
    call vibration % put('stored', trim(merge('coefficients', 'values      ', trim(methods(k)) == 'isogeometric')))
    call vibration % put('speed', speed)
    call vibration % put('kick', perturbation)
    call vibration % put('root', root)
    call vibration % put('tip', tip)
    call vibration % put('chord', chord)
    call vibration % put('thickness', thickness(1))
    call vibration % put('density', density)
    call vibration % put('modulus', modulus)
    call vibration % put('poisson', poisson)
    call vibration % put('gravity', gravity)
    call vibration % put('instants', [(time_h % instant(i), i = 1, num_instants)])
    call vibration % put('points', points)
    allocate(at(np(s), num_instants))
    do j = 1, nf_
       c = findloc(solution % name, blade // '_' // trim(suffix(j)), 1)
       if (c == 0) error stop 'rotorcraft_dynamics: a blade''s solution has no component ' // blade // '_' // &
            & trim(suffix(j))
       slot   = solution % slot(c)
       degree = 0
       do f = 1, solution % rule % num_fields()
          if (solution % rule % offset_of_field(f) + 1 == slot) degree = solution % rule % degree_of_field(f)
       end do
       do o = 0, min(2, degree)
          do i = 1, num_instants
             at(:, i) = solution % jet(slot + o, (i - 1) * np(s) + 1:i * np(s), 1)
          end do
          call vibration % put(trim(suffix(j)) // trim(rate(o)), at)
       end do
    end do
    if (stiffness_fractions) then
       part = 0
       do j = 1, size(rotor % parts)
          if (rotor % parts(j) % body % name == blade) part = j
       end do
       call node_places(s, solution, nodes, node_of)
       variation = rotor % second_variation(part, at=solution, nodes=node_of(:, 1))
       nh = size(variation % rows)
       nn = size(node_of, 1)
       allocate(labels(nh))
       do a = 1, nh
          labels(a) = trim(suffix(variation % unknowns(a)))
          if (all(variation % orders(:, a) == 0)) cycle
          labels(a) = trim(labels(a)) // '_'
          do j = 2, size(variation % orders, 1)
             labels(a) = trim(labels(a)) // repeat(along(j - 1), variation % orders(j, a))
          end do
          labels(a) = trim(labels(a)) // repeat('t', variation % orders(1, a))
       end do
       call vibration % put('variation_terms', variation % terms)
       call vibration % put('variation_rows', labels)
       call vibration % put('variation_defect', variation % defect)
       call vibration % put('variation_places', nodes)
       call vibration % put('variation_weights', solution % node_face_weight(node_of(:, 1)))
       ! the pairs of rows in which some node's Hessian is not zero
       allocate(nonzero(nh, nh), source=.false.)
       do b = 1, nh
          do a = 1, b
             nonzero(a, b) = any(variation % at_equilibrium(:, :, a, b) /= 0.0_dp) &
                  &          .or. any(variation % at_rest(:, :, a, b) /= 0.0_dp)
          end do
       end do
       allocate(pair(2, count(nonzero)))
       m = 0
       do b = 1, nh
          do a = 1, b
             if (.not. nonzero(a, b)) cycle
             m = m + 1
             pair(:, m) = [a, b]
          end do
       end do
       call vibration % put('variation_first', pair(1, :))
       call vibration % put('variation_second', pair(2, :))
       allocate(hessian(nn, size(pair, 2)))
       do i = 1, size(variation % terms)
          do m = 1, size(pair, 2)
             hessian(:, m) = variation % at_equilibrium(i, :, pair(1, m), pair(2, m))
          end do
          call vibration % put('equilibrium_' // trim(variation % terms(i)), hessian)
          do m = 1, size(pair, 2)
             hessian(:, m) = variation % at_rest(i, :, pair(1, m), pair(2, m))
          end do
          call vibration % put('rest_' // trim(variation % terms(i)), hessian)
       end do
       ! the jet at the nodes in each row of the places, at every instant
       deallocate(at)
       allocate(at(nn, num_instants))
       do a = 1, nh
          if (variation % orders(1, a) /= 0) cycle
          do i = 1, num_instants
             at(:, i) = solution % node_jet(variation % rows(a), node_of(:, i), 1)
          end do
          call vibration % put('node_jets_' // trim(labels(a)), at)
       end do
    end if
    call vibration % send()

  end subroutine free_vibration_record

  !===================================================================!
  ! THE NATURAL FREQUENCIES of the assembly in hover, from the march
  ! linearized at its last instant, where the scheme has settled: the
  ! entries of the last block's jacobian at the solution, the rows of
  ! its history's moments fixed.
  ! A row of the family, the rate u_(d+1) from the value u_(d) at the
  ! same point, is read as the rate of a mode,
  !
  !      u_(d+1) - (lambda + Omega G) u_(d) = 0 ,
  !
  ! G the rotation about the shaft, z, of a body that turns with the
  ! hub, on the ground's axes in which its centre and its Euler
  ! parameters are stated: z x on its centre and its centre's rates,
  ! the product on the left by the quaternion (0, 0, 0, 1/2) on its
  ! Euler parameters and their rates; none on a body that is still, nor
  ! on a flexible blade, whose fields are on its cap's axes. Each body's
  ! turning, and its sense, is read from its own rates at the instant,
  ! e' = Omega G e and u' = Omega z x x, x = -u'' / Omega^2 off the
  ! axis. Every other row, a law, a joint's condition or a fixed row,
  ! is kept as it is. The generalized eigenproblem (A + lambda B) x = 0 then holds the
  ! natural modes about the turning equilibrium, and its eigenpairs
  ! nearest shifts along the imaginary axis are found by Arnoldi's
  ! method (util_generalized_eigenproblem). A mode is named by the body
  ! or the flexible blade's field that holds the largest fraction of its
  ! kinetic energy, x^H M x over the group's values, M the entries of
  ! the group's laws on the second rates of its values, the mass the
  ! march itself states, so that metres, radians and Euler parameters
  ! are weighed in one unit; the multipliers and the rates aside.
  !===================================================================!

  subroutine natural_modes(name, rows, columns, weights, unknowns, solved)

    character(len=*) , intent(in) :: name
    integer          , intent(in) :: rows(:), columns(:)
    real(dp)         , intent(in) :: weights(:)
    character(len=32), intent(in) :: unknowns(:)
    type(discrete_field), intent(in) :: solved

    real(dp), parameter :: reference = 109.12_dp, highest = 16.0_dp
    character(len=4), parameter :: bases(7) = [character(len=4) :: 'u1', 'u2', 'u3', 'eta', 'eps1', 'eps2', 'eps3']
    integer , allocatable :: a_rows(:), a_columns(:), b_rows(:), b_columns(:), order(:)
    real(dp), allocatable :: a_weights(:), b_weights(:), fractions(:,:), all_fractions(:), residuals(:), found_residual(:)
    real(dp), allocatable :: diagonal(:)
    logical , allocatable :: family(:), history(:), counted(:)
    integer , allocatable :: others(:), group_of(:), numbered(:), position_of(:)
    complex(dp), allocatable :: values(:), vectors(:,:), found(:), found_vectors(:,:)
    character(len=32), allocatable :: bodies(:), groups(:), mode_names(:), dominant(:)
    real(dp), allocatable :: turning(:), sense(:)
    character(len=32) :: field, body
    real(dp) :: omega, e(4), rate(4), generated(4), v(3), acceleration(3), expected(3), x(3), total, scale, mismatch
    integer  :: n, before, moment, m, r, c, i, k, b, g, nf, shift_index
    complex(dp) :: shift

    n    = size(unknowns)
    ! the solved moment, the last of the block's moments, each holding
    ! the same unknowns: its count the least that repeats the names
    moment = n
    do k = 1, n / 2
       if (mod(n, k) /= 0) cycle
       if (all(unknowns(k + 1:n) == unknowns(1:n - k))) then
          moment = k
          exit
       end if
    end do
    before = n - moment
    omega = speed
    if (before == 0) error stop 'rotorcraft_dynamics: the natural frequencies read a block with its history'

    ! the rows of the history's moment fixed; of each row of the solved
    ! moment, whether it reads the history and its entries there
    allocate(history(n), source=.false.)
    allocate(others(n), source=0)
    allocate(diagonal(n), source=0.0_dp)
    do m = 1, size(rows)
       r = rows(m)
       c = columns(m)
       if (r <= before) then
          if (c /= r .or. abs(weights(m) - 1.0_dp) > 0.0_dp) error stop 'rotorcraft_dynamics: the natural &
               &frequencies read a block whose first moment is the history''s, its rows fixed'
          cycle
       end if
       if (c <= before) then
          history(r) = .true.
       else if (c == r) then
          diagonal(r) = diagonal(r) + weights(m)
       else if (c /= r - 1) then
          others(r) = others(r) + 1
       end if
    end do
    allocate(family(n), source=.false.)
    do r = before + 2, n
       family(r) = history(r) .and. others(r) == 0 .and. unknowns(r) == unknowns(r - 1) .and. diagonal(r) /= 0.0_dp
    end do

    ! the bodies, by their Euler parameters, and each one's turning
    allocate(bodies(0))
    do c = before + 1, n
       k = len_trim(unknowns(c))
       if (k > 4) then
          if (unknowns(c)(k - 3:k) == '_eta' .and. .not. any(bodies == unknowns(c)(1:k - 4))) &
               & bodies = [character(len=32) :: bodies, unknowns(c)(1:k - 4)]
       end if
    end do
    allocate(turning(size(bodies)), sense(size(bodies)), source=0.0_dp)
    mismatch = 0.0_dp
    do b = 1, size(bodies)
       body = bodies(b)
       e    = body_values(solved, body, ['eta ', 'eps1', 'eps2', 'eps3'], '')
       rate = body_values(solved, body, ['eta ', 'eps1', 'eps2', 'eps3'], '_velocity')
       generated = 0.5_dp * omega * [-e(4), -e(3), e(2), e(1)]
       scale = omega * norm2(e)
       if (norm2(rate) <= 1.0e-8_dp * scale) cycle
       turning(b) = 1.0_dp
       if (norm2(rate + generated) < norm2(rate - generated)) turning(b) = -1.0_dp
       mismatch = max(mismatch, norm2(rate - turning(b) * generated) / scale)
       if (norm2(rate - turning(b) * generated) > 0.5_dp * scale) error stop 'rotorcraft_dynamics: the natural &
            &frequencies read a body that turns other than with the hub about the shaft'
       v            = body_values(solved, body, ['u1', 'u2', 'u3'], '_velocity')
       acceleration = body_values(solved, body, ['u1', 'u2', 'u3'], '_acceleration')
       x            = [-acceleration(1), -acceleration(2), 0.0_dp] / omega**2
       expected     = omega * [-x(2), x(1), 0.0_dp]
       sense(b)     = turning(b)
       if (norm2(expected) > 1.0e-6_dp * max(norm2(v), tiny(1.0_dp))) then
          sense(b) = sign(1.0_dp, dot_product(v, expected))
          mismatch = max(mismatch, norm2(v - sense(b) * expected) / norm2(expected))
          if (norm2(v - sense(b) * expected) > 0.5_dp * norm2(expected)) error stop 'rotorcraft_dynamics: the &
               &natural frequencies read a body whose centre does not turn with the hub about the shaft'
       end if
    end do

    ! the generalized eigenproblem on the solved moment: every row but the family's as it
    ! is, the family's read as the rate of a mode, with the rotation
    allocate(a_rows(0), a_columns(0), a_weights(0), b_rows(0), b_columns(0), b_weights(0))
    do m = 1, size(rows)
       r = rows(m)
       c = columns(m)
       if (r <= before .or. c <= before .or. family(r)) cycle
       call append_entry(a_rows, a_columns, a_weights, r - before, c - before, weights(m))
    end do
    do r = before + 1, n
       if (.not. family(r)) cycle
       call append_entry(a_rows, a_columns, a_weights, r - before, r - before, 1.0_dp)
       call append_entry(b_rows, b_columns, b_weights, r - before, r - 1 - before, -1.0_dp)
       call rotation_entry(r, before, omega, unknowns, bodies, turning, sense, a_rows, a_columns, a_weights)
    end do

    ! the eigenpairs nearest shifts along the imaginary axis, each once:
    ! those of a coordinate no law holds at zero, a real pair of a
    ! divergence beside it, and the oscillations up to the highest
    ! frequency, the upper of each conjugate pair; an eigenvalue found
    ! again from a later shift, the same value with the same vector, is
    ! counted once, while equal values with independent vectors, the
    ! like modes of the four links, are each kept. The shifts are a
    ! revolution apart from half a revolution up, and halve below it to
    ! 1/32 of a revolution, where the slow modes of the control system,
    ! its links' pendulums in the centrifugal field, crowd the zero
    ! eigenvalues; spaced alike there, their Ritz values converge slowly
    allocate(found(0), found_residual(0), found_vectors(moment, 0))
    do shift_index = -4, 15
       if (shift_index < 0) then
          shift = cmplx(0.0_dp, 0.5_dp * 2.0_dp**shift_index * reference, dp)
       else
          shift = cmplx(0.0_dp, (0.5_dp + real(shift_index, dp)) * reference, dp)
       end if
       call generalized_eigenpairs(moment, [a_rows, b_rows], [a_columns, b_columns], &
            & [a_weights, spread(0.0_dp, 1, size(b_rows))], [spread(0.0_dp, 1, size(a_rows)), b_weights], &
            & shift, 12, min(moment, 48), values, vectors, residuals)
       do k = 1, size(values)
          if (aimag(values(k)) < -sqrt(epsilon(1.0_dp)) * reference) cycle
          if (aimag(values(k)) > highest * reference) cycle
          if (residuals(k) > sqrt(epsilon(1.0_dp))) then
             print '(a, 2es14.6, a, es10.2)', '   an eigenpair set aside, its residual above sqrt(eps): lambda = ', &
                  & values(k), ', residual ', residuals(k)
             cycle
          end if
          if (found_before(found, found_vectors, values(k), vectors(:, k), reference)) cycle
          found          = [found, values(k)]
          found_residual = [found_residual, residuals(k)]
          found_vectors  = reshape([found_vectors, vectors(:, k)], [moment, size(found)])
       end do
    end do
    order = sorted_by_frequency(aimag(found))

    ! the groups among which the kinetic energy divides: each body, each
    ! field of a flexible blade
    allocate(groups(0), group_of(moment), counted(moment), position_of(moment))
    group_of    = 0
    counted     = .false.
    position_of = 0
    do c = before + 1, n
       if (family(c)) cycle
       field = unknowns(c)
       body  = ''
       do b = 1, size(bodies)
          do i = 1, size(bases)
             if (field == trim(bodies(b)) // '_' // trim(bases(i))) body = bodies(b)
             ! a body's acceleration, a field of its own, and the value
             ! of its coordinate, whose mode it is the second rate of
             if (field == trim(bodies(b)) // '_' // trim(bases(i)) // '_acceleration') position_of(c - before) = &
                  & value_column(trim(bodies(b)) // '_' // trim(bases(i)), unknowns, before) - before
          end do
       end do
       if (body == '' .and. index(field, '_') > 0) then
          k = len_trim(field)
          if (field(k - 1:k) == '_u' .or. field(k - 1:k) == '_v' .or. field(k - 1:k) == '_w' .or. &
               & (k > 4 .and. field(max(1, k - 3):k) == '_phi')) body = field
       end if
       if (body == '') cycle
       g = findloc(groups, body, 1)
       if (g == 0) then
          groups = [character(len=32) :: groups, body]
          g      = size(groups)
       end if
       group_of(c - before) = g
       counted(c - before)  = .true.
    end do

    ! the fractions, the dominant group and the name of each mode
    nf = size(order)
    allocate(fractions(size(groups), nf), source=0.0_dp)
    allocate(mode_names(nf), dominant(nf), numbered(size(groups)))
    numbered = 0
    do k = 1, nf
       ! the kinetic energy of each group, x_r^H dR_r/du''_v x_v over
       ! the laws r and the values v of the group, the law's entry on the
       ! value's second rate the mass the march states; a body's law of
       ! motion is the row of its acceleration, a field of its own, and
       ! its mass the entries there on its accelerations, x_q^H M x_q over
       ! the values q of its coordinates
       do m = 1, size(rows)
          r = rows(m)
          c = columns(m)
          if (r <= before .or. c <= before) cycle
          if (position_of(r - before) > 0 .and. position_of(c - before) > 0) then
             if (group_of(position_of(r - before)) == group_of(position_of(c - before))) &
                  & fractions(group_of(position_of(r - before)), k) = fractions(group_of(position_of(r - before)), k) &
                  & + real(conjg(found_vectors(position_of(r - before), order(k))) * weights(m) &
                  & * found_vectors(position_of(c - before), order(k)), dp)
             cycle
          end if
          if (c <= before + 2 .or. family(r)) cycle
          if (.not. (family(c) .and. family(c - 1))) cycle
          if (family(c - 2) .or. .not. counted(r - before) .or. .not. counted(c - 2 - before)) cycle
          if (group_of(r - before) /= group_of(c - 2 - before)) cycle
          fractions(group_of(r - before), k) = fractions(group_of(r - before), k) + &
               & real(conjg(found_vectors(r - before, order(k))) * weights(m) * found_vectors(c - 2 - before, order(k)), dp)
       end do
       fractions(:, k) = abs(fractions(:, k))
       total = sum(fractions(:, k))
       if (total > 0.0_dp) fractions(:, k) = fractions(:, k) / total
       g = maxloc(fractions(:, k), 1)
       numbered(g)  = numbered(g) + 1
       dominant(k)  = groups(g)
       mode_names(k) = trim(mode_kind(groups(g))) // ' ' // trim(whole_text(numbered(g)))
    end do

    ! the record and the log
    call scenario_record('modes', name)
    call link % put('speed', speed)
    call link % put('ratio', speed / reference)
    call link % put('omega', [(aimag(found(order(k))), k = 1, nf)])
    call link % put('f', [(aimag(found(order(k))) / reference, k = 1, nf)])
    call link % put('damping', [(-real(found(order(k)), dp) / abs(found(order(k))), k = 1, nf)])
    call link % put('residual', [(found_residual(order(k)), k = 1, nf)])
    call link % put('name', mode_names)
    call link % put('dominant', dominant)
    call link % put('groups', groups)
    all_fractions = reshape(fractions, [size(fractions)])
    call link % put('kinetic_energy_fractions', all_fractions)
    call link % put('order', moment)
    call link % put('rate_mismatch', mismatch)
    call link % send()
    print '(a, i0, a, f10.4, a)', 'the natural frequencies of the assembly, ', nf, ' modes at ', speed, ' rad/s'
    print '(a, es10.2)', '   the largest relative mismatch of a turning body''s rates to the rotation at the instant ', mismatch
    print '(a)', '   mode                              omega, rad/s    per 109.12   decay ratio    residual'
    do k = 1, nf
       print '(3x, a32, f14.4, f12.5, 2es13.3)', mode_names(k), aimag(found(order(k))), &
            & aimag(found(order(k))) / reference, -real(found(order(k)), dp) / abs(found(order(k))), &
            & found_residual(order(k))
    end do

  end subroutine natural_modes


  ! whether an eigenpair is among those found: a value within the
  ! rounding of the shift-and-invert, relative to the larger of its
  ! modulus and the reference speed, with a vector parallel to the found
  ! one's, cos > 1 - sqrt(eps)
  logical function found_before(found, found_vectors, value, vector, reference)
    complex(dp), intent(in) :: found(:), found_vectors(:,:), value, vector(:)
    real(dp)   , intent(in) :: reference
    integer :: i
    found_before = .false.
    do i = 1, size(found)
       if (abs(found(i) - value) > sqrt(epsilon(1.0_dp)) * max(abs(value), reference)) cycle
       if (abs(dot_product(found_vectors(:, i), vector)) < 1.0_dp - sqrt(epsilon(1.0_dp))) cycle
       found_before = .true.
       return
    end do
  end function found_before

  ! appends an entry to a list of entries
  subroutine append_entry(list_rows, list_columns, list_weights, row, column, value)
    integer , allocatable, intent(inout) :: list_rows(:), list_columns(:)
    real(dp), allocatable, intent(inout) :: list_weights(:)
    integer , intent(in) :: row, column
    real(dp), intent(in) :: value
    list_rows    = [list_rows, row]
    list_columns = [list_columns, column]
    list_weights = [list_weights, value]
  end subroutine append_entry

  ! the rotation's entries in the row of a mode's rate, where its field
  ! is of a body that turns: -Omega G u_(d), the natural modes'
  subroutine rotation_entry(row, half, omega, unknowns, bodies, turning, sense, a_rows, a_columns, a_weights)
    integer , intent(in) :: row, half
    real(dp), intent(in) :: omega, turning(:), sense(:)
    character(len=32), intent(in) :: unknowns(:), bodies(:)
    integer , allocatable, intent(inout) :: a_rows(:), a_columns(:)
    real(dp), allocatable, intent(inout) :: a_weights(:)
    character(len=4), parameter :: bases(7) = [character(len=4) :: 'u1', 'u2', 'u3', 'eta', 'eps1', 'eps2', 'eps3']
    character(len=13), parameter :: suffixes(3) = [character(len=13) :: '', '_velocity', '_acceleration']
    integer :: bb, ii, jj, partner
    real(dp) :: coefficient
    character(len=32) :: candidate
    do bb = 1, size(bodies)
       if (turning(bb) == 0.0_dp) cycle
       do jj = 1, size(suffixes)
          do ii = 1, size(bases)
             candidate = trim(bodies(bb)) // '_' // trim(bases(ii)) // trim(suffixes(jj))
             if (unknowns(row) /= candidate) cycle
             select case (trim(bases(ii)))
             case ('u1')
                partner = 2
                coefficient = sense(bb) * omega
             case ('u2')
                partner = 1
                coefficient = -sense(bb) * omega
             case ('eta')
                partner = 7
                coefficient = 0.5_dp * turning(bb) * omega
             case ('eps1')
                partner = 6
                coefficient = 0.5_dp * turning(bb) * omega
             case ('eps2')
                partner = 5
                coefficient = -0.5_dp * turning(bb) * omega
             case ('eps3')
                partner = 4
                coefficient = -0.5_dp * turning(bb) * omega
             case default
                return
             end select
             call append_entry(a_rows, a_columns, a_weights, row - half, &
                  & value_column(trim(bodies(bb)) // '_' // trim(bases(partner)) // trim(suffixes(jj)), unknowns, half) - half, &
                  & coefficient)
             return
          end do
       end do
    end do
  end subroutine rotation_entry

  ! the column of a field's value at the solved moment, the first of
  ! its components there
  integer function value_column(field_name, unknowns, half)
    character(len=*), intent(in) :: field_name
    character(len=32), intent(in) :: unknowns(:)
    integer, intent(in) :: half
    character(len=32) :: stored
    stored = field_name
    do value_column = half + 1, size(unknowns)
       if (unknowns(value_column) == stored) return
    end do
    error stop 'rotorcraft_dynamics: the natural frequencies read a rate whose value the block does not hold'
  end function value_column

  ! a body's fields at the last instant of a solution
  function body_values(solved, body_name, names, suffix) result(at)
    type(discrete_field), intent(in) :: solved
    character(len=*), intent(in) :: body_name, names(:), suffix
    real(dp) :: at(size(names))
    type(discrete_field) :: picked
    character(len=32) :: field_names(size(names))
    integer :: ii
    do ii = 1, size(names)
       field_names(ii) = trim(body_name) // '_' // trim(names(ii)) // trim(suffix)
    end do
    picked = solved % fields(field_names)
    at     = picked % value(size(picked % value, 1), :)
  end function body_values

  ! the kind of mode a group names: a flexible blade's field by its
  ! motion, a body by its name
  function mode_kind(group) result(kind_name)
    character(len=*), intent(in) :: group
    character(len=32) :: kind_name
    integer :: kk
    kk = len_trim(group)
    kind_name = group
    if (group(kk - 1:kk) == '_w') kind_name = 'flap'
    if (group(kk - 1:kk) == '_v') kind_name = 'lag'
    if (group(kk - 1:kk) == '_u') kind_name = 'axial'
    if (kk > 4) then
       if (group(kk - 3:kk) == '_phi') kind_name = 'torsion'
    end if
  end function mode_kind

  ! a whole number as text
  function whole_text(number) result(text)
    integer, intent(in) :: number
    character(len=12) :: text
    write(text, '(i0)') number
  end function whole_text

  ! the indices that order the frequencies from the least
  function sorted_by_frequency(w) result(idx)
    real(dp), intent(in) :: w(:)
    integer, allocatable :: idx(:)
    integer :: p, q, t
    idx = [(p, p = 1, size(w))]
    do p = 2, size(w)
       t = idx(p)
       q = p - 1
       do while (q >= 1)
          if (w(idx(q)) <= w(t)) exit
          idx(q + 1) = idx(q)
          q = q - 1
       end do
       idx(q + 1) = t
    end do
  end function sorted_by_frequency


  ! begins a record of a scenario's report: its kind, the scenario's
  ! name and, where designs are compared, the design
  subroutine scenario_record(kind, name, design)
    character(len=*), intent(in)           :: kind, name
    character(len=*), intent(in), optional :: design
    call link % begin(kind)
    call link % put('scenario', trim(name))
    if (present(design)) call link % put('design', design)
  end subroutine scenario_record

  ! the table of the rotor's bodies, each lower pitch link, free to turn
  ! about the line of its two spherical joints, settled there in the
  ! turning hub (body_table, settle), so that it turns with the hub at
  ! rest relative to it: its centre lies off that line by 3.4e-7 m, the
  ! asymmetry of its mesh, and would otherwise swing about it as a
  ! pendulum in the centrifugal field, its frequency
  ! speed sqrt(m R d / J) about 0.029 a revolution; angles the turns
  function settled_table(angles) result(table)
    real(dp), intent(out), optional :: angles(4)
    type(body_table) :: table
    real(dp) :: angle
    integer  :: k
    table = body_table('rotor_bodies.txt')
    do k = 1, 4
       call table % settle(table % row('lower_link_' // trim(azimuth(k - 1, 30))), turned(link_foot, k - 1), &
            & turned(link_head, k - 1), speed, [0.0_dp, 0.0_dp, -gravity], angle)
       if (present(angles)) angles(k) = angle
    end do
  end function settled_table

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

  ! the axes of the blade of the azimuth of k quarter turns, its span,
  ! its chord toward the leading edge and its normal, as columns: those
  ! of the hub turned to its azimuth, the span risen out of the hub's
  ! plane by the precone about the chord
  ! the smoothstep of degree 7 over rise_time and one after it, 35
  ! tau^4 - 84 tau^5 + 70 tau^6 - 20 tau^7 with tau = t / rise_time, whose
  ! rate and acceleration vanish at both ends: the profile, its rate and
  ! its acceleration as fields of the time t, the last two stated so that
  ! no reader differentiates the step at the end
  function rise_of(time, rise_time) result(levels)
    type(continuous_field), intent(in) :: time
    real(dp)              , intent(in) :: rise_time
    type(continuous_field) :: levels(3)
    type(continuous_field) :: fraction, squared, remaining, before_rest
    fraction    = (1.0_dp / rise_time) * time
    squared     = fraction * fraction
    remaining   = 1.0_dp - fraction
    before_rest = 1.0_dp - heaviside(time - rise_time)
    levels(1)   = squared * squared * (35.0_dp - 84.0_dp * fraction + 70.0_dp * squared &
         &      - 20.0_dp * squared * fraction) * before_rest + (1.0_dp - before_rest)
    levels(2)   = (140.0_dp / rise_time) * squared * fraction * remaining * remaining * remaining * before_rest
    levels(3)   = (420.0_dp / rise_time**2) * squared * remaining * remaining * (1.0_dp - 2.0_dp * fraction) &
         &      * before_rest
  end function rise_of

  function blade_axes(k) result(axes)
    integer, intent(in) :: k
    real(dp) :: axes(3,3)
    if (precone == 0.0_dp) then
       axes = reshape([turned(ex, k), turned(ey, k), ez], [3, 3])
    else
       axes = reshape([cos(precone) * turned(ex, k) + sin(precone) * ez, turned(ey, k), &
            &          -sin(precone) * turned(ex, k) + cos(precone) * ez], [3, 3])
    end if
  end function blade_axes

  ! A RIGID BLADE of the azimuth of k quarter turns: its centre of mass,
  ! its mass and its moments of inertia about that centre along its
  ! axes (blade_axes). Where a beam of stations is flexible, the
  ! stations' mass and moments integrated from the root to the tip by
  ! Simpson's rule on each piece between them, exact for these
  ! polynomials, the arm inside the bearing without moments about the
  ! span as in the beam; the offset of the centre of mass across the
  ! chord left out. Otherwise the plate of the chord and the thickness
  subroutine rigid_blade(k, centre, mass, inertia)
    integer , intent(in)  :: k
    real(dp), intent(out) :: centre(3), mass, inertia(3,3)
    real(dp) :: axes(3,3), principal(3), span, along, first, second, weight, radius, linear, pitching
    real(dp), allocatable :: cuts(:), r(:)
    integer :: i, j
    axes = blade_axes(k)
    span = tip - root
    if (sectioned) then
       r    = setup % column('stations', 'radius')
       cuts = ascending([root, pack(r, r > root .and. r < tip), tip])
       if (bearing > root .and. bearing < tip) cuts = ascending([cuts, bearing])
       mass = 0.0_dp
       first = 0.0_dp
       second = 0.0_dp
       principal = 0.0_dp
       do i = 1, size(cuts) - 1
          ! each piece lies on one side of the bearing, one of the cuts
          pitching = merge(1.0_dp, 0.0_dp, cuts(i) >= bearing)
          do j = 0, 2
             weight   = merge(4.0_dp, 1.0_dp, j == 1) * (cuts(i + 1) - cuts(i)) / 6.0_dp
             radius   = cuts(i) + real(j, dp) * (cuts(i + 1) - cuts(i)) / 2.0_dp
             linear   = station_value('mass', radius)
             mass     = mass + weight * linear
             first    = first + weight * linear * (radius - root)
             second   = second + weight * linear * (radius - root)**2
             principal(2) = principal(2) + weight * pitching * station_value('flapwise', radius)
             principal(3) = principal(3) + weight * pitching * station_value('edgewise', radius)
          end do
       end do
       along = first / mass
       principal = [principal(2) + principal(3), second - mass * along**2 + principal(2), &
            &       second - mass * along**2 + principal(3)]
    else
       mass  = density * thickness(1) * span * chord
       along = span / 2.0_dp
       principal = [mass * (chord**2 + thickness(1)**2), mass * (span**2 + thickness(1)**2), &
            &       mass * (span**2 + chord**2)] / 12.0_dp
    end if
    centre  = turned([root, 0.0_dp, height], k) + along * axes(:, 1)
    inertia = 0.0_dp
    do i = 1, 3
       inertia = inertia + principal(i) * spread(axes(:, i), 2, 3) * spread(axes(:, i), 1, 3)
    end do
  end subroutine rigid_blade

  ! a column of the stations at the radius r, linear between the
  ! stations and constant beyond the first and the last
  real(dp) function station_value(name, r)
    character(len=*), intent(in) :: name
    real(dp)        , intent(in) :: r
    real(dp), allocatable :: radii(:), values(:)
    integer :: j
    radii  = setup % column('stations', 'radius')
    values = setup % column('stations', name)
    if (r <= radii(1)) then
       station_value = values(1)
    else if (r >= radii(size(radii))) then
       station_value = values(size(values))
    else
       j = count(radii <= r)
       station_value = values(j) + (values(j + 1) - values(j)) * (r - radii(j)) / (radii(j + 1) - radii(j))
    end if
  end function station_value

  ! the positions of the instants, in s: each interval's revolutions
  ! cut into its own equal steps, the last at the end of the march
  function instant_positions() result(position)
    real(dp), allocatable :: position(:)
    real(dp) :: revolution, begun
    integer :: i, m, n
    revolution = 2.0_dp * pi / speed
    allocate(position(num_instants))
    position(1) = 0.0_dp
    n     = 1
    begun = 0.0_dp
    do i = 1, num_intervals
       do m = 1, interval_steps(i)
          position(n + m) = (begun + real(m, dp) / real(steps(i), dp)) * revolution
       end do
       n     = n + interval_steps(i)
       begun = begun + real(interval_steps(i), dp) / real(steps(i), dp)
    end do
    position(num_instants) = revolutions * 2.0_dp * pi / speed
  end function instant_positions

  ! the family of a scheme of an order
  function scheme_family(scheme, order) result(f)
    character(len=*), intent(in) :: scheme
    integer         , intent(in) :: order
    type(family) :: f
    select case (trim(scheme))
    case ('bdf')
       f = bdf(order)
    case ('adams')
       f = adams(order)
    case default
       f = dirk(order)
    end select
  end function scheme_family

  ! the family of the step to instant i, of interval of its scheme and
  ! order: near t = 0, where the i - 1 instants before it are fewer
  ! than the scheme reads, at the order those instants admit
  ! (lower_orders) or a DIRK of its order (dirk)
  function step_family(i, of) result(f)
    integer, intent(in) :: i, of
    type(family) :: f
    integer :: p
    f = scheme_family(schemes(of), orders(of))
    if (f % history_depth(1) <= i - 1) return
    if (trim(start) == 'dirk') then
       f = dirk(min(4, max(2, orders(of))))
       return
    end if
    p = orders(of)
    do while (p > 1)
       p = p - 1
       f = scheme_family(schemes(of), p)
       if (f % history_depth(1) <= i - 1) return
    end do
  end function step_family

  ! the chain of the march: the first instant alone, by dirk(2), which
  ! takes no step and bears the initial data; then each step a block of
  ! the family of its interval, or each revolution a block, after the
  ! steps near t = 0 that start the march, each a block of its own
  function marched_chain() result(march)
    type(chain) :: march
    type(family), allocatable :: families(:)
    type(family) :: f
    integer, allocatable :: first(:), of(:)
    integer :: i, k, m, n, r, b
    ! of(i), the interval of the step to instant i
    allocate(of(num_instants))
    of(1) = 1
    n = 1
    do k = 1, num_intervals
       of(n + 1:n + interval_steps(k)) = k
       n = n + interval_steps(k)
    end do
    families = [dirk(2)]
    first    = [1]
    if (trim(blocks) == 'steps') then
       do i = 2, num_instants
          families = [families, step_family(i, of(i))]
          first    = [first, i]
       end do
    else
       ! the steps near t = 0 whose scheme reads more instants than
       ! precede them, each a block; then each revolution a block from
       ! its first instant not yet solved
       i = 2
       do while (i <= num_instants)
          f = scheme_family(schemes(of(i)), orders(of(i)))
          if (f % history_depth(1) <= i - 1) exit
          families = [families, step_family(i, of(i))]
          first    = [first, i]
          i = i + 1
       end do
       if (any(interval_steps(1:num_intervals) /= nint(turns(1:num_intervals)) * steps(1:num_intervals))) &
            & error stop 'rotorcraft_dynamics: with blocks = revolutions each interval of the march is whole &
            &revolutions'
       n = 1
       do k = 1, num_intervals
          do r = 1, nint(turns(k))
             b = n + (r - 1) * steps(k)
             m = b + steps(k)
             if (m >= i) then
                families = [families, scheme_family(schemes(k), orders(k))]
                first    = [first, max(i, b + 1)]
             end if
          end do
          n = n + interval_steps(k)
       end do
    end if
    march = chain(families, from=first)
  end function marched_chain

  ! a manifold over the time of the revolutions, with the region given,
  ! and with the strips the design coordinates, each at its setup
  ! thickness, thickness(i) for strip i of each set
  function over_time(space) result(omega)
    type(region), intent(in), optional :: space
    type(continuous_manifold) :: omega
    integer :: i
    if (size(designs) > 0) then
       omega = continuous_manifold(time=interval(0.0_dp, revolutions * 2.0_dp * pi / speed), space=space, &
            &                      design=[(parameter(designs(i), design_start(i)), i = 1, size(designs))])
    else
       omega = continuous_manifold(time=interval(0.0_dp, revolutions * 2.0_dp * pi / speed), space=space)
    end if
  end function over_time

  ! the time of the march, its revolutions at the hub's speed
  real(dp) function march_time()
    march_time = revolutions * 2.0_dp * pi / speed
  end function march_time

  ! THE SECTION OF THE STATIONS along the span x of a beam on omega,
  ! each constant linear between the stations; the trapeze constant
  ! EI_f + EI_l, the polar moment the sum of the flapwise and the
  ! edgewise, and the pretwist in radians, to which turn adds the
  ! blade's pitch outboard of the bearing. The pretwist alone twists
  ! the fibres, so that the section's pretwist, whose rate the trapeze
  ! constant couples to the beam's twist, is the stations' column: the
  ! pitch turns the whole blade and twists no fibre. The arm inside the pitch bearing belongs to the hub and
  ! does not pitch: it bears no moment of inertia about the span and
  ! its mass lies on the elastic axis. The pitch rises linearly over
  ! the element of the control's spring, which ends at the bearing, so
  ! that the section's angle is continuous along the span, as the
  ! bending's laws read it.
  function stated_section(omega, x, turn) result(section)
    type(continuous_manifold), intent(inout)        :: omega
    type(continuous_field)   , intent(in)           :: x
    type(continuous_field)   , intent(in), optional :: turn
    type(beam_section) :: section
    type(continuous_field) :: pitching, risen
    real(dp) :: inner
    section % axial    = along_stations(omega, x, 'axial')
    section % flap     = along_stations(omega, x, 'flap')
    section % lag      = along_stations(omega, x, 'lag')
    section % torsion  = along_stations(omega, x, 'torsion')
    section % trapeze  = section % flap + section % lag
    section % mass     = along_stations(omega, x, 'mass')
    section % flapwise = along_stations(omega, x, 'flapwise')
    section % edgewise = along_stations(omega, x, 'edgewise')
    section % offset   = along_stations(omega, x, 'offset')
    section % pretwist = (pi / 180.0_dp) * along_stations(omega, x, 'pretwist')
    section % angle    = section % pretwist
    if (bearing > root) then
       pitching = heaviside(x - (bearing - root))
       section % flapwise = section % flapwise * pitching
       section % edgewise = section % edgewise * pitching
       section % offset   = section % offset * pitching
       if (present(turn)) then
          inner = bearing - spring_width() - root
          risen = (1.0_dp / spring_width()) * ((x - inner) * heaviside(x - inner) &
               & - (x - (bearing - root)) * heaviside(x - (bearing - root)))
          section % angle = section % angle + turn * risen
       end if
    else if (present(turn)) then
       section % angle = section % angle + turn
    end if
    section % polar = section % flapwise + section % edgewise
  end function stated_section

  ! the pitch the setting gives the k-th blade, in radians: the
  ! collective at three quarters of the radius, and the cyclic pitch at
  ! the blade's azimuth, risen from hover's over onset revolutions T by
  ! 1 - exp(-(2.2 t / T)^4), 1 within 1e-10 at T. The beam's laws
  ! differentiate the pitch in time twice, which the smoothstep's switch
  ! to its rest (rise_of) does not admit; this rise has smooth rates,
  ! and its rate and acceleration vanish at the start as the
  ! smoothstep's do
  function setting_pitch(omega, k) result(theta)
    type(continuous_manifold), intent(inout) :: omega
    integer                  , intent(in)    :: k
    type(continuous_field) :: theta, cyclic_pitch, scaled
    if (trimming) then
       theta        = (pi / 180.0_dp) * omega % coordinate('pitch')
       cyclic_pitch = (pi / 180.0_dp) * (omega % coordinate('cyc_cos') * cos(blade_azimuth(omega, k)) &
            &         + omega % coordinate('cyc_sin') * sin(blade_azimuth(omega, k)))
    else
       theta = continuous_field(omega, [(pi / 180.0_dp) * pitch])
       if (all(cyclic == 0.0_dp)) return
       cyclic_pitch = cyclic(1) * cos(blade_azimuth(omega, k)) + cyclic(2) * sin(blade_azimuth(omega, k))
    end if
    if (onset > 0.0_dp) then
       scaled       = (2.2_dp * speed / (onset * 2.0_dp * pi)) * omega % coordinate('t')
       scaled       = scaled * scaled
       cyclic_pitch = (1.0_dp - exp((-1.0_dp) * (scaled * scaled))) * cyclic_pitch
    end if
    theta = theta + cyclic_pitch
  end function setting_pitch

  ! the k-th blade's azimuth, Omega t from its azimuth at the start, the
  ! first blade aft at 0 and each after it a quarter turn on
  function blade_azimuth(omega, k) result(psi)
    type(continuous_manifold), intent(inout) :: omega
    integer                  , intent(in)    :: k
    type(continuous_field) :: psi
    psi = speed * omega % coordinate('t') + real(k - 1, dp) * (pi / 2.0_dp)
  end function blade_azimuth

  ! the inflow of wake_inflow at the span x of the k-th blade: the mean
  ! and each harmonic's coefficients of the blade's azimuth, each linear
  ! in the radius between the table's rows and constant beyond them
  function wake_inflow_at(omega, x, k) result(inflow)
    type(continuous_manifold), intent(inout) :: omega
    type(continuous_field)   , intent(in)    :: x
    integer                  , intent(in)    :: k
    type(continuous_field) :: inflow, psi
    real(dp), allocatable :: r(:), c(:), s(:)
    integer :: n
    r      = setup % column('wake_inflow', 'radius')
    inflow = along_rows(omega, x, r, setup % column('wake_inflow', 'mean'))
    psi    = blade_azimuth(omega, k)
    do n = 1, wake_harmonics
       c = setup % column('wake_inflow', wake_columns(2 * n + 1))
       s = setup % column('wake_inflow', wake_columns(2 * n + 2))
       if (any(c /= 0.0_dp)) inflow = inflow + along_rows(omega, x, r, c) * cos(real(n, dp) * psi)
       if (any(s /= 0.0_dp)) inflow = inflow + along_rows(omega, x, r, s) * sin(real(n, dp) * psi)
    end do
  end function wake_inflow_at

  ! a column of the stations as a field of the span x from the root,
  ! linear between the stations and constant beyond the first and the
  ! last (along_rows)
  function along_stations(omega, x, name) result(f)
    type(continuous_manifold), intent(inout) :: omega
    type(continuous_field)   , intent(in)    :: x
    character(len=*)         , intent(in)    :: name
    type(continuous_field) :: f
    f = along_rows(omega, x, setup % column('stations', 'radius'), setup % column('stations', name))
  end function along_stations

  ! the values v at the ascending radii r as a field of the span x from
  ! the root, linear between the radii and constant beyond the first and
  ! the last: at the radius root + x, the first value and, at each
  ! radius r_j, the change of the slope there times the ramp
  ! max(0, r - r_j), a straight line at a radius within the root. The
  ! ramp is the library's positive part, whose derivative along the
  ! span is the step H(r - r_j), so that every field of the stations
  ! differentiates along the span
  function along_rows(omega, x, r, v) result(f)
    type(continuous_manifold), intent(inout) :: omega
    type(continuous_field)   , intent(in)    :: x
    real(dp)                 , intent(in)    :: r(:), v(:)
    type(continuous_field) :: f
    real(dp), allocatable :: slope(:)
    real(dp) :: corner
    integer :: j, n
    n = size(r)
    allocate(slope(0:n), source=0.0_dp)
    slope(1:n - 1) = (v(2:n) - v(1:n - 1)) / (r(2:n) - r(1:n - 1))
    f = continuous_field(omega, [v(1)])
    do j = 1, n
       if (slope(j) == slope(j - 1)) cycle
       corner = r(j) - root
       if (corner >= tip - root) cycle
       if (corner <= 0.0_dp) then
          f = f + (slope(j) - slope(j - 1)) * (x - corner)
       else
          f = f + (slope(j) - slope(j - 1)) * max(0.0_dp, x - corner)
       end if
    end do
  end function along_rows

  ! the section's moment coefficient about the quarter chord at the
  ! angle of attack alpha, in radians, and the Mach number m, from
  ! moment_table: linear in each between its rows and its columns and
  ! constant beyond them. Along the angle, column j is its first value
  ! and, at each row alpha_i, the change of its slope there times the
  ! ramp max(0, alpha - alpha_i), the slopes zero below the first row
  ! and above the last,
  !
  !      g_j(alpha) = v_1j + sum_i (s_ij - s_(i-1)j) max(0, alpha - alpha_i);
  !
  ! along the Mach number, the fill of the interval from m_j to m_(j+1),
  ! (max(0, m - m_j) - max(0, m - m_(j+1))) / (m_(j+1) - m_j), rises from
  ! 0 to 1 across it, so that
  !
  !      C_m = g_1(alpha) + sum_j (g_(j+1)(alpha) - g_j(alpha)) fill_j(m),
  !
  ! each ramp formed once and read by every column (operation_field,
  ! max: the positive part, whose derivative is the step)
  function moment_coefficient(omega, alpha, m) result(c_m)
    type(continuous_manifold), intent(inout) :: omega
    type(continuous_field)   , intent(in)    :: alpha, m
    type(continuous_field) :: c_m
    type(continuous_field), allocatable :: angle_ramps(:), mach_ramps(:)
    type(continuous_field) :: difference
    real(dp), allocatable :: knots(:), slopes(:,:), changes(:,:)
    integer :: i, j, na, nm
    na    = size(moment_angles)
    nm    = size(moment_machs)
    knots = (pi / 180.0_dp) * moment_angles
    allocate(slopes(0:na, nm), source=0.0_dp)
    do j = 1, nm
       slopes(1:na - 1, j) = (moment_values(2:na, j) - moment_values(1:na - 1, j)) / (knots(2:na) - knots(1:na - 1))
    end do
    changes = slopes(1:na, :) - slopes(0:na - 1, :)
    allocate(angle_ramps(na), mach_ramps(nm))
    do i = 1, na
       angle_ramps(i) = max(0.0_dp, alpha - knots(i))
    end do
    do j = 1, nm
       mach_ramps(j) = max(0.0_dp, m - moment_machs(j))
    end do
    ! the first column, then each column's difference from the one
    ! before it, by the fill of their interval
    c_m = continuous_field(omega, [moment_values(1, 1)])
    do i = 1, na
       if (changes(i, 1) /= 0.0_dp) c_m = c_m + changes(i, 1) * angle_ramps(i)
    end do
    do j = 1, nm - 1
       difference = continuous_field(omega, [moment_values(1, j + 1) - moment_values(1, j)])
       do i = 1, na
          if (changes(i, j + 1) /= changes(i, j)) difference = difference + (changes(i, j + 1) - changes(i, j)) &
               &                                                          * angle_ramps(i)
       end do
       c_m = c_m + difference * ((1.0_dp / (moment_machs(j + 1) - moment_machs(j))) &
            &                  * (mach_ramps(j) - mach_ramps(j + 1)))
    end do
  end function moment_coefficient

  ! the points of a beam of stations along its span from its root: the
  ! stations within it, the bearing and, with the control's spring,
  ! the start of the element that bears it, and between these points
  ! evenly at most (tip - root) / (span_points - 1) apart
  function station_points() result(at)
    real(dp), allocatable :: at(:), marks(:), r(:)
    real(dp) :: spacing, gap
    integer :: j, m, cuts
    spacing = (tip - root) / real(span_points - 1, dp)
    r       = setup % column('stations', 'radius') - root
    marks   = [0.0_dp, pack(r, r > 0.0_dp .and. r < tip - root), tip - root]
    if (bearing > root .and. bearing < tip) then
       marks = [marks, bearing - root]
       if (control_stiffness > 0.0_dp) marks = [marks, bearing - root - spring_width()]
    end if
    marks = ascending(marks)
    at = [marks(1)]
    do j = 2, size(marks)
       gap  = marks(j) - marks(j - 1)
       cuts = max(1, ceiling(gap / spacing - 1.0e-9_dp))
       at   = [at, (marks(j - 1) + gap * real(m, dp) / real(cuts, dp), m = 1, cuts - 1), marks(j)]
    end do
  end function station_points

  ! the width of the element that bears the control's spring, ending
  ! at the bearing: a quarter of the points' greatest spacing, within
  ! half the arm
  real(dp) function spring_width()
    spring_width = min((tip - root) / real(4 * (span_points - 1), dp), (bearing - root) / 2.0_dp)
  end function spring_width

  ! the distinct values of a list, ascending
  function ascending(values) result(sorted)
    real(dp), intent(in)  :: values(:)
    real(dp), allocatable :: sorted(:), left(:)
    real(dp) :: least
    left = values
    allocate(sorted(0))
    do while (size(left) > 0)
       least  = minval(left)
       sorted = [sorted, least]
       left   = pack(left, left > least)
    end do
  end function ascending

  ! the kind of the elastic body of a flexible blade's model
  integer function kind_of(model)
    character(len=*), intent(in) :: model
    select case (trim(model))
    case ('beam');  kind_of = BODY_BEAM
    case ('plate'); kind_of = BODY_PLATE
    case default;   kind_of = BODY_SOLID
    end select
  end function kind_of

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
  function azimuth(k, offset) result(name)
    integer, intent(in) :: k
    integer, intent(in), optional :: offset
    character(len=8) :: name
    integer :: angle
    angle = 90 * k
    if (present(offset)) angle = angle + offset
    write(name, '(i0)') angle
  end function azimuth

  ! a name and a number: the design coordinate of strip k
  function numbered(prefix, k) result(name)
    character(len=*), intent(in) :: prefix
    integer         , intent(in) :: k
    character(len=8) :: name
    write(name, '(a, i0)') prefix, k
  end function numbered

  ! Name strip k by its blade's azimuth: <prefix><deg>_<k>, with b the
  ! blade index at b - 1 quarter turns (for example strip('h', 2, 1) is
  ! h90_1, its thickness, and strip('c', 2, 1) c90_1, its chord).
  ! A plate's thickness on a grid of span_strips along its span and
  ! chord_strips across its chord, h = sum over j, i of h_ji X_j(x)
  ! Y_i(y), with X_j and Y_i the indicators of the strips, each a
  ! difference of two logistic steps at its edges, of width a
  ! twentieth of the strip: the plate's rotary inertia reads the
  ! derivatives of h, which of a unit step would be a measure. The
  ! coordinates of the grid follow designs from o + 1, across the chord
  ! first.
  function thickness_on_grid(omega, along, across, o) result(h)
    type(continuous_manifold), intent(in) :: omega
    type(continuous_field)   , intent(in) :: along, across
    integer                  , intent(in) :: o
    type(continuous_field) :: h, one, row, column
    real(dp)               :: along_width, across_width
    integer                :: j, i

    one          = continuous_field(omega, [1.0_dp])
    h            = continuous_field(omega, [0.0_dp])
    along_width  = (tip - root) / real(span_strips, dp)
    across_width = chord / real(chord_strips, dp)

    do j = 1, span_strips
       row = one
       if (j > 1) row = rising(along - real(j - 1, dp) * along_width, along_width, one)
       if (j < span_strips) row = row - rising(along - real(j, dp) * along_width, along_width, one)

       do i = 1, chord_strips
          column = one
          if (i > 1) column = rising(across + chord / 2.0_dp - real(i - 1, dp) * across_width, across_width, one)
          if (i < chord_strips) column = column - rising(across + chord / 2.0_dp - real(i, dp) * across_width, &
               & across_width, one)

          h = h + omega % coordinate(designs(o + (j - 1) * chord_strips + i)) * row * column
       end do
    end do
  end function thickness_on_grid

  ! the logistic step at zero of the signed distance s, rising over a
  ! twentieth of the strip's width
  function rising(s, width, one) result(step)
    type(continuous_field), intent(in) :: s, one
    real(dp)              , intent(in) :: width
    type(continuous_field) :: step

    step = one / (one + exp(s * (-20.0_dp / width)))
  end function rising

  function strip(prefix, b, k) result(name)
    character(len=*), intent(in) :: prefix
    integer         , intent(in) :: b, k
    character(len=8) :: name
    write(name, '(a, a, a, i0)') prefix, trim(azimuth(b - 1)), '_', k
  end function strip

  ! the setup's value of design coordinate i, the thickness of its
  ! strip or the chord, and its bounds and the largest difference of
  ! its neighbours
  real(dp) function design_start(i)
    integer, intent(in) :: i
    if (trimming) then
       select case (i)
       case (1)
          design_start = pitch
       case (2)
          design_start = (180.0_dp / pi) * cyclic(1)
       case default
          design_start = (180.0_dp / pi) * cyclic(2)
       end select
       return
    end if
    if (i <= thickness_designs) then
       design_start = thickness(1 + mod(i - 1, strips))
    else
       design_start = strip_chords(1 + mod(i - thickness_designs - 1, strips))
    end if
  end function design_start

  real(dp) function design_bound(i, k)
    integer, intent(in) :: i, k
    if (i <= thickness_designs) then
       design_bound = bounds(k)
    else
       design_bound = chord_bounds(k)
    end if
  end function design_bound

  real(dp) function design_smoothness(i)
    integer, intent(in) :: i
    if (i <= thickness_designs) then
       design_smoothness = smoothness
    else
       design_smoothness = chord_smoothness
    end if
  end function design_smoothness

end program rotorcraft_dynamics
