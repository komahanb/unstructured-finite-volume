!=====================================================================!
! THE PITCHING AND PLUNGING AIRFOIL: a NACA 0012 section on two
! springs in a stream of air. The section is a rigid body of two
! degrees of freedom, its plunge h and its pitch alpha. The air is a
! perfect gas that obeys the Euler equations, or with
! model = navier_stokes the Navier-Stokes equations.
!
! Three parts of one manifold omega = [0, T] x B:
!
!      omega_fluid     omega itself, B the box about the section less
!                      the section
!      omega_solid     omega % time(), the section, a rigid body whose
!                      unknowns h(t) and alpha(t), and the air's lift
!                      L(t) and moment M(t) on it, are functions of
!                      time alone; their laws are equations of the
!                      residual on omega, as the beam on its hub
!      omega_airfoil   the curve of B about the section, where the
!                      parameter r of the region's chart is 0
!
! The fluid. The coordinates x and y are fixed to the section, the
! origin at its elastic axis. The velocity (u, v) is the air's in the
! axes of the stream, so that the stream is u = 1, v = 0 at every
! face of the box whatever the motion. The section turns by alpha,
! nose up, and moves down by h:
!
!      X = (0, -h) + R(alpha) (x, y),   R = [cos a, sin a; -sin a, cos a]
!
! The velocity of the air past a point of the frame, in its axes:
!
!      c1 = cos a u - sin a v - sin a h_t - a_t y
!      c2 = sin a u + cos a v + cos a h_t + a_t x
!
! The laws of the air, a derivative along t at a point of the frame:
!
!      rho_t + (rho c1)_x + (rho c2)_y                            = 0
!      rho (u_t + c1 u_x + c2 u_y) + cos a p_x + sin a p_y        = 0
!      rho (v_t + c1 v_x + c2 v_y) - sin a p_x + cos a p_y        = 0
!      p_t + (gamma p c1)_x + (gamma p c2)_y
!          - (gamma - 1) (c1 p_x + c2 p_y)                        = 0
!
! The last is p_t + c1 p_x + c2 p_y + gamma p div(u, v) = 0: the frame
! turns and moves as a rigid body, so that div(c1, c2) = div(u, v).
! Each law has a small viscosity eps times the laplacian of its
! unknown, which damps the waves of the length of a span.
!
! The viscous air. With model = navier_stokes each momentum law is
! less the divergence of the viscous stress tau, and the pressure law
! is less gamma - 1 times the dissipation tau : grad (u, v) and less
! gamma mu / Pr times the laplacian of p / rho, the temperature times
! the gas constant. mu = 1 / Re, the stream's density and speed and
! the chord 1. The stress is that of the stream's axes X and Y,
! d/dX = cos a d/dx + sin a d/dy and d/dY = -sin a d/dx + cos a d/dy:
!
!      tau_XX = mu (2 u_X - 2/3 D)
!      tau_XY = mu (u_Y + v_X)
!      tau_YY = mu (2 v_Y - 2/3 D),   D = u_X + v_Y
!
! Its divergence is in flux form along x and y. The pressure law has
! no condition on the wall, so that the terms of its integration by
! parts there are zero: no heat passes the wall.
!
! The airfoil. The law of the airfoil is that no air passes the wall,
! (c1, c2) . n = 0. The finite element method states it with no
! residual. The mass and pressure laws are in flux form, and the terms
! of their integration by parts on a face without a condition are
! zero (flux_form, operation_expression): rho (c1, c2) . n = 0 and
! gamma p (c1, c2) . n = 0 there. The condition of the pressure law
! fixes the velocity at the wall. The condition of the mass law alone
! would move the density and leave the velocity the stream's. The
! momentum laws read first derivatives of their unknowns and add no
! term there.
!
! With the air viscous, the air at the wall moves with it. At the
! point (x, y) of the frame the wall's velocity, in the axes of the
! stream, is
!
!      (a_t (cos a y - sin a x), -h_t - a_t (cos a x + sin a y))
!
! The method states a condition on a face by its value and its slopes
! at the zero state (affine_part, operation_lagrangian). So the
! products a_c = a_t cos a and a_s = a_t sin a are unknowns of time
! alone, each with a law of the residual on omega, and the condition
! on the wall, the curve r = 0, is affine in its unknowns:
!
!      r_airfoil = (u - a_c y + a_s x, v + h_t + a_c x + a_s y)
!
! Its rows fix u and v at the wall's coefficients; h, a_c and a_s are
! its data (face_field, operation_lagrangian).
!
! The solid. The section's laws, of a typical section:
!
!      m h_tt + S alpha_tt + c_h h_t + K_h h                 = -L + R_h
!      S h_tt + I alpha_tt + c_alpha alpha_t + K_alpha alpha =  M + R_alpha
!
! L the lift, upward, and M the moment about the elastic axis, nose
! up, each an unknown of time alone with a law of its own.
! h is positive downward.
! m, S, I, the springs K and the dampers c are fields of omega, each
! the constant the setup gives.
! The dampers are the harvesters: c_h = 2 zeta_h m omega_h and
! c_alpha = 2 zeta_alpha I omega_alpha, zeta the damping ratio of each
! motion and omega_h, omega_alpha the frequencies of the springs.
! The power the dampers take from the motion is
! c_h h_t^2 + c_alpha alpha_t^2.
! A motion is free, locked or prescribed. A free motion has no R. A
! locked or prescribed motion is pinned: its acceleration is the given
! one, with its value and its rate at t = 0,
!
!      h_tt + (2 pi f)^2 A sin(2 pi f t) = 0,   h = h_0 and h_t = 2 pi f A at t = 0
!
! so that h = h_0 + A sin(2 pi f t), A = 0 where locked.
! The pin's reaction R_h is an unknown of time alone, the force the
! drive applies along h, and the section's law pairs with it. So the
! pin adds one law and one unknown. The pitch is pinned in the same
! manner, about alpha_0. The drive's power is R_h h_t + R_alpha alpha_t.
! h_0 is the setup's initial plunge, which breaks the symmetry of a
! section that is symmetric about the stream. The air's
! force on the wall is the integral of p n over it. A weight phi that
! is 1 on the wall and 0 at the box turns that integral into one over
! the region: the momentum law tested by a field psi = phi (psi_1,
! psi_2) and integrated by parts gives
!
!      wall integral of p psi . n = integral over B of
!          (p - p_inf) div(psi) - rho psi . D(u, v)
!          - eps grad psi : grad (u, v)
!
! The stream's pressure p_inf does no work on the closed wall, since
! the wall integral of psi . n is zero for both fields psi below; less
! p_inf, the integral does not read the rounding of p_inf times the
! quadrature's error. psi = (0, phi) for the lift, and psi = phi
! (sin a x - cos a y, cos a x + sin a y), the turn about the axis, for
! -M. phi is exp(-((x - 0.2) / 2.5)^8 - (y / 2.5)^8), 1 to within
! 3e-6 on the section and below 1e-100 at the box.
!
! With the air viscous the force on the wall is the integral of
! p n - tau n, and the integral over B is less tau : grad psi. The
! condition on the wall replaces the momentum laws at the wall's
! coefficients, so that the force read is the condition's reaction.
! With no slip it includes eps times the derivative of the velocity
! along the normal, which is zero at the Euler wall; eps is then to be
! small beside mu.
! At Re = 100, 4 spans a side and 3 instants to t = 0.2, halving eps
! from 0.001 to 0.0005 moves the lift by 0.6% at t = 0.1.
! psi is 1 across the layer of air at the wall, where tau is large.
! So tau : grad psi is about 1e-4 of the lift and of the drag at
! Re = 100. The wall's stress enters the integral through the momentum
! law, by rho psi . D(u, v) and the pressure.
! The lift by a second weight, exp(-((x - 0.2) / 1.5)^16
! - (y / 1.5)^16), differs from the lift by phi by 5.7e-2 at 4 spans a
! side and by 1.7e-3 at 8, at t = 0.2.
! With the air viscous and the shape the design, the condition on the
! wall reads x and y, which move with the design, and the library
! stops the program: "where the points move with the design, a
! condition on a face of the region reads the values at its nodes,
! with data of time alone: the rates of its derivatives and its data
! along space are not stated" (operation_lagrangian).
!
! The structure. With structure = elastic, after the march the section
! is an elastic solid in plane stress at the last instant. E is its
! Young's modulus over rho U^2, nu its Poisson's ratio, and (xi, eta)
! its displacement in the frame:
!
!      sigma_xx = E / (1 - nu^2) (xi_x + nu eta_y)
!      sigma_yy = E / (1 - nu^2) (eta_y + nu xi_x)
!      sigma_xy = E / (2 (1 + nu)) (xi_y + eta_x),   div sigma = 0
!
! The solid is clamped at a spar, a circle of radius spar_radius about
! the elastic axis: xi = eta = 0 there. It is loaded by the air's
! pressure less the stream's on the wall:
!
!      sigma . n + (p - p_inf) n = 0,   n = surface % normal()
!
! n is the outward normal of the solid (normal, operation_manifold).
! The stream's pressure does no work on the closed wall.
! With the air viscous, the viscous stress at the wall is not in the
! load.
!
! The solid is one patch. Its first parameter s runs out from the spar,
! s = 0, to the wall, s = 1, in spans_in spans. Its second is the
! flow's theta, with the flow patch's knots and its points at the wall.
! So the wall is one curve of both patches.
! The spar is the spline whose control points lie on a circle of
! radius spar_radius about the elastic axis, each at the polar angle
! of its wall point. So each line of the net is on a ray from the
! axis, and no two lines cross where each ray from the axis meets the
! wall once. The spline lies inside the circle: at 4 spans a side the
! spar's hole is 0.61 of pi r^2, where the wall's points leave wide
! gaps of angle above and below the axis.
! The program stops where the polar angle of the wall's points falls
! from one point to the next. A ray from the axis then meets the wall
! more than once, and the program names the point. A camber that moves
! the points beside the tail past the tail makes the tail such a hook.
! The program stops too where a quadrangle of the net has no positive
! area: the spar then reaches the wall. It checks both at the initial
! wall before the march, and again at the wall of the last instant.
! With a design the two are laws of the design, so that the design
! does not make such a wall. P_j is the wall's point j about the
! elastic axis, P_j0 the initial wall's, r = spar_radius and
! f = net_fraction:
!
!      f C_j0 - C_j <= 0,   C_j = X_j Y_(j+1) - Y_j X_(j+1)
!      (r + f (|P_j0| - r))^2 - |P_j|^2 <= 0
!
! C_j is twice the area of the wedge of the axis, P_j and P_(j+1). It
! is positive where the polar angle rises from P_j to P_(j+1).
! |P_j| - r is the length of the net's line from the spar to P_j.
! A law is stated for each wedge and each point the design moves. The
! points move along y alone, so that C_j is affine in the design and
! |P_j|^2 quadratic. The laws are paired with the multiplier
! mu_net >= 0. The rate of J at the design found along f is the sum
! of mu_net times the rate of each law's least along f: C_j0 for a
! wedge, 2 (r + f (|P_j0| - r)) (|P_j0| - r) for a line.
!
! The load. The trace of the pressure on the wall is a spline of theta:
!
!      p - p_inf = sum_j (p_j - p_inf) N_j(theta)
!
! p_j is the pressure's coefficient at the wall's point j, and N_j the
! flow patch's function j along theta. The patch is clamped along r, so
! only the first line of its points has a function not zero at r = 0.
! On each span of theta each N_j is a polynomial of degree p. Its
! Taylor expansion about the span's middle is exact, the derivatives
! from the knot vector's recurrence (basis_jets, operation_spline). Two
! steps of theta select each span. The sites of the wall's quadrature
! lie inside spans, and the polynomials of two neighbouring spans share
! their value at the knot between them.
!
! The laws of the solid read no rate. Its region is of time, [0, 1] at
! two instants, and the march solves the static problem at each.
!
! The check of the load. The pressure's lift is the integral over the
! wall of -(p - p_inf) n . e_lift, e_lift = (-sin alpha, cos alpha) in
! the frame. The program sums it by Gauss's rule of three points on
! each span of theta, and prints it beside the march's lift, the air's
! virtual work. The two differ by the error of the virtual work's
! weight (the viscous air, above).
!
! The program prints the displacement of the tail and of the nose, and
! the root mean square of the von Mises stress over the section.
!
! The box. The stream's values on it, the curve r = 1, rho = 1, u = 1,
! v = 0 and p = 1 / (gamma Mach^2). At t = 0 the air is the stream
! everywhere, the section at rest at alpha_0.
!
! The region. One spline patch of degree p about the section. Its
! first parameter r runs out from the wall to the box, its second,
! theta, around the section. The two are the parameters of the
! region's chart (region, operation_manifold), each a coordinate of
! omega that names faces. The wall is the curve r = 0, omega %
! submanifold([r], [0.0_dp]), and the box the curve r = 1. Each
! quarter of theta spans one arc of the wall and one face of the box,
! S, E, N and W, the lines between them straight:
!
!                   N
!          +-----------------+
!          | \             / |
!          |   \ _______ /   |
!        W |    (_______)    | E
!          |   /         \   |
!          | /             \ |
!          +-----------------+
!       theta = 0   S
!
! The net closes around the section at the line from the wall to the
! corner SW: its last control points along theta are its first
! (closed, operation_spline). The quarters meet C0 at the four lines
! from the wall to the corners of the box, knots of multiplicity p.
! The wall is the spline through points of the NACA 0012 thickness.
! Its point at theta is at the station sigma = 2 theta - 3/4: sigma is
! 0 at the tail and 1 at the nose, the upper surface between, and the
! lower surface below 0 and past 1. Each quarter has a knot of
! multiplicity p at its middle, so that the tail, at theta = 3/8, and
! the nose, at theta = 7/8, are corners of the spline.
!
! The initial wall. With shape = naca0012 the points are the NACA
! 0012's. With shape = drawn they are points of a closed spline of
! degree 2 drawn on the page: the entry wall gives its control points
! in chords, from the tail along the upper surface and back along the
! lower, and the spline returns to the tail. The wall's control points
! are the drawn spline's points at the same stations. The program
! stops where a quadrangle of the control net has no positive area
! (check_net): the drawn wall then crosses itself or reaches past a
! line from the wall to a corner of the box.
!
! The Lagrangian. Each residual is paired with its multiplier:
!
!      L = lambda . r_omega + lambda_0 . r_0 + lambda_box . r_box
!            + lambda_airfoil . r_airfoil, with the air viscous
!
! L is a sum of residuals times their multipliers, not an action. A
! multiplier is the derivative of the objective J along the value of
! its residual. With no objective every multiplier is zero; with one,
! lambda_airfoil is the rate of J against the wall's velocity, not the
! air's traction on the wall.
!
!      omega_h = omega % discretize(time=points(n), space=control_points(patch))
!      L_h     = L % discretize(omega_h, time=chain(dirk(3)), space=isogeometric(patch))
!      M_h     = discrete_minimizer(L_h, newton(elimination(dense_direct(...))))
!
! An unknown of time alone has a copy at every point, and rows tie the
! copies. M_h eliminates those rows and solves the rest directly.
! Newton over GMRES with four Gauss-Seidel sweeps stops at 7e-4 of the
! first residual on the first block, at 8 spans a side. Each stage of
! dirk(3) reads only the stages before it, so the rows that remain
! are block lower triangular, a block a stage, and only the diagonal
! blocks are factorised (block_triangular, util_factorisation): at 8
! spans a side three instants take 16.8 s, three other runs sharing
! the machine, against 151 s alone with the matrix factorised whole,
! every digit printed the same. Newton takes the chord method: the
! jacobian of a step's first iterate and its factors serve the
! iterates after it (chord, operation_newton). At 16 spans a side
! three instants take 94 s against 233 s, three factorisations
! against nine, every digit printed the same; at 6 spans a side 31
! instants take 78 s against 93 s, alpha within 1e-7 degrees and the
! lift within 5e-9 of Newton's at every instant, the tolerance of the
! iteration.
!
! The shape. With dmax > 0 the camber of the wall is the design.
! With fmax > 0 its thickness is the design. With both, both are.
! minimize finds the shape at which the objective J is least, under
! the laws the setup states. J is one of seven quantities, or less one,
! each over the window [t_w, T], t_w the setup's average_from:
!
!      pitch_response    integral of alpha^2 dt
!      plunge_response   integral of h^2 dt
!      mean_lift         integral of L dt, over T - t_w
!      mean_moment       integral of M dt, over T - t_w
!      section_area      the area inside the wall
!      harvested_power   integral of c_h h_t^2 + c_alpha alpha_t^2 dt,
!                        over T - t_w
!      drive_power       integral of R_h h_t + R_alpha alpha_t dt,
!                        over T - t_w, zero where no motion is pinned
!
! A window that starts after the start of the motion leaves the
! transient out of the mean.
!
! The wall's control points at one chord station are the point above
! the chord and the point below it. The tail is fixed.
! A camber coordinate c_k moves both points of its station along y.
! The nose is one point, and it moves by a camber coordinate alone.
! A thickness coordinate w_k moves the upper point up by w_k / 2 and
! the lower point down by w_k / 2.
! So w_k is the change of the gap between the two points.
! Each point on the line from the wall to the box moves by 1 - s times
! its wall point's motion, s its blend of the box.
! So the box is fixed (surface_rate).
! The method moves its points with the design:
!
!      L_h = L % discretize(omega_h, ..., space=isogeometric([patch], point_rate=rate))
!
! Each quantity is stated over omega. A quantity of time alone is the
! integral of its unknown times w = (1 - phi) (1 - H(t_w - t)) /
! (area_phi (T - t_w)), H the unit step, 1 at 0 and above.
! The window 1 - H(t_w - t) is 0 up to t_w and at t_w itself, and 1
! after it. So a step that ends at t_w adds nothing to a quantity, and
! with t_w an instant the rule integrates the window without error.
! With h prescribed, A = 0.01, f = 1, zeta_h = 0.1, t_w = 1 and T = 3,
! the harvested power at 13, 25 and 49 instants is 1.8399561e-3,
! 2.0524852e-3 and 2.0661666e-3, against c_h (2 pi f A)^2 / 2 =
! 2.0670851e-3: errors falling by 15.6 and 15.9, and kappa 1.0069781 at
! all three. With the step H(t - t_w), 1 at t_w, the error falls by 1.5
! from 25 to 49 instants.
! area_phi = 110 - (5 Gamma(9/8))^2 is the integral of 1 - phi over the
! box, and 1 - phi is below 3e-6 on the section, so that the moving
! wall does not enter it.
! The rule integrates w to kappa, 0.9964 at 4 spans a side, the same
! at every instant.
! So each integral is kappa times its quantity.
! The program prints each quantity as its integral over kappa.
! The region's area is an unknown of time alone, region_area, whose law
! is region_area - the integral of 1 over the region.
! The section's area is the box's less the region's.
! The unknown is stated only where the area is the objective or has a
! law.
! A law on a quantity Q is at most B, Q - B <= 0, at least B,
! B - Q <= 0, or both.
! A law is stated as the integral of kappa (Q - B), of the sign of
! Q - B.
! Each law is paired with a multiplier mu_<quantity> >= 0, zero where
! the law is not active.
! Where it is active, the rate of J at the shape found against the
! bound is -kappa mu for at most B and kappa mu for at least B.
! With a law on the mean lift at least B, from B = 0.169 to 0.171 at 4
! spans a side and the camber the design, the central difference of J
! is kappa mu at B = 0.17 to 2.5e-5 of it, and to 4e-8 with the term
! of order (dB)^2 that the three multipliers give.
! A law the design cannot meet within its bounds is not met.
! With the mean lift at least 0.3 and the camber the design, each of
! the first four iterates removes a quarter of the law's violation,
! from c = 0.136 to 0.046, every coordinate then at a bound.
! The iterate then repeats to the 50th, where minimize stops the
! program.
! Each camber coordinate is bounded by |c_k| <= dmax.
! Each thickness coordinate is bounded by |w_k| <= fmax g_k, g_k the
! gap of its station at the initial wall.
! With fmax < 1 the two surfaces cannot cross.
! Each bound is paired with a multiplier mu >= 0. The design d is
! expanded to order zero and iterated by the BFGS update.
!
!      L = J + lambda . r_omega + ... + mu . (d - beta, -d - beta)
!            + mu_<quantity> . kappa (Q - B) + ...
!            + mu_net . (f C0 - C, (r + f (|P0| - r))^2 - |P|^2)
!
! The last term is stated with an elastic section alone.
!
! beta_k is dmax for a camber coordinate and fmax g_k for a thickness
! coordinate.
! With shape_design=rate each of the wall's coordinates is pinned at
! d = 0, the term pi_shape . d added to L. The design takes no step,
! and the program prints the rate of J along each coordinate,
! -pi_shape_k, beside it.
! At 4 spans a side, 3 instants to t = 0.2 and the camber the design,
! J is 2.40268509e-4, the free design's first iterate, and the rate
! along the camber at the tail, 0.990393, is 5.7114824e-5. The
! multiplier of each coordinate's active bound in the free design
! approaches the size of its rate as the bound falls, the bound on the
! side its sign gives: at dmax = 1e-5 and 1e-6, to 2.1e-5 and 2.1e-6
! of the rate at each of the 12 stations.
! The program prints the wall's control points, each with the
! coordinates that move it and its rate along each.
! It prints J and the design found, and draws the section at it.
! It prints each quantity at the solution, with the value of its law.
! With no design the laws are not stated, and the values show whether
! the march meets them.
!
! The section's parameters. mass_ratio, frequency_ratio,
! reduced_speed, plunge_damping and pitch_damping are each given, a
! constant of omega, or a coordinate p of the design that starts at its
! value v (<parameter>_design). A given parameter is a pinned one whose
! pin is eliminated.
! With rate, the coordinate is pinned at v by the law p - v = 0, paired
! with pi_<parameter>, minus the rate of J along v.
! With free, the coordinate is the design, at least <parameter>_least
! and, where <parameter>_most is above it, at most <parameter>_most,
! each paired with mu_<parameter> >= 0.
! A parameter moves no point of the method. So a design of the section
! alone is stated with the air viscous too.
!
!      L = J + ... + pi_p (p - v) + mu_p . (p_least - p, p - p_most)
!
! At 2 spans a side, 21 instants to T = 2, the pitch locked at 0,
! h_0 = 0.01, reduced_speed 0.5, zeta_h = 0.1, the window after t = 0.5
! and J the harvested power, both pinned: the rate of J along zeta_h is
! 4.7977406e-3, and kappa times the central difference of the power
! from 0.099 to 0.101 is 4.79779e-3; along reduced_speed -3.6845354e-3,
! and from 0.499 to 0.501 -3.68461e-3. With every coordinate pinned
! the design takes no step.
! With zeta_h free in [0, 2], the most power, and reduced_speed pinned,
! the design takes 13 iterates to zeta_h = 0.63977628, both bounds
! inactive, where the power is 1.3027816e-3, against 1.3021967e-3 at
! 0.6 and 1.3022775e-3 at 0.68.
! There the rate of J along reduced_speed is 3.4222145e-3. With the
! design found again at 0.499 and 0.501, and at 0.4995 and 0.5005, the
! central differences of J are 3.4222075e-3 and 3.4222127e-3,
! extrapolated in the square of the step to 3.4222145e-3.
!
! The setup. Each entry of the setup is declared once, with its group,
! its default, its bounds and its meaning (telemetry_link).
! Each argument is name=value, or a file of such lines.
! An entry no argument names takes its default.
! With --describe the program writes its entries as JSON and stops.
!
!      pitching_plunging_airfoil instants=3 final_time=0.2 spans_around=4 spans_out=4
!
! The groups: physics, the laws of the air and the stream; section, the
! typical section; discretization, the instants and the spans; shape,
! the initial wall; design, the bounds dmax and fmax; objective, the
! objective and the laws; structure, the section's elastic solid.
!
! The records. The program writes pitching_plunging_airfoil.jsonl, one
! JSON object a line: the setup received, the wall used, the wall's
! control points with their coordinates and rates, the motion at each
! instant, J and the design found, each quantity with its law, and
! with structure = elastic the section's displacement and stress.
! With a design the record response states how the design iteration
! ended: stationary, within its tolerance, or most_iterates, at
! design_iterations short of it, the design the last it accepted.
!
! The drawing. The air at each instant is written for paraview,
! pitching_plunging_airfoil_<instant>.vtu, with the time series
! pitching_plunging_airfoil.pvd. Each span of the patch is drawn as
! quadrangles between points of its own, each point the patch's image
! of its parameters, each value there the sum of the span's functions
! times their coefficients: rho, u, v, p and the pressure coefficient
! cp = (p - p_inf) / (rho_inf U_inf^2 / 2). The points are drawn in
! the axes of the stream, the section turned by alpha and moved down
! by h at the instant, so that the section pitches and plunges in the
! files.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

program pitching_plunging_airfoil

  use util_precision        , only : dp
  use util_verbosity        , only : set_verbosity
  use operation_manifold    , only : continuous_manifold, discrete_manifold, interval, region, points, &
       &                             control_points, parameter
  use operation_expansion   , only : expansion
  use operation_field       , only : continuous_field, discrete_field, integral
  use operation_field       , only : sin, cos, exp, heaviside, operator(+), operator(-), operator(*), &
       &                             operator(/), operator(**)
  use operation_lagrangian  , only : continuous_residual, continuous_lagrangian, discrete_lagrangian, &
       &                             discrete_residual, operator(+), operator(*)
  use operation_family      , only : dirk, chain
  use operation_spline      , only : knot_vector, spline_patch, joined_points
  use operation_isogeometric, only : isogeometric
  use operation_newton      , only : newton
  use operation_elimination , only : elimination
  use operation_dense_direct, only : dense_direct
  use operation_minimization, only : discrete_minimizer
  use view_paraview_writer  , only : paraview_writer, hypercube_cell, time_series
  use telemetry_link        , only : command, downlink
  use relation_binary       , only : ragged
  use util_string           , only : string

  implicit none

  real(dp), parameter :: pi = acos(-1.0_dp)

  ! the stream: its density and speed, and the ratio of the specific
  ! heats; its Mach number is an entry of the setup
  real(dp), parameter :: rho_inf = 1.0_dp, U_inf = 1.0_dp, gamma = 1.4_dp

  ! the section: chord 1, half chord b, the elastic axis at 0.3 of the
  ! chord from the nose
  real(dp), parameter :: b = 0.5_dp, x_axis = 0.3_dp

  ! the box in the frame of the section
  real(dp), parameter :: x_low = -5.0_dp, x_high = 6.0_dp, y_low = -5.0_dp, y_high = 5.0_dp

  ! the degree of the splines and the stretch of the spans toward the
  ! wall
  integer , parameter :: degree = 2
  real(dp), parameter :: stretch = 4.0_dp

  ! the corners of the box from SW about the section, the first again
  ! at the end, the quarter k of theta from the corner k to the next
  real(dp), parameter :: corner(2, 5) = reshape([x_low, y_low, x_high, y_low, x_high, y_high, x_low, y_high, &
       &                                         x_low, y_low], [2, 5])

  ! the quadrangles of the drawing along each side of a span
  integer , parameter :: drawn_per_span = 3

  ! the box's area, and the integral of 1 - phi over the box,
  ! 110 - (5 Gamma(9/8))^2
  real(dp), parameter :: box_area = (x_high - x_low) * (y_high - y_low)
  real(dp), parameter :: area_phi = 87.82801718199488_dp

  ! the quantities the objective and the laws read: their names, the
  ! unit each is measured in, and whether each is at least zero
  character(len=15), parameter :: quantities(7) = [character(len=15) :: 'pitch_response', 'plunge_response', &
       &                                           'mean_lift', 'mean_moment', 'section_area', 'harvested_power', &
       &                                           'drive_power']
  character(len=64), parameter :: measured_in(7) = [character(len=64) :: &
       & 'the integral of alpha^2 dt, alpha in radians', &
       & 'the integral of h^2 dt, h in chords', &
       & 'in units of rho U^2 c, upward', &
       & 'in units of rho U^2 c^2, nose up', &
       & 'in chords squared', &
       & 'in units of rho U^3 c', &
       & 'in units of rho U^3 c, into the section']
  logical, parameter :: bounded_below(7) = [.true., .true., .false., .false., .true., .true., .false.]

  real(dp) :: T_final, eps, alpha_0, dmax, fmax, mu_air, prandtl
  real(dp) :: mach, p_inf, mass_ratio, x_alpha, r_alpha2, frequency_ratio, reduced_speed
  real(dp) :: zeta_h, zeta_alpha, h_0, t_w, amplitude(2), frequency(2)
  integer  :: num_instants, spans_around, spans_out, k, at, ip, n_surface, q, design_most
  logical  :: shaped, drawn, enclosing, viscous, structural, pinned(2), designed, shape_pinned, converged
  ! the parameters of the section that the design may take: each given,
  ! pinned at its value with the rate of J along it, or free
  character(len=15), parameter :: section_names(5) = [character(len=15) :: 'mass_ratio', 'frequency_ratio', &
       &                                              'reduced_speed', 'plunge_damping', 'pitch_damping']
  real(dp) :: section_value(5), section_least(5), section_most(5)
  character(len=5) :: section_pin(5)
  logical  :: released(5)
  integer  :: j
  real(dp) :: spar_radius, young_modulus, poisson_ratio, net_fraction
  integer  :: spans_in, n_around
  real(dp), allocatable :: net_least(:), net_slope(:), net_found(:)
  integer , allocatable :: net_at(:)
  character(len=4), allocatable :: net_kind(:)
  real(dp) :: kappa, found, side_bound, side_value
  real(dp), allocatable :: rate(:,:,:), chord(:), beta(:), values(:), surface_points(:,:)
  real(dp), allocatable :: most(:), least(:), start(:)
  character(len=8), allocatable :: law_kind(:), sides(:)
  integer , allocatable :: joined(:,:), moved(:)
  character(len=12), allocatable :: names(:)
  character(len=15), allocatable :: coordinate_names(:)
  real(dp)         , allocatable :: coordinate_start(:)

  type(continuous_manifold)   :: omega, initial, omega_airfoil
  type(discrete_manifold)     :: omega_h
  type(continuous_field)      :: t, x, y, r, theta, rho, u, v, p, h, alpha, lift, moment, region_area
  type(continuous_field)      :: a_c, a_s
  type(continuous_field)      :: ca, sa, c1, c2, q1, q2, e1, e2, du, dv, phi, zero, one
  type(continuous_field)      :: u_X, u_Y, v_X, v_Y, divergence, tau_XX, tau_XY, tau_YY, dissipation
  type(continuous_field)      :: tau_1x, tau_1y, tau_2x, tau_2y, temperature, heat_x, heat_y
  type(continuous_field)      :: mass, momentum_x, momentum_y, pressure, plunge, pitch, rest
  type(continuous_field)      :: lift_law, moment_law
  type(continuous_field)      :: section_mass, static_moment, inertia, spring_h, spring_alpha, damper_h, damper_alpha
  type(continuous_field)      :: reaction(2), drive(2), window, section_parameter(5), frequency_alpha
  type(continuous_field)      :: lambda, lambda_0, lambda_box, lambda_airfoil
  type(continuous_field)      :: response, mu, w, mu_law, measured, integrand(7)
  type(continuous_field), allocatable :: d(:), limits(:), laws(:)
  type(continuous_residual)   :: r_omega, r_0, r_box, r_airfoil, bound, law
  type(continuous_lagrangian) :: Lagrangian
  type(discrete_lagrangian)   :: L_h
  type(discrete_minimizer)    :: M_h
  type(discrete_field)        :: estimate, solution, h_h, alpha_h, lift_h, moment_h, d_h, mu_h, pi_h, functional
  type(discrete_field)        :: reaction_h(2)
  character(len=34)           :: column
  type(spline_patch)          :: patch, drawn_surface
  type(command)               :: setup
  type(downlink)              :: link

  ! the setup: the laws of the air and the stream, the typical section,
  ! the discretization and the design
  call setup % declare('model', 'physics', 'euler', ['euler        ', 'navier_stokes'], &
       & 'the laws of the air: euler, the Euler equations, no air passing the wall; navier_stokes, the &
       &Navier-Stokes equations, the air at the wall moving with it; each law with eps times the laplacian of &
       &its unknown')
  call setup % declare('reynolds', 'physics', 1000.0_dp, 'the Reynolds number of the stream, rho U c / mu, c the &
       &chord. The stress at the wall is the air''s where eps is well below 1 / reynolds', low=0.0_dp, &
       &               open_low=.true., applies='model=navier_stokes')
  call setup % declare('prandtl', 'physics', 0.72_dp, 'the Prandtl number of the air, mu c_p / k', low=0.0_dp, &
       &               open_low=.true., applies='model=navier_stokes')
  call setup % declare('mach', 'physics', 0.3_dp, 'the Mach number of the stream', low=0.0_dp, high=1.0_dp, &
       &               open_low=.true., open_high=.true.)
  call setup % declare('eps', 'physics', 0.02_dp, 'the viscosity of the waves, which damps the waves of the length &
       &of a span. With navier_stokes it adds to the viscosity 1 / reynolds, so that the air is of the Reynolds &
       &number given where eps is well below 1 / reynolds', low=0.0_dp)
  call setup % declare('alpha_0', 'section', 2.0_dp, 'the pitch at rest, in degrees')
  call setup % declare('mass_ratio', 'section', 20.0_dp, 'the mass of the section over pi rho b^2', low=0.0_dp, &
       &               open_low=.true.)
  call setup % declare('x_alpha', 'section', 0.2_dp, 'the distance of the centre of mass behind the axis over b')
  call setup % declare('r_alpha2', 'section', 0.5_dp, 'the radius of gyration about the axis over b, squared; &
       &above x_alpha^2', low=0.0_dp, open_low=.true.)
  call setup % declare('frequency_ratio', 'section', 0.5_dp, 'the plunge frequency over the pitch frequency', &
       &               low=0.0_dp)
  call setup % declare('reduced_speed', 'section', 3.0_dp, 'the speed of the stream over b omega_alpha', &
       &               low=0.0_dp, open_low=.true.)
  call setup % declare('plunge_damping', 'section', 0.0_dp, 'zeta_h, the damping ratio of the plunge: the damper &
       &c_h = 2 zeta_h m omega_h, the harvester of the plunge', low=0.0_dp)
  call setup % declare('pitch_damping', 'section', 0.0_dp, 'zeta_alpha, the damping ratio of the pitch: the &
       &damper c_alpha = 2 zeta_alpha I omega_alpha, the harvester of the pitch', low=0.0_dp)
  call setup % declare('initial_plunge', 'section', 0.0_dp, 'h_0, the plunge at t = 0, in chords, downward; it &
       &breaks the symmetry of a section symmetric about the stream')
  call setup % declare('plunge_motion', 'section', 'free', ['free      ', 'locked    ', 'prescribed'], 'free, &
       &the section''s law moves the plunge; locked, the plunge stays h_0; prescribed, h = h_0 + A sin(2 pi f t). &
       &A locked or prescribed plunge records the force of its drive')
  call setup % declare('plunge_amplitude', 'section', 0.0_dp, 'A of the prescribed plunge, in chords', &
       &               applies='plunge_motion=prescribed')
  call setup % declare('plunge_frequency', 'section', 0.1_dp, 'f of the prescribed plunge, in cycles per unit &
       &of time', low=0.0_dp, open_low=.true., applies='plunge_motion=prescribed')
  call setup % declare('pitch_motion', 'section', 'free', ['free      ', 'locked    ', 'prescribed'], 'free, &
       &the section''s law moves the pitch; locked, the pitch stays alpha_0; prescribed, alpha = alpha_0 + &
       &A sin(2 pi f t). A locked or prescribed pitch records the moment of its drive')
  call setup % declare('pitch_amplitude', 'section', 0.0_dp, 'A of the prescribed pitch, in degrees', &
       &               applies='pitch_motion=prescribed')
  call setup % declare('pitch_frequency', 'section', 0.1_dp, 'f of the prescribed pitch, in cycles per unit of &
       &time', low=0.0_dp, open_low=.true., applies='pitch_motion=prescribed')
  call setup % declare('instants', 'discretization', 21, 'the number of instants', low=2)
  call setup % declare('final_time', 'discretization', 4.0_dp, 'the final time; the stream passes one chord in a &
       &unit of time', low=0.0_dp, open_low=.true.)
  call setup % declare('spans_around', 'discretization', 8, 'the spans of each quarter of the wall, even', &
       &               low=2, step=2)
  call setup % declare('spans_out', 'discretization', 8, 'the spans out from the wall to the box', low=1)
  call setup % declare('shape', 'shape', 'naca0012', ['naca0012', 'drawn   '], 'the wall: naca0012, the NACA 0012 &
       &itself; drawn, the spline of degree 2 whose control points are the points of wall')
  call setup % declare('wall', 'shape', naca_points(16), 'the control points of the wall, in chords, the nose at &
       &x = 0 and the tail at x = 1: the tail first, then along the upper surface, about the nose and back along &
       &the lower surface; the spline returns to the tail. The bounds keep the wall where the field phi of the &
       &laws of the lift and the moment is 1 to within 5e-5', low=[-0.2_dp, -0.6_dp], high=[1.2_dp, 0.6_dp], &
       &               least=4, most=64, applies='shape=drawn')
  call setup % declare('camber_bound', 'design', 0.0_dp, 'dmax: above 0 the camber of the wall is the design, &
       &each coordinate within dmax of 0', low=0.0_dp)
  call setup % declare('thickness_bound', 'design', 0.0_dp, 'fmax: above 0 the thickness of the wall is the &
       &design, each coordinate within fmax times the gap of its station', low=0.0_dp, high=1.0_dp, open_high=.true.)
  call setup % declare('shape_design', 'design', 'free', [character(len=4) :: 'free', 'rate'], 'used with &
       &camber_bound or thickness_bound above 0. free: the wall''s coordinates move within their bounds. rate: each &
       &is pinned at 0, so that the multiplier pi_shape of its pin is minus the rate of J along it')
  do j = 1, size(section_names)
     call setup % declare(trim(section_names(j)) // '_design', 'design', 'given', &
          & [character(len=5) :: 'given', 'rate', 'free'], 'given: ' // trim(section_names(j)) // ' is the &
          &value of the section. rate: a coordinate of the design pinned at that value, so that the multiplier of &
          &its pin is minus the rate of J along it. free: a coordinate of the design from that value, at least ' // &
          & trim(section_names(j)) // '_least and, where ' // trim(section_names(j)) // '_most is above it, at &
          &most ' // trim(section_names(j)) // '_most')
     call setup % declare(trim(section_names(j)) // '_least', 'design', 0.0_dp, 'the least ' // &
          & trim(section_names(j)) // ' the design may take', low=0.0_dp, &
          & applies=trim(section_names(j)) // '_design=free')
     call setup % declare(trim(section_names(j)) // '_most', 'design', 0.0_dp, 'the largest ' // &
          & trim(section_names(j)) // ' the design may take; at or below ' // trim(section_names(j)) // &
          & '_least, no largest', low=0.0_dp, applies=trim(section_names(j)) // '_design=free')
  end do
  call setup % declare('design_iterations', 'design', 50, 'the most iterates of the design iteration. Where &
       &the iteration ends there short of its tolerance, the program prints that it did and reports the last &
       &design it accepted, and the record response states it', low=1)
  call setup % declare('objective', 'objective', 'pitch_response', quantities, 'what the design improves, &
       &used only with a design: camber_bound or thickness_bound above 0, or a parameter of the section not &
       &given. pitch_response: how far the section pitches &
       &over the run. plunge_response: how far it rises and falls. mean_lift and mean_moment: the average lift &
       &and nose-up moment over the run. section_area: the area inside the wall. harvested_power: the average &
       &power of the dampers. drive_power: the average power the drives of the pinned motions put in')
  call setup % declare('sense', 'objective', 'least', ['least', 'most '], 'least: make the objective as small &
       &as the design allows. most: make it as large as the design allows')
  call setup % declare('average_from', 'objective', 0.0_dp, 't_w: each quantity is over the window after t_w to &
       &the final time, so that a window after the start leaves the transient out; with t_w an instant the &
       &rule integrates the window without error', low=0.0_dp)
  do q = 1, size(quantities)
     call setup % declare(trim(quantities(q)) // '_law', 'objective', 'none', &
          & [character(len=8) :: 'none', 'at_most', 'at_least', 'within'], 'a limit on the ' // &
          & trim(spoken(quantities(q))) // ' that the design must respect: none, no limit; at_most, no more than ' // &
          & trim(quantities(q)) // '_most; at_least, no less than ' // trim(quantities(q)) // '_least; within, &
          &between the two. Without a design the run reports whether the limit is met')
     if (bounded_below(q)) then
        call setup % declare(trim(quantities(q)) // '_most', 'objective', 0.0_dp, 'the largest ' // &
             & trim(spoken(quantities(q))) // ' allowed, ' // trim(measured_in(q)), low=0.0_dp, &
             & applies=trim(quantities(q)) // '_law=at_most|within')
        call setup % declare(trim(quantities(q)) // '_least', 'objective', 0.0_dp, 'the smallest ' // &
             & trim(spoken(quantities(q))) // ' allowed, ' // trim(measured_in(q)), low=0.0_dp, &
             & applies=trim(quantities(q)) // '_law=at_least|within')
     else
        call setup % declare(trim(quantities(q)) // '_most', 'objective', 0.0_dp, 'the largest ' // &
             & trim(spoken(quantities(q))) // ' allowed, ' // trim(measured_in(q)), &
             & applies=trim(quantities(q)) // '_law=at_most|within')
        call setup % declare(trim(quantities(q)) // '_least', 'objective', 0.0_dp, 'the smallest ' // &
             & trim(spoken(quantities(q))) // ' allowed, ' // trim(measured_in(q)), &
             & applies=trim(quantities(q)) // '_law=at_least|within')
     end if
  end do
  call setup % declare('structure', 'structure', 'none', ['none   ', 'elastic'], 'the section: none, a rigid body &
       &alone; elastic, after the march an elastic solid in plane stress at the last instant, clamped at a spar &
       &about the elastic axis and loaded by the air''s pressure on the wall')
  call setup % declare('spar_radius', 'structure', 0.02_dp, 'the radius of the circle about the elastic axis, in &
       &chords, on which the spar''s control points lie; the spar lies inside it', low=0.0_dp, open_low=.true., &
       &               applies='structure=elastic')
  call setup % declare('spans_in', 'structure', 2, 'the spans of the section from the spar out to the wall', &
       &               low=1, applies='structure=elastic')
  call setup % declare('young_modulus', 'structure', 1.0e6_dp, 'the Young''s modulus of the section over &
       &rho U^2', low=0.0_dp, open_low=.true., applies='structure=elastic')
  call setup % declare('poisson_ratio', 'structure', 0.33_dp, 'the Poisson''s ratio of the section', low=0.0_dp, &
       &               high=0.5_dp, open_high=.true., applies='structure=elastic')
  call setup % declare('net_fraction', 'structure', 0.5_dp, 'f: with a design, the least part of the initial &
       &wall''s that the design leaves of each wedge of the elastic axis and two neighbouring points of the wall, &
       &and of the line from the spar to each point, so that a ray from the axis meets the wall once and the spar &
       &does not reach it', low=0.0_dp, open_low=.true., high=1.0_dp, applies='structure=elastic')
  call setup % receive('pitching_plunging_airfoil')

  mach            = setup % number('mach')
  eps             = setup % number('eps')
  viscous         = setup % word('model') == 'navier_stokes'
  mu_air          = 1.0_dp / setup % number('reynolds')
  prandtl         = setup % number('prandtl')
  alpha_0         = setup % number('alpha_0') * pi / 180.0_dp
  mass_ratio      = setup % number('mass_ratio')
  x_alpha         = setup % number('x_alpha')
  r_alpha2        = setup % number('r_alpha2')
  frequency_ratio = setup % number('frequency_ratio')
  reduced_speed   = setup % number('reduced_speed')
  zeta_h          = setup % number('plunge_damping')
  zeta_alpha      = setup % number('pitch_damping')
  h_0             = setup % number('initial_plunge')
  pinned          = [setup % word('plunge_motion') /= 'free', setup % word('pitch_motion') /= 'free']
  amplitude       = 0.0_dp
  frequency       = 0.0_dp
  if (setup % word('plunge_motion') == 'prescribed') then
     amplitude(1) = setup % number('plunge_amplitude')
     frequency(1) = setup % number('plunge_frequency')
  end if
  if (setup % word('pitch_motion') == 'prescribed') then
     amplitude(2) = setup % number('pitch_amplitude') * pi / 180.0_dp
     frequency(2) = setup % number('pitch_frequency')
  end if
  num_instants    = setup % whole('instants')
  T_final         = setup % number('final_time')
  t_w             = setup % number('average_from')
  if (t_w >= T_final) error stop 'pitching_plunging_airfoil: average_from is below final_time, or the window of &
       &the quantities is empty'
  spans_around    = setup % whole('spans_around')
  spans_out       = setup % whole('spans_out')
  dmax            = setup % number('camber_bound')
  fmax            = setup % number('thickness_bound')
  design_most     = setup % whole('design_iterations')
  shaped          = dmax > 0.0_dp .or. fmax > 0.0_dp
  shape_pinned    = shaped .and. setup % word('shape_design') == 'rate'
  drawn         = setup % word('shape') == 'drawn'
  structural      = setup % word('structure') == 'elastic'
  spar_radius     = setup % number('spar_radius')
  spans_in        = setup % whole('spans_in')
  young_modulus   = setup % number('young_modulus')
  poisson_ratio   = setup % number('poisson_ratio')
  net_fraction    = setup % number('net_fraction')
  ! the section's parameters, each given, pinned with its rate, or free
  section_value = [mass_ratio, frequency_ratio, reduced_speed, zeta_h, zeta_alpha]
  do j = 1, size(section_names)
     section_pin(j)   = setup % word(trim(section_names(j)) // '_design')
     section_least(j) = setup % number(trim(section_names(j)) // '_least')
     section_most(j)  = setup % number(trim(section_names(j)) // '_most')
  end do
  released = section_pin /= 'given'
  designed = shaped .or. any(released)
  ! the law on each quantity and its bounds; a law within bounds needs
  ! the least below the most
  allocate(law_kind(size(quantities)), most(size(quantities)), least(size(quantities)))
  do q = 1, size(quantities)
     law_kind(q) = setup % word(trim(quantities(q)) // '_law')
     most(q)     = setup % number(trim(quantities(q)) // '_most')
     least(q)    = setup % number(trim(quantities(q)) // '_least')
     if (law_kind(q) == 'within' .and. least(q) > most(q)) then
        error stop 'pitching_plunging_airfoil: a law within bounds needs ' // trim(quantities(q)) // &
             & '_least at most ' // trim(quantities(q)) // '_most'
     end if
  end do
  enclosing = designed .and. (setup % word('objective') == 'section_area' .or. law_kind(5) /= 'none')
  ! the drawn wall: the spline of degree 2 of the points of wall and
  ! the tail again, its knots uniform between ends of multiplicity 3,
  ! in the frame of the section
  if (drawn) then
     surface_points = setup % points('wall')
     n_surface      = size(surface_points, 2) + 1
     surface_points = reshape([surface_points, surface_points(:, 1)], [2, n_surface])
     surface_points(1, :) = surface_points(1, :) - x_axis
     drawn_surface  = spline_patch([knot_vector(degree, [spread(0.0_dp, 1, degree + 1), &
          &                     [(real(k, dp) / (n_surface - degree), k = 1, n_surface - degree - 1)], &
          &                     spread(1.0_dp, 1, degree + 1)])], surface_points)
  end if
  ! the section's mass matrix is positive where r_alpha2 > x_alpha^2
  if (r_alpha2 <= x_alpha**2) error stop 'pitching_plunging_airfoil: r_alpha2 is above x_alpha^2, or the &
       &section''s mass matrix is singular'
  if (this_image() == 1) then
     call link % open('pitching_plunging_airfoil.jsonl')
     call setup % send(link)
  end if

  ! the stream's pressure
  p_inf = rho_inf * U_inf**2 / (gamma * mach**2)

  ! omega: the time and the box about the section, which the patch
  ! state; with dmax > 0 or fmax > 0, the camber or the thickness of
  ! the wall's control points the design, d = 0 the NACA 0012
  patch = ring(degree, spans_around, spans_out)
  call check_net(patch)
  if (structural) call check_initial_section(patch)
  ! the wall used: its control points and points along it, in chords
  if (this_image() == 1) call send_section(patch)
  ! the design: with dmax > 0 or fmax > 0 the wall's coordinates, from
  ! d = 0, and each parameter of the section that is not given, from its
  ! value; a parameter moves no point, its rate along the points zero
  if (shaped) then
     call surface_rate(patch, dmax, fmax, rate, names, chord, beta)
  else
     allocate(names(0), chord(0), beta(0))
  end if
  coordinate_names = [character(len=15) :: names, pack(section_names, released)]
  coordinate_start = [spread(0.0_dp, 1, size(names)), pack(section_value, released)]
  if (shaped .and. any(released)) rate = reshape([rate, spread(0.0_dp, 1, 2 * size(rate, 2) * count(released))], &
       &                                         [2, size(rate, 2), size(coordinate_names)])
  if (designed) then
     omega = continuous_manifold(time=interval(0.0_dp, T_final), &
          &                      space=region('naca0012_in_box', parameters=['r    ', 'theta']), &
          &                      design=[(parameter(trim(coordinate_names(k)), coordinate_start(k)), &
          &                               k = 1, size(coordinate_names))])
     omega_h = omega % discretize(time=points(num_instants), space=control_points(patch), &
          &                       design=expansion(order=0))
     if (shaped) d = [(omega % coordinate(trim(names(k))), k = 1, size(names))]
  else
     omega   = continuous_manifold(time=interval(0.0_dp, T_final), &
          &                        space=region('naca0012_in_box', parameters=['r    ', 'theta']))
     omega_h = omega % discretize(time=points(num_instants), space=control_points(patch))
  end if
  if (shaped) then
     ! the wall's control points around the section, each with the
     ! design coordinates that move it and its rate along each; the tail
     ! with none
     if (this_image() == 1) then
        print '(a)', 'the wall''s control points               x               y   k  rate'
        joined = joined_points([patch])
        do ip = 1, patch % axis(2) % num_functions() - 1
           moved = pack([(k, k = 1, size(names))], rate(2, joined(ip, 1), :) /= 0.0_dp)
           print '(25x, 2es16.7, *(i4, f6.2))', patch % point(:, ip), &
                & (moved(k), rate(2, joined(ip, 1), moved(k)), k = 1, size(moved))
           call link % begin('wall')
           call link % put('x', patch % point(1, ip))
           call link % put('y', patch % point(2, ip))
           call link % put('coordinates', moved)
           call link % put('rates', rate(2, joined(ip, 1), moved))
           call link % send()
        end do
     end if
  end if
  t       = omega % coordinate('t')
  x       = omega % coordinate('x')
  y       = omega % coordinate('y')
  r       = omega % coordinate('r')
  theta   = omega % coordinate('theta')
  initial = omega % boundary(t, 0.0_dp)

  ! the section's parameters, each the constant of the setup or the
  ! coordinate of the design; the mass m = mass_ratio pi rho b^2, the
  ! static moment S = x_alpha b m, the inertia I = r_alpha2 b^2 m, the
  ! pitch frequency omega_alpha = U / (b reduced_speed), the springs
  ! K_alpha = I omega_alpha^2 and K_h = m (frequency_ratio omega_alpha)^2,
  ! and the dampers, each a field of omega
  do j = 1, size(section_names)
     if (released(j)) then
        section_parameter(j) = omega % coordinate(trim(section_names(j)))
     else
        section_parameter(j) = continuous_field(omega, [section_value(j)])
     end if
  end do
  section_mass    = (pi * rho_inf * b**2) * section_parameter(1)
  static_moment   = (x_alpha * b) * section_mass
  inertia         = (r_alpha2 * b**2) * section_mass
  frequency_alpha = (U_inf / b) / section_parameter(3)
  spring_alpha    = inertia * frequency_alpha**2
  spring_h        = section_mass * (section_parameter(2) * frequency_alpha)**2
  damper_h        = 2.0_dp * section_parameter(4) * section_mass * section_parameter(2) * frequency_alpha
  damper_alpha    = 2.0_dp * section_parameter(5) * inertia * frequency_alpha

  ! the air's density, velocity and pressure on omega_fluid, and the
  ! section's plunge and pitch, its lift and its moment, on omega_solid
  rho    = omega % unknown('rho')
  u      = omega % unknown('u')
  v      = omega % unknown('v')
  p      = omega % unknown('p')
  h      = omega % unknown('h', [t])
  alpha  = omega % unknown('alpha', [t])
  lift   = omega % unknown('lift', [t])
  moment = omega % unknown('moment', [t])
  ! with the section's area in the objective or in a law, the region's
  ! area, an unknown of time alone
  if (enclosing) region_area = omega % unknown('region_area', [t])
  ! with the air viscous, the pitch rate times the cosine and the sine of
  ! the pitch, of which the velocity of the wall is linear
  if (viscous) then
     a_c = omega % unknown('a_c', [t])
     a_s = omega % unknown('a_s', [t])
  end if
  ! with a motion pinned, the reaction of its pin, an unknown of time
  ! alone: the drive's force along h, or its moment along alpha
  if (pinned(1)) reaction(1) = omega % unknown('plunge_reaction', [t])
  if (pinned(2)) reaction(2) = omega % unknown('pitch_reaction', [t])

  ! the velocity of the air past the frame, in the frame's axes
  ca = cos(alpha)
  sa = sin(alpha)
  c1 = ca*u - sa*v - sa*h % derivative([t]) - alpha % derivative([t])*y
  c2 = sa*u + ca*v + ca*h % derivative([t]) + alpha % derivative([t])*x

  ! the laws of the air
  q1         = rho*c1
  q2         = rho*c2
  du         = u % derivative([t]) + c1*u % derivative([x]) + c2*u % derivative([y])
  dv         = v % derivative([t]) + c1*v % derivative([x]) + c2*v % derivative([y])
  mass       = rho % derivative([t]) + q1 % derivative([x]) + q2 % derivative([y]) &
       &     - eps*(rho % derivative([x, x]) + rho % derivative([y, y]))
  momentum_x = rho*du + ca*p % derivative([x]) + sa*p % derivative([y]) &
       &     - eps*(u % derivative([x, x]) + u % derivative([y, y]))
  momentum_y = rho*dv - sa*p % derivative([x]) + ca*p % derivative([y]) &
       &     - eps*(v % derivative([x, x]) + v % derivative([y, y]))
  e1         = gamma*p*c1
  e2         = gamma*p*c2
  pressure   = p % derivative([t]) + e1 % derivative([x]) + e2 % derivative([y]) &
       &     - (gamma - 1.0_dp)*(c1*p % derivative([x]) + c2*p % derivative([y])) &
       &     - eps*(p % derivative([x, x]) + p % derivative([y, y]))

  ! with the air viscous: the gradient of the velocity along the axes X
  ! and Y of the stream, d/dX = ca d/dx + sa d/dy and d/dY = -sa d/dx
  ! + ca d/dy; the viscous stress tau; its rows along x and y, the
  ! divergence in flux form; and in the pressure law the dissipation
  ! and the divergence of the heat flux (heat_x, heat_y), gamma mu / Pr
  ! times the gradient of p / rho, the gas constant times the
  ! temperature. The flux is a product, so that the flux form takes
  ! one derivative off it, not the two of a derivative of a derivative
  ! (flux_form, operation_expression).
  if (viscous) then
     u_X         = ca*u % derivative([x]) + sa*u % derivative([y])
     u_Y         = -sa*u % derivative([x]) + ca*u % derivative([y])
     v_X         = ca*v % derivative([x]) + sa*v % derivative([y])
     v_Y         = -sa*v % derivative([x]) + ca*v % derivative([y])
     divergence  = u_X + v_Y
     tau_XX      = mu_air*(2.0_dp*u_X - (2.0_dp / 3.0_dp)*divergence)
     tau_XY      = mu_air*(u_Y + v_X)
     tau_YY      = mu_air*(2.0_dp*v_Y - (2.0_dp / 3.0_dp)*divergence)
     dissipation = tau_XX*u_X + tau_XY*(u_Y + v_X) + tau_YY*v_Y
     tau_1x      = ca*tau_XX - sa*tau_XY
     tau_1y      = sa*tau_XX + ca*tau_XY
     tau_2x      = ca*tau_XY - sa*tau_YY
     tau_2y      = sa*tau_XY + ca*tau_YY
     temperature = p / rho
     heat_x      = (gamma*mu_air / prandtl)*temperature % derivative([x])
     heat_y      = (gamma*mu_air / prandtl)*temperature % derivative([y])
     momentum_x  = momentum_x - tau_1x % derivative([x]) - tau_1y % derivative([y])
     momentum_y  = momentum_y - tau_2x % derivative([x]) - tau_2y % derivative([y])
     pressure    = pressure - (gamma - 1.0_dp)*dissipation - heat_x % derivative([x]) - heat_y % derivative([y])
  end if

  ! the laws of the section, and the lift and the moment, the air's
  ! virtual work on the rise and on the turn of the section
  plunge     = section_mass*h % derivative([t, t]) + static_moment*alpha % derivative([t, t]) &
       &     + damper_h*h % derivative([t]) + spring_h*h + lift
  pitch      = static_moment*h % derivative([t, t]) + inertia*alpha % derivative([t, t]) &
       &     + damper_alpha*alpha % derivative([t]) + spring_alpha*alpha - moment
  ! a pinned motion's law less the reaction of its pin
  if (pinned(1)) plunge = plunge - reaction(1)
  if (pinned(2)) pitch  = pitch - reaction(2)
  phi        = exp(-((x - 0.2_dp) / 2.5_dp)**8 - (y / 2.5_dp)**8)
  zero       = continuous_field(omega, [0.0_dp])
  one        = continuous_field(omega, [1.0_dp])
  lift_law   = lift - integral(virtual_work(zero, phi), over=omega % space())
  moment_law = moment + integral(virtual_work(phi*(sa*x - ca*y), phi*(ca*x + sa*y)), over=omega % space())

  ! the residuals: the laws on omega, the data at t = 0, the stream on
  ! the box, the curve r = 1. With the air viscous, the laws of a_c and
  ! a_s, and no slip on the wall, the curve r = 0: the air's velocity is
  ! the wall's, (a_c y - a_s x, -h_t - a_c x - a_s y) in the axes of the
  ! stream
  laws = [mass, momentum_x, momentum_y, pressure, plunge, pitch, lift_law, moment_law]
  if (enclosing) laws = [laws, region_area - integral(one, over=omega % space())]
  if (viscous) laws = [laws, a_c - alpha % derivative([t])*ca, a_s - alpha % derivative([t])*sa]
  ! the pins of the pinned motions: the acceleration of h_0 + A sin(2 pi
  ! f t), and of alpha_0 + A sin(2 pi f t)
  if (pinned(1)) laws = [laws, h % derivative([t, t]) &
       &                     + (2.0_dp*pi*frequency(1))**2 * amplitude(1) * sin(2.0_dp*pi*frequency(1)*t)]
  if (pinned(2)) laws = [laws, alpha % derivative([t, t]) &
       &                     + (2.0_dp*pi*frequency(2))**2 * amplitude(2) * sin(2.0_dp*pi*frequency(2)*t)]
  r_omega = continuous_residual(omega, laws)
  ! the data at t = 0: the stream, and the section at h_0 and alpha_0,
  ! at rest or at the rate of its prescribed motion
  r_0     = continuous_residual(initial, [rho - rho_inf, u - U_inf, v, p - p_inf, h - h_0, &
       &                                  h % derivative([t]) - 2.0_dp*pi*frequency(1)*amplitude(1), &
       &                                  alpha - alpha_0, &
       &                                  alpha % derivative([t]) - 2.0_dp*pi*frequency(2)*amplitude(2)])
  r_box   = continuous_residual(omega % submanifold([r], [1.0_dp]), [rho - rho_inf, u - U_inf, v, p - p_inf])

  ! the Lagrangian, each residual paired with its multiplier
  lambda     = r_omega % multiplier('lambda', [t, x, y])
  lambda_0   = r_0 % multiplier('lambda_0', [x, y])
  lambda_box = r_box % multiplier('lambda_box', [t, theta])
  Lagrangian = lambda*r_omega + lambda_0*r_0 + lambda_box*r_box
  if (viscous) then
     omega_airfoil  = omega % submanifold([r], [0.0_dp])
     r_airfoil      = continuous_residual(omega_airfoil, [u - a_c*y + a_s*x, v + h % derivative([t]) + a_c*x + a_s*y])
     lambda_airfoil = r_airfoil % multiplier('lambda_airfoil', [t, theta])
     Lagrangian     = Lagrangian + lambda_airfoil*r_airfoil
  end if

  ! the quantities over the window [t_w, T], each the integral over omega
  ! of an unknown of time alone times window = (1 - phi) (1 - H(t_w -
  ! t)) / area_phi, 0 at t_w itself, or a mean, times w = window / (T -
  ! t_w). w has the
  ! integral kappa over omega, 1 less the quadrature's error of 1 - phi.
  ! So each integral is kappa times the quantity, and a law Q - B is the
  ! integral of kappa (Q - B), of the same sign.
  ! The section's area is the box's less the region's.
  ! The power of the dampers, and of the drives of the pinned motions.
  window       = (1.0_dp - phi) * (1.0_dp - heaviside(t_w - t)) / area_phi
  w            = window / (T_final - t_w)
  integrand(1) = alpha**2 * window
  integrand(2) = h**2 * window
  integrand(3) = lift * w
  integrand(4) = moment * w
  if (enclosing) integrand(5) = (box_area - region_area) * w
  integrand(6) = (damper_h*h % derivative([t])**2 + damper_alpha*alpha % derivative([t])**2) * w
  drive        = [zero, zero]
  if (pinned(1)) drive(1) = reaction(1)*h % derivative([t])
  if (pinned(2)) drive(2) = reaction(2)*alpha % derivative([t])
  integrand(7) = (drive(1) + drive(2)) * w

  ! with a design: the objective J, the quantity or less the quantity;
  ! with the shape the design, the bounds of the wall's coordinates, each
  ! paired with its multiplier mu >= 0
  if (designed) then
     q = findloc(quantities, setup % word('objective'), dim=1)
     if (setup % word('sense') == 'least') then
        response = integral(integrand(q), over=omega)
     else
        response = integral((-1.0_dp) * integrand(q), over=omega)
     end if
     Lagrangian = response + Lagrangian
     if (shaped) then
        bound      = continuous_residual(omega % design(), [(d(k) - beta(k), k = 1, size(d)), &
             &                                              (-beta(k) - d(k), k = 1, size(d))], inequality=.true.)
        mu         = bound % multiplier('mu')
        Lagrangian = Lagrangian + mu*bound
     end if
     ! with shape_design=rate, each of the wall's coordinates pinned at
     ! d = 0, paired with pi_shape
     if (shape_pinned) then
        law        = continuous_residual(omega % design(), d)
        mu_law     = law % multiplier('pi_shape')
        Lagrangian = Lagrangian + mu_law*law
     end if
     ! each law the setup states, Q - B <= 0 at most B and B - Q <= 0 at
     ! least B, paired with its multiplier mu_<quantity> >= 0
     do q = 1, size(quantities)
        select case (law_kind(q))
        case ('at_most')
           limits = [integral(integrand(q) - most(q) * w, over=omega)]
        case ('at_least')
           limits = [integral(least(q) * w - integrand(q), over=omega)]
        case ('within')
           limits = [integral(integrand(q) - most(q) * w, over=omega), integral(least(q) * w - integrand(q), over=omega)]
        case default
           cycle
        end select
        law        = continuous_residual(omega % design(), limits, inequality=.true.)
        mu_law     = law % multiplier('mu_' // trim(quantities(q)))
        Lagrangian = Lagrangian + mu_law*law
     end do
     ! each parameter of the section that is a coordinate of the design:
     ! with rate, its pin p - v = 0 at the setup's value, paired with
     ! pi_<parameter>, minus the rate of J along it; free, at least
     ! <parameter>_least and at most <parameter>_most where that is above
     ! it, paired with mu_<parameter> >= 0
     do j = 1, size(section_names)
        select case (section_pin(j))
        case ('rate')
           law        = continuous_residual(omega % design(), [section_parameter(j) - section_value(j)])
           mu_law     = law % multiplier('pi_' // trim(section_names(j)))
           Lagrangian = Lagrangian + mu_law*law
        case ('free')
           limits = [section_least(j) - section_parameter(j)]
           if (section_most(j) > section_least(j)) limits = [limits, section_parameter(j) - section_most(j)]
           law        = continuous_residual(omega % design(), limits, inequality=.true.)
           mu_law     = law % multiplier('mu_' // trim(section_names(j)))
           Lagrangian = Lagrangian + mu_law*law
        end select
     end do
     ! with an elastic section and the shape the design, the laws that
     ! leave its net defined, paired with their multiplier mu_net >= 0
     if (structural .and. shaped) then
        call section_net_laws(patch, rate, d, laws, net_at, net_kind, net_least, net_slope)
        if (size(laws) > 0) then
           law        = continuous_residual(omega % design(), laws, inequality=.true.)
           mu_law     = law % multiplier('mu_net')
           Lagrangian = Lagrangian + mu_law*law
        end if
     end if
  end if

  ! the discrete Lagrangian and its minimizer; with the shape the
  ! design, the method's points move with it
  if (shaped) then
     L_h = Lagrangian % discretize(omega_h, time=chain([(dirk(3), k = 1, num_instants)], &
          &                        from=[(k, k = 1, num_instants)]), space=isogeometric([patch], point_rate=rate))
  else
     L_h = Lagrangian % discretize(omega_h, time=chain([(dirk(3), k = 1, num_instants)], &
          &                        from=[(k, k = 1, num_instants)]), space=isogeometric(patch))
  end if
  M_h = discrete_minimizer(L_h, newton(elimination(dense_direct(equilibrated=.true., block_triangular=.true.)), &
       &                               chord=.true.), design_iterations=design_most)

  ! the stream everywhere and the section at alpha_0, the estimate, a
  ! value for each unknown in the order of its declaration
  start = [rho_inf, U_inf, 0.0_dp, p_inf, 0.0_dp, alpha_0, 0.0_dp, 0.0_dp]
  if (enclosing) start = [start, box_area]
  if (viscous) start = [start, 0.0_dp, 0.0_dp]
  start = [start, spread(0.0_dp, 1, count(pinned))]
  rest     = continuous_field(omega, start)
  estimate = rest % discretize(omega_h)
  if (this_image() == 1) call set_verbosity(1)
  call L_h % minimize(estimate, solution, by=M_h, converged=converged)

  ! with a design: J and the design found; with the shape the design,
  ! the patch moved to it for the drawing
  if (designed) then
     functional = response % at(solution)
     allocate(values(1))
     call functional % values(values)
     if (shaped) d_h = solution % fields(names)
     if (shape_pinned) pi_h = solution % fields(['pi_shape'])
     if (this_image() == 1) then
        q = findloc(quantities, setup % word('objective'), dim=1)
        if (setup % word('sense') == 'least') then
           print '(a, es16.8)', 'J, the ' // spoken(quantities(q)) // ' = ', values(1)
        else
           print '(a, es16.8)', 'J, less the ' // spoken(quantities(q)) // ' = ', values(1)
        end if
        ! with shape_design=rate, the rate of J along each coordinate, 0 - pi
        if (shape_pinned) then
           print '(a)', '  k  coordinate     chord station           bound           found       rate of J'
           do k = 1, size(names)
              print '(i3, 2x, a12, f16.6, 3es16.7)', k, names(k), chord(k), beta(k), d_h % value(1, k), &
                   & 0.0_dp - pi_h % value(1, k)
           end do
        else if (shaped) then
           print '(a)', '  k  coordinate     chord station           bound           found'
           do k = 1, size(names)
              print '(i3, 2x, a12, f16.6, 2es16.7)', k, names(k), chord(k), beta(k), d_h % value(1, k)
           end do
        end if
        call link % begin('response')
        call link % put('J', values(1))
        call link % put('objective', trim(quantities(q)))
        call link % put('sense', setup % word('sense'))
        call link % put('ended', trim(merge('stationary   ', 'most_iterates', converged)))
        call link % send()
        do k = 1, size(names)
           call link % begin('design')
           call link % put('k', k)
           call link % put('name', trim(names(k)))
           call link % put('chord', chord(k))
           call link % put('bound', beta(k))
           call link % put('found', d_h % value(1, k))
           if (shape_pinned) call link % put('rate', 0.0_dp - pi_h % value(1, k))
           call link % send()
        end do
     end if
     ! each parameter of the section that is a coordinate of the design:
     ! its value found, and the multiplier of its pin, or of its bounds
     if (any(released)) call send_section_design()
  end if
  if (shaped) then
     joined = joined_points([patch])
     do ip = 1, patch % num_points()
        patch % point(:, ip) = patch % point(:, ip) &
             & + matmul(rate(:, joined(ip, 1), 1:size(names)), [(d_h % value(1, k), k = 1, size(names))])
     end do
     ! with an elastic section, the laws of its net at the design found,
     ! and the rate of J along f
     if (structural) then
        if (size(laws) > 0) then
           n_around  = patch % axis(2) % num_functions()
           net_found = section_net_values(patch % point(:, 1:n_around), net_at, net_kind)
           mu_h      = solution % fields(['mu_net'])
           if (this_image() == 1) then
              print '(a)', 'the section''s net at the design: point  law           found           least              mu'
              do k = 1, size(net_at)
                 print '(33x, i5, 2x, a4, 3es16.7)', net_at(k), net_kind(k), net_found(k), net_least(k), &
                      & mu_h % value(1, k)
                 call link % begin('net')
                 call link % put('point', net_at(k))
                 call link % put('law', trim(net_kind(k)))
                 call link % put('found', net_found(k))
                 call link % put('least', net_least(k))
                 call link % put('mu', mu_h % value(1, k))
                 call link % send()
              end do
              print '(a, es16.7)', 'the rate of J along net_fraction, the sum of mu_net times the rate of each &
                   &least:', sum([(mu_h % value(1, k) * net_slope(k), k = 1, size(net_at))])
           end if
        end if
     end if
  end if

  ! the motion of the section and the air's load on it; the steady lift
  ! of thin airfoil theory at alpha_0, 2 pi alpha_0 rho U^2 b, divided
  ! by the factor sqrt(1 - Mach^2) of Prandtl and Glauert, for scale
  h_h      = solution % fields(['h'])
  alpha_h  = solution % fields(['alpha'])
  lift_h   = solution % fields(['lift'])
  moment_h = solution % fields(['moment'])
  if (pinned(1)) reaction_h(1) = solution % fields(['plunge_reaction'])
  if (pinned(2)) reaction_h(2) = solution % fields(['pitch_reaction'])
  if (this_image() == 1) then
     print '(a, f6.3, a, i0, a, i0, a, f6.3, a, es12.4)', 'Mach ', mach, ', spans ', spans_around, ' x ', &
          & spans_out, ' a quarter, eps ', eps, ', steady lift ', &
          & 2.0_dp * pi * alpha_0 * rho_inf * U_inf**2 * b / sqrt(1.0_dp - mach**2)
     print '(a)', '       t               h     alpha (deg)            lift          moment'
     do k = 1, num_instants
        at = omega_h % point_of(k, 1)
        print '(f8.3, 4es16.7)', h_h % instant(at), h_h % value(at, 1), alpha_h % value(at, 1) * 180.0_dp / pi, &
             & lift_h % value(at, 1), moment_h % value(at, 1)
     end do
     call link % begin('summary')
     call link % put('mach', mach)
     call link % put('spans_around', spans_around)
     call link % put('spans_out', spans_out)
     call link % put('eps', eps)
     call link % put('steady_lift', 2.0_dp * pi * alpha_0 * rho_inf * U_inf**2 * b / sqrt(1.0_dp - mach**2))
     call link % send()
     do k = 1, num_instants
        at = omega_h % point_of(k, 1)
        call link % begin('instant')
        call link % put('t', h_h % instant(at))
        call link % put('h', h_h % value(at, 1))
        call link % put('alpha_deg', alpha_h % value(at, 1) * 180.0_dp / pi)
        call link % put('lift', lift_h % value(at, 1))
        call link % put('moment', moment_h % value(at, 1))
        if (pinned(1)) call link % put('plunge_reaction', reaction_h(1) % value(at, 1))
        if (pinned(2)) call link % put('pitch_reaction', reaction_h(2) % value(at, 1))
        call link % send()
     end do
     ! with a motion pinned, the reaction of its pin, the force of its
     ! drive along h and its moment along alpha
     if (any(pinned)) then
        print '(a)', '       t  plunge reaction   pitch reaction'
        do k = 1, num_instants
           at     = omega_h % point_of(k, 1)
           column = ''
           if (pinned(1)) write(column(1:17), '(es17.7)') reaction_h(1) % value(at, 1)
           if (pinned(2)) write(column(18:34), '(es17.7)') reaction_h(2) % value(at, 1)
           print '(f8.3, a)', h_h % instant(at), column
        end do
     end if
  end if

  ! each quantity at the solution, its integral over kappa; each side
  ! of its law, the bound B and c = Q - B or B - Q, and with a design
  ! the side's multiplier. The section's area is the box's less the
  ! integral of 1 over T, the region's area.
  if (.not. allocated(values)) allocate(values(1))
  measured   = integral(w, over=omega)
  functional = measured % at(solution)
  call functional % values(values)
  kappa = values(1)
  if (this_image() == 1) then
     print '(a, es16.8)', 'kappa, the integral of w by the rule = ', kappa
     print '(a)', '  quantity                    value  law                 bound               c              mu'
  end if
  do q = 1, size(quantities)
     if (q == 5) then
        measured = integral(one / T_final, over=omega)
     else
        measured = integral(integrand(q), over=omega)
     end if
     functional = measured % at(solution)
     call functional % values(values)
     found = values(1) / kappa
     if (q == 5) found = box_area - values(1)
     select case (law_kind(q))
     case ('at_most')
        sides = [character(len=8) :: 'at_most']
     case ('at_least')
        sides = [character(len=8) :: 'at_least']
     case ('within')
        sides = [character(len=8) :: 'at_most', 'at_least']
     case default
        sides = [character(len=8) ::]
     end select
     ! the multipliers of the law's sides, in the order of its limits
     if (designed .and. size(sides) > 0) mu_h = solution % fields(['mu_' // trim(quantities(q))])
     if (this_image() /= 1) cycle
     call link % begin('quantity')
     call link % put('name', trim(quantities(q)))
     call link % put('value', found)
     call link % put('law', trim(law_kind(q)))
     if (size(sides) == 0) print '(2x, a15, es16.7, 2x, a8)', quantities(q), found, law_kind(q)
     do k = 1, size(sides)
        if (sides(k) == 'at_most') then
           side_bound = most(q)
           side_value = found - most(q)
        else
           side_bound = least(q)
           side_value = least(q) - found
        end if
        call link % put(trim(merge('most ', 'least', sides(k) == 'at_most')), side_bound)
        if (designed) call link % put('mu_' // trim(merge('most ', 'least', sides(k) == 'at_most')), mu_h % value(1, k))
        if (k == 1 .and. designed) then
           print '(2x, a15, es16.7, 2x, a8, 3es16.7)', quantities(q), found, sides(k), side_bound, side_value, mu_h % value(1, k)
        else if (k == 1) then
           print '(2x, a15, es16.7, 2x, a8, 2es16.7)', quantities(q), found, sides(k), side_bound, side_value
        else if (designed) then
           print '(35x, a8, 3es16.7)', sides(k), side_bound, side_value, mu_h % value(1, k)
        else
           print '(35x, a8, 2es16.7)', sides(k), side_bound, side_value
        end if
     end do
     call link % send()
  end do

  ! with structure = elastic, the section as an elastic solid at the
  ! last instant
  if (structural) call elastic_section()

  if (this_image() == 1) then
     call draw(solution % fields([character(len=3) :: 'rho', 'u', 'v', 'p']), 'pitching_plunging_airfoil')
     call link % close()
  end if

contains

  !===================================================================!
  ! Prints and records each parameter of the section that is a
  ! coordinate of the design: its value given and found; pinned (rate),
  ! the multiplier pi of its pin and the rate of J along it, -pi; free,
  ! the multipliers mu of its bounds, at least and at most.
  !===================================================================!

  subroutine send_section_design()

    type(discrete_field) :: found_h, pin_h
    integer              :: j, n
    real(dp)             :: multiplier(2)

    found_h = solution % fields(pack(section_names, released))
    if (this_image() == 1) print '(a)', '  parameter                  given           found              pi       rate of J'
    n = 0
    do j = 1, size(section_names)
       if (.not. released(j)) cycle
       n = n + 1
       if (section_pin(j) == 'rate') then
          pin_h = solution % fields(['pi_' // trim(section_names(j))])
       else
          pin_h = solution % fields(['mu_' // trim(section_names(j))])
       end if
       if (this_image() /= 1) cycle
       call link % begin('section_design')
       call link % put('name', trim(section_names(j)))
       call link % put('design', trim(section_pin(j)))
       call link % put('given', section_value(j))
       call link % put('found', found_h % value(1, n))
       if (section_pin(j) == 'rate') then
          ! the rate 0 - pi, so that a rate of zero has no sign
          print '(2x, a15, 4es16.7)', section_names(j), section_value(j), found_h % value(1, n), &
               & pin_h % value(1, 1), 0.0_dp - pin_h % value(1, 1)
          call link % put('pi', pin_h % value(1, 1))
          call link % put('rate', 0.0_dp - pin_h % value(1, 1))
       else
          multiplier = 0.0_dp
          multiplier(1) = pin_h % value(1, 1)
          if (section_most(j) > section_least(j)) multiplier(2) = pin_h % value(1, 2)
          print '(2x, a15, 2es16.7, a, 2es16.7)', section_names(j), section_value(j), found_h % value(1, n), &
               & '  mu least, most', multiplier
          call link % put('mu_least', multiplier(1))
          if (section_most(j) > section_least(j)) call link % put('mu_most', multiplier(2))
       end if
       call link % send()
    end do

  end subroutine send_section_design

  !===================================================================!
  ! Solves the section as an elastic solid in plane stress at the last
  ! instant, clamped at the spar and loaded by the air's pressure less
  ! the stream's on the wall. Prints and records the displacement of
  ! the tail and of the nose, the root mean square of the von Mises
  ! stress, and the lift of the pressure beside the march's.
  !===================================================================!

  subroutine elastic_section()

    type(continuous_manifold) :: omega_s, spar, surface_s
    type(discrete_manifold)   :: omega_sh
    type(continuous_field)    :: t_s, x_s, y_s, s_s, theta_s, xi, eta, s_xx, s_yy, s_xy, n(3), gauge, rest_s
    type(continuous_field)    :: mises, unit, measured_s
    type(continuous_residual) :: r_s
    type(discrete_residual)   :: R_sh
    type(discrete_minimizer)  :: M_sh
    type(discrete_field)      :: estimate_s, solution_s, p_h, xi_h, eta_h, functional_s
    type(spline_patch)        :: solid
    type(knot_vector)         :: inward
    real(dp), allocatable     :: coefficient(:), g_in(:), g_around(:), point(:,:), result(:)
    integer , allocatable     :: joined_flow(:,:), joined_solid(:,:)
    real(dp)                  :: angle, alpha_K, lift_march, lift_pressure, area, rms, stiffness, shear
    real(dp)                  :: tail(2), nose(2)
    integer                   :: i, j, n_in, n_around, last, at_K, tail_at, nose_at

    last       = num_instants
    at_K       = omega_h % point_of(last, 1)
    alpha_K    = alpha_h % value(at_K, 1)
    lift_march = lift_h % value(at_K, 1)

    ! the gauge pressure's coefficients at the wall's points, the first
    ! line of the flow patch's net, at the last instant, and its lift
    p_h         = solution % fields(['p'])
    joined_flow = joined_points([patch])
    n_around    = patch % axis(2) % num_functions()
    allocate(coefficient(0:n_around - 1))
    do j = 1, n_around
       coefficient(j - 1) = p_h % value(omega_h % point_of(last, joined_flow(j, 1)), 1) - p_inf
    end do
    lift_pressure = pressure_lift(coefficient, alpha_K)

    ! the solid's patch, from the spar out to the wall along s and the
    ! flow's theta around. The spar's point j is at the polar angle of
    ! the wall's point j, so that each line of the net is on a ray from
    ! the elastic axis.
    inward = knot_vector(degree, [spread(0.0_dp, 1, degree + 1), [(real(i, dp) / spans_in, i = 1, spans_in - 1)], &
         &               spread(1.0_dp, 1, degree + 1)])
    g_in = inward % greville()
    n_in = size(g_in)
    allocate(point(2, n_in * n_around))
    do i = 1, n_in
       do j = 1, n_around
          angle = atan2(patch % point(2, j), patch % point(1, j))
          point(:, (i - 1) * n_around + j) = (1.0_dp - g_in(i)) * spar_radius * [cos(angle), sin(angle)] &
               &                           + g_in(i) * patch % point(:, j)
       end do
    end do
    solid = spline_patch([inward, patch % axis(2)], point, closed=[.false., .true.])
    call check_section_net(solid)

    ! the laws of the solid, the clamp at the spar and the load on the
    ! wall
    omega_s   = continuous_manifold(time=interval(0.0_dp, 1.0_dp), &
         &                          space=region('section', parameters=['s    ', 'theta']))
    omega_sh  = omega_s % discretize(time=points(2), space=control_points(solid))
    t_s       = omega_s % coordinate('t')
    x_s       = omega_s % coordinate('x')
    y_s       = omega_s % coordinate('y')
    s_s       = omega_s % coordinate('s')
    theta_s   = omega_s % coordinate('theta')
    xi        = omega_s % unknown('xi')
    eta       = omega_s % unknown('eta')
    stiffness = young_modulus / (1.0_dp - poisson_ratio**2)
    shear     = young_modulus / (2.0_dp * (1.0_dp + poisson_ratio))
    s_xx      = stiffness * (xi % derivative([x_s]) + poisson_ratio * eta % derivative([y_s]))
    s_yy      = stiffness * (eta % derivative([y_s]) + poisson_ratio * xi % derivative([x_s]))
    s_xy      = shear * (xi % derivative([y_s]) + eta % derivative([x_s]))
    surface_s = omega_s % submanifold([s_s], [1.0_dp])
    spar      = omega_s % submanifold([s_s], [0.0_dp])
    n         = surface_s % normal()
    gauge     = spline_of(theta_s, patch % axis(2), coefficient)
    r_s = continuous_residual(omega_s, [s_xx % derivative([x_s]) + s_xy % derivative([y_s]), &
         &                              s_xy % derivative([x_s]) + s_yy % derivative([y_s])]) &
         & + continuous_residual(surface_s, [s_xx*n(1) + s_xy*n(2) + gauge*n(1), s_xy*n(1) + s_yy*n(2) + gauge*n(2)]) &
         & + continuous_residual(spar, [xi, eta])
    rest_s     = continuous_field(omega_s, [0.0_dp, 0.0_dp])
    estimate_s = rest_s % discretize(omega_sh)
    ! the rows solved directly, as the air's; the default minimizer,
    ! Newton over GMRES, prints the same lift, displacement and stress
    ! at 16 spans a side, its GMRES converging in 13 to 27 cycles a step
    R_sh       = r_s % discretize(omega_sh, time=chain([dirk(2), dirk(2)], from=[1, 2]), space=isogeometric(solid))
    M_sh       = discrete_minimizer(R_sh, newton(dense_direct(equilibrated=.true., block_triangular=.true.)))
    call R_sh % minimize(estimate_s, solution_s, by=M_sh)

    ! the displacement of the tail, theta = 3/8, and of the nose,
    ! theta = 7/8, corners of the wall, whose points the spline takes
    joined_solid = joined_points([solid])
    g_around     = patch % axis(2) % greville()
    tail_at      = omega_sh % point_of(2, joined_solid((n_in - 1) * n_around + minloc(abs(g_around - 0.375_dp), 1), 1))
    nose_at      = omega_sh % point_of(2, joined_solid((n_in - 1) * n_around + minloc(abs(g_around - 0.875_dp), 1), 1))
    xi_h         = solution_s % fields(['xi'])
    eta_h        = solution_s % fields(['eta'])
    tail         = [xi_h % value(tail_at, 1), eta_h % value(tail_at, 1)]
    nose         = [xi_h % value(nose_at, 1), eta_h % value(nose_at, 1)]

    ! the root mean square of the von Mises stress over the section
    allocate(result(1))
    mises        = s_xx**2 - s_xx*s_yy + s_yy**2 + 3.0_dp*s_xy**2
    measured_s   = integral(mises, over=omega_s % boundary(t_s, 1.0_dp))
    functional_s = measured_s % at(solution_s)
    call functional_s % values(result)
    rms          = result(1)
    unit         = continuous_field(omega_s, [1.0_dp])
    measured_s   = integral(unit, over=omega_s % boundary(t_s, 1.0_dp))
    functional_s = measured_s % at(solution_s)
    call functional_s % values(result)
    area         = result(1)
    rms          = sqrt(rms / area)

    if (this_image() /= 1) return
    print '(a, f8.4, a, i0, a, es12.4, a, f6.3)', 'the section, elastic: spar radius ', spar_radius, &
         & ', spans in ', spans_in, ', E ', young_modulus, ', nu ', poisson_ratio
    print '(a, f8.3, 2es16.7)', 'the lift at t, of the march and of the pressure ', h_h % instant(at_K), &
         & lift_march, lift_pressure
    print '(a, 2es16.7)', 'the displacement of the tail ', tail
    print '(a, 2es16.7)', 'the displacement of the nose ', nose
    print '(a, es16.7, a, es16.7)', 'the root mean square of the von Mises stress ', rms, ' over the area ', area
    call link % begin('structure')
    call link % put('t', h_h % instant(at_K))
    call link % put('spar_radius', spar_radius)
    call link % put('lift_march', lift_march)
    call link % put('lift_pressure', lift_pressure)
    call link % put('tail_xi', tail(1))
    call link % put('tail_eta', tail(2))
    call link % put('nose_xi', nose(1))
    call link % put('nose_eta', nose(2))
    call link % put('mises_rms', rms)
    call link % put('area', area)
    call link % send()

  end subroutine elastic_section

  !===================================================================!
  ! Returns the spline sum_j c_j N_j of a knot vector as a field of the
  ! coordinate z. On each span the Taylor expansion of its polynomial
  ! about the span's middle, of the degree of the knots, is exact. Two
  ! steps select each span.
  !===================================================================!

  function spline_of(z, knots, c) result(f)

    type(continuous_field), intent(in) :: z
    type(knot_vector)     , intent(in) :: knots
    real(dp)              , intent(in) :: c(0:)
    type(continuous_field)             :: f

    type(continuous_field) :: piece
    real(dp), allocatable  :: jets(:,:)
    real(dp)               :: middle, term
    integer                :: k, i, j, m, q, factorial

    q = knots % degree
    f = 0.0_dp * z
    do k = 1, knots % num_spans()
       i      = knots % span_knot(k)
       middle = (knots % knot(i) + knots % knot(i + 1)) / 2.0_dp
       ! jets(m + 1, j + 1), the derivative m of N_(i-q+j) at the middle
       jets   = knots % basis_jets(i, middle, q)
       piece  = 0.0_dp * z
       factorial = 1
       do m = 0, q
          if (m > 0) factorial = factorial * m
          term = 0.0_dp
          do j = 0, q
             term = term + c(i - q + j) * jets(m + 1, j + 1)
          end do
          if (m == 0) then
             piece = piece + term
          else
             piece = piece + (term / factorial) * (z - middle)**m
          end if
       end do
       f = f + (heaviside(z - knots % knot(i)) - heaviside(z - knots % knot(i + 1))) * piece
    end do

  end function spline_of

  !===================================================================!
  ! Returns the lift of a gauge pressure sum_j c_j N_j(theta) on the
  ! wall, W(theta) = sum_j W_j N_j(theta):
  !
  !      L = integral of (p - p_inf) (sin a y' + cos a x') dtheta
  !
  ! The wall runs about the section counterclockwise, so that its
  ! outward normal times ds is (y', -x') dtheta, and the integrand is
  ! -(p - p_inf) n . (-sin a, cos a) ds. Gauss's rule of three points
  ! on each span is exact for it.
  !===================================================================!

  real(dp) function pressure_lift(c, a) result(total)

    real(dp), intent(in) :: c(0:), a

    real(dp), parameter   :: node(3) = [-sqrt(0.6_dp), 0.0_dp, sqrt(0.6_dp)]
    real(dp), parameter   :: weight(3) = [5.0_dp, 8.0_dp, 5.0_dp] / 9.0_dp
    type(knot_vector)     :: around
    real(dp), allocatable :: jets(:,:)
    real(dp)              :: low, high, z, value, tangent(2)
    integer               :: k, i, g, j, q

    around = patch % axis(2)
    q      = around % degree
    total  = 0.0_dp
    do k = 1, around % num_spans()
       i    = around % span_knot(k)
       low  = around % knot(i)
       high = around % knot(i + 1)
       do g = 1, 3
          z       = (low + high) / 2.0_dp + (high - low) / 2.0_dp * node(g)
          jets    = around % basis_jets(i, z, 1)
          value   = 0.0_dp
          tangent = 0.0_dp
          do j = 0, q
             value   = value + c(i - q + j) * jets(1, j + 1)
             tangent = tangent + patch % point(:, i - q + j + 1) * jets(2, j + 1)
          end do
          total = total + (high - low) / 2.0_dp * weight(g) * value * (sin(a) * tangent(2) + cos(a) * tangent(1))
       end do
    end do

  end function pressure_lift

  !===================================================================!
  ! Stops the program where a quadrangle of the section's control net
  ! has no positive area. The corners are taken along the line out
  ! from the spar, then along theta. A spar that reaches the wall turns
  ! a quadrangle the other way.
  !===================================================================!

  subroutine check_section_net(solid)

    type(spline_patch), intent(in) :: solid

    character(len=300) :: reason
    real(dp)           :: q(2, 4), area, a(2)
    integer            :: i, j, n_in, n_around

    n_in     = solid % axis(1) % num_functions()
    n_around = solid % axis(2) % num_functions()
    ! the polar angle of the wall's points rises along theta where each
    ! ray from the elastic axis meets the wall once
    do j = 1, n_around
       q(:, 1) = solid % point(:, (n_in - 1) * n_around + j)
       q(:, 2) = solid % point(:, (n_in - 1) * n_around + modulo(j, n_around) + 1)
       a = atan2(q(2, 1:2), q(1, 1:2))
       if (modulo(a(2) - a(1), 2.0_dp * pi) > pi) then
          write(reason, '(a, i0, a)') 'pitching_plunging_airfoil: a ray from the elastic axis meets the wall more than &
               &once, the polar angle falling from the wall''s point ', j, ' to the next; the section''s net lies on &
               &rays from the axis'
          error stop trim(reason)
       end if
    end do
    do i = 1, n_in - 1
       do j = 1, n_around - 1
          q(:, 1) = solid % point(:, (i - 1) * n_around + j)
          q(:, 2) = solid % point(:, i * n_around + j)
          q(:, 3) = solid % point(:, i * n_around + j + 1)
          q(:, 4) = solid % point(:, (i - 1) * n_around + j + 1)
          area = 0.5_dp * ((q(1, 1) - q(1, 3)) * (q(2, 2) - q(2, 4)) - (q(1, 2) - q(1, 4)) * (q(2, 1) - q(2, 3)))
          if (area <= 0.0_dp) error stop 'pitching_plunging_airfoil: a quadrangle of the section''s control net &
               &has no positive area: the spar reaches the wall; spar_radius is to be below the distance from the &
               &elastic axis to the wall'
       end do
    end do

  end subroutine check_section_net

  !===================================================================!
  ! Returns twice the wedge of the elastic axis and each two
  ! neighbouring points of the wall, j = 1 .. n - 1:
  !
  !      C_j = X_j Y_(j+1) - Y_j X_(j+1)
  !
  ! The knots along theta are clamped, so that the net's last point on
  ! the wall is its first, the seam of the closed net.
  !===================================================================!

  pure function wedges(points) result(c)

    real(dp), intent(in)  :: points(:,:)
    real(dp), allocatable :: c(:)

    integer :: j

    allocate(c(size(points, 2) - 1))
    do j = 1, size(c)
       c(j) = points(1, j) * points(2, j + 1) - points(2, j) * points(1, j + 1)
    end do

  end function wedges

  !===================================================================!
  ! Stops the program where the initial wall leaves the section's net
  ! undefined, before the march: a wedge C_j of no positive area, where
  ! a ray from the axis meets the wall more than once, or a point of the
  ! wall within the spar's circle
  !===================================================================!

  subroutine check_initial_section(patch)

    type(spline_patch), intent(in) :: patch

    character(len=300)    :: reason
    real(dp), allocatable :: c(:)
    integer               :: j, n

    n = patch % axis(2) % num_functions()
    c = wedges(patch % point(:, 1:n))
    do j = 1, n - 1
       if (c(j) <= 0.0_dp) then
          write(reason, '(a, i0, a)') 'pitching_plunging_airfoil: a ray from the elastic axis meets the initial wall &
               &more than once, the polar angle falling from the wall''s point ', j, ' to the next; the section''s &
               &net lies on rays from the axis'
          error stop trim(reason)
       end if
       if (norm2(patch % point(:, j)) <= spar_radius) then
          write(reason, '(a, i0, a)') 'pitching_plunging_airfoil: the spar reaches the initial wall at its point ', &
               & j, '; spar_radius is to be below the distance from the elastic axis to the wall'
          error stop trim(reason)
       end if
    end do

  end subroutine check_initial_section

  !===================================================================!
  ! Returns the laws of the design that leave the section's net
  ! defined, each at most 0, for each wedge the design moves, of the
  ! kind ray, and each point it moves, of the kind spar:
  !
  !      f C_j0 - C_j,   (r + f (|P_j0| - r))^2 - |P_j|^2
  !
  ! P_j moves along y alone, Y_j = Y_j0 + sum_k rate_jk d_k. Also
  ! returns the wall's point of each law, its least, f C_j0 or
  ! r + f (|P_j0| - r), and the rate of the law's least along f,
  ! C_j0 or 2 (r + f (|P_j0| - r)) (|P_j0| - r).
  !===================================================================!

  subroutine section_net_laws(patch, rate, d, laws, at, kinds, least, slope)

    type(spline_patch)    , intent(in)               :: patch
    real(dp)              , intent(in)               :: rate(:,:,:)
    type(continuous_field), intent(in)               :: d(:)
    type(continuous_field), allocatable, intent(out) :: laws(:)
    integer               , allocatable, intent(out) :: at(:)
    character(len=4)      , allocatable, intent(out) :: kinds(:)
    real(dp)              , allocatable, intent(out) :: least(:), slope(:)

    type(continuous_field) :: law, y_j
    real(dp), allocatable  :: p0(:,:), c0(:), a(:), dy(:)
    integer , allocatable  :: joined(:,:)
    real(dp)               :: distance, line
    integer                :: j, jn, k, n

    joined = joined_points([patch])
    n      = patch % axis(2) % num_functions()
    p0     = patch % point(:, 1:n)
    c0     = wedges(p0)
    allocate(laws(0), at(0), kinds(0), least(0), slope(0))
    ! the wedges the design moves: C_j - C_j0 = sum_k a_k d_k; the
    ! point n is the point 1, the seam
    do j = 1, n - 1
       jn = j + 1
       a  = [(p0(1, j) * rate(2, joined(jn, 1), k) - rate(2, joined(j, 1), k) * p0(1, jn), k = 1, size(d))]
       if (all(a == 0.0_dp)) cycle
       law = (net_fraction - 1.0_dp) * c0(j) - sum_of(a, d)
       laws  = [laws, law]
       at    = [at, j]
       kinds = [kinds, 'ray ']
       least = [least, net_fraction * c0(j)]
       slope = [slope, c0(j)]
    end do
    ! the points the design moves
    do j = 1, n - 1
       dy = [(rate(2, joined(j, 1), k), k = 1, size(d))]
       if (all(dy == 0.0_dp)) cycle
       distance = norm2(p0(:, j))
       line     = spar_radius + net_fraction * (distance - spar_radius)
       y_j      = p0(2, j) + sum_of(dy, d)
       law      = (line**2 - p0(1, j)**2) - y_j * y_j
       laws  = [laws, law]
       at    = [at, j]
       kinds = [kinds, 'spar']
       least = [least, line]
       slope = [slope, 2.0_dp * line * (distance - spar_radius)]
    end do

  end subroutine section_net_laws

  !===================================================================!
  ! Returns sum_k a_k d_k over the a_k not zero, at least one
  !===================================================================!

  function sum_of(a, d) result(s)

    real(dp)              , intent(in) :: a(:)
    type(continuous_field), intent(in) :: d(:)
    type(continuous_field)             :: s

    integer :: k
    logical :: first

    first = .true.
    do k = 1, size(a)
       if (a(k) == 0.0_dp) cycle
       if (first) then
          s     = a(k) * d(k)
          first = .false.
       else
          s = s + a(k) * d(k)
       end if
    end do

  end function sum_of

  !===================================================================!
  ! Returns the value of each law's quantity at the wall's points: C_j
  ! for a law of the kind ray, |P_j| for one of the kind spar
  !===================================================================!

  pure function section_net_values(points, at, kinds) result(found)

    real(dp)        , intent(in) :: points(:,:)
    integer         , intent(in) :: at(:)
    character(len=4), intent(in) :: kinds(:)
    real(dp), allocatable        :: found(:)

    real(dp), allocatable :: c(:)
    integer               :: k

    c = wedges(points)
    allocate(found(size(at)))
    do k = 1, size(at)
       if (kinds(k) == 'ray ') then
          found(k) = c(at(k))
       else
          found(k) = norm2(points(:, at(k)))
       end if
    end do

  end function section_net_values

  !===================================================================!
  ! Returns the name of a quantity as words, in 16 characters
  !===================================================================!

  function spoken(name) result(words)

    character(len=*), intent(in) :: name
    character(len=16)            :: words

    integer :: k

    words = name
    do k = 1, len(words)
       if (words(k:k) == '_') words(k:k) = ' '
    end do

  end function spoken

  !===================================================================!
  ! Returns the integrand of the air's virtual work on the wall along a
  ! field psi = (psi_1, psi_2) in the axes of the stream, 1 on the wall
  ! times the motion, 0 at the box: (p - p_inf) div(psi) less
  ! rho psi . D(u, v) less eps grad psi : grad (u, v), div and grad
  ! those of the stream's axes, eps grad psi : grad (u, v) the same in
  ! the frame's axes. With the air viscous, less tau : grad psi, the
  ! derivatives along the stream's axes X and Y.
  !===================================================================!

  function virtual_work(psi_1, psi_2) result(work)

    type(continuous_field), intent(in) :: psi_1, psi_2
    type(continuous_field)             :: work

    work = (p - p_inf)*(ca*psi_1 % derivative([x]) + sa*psi_1 % derivative([y]) - sa*psi_2 % derivative([x]) &
         &   + ca*psi_2 % derivative([y])) &
         & - rho*(psi_1*du + psi_2*dv) &
         & - eps*(psi_1 % derivative([x])*u % derivative([x]) + psi_1 % derivative([y])*u % derivative([y]) &
         &      + psi_2 % derivative([x])*v % derivative([x]) + psi_2 % derivative([y])*v % derivative([y]))
    if (viscous) then
       work = work - tau_XX*(ca*psi_1 % derivative([x]) + sa*psi_1 % derivative([y])) &
            &      - tau_XY*(-sa*psi_1 % derivative([x]) + ca*psi_1 % derivative([y]) &
            &                + ca*psi_2 % derivative([x]) + sa*psi_2 % derivative([y])) &
            &      - tau_YY*(-sa*psi_2 % derivative([x]) + ca*psi_2 % derivative([y]))
    end if

  end function virtual_work

  !===================================================================!
  ! Returns the patch of degree p about the section, its net closed
  ! around it: spans_out spans out from the wall to the box, and
  ! spans_around spans along each quarter of theta. The quarter k spans
  ! the face k of the box, S, E, N and W, from its corner k to the next,
  ! and the wall at the stations 2 theta - 3/4. The points along each
  ! line from the wall to the box are stretched toward the wall.
  ! Each quarter has knots of multiplicity p at its ends and at its
  ! middle, so that the box's corners, the tail and the nose are
  ! corners of the patch.
  !===================================================================!

  function ring(p, spans_around, spans_out) result(patch)

    integer, intent(in) :: p, spans_around, spans_out
    type(spline_patch)  :: patch

    type(knot_vector)     :: around, out
    real(dp), allocatable :: quarter(:), knots(:), g_around(:), g_out(:), point(:,:)
    real(dp)              :: s, inner(2), outer(2), g
    integer               :: b, i, j, n_around, n_out

    if (mod(spans_around, 2) /= 0) error stop 'pitching_plunging_airfoil: the spans along the wall are even'
    ! the interior knots of a quarter on [0, 1], p at its middle, then
    ! the quarters in turn on [0, 1] of theta, p at each corner between
    quarter = [[(real(i, dp) / spans_around, i = 1, spans_around / 2 - 1)], spread(0.5_dp, 1, p), &
         &     [(real(i, dp) / spans_around, i = spans_around / 2 + 1, spans_around - 1)]]
    knots = spread(0.0_dp, 1, p + 1)
    do b = 1, 4
       knots = [knots, (real(b - 1, dp) + quarter) / 4.0_dp]
       if (b < 4) knots = [knots, spread(real(b, dp) / 4.0_dp, 1, p)]
    end do
    around = knot_vector(p, [knots, spread(1.0_dp, 1, p + 1)])
    out    = knot_vector(p, [spread(0.0_dp, 1, p + 1), [(real(i, dp) / spans_out, i = 1, spans_out - 1)], &
         &                   spread(1.0_dp, 1, p + 1)])
    g_around = around % greville()
    g_out    = out % greville()
    n_around = size(g_around)
    n_out    = size(g_out)
    allocate(point(2, n_out * n_around))
    do i = 1, n_out
       s = (exp(stretch * g_out(i)) - 1.0_dp) / (exp(stretch) - 1.0_dp)
       do j = 1, n_around
          b     = min(int(4.0_dp * g_around(j)) + 1, 4)
          g     = 4.0_dp * g_around(j) - real(b - 1, dp)
          inner = surface(2.0_dp * g_around(j) - 0.75_dp)
          outer = (1.0_dp - g) * corner(:, b) + g * corner(:, b + 1)
          point(:, (i - 1) * n_around + j) = (1.0_dp - s) * inner + s * outer
       end do
    end do
    patch = spline_patch([out, around], point, closed=[.false., .true.])

  end function ring

  !===================================================================!
  ! Returns the rate of each joined point of the patch along each
  ! design coordinate of the wall: rate(:, g, k) the motion of the
  ! joined point g along the coordinate k.
  ! The wall's control points at one chord station are the station
  ! sigma above the chord and -sigma below it.
  ! The stations are numbered from the tail to the nose.
  ! The tail, at sigma = 0, is fixed.
  ! With dmax > 0, a camber coordinate a station moves its points along
  ! y together. The nose, at sigma = 1, is one point and moves by the
  ! last.
  ! With fmax > 0, a thickness coordinate a station with a point on each
  ! side moves the upper point by half of it along y and the lower point
  ! by minus half of it.
  ! The camber coordinates come first, then the thickness coordinates.
  ! names(k) is the name of the coordinate k, chord(k) the chord
  ! station of its points, and beta(k) its bound: dmax for camber, fmax
  ! times the gap of its station for thickness.
  ! A point on the line from the wall to the box moves by 1 - s times
  ! its wall point's motion, s its blend of the box in ring.
  !===================================================================!

  subroutine surface_rate(patch, dmax, fmax, rate, names, chord, beta)

    type(spline_patch)            , intent(in)  :: patch
    real(dp)                      , intent(in)  :: dmax, fmax
    real(dp)         , allocatable, intent(out) :: rate(:,:,:), chord(:), beta(:)
    character(len=12), allocatable, intent(out) :: names(:)

    integer , allocatable :: joined(:,:), pair(:), rank(:), coordinate(:,:)
    real(dp), allocatable :: g_around(:), g_out(:), stations(:), sigma(:), upper(:), lower(:), x_sum(:)
    integer , allocatable :: x_count(:)
    logical , allocatable :: above(:), below(:)
    real(dp)              :: s
    integer               :: i, j, k, r, n, g, n_around

    ! the station sigma of each of the wall's control points, and the
    ! chord stations, each |sigma| once, the tail left out: pair(j) the
    ! station of the point j along the wall. The last point along the
    ! wall is the first, and it is left out.
    g_around = patch % axis(2) % greville()
    n_around = size(g_around)
    allocate(stations(0), pair(n_around - 1), sigma(n_around - 1))
    do j = 1, n_around - 1
       sigma(j) = 2.0_dp * g_around(j) - 0.75_dp
       if (sigma(j) > 1.0_dp) sigma(j) = sigma(j) - 2.0_dp
       pair(j) = 0
       if (abs(sigma(j)) < 1.0e-12_dp) cycle
       do k = 1, size(stations)
          if (abs(stations(k) - abs(sigma(j))) < 1.0e-12_dp) pair(j) = k
       end do
       if (pair(j) > 0) cycle
       stations = [stations, abs(sigma(j))]
       pair(j)  = size(stations)
    end do

    ! numbered from the tail to the nose; the y of the upper and the
    ! lower point of each station, the wall's points the first line of
    ! the net
    allocate(rank(size(stations)), upper(size(stations)), lower(size(stations)))
    do k = 1, size(stations)
       rank(k) = count(stations < stations(k)) + 1
    end do
    allocate(above(size(stations)), below(size(stations)), source=.false.)
    allocate(x_sum(size(stations)), source=0.0_dp)
    allocate(x_count(size(stations)), source=0)
    do j = 1, n_around - 1
       if (pair(j) == 0) cycle
       pair(j) = rank(pair(j))
       x_sum(pair(j))   = x_sum(pair(j)) + patch % point(1, j)
       x_count(pair(j)) = x_count(pair(j)) + 1
       if (sigma(j) > 0.0_dp) then
          above(pair(j)) = .true.
          upper(pair(j)) = patch % point(2, j)
       else
          below(pair(j)) = .true.
          lower(pair(j)) = patch % point(2, j)
       end if
    end do

    ! the coordinates of each station: coordinate(1, r) its camber and
    ! coordinate(2, r) its thickness, 0 for none
    allocate(coordinate(2, size(stations)), source=0)
    n = 0
    if (dmax > 0.0_dp) then
       do r = 1, size(stations)
          n = n + 1
          coordinate(1, r) = n
       end do
    end if
    if (fmax > 0.0_dp) then
       do r = 1, size(stations)
          if (.not. (above(r) .and. below(r))) cycle
          if (upper(r) <= lower(r)) error stop 'pitching_plunging_airfoil: the wall''s surfaces cross'
          n = n + 1
          coordinate(2, r) = n
       end do
    end if
    allocate(names(n), chord(n), beta(n))
    do r = 1, size(stations)
       k = coordinate(1, r)
       if (k > 0) then
          write(names(k), '(a, i0)') 'camber', r
          chord(k) = x_sum(r) / x_count(r) + x_axis
          beta(k)  = dmax
       end if
       k = coordinate(2, r)
       if (k > 0) then
          write(names(k), '(a, i0)') 'thickness', r
          chord(k) = x_sum(r) / x_count(r) + x_axis
          beta(k)  = fmax * (upper(r) - lower(r))
       end if
    end do

    ! the rates, the wall's motion blended out to the box
    joined = joined_points([patch])
    allocate(rate(2, maxval(joined), n), source=0.0_dp)
    g_out = patch % axis(1) % greville()
    do i = 1, size(g_out)
       s = (exp(stretch * g_out(i)) - 1.0_dp) / (exp(stretch) - 1.0_dp)
       do j = 1, n_around - 1
          if (pair(j) == 0) cycle
          g = joined((i - 1) * n_around + j, 1)
          k = coordinate(1, pair(j))
          if (k > 0) rate(2, g, k) = 1.0_dp - s
          k = coordinate(2, pair(j))
          if (k > 0) rate(2, g, k) = sign(0.5_dp, sigma(j)) * (1.0_dp - s)
       end do
    end do

  end subroutine surface_rate

  !===================================================================!
  ! Returns the point of the wall at a station sigma, in the frame of
  ! the section. Sigma is 0 at the tail and 1 at the nose; above 0 the
  ! point is on the upper surface, below 0 on the lower.
  ! With shape = naca0012 the point is the NACA 0012's.
  ! With shape = drawn the point is the drawn spline's at the parameter
  ! sigma / 2 above 0 and 1 + sigma / 2 below 0, the tail at 0 and 1
  ! and the nose at one half.
  !===================================================================!

  function surface(sigma) result(point)

    real(dp), intent(in) :: sigma
    real(dp)             :: point(2)

    if (drawn) then
       point = drawn_surface % position_at([merge(sigma / 2.0_dp, 1.0_dp + sigma / 2.0_dp, sigma >= 0.0_dp)])
       return
    end if
    point    = naca_point(sigma)
    point(1) = point(1) - x_axis

  end function surface

  !===================================================================!
  ! Returns the point of the NACA 0012 at a station sigma, in chords
  ! from the nose: the chord station (1 + cos(pi sigma)) / 2, above
  ! the chord for sigma above 0, the thickness with a closed tail
  !===================================================================!

  function naca_point(sigma) result(point)

    real(dp), intent(in) :: sigma
    real(dp)             :: point(2)

    real(dp) :: station, chord, thickness

    station = sigma
    if (station > 1.0_dp) station = station - 2.0_dp
    chord     = (1.0_dp + cos(pi * station)) / 2.0_dp
    thickness = 0.6_dp * (0.2969_dp * sqrt(chord) - 0.1260_dp * chord - 0.3516_dp * chord**2 &
         &              + 0.2843_dp * chord**3 - 0.1036_dp * chord**4)
    point = [chord, sign(thickness, station)]

  end function naca_point

  !===================================================================!
  ! Returns n points of the NACA 0012 in chords from the nose, the
  ! default of the entry wall: the tail first, then the upper surface
  ! to the nose, then the lower surface, at the stations 2 (k - 1) / n
  ! for k = 1, ..., n
  !===================================================================!

  function naca_points(n) result(points)

    integer, intent(in) :: n
    real(dp)            :: points(2, n)

    integer :: k

    do k = 1, n
       points(:, k) = naca_point(2.0_dp * real(k - 1, dp) / real(n, dp))
    end do

  end function naca_points

  !===================================================================!
  ! Stops the program where a quadrangle of the control net has no
  ! positive area.
  ! The corners are taken along the line out from the wall, then along
  ! the wall. Every quadrangle of a valid ring then has positive area.
  ! A wall that crosses itself, or that reaches past a line from the
  ! wall to a corner of the box, turns a quadrangle the other way, and
  ! the spans there would be inverted.
  !===================================================================!

  subroutine check_net(patch)

    type(spline_patch), intent(in) :: patch

    character(len=1), parameter :: face(4) = ['S', 'E', 'N', 'W']
    character(len=300)          :: reason
    real(dp), allocatable       :: g_around(:)
    real(dp)                    :: q(2, 4), area
    integer                     :: b, i, j, n_out, n_around

    n_out    = patch % axis(1) % num_functions()
    g_around = patch % axis(2) % greville()
    n_around = size(g_around)
    do i = 1, n_out - 1
       do j = 1, n_around - 1
          q(:, 1) = patch % point(:, (i - 1) * n_around + j)
          q(:, 2) = patch % point(:, i * n_around + j)
          q(:, 3) = patch % point(:, i * n_around + j + 1)
          q(:, 4) = patch % point(:, (i - 1) * n_around + j + 1)
          area = 0.5_dp * ((q(1, 1) - q(1, 3)) * (q(2, 2) - q(2, 4)) - (q(1, 2) - q(1, 4)) * (q(2, 1) - q(2, 3)))
          if (area <= 0.0_dp) then
             b = min(int(2.0_dp * (g_around(j) + g_around(j + 1))) + 1, 4)
             write(reason, '(3a, i0, a, i0, a)') 'pitching_plunging_airfoil: the wall turns the quadrangle of the &
                  &control net in the quarter ', face(b), ' at line ', i, ' and point ', j, ' the other way: the &
                  &wall crosses itself, or reaches past a line from the wall to a corner of the box'
             error stop trim(reason)
          end if
       end do
    end do

  end subroutine check_net

  !===================================================================!
  ! Writes the record of the wall used, in chords from the nose: the
  ! shape, the wall's control points around the section, and points
  ! along the wall, points_per_quarter on each quarter. The wall is the
  ! spline of these control points. It lies near the drawn spline but
  ! is not the same curve, and the page draws it after a run.
  !===================================================================!

  subroutine send_section(patch)

    type(spline_patch), intent(in) :: patch

    integer, parameter    :: points_per_quarter = 24
    real(dp), allocatable :: control(:,:), along(:,:)
    integer               :: b, j, n_around

    ! the wall's control points, the last the first again and left out
    n_around = patch % axis(2) % num_functions()
    control  = patch % point(:, 1:n_around - 1)
    allocate(along(2, 0))
    do b = 1, 4
       do j = 0, points_per_quarter - 1
          along = reshape([along, patch % position_at([0.0_dp, (real(b - 1, dp) + real(j, dp) / points_per_quarter) &
               &                                                / 4.0_dp])], [2, size(along, 2) + 1])
       end do
    end do
    control(1, :) = control(1, :) + x_axis
    along(1, :)   = along(1, :) + x_axis
    call link % begin('section')
    call link % put('shape', setup % word('shape'))
    call link % put('control_x', control(1, :))
    call link % put('control_y', control(2, :))
    call link % put('x', along(1, :))
    call link % put('y', along(2, :))
    call link % send()

  end subroutine send_section

  !===================================================================!
  ! Writes the air about the section at each instant for paraview,
  ! <name>_<instant>.vtu, and the time series <name>.pvd: flow its
  ! density, velocity and pressure. Each span of the patch is drawn
  ! as drawn_per_span quadrangles a side. Each point is the patch's
  ! image of its parameters, and its values are the sums of the
  ! functions not zero there times their coefficients. The weights of
  ! the sums do not change in time and are formed once.
  !===================================================================!

  subroutine draw(flow, name)

    type(discrete_field), intent(in) :: flow
    character(len=*)    , intent(in) :: name

    type(paraview_writer)           :: writer
    type(string)                    :: labels(5)
    real(dp), allocatable           :: position(:,:), weight(:,:), jet(:,:), value(:,:), drawn_at(:,:), times(:)
    real(dp), allocatable           :: u_out(:), u_around(:)
    integer , allocatable           :: joined(:,:), source(:,:), global(:), corners(:,:)
    character(len=250), allocatable :: files(:)
    real(dp)                        :: c_k, s_k, h_k
    integer                         :: i, j, n, c, e, f, k, at, num_points, num_cells, beta(2, 1)

    ! the points of the patch at its sampled parameters, the functions
    ! not zero at each and their values, and the quadrangles between
    ! neighbouring points, their corners in the order of the parameters
    joined     = joined_points([patch])
    u_out      = samples(patch % axis(1))
    u_around   = samples(patch % axis(2))
    num_points = size(u_out) * size(u_around)
    num_cells  = (size(u_out) - 1) * (size(u_around) - 1)
    allocate(position(2, num_points), weight((degree + 1)**2, num_points), source((degree + 1)**2, num_points), &
         & corners(4, num_cells))
    beta = 0
    n    = 0
    e    = 0
    do i = 1, size(u_out)
       do j = 1, size(u_around)
          n = n + 1
          position(:, n) = patch % position_at([u_out(i), u_around(j)])
          call patch % jets_at([u_out(i), u_around(j)], beta, jet, global)
          weight(:, n) = jet(1, :)
          source(:, n) = joined(global, 1)
          if (i < size(u_out) .and. j < size(u_around)) then
             e  = e + 1
             at = (i - 1) * size(u_around) + j
             corners(:, e) = [at, at + size(u_around), at + 1, at + size(u_around) + 1]
          end if
       end do
    end do

    ! each instant: the values at the points, and the points turned by
    ! alpha and moved down by h
    labels(1) = string('rho')
    labels(2) = string('u')
    labels(3) = string('v')
    labels(4) = string('p')
    labels(5) = string('cp')
    allocate(value(num_points, 5), drawn_at(2, num_points), files(omega_h % num_instants()), &
         & times(omega_h % num_instants()))
    do k = 1, omega_h % num_instants()
       at       = omega_h % point_of(k, 1)
       times(k) = h_h % instant(at)
       h_k      = h_h % value(at, 1)
       c_k      = cos(alpha_h % value(at, 1))
       s_k      = sin(alpha_h % value(at, 1))
       do n = 1, num_points
          do f = 1, 4
             value(n, f) = sum([(weight(c, n) * flow % value(omega_h % point_of(k, source(c, n)), f), &
                  &              c = 1, size(weight, 1))])
          end do
          value(n, 5)    = (value(n, 4) - p_inf) / (0.5_dp * rho_inf * U_inf**2)
          drawn_at(:, n) = [c_k * position(1, n) + s_k * position(2, n), -h_k - s_k * position(1, n) + c_k * position(2, n)]
       end do
       write(files(k), '(a, a, i4.4, a)') name, '_', k, '.vtu'
       writer = paraview_writer(drawn_at, ragged(corners, spread(4, 1, num_cells)), spread(hypercube_cell, 1, num_cells))
       call writer % write(trim(files(k)), solution_labels=labels, phip=value)
    end do
    call time_series(name // '.pvd', files, times)

  end subroutine draw

  !===================================================================!
  ! Returns the parameters drawn along a knot vector: its distinct
  ! knots, and drawn_per_span - 1 points evenly between each two
  !===================================================================!

  function samples(axis) result(u)

    type(knot_vector), intent(in) :: axis
    real(dp), allocatable         :: u(:)

    real(dp), allocatable :: distinct(:)
    integer               :: i, s

    distinct = [axis % knot(lbound(axis % knot, 1))]
    do i = lbound(axis % knot, 1) + 1, ubound(axis % knot, 1)
       if (axis % knot(i) > distinct(size(distinct))) distinct = [distinct, axis % knot(i)]
    end do
    u = [((distinct(i) + (distinct(i + 1) - distinct(i)) * real(s, dp) / drawn_per_span, s = 0, drawn_per_span - 1), &
         & i = 1, size(distinct) - 1), distinct(size(distinct))]

  end function samples

end program pitching_plunging_airfoil
