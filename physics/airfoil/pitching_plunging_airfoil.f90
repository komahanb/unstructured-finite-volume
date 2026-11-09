!=====================================================================!
! THE PITCHING AND PLUNGING AIRFOIL: a NACA 0012 section on two
! springs in a stream of air. The section is a rigid body of two
! degrees of freedom, its plunge h and its pitch alpha. The air is a
! perfect gas that obeys the Euler equations.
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
!      omega_airfoil   the curve of B about the section, the inner
!                      edge of the spline patches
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
! The solid. The section's laws, of a typical section:
!
!      m h_tt + S alpha_tt + K_h h         = -L
!      S h_tt + I alpha_tt + K_alpha alpha =  M
!
! L the lift, upward, and M the moment about the elastic axis, nose
! up, each an unknown of time alone with a law of its own. The air's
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
! The box. The stream's values at its four faces, rho = 1, u = 1,
! v = 0 and p = 1 / (gamma Mach^2). At t = 0 the air is the stream
! everywhere, the section at rest at alpha_0.
!
! The region. Four spline patches of degree p about the section, one
! for each face of the box. A patch spans one arc of the wall and one
! face of the box, the lines between them straight:
!
!                   N
!          +-----------------+
!          | \             / |
!          |   \ _______ /   |
!        W |    (_______)    | E
!          |   /         \   |
!          | /             \ |
!          +-----------------+
!                   S
!
! The patches are joined C0 along the four lines from the wall to the
! corners of the box (joined_points, operation_spline). The wall is
! the spline through points of the NACA 0012 thickness. The tail is a
! corner of the spline, a knot of multiplicity p.
!
! The Lagrangian. Each residual is paired with its multiplier:
!
!      L = lambda . r_omega + lambda_0 . r_0 + lambda_W . r_W + lambda_E . r_E
!        + lambda_S . r_S + lambda_N . r_N
!
!      omega_h = omega % discretize(time=points(n), space=control_points(patches))
!      L_h     = L % discretize(omega_h, time=chain(dirk(3)), space=isogeometric(patches))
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
! Arguments: the number of instants, the final time, the spans about
! the wall in each patch, the spans out to the box, the viscosity eps
! and alpha_0 in degrees, with defaults 21, 4, 8, 8, 0.02 and 2.
!
! The drawing. The air at each instant is written for paraview,
! pitching_plunging_airfoil_<instant>.vtu, with the time series
! pitching_plunging_airfoil.pvd. Each span of the patches is drawn as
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
       &                             control_points
  use operation_field       , only : continuous_field, discrete_field, integral
  use operation_field       , only : sin, cos, exp, operator(+), operator(-), operator(*), operator(/), &
       &                             operator(**)
  use operation_lagrangian  , only : continuous_residual, continuous_lagrangian, discrete_lagrangian, &
       &                             operator(+), operator(*)
  use operation_family      , only : dirk, chain
  use operation_spline      , only : knot_vector, spline_patch, joined_points
  use operation_isogeometric, only : isogeometric
  use operation_newton      , only : newton
  use operation_elimination , only : elimination
  use operation_dense_direct, only : dense_direct
  use operation_minimization, only : discrete_minimizer
  use view_paraview_writer  , only : paraview_writer, hypercube_cell, time_series
  use relation_binary       , only : ragged
  use util_string           , only : string

  implicit none

  real(dp), parameter :: pi = acos(-1.0_dp)

  ! the stream: its density, speed and Mach number, and the ratio of
  ! the specific heats
  real(dp), parameter :: rho_inf = 1.0_dp, U_inf = 1.0_dp, mach = 0.3_dp, gamma = 1.4_dp
  real(dp), parameter :: p_inf = rho_inf * U_inf**2 / (gamma * mach**2)

  ! the section: chord 1, half chord b, the elastic axis at 0.3 of the
  ! chord from the nose
  real(dp), parameter :: b = 0.5_dp, x_axis = 0.3_dp

  ! the typical section: the mass ratio m / (pi rho b^2), the distance
  ! of the centre of mass behind the axis over b, the radius of gyration
  ! about the axis over b squared, the plunge frequency over the pitch
  ! frequency, and the speed U / (b omega_alpha)
  real(dp), parameter :: mass_ratio = 20.0_dp, x_alpha = 0.2_dp, r_alpha2 = 0.5_dp
  real(dp), parameter :: frequency_ratio = 0.5_dp, reduced_speed = 3.0_dp

  ! the box in the frame of the section
  real(dp), parameter :: x_low = -5.0_dp, x_high = 6.0_dp, y_low = -5.0_dp, y_high = 5.0_dp

  ! the degree of the splines and the stretch of the spans toward the
  ! wall
  integer , parameter :: degree = 2
  real(dp), parameter :: stretch = 4.0_dp

  ! the quadrangles of the drawing along each side of a span
  integer , parameter :: drawn_per_span = 3

  real(dp) :: T_final, eps, alpha_0, m, S, I, K_h, K_alpha, omega_alpha
  integer  :: num_instants, spans_around, spans_out, k, at

  type(continuous_manifold)   :: omega, initial
  type(discrete_manifold)     :: omega_h
  type(continuous_field)      :: t, x, y, rho, u, v, p, h, alpha, lift, moment
  type(continuous_field)      :: ca, sa, c1, c2, q1, q2, e1, e2, du, dv, phi, zero
  type(continuous_field)      :: mass, momentum_x, momentum_y, pressure, plunge, pitch, rest
  type(continuous_field)      :: lift_law, moment_law
  type(continuous_field)      :: lambda, lambda_0, lambda_W, lambda_E, lambda_S, lambda_N
  type(continuous_residual)   :: r_omega, r_0, r_W, r_E, r_S, r_N
  type(continuous_lagrangian) :: Lagrangian
  type(discrete_lagrangian)   :: L_h
  type(discrete_minimizer)    :: M_h
  type(discrete_field)        :: estimate, solution, h_h, alpha_h, lift_h, moment_h
  type(spline_patch)          :: patches(4)

  num_instants = nint(argument(1, 21.0_dp))
  T_final      = argument(2, 4.0_dp)
  spans_around = nint(argument(3, 8.0_dp))
  spans_out    = nint(argument(4, 8.0_dp))
  eps          = argument(5, 0.02_dp)
  alpha_0      = argument(6, 2.0_dp) * pi / 180.0_dp

  ! the section's mass, static moment, moment of inertia and springs
  m           = mass_ratio * pi * rho_inf * b**2
  S           = x_alpha * m * b
  I           = r_alpha2 * m * b**2
  omega_alpha = U_inf / (b * reduced_speed)
  K_alpha     = I * omega_alpha**2
  K_h         = m * (frequency_ratio * omega_alpha)**2

  ! omega: the time and the box about the section, which the patches
  ! state
  omega   = continuous_manifold(time=interval(0.0_dp, T_final), space=region('naca0012_in_box'))
  patches = ring(degree, spans_around, spans_out)
  omega_h = omega % discretize(time=points(num_instants), space=control_points(patches))
  t       = omega % coordinate('t')
  x       = omega % coordinate('x')
  y       = omega % coordinate('y')
  initial = omega % boundary(t, 0.0_dp)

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

  ! the laws of the section, and the lift and the moment, the air's
  ! virtual work on the rise and on the turn of the section
  plunge     = m*h % derivative([t, t]) + S*alpha % derivative([t, t]) + K_h*h + lift
  pitch      = S*h % derivative([t, t]) + I*alpha % derivative([t, t]) + K_alpha*alpha - moment
  phi        = exp(-((x - 0.2_dp) / 2.5_dp)**8 - (y / 2.5_dp)**8)
  zero       = continuous_field(omega, [0.0_dp])
  lift_law   = lift - integral(virtual_work(zero, phi), over=omega % space())
  moment_law = moment + integral(virtual_work(phi*(sa*x - ca*y), phi*(ca*x + sa*y)), over=omega % space())

  ! the residuals: the laws on omega, the data at t = 0, the stream at
  ! the faces of the box
  r_omega = continuous_residual(omega, [mass, momentum_x, momentum_y, pressure, plunge, pitch, lift_law, moment_law])
  r_0     = continuous_residual(initial, [rho - rho_inf, u - U_inf, v, p - p_inf, h, h % derivative([t]), &
       &                                  alpha - alpha_0, alpha % derivative([t])])
  r_W     = continuous_residual(omega % boundary(x, x_low) , [rho - rho_inf, u - U_inf, v, p - p_inf])
  r_E     = continuous_residual(omega % boundary(x, x_high), [rho - rho_inf, u - U_inf, v, p - p_inf])
  r_S     = continuous_residual(omega % boundary(y, y_low) , [rho - rho_inf, u - U_inf, v, p - p_inf])
  r_N     = continuous_residual(omega % boundary(y, y_high), [rho - rho_inf, u - U_inf, v, p - p_inf])

  ! the Lagrangian, each residual paired with its multiplier
  lambda   = r_omega % multiplier('lambda', [t, x, y])
  lambda_0 = r_0 % multiplier('lambda_0', [x, y])
  lambda_W = r_W % multiplier('lambda_W', [t, y])
  lambda_E = r_E % multiplier('lambda_E', [t, y])
  lambda_S = r_S % multiplier('lambda_S', [t, x])
  lambda_N = r_N % multiplier('lambda_N', [t, x])
  Lagrangian = lambda*r_omega + lambda_0*r_0 + lambda_W*r_W + lambda_E*r_E + lambda_S*r_S + lambda_N*r_N

  ! the discrete Lagrangian and its minimizer
  L_h = Lagrangian % discretize(omega_h, time=chain([(dirk(3), k = 1, num_instants)], &
       &                        from=[(k, k = 1, num_instants)]), space=isogeometric(patches))
  M_h = discrete_minimizer(L_h, newton(elimination(dense_direct(equilibrated=.true., block_triangular=.true.)), &
       &                               chord=.true.))

  ! the stream everywhere and the section at alpha_0, the estimate
  rest     = continuous_field(omega, [rho_inf, U_inf, 0.0_dp, p_inf, 0.0_dp, alpha_0, 0.0_dp, 0.0_dp])
  estimate = rest % discretize(omega_h)
  if (this_image() == 1) call set_verbosity(1)
  call L_h % minimize(estimate, solution, by=M_h)

  ! the motion of the section and the air's load on it; the steady lift
  ! of thin airfoil theory at alpha_0, 2 pi alpha_0 rho U^2 b, divided
  ! by the factor sqrt(1 - Mach^2) of Prandtl and Glauert, for scale
  h_h      = solution % fields(['h'])
  alpha_h  = solution % fields(['alpha'])
  lift_h   = solution % fields(['lift'])
  moment_h = solution % fields(['moment'])
  if (this_image() == 1) then
     print '(a, f6.3, a, i0, a, i0, a, f6.3, a, es12.4)', 'Mach ', mach, ', spans ', spans_around, ' x ', &
          & spans_out, ' a patch, eps ', eps, ', steady lift ', &
          & 2.0_dp * pi * alpha_0 * rho_inf * U_inf**2 * b / sqrt(1.0_dp - mach**2)
     print '(a)', '       t               h     alpha (deg)            lift          moment'
     do k = 1, num_instants
        at = omega_h % point_of(k, 1)
        print '(f8.3, 4es16.7)', h_h % instant(at), h_h % value(at, 1), alpha_h % value(at, 1) * 180.0_dp / pi, &
             & lift_h % value(at, 1), moment_h % value(at, 1)
     end do
     call draw(solution % fields([character(len=3) :: 'rho', 'u', 'v', 'p']), 'pitching_plunging_airfoil')
  end if

contains

  !===================================================================!
  ! Returns the integrand of the air's virtual work on the wall along a
  ! field psi = (psi_1, psi_2) in the axes of the stream, 1 on the wall
  ! times the motion, 0 at the box: (p - p_inf) div(psi) less
  ! rho psi . D(u, v) less eps grad psi : grad (u, v), div and grad
  ! those of the stream's axes, eps grad psi : grad (u, v) the same in
  ! the frame's axes
  !===================================================================!

  function virtual_work(psi_1, psi_2) result(work)

    type(continuous_field), intent(in) :: psi_1, psi_2
    type(continuous_field)             :: work

    work = (p - p_inf)*(ca*psi_1 % derivative([x]) + sa*psi_1 % derivative([y]) - sa*psi_2 % derivative([x]) &
         &   + ca*psi_2 % derivative([y])) &
         & - rho*(psi_1*du + psi_2*dv) &
         & - eps*(psi_1 % derivative([x])*u % derivative([x]) + psi_1 % derivative([y])*u % derivative([y]) &
         &      + psi_2 % derivative([x])*v % derivative([x]) + psi_2 % derivative([y])*v % derivative([y]))

  end function virtual_work

  !===================================================================!
  ! Returns the four patches of degree p about the section, spans_around
  ! spans along the wall and spans_out out to the box: patch k spans the
  ! arc k of the wall and the face k of the box, S, E, N and W, their
  ! points along each line between them stretched toward the wall
  !===================================================================!

  function ring(p, spans_around, spans_out) result(patches)

    integer, intent(in) :: p, spans_around, spans_out
    type(spline_patch)  :: patches(4)

    ! the arcs of the wall, from station to station: -1 and 1 the nose,
    ! 0 the tail, the lower surface below 0, past 1 the lower surface
    ! again
    real(dp), parameter :: arc(2, 4) = reshape([-0.75_dp, -0.25_dp, -0.25_dp, 0.25_dp, 0.25_dp, 0.75_dp, &
         &                                      0.75_dp, 1.25_dp], [2, 4])
    real(dp), parameter :: corner(2, 4) = reshape([x_low, y_low, x_high, y_low, x_high, y_high, x_low, y_high], &
         &                                        [2, 4])

    type(knot_vector)     :: along, out
    real(dp), allocatable :: g_along(:), g_out(:), point(:,:)
    real(dp)              :: s, inner(2), outer(2)
    integer               :: b, i, j, n_along, n_out

    if (mod(spans_around, 2) /= 0) error stop 'pitching_plunging_airfoil: the spans along the wall are even'
    ! along the wall, a knot of multiplicity p at the middle, the tail of
    ! the patch E
    along = knot_vector(p, [spread(0.0_dp, 1, p + 1), [(real(i, dp) / spans_around, i = 1, spans_around / 2 - 1)], &
         &                  spread(0.5_dp, 1, p), &
         &                  [(real(i, dp) / spans_around, i = spans_around / 2 + 1, spans_around - 1)], &
         &                  spread(1.0_dp, 1, p + 1)])
    out   = knot_vector(p, [spread(0.0_dp, 1, p + 1), [(real(i, dp) / spans_out, i = 1, spans_out - 1)], &
         &                  spread(1.0_dp, 1, p + 1)])
    g_along = along % greville()
    g_out   = out % greville()
    n_along = size(g_along)
    n_out   = size(g_out)
    allocate(point(2, n_out * n_along))
    do b = 1, 4
       do i = 1, n_out
          s = (exp(stretch * g_out(i)) - 1.0_dp) / (exp(stretch) - 1.0_dp)
          do j = 1, n_along
             inner = surface((1.0_dp - g_along(j)) * arc(1, b) + g_along(j) * arc(2, b))
             outer = (1.0_dp - g_along(j)) * corner(:, b) + g_along(j) * corner(:, mod(b, 4) + 1)
             point(:, (i - 1) * n_along + j) = (1.0_dp - s) * inner + s * outer
          end do
       end do
       patches(b) = spline_patch([out, along], point)
    end do

  end function ring

  !===================================================================!
  ! Returns the point of the wall at a station sigma, in the frame of
  ! the section: the chord station (1 + cos(pi sigma)) / 2, above the
  ! chord for sigma above 0, the thickness of the NACA 0012 with a
  ! closed tail
  !===================================================================!

  function surface(sigma) result(point)

    real(dp), intent(in) :: sigma
    real(dp)             :: point(2)

    real(dp) :: station, chord, thickness

    station = sigma
    if (station > 1.0_dp) station = station - 2.0_dp
    chord     = (1.0_dp + cos(pi * station)) / 2.0_dp
    thickness = 0.6_dp * (0.2969_dp * sqrt(chord) - 0.1260_dp * chord - 0.3516_dp * chord**2 &
         &              + 0.2843_dp * chord**3 - 0.1036_dp * chord**4)
    point = [chord - x_axis, sign(thickness, station)]

  end function surface

  !===================================================================!
  ! Writes the air about the section at each instant for paraview,
  ! <name>_<instant>.vtu, and the time series <name>.pvd: flow its
  ! density, velocity and pressure. Each span of the patches is drawn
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
    real(dp), allocatable           :: u_out(:), u_along(:)
    integer , allocatable           :: joined(:,:), source(:,:), global(:), corners(:,:)
    character(len=250), allocatable :: files(:)
    real(dp)                        :: c_k, s_k, h_k
    integer                         :: b, i, j, n, c, e, f, k, at, first, num_points, num_cells, beta(2, 1)

    ! the points of each patch at its sampled parameters, the functions
    ! not zero at each and their values, and the quadrangles between
    ! neighbouring points, their corners in the order of the parameters
    joined     = joined_points(patches)
    num_points = 0
    num_cells  = 0
    do b = 1, size(patches)
       num_points = num_points + size(samples(patches(b) % axis(1))) * size(samples(patches(b) % axis(2)))
       num_cells  = num_cells + (size(samples(patches(b) % axis(1))) - 1) * (size(samples(patches(b) % axis(2))) - 1)
    end do
    allocate(position(2, num_points), weight((degree + 1)**2, num_points), source((degree + 1)**2, num_points), &
         & corners(4, num_cells))
    beta = 0
    n    = 0
    e    = 0
    do b = 1, size(patches)
       u_out   = samples(patches(b) % axis(1))
       u_along = samples(patches(b) % axis(2))
       first   = n
       do i = 1, size(u_out)
          do j = 1, size(u_along)
             n = n + 1
             position(:, n) = patches(b) % position_at([u_out(i), u_along(j)])
             call patches(b) % jets_at([u_out(i), u_along(j)], beta, jet, global)
             weight(:, n) = jet(1, :)
             source(:, n) = joined(global, b)
             if (i < size(u_out) .and. j < size(u_along)) then
                e  = e + 1
                at = first + (i - 1) * size(u_along) + j
                corners(:, e) = [at, at + size(u_along), at + 1, at + size(u_along) + 1]
             end if
          end do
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

  !===================================================================!
  ! Returns the k-th argument of the command line, or the default
  !===================================================================!

  real(dp) function argument(k, default)
    integer , intent(in) :: k
    real(dp), intent(in) :: default
    character(len=32) :: item
    argument = default
    if (command_argument_count() >= k) then
       call get_command_argument(k, item)
       read(item, *) argument
    end if
  end function argument

end program pitching_plunging_airfoil
