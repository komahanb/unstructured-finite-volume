!=====================================================================!
! THE TAYLOR-GREEN VORTEX IN THREE DIMENSIONS: the statement of
! taylor_green_vortex.f90 on the periodic box [0, 2 pi]^3, with the
! velocity (u, v, w) and the pressure p as the unknowns. The exact
! solution is the two-dimensional vortex extended along z,
!
!      u* =  sin x cos y e^(-2 nu t)      v* = -cos x sin y e^(-2 nu t)
!      w* =  0                             p* = (cos 2x + cos 2y) e^(-4 nu t) / 4,
!
! which satisfies the three-dimensional equations exactly, so that
! the error of the discrete solution is measured against it as in
! two dimensions. The residual is the three momentum equations, the
! pressure equation with the gauge's reaction mu, a function of t
! alone, and the gauge,
!
!      laplacian p + u_x^2 + v_y^2 + w_z^2
!                  + 2 (u_y v_x + u_z w_x + v_z w_y) - mu = 0,
!      integral over B of p(t, .)                       = 0,
!
! and the initial data of (u, v, w) on the face t = 0: one residual,
! R = (r, g), minimised block by block, one instant per block, by
! dirk(2). The exact solution has mu* = 0; on Omega_h mu is the mean
! of the pressure equation's source, spread over every cell, where the
! gauge in place of one cell's pressure equation put it on that cell.
! On the 8 x 8 x 8 box by finite volumes the error is 7.7899E-02, the
! pressure's 7.7318E-02 and the velocity's 9.4983E-03, ||mu_h|| =
! 1.9438E-04; the gauge in place of one cell's equation gave 7.8165E-02,
! 7.7577E-02 and 9.5751E-03.
!
! THE MINIMIZER M_h, paired with R_h (operation_minimization), printed
! before the solve by tree(M_h).
! Newton's method solves the rows.
! A Newton step solves its linear system by GMRES, restarted every 60
! iterations, to a relative residual of 1e-3.
! GMRES is preconditioned by four Gauss-Seidel sweeps.
! A block of the sweeps is a cell.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

program taylor_green_vortex_3d

  use util_precision             , only : dp
  use util_verbosity             , only : set_verbosity
  use operation_manifold         , only : continuous_manifold, discrete_manifold, interval, region, points, mesh
  use operation_field            , only : continuous_field, discrete_field, integral, sin, cos, exp, &
       &                                  operator(+), operator(-), operator(*), operator(/), operator(**)
  use operation_lagrangian       , only : continuous_residual, discrete_residual, operator(+)
  use operation_family           , only : dirk, chain
  use operation_finite_volume    , only : finite_volume
  use view_paraview_writer       , only : paraview
  use operation_newton           , only : newton
  use operation_gmres            , only : gmres
  use operation_gauss_seidel     , only : gauss_seidel
  use operation_minimization     , only : discrete_minimizer
  use view_residual              , only : tree

  implicit none

  real(dp), parameter :: T_final = 0.5_dp, nu = 0.01_dp
  integer , parameter :: num_instants = 5

  type(continuous_manifold)   :: omega, domega
  type(discrete_manifold)     :: omega_h
  type(continuous_field)      :: t, x, y, z, u_exact, v_exact, w_exact, p_exact, flow, exact
  type(continuous_field)      :: u, v, w, p, mu, momentum_x, momentum_y, momentum_z, pressure
  type(discrete_field)        :: estimate, solution, error, reaction
  type(continuous_residual)   :: r, g, residual
  type(discrete_residual)     :: R_h
  type(discrete_minimizer)    :: M_h
  integer                     :: k

  ! Omega = [0, T] x B, B the box of box_3d.py; dOmega = {0} x B;
  ! Omega_h = {t_0..t_n} x C, C the cells of box_3d.msh
  omega   = continuous_manifold(time=interval(0.0_dp, T_final), space=region('box_3d.py'))
  domega  = omega % boundary(omega % coordinate('t'), 0.0_dp)
  omega_h = omega % discretize(time=points(num_instants), space=mesh('box_3d.msh'))

  ! the coordinate functions t, x, y, z : Omega -> R
  t = omega % coordinate('t')
  x = omega % coordinate('x')
  y = omega % coordinate('y')
  z = omega % coordinate('z')

  ! u*, v*, w*, p* : Omega -> R
  u_exact =  sin(x)*cos(y)*exp(-2.0_dp*nu*t)
  v_exact = -cos(x)*sin(y)*exp(-2.0_dp*nu*t)
  w_exact =  0.0_dp*z
  p_exact = (cos(2.0_dp*x) + cos(2.0_dp*y))*exp(-4.0_dp*nu*t)/4.0_dp
  ! the flow (u*, v*, w*, p*), and with mu* = 0 the solution
  flow    = continuous_field(omega, [u_exact, v_exact, w_exact, p_exact])
  exact   = continuous_field(omega, [u_exact, v_exact, w_exact, p_exact, 0.0_dp*t])

  ! the unknown functions u, v, w, p : Omega -> R, each a function of
  ! (t, x, y, z)
  u = omega % unknown('u', [t, x, y, z])
  v = omega % unknown('v', [t, x, y, z])
  w = omega % unknown('w', [t, x, y, z])
  p = omega % unknown('p', [t, x, y, z])

  ! the gauge's reaction mu : [0, T] -> R, a function of t alone
  mu = omega % unknown('mu', [t])

  ! the four equations as functions Omega -> R of the jet of (u, v, w, p)
  momentum_x = u % derivative([t]) + u*u % derivative([x]) + v*u % derivative([y]) + w*u % derivative([z]) &
       &     + p % derivative([x]) - nu*(u % derivative([x, x]) + u % derivative([y, y]) + u % derivative([z, z]))
  momentum_y = v % derivative([t]) + u*v % derivative([x]) + v*v % derivative([y]) + w*v % derivative([z]) &
       &     + p % derivative([y]) - nu*(v % derivative([x, x]) + v % derivative([y, y]) + v % derivative([z, z]))
  momentum_z = w % derivative([t]) + u*w % derivative([x]) + v*w % derivative([y]) + w*w % derivative([z]) &
       &     + p % derivative([z]) - nu*(w % derivative([x, x]) + w % derivative([y, y]) + w % derivative([z, z]))
  pressure   = p % derivative([x, x]) + p % derivative([y, y]) + p % derivative([z, z]) &
       &     + u % derivative([x])**2 + v % derivative([y])**2 + w % derivative([z])**2 &
       &     + 2.0_dp*(u % derivative([y])*v % derivative([x]) + u % derivative([z])*w % derivative([x]) &
       &             + v % derivative([z])*w % derivative([y]))

  ! r on Omega, the gauge and its reaction among it, and g on dOmega:
  ! one residual
  r      = continuous_residual(omega,  [momentum_x, momentum_y, momentum_z, pressure - mu, &
       &                                integral(p, over=omega % space())])
  g      = continuous_residual(domega, [u - u_exact, v - v_exact, w - w_exact])
  residual = r + g

  ! R_h on Omega_h and dOmega_h: d/dt by dirk(2), one block per
  ! instant, each block reading the instant before it; d/dx, d/dy,
  ! d/dz and their second derivatives by finite volumes of order 2
  R_h = residual % discretize(omega_h, time=chain([(dirk(2), k = 1, num_instants)], &
       &                                          from=[(k, k = 1, num_instants)]), space=finite_volume(order=2))

  ! (u, v, w, p, mu)_h = the zero of R_h, from the initial estimate
  ! (u*, v*, w*, p*, 0) restricted to Omega_h;
  ! the convergence of every Newton step and linear solve is printed
  ! by image 1
  estimate = exact % discretize(omega_h)
  if (this_image() == 1) call set_verbosity(1)
  ! THE MINIMIZER of every block's rows
  M_h = discrete_minimizer(R_h, newton(gmres(gauss_seidel(4), restart=60, tolerance=1.0e-3_dp)))
  if (this_image() == 1) print '(a)', tree(M_h)
  call R_h % minimize(estimate, solution, by=M_h)

  ! || (u, v, w, p)_h - (u*, v*, w*, p*)|Omega_h ||
  error = solution % fields(['u', 'v', 'w', 'p']) - flow % discretize(omega_h)
  print '(a, es12.4)', 'error against the exact solution ', error % norm()
  ! || mu_h ||, the mean of the pressure equation's source on Omega_h
  reaction = solution % fields(['mu'])
  print '(a, es12.4)', 'the gauge''s reaction             ', reaction % norm()
  call paraview(solution, 'taylor_green_vortex_3d')

end program taylor_green_vortex_3d
