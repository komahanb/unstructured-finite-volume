!=====================================================================!
! THE TAYLOR-GREEN VORTEX.
!
! Let B = (R / 2 pi Z)^2 be the periodic box and Omega = [0, T] x B.
! Let (u, v, p) : Omega -> R^3 and mu : [0, T] -> R satisfy, with
! nu > 0,
!
!      u_t + u u_x + v u_y + p_x - nu (u_xx + u_yy) = 0
!      v_t + u v_x + v v_y + p_y - nu (v_xx + v_yy) = 0
!      p_xx + p_yy + u_x^2 + 2 u_y v_x + v_y^2 - mu = 0
!      integral over B of p(t, .)                   = 0
!
! the third equation being the divergence of the first two under
! u_x + v_y = 0. The equations determine the flow up to its initial
! state. The fourth, the gauge, fixes the mean of p, and mu, a
! function of t alone, is its reaction: paired with the gauge, its
! work mu times the integral of p, whose derivative in p is mu, enters
! the pressure equation. On the periodic box the source of the
! pressure equation has mean zero and mu = 0; on Omega_h its mean is
! the discretization's error, which mu spreads over every cell, where
! the gauge in place of one cell's pressure equation put all of it on
! that cell. The initial data select one solution:
!
!      u - u* = 0,   v - v* = 0        on dOmega = {0} x B
!
! where u* = sin x cos y e^(-2 nu t), v* = -cos x sin y e^(-2 nu t),
! p* = (cos 2x + cos 2y) e^(-4 nu t) / 4 and mu* = 0 is the solution.
!
! With r the residual of the four equations on Omega and g the
! residual of the initial data on dOmega, the problem is one
! residual, the vector of their equations,
!
!      R = ( r on Omega,  g on dOmega ),
!
! whose zero is the solution.
!
! Let Omega_h = {t_0, ..., t_n} x C, n = 10, C the cells of a mesh of
! B, and dOmega_h = {t_0} x C. The discrete residual R_h is R
! evaluated at every point of Omega_h and dOmega_h with d/dt
! approximated by a chain of schemes over the instants, dirk(2) from
! the first, bdf(2) from the fifth, adams(2) from the eighth, and
! d/dx, d/dy, d^2/dx^2, ... by finite volumes, the face integrals
! over each cell divided by its volume, of order 2.
! The discrete solution is the zero of R_h; the printed number is
! || (u, v, p)_h - (u*, v*, p*)|Omega_h ||.
!
! THE MINIMIZER M_h, paired with R_h (operation_minimization), printed
! before the solve by tree(M_h).
! Newton's method solves the rows.
! A Newton step solves its linear system by GMRES, restarted every 60
! iterations, to a relative residual of 1e-3.
! GMRES is preconditioned by four Gauss-Seidel sweeps.
! A block of the sweeps is a cell.
!=====================================================================!

program taylor_green_vortex

  use util_precision             , only : dp
  use operation_manifold         , only : continuous_manifold, discrete_manifold, interval, region, points, mesh
  use operation_field            , only : continuous_field, discrete_field, integral
  use operation_field            , only : sin, cos, exp, operator(+), operator(-), operator(*), operator(/), operator(**)
  use operation_lagrangian       , only : continuous_residual, discrete_residual, operator(+)
  use operation_family           , only : dirk, bdf, adams, chain
  use operation_finite_volume    , only : finite_volume
  use view_paraview_writer       , only : paraview
  use util_verbosity             , only : set_verbosity
  use view_residual              , only : formula, tree
  use operation_newton           , only : newton
  use operation_gmres            , only : gmres
  use operation_gauss_seidel     , only : gauss_seidel
  use operation_minimization     , only : discrete_minimizer

  implicit none

  real(dp), parameter :: T_final = 1.0_dp, nu = 0.01_dp

  type(continuous_manifold) :: omega, domega
  type(discrete_manifold)   :: omega_h

  type(continuous_field)    :: t, x, y, u_exact, v_exact, p_exact, flow, exact
  type(continuous_field)    :: u, v, p, mu, momentum_x, momentum_y, pressure
  type(discrete_field)      :: estimate, solution, error, reaction

  type(continuous_residual)   :: r, g, residual
  type(discrete_residual)     :: R_h
  type(discrete_minimizer)    :: M_h
  integer                     :: k

  ! Omega = [0, T] x B, B the region of box.geo; dOmega = {0} x B;
  ! Omega_h = {t_0..t_n} x C, C the cells of box.msh
  omega   = continuous_manifold(time=interval(0.0_dp, T_final), space=region('box.geo'))
  domega  = omega % boundary(omega % coordinate('t'), 0.0_dp)
  omega_h = omega % discretize(time=points(10), space=mesh('box.msh'))

  ! the coordinate functions t, x, y : Omega -> R
  t = omega % coordinate('t')
  x = omega % coordinate('x')
  y = omega % coordinate('y')

  ! u*, v*, p* : Omega -> R
  u_exact =  sin(x)*cos(y)*exp(-2.0_dp*nu*t)
  v_exact = -cos(x)*sin(y)*exp(-2.0_dp*nu*t)
  p_exact = (cos(2.0_dp*x) + cos(2.0_dp*y))*exp(-4.0_dp*nu*t)/4.0_dp
  ! the flow (u*, v*, p*), and with mu* = 0 the solution
  flow    = continuous_field(omega, [u_exact, v_exact, p_exact])
  exact   = continuous_field(omega, [u_exact, v_exact, p_exact, 0.0_dp*t])

  ! the unknown functions u, v, p : Omega -> R, each a function of
  ! (t, x, y)
  u = omega % unknown('u', [t, x, y])
  v = omega % unknown('v', [t, x, y])
  p = omega % unknown('p', [t, x, y])

  ! the gauge's reaction mu : [0, T] -> R, a function of t alone
  mu = omega % unknown('mu', [t])

  ! the three equations as functions Omega -> R of the jet of (u, v, p);
  ! derivative([x, x]) of an unknown is the component d^2/dx^2 of its jet
  momentum_x = u % derivative([t]) + u*u % derivative([x]) + v*u % derivative([y]) + p % derivative([x]) &
       &     - nu*(u % derivative([x, x]) + u % derivative([y, y]))
  momentum_y = v % derivative([t]) + u*v % derivative([x]) + v*v % derivative([y]) + p % derivative([y]) &
       &     - nu*(v % derivative([x, x]) + v % derivative([y, y]))
  pressure   = p % derivative([x, x]) + p % derivative([y, y]) &
       &     + u % derivative([x])**2 + 2.0_dp*u % derivative([y])*v % derivative([x]) + v % derivative([y])**2

  ! r on Omega, the gauge and its reaction among it, and g on dOmega:
  ! one residual
  r      = continuous_residual(omega,  [momentum_x, momentum_y, pressure - mu, integral(p, over=omega % space())])
  g      = continuous_residual(domega, [u - u_exact, v - v_exact])
  residual = r + g

  ! R_h on Omega_h and dOmega_h: d/dt by a chain of schemes over the
  ! instants of Omega_h, one block per instant - dirk(2) at the first
  ! four, bdf(2) at the next three, adams(2) at the last three, each
  ! block reading the instants before it - so that Newton solves one
  ! instant at a time; d/dx, d/dy and their second derivatives by
  ! finite volumes of order 2: the face values interpolated between
  ! the cells, the face gradients fitted over their neighbourhoods,
  ! integrated over the faces of each cell - conservative, the fluxes
  ! of a face cancelling between its two cells
  R_h = residual % discretize(omega_h, time=chain([(dirk(2), k = 1, 4), (bdf(2), k = 5, 7), (adams(2), k = 8, 10)], &
       &                                          from=[(k, k = 1, 10)]), space=finite_volume(order=2))

  ! THE SAME BY FINITE DIFFERENCES, the fit of degree p at each cell
  ! over its neighbourhood, of any order p from 2 (use
  ! operation_finite_difference, only : finite_difference): order 2
  ! gives 2.2226E-02 against 2.2239E-02 by finite volumes, both of
  ! second order, the reaction 1.8308E-03; an order above 2 is what
  ! finite differences alone provide on values at the cell centres.
  !
  !   R_h = residual % discretize(omega_h, time=chain([(dirk(2), k = 1, 4), (bdf(2), k = 5, 7), &
  !        &                                          (adams(2), k = 8, 10)], from=[(k, k = 1, 10)]), &
  !        &                         space=finite_difference(order=2))

  ! THE SAME BY FINITE ELEMENTS, the values of degree p at the nodes of
  ! the box's cells, the law tested against their basis (use
  ! operation_finite_element, only : finite_element, and nodes of
  ! operation_manifold): the points of Omega_h are the nodes, those a
  ! periodic face identifies one point; the laplacians u_xx + u_yy are
  ! each split between the unknown and the multiplier, and the mean of
  ! p is the integral of its expansion, the basis's integrals. Degree 1
  ! gives 2.2098E-02, the norm over the nodes, at 2.1 s. Degree 2 gives
  ! 2.9777E-03 by the default minimizer, a direct solve of each block's
  ! rows with mu's copies eliminated, at 906 s (by omitting by= below);
  ! under GMRES preconditioned by Gauss-Seidel the minimizer stops in
  ! the first block after one Newton step. The gauge in place of the
  ! first node's equation took 17 s at degree 2 by GMRES.
  !
  !   omega_h = omega % discretize(time=points(10), space=nodes(mesh('box.msh'), 2))
  !   R_h = residual % discretize(omega_h, time=chain([(dirk(2), k = 1, 4), (bdf(2), k = 5, 7), &
  !        &                                          (adams(2), k = 8, 10)], from=[(k, k = 1, 10)]), &
  !        &                         space=finite_element(degree=2))

  ! THE SAME FAMILIES IN THREE BLOCKS, dirk(2) from the first instant,
  ! bdf(2) from the fifth, adams(2) from the eighth, each block one
  ! system over all its instants: the same discrete relations and the
  ! same solution, 2.2239E-02, in 12 Newton steps of up to 39 424 rows
  ! instead of 40 of up to 16 896, at 2.0 s instead of 1.4 s. A block
  ! over many instants is the form a parallel-in-time solve and the
  ! derivatives over the whole interval need; it is not the faster
  ! forward solve.
  !
  !   R_h = residual % discretize(omega_h, time=chain([dirk(2), bdf(2), adams(2)], from=[1, 5, 8]), &
  !        &                         space=finite_volume(order=2))
  !
  ! One solve per DIRK stage is not a chain: a block is bounded by
  ! instants, and the stages of a step are solved with it.

  ! the residual: every equation of every condition, as a formula and
  ! as a tree
  print '(a)', formula(residual)
  print '(a)', tree(residual)

  ! (u, v, p, mu)_h = the zero of R_h, from the initial estimate
  ! (u*, v*, p*, 0) restricted to Omega_h;
  ! the convergence of every Newton step and linear solve is printed
  estimate = exact % discretize(omega_h)

  if (this_image() .eq. 1) then
     call set_verbosity(1)
  end if

  ! THE MINIMIZER of every block's rows
  M_h = discrete_minimizer(R_h, newton(gmres(gauss_seidel(4), restart=60, tolerance=1.0e-3_dp)))
  if (this_image() == 1) print '(a)', tree(M_h)

  call R_h % minimize(estimate, solution, by=M_h)

  ! || (u, v, p)_h - (u*, v*, p*)|Omega_h ||
  error = solution % fields(['u', 'v', 'p']) - flow % discretize(omega_h)
  print '(a, es12.4)', 'error against the exact solution ', error % norm()
  ! || mu_h ||, the mean of the pressure equation's source on Omega_h
  reaction = solution % fields(['mu'])
  print '(a, es12.4)', 'the gauge''s reaction             ', reaction % norm()
  call paraview(solution, 'taylor_green_vortex')

end program taylor_green_vortex
