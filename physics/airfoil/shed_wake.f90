!=====================================================================!
! THE SHED WAKE OF A SECTION.
!
! A thin section of chord c pitches in a stream of speed U, its angle
! of attack alpha(t) = alpha_1 sin(omega t). Its lift does not follow
! its angle at once. Each change of its bound circulation leaves the
! trailing edge as a vortex of the opposite sense, and the vortices
! left behind turn the air at the section.
!
! Let a be the distance behind the trailing edge, A the wake's length,
! and Omega = [0, T] x [0, A]. Let G : Omega -> R be the
! circulation the section had when the air now at a left its trailing
! edge, and Gamma : [0, T] -> R the section's bound circulation, a
! function of t alone. They satisfy
!
!      G_t + U G_a                                           = 0   on Omega
!      Gamma - pi c U alpha
!            - integral over [0, A] of (c/2) G_a / (c/4 + a)  = 0   on Omega
!      G - Gamma                                             = 0   on a = 0
!      G                                                     = 0   on t = 0
!
! The first is Kelvin's law: the circulation travels with the air,
! which leaves the edge at the speed of the stream. The third is its
! trace at the edge: the air leaving the edge takes the section's
! circulation with it. By Stokes, the vortex sheet between a and a + da has the
! strength G_a da, the change of G across it, so that the circulation
! of the section and its wake together changes only by what leaves the
! wake at a = A. The second is the section's law, of t alone: the
! lumped vortex, its circulation at the quarter chord and the air
! passing along the section at the three-quarter chord. There the
! bound vortex turns the air down by Gamma / (pi c), and the sheet turns
! it up by the integral of G_a / (2 pi (c/4 + a)), each element of the
! sheet c/4 + a behind that point. The last is the section at rest at
! t = 0, with no wake.
!
! With r the residual of the first two on Omega, r_edge of the third on
! the face a = 0 and r_0 of the last on the face t = 0, each paired with
! its multiplier,
!
!      L = lambda . r + lambda_edge . r_edge + lambda_0 . r_0.
!
! Stationarity in the multipliers returns the laws. With no objective,
! the multipliers vanish.
!
! THE CLOSED FORMS. Once the wake shed from rest has left, after A / U,
! the circulation settles to an oscillation at omega; the program
! compares the last two periods to measure what remains of the
! transient. With k = omega c / (2 U) and p = omega / U, the
! oscillation's amplitude and phase relative to the quasi-steady
! circulation pi c U alpha are those of
!
!      D(k) = 1 / (1 - W),   W = -i p (c/2) integral over [0, A] of
!                                    exp(-i p a) / (c/4 + a) da,
!
! the lumped vortex with a wake of length A, computed by Simpson's rule
! on 2 000 000 intervals, independently of the discretization.
! Theodorsen's function C(k) = H_1(k) / (H_1(k) + i H_0(k)), H_n the
! Hankel function of the second kind, is the thin airfoil's circulatory
! lift relative to its quasi-steady lift, with an endless wake. Read as
! the lift by Kutta and Joukowski, the lumped vortex's circulation
! departs from it by 0.4 per cent in size and 0.3 degrees in phase at
! k = 0.05, by 0.6 per cent and 1.7 degrees at k = 0.2, and by 1.7 per
! cent and 6.2 degrees at k = 0.5: the error of the model, not of the
! march.
!
! THE CHECK. At k = 0.2 and A = 40 c the march less D(k) is -5.4e-4 in
! size and 0.012 degrees in phase at 401 points and 64 steps a period,
! -1.4e-4 and 0.0026 at 801 and 128, and -3.4e-5 and 0.0006 at 1601
! and 256: the error falls by four as both spacings halve, so the
! march converges at order two. The last two periods differ by
! 2.3e-5, the transient's remainder. The condition at the edge is met to
! 2e-15.
!
! Omega_h = {t_0, ..., t_n} x {a_0, ..., a_m}, the instants equally
! spaced, steps to a period, and the points along a equally spaced.
! Along a, the linear finite elements between the points: each row the
! law tested with one basis function, the integral over the wake by
! their quadrature. The library states a law of t alone that reads an
! integral over the region only under elements, its terms of time at
! one site and the integrand summed with the weights. Along t, the
! first instant from the data, bdf(1) at the second and bdf(2) after,
! one block an instant, so that the condition at the edge, which reads
! G and not its rate, acts where the family fixes G from that instant.
! Newton's method solves each block, its linear system by elimination
! and a direct solve.
!
!     shed_wake [k] [A] [points along a] [steps a period]
!
! The defaults are k = 0.2, A = 40 c, 401 points and 64 steps.
!=====================================================================!

program shed_wake

  use util_precision             , only : dp
  use util_verbosity             , only : set_verbosity
  use operation_manifold         , only : continuous_manifold, discrete_manifold, interval, region, points
  use operation_field            , only : continuous_field, discrete_field, integral, &
       &                                  sin, operator(+), operator(-), operator(*), operator(/)
  use operation_lagrangian       , only : continuous_residual, continuous_lagrangian, discrete_lagrangian, &
       &                                  operator(+), operator(*)
  use operation_family           , only : dirk, bdf, chain
  use operation_finite_element   , only : finite_element
  use operation_newton           , only : newton
  use operation_elimination      , only : elimination
  use operation_dense_direct     , only : dense_direct
  use operation_minimization     , only : discrete_minimizer
  use view_residual              , only : formula, tree

  implicit none

  real(dp), parameter :: pi = acos(-1.0_dp), c = 1.0_dp, U = 1.0_dp, alpha_1 = 1.0_dp
  real(dp)    :: k_reduced, wake_length, frequency, period, T_final, p, at_t, a1, b1, a0, b0, trace
  real(dp), allocatable :: x(:)
  complex(dp) :: D_h, D_before, D_A, C_k, W_A, H_0, H_1
  integer     :: num_points, steps, periods, num_instants, j, at

  type(continuous_manifold)   :: omega, edge, initial
  type(discrete_manifold)     :: omega_h
  type(continuous_field)      :: t, a, G, Gamma, alpha, lambda, lambda_edge, lambda_0
  type(continuous_residual)   :: r, r_edge, r_0
  type(continuous_lagrangian) :: L
  type(discrete_lagrangian)   :: L_h
  type(discrete_minimizer)    :: M_h
  type(continuous_field)      :: rest
  type(discrete_field)        :: estimate, solution, Gamma_h, G_h

  k_reduced  = argument(1, 0.2_dp)
  wake_length = argument(2, 40.0_dp)
  num_points = nint(argument(3, 401.0_dp))
  steps      = nint(argument(4, 64.0_dp))

  ! the frequency of the pitch, its period, and the periods marched:
  ! those the wake shed from rest needs to leave, and four or five
  ! more, the last two compared so that the transient's end is measured
  frequency    = 2.0_dp * k_reduced * U / c
  period       = 2.0_dp * pi / frequency
  periods      = int(wake_length / (U * period)) + 5
  T_final      = periods * period
  num_instants = periods * steps + 1

  ! Omega = [0, T] x [0, A], A = wake_length, its face a = 0 at the
  ! trailing edge and its face t = 0; a is the coordinate of space,
  ! named x by the manifold
  omega   = continuous_manifold(time=interval(0.0_dp, T_final), space=region(interval(0.0_dp, wake_length)))
  t       = omega % coordinate('t')
  a       = omega % coordinate('x')
  edge    = omega % boundary(a, 0.0_dp)
  initial = omega % boundary(t, 0.0_dp)
  omega_h = omega % discretize(time=points(num_instants), space=points(num_points))

  ! the unknown functions G : Omega -> R, the wake's circulation, and
  ! Gamma : [0, T] -> R, the section's bound circulation
  G     = omega % unknown('G', [t, a])
  Gamma = omega % unknown('Gamma', [t])

  ! the angle of attack, a field of time
  alpha = alpha_1 * sin(frequency * t)

  ! r on Omega: Kelvin's law, and the section's law of t alone, the
  ! sheet's upwash at the three-quarter chord its integral over the
  ! wake; r_edge at the trailing edge, Kelvin's trace; r_0 the rest at
  ! t = 0
  r   = continuous_residual(omega, [G % derivative([t]) + U * G % derivative([a]), &
       & Gamma - (pi * c * U) * alpha - integral((0.5_dp * c) * G % derivative([a]) / (0.25_dp * c + a), &
       &                                          over=omega % space())])
  r_edge = continuous_residual(edge, [G - Gamma])
  r_0 = continuous_residual(initial, [G])

  ! the Lagrangian, each residual paired with its multiplier
  lambda      = r   % multiplier('lambda', [t, a])
  lambda_edge = r_edge % multiplier('lambda_edge', [t])
  lambda_0    = r_0 % multiplier('lambda_0', [a])
  L           = lambda*r + lambda_edge*r_edge + lambda_0*r_0
  if (this_image() == 1) then
     print '(a)', formula(L)
     print '(a)', tree(L)
  end if

  ! L_h on Omega_h: one block an instant, the first from the data,
  ! bdf(1) at the second and bdf(2) after; along a, linear elements
  L_h = L % discretize(omega_h, time=chain([dirk(2), bdf(1), (bdf(2), j = 3, num_instants)], &
       &                                   from=[(j, j = 1, num_instants)]), space=finite_element(degree=1))

  ! the minimizer, Newton's method on each block, and the solve from
  ! the section at rest, each block's convergence reported
  if (this_image() == 1) call set_verbosity(1)
  M_h = discrete_minimizer(L_h, newton(elimination(dense_direct()), tolerance=1.0e-12_dp))
  if (this_image() == 1) print '(a)', tree(M_h)
  rest     = continuous_field(omega, [0.0_dp, 0.0_dp])
  estimate = rest % discretize(omega_h)
  call L_h % minimize(estimate, solution, by=M_h)

  ! the circulation's oscillation over the last period and the one
  ! before, by the sums of the instants of a period, exact for its
  ! harmonic
  Gamma_h = solution % fields(['Gamma'])
  G_h     = solution % fields(['G'])
  a1      = 0.0_dp
  b1      = 0.0_dp
  a0      = 0.0_dp
  b0      = 0.0_dp
  trace   = 0.0_dp
  do j = num_instants - 2 * steps + 1, num_instants
     at   = omega_h % point_of(j, 1)
     x    = omega_h % position(at)
     at_t = x(1)
     if (j > num_instants - steps) then
        a1 = a1 + (2.0_dp / steps) * Gamma_h % value(at, 1) * sin(frequency * at_t)
        b1 = b1 + (2.0_dp / steps) * Gamma_h % value(at, 1) * cos(frequency * at_t)
     else
        a0 = a0 + (2.0_dp / steps) * Gamma_h % value(at, 1) * sin(frequency * at_t)
        b0 = b0 + (2.0_dp / steps) * Gamma_h % value(at, 1) * cos(frequency * at_t)
     end if
  end do
  do j = 1, num_instants
     at    = omega_h % point_of(j, 1)
     trace = max(trace, abs(G_h % value(at, 1) - Gamma_h % value(at, 1)))
  end do
  D_h      = cmplx(a1, b1, dp) / (pi * c * U * alpha_1)
  D_before = cmplx(a0, b0, dp) / (pi * c * U * alpha_1)

  ! the closed forms: the lumped vortex with a wake of length A, by
  ! Simpson's rule, and Theodorsen's function
  p   = frequency / U
  W_A = (0.0_dp, -1.0_dp) * p * (0.5_dp * c) * simpson(2000000)
  D_A = 1.0_dp / (1.0_dp - W_A)
  H_0 = cmplx(bessel_j0(k_reduced), -bessel_y0(k_reduced), dp)
  H_1 = cmplx(bessel_j1(k_reduced), -bessel_y1(k_reduced), dp)
  C_k = H_1 / (H_1 + (0.0_dp, 1.0_dp) * H_0)

  if (this_image() == 1) then
     print '(a, f8.4, a, f8.2, a, i0, a, i0, a, i0)', 'k = ', k_reduced, '   A = ', wake_length, '   points = ', num_points, &
          & '   instants = ', num_instants, '   steps a period = ', steps
     print '(a, es10.2)', 'largest |G - Gamma| at the trailing edge  ', trace
     print '(a, f10.6, a, f9.4)', 'the march             |D| = ', abs(D_h), '   phase, degrees ', phase(D_h)
     print '(a, es10.2)', 'the last period less the one before, |D| ', abs(D_h - D_before)
     print '(a, f10.6, a, f9.4)', 'the lumped vortex     |D| = ', abs(D_A), '   phase, degrees ', phase(D_A)
     print '(a, f10.6, a, f9.4)', 'Theodorsen            |C| = ', abs(C_k), '   phase, degrees ', phase(C_k)
     print '(a, es10.2, a, es10.2)', 'the march less the lumped vortex: size ', abs(D_h) - abs(D_A), &
          & '   phase, degrees ', phase(D_h) - phase(D_A)
  end if

contains

  ! the integral over [0, A] of exp(-i p a) / (c/4 + a) by Simpson's
  ! rule on n intervals, n even
  complex(dp) function simpson(n)
    integer, intent(in) :: n
    real(dp) :: h, s
    integer  :: i
    h = wake_length / n
    simpson = (0.0_dp, 0.0_dp)
    do i = 0, n
       s = i * h
       if (i == 0 .or. i == n) then
          simpson = simpson + exp(cmplx(0.0_dp, -p * s, dp)) / (0.25_dp * c + s)
       else if (mod(i, 2) == 1) then
          simpson = simpson + 4.0_dp * exp(cmplx(0.0_dp, -p * s, dp)) / (0.25_dp * c + s)
       else
          simpson = simpson + 2.0_dp * exp(cmplx(0.0_dp, -p * s, dp)) / (0.25_dp * c + s)
       end if
    end do
    simpson = simpson * h / 3.0_dp
  end function simpson

  ! the phase of a complex number, in degrees
  real(dp) function phase(z)
    complex(dp), intent(in) :: z
    phase = atan2(aimag(z), real(z)) * 180.0_dp / pi
  end function phase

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

end program shed_wake
