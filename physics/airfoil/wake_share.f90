!=====================================================================!
! THE SHARE OF A WAKE IN THE INFLOW OF A SPAN, ACROSS TWO MANIFOLDS.
!
! A blade's span and the wake of one of its panels are two manifolds of
! one time. On the span B = [0, T] x [0, 1], r the radius, are the
! bound circulation Gamma(t, r), the circulation of the panel
! [r_1, r_2], gamma(t), its mean there, and the inflow nu(t) at a
! station. On the wake W = [0, T] x [0, Phi], phi the age in radians of
! the blade's turn at the rate Omega, is the circulation G(t, phi) the
! panel left behind at the age phi, with the pullbacks of gamma and nu,
! the same unknowns read on W. They satisfy
!
!   on B      Gamma - Gamma_given(t, r)                            = 0
!             gamma - integral over [0, 1] of h(r) Gamma dr        = 0
!             nu                                + the share of W   = 0
!   on W      0                                       gamma's share
!             - c(t) gamma - integral over [0, Phi] of
!                            K(t, phi) G_phi dphi            nu's share
!             G_t + Omega G_phi                                    = 0
!   phi = 0   G - gamma                                            = 0
!   t = 0     G - gamma                                            = 0
!
! with h the panel's window, one over its width on it, K a kernel of t
! and phi, and c a function of t. A pullback's law is its owner's: a
! law of W adds its share to the owner's law, and the join of the two
! manifolds' images adds them, so that nu = c gamma + integral of K
! G_phi over the wake. The panel's circulation leaves the blade at
! phi = 0 and travels with the age; the kernel weighs each element of
! the wake, as Biot and Savart weigh a vortex's distance from a
! station, and c gamma is a term of time alone, as the bound vortex of
! another blade induces at a station. At t = 0 the wake is the panel's
! circulation of that instant at every age.
!
! Each manifold's Lagrangian pairs its laws with multipliers,
!
!   L_B = lambda_B . r_B,
!   L_W = lambda_W . r_W + lambda_edge . r_edge + lambda_0 . r_0,
!
! and the join of their images is made stationary.
!
! The pullbacks are declared on W before G, so that the conditions at
! phi = 0 and at t = 0, which read G and gamma, determine G, the last
! unknown declared that they read.
!
! THE CLOSED FORM. With Gamma_given = (1 + a (1 - cos(omega t)))
! (1/2 + r), linear in r and so represented exactly by the linear
! elements, and the panel [3/8, 5/8], gamma(t) = 1 + a (1 - cos(omega
! t)), which starts at rest, so that the front of the new wake bends
! without a kink. For t > Phi / Omega every element of the wake left
! after t = 0, G(t, phi) = gamma(t - phi / Omega), and
!
!      nu(t) = c(t) gamma(t) - (1 / Omega) integral over [0, Phi] of
!                 K(t, phi) gamma'(t - phi / Omega) dphi,
!
! the integral computed here by Simpson's rule on 200 000 intervals.
!
! K = exp(-phi / 2) (1 + 0.3 cos(omega t + phi)), c = 0.25 sin(t),
! a = 0.5, omega = 2, Omega = 1, Phi = 4 pi and T = 8 pi, the last
! revolution compared. Linear elements along r and phi, the first
! instant from the data, bdf(1) at the second and bdf(2) after;
! Newton's method with elimination and a direct solve.
!
! THE CHECK. The largest |nu - closed form| over the last revolution is
! 4.4e-3, 1.1e-3 and 2.7e-4 at 129, 257 and 513 points along phi with
! 64, 128 and 256 steps a revolution, a quarter at each halving of both
! spacings, so second order; gamma agrees to 7e-16. Each march takes
! about 2, 7 and 27 s. A share that missed the term of time would leave
! an error of up to 0.5.
!
!     wake_share [points along phi] [steps a revolution]
!
! The defaults are 129 points and 64 steps.
!=====================================================================!

program wake_share

  use util_precision             , only : dp
  use util_verbosity             , only : set_verbosity
  use operation_manifold         , only : continuous_manifold, discrete_manifold, interval, region, points
  use operation_field            , only : continuous_field, discrete_field, integral, heaviside, &
       &                                  sin, cos, exp, operator(+), operator(-), operator(*), operator(/)
  use operation_lagrangian       , only : continuous_residual, continuous_lagrangian, discrete_lagrangian, &
       &                                  joined_lagrangian, operator(+), operator(*)
  use operation_family           , only : dirk, bdf, chain
  use operation_finite_element   , only : finite_element
  use operation_newton           , only : newton
  use operation_elimination      , only : elimination
  use operation_dense_direct     , only : dense_direct
  use operation_minimization     , only : discrete_minimizer
  use view_residual              , only : formula

  implicit none

  real(dp), parameter :: pi = acos(-1.0_dp), a = 0.5_dp, omega = 2.0_dp, turn = 1.0_dp, &
       &                 r_1 = 0.375_dp, r_2 = 0.625_dp
  real(dp) :: age, T_final, at_t, nu_exact, gamma_exact, nu_error, gamma_error
  real(dp), allocatable :: x(:)
  integer  :: num_age, steps, num_instants, num_span, j, at, nu_at

  type(continuous_manifold) :: span, wake, edge, initial
  type(discrete_manifold)   :: span_h, wake_h
  type(continuous_field)    :: t, r, tw, phi, bound, gamma, nu, gamma_w, nu_w, G, window, kernel, zero, rest
  type(continuous_field)    :: lambda_b, lambda_w, lambda_edge, lambda_0
  type(continuous_residual) :: r_b, r_w, r_edge, r_0
  type(continuous_lagrangian) :: L_b, L_w
  type(discrete_lagrangian) :: L_bh, L_wh, L_h
  type(discrete_minimizer)  :: M_h
  type(discrete_field)      :: estimates(2), solutions(2), nu_h, gamma_h

  num_age   = nint(argument(1, 129.0_dp))
  steps     = nint(argument(2, 64.0_dp))
  num_span  = 33
  age       = 4.0_dp * pi
  T_final   = 8.0_dp * pi
  num_instants = 4 * steps + 1

  ! the span B and the wake W, of one time, each discretized at the
  ! same instants
  span   = continuous_manifold(time=interval(0.0_dp, T_final), space=region(interval(0.0_dp, 1.0_dp)))
  t      = span % coordinate('t')
  r      = span % coordinate('x')
  span_h = span % discretize(time=points(num_instants), space=points(num_span))
  wake   = continuous_manifold(time=interval(0.0_dp, T_final), space=region(interval(0.0_dp, age)))
  tw     = wake % coordinate('t')
  phi    = wake % coordinate('x')
  wake_h = wake % discretize(time=points(num_instants), space=points(num_age))

  ! the unknowns: on B, Gamma(t, r), gamma(t) and nu(t); on W the
  ! pullbacks of gamma and nu, then G(t, phi)
  bound   = span % unknown('Gamma', [t, r])
  gamma   = span % unknown('gamma', [t])
  nu      = span % unknown('nu', [t])
  gamma_w = wake % pullback(gamma)
  nu_w    = wake % pullback(nu)
  G       = wake % unknown('G', [tw, phi])

  ! the faces of W at phi = 0 and t = 0, formed after the unknowns so
  ! that their formulas name them
  edge    = wake % boundary(phi, 0.0_dp)
  initial = wake % boundary(tw, 0.0_dp)

  ! the panel's window and the kernel
  window = (1.0_dp / (r_2 - r_1)) * (heaviside(r - r_1) - heaviside(r - r_2))
  kernel = exp((-0.5_dp) * phi) * (1.0_dp + 0.3_dp * cos(omega * tw + phi))
  zero   = continuous_field(wake, [0.0_dp])

  ! the laws of B in the order of its unknowns; of W, the shares of the
  ! pullbacks, then the transport of G; the trace at phi = 0 and the
  ! wake at t = 0
  r_b = continuous_residual(span, [bound - (1.0_dp + a * (1.0_dp - cos(omega * t))) * (0.5_dp + r), &
       &                           gamma - integral(window * bound, over=span % space()), nu])
  r_w = continuous_residual(wake, [zero, (-0.25_dp) * sin(tw) * gamma_w &
       &                           - integral(kernel * G % derivative([phi]), over=wake % space()), &
       &                           G % derivative([tw]) + turn * G % derivative([phi])])
  r_edge = continuous_residual(edge, [G - gamma_w])
  r_0    = continuous_residual(initial, [G - gamma_w])

  ! each manifold's laws paired with their multipliers
  lambda_b    = r_b % multiplier('lambda_B', [t, r])
  lambda_w    = r_w % multiplier('lambda_W', [tw, phi])
  lambda_edge = r_edge % multiplier('lambda_edge', [tw])
  lambda_0    = r_0 % multiplier('lambda_0', [phi])
  L_b = lambda_b * r_b
  L_w = lambda_w * r_w + lambda_edge * r_edge + lambda_0 * r_0
  if (this_image() == 1) then
     print '(a)', formula(L_b)
     print '(a)', formula(L_w)
  end if

  ! each manifold's image, and their join
  L_bh = L_b % discretize(span_h, time=chain([dirk(2), bdf(1), (bdf(2), j = 3, num_instants)], &
       &                                    from=[(j, j = 1, num_instants)]), space=finite_element(degree=1))
  L_wh = L_w % discretize(wake_h, time=chain([dirk(2), bdf(1), (bdf(2), j = 3, num_instants)], &
       &                                    from=[(j, j = 1, num_instants)]), space=finite_element(degree=1))
  L_h  = joined_lagrangian([L_bh, L_wh])

  ! the estimates, zero in the order declared on each manifold
  rest         = continuous_field(span, [0.0_dp, 0.0_dp, 0.0_dp])
  estimates(1) = rest % discretize(span_h)
  rest         = continuous_field(wake, [0.0_dp, 0.0_dp, 0.0_dp])
  estimates(2) = rest % discretize(wake_h)
  if (this_image() == 1) call set_verbosity(1)
  M_h = discrete_minimizer(L_h, newton(elimination(dense_direct()), tolerance=1.0e-12_dp))
  call L_h % minimize(estimates, solutions, by=M_h)

  ! nu and gamma over the last revolution against the closed forms
  nu_h     = solutions(1) % fields(['nu'])
  gamma_h  = solutions(1) % fields(['gamma'])
  nu_error = 0.0_dp
  gamma_error = 0.0_dp
  nu_at    = 0
  do j = num_instants - steps + 1, num_instants
     at   = span_h % point_of(j, 1)
     x    = span_h % position(at)
     at_t = x(1)
     gamma_exact = 1.0_dp + a * (1.0_dp - cos(omega * at_t))
     nu_exact    = 0.25_dp * sin(at_t) * gamma_exact + share(at_t)
     gamma_error = max(gamma_error, abs(gamma_h % value(at, 1) - gamma_exact))
     if (abs(nu_h % value(at, 1) - nu_exact) > nu_error) then
        nu_error = abs(nu_h % value(at, 1) - nu_exact)
        nu_at    = j
     end if
     if (this_image() == 1 .and. mod(j - 1, steps / 8) == 0) print '(a, f9.4, a, f12.8, a, f12.8, a, es10.2)', &
          & 't = ', at_t, '   nu = ', nu_h % value(at, 1), '   closed form ', nu_exact, '   less ', &
          & nu_h % value(at, 1) - nu_exact
  end do
  if (this_image() == 1) then
     print '(a, i0, a, i0, a, i0)', 'points along phi = ', num_age, '   steps a revolution = ', steps, &
          & '   instants = ', num_instants
     print '(a, es10.2)', 'largest |gamma - closed form| over the last revolution ', gamma_error
     print '(a, es10.2, a, i0)', 'largest |nu - closed form| over the last revolution    ', nu_error, &
          & '   at instant ', nu_at
  end if

contains

  ! the integral of the closed form of nu at t, by Simpson's rule on
  ! 200 000 intervals
  real(dp) function share(at_t)
    real(dp), intent(in) :: at_t
    integer, parameter :: n = 200000
    real(dp) :: h, s, f
    integer  :: i
    h = age / n
    share = 0.0_dp
    do i = 0, n
       s = i * h
       f = exp(-0.5_dp * s) * (1.0_dp + 0.3_dp * cos(omega * at_t + s)) &
            & * (a * omega * sin(omega * (at_t - s / turn)))
       if (i == 0 .or. i == n) then
          share = share + f
       else if (mod(i, 2) == 1) then
          share = share + 4.0_dp * f
       else
          share = share + 2.0_dp * f
       end if
    end do
    share = -(1.0_dp / turn) * share * h / 3.0_dp
  end function share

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

end program wake_share
