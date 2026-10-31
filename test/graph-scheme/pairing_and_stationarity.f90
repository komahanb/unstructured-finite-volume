!=====================================================================!
! PAIRING AND STATIONARITY: the two arrows between a residual and a
! Lagrangian, audited on the van der Pol oscillator.
!
! Pairing. A multiplier lambda, a field on the manifold M of a
! residual r, pairs with it by the integral over M, a scalar:
!
!      lambda * r  =  integral over M of lambda . r
!
! Stationarity. The gradient of a Lagrangian in each of its variables
! is a residual again. The two arrows are inverse in the multiplier:
!
!                      lambda * r  (the integral over M)
!      residual  ---------------------------------------->  Lagrangian
!          ^                                                    |
!          +-----------------------  grad  <--------------------+
!      dL/dlambda = r,  dL/du = the adjoint residual,  dL/dnu = the
!      design condition
!
! For L = J + lambda * r, every law below is read from the one
! pairing:
!
!      law 1   d/dlambda (lambda * r) = r         stationarity undoes
!                                                 the pairing
!      law 2   lambda * (dL/dlambda) = L - J      the pairing undoes
!                                                 stationarity, up to
!                                                 J (Euler: L - J is
!                                                 of degree one in
!                                                 lambda)
!      law 3   d/du (lambda * r) = (dr/du)^T lambda, the adjoint, with
!              the boundary terms of the integration by parts
!      law 4   d/dnu (lambda * r) = (dr/dnu)^T lambda, the sensitivity
!
! THE CONTINUOUS ARROWS. On the oscillator r = u_tt - nu (1 - u^2)
! u_t + u, the energy j = (u^2 + u_t^2)/2 and its continuous adjoint,
! stated as one two-point residual on [0, T] (the adjoint is a
! residual as any other, its unknown lambda), the arrows are the
! library's own: integral(...) the pairing, stationarity and
! boundary_terms the gradient. Laws 1 and 2 are read on r + u/3,
! which does not vanish at the solution; law 3 pointwise is the
! Lagrange identity, exact on the jets,
!
!      lambda r'(u) z - z E_u(lambda r)  =  D(b_1 z + b_2 z_t),
!
! z = sin(3t) + t^2, b_1 and b_2 the boundary terms, and integrated
! it is the Green formula, the integral of the left side against
! b_1 z + b_2 z_t at T less at 0, met to the order of the quadrature.
! The pointwise pairing of lambda with the oscillator states the same
! identity as virtual work (operation_pairing), its virtual work on z
!
!      z . C^T lambda  -  lambda . C z  +  D(b . z)  =  0,
!
! printed relative to the terms, and required to agree with the
! identity written out to 1e-12.
!
! The manifold of the two-point residual declares lambda after u. The
! forward residual r + g_0 + g_nu, stated on the same manifold, reads
! u alone, so its unknowns are u alone: the unknowns of a residual are
! those its laws read, and unknowns names them, u read and lambda read
! by no law, as its printed formula ends. Its state is the two-point
! residual's to the tolerance of Newton's iteration, printed as the
! column u alone and required below 1e-10.
!
! THE DISCRETE ARROWS. The discrete pairing is the quadrature of the
! integral. The reverse sweep forms the multiplier of each row, its
! work, and the library returns it over the measure of the law's
! manifold at the row, m_k, the weight the families' rules give the
! instant and the stages of the step into it, so that lambda_k is the
! field's value:
!
!      lambda_h * R_h  =  m_1 lambda_1 R_1 + m_2 lambda_2 R_2 + ...
!
! The audit compares it against the continuous lambda on graded
! instants t_k = T ((k - 1)/(N - 1))^1.5 over the chain dirk(2) at
! k = 1, 2, 3, bdf(2) at k = 4, ..., 7 and adams(2) after: at the
! interior instants t_k >= T/8 short of the last; at k = 2, the end of
! a step of dirk(2), where the multiplier returned is the tableau's
! weighted mean over the two stages, against lambda at the midpoint
! of the step, where the weighted mean of the abscissae lies, b . c =
! 1/2; at k = 8, the first instant of adams(2); and at the last
! instant, where lambda(T) = 0:
!
!      N     interior   k = 2      k = 8      k = N      k = 3 .. 7
!      21    1.89e-02   8.08e-03   1.75e-02   1.62e-01   4.37e-02
!      81    1.09e-03   5.23e-04   1.07e-03   3.91e-02   1.57e-02
!      321   6.80e-05   3.27e-05   9.65e-05   9.70e-03   2.17e-02
!
! relative to the largest |lambda|. The multiplier is the field at
! order 1.99 in the interior and 2.00 at the step of k = 2; where the
! family changes to adams(2), at k = 8, its order falls to 1.70 at
! N = 321, that instant moving toward t = 0 as the instants are graded;
! at the last instant it is 1.00. In the window of bdf(2), k = 3 to 7,
! it stays 1e-2 to 2e-2 from the field: in the chain of dirk(2) and
! bdf(2) alone the same instants converge at the first order, so that
! it is the change from bdf(2) to adams(2) that leaves it; the column is
! printed, not audited. At k = 1 no equation has a row, and the field
! at t = 0 is the reaction of the initial data, mu_g(2) = -0.13387
! against lambda(0) = -0.13391 at N = 321. The reference lambda, the
! two-point residual at the same instants, differs from its own
! solution at 641 instants by 1.2e-5 at N = 321, at order 2: the orders
! are the multiplier's. The program stops where a law met today fails:
! laws 1 to 3, the Green formula at order 1.8, the multiplier in the
! interior and at the stage at order 1.8, at k = 8 at order 1.5, at the
! last instant at order 0.8, and law 4 discretely, -kappa against the
! expansion along nu to 1e-10.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

program pairing_and_stationarity

  use util_precision      , only : dp
  use util_verbosity      , only : set_verbosity
  use operation_manifold  , only : continuous_manifold, discrete_manifold, interval, points, parameter
  use operation_expansion , only : expansion
  use operation_field     , only : continuous_field, discrete_field, integral, sin, &
       &                           operator(+), operator(-), operator(*), operator(/), operator(**)
  use operation_lagrangian, only : continuous_residual, discrete_residual, continuous_lagrangian, &
       &                           discrete_lagrangian, operator(+), operator(*)
  use operation_pairing   , only : pointwise_pairing
  use operation_family    , only : dirk, bdf, adams, chain

  implicit none

  real(dp), parameter :: T_final = 2.0_dp, nu_design = 1.0_dp, u_initial = 2.0_dp, v_initial = 0.0_dp
  real(dp), parameter :: exact = 1.0e-12_dp
  integer , parameter :: counts(5) = [21, 41, 81, 161, 321]

  ! the measures at each count: the exact laws, the Green formula, the
  ! multiplier against the field, and the sensitivities
  real(dp) :: law_1(5), law_2(5), lagrange(5), virtual(5), green(5), boundary(5), alone(5)
  real(dp) :: interior(5), staged(5), switch(5), last(5), window(5)
  real(dp) :: kappa_nu(5), expanded(5), continuous(5)
  real(dp) :: largest
  integer  :: i

  call set_verbosity(0)
  do i = 1, size(counts)
     call measured(counts(i), law_1(i), law_2(i), lagrange(i), virtual(i), green(i), boundary(i), alone(i), &
          & interior(i), staged(i), switch(i), last(i), window(i), kappa_nu(i), expanded(i), continuous(i))
  end do

  print '(a)', 'the continuous arrows on the two-point residual, relative to the terms, and the Green formula:'
  print '(a)', '     N       law 1       law 2    Lagrange     virtual       Green    boundary     u alone'
  do i = 1, size(counts)
     print '(i6, 7es12.3)', counts(i), law_1(i), law_2(i), lagrange(i), virtual(i), green(i), boundary(i), alone(i)
  end do
  print '(a)', 'the multiplier returned against the field lambda, relative to max |lambda|: in the interior'
  print '(a)', 't_k >= T/8, at k = 2 against lambda at its stage, at k = 8, the first instant of adams(2), at the'
  print '(a)', 'last instant, and in the window of bdf(2), k = 3 to 7:'
  print '(a)', '     N    interior       k = 2       k = 8       k = N    k = 3..7'
  do i = 1, size(counts)
     print '(i6, 5es12.3)', counts(i), interior(i), staged(i), switch(i), last(i), window(i)
  end do
  print '(a)', 'dJ/dnu: -kappa, the expansion along nu, and the continuous integral of lambda dr/dnu:'
  do i = 1, size(counts)
     print '(i6, 3es24.15)', counts(i), kappa_nu(i), expanded(i), continuous(i)
  end do

  ! the exact laws, at rounding
  largest = max(maxval(law_1), maxval(law_2), maxval(lagrange), maxval(virtual))
  print '(a, es12.2)', 'the largest difference of laws 1 to 3 on the jets = ', largest
  if (largest > exact) error stop 'pairing_and_stationarity: a law of the continuous arrows fails'

  ! the forward residual on the manifold of lambda: u alone, the
  ! two-point residual's state
  if (maxval(alone) > 1.0e-10_dp) then
     error stop 'pairing_and_stationarity: the forward residual is not the state of the two-point residual'
  end if

  ! law 4 discretely: the pairing read in the design by the reverse
  ! sweep against the expansion
  largest = maxval(abs(kappa_nu - expanded) / abs(expanded))
  print '(a, es12.2)', 'the largest difference of -kappa and the expansion = ', largest
  if (largest > 1.0e-10_dp) error stop 'pairing_and_stationarity: -kappa is not the derivative along nu'

  ! the orders at each refinement
  do i = 2, size(counts)
     associate (scale => log(real(counts(i) - 1, dp) / real(counts(i - 1) - 1, dp)))
       print '(a, i0, a, 5f7.2)', 'orders to ', counts(i), ' of the Green formula, the multiplier in the interior, &
            &at k = 2, at k = 8, at k = N: ', log(abs(green(i - 1) / green(i))) / scale, &
            & log(interior(i - 1) / interior(i)) / scale, log(staged(i - 1) / staged(i)) / scale, &
            & log(switch(i - 1) / switch(i)) / scale, log(last(i - 1) / last(i)) / scale
       if (log(abs(green(i - 1) / green(i))) / scale < 1.8_dp) then
          error stop 'pairing_and_stationarity: the Green formula is not met to the order of the quadrature'
       end if
       if (log(interior(i - 1) / interior(i)) / scale < 1.8_dp) then
          error stop 'pairing_and_stationarity: the multiplier returned is not the field'
       end if
       if (log(staged(i - 1) / staged(i)) / scale < 1.8_dp) then
          error stop 'pairing_and_stationarity: the multiplier of a step by stages is not the field at its stage'
       end if
       if (log(switch(i - 1) / switch(i)) / scale < 1.5_dp) then
          error stop 'pairing_and_stationarity: the multiplier where the family changes does not converge'
       end if
       if (log(last(i - 1) / last(i)) / scale < 0.8_dp) then
          error stop 'pairing_and_stationarity: the multiplier at the last instant does not converge'
       end if
     end associate
  end do

contains

  !===================================================================!
  ! Returns the measures of the audit at n graded instants: the exact
  ! laws on the jets of the two-point solution, the Green formula and
  ! its boundary terms, the multiplier of the discrete Lagrangian over
  ! the chain of families against the field lambda, and dJ/dnu three
  ! ways
  !===================================================================!

  subroutine measured(n, law_1, law_2, lagrange, virtual, green, boundary, alone, interior, staged, switch, &
       & last, window, kappa_nu, expanded, continuous)

    integer , intent(in)  :: n
    real(dp), intent(out) :: law_1, law_2, lagrange, virtual, green, boundary, alone
    real(dp), intent(out) :: interior, staged, switch, last, window, kappa_nu, expanded, continuous

    ! the two-point residual of the state and its adjoint
    type(continuous_manifold)   :: omega, domega_0, domega_T
    type(discrete_manifold)     :: omega_h
    type(continuous_field)      :: t, nu, u, u_t, u_tt, lambda, r, j, density, adjoint, rest
    type(continuous_field)      :: r_off, paired, unpaired, z, z_t, z_tt, left, right, flux, area, sensitivity
    type(continuous_field), allocatable :: terminal(:), ends(:)
    type(continuous_residual)   :: system, g_0, g_T, g_nu, two_point
    type(discrete_residual)     :: two_point_h
    type(discrete_field)        :: estimate, solution, lambda_h, a, b, c
    type(continuous_residual)   :: oscillator
    type(pointwise_pairing)     :: work
    type(continuous_field)      :: defect, rest_u
    type(continuous_residual)   :: forward
    type(discrete_residual)     :: forward_h
    type(discrete_field)        :: estimate_u, solution_u, u_one, u_two

    ! the discrete Lagrangian of the energy
    type(continuous_manifold)   :: omega_d, domega_d
    type(discrete_manifold)     :: omega_dh
    type(continuous_field)      :: t_d, nu_d, u_d, r_d, energy, mu_r, mu_g, kappa, rest_d
    type(continuous_residual)   :: r_term, g_term, d_term
    type(continuous_lagrangian) :: L_d
    type(discrete_lagrangian)   :: L_dh
    type(discrete_field)        :: estimate_d, solution_d, mu_h, kappa_h, energy_h

    real(dp), allocatable :: instants(:)
    real(dp) :: total(2), scale
    integer  :: k

    instants = [(T_final * (real(k - 1, dp) / real(n - 1, dp))**1.5_dp, k = 1, n)]

    ! THE CONTINUOUS ARROWS. The oscillator and its continuous adjoint,
    ! the stationarity of j + lambda r in u, with the initial data at 0
    ! and the natural conditions at T: one two-point residual, the
    ! design pinned
    omega    = continuous_manifold(time=interval(0.0_dp, T_final), design=parameter('nu', nu_design))
    domega_0 = omega % boundary(omega % coordinate('t'), 0.0_dp)
    domega_T = omega % boundary(omega % coordinate('t'), T_final)
    omega_h  = omega % discretize(time=points(instants), design=expansion(order=0))
    t      = omega % coordinate('t')
    nu     = omega % coordinate('nu')
    u      = omega % unknown('u', [t, nu])
    lambda = omega % unknown('lambda', [t, nu])
    u_t    = u % derivative([t])
    u_tt   = u % derivative([t, t])
    r        = u_tt - nu*(1.0_dp - u*u)*u_t + u
    j        = (u*u + u_t**2)/2.0_dp
    density  = j + lambda*r
    adjoint  = density % stationarity(u, t)
    terminal = density % boundary_terms(u, t)
    system = continuous_residual(omega,    [r, adjoint])
    g_0    = continuous_residual(domega_0, [u - u_initial, u_t - v_initial])
    g_T    = continuous_residual(domega_T, terminal)
    g_nu   = continuous_residual(omega % design(), [nu - nu_design])
    two_point   = system + g_0 + g_T + g_nu
    two_point_h = two_point % discretize(omega_h, time=chain([dirk(2)], from=[1]))
    rest     = continuous_field(omega, [u_initial, 0.0_dp])
    estimate = rest % discretize(omega_h)
    call two_point_h % minimize(estimate, solution)
    lambda_h = solution % fields(['lambda'])

    ! the forward residual alone on the same manifold, lambda declared
    ! after u: its unknowns are those its laws read, u alone, and its
    ! printed formula names lambda as read by no law
    forward    = continuous_residual(omega, [r]) + g_0 + g_nu
    if (any(forward % unknowns(read=.true.) /= ['u']) .or. any(forward % unknowns(read=.false.) /= ['lambda'])) then
       error stop 'pairing_and_stationarity: the forward residual names another state than u, or lambda as read'
    end if
    forward_h  = forward % discretize(omega_h, time=chain([dirk(2)], from=[1]))
    rest_u     = continuous_field(omega, [u_initial])
    estimate_u = rest_u % discretize(omega_h)
    call forward_h % minimize(estimate_u, solution_u)
    if (size(solution_u % name) /= 1) then
       error stop 'pairing_and_stationarity: the forward residual returned an unknown its laws do not read'
    end if
    u_one = solution_u % fields(['u'])
    u_two = solution % fields(['u'])
    alone = maxval(abs(u_one % value(:, 1) - u_two % value(:, 1))) / maxval(abs(u_two % value(:, 1)))

    ! law 1, on a residual that does not vanish at the solution
    r_off = r + u/3.0_dp
    paired = lambda*r_off
    left   = paired % stationarity(lambda, t)
    a = left % at(solution)
    b = r_off % at(solution)
    law_1 = maxval(abs(a % value - b % value)) / maxval(abs(b % value))

    ! law 2: the pairing of lambda with the stationarity in lambda is
    ! L less the part without a multiplier
    unpaired = j + lambda*r_off
    left  = unpaired % stationarity(lambda, t)
    left  = lambda*left
    right = unpaired - j
    a = left % at(solution)
    b = right % at(solution)
    law_2 = maxval(abs(a % value - b % value)) / maxval(abs(b % value))

    ! law 3: the Lagrange identity on the jets, and integrated, the
    ! Green formula
    z    = sin(3.0_dp*t) + t*t
    z_t  = z % derivative([t])
    z_tt = z % derivative([t, t])
    paired = lambda*r
    ends   = paired % boundary_terms(u, t)
    left   = paired % stationarity(u, t)
    left   = lambda*(r % partial(u)*z + r % partial(u_t)*z_t + r % partial(u_tt)*z_tt) - z*left
    flux   = ends(1)*z + ends(2)*z_t
    right  = flux % derivative([t])
    a = left % at(solution)
    b = right % at(solution)
    lagrange = maxval(abs(a % value - b % value)) / maxval(abs(a % value))

    ! law 3 as virtual work: the pointwise pairing of lambda with the
    ! oscillator, a law that does not read lambda, its virtual work on
    ! z the identity above with the sign of each side reversed
    oscillator = continuous_residual(omega, [r])
    work       = pointwise_pairing(lambda, oscillator % term(1))
    defect     = work % virtual_work(u, z, t)
    c          = defect % at(solution)
    virtual    = maxval(abs(c % value)) / maxval(abs(a % value))
    if (maxval(abs(c % value + a % value - b % value)) > exact * maxval(abs(a % value))) then
       error stop 'pairing_and_stationarity: the virtual work of the pairing is not the Lagrange identity'
    end if
    area = integral(left, over=omega % time())
    a = area % at(solution)
    call a % values(total(1:1))
    b = flux % at(solution)
    boundary = b % value(n, 1) - b % value(1, 1)
    green    = total(1) - boundary

    ! dJ/dnu by the continuous adjoint, the integral of lambda dr/dnu
    sensitivity = integral(lambda * r % partial(nu), over=omega % time())
    a = sensitivity % at(solution)
    call a % values(total(1:1))
    continuous = total(1)

    ! THE DISCRETE ARROWS. The Lagrangian of the energy over the chain
    ! dirk(2), bdf(2), adams(2) on the same instants, the expansion of
    ! order one along nu
    omega_d  = continuous_manifold(time=interval(0.0_dp, T_final), design=parameter('nu', nu_design))
    domega_d = omega_d % boundary(omega_d % coordinate('t'), 0.0_dp)
    omega_dh = omega_d % discretize(time=points(instants), design=expansion(order=1))
    t_d  = omega_d % coordinate('t')
    nu_d = omega_d % coordinate('nu')
    u_d  = omega_d % unknown('u', [t_d, nu_d])
    r_d  = u_d % derivative([t_d, t_d]) - nu_d*(1.0_dp - u_d*u_d)*u_d % derivative([t_d]) + u_d
    energy = integral((u_d*u_d + u_d % derivative([t_d])**2)/2.0_dp, over=omega_d % time())
    r_term = continuous_residual(omega_d,  [r_d])
    g_term = continuous_residual(domega_d, [u_d - u_initial, u_d % derivative([t_d]) - v_initial])
    d_term = continuous_residual(omega_d % design(), [nu_d - nu_design])
    mu_r   = r_term % multiplier('adjoint', [t_d, nu_d])
    mu_g   = g_term % multiplier('mu_g', [nu_d])
    kappa  = d_term % multiplier('kappa')
    L_d    = energy + mu_r*r_term + mu_g*g_term + kappa*d_term
    L_dh   = L_d % discretize(omega_dh, time=chain([(dirk(2), k = 1, 3), (bdf(2), k = 4, 7), &
         &                                          (adams(2), k = 8, n)], from=[(k, k = 1, n)]))
    rest_d     = continuous_field(omega_d, [u_initial])
    estimate_d = rest_d % discretize(omega_dh)
    call L_dh % minimize(estimate_d, solution_d)
    mu_h     = solution_d % fields(['adjoint'])
    kappa_h  = solution_d % fields(['kappa'])
    energy_h = energy % at(solution_d)
    call energy_h % values(total)
    kappa_nu = -kappa_h % value(1, 1)
    expanded = total(2)

    ! the multiplier returned against the field: at k = 2, the end of
    ! a step of dirk(2), the multiplier is the tableau's weighted mean
    ! over the stages, against lambda at the midpoint of the step, where
    ! the weighted mean of the abscissae lies, b . c = 1/2
    scale = maxval(abs(lambda_h % value(:, 1)))
    interior = 0.0_dp
    do k = 8, n - 1
       if (instants(k) < T_final/8.0_dp) cycle
       interior = max(interior, abs(mu_h % value(k, 1) - lambda_h % value(k, 1)) / scale)
    end do
    staged = abs(mu_h % value(2, 1) - (lambda_h % value(1, 1) + lambda_h % value(2, 1)) / 2.0_dp) / scale
    switch = abs(mu_h % value(8, 1) - lambda_h % value(8, 1)) / scale
    last   = abs(mu_h % value(n, 1) - lambda_h % value(n, 1)) / scale
    window = maxval(abs(mu_h % value(3:7, 1) - lambda_h % value(3:7, 1))) / scale

  end subroutine measured

end program pairing_and_stationarity
