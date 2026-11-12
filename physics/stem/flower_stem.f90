!=====================================================================!
! THE STEM OF A FLOWER, ITS RADIUS ALONG ITS LENGTH FOUND BY THE
! STATIONARITY OF ONE LAGRANGIAN.
!
! The stem rises from the ground to its head, x from 0 at the foot to
! l at the head. It is n spans of equal length, each a solid round
! section of its own radius. The head weighs P and bears the drag of
! the wind, F = rho_air U^2 C_d pi a^2 / 2, a the radius of the head
! as a disc facing the wind.
!
! The stem's material has the modulus E and the density rho:
!
!      EI(x) = E pi r(x)^4 / 4,     A(x) = pi r(x)^2,
!      N(x)  = P + rho g (the integral of A from x to l),
!
! N the weight that the stem bears at x, its own above x and the
! head's.
!
! The margin. The stem buckles where the weight times lambda_b sets a
! mode in balance. The mode is theta(x) = w'(x), the slope of the
! stem's deflection, clamped at the foot and free of moment at the
! head:
!
!      (EI theta')' + lambda_b N theta = 0,   theta(0) = 0,
!      EI theta'(l) = 0.
!
! The least lambda_b is the margin, the multiple of the weight at
! which the stem buckles. These laws leave the mode's scale free, and
! the law
!
!      integral of N theta^2 - 1 = 0
!
! fixes it, so that theta and lambda_b are the unknowns of the three
! laws. The law in theta is stated in flux form, the flux EI theta',
! and tested on the linear elements by parts. So the flux passes from
! span to span where the radius jumps, and the head, where no law is
! stated, is free of moment, the natural condition of the flux form.
! lambda_b is an unknown of time alone, its law the normalization.
!
! The stress. At the foot of span k the head's weight and the moment
! of the wind's drag there, M_k = F (l - x_k), x_k the foot of span k,
! stress the section by
!
!      sigma_k = P / (pi r_k^2) + 4 M_k / (pi r_k^3).
!
! The design. The radius of span k is r_k = r_s q_k, the coordinate q_k
! of the design. r_s is the radius at which the head alone, on a stem
! of no weight, buckles at s_f times its weight, s_f P = pi^2 E I_s /
! (4 l^2), Greenhill's column, and V_s = pi r_s^2 l.
!
! The Lagrangian. The objective is the volume of the stem, V / V_s. The
! margin is at least s_f and the stress at most sigma_max in each span:
!
!      L = V / V_s + <psi, eigen law> + <psi_0, theta(0)>
!            + mu_b (1 - lambda_b / s_f)
!            + sum_k mu_k (sigma_k / sigma_max - 1),
!
! psi the multipliers of the law in theta and of the normalization,
! psi_0 of the clamp, mu_b >= 0 of the margin and mu_k >= 0 of each
! span's stress. Its stationarity in each q_k, for a span off its
! stress bound,
!
!      dV/dq_k / V_s = (mu_b / s_f) d lambda_b / dq_k,
!
! states that the volume added to a span is mu_b / s_f times the
! margin it returns, the same in every such span. mu_b / s_f is V_s
! times the volume the stem needs for each unit of margin demanded.
!
! The uniform stem is the same Lagrangian with one coordinate q for
! every span. The program finds it first, and then the stem of a
! radius to each span from it. The saving is 1 - V / V_uniform.
!
! The problem is static. Following the cantilever, it is stated over
! the time [0, 1] at 2 instants, the laws at each, so that an integral
! over omega is that over the length.
!
! With analysis = margin the program finds the margin of the stem of
! one radius in every span, and the rate of the margin along each
! span's radius. Each coordinate is pinned at its value by q_k - q_0 =
! 0, paired with pi_k, and the objective is lambda_b, so that
!
!      L = lambda_b + <psi, eigen law> + <psi_0, theta(0)>
!            + sum_k pi_k (q_k - q_0),
!
! and pi_k = -d lambda_b / dq_k by the stationarity in q_k.
!
! The setup. Each entry is declared once with its group, its default,
! its bounds and its meaning (telemetry_link). Each argument is
! name=value, or a file of such lines; with --describe the program
! writes its entries as JSON and stops.
!
!      flower_stem wind_speed=14 elements=4
!
! The records. The program writes flower_stem.jsonl, one JSON object a
! line: the setup received; with a design the uniform stem, the stem
! found and each span's radius, stress and multiplier; with
! analysis = margin the margin and its rate along each span.
!
! Measured. With analysis = margin, density = 0 and the radius r_s,
! Greenhill's column, the margin is 2.000178, 2.0000446, 2.0000112 and
! 2.0000028 at 2, 4, 8 and 16 elements a span, the error falling by
! 4.00 at each halving. There lambda_b grows as r^4, and the 24 rates
! sum to 4 lambda_b / r = 3256.15. With the weight and r = 2.6765 mm
! the margin at 8 and 16 elements, extrapolated in the square of the
! element, is 1.99948208, and so is that of the page's own lumped
! discretization from 8, 16 and 32 parts a span. The rates along the
! first and the last span tend to 284.8787 and -56.8754 in both.
! The design at rest, at the defaults: the uniform stem of 2.6766985
! mm in 5 iterates, then the stem found in 26, the saving 21.9635%,
! mu_b V_s / V = 0.530254, no span at its stress; at 16 elements
! 21.9620% and 0.530256 against the page's limit 21.9616% and
! 0.530256. At 14 m/s the uniform stem is the stress's, 2.9399459 mm,
! and the stem found takes 47 iterates, spans 1 to 6 and 24 at their
! stress, the saving 35.1703%; at 16 elements 35.1691% and mu_b V_s /
! V = 0.492542 against the page's 35.1688% and 0.492548. The runs take
! 9.1 s and 16.5 s.
! The estimate of the margin is 0: from s_f, at 14 m/s the march at
! some designs of the iteration found the second mode, of a margin
! near 2.9, where the first was near 1.1, and the iteration stalled.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

program flower_stem

  use util_precision        , only : dp
  use util_verbosity        , only : set_verbosity
  use operation_manifold    , only : continuous_manifold, discrete_manifold, interval, region, points, parameter
  use operation_expansion   , only : expansion
  use operation_field       , only : continuous_field, discrete_field, integral, heaviside, sin, &
       &                             operator(+), operator(-), operator(*), operator(/), operator(**)
  use operation_lagrangian  , only : continuous_residual, continuous_lagrangian, discrete_lagrangian, &
       &                             operator(+), operator(*)
  use operation_family      , only : dirk, chain
  use operation_finite_element, only : finite_element
  use operation_newton      , only : newton
  use operation_dense_direct, only : dense_direct
  use operation_minimization, only : discrete_minimizer
  use view_residual         , only : tree
  use telemetry_link        , only : command, downlink

  implicit none

  real(dp), parameter :: pi = acos(-1.0_dp), gravity = 9.81_dp

  type(command)  :: setup
  type(downlink) :: link
  real(dp) :: length, head_mass, head_radius, modulus, density, safety, stress_most, wind_speed
  real(dp) :: drag_coefficient, air_density, radius, P, F, r_s, V_s
  integer  :: spans, elements, most, k
  logical  :: margin_only

  ! the results of a design: the coordinates found, the margin, its
  ! multiplier, each span's stress and its multiplier, V / V_s
  real(dp), allocatable :: q_uniform(:), q_found(:), mu_stress(:), stress(:), rate(:)
  real(dp)              :: margin, mu_margin, volume, volume_uniform, margin_uniform, mu_uniform
  logical               :: converged, converged_uniform

  call setup % declare('length', 'stem', 0.6_dp, 'l: the length of the stem from the ground to the head, in m', &
       &               low=0.0_dp, open_low=.true.)
  call setup % declare('spans', 'stem', 24, 'n: the spans of the stem, each of its own radius', low=1)
  call setup % declare('head_mass', 'stem', 0.01_dp, 'the mass of the head, in kg', low=0.0_dp, open_low=.true.)
  call setup % declare('head_radius', 'stem', 0.03_dp, 'a: the radius of the head as a disc facing the wind, &
       &in m', low=0.0_dp)
  call setup % declare('modulus', 'stem', 1.0e9_dp, 'E: the modulus of the stem, in Pa', low=0.0_dp, &
       &               open_low=.true.)
  call setup % declare('density', 'stem', 1000.0_dp, 'rho: the density of the stem, in kg/m^3', low=0.0_dp)
  call setup % declare('safety', 'laws', 2.0_dp, 's_f: the least margin, the multiple of the weight at which &
       &the stem may buckle', low=0.0_dp, open_low=.true.)
  call setup % declare('stress_most', 'laws', 10.0e6_dp, 'sigma_max: the largest stress at the foot of a span, &
       &in Pa', low=0.0_dp, open_low=.true.)
  call setup % declare('wind_speed', 'laws', 0.0_dp, 'U: the speed of the wind on the head, in m/s', low=0.0_dp)
  call setup % declare('drag_coefficient', 'laws', 1.0_dp, 'C_d: the drag coefficient of the head', low=0.0_dp)
  call setup % declare('air_density', 'laws', 1.2_dp, 'rho_air: the density of the air, in kg/m^3', low=0.0_dp)
  call setup % declare('elements', 'discretization', 8, 'the linear elements of each span', low=1)
  call setup % declare('analysis', 'design', 'design', [character(len=6) :: 'design', 'margin'], 'design: the &
       &uniform stem of least volume, then the stem of a radius to each span of least volume. margin: the &
       &margin of the stem of one radius in every span and its rate along each span''s radius')
  call setup % declare('radius', 'design', 0.0_dp, 'with analysis = margin, the radius of every span, in m; 0: &
       &r_s, the radius at which the head alone buckles at s_f times its weight', low=0.0_dp, &
       &               applies='analysis=margin')
  call setup % declare('design_iterations', 'design', 50, 'the most iterates of the design iteration. Where &
       &the iteration ends there short of its tolerance, the program prints that it did and reports the last &
       &design it accepted', low=1)
  call setup % receive('flower_stem')

  length           = setup % number('length')
  spans            = setup % whole('spans')
  head_mass        = setup % number('head_mass')
  head_radius      = setup % number('head_radius')
  modulus          = setup % number('modulus')
  density          = setup % number('density')
  safety           = setup % number('safety')
  stress_most      = setup % number('stress_most')
  wind_speed       = setup % number('wind_speed')
  drag_coefficient = setup % number('drag_coefficient')
  air_density      = setup % number('air_density')
  elements         = setup % whole('elements')
  margin_only      = setup % word('analysis') == 'margin'
  radius           = setup % number('radius')
  most             = setup % whole('design_iterations')

  ! the head's weight and drag, and the scales of the radius and the
  ! volume: Greenhill's column of no weight under the head
  P   = head_mass * gravity
  F   = 0.5_dp * air_density * wind_speed**2 * drag_coefficient * pi * head_radius**2
  r_s = (4.0_dp * (4.0_dp * safety * P * length**2 / (pi**2 * modulus)) / pi)**0.25_dp
  V_s = pi * r_s**2 * length
  if (radius == 0.0_dp) radius = r_s

  if (this_image() == 1) then
     call set_verbosity(1)
     call link % open('flower_stem.jsonl')
     call setup % send(link)
  end if

  allocate(stress(spans), mu_stress(spans), rate(spans))
  if (margin_only) then
     call margin_of(radius / r_s, margin, rate)
     if (this_image() /= 1) stop
     print '(a, i0, a, i0, a)', 'the margin of the stem of ', spans, ' spans, ', elements, ' elements each'
     print '(a, es24.16)', 'r, the radius of every span   = ', radius
     print '(a, es24.16)', 'r_s, Greenhill''s at s_f       = ', r_s
     print '(a, es24.16)', 'lambda_b, the margin           = ', margin
     print '(a)', '   k          foot     d lambda_b / dr_k'
     do k = 1, spans
        print '(i4, f14.6, es22.12)', k, (k - 1) * length / spans, rate(k) / r_s
     end do
     call link % begin('margin')
     call link % put('radius', radius)
     call link % put('lambda_b', margin)
     call link % send()
     do k = 1, spans
        call link % begin('span')
        call link % put('k', k)
        call link % put('foot', (k - 1) * length / spans)
        call link % put('rate', rate(k) / r_s)
        call link % send()
     end do
     stop
  end if

  ! the uniform stem, one coordinate for every span, from r_s; then a
  ! radius to each span, from the uniform stem
  allocate(q_uniform(1), q_found(spans))
  call design([1.0_dp], q_uniform, margin_uniform, mu_uniform, mu_stress, volume_uniform, converged_uniform)
  call design(spread(q_uniform(1), 1, spans), q_found, margin, mu_margin, mu_stress, volume, converged)
  do k = 1, spans
     stress(k) = stress_of(r_s * q_found(k), k)
  end do

  if (this_image() /= 1) stop
  print '(a, i0, a, i0, a, f7.3, a)', 'the stem: ', spans, ' spans, ', elements, ' elements each, the wind ', &
       & wind_speed, ' m/s'
  print '(a, es24.16)', 'r_s, Greenhill''s at s_f        = ', r_s
  print '(a, es24.16)', 'the uniform stem: r            = ', r_s * q_uniform(1)
  print '(a, es24.16)', '                  lambda_b     = ', margin_uniform
  print '(a, es24.16)', '                  mu_b         = ', mu_uniform
  print '(a, es24.16)', 'the stem found:   V / V_s      = ', volume
  print '(a, es24.16)', '                  V / V_uniform= ', volume / volume_uniform
  print '(a, es24.16)', '                  the saving   = ', 1.0_dp - volume / volume_uniform
  print '(a, es24.16)', '                  lambda_b     = ', margin
  print '(a, es24.16)', '                  mu_b         = ', mu_margin
  print '(a, es24.16)', '                  mu_b V_s / V = ', mu_margin / volume
  print '(a)', '   k          foot        radius   sigma/sigma_max          mu_k'
  do k = 1, spans
     print '(i4, f14.6, es14.6, f18.6, es14.5)', k, (k - 1) * length / spans, r_s * q_found(k), &
          & stress(k) / stress_most, mu_stress(k)
  end do
  call draw(q_found)

  call link % begin('uniform')
  call link % put('radius', r_s * q_uniform(1))
  call link % put('volume', volume_uniform * V_s)
  call link % put('lambda_b', margin_uniform)
  call link % put('mu_b', mu_uniform)
  call link % put('ended', trim(merge('stationary   ', 'most_iterates', converged_uniform)))
  call link % send()
  call link % begin('response')
  call link % put('volume', volume * V_s)
  call link % put('saving', 1.0_dp - volume / volume_uniform)
  call link % put('lambda_b', margin)
  call link % put('mu_b', mu_margin)
  call link % put('ended', trim(merge('stationary   ', 'most_iterates', converged)))
  call link % send()
  do k = 1, spans
     call link % begin('span')
     call link % put('k', k)
     call link % put('foot', (k - 1) * length / spans)
     call link % put('radius', r_s * q_found(k))
     call link % put('stress', stress(k))
     call link % put('mu', mu_stress(k))
     call link % send()
  end do

contains

  !===================================================================!
  ! The stress at the foot of span k of the radius r
  !===================================================================!

  pure function stress_of(r, k) result(sigma)

    real(dp), intent(in) :: r
    integer , intent(in) :: k
    real(dp)             :: sigma

    sigma = P / (pi * r**2) + 4.0_dp * F * (length - (k - 1) * length / spans) / (pi * r**3)

  end function stress_of

  !===================================================================!
  ! The manifold of the stem with a coordinate for each span or one for
  ! every span, the coordinates starting at start; the radius in units
  ! of r_s, the weight borne and the eigen law with its clamp
  !===================================================================!

  subroutine stem_laws(start, omega, omega_h, q, a, eigen, clamp, lambda_b, estimate)

    real(dp)                 , intent(in)  :: start(:)
    type(continuous_manifold), intent(out) :: omega
    type(discrete_manifold)  , intent(out) :: omega_h
    type(continuous_field), allocatable, intent(out) :: q(:)
    type(continuous_field)   , intent(out) :: a, lambda_b
    type(continuous_residual), intent(out) :: eigen, clamp
    type(discrete_field)     , intent(out) :: estimate

    type(continuous_manifold) :: foot
    type(continuous_field)    :: t, x, theta, N, EI, flux, chi, above, start_field
    character(len=8)          :: names(size(start))
    real(dp)                  :: bottom, top, scale
    integer                   :: g, groups

    groups = size(start)
    do g = 1, groups
       write(names(g), '(a, i2.2)') 'q_', g
    end do
    omega   = continuous_manifold(time=interval(0.0_dp, 1.0_dp), space=region(interval(0.0_dp, length)), &
         &                        design=[(parameter(trim(names(g)), start(g)), g = 1, groups)])
    omega_h = omega % discretize(time=points(2), space=points(spans * elements + 1), design=expansion(order=0))
    t       = omega % coordinate('t')
    x       = omega % coordinate('x')
    foot    = omega % boundary(x, 0.0_dp)
    q       = [(omega % coordinate(trim(names(g))), g = 1, groups)]

    ! a, the radius in units of r_s, and N, the weight borne: coordinate
    ! g is the radius of its spans from bottom to top, and above is the
    ! length of them above x
    a = 0.0_dp * x
    N = P + 0.0_dp * x
    do g = 1, groups
       bottom = (g - 1) * length / groups
       top    = g * length / groups
       chi    = heaviside(x - bottom) - heaviside(x - top)
       above  = (top - bottom) * heaviside(bottom - x) + (top - x) * chi
       a      = a + q(g) * chi
       N      = N + (density * gravity * pi * r_s**2) * (q(g)**2 * above)
    end do
    EI = (modulus * pi * r_s**4 / 4.0_dp) * a**4

    ! the eigen law in flux form with its normalization, and the clamp
    theta    = omega % unknown('theta')
    lambda_b = omega % unknown('lambda_b', [t])
    flux     = EI * theta % derivative([x])
    eigen    = continuous_residual(omega, [flux % derivative([x]) + lambda_b * N * theta, &
         &                                 integral(N * theta**2, over=omega % space()) - 1.0_dp])
    clamp    = continuous_residual(foot, [theta])

    ! the estimate: the mode of Greenhill's column, scaled by the mean
    ! weight borne at the start, and the margin 0. From lambda_b = 0
    ! Newton's first step is theta = K^-1 M theta scaled, a step of
    ! inverse iteration, which favours the least eigenvalue; from
    ! lambda_b = s_f it would favour the eigenvalue nearest s_f, the
    ! second mode's where the design brings the first below s_f
    scale       = sqrt(2.0_dp / ((P + 0.5_dp * density * gravity * pi * (r_s * start(1))**2 * length) * length))
    start_field = continuous_field(omega, [scale * sin((pi / (2.0_dp * length)) * x), 0.0_dp * t])
    estimate    = start_field % discretize(omega_h)

  end subroutine stem_laws

  !===================================================================!
  ! The stem of least volume from the coordinates start: one for every
  ! span, or one for each. Returns the coordinates found, the margin
  ! and its multiplier, each span's stress multiplier and V / V_s.
  !===================================================================!

  subroutine design(start, found, margin, mu_margin, mu_stress, volume, converged)

    real(dp), intent(in)  :: start(:)
    real(dp), intent(out) :: found(:), margin, mu_margin, mu_stress(:), volume
    logical , intent(out) :: converged

    type(continuous_manifold)   :: omega
    type(discrete_manifold)     :: omega_h
    type(continuous_field), allocatable :: q(:)
    type(continuous_field)      :: a, lambda_b, objective, psi, psi_0, mu_b, mu_k
    type(continuous_residual)   :: eigen, clamp, margin_law, stress_law
    type(continuous_lagrangian) :: Lagrangian
    type(discrete_lagrangian)   :: L_h
    type(discrete_minimizer)    :: M_h
    type(discrete_field)        :: estimate, solution, functional, field
    character(len=8)            :: names(size(start))
    real(dp)                    :: values(1), c_head
    integer                     :: g, k, groups

    groups = size(start)
    call stem_laws(start, omega, omega_h, q, a, eigen, clamp, lambda_b, estimate)

    ! the objective V / V_s, the margin at least s_f, and the stress at
    ! most sigma_max at the foot of each span, its radius r_s q_g
    objective  = integral(a**2 / length, over=omega)
    margin_law = continuous_residual(omega % design(), [integral((1.0_dp - lambda_b / safety) / length, over=omega)], &
         &                           inequality=.true.)
    c_head     = P / (pi * r_s**2 * stress_most)
    stress_law = continuous_residual(omega % design(), [(c_head / q(group_of(k, groups))**2 &
         &         + (4.0_dp * F * (length - (k - 1) * length / spans) / (pi * r_s**3 * stress_most)) &
         &         / q(group_of(k, groups))**3 - 1.0_dp, k = 1, spans)], inequality=.true.)

    psi        = eigen      % multiplier('psi')
    psi_0      = clamp      % multiplier('psi_0')
    mu_b       = margin_law % multiplier('mu_b')
    mu_k       = stress_law % multiplier('mu_k')
    Lagrangian = objective + psi*eigen + psi_0*clamp + mu_b*margin_law + mu_k*stress_law

    L_h = Lagrangian % discretize(omega_h, time=chain([dirk(2), dirk(2)], from=[1, 2]), space=finite_element(degree=1))
    M_h = discrete_minimizer(L_h, newton(dense_direct(equilibrated=.true., block_triangular=.true.)), &
         &                   design_iterations=most)
    if (this_image() == 1) print '(a)', tree(M_h)
    call L_h % minimize(estimate, solution, by=M_h, converged=converged)

    do g = 1, groups
       write(names(g), '(a, i2.2)') 'q_', g
    end do
    field = solution % fields(names)
    do g = 1, groups
       found(g) = field % value(1, g)
    end do
    field  = solution % fields(['lambda_b'])
    margin = field % value(1, 1)
    field  = solution % fields(['mu_b'])
    mu_margin = field % value(1, 1)
    field  = solution % fields(['mu_k'])
    do k = 1, spans
       mu_stress(k) = field % value(1, k)
    end do
    functional = objective % at(solution)
    call functional % values(values)
    volume = values(1)

  end subroutine design

  !===================================================================!
  ! The margin of the stem of the radius r_s q0 in every span, and its
  ! rate along each span's coordinate, by the pins of the coordinates
  !===================================================================!

  subroutine margin_of(q0, margin, rate)

    real(dp), intent(in)  :: q0
    real(dp), intent(out) :: margin, rate(:)

    type(continuous_manifold)   :: omega
    type(discrete_manifold)     :: omega_h
    type(continuous_field), allocatable :: q(:)
    type(continuous_field)      :: a, lambda_b, objective, psi, psi_0, pi_k
    type(continuous_residual)   :: eigen, clamp, pin
    type(continuous_lagrangian) :: Lagrangian
    type(discrete_lagrangian)   :: L_h
    type(discrete_minimizer)    :: M_h
    type(discrete_field)        :: estimate, solution, field
    integer                     :: k

    call stem_laws(spread(q0, 1, spans), omega, omega_h, q, a, eigen, clamp, lambda_b, estimate)
    objective  = integral(lambda_b / length, over=omega)
    pin        = continuous_residual(omega % design(), [(q(k) - q0, k = 1, spans)])
    psi        = eigen % multiplier('psi')
    psi_0      = clamp % multiplier('psi_0')
    pi_k       = pin   % multiplier('pi_k')
    Lagrangian = objective + psi*eigen + psi_0*clamp + pi_k*pin

    L_h = Lagrangian % discretize(omega_h, time=chain([dirk(2), dirk(2)], from=[1, 2]), space=finite_element(degree=1))
    M_h = discrete_minimizer(L_h, newton(dense_direct(equilibrated=.true., block_triangular=.true.)))
    if (this_image() == 1) print '(a)', tree(M_h)
    call L_h % minimize(estimate, solution, by=M_h)

    field  = solution % fields(['lambda_b'])
    margin = field % value(1, 1)
    field  = solution % fields(['pi_k'])
    do k = 1, spans
       rate(k) = -field % value(1, k)
    end do

  end subroutine margin_of

  !===================================================================!
  ! The coordinate of span k where groups coordinates share the spans
  ! in order: one for every span, or one for each
  !===================================================================!

  pure function group_of(k, groups) result(g)

    integer, intent(in) :: k, groups
    integer             :: g

    g = (k - 1) * groups / spans + 1

  end function group_of

  !===================================================================!
  ! Draws the stem found, each span's radius as a bar of its share of
  ! the largest
  !===================================================================!

  subroutine draw(found)

    real(dp), intent(in) :: found(:)

    character(len=40) :: bar
    integer           :: k, w

    print '(a)', 'the stem found, the head at the top, each span''s radius over the largest'
    do k = spans, 1, -1
       w = nint(40.0_dp * found(k) / maxval(found))
       bar = repeat('#', w)
       print '(a, a)', '|', bar
    end do

  end subroutine draw

end program flower_stem
