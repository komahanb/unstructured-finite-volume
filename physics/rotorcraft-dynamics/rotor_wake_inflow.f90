!=====================================================================!
! THE INFLOW OF A ROTOR'S PRESCRIBED WAKE, AS LAWS, AGAINST ITS
! CLOSED FORM.
!
! Four blades' manifolds B_k = [0, T] x [r_c, R] and the wake's sheet
! W = [0, T] x [0, Phi] of the module rotor_wake, of one time. On each
! blade the bound circulation is given,
!
!   Gamma_k(t, r) = Gamma_0 (r / R) (1 + a (1 - cos psi_k(t))),
!
! psi_k the blade's azimuth, its law Gamma_k - Gamma_given = 0, and the
! wake's laws follow: the panels' circulations, the stations' inflows,
! the wakes' circulations travelling along the age, fed at phi = 0 and
! given at t = 0 (rotor_wake). Each manifold's Lagrangian pairs its
! laws with multipliers,
!
!   L_k = lambda_k . r_k,
!   L_W = lambda_W . r_W + lambda_edge . r_edge + lambda_start . r_start,
!
! and the join of the five images is made stationary.
!
! THE CLOSED FORM. The panels' circulations are gamma_kj(t) = Gamma_0
! (m_j / R) (1 + a (1 - cos psi_k(t))), m_j the panel's middle, and
! the wake's circulation is G_kj(t, phi) = gamma_kj(max(0, t - phi /
! Omega)), the panel's of the instant the element left the blade, and
! of t = 0 for the elements of the wake given at the start. So
!
!   nu_ki(t) = sum over l /= k and j of B_ki,lj gamma_lj(t)
!            + sum over l and b of integral over [0, Phi] of
!                K_ki,lb(t, phi) tau_lb(max(0, t - phi / Omega)) dphi,
!
! tau_lb = gamma_lb - gamma_l(b+1) the strength trailed at boundary b,
! computed here by Simpson's rule on 20 000 intervals split at the age
! Omega t, from the kernels stated in numbers.
!
! HART-II's rotor and flight: R = 2 m, r_c = 0.44 m, chord 0.121 m,
! Omega = 109.12 rad/s, precone 2.5 degrees, mu = 0.1508, shaft 5.3
! degrees aft, the thrust 3300 N at 1.225 kg/m^3; Gamma_0 = 3 m^2/s, a
! = 0.3. Equal panels; linear elements along the span and the age,
! the first instant from the data, bdf(1) at the second and bdf(2)
! after; Newton's method with elimination and a direct solve.
!
!     rotor_wake_inflow [panels] [revolutions of age] [steps a revolution]
!                       [revolutions marched] [points along the span]
!                       [grading]
!
! The defaults are 2 panels, 2 revolutions of age, 64 steps a
! revolution, 1 revolution marched, 4 elements a panel, so that the
! panels' edges are nodes (another count of points places them inside
! elements), and the grading 0 of the sheet's ages (rotor_wake). The
! sheet has as many elements as the march has steps over the wake's
! age.
!=====================================================================!

program rotor_wake_inflow

  use util_precision          , only : dp
  use util_verbosity          , only : set_verbosity
  use operation_manifold      , only : continuous_manifold, discrete_manifold, interval, region, points
  use operation_field         , only : continuous_field, discrete_field, cos, &
       &                               operator(+), operator(-), operator(*), operator(/)
  use operation_lagrangian    , only : continuous_residual, continuous_lagrangian, discrete_lagrangian, &
       &                               joined_lagrangian, operator(+), operator(*)
  use operation_family        , only : dirk, bdf, chain
  use operation_finite_element, only : finite_element
  use operation_newton        , only : newton
  use operation_elimination   , only : elimination
  use operation_dense_direct  , only : dense_direct
  use operation_minimization  , only : discrete_minimizer
  use view_residual           , only : formula
  use rotor_wake              , only : prescribed_wake

  implicit none

  real(dp), parameter :: pi = acos(-1.0_dp), tip = 2.0_dp, cut = 0.44_dp, chord = 0.121_dp, speed = 109.12_dp
  real(dp), parameter :: gamma_0 = 3.0_dp, a = 0.3_dp
  character(len=3), parameter :: azimuth(4) = ['0  ', '90 ', '180', '270']

  type(prescribed_wake)     :: wake
  type(continuous_manifold) :: omegas(4), edge, initial
  type(discrete_manifold)   :: omegas_h(4), sheet_h
  type(continuous_field)    :: t, r, tw, phi, bound(4), multiplier, multiplier_edge, multiplier_start, rest
  type(continuous_field), allocatable :: laws(:)
  type(continuous_field)    :: kernel
  type(continuous_residual) :: r_blade(4), r_sheet, r_edge, r_start
  type(continuous_lagrangian) :: L_blade(4), L_sheet
  type(discrete_lagrangian) :: L_h(5), L_joined
  type(discrete_minimizer)  :: M_h
  type(discrete_field)      :: estimates(5), solutions(5), nu_h, kernel_h
  type(chain)               :: march
  real(dp), allocatable     :: edges(:), x(:), zeros(:)
  real(dp) :: age, final_time, at_t, nu_exact, error, largest, scale, kernel_error, seconds(4)
  integer  :: panels, ages, steps, revolutions, num_instants, num_age, num_span, k, i, j, at, count_0, count_1, rate
  real(dp) :: gamma_largest, grading
  type(discrete_field) :: gamma_h

  panels      = nint(argument(1, 2.0_dp))
  ages        = nint(argument(2, 2.0_dp))
  steps       = nint(argument(3, 64.0_dp))
  revolutions = nint(argument(4, 1.0_dp))
  num_span    = nint(argument(5, real(4 * panels + 1, dp)))
  grading     = argument(6, 0.0_dp)
  age          = 2.0_dp * pi * ages
  final_time   = 2.0_dp * pi * revolutions / speed
  num_instants = steps * revolutions + 1
  num_age      = steps * ages + 1
  call system_clock(count_0, rate)

  ! the wake's panels, equal, and HART-II's flight
  edges = [(cut + (tip - cut) * j / real(panels, dp), j = 0, panels)]
  call wake % place(edges, speed=speed, chord=chord, precone=2.5_dp * pi / 180.0_dp, advance_ratio=0.1508_dp, &
       &            shaft_angle=5.3_dp * pi / 180.0_dp, thrust=3300.0_dp, density=1.225_dp, age=age, &
       &            viscosity=1.5e-5_dp, grading=grading)
  if (this_image() == 1) print '(a, f9.6, a, f9.6, a, f8.4, a)', 'lambda_0 = ', wake % lambda_0, '   mu_z = ', &
       & wake % mu_z, '   skew = ', wake % skew * 180.0_dp / pi, ' degrees'

  ! the blades: the bound circulation, then the wake's unknowns
  do k = 1, 4
     omegas(k) = continuous_manifold(time=interval(0.0_dp, final_time), space=region(interval(cut, tip)))
     t = omegas(k) % coordinate('t')
     bound(k) = omegas(k) % unknown('blade_' // trim(azimuth(k)) // '_bound')
     call wake % declare_on(omegas(k), k, 'blade_' // trim(azimuth(k)))
     omegas_h(k) = omegas(k) % discretize(time=points(num_instants), space=points(num_span))
  end do

  ! the sheet and its unknowns, then its faces
  call wake % declare_sheet(continuous_manifold(time=interval(0.0_dp, final_time), space=region(interval(0.0_dp, &
       &                    1.0_dp))), ['blade_0  ', 'blade_90 ', 'blade_180', 'blade_270'])
  tw  = wake % sheet % coordinate('t')
  phi = wake % sheet % coordinate('x')
  sheet_h = wake % sheet % discretize(time=points(num_instants), space=points(num_age))
  edge    = wake % sheet % boundary(phi, 0.0_dp)
  initial = wake % sheet % boundary(tw, 0.0_dp)

  ! each blade's laws paired with their multipliers
  do k = 1, 4
     t = omegas(k) % coordinate('t')
     r = omegas(k) % coordinate('x')
     laws = [bound(k) - gamma_0 * (r / tip) * (1.0_dp + a * (1.0_dp - cos(speed * t + (k - 1) * pi / 2.0_dp))), &
          &  wake % blade_laws(omegas(k), k, r, bound(k))]
     r_blade(k) = continuous_residual(omegas(k), laws)
     multiplier = r_blade(k) % multiplier('lambda_blade_' // trim(azimuth(k)), [t, r])
     L_blade(k) = multiplier * r_blade(k)
  end do

  ! the sheet's laws, at its edge and at the start, with theirs
  r_sheet = continuous_residual(wake % sheet, wake % sheet_laws())
  r_edge  = continuous_residual(edge, wake % edge_laws())
  r_start = continuous_residual(initial, wake % start_laws())
  multiplier       = r_sheet % multiplier('lambda_sheet', [tw, phi])
  multiplier_edge  = r_edge % multiplier('lambda_edge', [tw])
  multiplier_start = r_start % multiplier('lambda_start', [phi])
  L_sheet = multiplier * r_sheet + multiplier_edge * r_edge + multiplier_start * r_start
  call system_clock(count_1)
  seconds(1) = real(count_1 - count_0, dp) / rate
  if (this_image() == 1 .and. panels <= 2) then
     print '(a)', formula(L_blade(1))
     print '(a)', formula(L_sheet)
  end if

  ! the images and their join
  march = chain([dirk(2), bdf(1), (bdf(2), j = 3, num_instants)], from=[(j, j = 1, num_instants)])
  do k = 1, 4
     L_h(k) = L_blade(k) % discretize(omegas_h(k), time=march, space=finite_element(degree=1))
  end do
  L_h(5)   = L_sheet % discretize(sheet_h, time=march, space=finite_element(degree=1))
  L_joined = joined_lagrangian(L_h)
  call system_clock(count_0)
  seconds(2) = real(count_0 - count_1, dp) / rate

  ! the kernel at the sheet's points against its statement in numbers
  kernel   = wake % trailed_kernel(2, 1, 1, panels, tw, wake % age_of(phi))
  kernel_h = kernel % discretize(sheet_h)
  kernel_error = 0.0_dp
  scale = 0.0_dp
  do at = 1, sheet_h % num_points(), max(1, sheet_h % num_points() / 997)
     x = sheet_h % position(at)
     x(2) = (age / (1.0_dp + grading)) * (x(2) + grading * x(2)**2)
     kernel_error = max(kernel_error, abs(kernel_h % value(at, 1) - wake % trailed_value(2, 1, 1, panels, x(1), x(2))))
     scale = max(scale, abs(wake % trailed_value(2, 1, 1, panels, x(1), x(2))))
  end do
  if (this_image() == 1) print '(a, es10.2, a, es10.2)', 'the kernel at the sheet''s points less its numbers ', &
       & kernel_error, ', of a largest ', scale

  ! the march from zero estimates
  do k = 1, 4
     allocate(zeros(1 + 2 * panels), source=0.0_dp)
     rest = continuous_field(omegas(k), zeros)
     estimates(k) = rest % discretize(omegas_h(k))
     deallocate(zeros)
  end do
  allocate(zeros(12 * panels), source=0.0_dp)
  rest = continuous_field(wake % sheet, zeros)
  estimates(5) = rest % discretize(sheet_h)
  if (this_image() == 1) call set_verbosity(1)
  M_h = discrete_minimizer(L_joined, newton(elimination(dense_direct()), tolerance=1.0e-10_dp))
  call L_joined % minimize(estimates, solutions, by=M_h)
  call system_clock(count_1)
  seconds(3) = real(count_1 - count_0, dp) / rate

  ! the stations' inflows at eight instants of the last revolution
  ! against the closed form
  largest = 0.0_dp
  scale   = 0.0_dp
  gamma_largest = 0.0_dp
  do k = 1, 4
     do i = 1, panels
        gamma_h = solutions(k) % fields(['blade_' // trim(azimuth(k)) // '_circulation_' // numeral(i)])
        do j = 1, num_instants
           at = omegas_h(k) % point_of(j, 1)
           x  = omegas_h(k) % position(at)
           gamma_largest = max(gamma_largest, abs(gamma_h % value(at, 1) - circulation(k, i, x(1))))
        end do
        nu_h = solutions(k) % fields(['blade_' // trim(azimuth(k)) // '_inflow_' // numeral(i)])
        do j = num_instants - steps + steps / 8, num_instants, steps / 8
           at   = omegas_h(k) % point_of(j, 1)
           x    = omegas_h(k) % position(at)
           at_t = x(1)
           nu_exact = closed_form(k, i, at_t)
           error    = nu_h % value(at, 1) - nu_exact
           largest  = max(largest, abs(error))
           scale    = max(scale, abs(nu_exact))
           if (this_image() == 1 .and. (k == 1 .or. panels <= 2)) print '(a, a, a, i0, a, f9.6, a, f11.7, a, f11.7, &
                & a, es10.2)', 'blade ', trim(azimuth(k)), ' station ', i, '  t = ', at_t, '  nu = ', &
                & nu_h % value(at, 1), '  closed form ', nu_exact, '  less ', error
        end do
     end do
  end do
  call system_clock(count_0)
  seconds(4) = real(count_0 - count_1, dp) / rate
  if (this_image() == 1) then
     print '(a, i0, a, i0, a, i0, a, i0, a, i0)', 'panels ', panels, '   revolutions of age ', ages, &
          & '   steps a revolution ', steps, '   points along the age ', num_age, '   along the span ', num_span
     print '(a, es10.2)', 'largest |gamma - closed form| ', gamma_largest
     print '(a, es10.2, a, es10.2)', 'largest |nu - closed form| ', largest, ', of a largest |nu| ', scale
     print '(a, 4f9.2)', 'seconds: statement, images, march, closed form ', seconds
  end if

contains

  ! the closed form of station i of blade k at the time at_t
  real(dp) function closed_form(k, i, at_t)
    integer , intent(in) :: k, i
    real(dp), intent(in) :: at_t
    integer  :: l, j, b
    real(dp) :: split
    closed_form = 0.0_dp
    do l = 1, 4
       if (l /= k) then
          do j = 1, panels
             closed_form = closed_form + wake % bound_value(k, i, l, j) * circulation(l, j, at_t)
          end do
       end if
       split = min(age, speed * at_t)
       do b = 0, panels
          closed_form = closed_form + simpson(k, i, l, b, 0.0_dp, split, at_t) + simpson(k, i, l, b, split, age, at_t)
       end do
    end do
  end function closed_form

  ! Simpson's rule of K tau over [lower, upper], 10 000 intervals
  real(dp) function simpson(k, i, l, b, lower, upper, at_t)
    integer , intent(in) :: k, i, l, b
    real(dp), intent(in) :: lower, upper, at_t
    integer, parameter :: n = 10000
    real(dp) :: h, s, f, w
    integer  :: m
    simpson = 0.0_dp
    if (upper <= lower) return
    h = (upper - lower) / n
    do m = 0, n
       s = lower + m * h
       f = wake % trailed_value(k, i, l, b, at_t, s) * strength(l, b, max(0.0_dp, at_t - s / speed))
       w = merge(1.0_dp, merge(4.0_dp, 2.0_dp, mod(m, 2) == 1), m == 0 .or. m == n)
       simpson = simpson + w * f
    end do
    simpson = simpson * h / 3.0_dp
  end function simpson

  ! the strength trailed at boundary b of blade l at the time s
  real(dp) function strength(l, b, s)
    integer , intent(in) :: l, b
    real(dp), intent(in) :: s
    strength = 0.0_dp
    if (b >= 1) strength = strength + circulation(l, b, s)
    if (b < panels) strength = strength - circulation(l, b + 1, s)
  end function strength

  ! the circulation of panel j of blade l at the time s
  real(dp) function circulation(l, j, s)
    integer , intent(in) :: l, j
    real(dp), intent(in) :: s
    circulation = gamma_0 * (wake % middles(j) / tip) * (1.0_dp + a * (1.0_dp - cos(speed * s + (l - 1) * pi / 2.0_dp)))
  end function circulation

  function numeral(n) result(s)
    integer, intent(in)           :: n
    character(len=:), allocatable :: s
    character(len=12) :: buffer
    write(buffer, '(i0)') n
    s = trim(buffer)
  end function numeral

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

end program rotor_wake_inflow
