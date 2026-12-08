!=====================================================================!
! A forced oscillator, whose law reads the time t explicitly,
!
!    q'' + q = sin(w t),   q(0) = 0,   q'(0) = 0,
!
! with the exact motion q(t) = (sin(w t) - w sin t) / (1 - w^2), and two
! objectives: G_square = int_0^T q^2 dt, which reads no t, and
! G_forced = int_0^T q sin(w t) dt, whose integrand reads t.
!
! It verifies the derivatives of a march in its instants for laws and
! integrands that read t:
!
!    partial    the partial dR/dt of a law that reads t, sin(w t) and the
!               sin^2 pulse clamped to an arc, against central
!               differences of its value, inside and outside the arc
!    instants   dG/dt_a at every interior instant a, by the expansion
!               that moves t_a (tangent) and by the multiplier of the
!               pin of the instants (adjoint), against central
!               differences of G on the instants moved, on dirk(4) and
!               on bdf(3) after a dirk(3) start, for both objectives
!    adaptive   the error estimate of Eq. (18), the instants placed to a
!               tolerance, against the error of G from the exact motion
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

program forced_oscillator

  use util_precision        , only : dp
  use util_verbosity        , only : set_verbosity
  use operation_manifold    , only : continuous_manifold, discrete_manifold, interval, points, parameter
  use operation_expansion   , only : expansion
  use operation_expression  , only : expression, partial_in_coordinate
  use util_derivative_terms , only : derivative_terms, symmetric_terms, coefficient
  use operation_field       , only : continuous_field, discrete_field, integral, sin, max, &
       &                             operator(+), operator(-), operator(*), operator(/)
  use operation_lagrangian  , only : continuous_residual, continuous_lagrangian, discrete_lagrangian, operator(+), &
       &                             operator(*), equidistribution
  use operation_family      , only : family, dirk, bdf, chain
  use operation_newton      , only : newton
  use operation_elimination , only : elimination
  use operation_dense_direct, only : dense_direct
  use operation_minimization, only : discrete_minimizer

  implicit none

  real(dp), parameter :: T_final = 6.0_dp, w_0 = 2.5_dp, pi = 3.141592653589793_dp
  character(len=16)   :: mode

  call set_verbosity(0)
  mode = 'instants'
  if (command_argument_count() >= 1) call get_command_argument(1, mode)

  select case (trim(mode))
  case ('partial')
     call partials()
  case ('instants')
     call instants_of('dirk', 'square')
     call instants_of('dirk', 'forced')
     call instants_of('bdf', 'square')
     call instants_of('bdf', 'forced')
  case ('adaptive')
     call adaptive('square')
     call adaptive('forced')
  case default
     error stop 'forced_oscillator: the mode is partial, instants or adaptive'
  end select

contains

  !-------------------------------------------------------------------!
  ! The partial in t of sin(w t) and of the sin^2 pulse of thrust F,
  ! start s and length l, clamped to its arc by two positive parts,
  ! against central differences of the value, at times inside and
  ! outside the arc
  !-------------------------------------------------------------------!

  subroutine partials()

    type(continuous_manifold)     :: manifold
    type(continuous_field)        :: t, forcing, phase, pulse
    type(expression)              :: law, rate
    type(derivative_terms)        :: nu(1), time, r
    type(derivative_terms), allocatable :: q(:)
    real(dp), allocatable         :: g(:), zero(:)
    real(dp), parameter           :: thrust = 2.0_dp, start = 1.5_dp, length = 2.0_dp, step = 1.0e-6_dp
    real(dp)                      :: at(7), symbolic, reverse, tangent, central, value, gd(1), gx(1), scale
    integer                       :: k, which

    manifold = continuous_manifold(time=interval(0.0_dp, T_final))
    t        = manifold % coordinate('t')
    forcing  = sin(w_0 * t)
    phase    = (max(0.0_dp, t - start) - max(0.0_dp, t - start - length)) / length
    pulse    = thrust * sin(pi * phase) * sin(pi * phase)
    at       = [0.7_dp, start, 1.9_dp, 2.5_dp, 3.3_dp, start + length, 4.6_dp]
    nu(1)    = symmetric_terms(0.0_dp, [0.0_dp], 1)

    print '(a)', 'partial: law, t, dR/dt by the tangent sweep (a time jet), by the reverse pass, symbolically, &
         &by central differences, largest difference over the scale'
    do which = 1, 2
       if (which == 1) law = forcing % graph(1)
       if (which == 2) law = pulse % graph(1)
       if (which == 1) scale = w_0
       if (which == 2) scale = thrust * pi / length
       rate = partial_in_coordinate(law, 1)
       allocate(q(0:law % num_components() - 1), source=symmetric_terms(0.0_dp, [0.0_dp], 1))
       allocate(g(0:law % num_components() - 1), zero(0:law % num_components() - 1), source=0.0_dp)
       do k = 1, size(at)
          time     = symmetric_terms(at(k), [1.0_dp], 1)
          r        = law % at_instant(q, nu, [at(k)], time_jet=time)
          tangent  = coefficient(r, 1)
          call law % gradient_at(zero, [0.0_dp], value, g, [at(k)], g_design=gd, g_position=gx)
          reverse  = gx(1)
          symbolic = rate % value_at([at(k)])
          central  = (law % value_at([at(k) + step]) - law % value_at([at(k) - step])) / (2.0_dp * step)
          print '(a, f6.2, 4es24.16, es10.2)', merge('sin(w t)  ', 'pulse     ', which == 1), at(k), tangent, &
               & reverse, symbolic, central, maxval(abs([tangent, reverse, symbolic] - central)) / scale
       end do
       deallocate(q, g, zero)
    end do

  end subroutine partials

  !-------------------------------------------------------------------!
  ! The oscillator's Lagrangian with the objective named: square,
  ! int q^2 dt, or forced, int q sin(w t) dt; G the objective alone
  !-------------------------------------------------------------------!

  subroutine oscillator(objective, manifold, L, G)

    character(len=*)           , intent(in)  :: objective
    type(continuous_manifold)  , intent(out) :: manifold
    type(continuous_lagrangian), intent(out) :: L
    type(continuous_field)     , intent(out) :: G

    type(continuous_field)    :: t, w, q, lambda_omega, lambda_ic, lambda_s
    type(continuous_residual) :: r_omega, r_ic, r_s

    manifold = continuous_manifold(time=interval(0.0_dp, T_final), design=[parameter('w', w_0)])
    t        = manifold % coordinate('t')
    w        = manifold % coordinate('w')
    q        = manifold % unknown('q', [t, w])
    r_s      = continuous_residual(manifold % design(), [w - w_0])
    lambda_s = r_s % multiplier('lambda_s')
    r_omega  = continuous_residual(manifold, [q % derivative([t, t]) + q - sin(w * t)])
    r_ic     = continuous_residual(manifold % boundary(t, 0.0_dp), [q - 0.0_dp, q % derivative([t])])
    if (objective == 'square') then
       G = integral(q * q, over=manifold % time())
    else
       G = integral(q * sin(w * t), over=manifold % time())
    end if
    lambda_omega = r_omega % multiplier('lambda_omega', [t, w])
    lambda_ic    = r_ic % multiplier('lambda_ic', [w])
    L            = G + lambda_omega * r_omega + lambda_ic * r_ic + lambda_s * r_s

  end subroutine oscillator

  !-------------------------------------------------------------------!
  ! The families of a march on n instants: dirk(4) on every step, or
  ! bdf(3) after the dirk(3) steps its history needs
  !-------------------------------------------------------------------!

  function families_of(kind, n) result(schemes)

    character(len=*), intent(in) :: kind
    integer         , intent(in) :: n
    type(chain)                  :: schemes

    type(family), allocatable :: steps(:)
    integer                   :: k

    allocate(steps(n))
    steps(1) = dirk(4)
    do k = 2, n
       if (kind == 'dirk') then
          steps(k) = dirk(4)
       else
          steps(k) = bdf(3)
          if (steps(k) % history_depth(1) > k - 1) steps(k) = dirk(3)
       end if
    end do
    schemes = chain(steps, from=[(k, k = 1, n)])

  end function families_of

  !-------------------------------------------------------------------!
  ! G on the instants t, and, when asked, dG/dt_a by the expansion that
  ! moves the instants along seeds (tangent, one column per seed) and
  ! by the multipliers of the pin of the instants (adjoint, minus them)
  !-------------------------------------------------------------------!

  subroutine march(kind, objective, t, G_value, seeds, tangent, adjoint)

    character(len=*), intent(in)            :: kind, objective
    real(dp)        , intent(in)            :: t(:)
    real(dp)        , intent(out)           :: G_value
    real(dp)        , intent(in) , optional :: seeds(:,:)
    real(dp)        , intent(out), optional :: tangent(:), adjoint(:)

    type(continuous_manifold)   :: manifold
    type(continuous_lagrangian) :: L
    type(continuous_field)      :: G, rest
    type(discrete_manifold)     :: manifold_bar
    type(discrete_lagrangian)   :: L_bar
    type(discrete_minimizer)    :: M_bar
    type(discrete_field)        :: estimate, solution, G_bar, pins
    integer                     :: a

    call oscillator(objective, manifold, L, G)
    if (present(seeds)) then
       manifold_bar = manifold % discretize(time=points(t), design=expansion(1, &
            & spread(spread(0.0_dp, 1, 1), 2, size(seeds, 2)), seeds))
    else
       manifold_bar = manifold % discretize(time=points(t), design=expansion(order=0))
    end if
    L_bar = L % discretize(manifold_bar, time=families_of(kind, size(t)))
    if (present(adjoint)) L_bar % instant_multiplier = 'pin of the instants'
    rest     = continuous_field(manifold, [0.0_dp])
    estimate = rest % discretize(manifold_bar)
    M_bar    = discrete_minimizer(L_bar, newton(elimination(dense_direct()), tolerance=1.0e-14_dp))
    call L_bar % minimize(estimate, solution, by=M_bar)

    G_bar   = G % at(solution)
    G_value = G_bar % value(1, 1)
    if (present(tangent)) tangent = G_bar % value(1, 2:1 + size(seeds, 2))
    if (present(adjoint)) then
       pins = solution % fields(['pin of the instants'])
       do a = 1, size(t)
          adjoint(a) = -pins % value(a, 1)
       end do
    end if

  end subroutine march

  !-------------------------------------------------------------------!
  ! dG/dt_a at every interior instant of a march on uniform instants:
  ! tangent, adjoint and central differences, and their largest
  ! relative differences
  !-------------------------------------------------------------------!

  subroutine instants_of(kind, objective)

    character(len=*), intent(in) :: kind, objective

    integer , parameter   :: n = 25
    real(dp), allocatable :: t(:), moved(:), seeds(:,:), tangent(:), adjoint(:), central(:)
    real(dp)              :: G_value, G_plus, G_minus, delta, scale, at, ac
    integer               :: a

    t = [(T_final * real(a - 1, dp) / real(n - 1, dp), a = 1, n)]
    allocate(seeds(n, n - 2), source=0.0_dp)
    do a = 2, n - 1
       seeds(a, a - 1) = 1.0_dp
    end do
    allocate(tangent(n - 2), adjoint(n), central(n - 2))
    call march(kind, objective, t, G_value, seeds=seeds, tangent=tangent)
    call march(kind, objective, t, G_value, adjoint=adjoint)

    ! central differences of the fourth order, at 1e-3 of a step
    delta = 1.0e-3_dp * (t(2) - t(1))
    do a = 2, n - 1
       moved = t
       moved(a) = t(a) + delta
       call march(kind, objective, moved, G_plus)
       moved(a) = t(a) - delta
       call march(kind, objective, moved, G_minus)
       central(a - 1) = 8.0_dp * (G_plus - G_minus)
       moved(a) = t(a) + 2.0_dp * delta
       call march(kind, objective, moved, G_plus)
       moved(a) = t(a) - 2.0_dp * delta
       call march(kind, objective, moved, G_minus)
       central(a - 1) = (central(a - 1) - (G_plus - G_minus)) / (12.0_dp * delta)
    end do

    scale = maxval(abs(central))
    at = maxval(abs(adjoint(2:n - 1) - tangent)) / scale
    ac = maxval(abs(adjoint(2:n - 1) - central)) / scale
    print '(a, a5, a, a7, a, es24.16, a, es10.2, a, es10.2, a, es10.2)', 'instants: ', kind, ' ', objective, &
         & '  G ', G_value, '  max|dG/dt|', scale, '  max|A-T|/max|C|', at, '  max|A-C|/max|C|', ac
    do a = 2, n - 1
       print '(a, i3, 3es24.16)', '   instant ', a, tangent(a - 1), adjoint(a), central(a - 1)
    end do

  end subroutine instants_of

  !-------------------------------------------------------------------!
  ! The instants placed to a tolerance by the error estimate of Eq.
  ! (18), on dirk(4), against the exact G
  !-------------------------------------------------------------------!

  subroutine adaptive(objective)

    character(len=*), intent(in) :: objective

    type(continuous_manifold)   :: manifold
    type(continuous_lagrangian) :: L
    type(continuous_field)      :: G, rest
    type(discrete_manifold)     :: manifold_bar
    type(discrete_lagrangian)   :: L_bar
    type(discrete_minimizer)    :: M_bar
    type(discrete_field)        :: estimate, solution, G_bar

    call oscillator(objective, manifold, L, G)
    manifold_bar = manifold % discretize(time=points(11), design=expansion(order=0))
    L_bar = L % discretize(manifold_bar, time=families_of('dirk', 11), &
         &                 placement=equidistribution(tolerance=1.0e-8_dp, pool=[dirk(4)]))
    rest     = continuous_field(manifold, [0.0_dp])
    estimate = rest % discretize(manifold_bar)
    M_bar    = discrete_minimizer(L_bar, newton(elimination(dense_direct()), tolerance=1.0e-14_dp))
    call set_verbosity(1)
    call L_bar % minimize(estimate, solution, by=M_bar)
    call set_verbosity(0)
    G_bar = G % at(solution)
    print '(a, a7, a, es24.16, a, es24.16, a, es10.2)', 'adaptive: ', objective, '  G ', G_bar % value(1, 1), &
         & '  exact ', exact_objective(objective), '  error ', exact_objective(objective) - G_bar % value(1, 1)

  end subroutine adaptive

  !-------------------------------------------------------------------!
  ! The exact objective, by the composite Gauss-Legendre rule of five
  ! points on 2000 panels of the exact motion
  !-------------------------------------------------------------------!

  real(dp) function exact_objective(objective)

    character(len=*), intent(in) :: objective

    real(dp), parameter :: node(5) = [-0.9061798459386640_dp, -0.5384693101056831_dp, 0.0_dp, &
         &                            0.5384693101056831_dp, 0.9061798459386640_dp]
    real(dp), parameter :: weight(5) = [0.2369268850561891_dp, 0.4786286704993665_dp, 0.5688888888888889_dp, &
         &                              0.4786286704993665_dp, 0.2369268850561891_dp]
    integer , parameter :: panels = 2000
    real(dp) :: h, x, q
    integer  :: k, i

    h = T_final / real(panels, dp)
    exact_objective = 0.0_dp
    do k = 1, panels
       do i = 1, 5
          x = (real(k, dp) - 0.5_dp + 0.5_dp * node(i)) * h
          q = (sin(w_0 * x) - w_0 * sin(x)) / (1.0_dp - w_0 * w_0)
          if (objective == 'square') then
             exact_objective = exact_objective + 0.5_dp * h * weight(i) * q * q
          else
             exact_objective = exact_objective + 0.5_dp * h * weight(i) * q * sin(w_0 * x)
          end if
       end do
    end do

  end function exact_objective

end program forced_oscillator
