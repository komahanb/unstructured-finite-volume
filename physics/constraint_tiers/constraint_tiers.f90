!=====================================================================!
! The tiers of a condition, stacked: the pendulum of unit length and
! mass in Cartesian coordinates, q = (x, y), in the first-order form
! of multibody_dynamics,
!
!    q' - v + G mu     = 0      kinematics, mu the multiplier of tier 0
!    v' - a + G nu     = 0      rates,      nu the multiplier of tier 1
!    a + g e_y + G lam = 0      motion,     lam the multiplier of the top tier
!
! with G = q and the condition c = (x^2 + y^2 - 1) / 2 at the tiers
!
!    tier 0:  c = 0                         (degree 0 in q)
!    tier 1:  Dc = G . v = 0                (degree 0 in v)
!    tier 2:  D^2 c = |v|^2 + q . a = 0     (degree 0 in a)
!
! The tiers stated are a set: the highest pairs with lam in the motion,
! each lower one with its own multiplier in the row one degree above
! it, tier 0 with mu in the kinematics and tier 1 with nu in the rates.
! A tier alone pairs with lam: tier 0 alone is the classical law of
! index three, tier 1 alone of index two, tier 2 alone of index one.
!
! Each block starts from its history extrapolated (continued).
!
!    constraint_tiers TIERS SCHEME N [M]
!
! TIERS: the digits of the tiers stated, 2, 1, 0, 01, 12, 02 or 012.
! SCHEME: dirk2, dirk3, dirk4 (the library's, stage order one),
! trbdf2, esdirk3, esdirk4 (stiffly accurate, an explicit first stage,
! stage order two; tableaux.py), bdf1 .. bdf6, or adams2 .. adams4
! (Adams-Moulton). N: the instants on
! [0, T]. The program prints x, y, vx, vy, lam at T, c and Dc at T, and
! the largest |mu| and |nu| over the instants. M, if given and not 0:
! the march starts on a step h / M and grows by 1.15 to h = T / (N - 1).
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

program constraint_tiers

  use util_precision        , only : dp
  use util_verbosity        , only : set_verbosity
  use operation_manifold    , only : continuous_manifold, discrete_manifold, interval, points
  use operation_field       , only : continuous_field, discrete_field, operator(+), operator(-), operator(*)
  use operation_lagrangian  , only : continuous_residual, continuous_lagrangian, discrete_lagrangian, operator(+), &
       &                             operator(*)
  use operation_family      , only : family, dirk, bdf, adams, chain, dirk_family
  use operation_newton      , only : newton
  use operation_elimination , only : elimination
  use operation_dense_direct, only : dense_direct
  use operation_minimization, only : discrete_minimizer

  implicit none

  real(dp), parameter :: T_final = 3.0_dp, gravity = 1.0_dp, released = 1.0_dp
  character(len=8)  :: tiers, scheme
  character(len=16) :: word
  integer :: n, m

  call set_verbosity(0)
  call get_command_argument(1, tiers)
  call get_command_argument(2, scheme)
  call get_command_argument(3, word)
  read(word, *) n
  m = 0
  if (command_argument_count() >= 4) then
     call get_command_argument(4, word)
     read(word, *) m
  end if
  call march(trim(tiers), trim(scheme), n, m)

contains

  ! the family of a step by its scheme's name
  function family_named(scheme) result(f)
    character(len=*), intent(in) :: scheme
    type(family) :: f
    real(dp), allocatable :: a(:,:)
    select case (scheme)
    case ('dirk2', 'dirk3', 'dirk4')
       f = dirk(ichar(scheme(5:5)) - ichar('0'))
    case ('trbdf2')
       a = reshape([0.00000000000000000_dp, 0.29289321881345243_dp, 0.35355339059327379_dp, &
            &       0.00000000000000000_dp, 0.29289321881345243_dp, 0.35355339059327379_dp, &
            &       0.00000000000000000_dp, 0.00000000000000000_dp, 0.29289321881345243_dp], [3, 3])
       f = dirk_family(a, a(3, :))
    case ('esdirk3')
       a = reshape([0.00000000000000000_dp, 0.43586652150845900_dp, 0.25764824606642722_dp, 0.18764102434672381_dp, &
            &       0.00000000000000000_dp, 0.43586652150845900_dp, -0.09351476757488622_dp, -0.59529747357695528_dp, &
            &       0.00000000000000000_dp, 0.00000000000000000_dp, 0.43586652150845900_dp, 0.97178992772177253_dp, &
            &       0.00000000000000000_dp, 0.00000000000000000_dp, 0.00000000000000000_dp, 0.43586652150845900_dp], &
            &      [4, 4])
       f = dirk_family(a, a(4, :))
    case ('esdirk4')
       a = reshape([0.00000000000000000_dp, 0.25000000000000000_dp, 0.30609999999999998_dp, 0.36638769112518699_dp, &
            &       0.33351905578253332_dp, 0.17446784337251908_dp, &
            &       0.00000000000000000_dp, 0.25000000000000000_dp, 0.27389999999999998_dp, -0.31731875956955635_dp, &
            &       -0.01093485239199754_dp, 0.84675432950044138_dp, &
            &       0.00000000000000000_dp, 0.00000000000000000_dp, 0.25000000000000000_dp, 0.18710717700171553_dp, &
            &       0.03807155345305067_dp, -0.36376755159738589_dp, &
            &       0.00000000000000000_dp, 0.00000000000000000_dp, 0.00000000000000000_dp, 0.25000000000000000_dp, &
            &       0.10438483445033871_dp, -0.27254644322758753_dp, &
            &       0.00000000000000000_dp, 0.00000000000000000_dp, 0.00000000000000000_dp, 0.00000000000000000_dp, &
            &       0.25000000000000000_dp, 0.36509182195201290_dp, &
            &       0.00000000000000000_dp, 0.00000000000000000_dp, 0.00000000000000000_dp, 0.00000000000000000_dp, &
            &       0.00000000000000000_dp, 0.25000000000000000_dp], [6, 6])
       f = dirk_family(a, a(6, :))
    case ('bdf1', 'bdf2', 'bdf3', 'bdf4', 'bdf5', 'bdf6')
       f = bdf(ichar(scheme(4:4)) - ichar('0'))
    case ('adams2', 'adams3', 'adams4')
       f = adams(ichar(scheme(6:6)) - ichar('0'))
    case default
       error stop 'constraint_tiers: the scheme is dirk2..4, trbdf2, esdirk3, esdirk4, bdf1..6 or adams2..4'
    end select
  end function family_named

  ! march the tiers stated by the scheme on n instants and print the
  ! state at T
  subroutine march(tiers, scheme, n, m)
    character(len=*), intent(in) :: tiers, scheme
    integer         , intent(in) :: n, m

    type(continuous_manifold)   :: manifold
    type(continuous_field)      :: t, x, y, vx, vy, ax, ay, lam, mu, nu, c, rate, top, rest
    type(continuous_field)      :: kinematics(2), rates(2), motion(2)
    type(continuous_residual)   :: r_kinematics, r_rates, r_motion, r_tiers, r_initial
    type(continuous_field), allocatable :: laws(:), initial(:)
    type(continuous_lagrangian) :: L
    type(discrete_manifold)     :: manifold_bar
    type(discrete_lagrangian)   :: L_bar
    type(discrete_minimizer)    :: M_bar
    type(discrete_field)        :: estimate, solution
    type(family), allocatable   :: families(:)
    real(dp) :: at_T(9)
    real(dp), allocatable :: start(:), instants(:)
    integer  :: count
    logical  :: with_mu, with_nu
    integer  :: k, highest

    highest = maxval([(ichar(tiers(k:k)) - ichar('0'), k = 1, len(tiers))])
    with_mu = index(tiers, '0') > 0 .and. highest > 0
    with_nu = index(tiers, '1') > 0 .and. highest > 1

    manifold = continuous_manifold(time=interval(0.0_dp, T_final))
    t   = manifold % coordinate('t')
    x   = manifold % unknown('x', [t])
    y   = manifold % unknown('y', [t])
    vx  = manifold % unknown('vx', [t])
    vy  = manifold % unknown('vy', [t])
    ax  = manifold % unknown('ax', [t])
    ay  = manifold % unknown('ay', [t])
    lam = manifold % unknown('lam', [t])

    ! the rows: the multiplier of each lower tier one degree above it
    kinematics = [x % derivative([t]) - vx, y % derivative([t]) - vy]
    rates      = [vx % derivative([t]) - ax, vy % derivative([t]) - ay]
    motion     = [ax + x * lam, ay + gravity + y * lam]
    initial    = [x - sin(released), y + cos(released), vx, vy]
    ! a top tier of degree 0 in the data reads nothing the first instant
    ! leaves free: lam's datum, the tension at rest g cos theta_0
    if (highest < 2) initial = [initial, lam - gravity * cos(released)]
    if (with_mu) then
       mu = manifold % unknown('mu', [t])
       kinematics = [kinematics(1) + x * mu, kinematics(2) + y * mu]
       initial    = [initial, mu]
    end if
    if (with_nu) then
       nu = manifold % unknown('nu', [t])
       rates   = [rates(1) + x * nu, rates(2) + y * nu]
       initial = [initial, nu]
    end if

    ! the tiers, the top one first
    c    = 0.5_dp * (x * x + y * y - 1.0_dp)
    rate = x * vx + y * vy
    top  = vx * vx + vy * vy + x * ax + y * ay
    allocate(laws(0))
    if (index(tiers, '2') > 0) laws = [laws, top]
    if (index(tiers, '1') > 0) laws = [laws, rate]
    if (index(tiers, '0') > 0) laws = [laws, c]

    r_kinematics = continuous_residual(manifold, kinematics)
    r_rates      = continuous_residual(manifold, rates)
    r_motion     = continuous_residual(manifold, motion)
    r_tiers      = continuous_residual(manifold, laws)
    r_initial    = continuous_residual(manifold % boundary(t, 0.0_dp), initial)
    L = r_kinematics % multiplier('lambda_kinematics', [t]) * r_kinematics &
         & + r_rates % multiplier('lambda_rates', [t]) * r_rates &
         & + r_motion % multiplier('lambda_motion', [t]) * r_motion &
         & + r_tiers % multiplier('lambda_tiers', [t]) * r_tiers &
         & + r_initial % multiplier('lambda_initial') * r_initial

    ! the first instant bears the initial data; a multistep family
    ! starts on dirk(4) until the instants behind it suffice
    instants = graded(n, m)
    count    = size(instants)
    allocate(families(count))
    families(1) = dirk(2)
    do k = 2, count
       families(k) = family_named(scheme)
       if (families(k) % history_depth(1) > k - 1) families(k) = dirk(4)
    end do
    manifold_bar = manifold % discretize(time=points(instants))
    L_bar    = L % discretize(manifold_bar, time=chain(families, from=[(k, k = 1, count)]))
    ! the estimate: the state released at rest, its tension g cos theta_0
    start = [sin(released), -cos(released), 0.0_dp, 0.0_dp, -sin(released) * gravity * cos(released), &
         &   -gravity + cos(released) * gravity * cos(released), gravity * cos(released)]
    if (with_mu) start = [start, 0.0_dp]
    if (with_nu) start = [start, 0.0_dp]
    rest     = continuous_field(manifold, start)
    estimate = rest % discretize(manifold_bar)
    M_bar    = discrete_minimizer(L_bar, newton(elimination(dense_direct()), tolerance=1.0e-20_dp))
    call L_bar % minimize(estimate, solution, continued=.true., by=M_bar)

    at_T = [last(x, solution), last(y, solution), last(vx, solution), last(vy, solution), last(lam, solution), &
         &  last(c, solution), last(rate, solution), 0.0_dp, 0.0_dp]
    if (with_mu) at_T(8) = largest(mu, solution)
    if (with_nu) at_T(9) = largest(nu, solution)
    print '(a, 1x, a, 1x, i0, 9es25.16)', tiers, scheme, n, at_T
  end subroutine march

  ! the instants: n uniform on [0, T] when m is 0; else from the step
  ! h / m, each step 1.15 times the one before up to h = T / (n - 1),
  ! then equal steps to T as near h as divide what is left
  function graded(n, m) result(instants)
    integer, intent(in)   :: n, m
    real(dp), allocatable :: instants(:)
    real(dp) :: h, step, left
    integer  :: k, rest
    h = T_final / (n - 1)
    if (m == 0) then
       instants = [(T_final * (k - 1) / (n - 1), k = 1, n)]
       return
    end if
    instants = [0.0_dp]
    step     = h / m
    do while (step < h)
       instants = [instants, instants(size(instants)) + step]
       step     = 1.15_dp * step
    end do
    left = T_final - instants(size(instants))
    rest = max(1, nint(left / h))
    instants = [instants, (instants(size(instants)) + left * k / rest, k = 1, rest)]
    instants(size(instants)) = T_final
  end function graded

  ! a field's value at the last instant of a solution
  real(dp) function last(field, solution)
    type(continuous_field), intent(in) :: field
    type(discrete_field)  , intent(in) :: solution
    type(discrete_field)  :: f_h
    real(dp), allocatable :: es(:)
    f_h = field % at(solution)
    allocate(es(f_h % num_points()))
    call f_h % values(es)
    last = es(size(es))
  end function last

  ! a field's largest magnitude over the instants of a solution
  real(dp) function largest(field, solution)
    type(continuous_field), intent(in) :: field
    type(discrete_field)  , intent(in) :: solution
    type(discrete_field)  :: f_h
    real(dp), allocatable :: es(:)
    f_h = field % at(solution)
    allocate(es(f_h % num_points()))
    call f_h % values(es)
    largest = maxval(abs(es))
  end function largest

end program constraint_tiers
