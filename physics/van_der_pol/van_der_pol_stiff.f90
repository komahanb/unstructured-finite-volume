!=====================================================================!
! THE VAN DER POL OSCILLATOR IN ITS STIFF REGIME
!
! The oscillator of van_der_pol_schemes.f90 at a large damping z, whose
! motion alternates slow phases with fast jumps, marched over [0, T]:
!
!      uniform    N equally spaced instants, the family named
!      adaptive   the instants and each step's family chosen from the
!                 pool of van_der_pol.f90 (g) for J within tol times
!                 sum |w f|, from N equally spaced instants
!
! The command line: z, T, N, the family of the uniform march (bdf2,
! dirk4 or adams4), tol, which march (uniform, adaptive), the verbosity,
! stable (yes: the stability of each family bounds its step), the
! ranking of the pool's families at a step (lagrangian or accuracy) and
! Newton's tolerance. Each
! march writes stiff_<march>.csv (t, u, lambda, u_z) and prints J, dJ/dz
! by the adjoint and the tangent, and the number of instants.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

program van_der_pol_stiff

  use util_precision        , only : dp
  use util_verbosity        , only : set_verbosity
  use operation_manifold    , only : continuous_manifold, discrete_manifold, interval, points, parameter
  use operation_expansion   , only : expansion
  use operation_field       , only : continuous_field, discrete_field, integral, &
       &                             operator(+), operator(-), operator(*), operator(/), operator(**)
  use operation_lagrangian  , only : continuous_residual, continuous_lagrangian, discrete_lagrangian, operator(+), &
       &                             operator(*), equidistribution
  use operation_family      , only : family, dirk, bdf, adams, chain
  use operation_newton      , only : newton
  use operation_elimination , only : elimination
  use operation_dense_direct, only : dense_direct
  use operation_minimization, only : discrete_minimizer

  implicit none

  real(dp), parameter :: u_0 = 2.0_dp, u_t_0 = 0.0_dp
  real(dp) :: z_0, T_final, tol, newton_tolerance
  integer  :: n, k, unit
  character(len=16) :: which, march, stable, ranking
  type(continuous_manifold)   :: manifold
  type(discrete_manifold)     :: manifold_bar
  type(continuous_field)      :: t, z, u, J, lambda_omega, lambda_ic, lambda_s, rest, sigma
  type(equidistribution)      :: placed
  type(continuous_residual)   :: r_omega, r_ic, r_s
  type(continuous_lagrangian) :: L
  type(discrete_lagrangian)   :: L_bar
  type(discrete_minimizer)    :: M_bar
  type(discrete_field)        :: estimate, solution, u_bar, u_z, lambda_bar, J_bar, lambda_s_bar
  type(family), allocatable   :: families(:), pool(:)

  z_0     = argument(1, 10.0_dp)
  T_final = argument(2, 20.0_dp)
  n       = nint(argument(3, 101.0_dp))
  which   = word(4, 'bdf2')
  tol     = argument(5, 1.0e-4_dp)
  march   = word(6, 'uniform')
  stable  = word(8, 'no')
  ranking = word(9, 'lagrangian')
  newton_tolerance = argument(10, 1.0e-12_dp)
  call set_verbosity(nint(argument(7, 0.0_dp)))

  manifold = continuous_manifold(time=interval(0.0_dp, T_final), design=parameter('nu', z_0))
  t        = manifold % coordinate('t')
  z        = manifold % coordinate('nu')
  u        = manifold % unknown('u', [t, z])
  r_omega  = continuous_residual(manifold, [u % derivative([t, t]) - z*(1.0_dp - u*u)*u % derivative([t]) + u])
  r_ic     = continuous_residual(manifold % boundary(t, 0.0_dp), [u - u_0, u % derivative([t]) - u_t_0])
  r_s      = continuous_residual(manifold % design(), [z - z_0])
  J        = integral((u*u + u % derivative([t])**2)/2.0_dp, over=manifold % time())
  lambda_omega = r_omega % multiplier('lambda_omega', [t, z])
  lambda_ic    = r_ic % multiplier('lambda_ic', [z])
  lambda_s     = r_s % multiplier('lambda_s')
  L            = J + lambda_omega*r_omega + lambda_ic*r_ic + lambda_s*r_s

  manifold_bar = manifold % discretize(time=points(n), design=expansion(order=1))
  select case (trim(which))
  case ('dirk4')
     families = [(dirk(4), k = 1, n)]
  case ('adams4')
     families = [(dirk(4), k = 1, 4), (adams(4), k = 5, n)]
  case default
     families = [(dirk(2), k = 1, 2), (bdf(2), k = 3, n)]
  end select
  if (trim(march) == 'adaptive') then
     pool  = [dirk(2), dirk(3), dirk(4), adams(2), adams(3), adams(4), bdf(2), bdf(3)]
     placed = equidistribution(tolerance=tol, pool=pool, ranking=trim(ranking))
     ! with stable = yes, the decay rate of the fast mode of the
     ! oscillator, z (u^2 - 1), bounds the step of each family by its
     ! interval of absolute stability
     if (trim(stable) == 'yes') then
        sigma = z*(u*u - 1.0_dp)
        placed % stiffness = sigma
     end if
     L_bar = L % discretize(manifold_bar, time=chain(families, from=[(k, k = 1, n)]), placement=placed)
  else
     L_bar = L % discretize(manifold_bar, time=chain(families, from=[(k, k = 1, n)]))
  end if
  rest     = continuous_field(manifold, [u_0])
  estimate = rest % discretize(manifold_bar)
  M_bar    = discrete_minimizer(L_bar, newton(elimination(dense_direct()), tolerance=newton_tolerance))
  call L_bar % minimize(estimate, solution, by=M_bar)

  J_bar        = J % at(solution)
  lambda_s_bar = solution % fields(['lambda_s'])
  u_bar        = solution % fields(['u'])
  u_z          = u_bar % derivative([z])
  lambda_bar   = solution % fields(['lambda_omega'])
  print '(a, a, i8)'      , trim(march), ' instants = ', solution % num_points()
  print '(a, es24.16)'    , 'J            = ', J_bar % value(1, 1)
  print '(a, 2es24.16)'   , 'dJ/dz A, T   = ', -lambda_s_bar % value(1, 1), J_bar % value(1, 2)
  open(newunit=unit, file='stiff_' // trim(march) // '_' // trim(stable) // '.csv', status='replace')
  write(unit, '(a)') 't,u,lambda,u_z'
  do k = 1, solution % num_points()
     write(unit, '(es24.16, 3(",", es24.16))') u_bar % instant(k), u_bar % value(k, 1), lambda_bar % value(k, 1), &
          & u_z % value(k, 1)
  end do
  close(unit)

contains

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

  function word(k, default) result(w)
    integer         , intent(in) :: k
    character(len=*), intent(in) :: default
    character(len=16) :: w
    w = default
    if (command_argument_count() >= k) call get_command_argument(k, w)
  end function word

end program van_der_pol_stiff
