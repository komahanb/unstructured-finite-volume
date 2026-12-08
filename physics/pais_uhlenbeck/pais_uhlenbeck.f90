!=====================================================================!
! The Pais-Uhlenbeck oscillator, of fourth order in time,
!
!    q'''' + (z1^2 + z2^2) q'' + z1^2 z2^2 q = 0,
!    q(0) = 1, q'(0) = q''(0) = q'''(0) = 0,
!
! and the objective J = int_0^T q^2/2 dt, with the frequencies z1 and z2
! as the design. Each time derivative up to the fourth is approximated
! from the one before it by the coefficients of the family, so that the
! law reads the state and its four approximated rates at each instant.
!
! The march is bdf(p) for p = 2, 3, 4, its first steps, where the
! instants before a step are fewer than bdf(p) reads, a dirk(p). For
! each order and each number of instants, the program writes J and its
! gradient along z1 and z2 by the expansion of the state (tangent) and
! by the reactions of the pins of the design (adjoint), to
! pais_uhlenbeck.csv; the exact values are those of the two modes
! q(t) = (z2^2 cos z1 t - z1^2 cos z2 t) / (z2^2 - z1^2).
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

program pais_uhlenbeck

  use util_precision        , only : dp
  use util_verbosity        , only : set_verbosity
  use operation_manifold    , only : continuous_manifold, discrete_manifold, interval, points, parameter
  use operation_expansion   , only : expansion
  use operation_field       , only : continuous_field, discrete_field, integral, &
       &                             operator(+), operator(-), operator(*), operator(/), operator(**)
  use operation_lagrangian  , only : continuous_residual, continuous_lagrangian, discrete_lagrangian, operator(+), &
       &                             operator(*)
  use operation_family      , only : family, dirk, bdf, chain
  use operation_newton      , only : newton
  use operation_elimination , only : elimination
  use operation_dense_direct, only : dense_direct
  use operation_minimization, only : discrete_minimizer

  implicit none

  real(dp), parameter :: T_final = 6.283185307179586_dp, z1_0 = 1.0_dp, z2_0 = 3.0_dp
  integer , parameter :: counts(5) = [101, 201, 401, 801, 1601]
  real(dp) :: tangent(0:2), adjoint(2), seeded(0:6), reverse(2, 0:6)
  integer :: out, p, c, k
  character(len=16) :: arg

  call set_verbosity(0)
  ! hessian: the expansion of order two along z1, z2 and z1 + z2; the
  ! second derivatives of J by the expansion (tangent), and the columns
  ! of the reactions of the pins, minus the gradient and minus the
  ! Hessian times each seed (adjoint)
  arg = ''
  if (command_argument_count() >= 1) call get_command_argument(1, arg)
  if (trim(arg) == 'hessian') then
     open(newunit=out, file='pais_uhlenbeck_hessian.csv', status='replace')
     write(out, '(a)') 'order,instants,column,J,reaction_z1,reaction_z2'
     do p = 2, 4
        do c = 1, size(counts)
           call second(p, counts(c), seeded, reverse)
           do k = 0, 6
              write(out, '(i0, ",", i0, ",", i0, 3(",", es24.16))') p, counts(c), k, seeded(k), reverse(:, k)
           end do
        end do
     end do
     close(out)
     stop
  end if
  open(newunit=out, file='pais_uhlenbeck.csv', status='replace')
  write(out, '(a)') 'order,instants,J,tangent_z1,tangent_z2,adjoint_z1,adjoint_z2'
  do p = 2, 4
     do c = 1, size(counts)
        call march(p, counts(c), tangent, adjoint)
        write(out, '(i0, ",", i0, 5(",", es24.16))') p, counts(c), tangent, adjoint
        print '(a, i0, a, i6, a, es24.16)', 'bdf(', p, ') ', counts(c), ' instants  J ', tangent(0)
     end do
  end do
  close(out)

contains

  ! March at the order p on n instants; return J and its gradient by
  ! the expansion (tangent) and by the reactions of the pins (adjoint)
  subroutine march(p, n, tangent, adjoint)
    integer , intent(in)  :: p, n
    real(dp), intent(out) :: tangent(0:2), adjoint(2)
    type(continuous_manifold)   :: manifold
    type(continuous_field)      :: t, z1, z2, u, J, lambda_omega, lambda_ic, lambda_s, rest
    type(continuous_residual)   :: r_omega, r_ic, r_s
    type(continuous_lagrangian) :: L
    type(discrete_manifold)     :: manifold_bar
    type(discrete_lagrangian)   :: L_bar
    type(discrete_minimizer)    :: M_bar
    type(discrete_field)        :: estimate, solution, J_bar, lambda_s_bar
    type(family), allocatable   :: families(:)
    integer :: k

    manifold = continuous_manifold(time=interval(0.0_dp, T_final), &
         &                         design=[parameter('z1', z1_0), parameter('z2', z2_0)])
    t        = manifold % coordinate('t')
    z1       = manifold % coordinate('z1')
    z2       = manifold % coordinate('z2')
    u        = manifold % unknown('u', [t, z1, z2])
    r_s      = continuous_residual(manifold % design(), [z1 - z1_0, z2 - z2_0])
    lambda_s = r_s % multiplier('lambda_s')
    r_omega  = continuous_residual(manifold, [u % derivative([t, t, t, t]) + (z1*z1 + z2*z2) * u % derivative([t, t]) &
         &                                  + z1*z1*z2*z2*u])
    r_ic     = continuous_residual(manifold % boundary(t, 0.0_dp), [u - 1.0_dp, u % derivative([t]), &
         &                                  u % derivative([t, t]), u % derivative([t, t, t])])
    J        = integral(u*u/2.0_dp, over=manifold % time())
    lambda_omega = r_omega % multiplier('lambda_omega', [t, z1, z2])
    lambda_ic    = r_ic % multiplier('lambda_ic', [z1, z2])
    L        = J + lambda_omega*r_omega + lambda_ic*r_ic + lambda_s*r_s

    ! the first instant bears the initial data; a step is bdf(p) where
    ! the instants before it suffice, else dirk(p)
    allocate(families(n))
    families(1) = dirk(p)
    do k = 2, n
       families(k) = bdf(p)
       if (families(k) % history_depth(1) > k - 1) families(k) = dirk(p)
    end do
    manifold_bar = manifold % discretize(time=points(n), design=expansion(order=1))
    L_bar    = L % discretize(manifold_bar, time=chain(families, from=[(k, k = 1, n)]))
    rest     = continuous_field(manifold, [1.0_dp])
    estimate = rest % discretize(manifold_bar)
    M_bar    = discrete_minimizer(L_bar, newton(elimination(dense_direct()), tolerance=1.0e-13_dp))
    call L_bar % minimize(estimate, solution, by=M_bar)

    J_bar        = J % at(solution)
    tangent      = J_bar % value(1, 1:3)
    lambda_s_bar = solution % fields(['lambda_s'])
    adjoint      = -lambda_s_bar % value(1, 1:2)
  end subroutine march

  ! March at the order p on n instants, expanded to order two along z1,
  ! z2 and z1 + z2; return the columns of J and of the reactions
  subroutine second(p, n, seeded, reverse)
    integer , intent(in)  :: p, n
    real(dp), intent(out) :: seeded(0:6), reverse(2, 0:6)
    type(continuous_manifold)   :: manifold
    type(continuous_field)      :: t, z1, z2, u, J, lambda_omega, lambda_ic, lambda_s, rest
    type(continuous_residual)   :: r_omega, r_ic, r_s
    type(continuous_lagrangian) :: L
    type(discrete_manifold)     :: manifold_bar
    type(discrete_lagrangian)   :: L_bar
    type(discrete_minimizer)    :: M_bar
    type(discrete_field)        :: estimate, solution, J_bar, lambda_s_bar, react
    type(continuous_field)      :: w
    type(family), allocatable   :: families(:)
    integer :: k

    manifold = continuous_manifold(time=interval(0.0_dp, T_final), &
         &                         design=[parameter('z1', z1_0), parameter('z2', z2_0)])
    t        = manifold % coordinate('t')
    z1       = manifold % coordinate('z1')
    z2       = manifold % coordinate('z2')
    u        = manifold % unknown('u', [t, z1, z2])
    r_s      = continuous_residual(manifold % design(), [z1 - z1_0, z2 - z2_0])
    lambda_s = r_s % multiplier('lambda_s')
    r_omega  = continuous_residual(manifold, [u % derivative([t, t, t, t]) + (z1*z1 + z2*z2) * u % derivative([t, t]) &
         &                                  + z1*z1*z2*z2*u])
    r_ic     = continuous_residual(manifold % boundary(t, 0.0_dp), [u - 1.0_dp, u % derivative([t]), &
         &                                  u % derivative([t, t]), u % derivative([t, t, t])])
    J        = integral(u*u/2.0_dp, over=manifold % time())
    lambda_omega = r_omega % multiplier('lambda_omega', [t, z1, z2])
    lambda_ic    = r_ic % multiplier('lambda_ic', [z1, z2])
    L        = J + lambda_omega*r_omega + lambda_ic*r_ic + lambda_s*r_s

    ! the first instant bears the initial data; a step is bdf(p) where
    ! the instants before it suffice, else dirk(p)
    allocate(families(n))
    families(1) = dirk(p)
    do k = 2, n
       families(k) = bdf(p)
       if (families(k) % history_depth(1) > k - 1) families(k) = dirk(p)
    end do
    manifold_bar = manifold % discretize(time=points(n), design=expansion(order=2, along=reshape([1.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 1.0_dp, 1.0_dp], [2, 3])))
    L_bar    = L % discretize(manifold_bar, time=chain(families, from=[(k, k = 1, n)]))
    rest     = continuous_field(manifold, [1.0_dp])
    estimate = rest % discretize(manifold_bar)
    M_bar    = discrete_minimizer(L_bar, newton(elimination(dense_direct()), tolerance=1.0e-13_dp))
    call L_bar % minimize(estimate, solution, by=M_bar)

    J_bar        = J % at(solution)
    seeded       = J_bar % value(1, 1:7)
    ! the reactions: column 0 minus the gradient; the first column along
    ! z1, z2 and w = z1 + z2 minus the Hessian times each seed
    reverse      = 0.0_dp
    lambda_s_bar = solution % fields(['lambda_s'])
    reverse(:, 0) = lambda_s_bar % value(1, 1:2)
    react        = lambda_s_bar % derivative([z1])
    reverse(:, 1) = react % value(1, 1:2)
    react        = lambda_s_bar % derivative([z2])
    reverse(:, 3) = react % value(1, 1:2)
    w            = manifold % direction([1.0_dp, 1.0_dp])
    react        = lambda_s_bar % derivative([w])
    reverse(:, 5) = react % value(1, 1:2)
  end subroutine second

end program pais_uhlenbeck
