!=====================================================================!
! The cost of the gradient against the number of design variables.
!
! The Van der Pol oscillator of van_der_pol_schemes.f90, forced by a
! control of m coefficients,
!
!    q'' - (1 - q^2) q' + q = sum_j c_j sin(j pi t / T),  j = 1..m,
!
! with the objective J = int (q^2 + q'^2)/2 dt and the coefficients c_j,
! zero, as the design. The march is the chain of DIRK(2), BDF(2) and
! AM(2) on n instants. For m = 1, 2, 4, ..., 64 the program solves
!
!    adjoint   the design not expanded: the state and the multipliers,
!              the gradient the reactions of the pins of the c_j;
!    tangent   the design expanded to order one along each c_j: the
!              state, the multipliers and the m columns of the state,
!
! and writes the wall time of each, the best of three, with the largest
! relative difference between the two gradients, to cost.csv.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

program van_der_pol_cost

  use util_precision        , only : dp
  use util_verbosity        , only : set_verbosity
  use operation_manifold    , only : continuous_manifold, discrete_manifold, interval, points, parameter
  use operation_expansion   , only : expansion
  use operation_field       , only : continuous_field, discrete_field, integral, sin, &
       &                             operator(+), operator(-), operator(*), operator(/), operator(**)
  use operation_lagrangian  , only : continuous_residual, continuous_lagrangian, discrete_lagrangian, operator(+), &
       &                             operator(*)
  use operation_family      , only : family, dirk, bdf, adams, chain
  use operation_newton      , only : newton
  use operation_elimination , only : elimination
  use operation_dense_direct, only : dense_direct
  use operation_minimization, only : discrete_minimizer

  implicit none

  real(dp), parameter :: T_final = 2.0_dp, u_0 = 2.0_dp, u_t_0 = 0.0_dp, pi = 3.141592653589793_dp
  integer , parameter :: sizes(7) = [1, 2, 4, 8, 16, 32, 64], n = 401, repeats = 3
  real(dp), allocatable :: by_adjoint(:), by_tangent(:)
  real(dp) :: time_adjoint, time_tangent, elapsed
  integer :: out, s, r, m

  call set_verbosity(0)
  open(newunit=out, file='cost.csv', status='replace')
  write(out, '(a)') 'design_variables,instants,adjoint_seconds,tangent_seconds,adjoint_tangent'
  do s = 1, size(sizes)
     m = sizes(s)
     time_adjoint = huge(1.0_dp)
     time_tangent = huge(1.0_dp)
     do r = 1, repeats
        call gradient(m, 0, by_adjoint, elapsed)
        time_adjoint = min(time_adjoint, elapsed)
        call gradient(m, 1, by_tangent, elapsed)
        time_tangent = min(time_tangent, elapsed)
     end do
     write(out, '(i0, ",", i0, 3(",", es24.16))') m, n, time_adjoint, time_tangent, &
          & maxval(abs(by_adjoint - by_tangent)) / maxval(abs(by_tangent))
     print '(a, i3, a, f9.4, a, f9.4, a, es10.2)', 'm ', m, '  adjoint ', time_adjoint, ' s  tangent ', time_tangent, &
          & ' s  difference ', maxval(abs(by_adjoint - by_tangent)) / maxval(abs(by_tangent))
  end do
  close(out)

contains

  ! The gradient of J along the m coefficients: by the reactions of the
  ! pins (order 0) or by the expansion along each coefficient (order 1);
  ! the wall time of the solve
  subroutine gradient(m, order, grad, elapsed)
    integer , intent(in)               :: m, order
    real(dp), allocatable, intent(out) :: grad(:)
    real(dp), intent(out)              :: elapsed
    type(continuous_manifold)   :: manifold
    type(continuous_field)      :: t, u, J, control, lambda_omega, lambda_ic, lambda_s, rest
    type(continuous_field), allocatable :: c(:)
    type(continuous_residual)   :: r_omega, r_ic, r_s
    type(continuous_lagrangian) :: L
    type(discrete_manifold)     :: manifold_bar
    type(discrete_lagrangian)   :: L_bar
    type(discrete_minimizer)    :: M_bar
    type(discrete_field)        :: estimate, solution, J_bar, lambda_s_bar
    type(family), allocatable   :: families(:)
    character(len=8) :: names(m)
    integer(8) :: start, finish, rate
    integer :: k

    do k = 1, m
       write(names(k), '(a, i0)') 'c', k
    end do
    manifold = continuous_manifold(time=interval(0.0_dp, T_final), design=[(parameter(trim(names(k)), 0.0_dp), k = 1, m)])
    t = manifold % coordinate('t')
    allocate(c(m))
    do k = 1, m
       c(k) = manifold % coordinate(trim(names(k)))
    end do
    control = c(1) * sin(pi / T_final * t)
    do k = 2, m
       control = control + c(k) * sin(real(k, dp) * pi / T_final * t)
    end do
    u        = manifold % unknown('u', [t, c])
    r_s      = continuous_residual(manifold % design(), [(c(k) - 0.0_dp, k = 1, m)])
    lambda_s = r_s % multiplier('lambda_s')
    r_omega  = continuous_residual(manifold, [u % derivative([t, t]) - (1.0_dp - u*u) * u % derivative([t]) + u - control])
    r_ic     = continuous_residual(manifold % boundary(t, 0.0_dp), [u - u_0, u % derivative([t]) - u_t_0])
    J        = integral((u*u + u % derivative([t])**2)/2.0_dp, over=manifold % time())
    lambda_omega = r_omega % multiplier('lambda_omega', [t, c])
    lambda_ic    = r_ic % multiplier('lambda_ic', c)
    L        = J + lambda_omega*r_omega + lambda_ic*r_ic + lambda_s*r_s

    families = [(dirk(2), k = 1, 3), (bdf(2), k = 4, 7), (adams(2), k = 8, n)]
    manifold_bar = manifold % discretize(time=points(n), design=expansion(order=order))
    L_bar    = L % discretize(manifold_bar, time=chain(families, from=[(k, k = 1, n)]))
    rest     = continuous_field(manifold, [u_0])
    estimate = rest % discretize(manifold_bar)
    M_bar    = discrete_minimizer(L_bar, newton(elimination(dense_direct()), tolerance=1.0e-13_dp))

    call system_clock(start, rate)
    call L_bar % minimize(estimate, solution, by=M_bar)
    call system_clock(finish)
    elapsed = real(finish - start, dp) / real(rate, dp)

    allocate(grad(m))
    if (order == 0) then
       lambda_s_bar = solution % fields(['lambda_s'])
       grad = -lambda_s_bar % value(1, 1:m)
    else
       J_bar = J % at(solution)
       grad  = J_bar % value(1, 2:m + 1)
    end if
  end subroutine gradient

end program van_der_pol_cost
