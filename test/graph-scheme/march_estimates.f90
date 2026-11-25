!=====================================================================!
! The march begun from an estimate: the values a solution gives at its
! nodes, the instants and the stages of a staged family's steps, begin
! a march of the same discretization at its solution.
!
! THE RESTART LAW. A solution given back as the estimate, with its
! values at the nodes in field order (node_value, read from the
! solution by node_values), is met by every block within one Newton
! step to an absolute tolerance: the values at every instant and
! stage are the solution's, and the rows are linear in the rates once
! the values are fixed, the rates the march begins as it does without
! them. The same solution given without its values at the nodes is
! not: the stages then begin from the values of each step's first
! instant, and one step does not meet the tolerance. So the law
! measures the contract, not the problem.
!
! The problem is Van der Pol's oscillator on [0, 1], nu = 1, u(0) = 2,
! u'(0) = 0, at h = 0.05, under dirk(2), dirk(3) and dirk(4).
!
!      estimate                         one Newton step, absolute 1e-9
!      the rest, u = 2                  not met
!      the solution, no node values     not met
!      the solution and node_value      met, every block
!
! A march that cannot honour the values refuses them loudly: given the
! argument 'continued', the program gives them to a continued march,
! which extrapolates its history in their place, and stops.
!=====================================================================!

program march_estimates

  use util_precision        , only : dp
  use operation_manifold    , only : continuous_manifold, discrete_manifold, interval, points
  use operation_field       , only : continuous_field, discrete_field, operator(+), operator(-), operator(*)
  use operation_lagrangian  , only : continuous_residual, operator(+)
  use operation_family      , only : dirk, chain
  use operation_newton      , only : newton
  use operation_elimination , only : elimination
  use operation_dense_direct, only : dense_direct
  use operation_minimizer   , only : absolute
  use operation_minimization, only : discrete_minimizer

  implicit none

  real(dp), parameter :: nu = 1.0_dp, u_initial = 2.0_dp, v_initial = 0.0_dp, h = 0.05_dp
  real(dp), parameter :: tolerance = 1.0e-9_dp

  type(continuous_manifold) :: omega, domega
  type(discrete_manifold)   :: omega_h
  type(continuous_field)    :: t, u, oscillator, rest
  type(continuous_residual) :: r, g, residual
  type(discrete_field)      :: estimate, solution, again
  type(discrete_minimizer)  :: M_h, M_one
  type(newton)              :: one_step
  logical                   :: converged, from_rest, without, with_nodes
  integer                   :: order, n, num_failures
  character(len=32)         :: refused

  num_failures = 0
  refused = ''
  if (command_argument_count() > 0) call get_command_argument(1, refused)
  n = nint(1.0_dp / h) + 1
  omega   = continuous_manifold(time=interval(0.0_dp, 1.0_dp))
  domega  = omega % boundary(omega % coordinate('t'), 0.0_dp)
  omega_h = omega % discretize(time=points(n))
  t = omega % coordinate('t')
  u = omega % unknown('u', [t])
  oscillator = u % derivative([t, t]) - nu * (1.0_dp - u * u) * u % derivative([t]) + u
  r = continuous_residual(omega, [oscillator])
  g = continuous_residual(domega, [u - u_initial, u % derivative([t]) - v_initial])
  residual = r + g
  rest = continuous_field(omega, [u_initial])

  ! one Newton step to an absolute tolerance
  one_step = newton(elimination(dense_direct()), tolerance=tolerance)
  one_step % criterion      = absolute
  one_step % max_iterations = 1

  if (trim(refused) == 'continued') then
     associate (R_h => residual % discretize(omega_h, time=chain([dirk(4)], from=[1])))
       M_h = discrete_minimizer(R_h, newton(elimination(dense_direct()), tolerance=1.0e-13_dp))
       estimate = rest % discretize(omega_h)
       call R_h % minimize(estimate, solution, continued=.false., by=M_h, converged=converged)
       estimate = solution
       estimate % node_value = solution % node_values()
       call R_h % minimize(estimate, again, continued=.true., by=M_h, converged=converged)
     end associate
     error stop 'march_estimates: a continued march accepted the values at the nodes'
  end if

  do order = 2, 4
     associate (R_h => residual % discretize(omega_h, time=chain([dirk(order)], from=[1])))
       M_h   = discrete_minimizer(R_h, newton(elimination(dense_direct()), tolerance=1.0e-13_dp))
       M_one = discrete_minimizer(R_h, one_step)
       estimate = rest % discretize(omega_h)
       call R_h % minimize(estimate, solution, continued=.false., by=M_h, converged=converged)
       call report(converged, 'the march from the rest converges', num_failures)

       call R_h % minimize(estimate, again, continued=.false., by=M_one, converged=from_rest)
       estimate = solution
       call R_h % minimize(estimate, again, continued=.false., by=M_one, converged=without)
       estimate % node_value = solution % node_values()
       call R_h % minimize(estimate, again, continued=.false., by=M_one, converged=with_nodes)
       print '(a, i0, a, l2, a, l2, a, l2)', 'dirk(', order, '), met in one step: from the rest', from_rest, &
            & ', from the solution without node values', without, ', with them', with_nodes
       call report(.not. from_rest, 'one step does not meet the march from the rest', num_failures)
       call report(.not. without, 'one step does not meet the march from the solution without its node values', &
            & num_failures)
       call report(with_nodes, 'one step meets the march from the solution with its node values', num_failures)
     end associate
  end do

  if (num_failures > 0) then
     print '(i0, a)', num_failures, ' propositions failed'
     error stop 'march_estimates: a proposition failed'
  end if
  print '(a)', 'march_estimates: the restart law holds under dirk(2), dirk(3) and dirk(4)'

contains

  subroutine report(passed, message, num_failures)
    logical         , intent(in)    :: passed
    character(len=*), intent(in)    :: message
    integer         , intent(inout) :: num_failures
    if (passed) then
       print '(a, a)', ' PASS : ', message
    else
       print '(a, a)', ' FAIL : ', message
       num_failures = num_failures + 1
    end if
  end subroutine report

end program march_estimates
