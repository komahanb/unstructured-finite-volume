!=====================================================================!
! The balanced blend: bdf(p) and bdf(p + 1) weighed so that the loss
! of amplitude of the one cancels the gain of the other.
!
! On an undamped oscillation y' = i w y a step of bdf(2) loses
! amplitude, (wh)^4 / 4 to leading order, and a step of bdf(3) gains as
! much; balanced(2), the half of each, loses only O((wh)^6). It is of
! order two and A-stable, the order Dahlquist's barrier admits for an
! A-stable multistep family. balanced(4), a third of bdf(4) and two
! thirds of bdf(5), is left with a gain of O((wh)^8): it creates
! energy on an oscillation, if little.
!
! THE PROPOSITIONS, on the oscillator x' = y, y' = -x, x(0) = 1,
! y(0) = 0, its energy E = (x^2 + y^2) / 2 conserved, marched to
! t = 40 (six periods and more) at h = 0.1, each family started by the
! DIRK of its order:
!
!      bdf(2) loses energy and bdf(3) gains it, the premise
!      balanced(2) loses less than a hundredth of the energy bdf(2) loses
!      balanced(4) gains energy, less than a tenth of what balanced(2)
!         loses
!      balanced(2) is of order two: the error at t = 40 falls by four,
!         to within ten per cent, when the step is halved
!      a blend is one family whatever order its families are named in,
!         and its enrichment is bdf(p + 1) of its order p
!
! A blend that is not one refuses, loudly: given the argument weights,
! the program blends by weights that do not sum to one; adams, a blend
! of Adams families; odd, a balanced blend of order three.
!=====================================================================!

program balanced_blend

  use util_precision        , only : dp
  use operation_manifold    , only : continuous_manifold, discrete_manifold, interval, points
  use operation_field       , only : continuous_field, discrete_field, operator(+), operator(-), operator(*)
  use operation_lagrangian  , only : continuous_residual, operator(+)
  use operation_family      , only : family, bdf, adams, blend, balanced, chain, enrichment, START_BY_DIRK
  use operation_newton      , only : newton
  use operation_elimination , only : elimination
  use operation_dense_direct, only : dense_direct
  use operation_minimization, only : discrete_minimizer

  implicit none

  real(dp), parameter :: final_time = 40.0_dp

  real(dp)          :: lost_bdf2, lost_bdf3, lost_balanced2, lost_balanced4
  real(dp)          :: error_coarse, error_fine, phase
  integer           :: num_failures
  character(len=32) :: refused
  type(family)      :: refusal, second, fourth

  num_failures = 0
  refused = ''
  if (command_argument_count() > 0) call get_command_argument(1, refused)
  select case (trim(refused))
  case ('weights')
     refusal = blend(of=[bdf(2), bdf(3)], by=[0.5_dp, 0.6_dp])
     error stop 'balanced_blend: a blend accepted weights that do not sum to one'
  case ('adams')
     refusal = blend(of=[adams(2), adams(3)], by=[0.5_dp, 0.5_dp])
     error stop 'balanced_blend: a blend of Adams families was accepted'
  case ('odd')
     refusal = balanced(3)
     error stop 'balanced_blend: a balanced blend of order three was accepted'
  end select

  call march(bdf(2), 0.1_dp, lost_bdf2, error_coarse)
  call march(bdf(3), 0.1_dp, lost_bdf3, error_coarse)
  call march(balanced(4), 0.1_dp, lost_balanced4, error_coarse)
  call march(balanced(2), 0.05_dp, lost_balanced2, error_fine)
  call march(balanced(2), 0.1_dp, lost_balanced2, error_coarse)

  print '(a, es12.4)', ' the energy defect E(40)/E(0) - 1 at h = 0.1:  bdf(2)      ', lost_bdf2
  print '(a, es12.4)', '                                                bdf(3)      ', lost_bdf3
  print '(a, es12.4)', '                                                balanced(2) ', lost_balanced2
  print '(a, es12.4)', '                                                balanced(4) ', lost_balanced4
  print '(a, 2es12.4, a, f7.3)', ' the error at t = 40 of balanced(2), h = 0.1 and 0.05:', error_coarse, error_fine, &
       & ', ratio ', error_coarse / error_fine

  call report(lost_bdf2 < 0.0_dp .and. lost_bdf3 > 0.0_dp, 'bdf(2) loses energy and bdf(3) gains it', num_failures)
  call report(abs(lost_balanced2) < 1.0e-2_dp * abs(lost_bdf2), &
       & 'balanced(2) loses less than a hundredth of the energy bdf(2) loses', num_failures)
  call report(lost_balanced4 > 0.0_dp .and. lost_balanced4 < 1.0e-1_dp * abs(lost_balanced2), &
       & 'balanced(4) gains energy, less than a tenth of the energy balanced(2) loses', num_failures)
  call report(abs(error_coarse / error_fine - 4.0_dp) < 0.4_dp, &
       & 'balanced(2) is of order two: halving the step divides the error by four', num_failures)
  second = balanced(2)
  fourth = balanced(4)
  call report(second == blend(of=[bdf(3), bdf(2)], by=[0.5_dp, 0.5_dp]), &
       & 'a blend is one family whatever order its families are named in', num_failures)
  call report(second % accuracy() == 2 .and. fourth % accuracy() == 4, &
       & 'the order of a balanced blend is that of its lower family', num_failures)
  call report(enrichment(second) == bdf(3) .and. enrichment(fourth) == bdf(5), &
       & 'the enrichment of a blend of order p is bdf(p + 1)', num_failures)

  if (num_failures > 0) then
     print '(i0, a)', num_failures, ' propositions failed'
     error stop 'balanced_blend: a proposition failed'
  end if
  print '(a)', 'balanced_blend: the balance of bdf(p) and bdf(p + 1) holds at orders two and four'

contains

  ! Marches the oscillator by a family at a step, and returns the
  ! energy defect E(T)/E(0) - 1 and the error |(x, y)(T) - (cos T, -sin T)|
  subroutine march(scheme, h, lost, error)

    type(family), intent(in)  :: scheme
    real(dp)    , intent(in)  :: h
    real(dp)    , intent(out) :: lost, error

    type(continuous_manifold) :: omega, domega
    type(discrete_manifold)   :: omega_h
    type(continuous_field)    :: t, x, y, rest
    type(continuous_residual) :: r, g, residual
    type(discrete_field)      :: estimate, solution
    type(discrete_minimizer)  :: M_h
    type(chain)               :: families
    logical                   :: converged
    integer                   :: n

    n = nint(final_time / h) + 1
    omega   = continuous_manifold(time=interval(0.0_dp, final_time))
    domega  = omega % boundary(omega % coordinate('t'), 0.0_dp)
    omega_h = omega % discretize(time=points(n))
    t = omega % coordinate('t')
    x = omega % unknown('x', [t])
    y = omega % unknown('y', [t])
    r = continuous_residual(omega, [x % derivative([t]) - y, y % derivative([t]) + x])
    g = continuous_residual(domega, [x - 1.0_dp, y - 0.0_dp])
    residual = r + g
    rest = continuous_field(omega, [1.0_dp, 0.0_dp])
    families = chain(of=scheme, start=START_BY_DIRK)
    associate (R_h => residual % discretize(omega_h, time=families % extension(n)))
      M_h = discrete_minimizer(R_h, newton(elimination(dense_direct()), tolerance=1.0e-13_dp))
      estimate = rest % discretize(omega_h)
      call R_h % minimize(estimate, solution, continued=.false., by=M_h, converged=converged)
    end associate
    if (.not. converged) error stop 'balanced_blend: the march of the oscillator did not converge'
    phase = final_time
    lost  = (solution % value(n, 1)**2 + solution % value(n, 2)**2) - 1.0_dp
    error = hypot(solution % value(n, 1) - cos(phase), solution % value(n, 2) + sin(phase))

  end subroutine march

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

end program balanced_blend
