!=====================================================================!
! THE SENSITIVITIES OF THE TRIPLE PENDULUM, by the adjoint and by the
! expansion along the design: the pendulum of triple_pendulum.f90 over
! one second, 101 instants, with two design coordinates. s1 scales the
! mass of A's translation, (s1 - 1) times A's kinetic energy of
! translation a term of the action, whose Lagrangian pairs its rows
! with A's multipliers of motion (multibody_dynamics, action); s2 moves
! the fixed point of joint 1 along z by (s2 - 1) 0.01 (1 - cos 2t), a
! condition that reads time, s2 entering its rates through their
! partial in t.
! The objective is J, the integral over time of the square of C's fall,
! and the design conditions s - s_0 pair with kappa = -dJ/ds. The
! Lagrangian is J, the pendulum's Lagrangian, the term's, the initial
! data's pairing and the design's pairing, summed.
!
! At s = (1, 1), J = 3.8529588019912211: dJ/ds by the adjoint
! -2.6035124475266319e-2 and -8.7719323555169124e-3, by the expansion
! the same to 1.3e-15 and 1.2e-17; by central differences of step
! 1e-4 the same to 3.0e-11 and 3.1e-11, their own error. Measured on
! one image.
! The design values and the order of the expansion are read from the
! command line (default 1, 1, 1).
!
! THE MINIMIZER M_h, paired with L_h (operation_minimization).
! Each block of instants is solved by Newton's method to 1e-13.
! The chord method reuses the LU factors of the first jacobian of a
! block for every Newton step of that block.
! A Newton step first eliminates the tying rows.
! A tying row fixes one unknown from unknowns before it: by the
! history, by the relations of the time scheme, or as a copy.
! A dense LU solve gives the remaining unknowns.
! tree(M_h) prints this structure before the march.
! The expansion and the adjoint of a block are solved against the LU
! factors of the jacobian at the solution of the block.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

program triple_pendulum_sensitivity

  use util_precision     , only : dp
  use util_verbosity     , only : set_verbosity
  use operation_manifold , only : continuous_manifold, discrete_manifold, interval, points, parameter
  use operation_expansion, only : expansion
  use operation_field    , only : continuous_field, discrete_field, integral, cos, &
       &                          operator(+), operator(-), operator(*), operator(/), operator(**)
  use operation_lagrangian  , only : continuous_residual, continuous_lagrangian, discrete_lagrangian, operator(+), &
       &                             operator(*)
  use operation_family      , only : dirk, bdf, chain
  use multibody_dynamics    , only : rigid_body, mechanism, joint_conditions, spherical, revolute
  use operation_newton      , only : newton
  use operation_elimination , only : elimination
  use operation_dense_direct, only : dense_direct
  use operation_minimization, only : discrete_minimizer
  use view_residual         , only : tree

  implicit none

  real(dp), parameter :: T_final = 1.0_dp, width = 0.1_dp, turning(3) = [0.0_dp, 0.0_dp, 1.0_dp]
  integer  :: num_instants = 101, order = 1
  real(dp) :: s1_value = 1.0_dp, s2_value = 1.0_dp

  type(continuous_manifold)   :: omega, domega
  type(discrete_manifold)     :: omega_h
  type(continuous_field)      :: t, s1, s2, motion, objective, mass_term, lambda, kappa
  type(joint_conditions)      :: g1
  type(discrete_field)        :: estimate, solution, kappa_h, functional
  type(continuous_residual)   :: g, d
  type(continuous_lagrangian) :: L
  type(discrete_lagrangian)   :: L_h
  type(discrete_minimizer)    :: M_h
  type(mechanism)             :: pendulum
  type(rigid_body)            :: a, b, c
  real(dp), allocatable     :: values(:)
  character(len=32)           :: item
  integer :: k

  if (command_argument_count() >= 1) then
     call get_command_argument(1, item); read(item, *) s1_value
  end if
  if (command_argument_count() >= 2) then
     call get_command_argument(2, item); read(item, *) s2_value
  end if
  if (command_argument_count() >= 3) then
     call get_command_argument(3, item); read(item, *) order
  end if

  omega   = continuous_manifold(time=interval(0.0_dp, T_final), &
       &                        design=[parameter('s1', s1_value), parameter('s2', s2_value)])
  domega  = omega % boundary(omega % coordinate('t'), 0.0_dp)
  omega_h = omega % discretize(time=points(num_instants), design=expansion(order=order))
  t  = omega % coordinate('t')
  s1 = omega % coordinate('s1')
  s2 = omega % coordinate('s2')

  pendulum = mechanism(t)
  call pendulum % body(omega, a, 'a', [0.5_dp, 0.0_dp, 0.0_dp], 1.0_dp, bar(1.0_dp, 1.0_dp), angular_velocity=turning)
  call pendulum % body(omega, b, 'b', [2.0_dp, 0.0_dp, 0.0_dp], 2.0_dp, bar(2.0_dp, 2.0_dp), angular_velocity=turning)
  call pendulum % body(omega, c, 'c', [4.5_dp, 0.0_dp, 0.0_dp], 3.0_dp, bar(3.0_dp, 3.0_dp), angular_velocity=turning)

  ! the design s1 in the mass of A: (s1 - 1) times A's kinetic energy of translation, a term of the action
  mass_term = (s1 - 1.0_dp) * (1.0_dp / 2.0_dp) * (a % velocity(1)**2 + a % velocity(2)**2 + a % velocity(3)**2)

  ! the design s2 in joint 1: its point moved along z by (s2 - 1) 0.01 (1 - cos 2t),
  ! whose rate at the first instant is zero
  g1 = spherical(a, [0.0_dp, 0.0_dp, 0.0_dp])
  g1 % field(3) = g1 % field(3) - (s2 - 1.0_dp) * 0.01_dp * (1.0_dp - cos(2.0_dp * t))
  call pendulum % joint(omega, 'joint1', g1)
  call pendulum % joint(omega, 'joint2', revolute(a, [1.0_dp, 0.0_dp, 0.0_dp], [0.0_dp, 1.0_dp, 0.0_dp], b))
  call pendulum % joint(omega, 'joint3', revolute(b, [3.0_dp, 0.0_dp, 0.0_dp], [0.0_dp, 1.0_dp, 0.0_dp], c))

  ! J, the integral of the square of C's fall
  objective = integral(c % u(3) * c % u(3), over=omega % time())

  g = continuous_residual(domega, pendulum % initial)
  d = continuous_residual(omega % design(), [s1 - s1_value, s2 - s2_value])
  lambda = g % multiplier('lambda')
  kappa  = d % multiplier('kappa')
  L = objective + pendulum % lagrangian() + pendulum % action(omega, mass_term) + lambda * g + kappa * d
  L_h = L % discretize(omega_h, time=chain([dirk(2), bdf(1), (bdf(2), k = 3, num_instants)], &
       &                                   from=[(k, k = 1, num_instants)]))

  ! the motion from the estimate, the convergence of every solve
  ! printed by image 1
  motion   = pendulum % estimate(omega)
  estimate = motion % discretize(omega_h)
  if (this_image() == 1) call set_verbosity(1)
  M_h = discrete_minimizer(L_h, newton(elimination(dense_direct()), tolerance=1.0e-13_dp, chord=.true.))
  if (this_image() == 1) print '(a)', tree(M_h)
  call L_h % minimize(estimate, solution, continued=.true., by=M_h)

  kappa_h = solution % fields(['kappa'])
  functional = objective % at(solution)
  allocate(values(1 + 2 * order))
  call functional % values(values)
  print '(a, es24.16)', 'J                        = ', values(1)
  print '(a, 2es24.16)', 'dJ/ds by the adjoint     = ', -kappa_h % value(1, 1), -kappa_h % value(1, 2)
  if (order >= 1) print '(a, 2es24.16)', 'dJ/ds by the expansion   = ', values(2), values(2 + order)

contains

  function bar(mass, length) result(inertia)
    real(dp), intent(in) :: mass, length
    real(dp) :: inertia(3,3)
    inertia = 0.0_dp
    inertia(1, 1) = mass * (width**2 + width**2) / 12.0_dp
    inertia(2, 2) = mass * (length**2 + width**2) / 12.0_dp
    inertia(3, 3) = mass * (length**2 + width**2) / 12.0_dp
  end function bar

end program triple_pendulum_sensitivity
