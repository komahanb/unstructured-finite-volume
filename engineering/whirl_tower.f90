!=====================================================================!
! A WHIRL TEST: the rotor head with its four blades on a whirl tower,
! turned at its rate for a revolution, its loads monitored against
! the tower's ratings and written as a record, as a blade shop whirls
! a rotor before it flies.
!
! The article is a hub and four blades as beams, of HART II's span,
! chord and rate: span 1.56 from the radius 0.44, chord 0.121,
! thickness 0.02, density 2500 and modulus 70e9, at 0, 90, 180 and 270
! degrees. The rig is the boundary: the tower's stand fixes the hub's
! position and its motor turns it at 109.12 rad/s about z, one joint
! of the hub to the frame (multibody_dynamics, revolute_driver), so
! that the stand's force on the hub is the mount's load and its rate
! of work over the rate is the motor's torque. The air is not stated:
! the blades turn in vacuum, and the motor does no work on a blade in
! its equilibrium. Each blade is the elastic beam (operation_elasticity,
! elastic_beam) fixed to the hub at its root (multibody_dynamics,
! elastic). The blades begin in their equilibrium at the rate,
! stretched and bent by gravity.
!
!   blade_0   blade_90   blade_180   blade_270
!        \        |         |         /
!         ------------ hub ----------          the article
!                      |
!               stand and motor                the rig: its boundary
!                      |
!                    frame
!
! THE MEASURANDS, each a field of time (engineering_measure):
!
!      shaft torque          the motor's rate of work over the rate, N m
!      shaft power           the motor's rate of work, W
!      mount load x, y, z    the stand's force on the hub, N
!      virtual work on rates the certificate: the reactions' work on the
!                            part of the computed rate the conditions
!                            forbid, W (multibody_dynamics, defect)
!
! THE LIMITS, the program's own, as the setup states them: the motor's
! torque rating, set by the facility, and the mount's load rating, by
! the rig. The record's rows are the steady, vibratory, least and
! greatest of each measurand over the revolution, each with its
! certificate and its alerts; a row is valid where its certificate is
! within the tolerance, and the record where every row is and a
! checker other than its author is named.
!
!      whirl_tower [steps] [span points] [torque rating] [mount rating]
!                  [tolerance] [checker]
!
! (default 72 steps, 5 span points, 100 N m, 1000 N, 1e4 W, no
! checker). The data point is acquired after the march's start, from
! the third instant, as a test acquires its data point once its
! condition is set: the start's step of bdf(1) is of the first order.
!
! Measured at 36 and 72 steps, 5 span points: the mount bears the
! rotor's weight, 566.41 and 566.37 N steady along z, the hub's 20 kg
! and four blades of 9.438 kg under gravity, 566.55 N, within 2.3 N
! over the revolution, and 8e-11 N at most along x and y; the shaft
! torque is 3e-3 N m at most, and no sample passes a rating. The
! certificate, the largest defect of the data point, is 2.78e4 and
! 3.48e3 W, falling at the third order: at 72 steps every row is valid
! at the tolerance of 1e4 W and none at 1e3 W, which asks for a finer
! march; with a checker named the record is valid. An earlier record,
! over every instant, read the mount's load at the first instant as
! 196.2 N, the hub's weight alone: the defect 9d3d4af fixed.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

program whirl_tower

  use util_precision          , only : dp
  use util_verbosity          , only : set_verbosity
  use operation_manifold      , only : continuous_manifold, discrete_manifold, interval, region, points
  use operation_field         , only : continuous_field, discrete_field, operator(/)
  use operation_lagrangian    , only : continuous_residual, discrete_residual, operator(+)
  use operation_family        , only : dirk, bdf, chain
  use operation_finite_element, only : finite_element
  use operation_newton        , only : newton
  use operation_elimination   , only : elimination
  use operation_dense_direct  , only : dense_direct
  use operation_minimization  , only : discrete_minimizer
  use operation_elasticity    , only : elastic_body, elastic_beam
  use multibody_dynamics      , only : rigid_body, mechanism, revolute_driver
  use engineering_measure     , only : measurand, limit, monitor, record, FRAME_FIXED, SOURCE_FACILITY, &
       &                               SOURCE_RIG, CATEGORY_DEVELOPMENT, LEVEL_FULL_SCALE, MC8_SIMULATION

  implicit none

  real(dp), parameter :: pi = acos(-1.0_dp), speed = 109.12_dp, ez(3) = [0.0_dp, 0.0_dp, 1.0_dp]
  real(dp), parameter :: density = 2500.0_dp, root = 0.44_dp, tip = 2.0_dp, chord = 0.121_dp, height = 0.9_dp
  real(dp), parameter :: thickness = 0.02_dp, modulus = 70.0e9_dp, poisson = 0.3_dp

  character(len=32)  :: item
  character(len=64)  :: steps_line
  character(len=64)  :: checker = ''
  character(len=4)   :: deg
  real(dp)           :: torque_rating = 100.0_dp, mount_rating = 1000.0_dp, tolerance = 1.0e4_dp
  real(dp)           :: inertia(3,3), axes(3,3), azimuth
  integer            :: steps = 72, span_points = 5, k, num_instants
  ! the first sample of the data point: after the march's start, its
  ! step of bdf(1), of the first order, and the first step of bdf(2),
  ! as a test acquires its data point once its condition is set
  integer, parameter :: settled = 3

  type(continuous_manifold) :: omega, initial, left
  type(discrete_manifold)   :: omega_h
  type(continuous_field)    :: t, x, motion
  type(discrete_field)      :: estimate, solution
  type(continuous_residual) :: residual
  type(discrete_residual)   :: R_h
  type(discrete_minimizer)  :: M_h
  type(mechanism)           :: tower
  type(rigid_body)          :: hub
  type(elastic_body)        :: blades(4)
  type(monitor)             :: watched(5)
  type(measurand)           :: certificate
  type(record)              :: whirled
  real(dp), allocatable     :: azimuths(:), defect(:)

  if (command_argument_count() >= 1) then
     call get_command_argument(1, item); read(item, *) steps
  end if
  if (command_argument_count() >= 2) then
     call get_command_argument(2, item); read(item, *) span_points
  end if
  if (command_argument_count() >= 3) then
     call get_command_argument(3, item); read(item, *) torque_rating
  end if
  if (command_argument_count() >= 4) then
     call get_command_argument(4, item); read(item, *) mount_rating
  end if
  if (command_argument_count() >= 5) then
     call get_command_argument(5, item); read(item, *) tolerance
  end if
  if (command_argument_count() >= 6) call get_command_argument(6, checker)
  num_instants = steps + 1

  ! a revolution, of time and of the span
  omega   = continuous_manifold(time=interval(0.0_dp, 2.0_dp * pi / speed), space=region(interval(0.0_dp, tip - root)))
  t       = omega % coordinate('t')
  x       = omega % coordinate('x')
  initial = omega % boundary(t, 0.0_dp)
  left    = omega % boundary(x, 0.0_dp)

  ! the article: the hub, turning at the rate, and four blades along
  ! their azimuths; the rig: the stand and its motor
  inertia = 0.0_dp
  inertia(1, 1) = 0.5_dp
  inertia(2, 2) = 0.5_dp
  inertia(3, 3) = 1.0_dp
  tower = mechanism(t)
  call tower % body(omega, hub, 'hub', [0.0_dp, 0.0_dp, height], 20.0_dp, inertia, angular_velocity=speed * ez)
  do k = 1, 4
     azimuth = (k - 1) * pi / 2.0_dp
     write(deg, '(i0)') 90 * (k - 1)
     axes = reshape([cos(azimuth), sin(azimuth), 0.0_dp, -sin(azimuth), cos(azimuth), 0.0_dp, 0.0_dp, 0.0_dp, &
          &          1.0_dp], [3, 3])
     blades(k) = elastic_beam(omega, 'blade_' // trim(deg), x, density, modulus, poisson, chord, &
          &                   continuous_field(omega, [thickness]))
     call tower % elastic(omega, blades(k), hub, [root * cos(azimuth), root * sin(azimuth), height], axes)
  end do
  call tower % joint(omega, 'stand', revolute_driver(hub, ez, speed, t))

  ! the laws of the tower's Lagrangian, the initial data and the
  ! blades' roots fixed to the hub
  residual = continuous_residual(tower % lagrangian()) + continuous_residual(initial, tower % initial) &
       &   + continuous_residual(left, tower % root)
  omega_h  = omega % discretize(time=points(num_instants), space=points(span_points))
  R_h      = residual % discretize(omega_h, time=chain([dirk(2), bdf(1), (bdf(2), k = 3, num_instants)], &
       &                                              from=[(k, k = 1, num_instants)]), space=finite_element(degree=3))

  ! the run
  motion   = tower % estimate(omega)
  estimate = motion % discretize(omega_h)
  M_h = discrete_minimizer(R_h, newton(elimination(dense_direct(equilibrated=.true.)), tolerance=1.0e-13_dp, &
       &                              chord=.true.))
  call R_h % minimize(estimate, solution, continued=.true., by=M_h)

  ! the monitors, against the tower's ratings
  watched(1) % quantity = measured('shaft torque', 'N m', 'driving positive', tower % rate_of_work('stand') / speed)
  watched(1) % limits   = [limit(document='the motor''s torque rating', lower=-torque_rating, &
       &                         upper=torque_rating, source=SOURCE_FACILITY)]
  watched(2) % quantity = measured('shaft power', 'W', 'into the rotor positive', tower % rate_of_work('stand'))
  block
    type(continuous_field) :: mount(3)
    character(len=1), parameter :: axis(3) = ['x', 'y', 'z']
    mount = tower % force('stand', 'hub')
    do k = 1, 3
       watched(2 + k) % quantity = measured('mount load ' // axis(k), 'N', 'on the hub', mount(k))
       watched(2 + k) % limits   = [limit(document='the mount''s load rating', lower=-mount_rating, &
            &                             upper=mount_rating, source=SOURCE_RIG)]
    end do
  end block
  certificate = measured('virtual work on rates', 'W', 'zero for an exact motion', tower % defect(1))

  ! the record: each monitor's data point over the revolution, its
  ! certificate beside it
  azimuths = [(speed * omega_h % instant(k) * 180.0_dp / pi, k = settled, num_instants)]
  defect   = certificate % sampled(solution, span_points)
  defect   = defect(settled:)
  whirled % test        = 'a whirl test'
  whirled % condition   = '109.12 rad/s, one revolution, in vacuum'
  whirled % article     = 'the rotor head, four blades as beams'
  whirled % rig         = 'the whirl tower: stand and motor'
  whirled % acquisition = 'a march of bdf(2) from one step of bdf(1)'
  whirled % category    = CATEGORY_DEVELOPMENT
  whirled % level       = LEVEL_FULL_SCALE
  whirled % means       = MC8_SIMULATION
  whirled % tolerance   = tolerance
  whirled % author      = 'whirl_tower'
  whirled % checker     = trim(checker)
  do k = 1, size(watched)
     call whirled % added(watched(k), sampled_from(watched(k) % quantity, solution), azimuths, defect)
  end do
  write(steps_line, '(i0, a, i0, a, i0)') steps, ' steps, span points ', span_points, ', from instant ', settled
  whirled % acquisition = whirled % acquisition // ', ' // trim(steps_line)
  call whirled % printed()

contains

  ! the samples of a measurand in the data point
  function sampled_from(quantity, solution) result(samples)
    type(measurand)     , intent(in) :: quantity
    type(discrete_field), intent(in) :: solution
    real(dp), allocatable            :: samples(:)
    samples = quantity % sampled(solution, span_points)
    samples = samples(settled:)
  end function sampled_from

  ! a measurand in the fixed frame, at the hub
  function measured(name, unit, sign, field) result(m)
    character(len=*)      , intent(in) :: name, unit, sign
    type(continuous_field), intent(in) :: field
    type(measurand)                    :: m
    m % name     = name
    m % unit     = unit
    m % sign     = sign
    m % position = 'hub'
    m % frame    = FRAME_FIXED
    m % field    = field
  end function measured

end program whirl_tower
