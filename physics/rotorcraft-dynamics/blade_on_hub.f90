!=====================================================================!
! A BLADE ON A TURNING HUB: the blade of the rotor, of span 1.56 from
! the radius 0.44, chord 0.121, thickness 0.02 and density 2500, fixed
! to a hub that its driver turns at 109.12 rad/s about z, over a tenth
! of a revolution by bdf(1), under gravity.
!
! As a beam (operation_elasticity, elastic_beam) the blade is an
! elastic part of the hub (multibody_dynamics, elastic), a field of
! time and of its span in the hub's axes: the displacement along its
! span, chord and thickness and its twist, by the hermite cubics on the
! span, the hub's coordinates and the driver's reactions unknowns of
! time alone, whose laws read the integral over the span of the blade's
! density. As a rigid plate it is a body of the plate's mass and
! inertia linked to the hub. Both begin at rest in the hub's axes, the
! beam in its equilibrium there, stretched by the turning and bent by
! gravity (multibody_dynamics, elastic). The hub, the blade and each
! joint are a Lagrangian of their own, and the laws are those of their
! sum, its stationarity in their multipliers.
!
!      blade_on_hub beam  [steps] [span points] [E]
!      blade_on_hub rigid [steps]
!
! (default 36 steps, 5 span points, E = 70e9). Printed: the reactions
! of the driver's three rotational conditions at the last instant, and
! for the beam the displacements and twist at the tip.
!
! Measured: as E grows the beam's reactions approach the plate's. The
! one about y, the moment of the blade's weight, is -225.900786 and
! -225.911634 at E = 7e15 and 7e17 against the plate's -225.911743,
! at 36 and 72 steps alike, the remainder falling as 1/E: the axial
! force of the turning on the sag. The one about z is zero to 7e-11
! for both: the driver's conditions, stated at each of their levels,
! give the hub its position, velocity and acceleration at every
! instant. At E = 70e9 the beam begins in its equilibrium and stays
! there: at 36, 72, 144 and 288 steps alike its tip has moved by
! 7.65988e-4 along the span and -6.91896e-4 along the thickness, its
! sag under gravity that the turning stiffens, -6.92872e-4 at 9 span
! points, and the reaction about y is -116.153, the weight's moment
! less the turning's on the sag. Begun unstretched and unbent instead
! (7ddb258), the blade rang: at the last instant of 36 and 144 steps
! the tip was at -7.78e-4 and -8.11e-4 along the chord, the reaction
! about z 699 and 694 and that about y -73.0 and -73.5.
!
! THE MINIMIZER M_h, paired with R_h (operation_minimization).
! Each block of instants is solved by Newton's method to 1e-13.
! The chord method reuses the LU factors of the first jacobian of a
! block for every Newton step of that block.
! A Newton step first eliminates the tying rows.
! A tying row fixes one unknown from unknowns before it: by the
! history, by the relations of the time scheme, or as a copy.
! A dense LU solve gives the remaining unknowns.
! tree(M_h) prints this structure before the march.
! For a blade of beam elements, the rows mix positions, rotations and
! reactions, of different units.
! The LU solve then scales the rows, then the columns, to a largest
! entry of one (equilibrated).
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

program blade_on_hub

  use util_precision          , only : dp
  use util_verbosity          , only : set_verbosity
  use operation_manifold      , only : continuous_manifold, discrete_manifold, interval, region, points
  use operation_field         , only : continuous_field, discrete_field
  use operation_lagrangian    , only : continuous_residual, discrete_residual, operator(+)
  use operation_family        , only : dirk, bdf, chain
  use operation_finite_element, only : finite_element
  use operation_elasticity    , only : elastic_body, elastic_beam
  use multibody_dynamics      , only : rigid_body, mechanism, revolute_driver, rigid_link
  use operation_newton        , only : newton
  use operation_elimination   , only : elimination
  use operation_dense_direct  , only : dense_direct
  use operation_minimization  , only : discrete_minimizer
  use view_residual           , only : tree

  implicit none

  real(dp), parameter :: pi = acos(-1.0_dp), speed = 109.12_dp, ez(3) = [0.0_dp, 0.0_dp, 1.0_dp]
  real(dp), parameter :: density = 2500.0_dp, root = 0.44_dp, tip = 2.0_dp, chord = 0.121_dp, height = 0.9_dp
  real(dp), parameter :: thickness = 0.02_dp, poisson = 0.3_dp
  real(dp), parameter :: axes(3,3) = reshape([1.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, &
       &                                      1.0_dp], [3, 3])

  character(len=16) :: model = 'beam'
  character(len=32) :: item
  real(dp) :: modulus = 70.0e9_dp, inertia(3,3), plate(3,3), mass
  integer  :: steps = 36, span_points = 5, k, num_instants

  type(continuous_manifold)   :: omega, initial, left
  type(discrete_manifold)     :: omega_h
  type(continuous_field)      :: t, x, motion
  type(discrete_field)        :: estimate, solution, reactions, tip_h
  type(continuous_residual)   :: residual
  type(discrete_residual)     :: R_h
  type(discrete_minimizer)    :: M_h
  type(mechanism)             :: spinner
  type(rigid_body)            :: hub, slab
  type(elastic_body)          :: blade
  character(len=32), allocatable :: names(:)

  if (command_argument_count() >= 1) call get_command_argument(1, model)
  if (command_argument_count() >= 2) then
     call get_command_argument(2, item)
     read(item, *) steps
  end if
  if (command_argument_count() >= 3) then
     call get_command_argument(3, item)
     read(item, *) span_points
  end if
  if (command_argument_count() >= 4) then
     call get_command_argument(4, item)
     read(item, *) modulus
  end if
  num_instants = steps + 1

  ! a tenth of a revolution; for the beam, of time and of the span
  select case (trim(model))
  case ('beam')
     omega = continuous_manifold(time=interval(0.0_dp, 0.2_dp * pi / speed), space=region(interval(0.0_dp, tip - root)))
     x     = omega % coordinate('x')
     left  = omega % boundary(x, 0.0_dp)
  case ('rigid')
     omega = continuous_manifold(time=interval(0.0_dp, 0.2_dp * pi / speed))
  case default
     error stop 'blade_on_hub: the blade is a beam or a rigid plate'
  end select
  t       = omega % coordinate('t')
  initial = omega % boundary(t, 0.0_dp)

  ! the hub, turning at its rate about z, and the blade
  inertia = 0.0_dp
  inertia(1, 1) = 0.5_dp
  inertia(2, 2) = 0.5_dp
  inertia(3, 3) = 1.0_dp
  spinner = mechanism(t)
  call spinner % body(omega, hub, 'hub', [0.0_dp, 0.0_dp, height], 20.0_dp, inertia, angular_velocity=speed * ez)
  if (trim(model) == 'beam') then
     blade = elastic_beam(omega, 'blade', x, density, modulus, poisson, chord, continuous_field(omega, [thickness]))
     call spinner % elastic(omega, blade, hub, [root, 0.0_dp, height], axes)
  else
     mass  = density * thickness * (tip - root) * chord
     plate = 0.0_dp
     plate(1, 1) = mass * (chord**2 + thickness**2) / 12.0_dp
     plate(2, 2) = mass * ((tip - root)**2 + thickness**2) / 12.0_dp
     plate(3, 3) = mass * ((tip - root)**2 + chord**2) / 12.0_dp
     call spinner % body(omega, slab, 'blade', [(root + tip) / 2.0_dp, 0.0_dp, height], mass, plate, &
          & angular_velocity=speed * ez)
     call spinner % joint(omega, 'link', rigid_link(hub, slab))
  end if
  call spinner % joint(omega, 'driver', revolute_driver(hub, ez, speed, t))

  ! the laws of the spinner's Lagrangian, the initial data, and for the
  ! beam its root fixed to the hub: one residual
  residual = continuous_residual(spinner % lagrangian()) + continuous_residual(initial, spinner % initial)
  if (trim(model) == 'beam') then
     residual = residual + continuous_residual(left, spinner % root)
     omega_h  = omega % discretize(time=points(num_instants), space=points(span_points))
     R_h = residual % discretize(omega_h, time=chain([dirk(2), (bdf(1), k = 2, num_instants)], &
          &                                          from=[(k, k = 1, num_instants)]), space=finite_element(degree=3))
  else
     omega_h = omega % discretize(time=points(num_instants))
     R_h = residual % discretize(omega_h, time=chain([dirk(2), (bdf(1), k = 2, num_instants)], &
          &                                          from=[(k, k = 1, num_instants)]))
  end if

  ! the motion from the estimate, the convergence of every solve
  ! printed by image 1
  motion   = spinner % estimate(omega)
  estimate = motion % discretize(omega_h)
  if (this_image() == 1) call set_verbosity(1)
  M_h = discrete_minimizer(R_h, newton(elimination(dense_direct(equilibrated=trim(model) == 'beam')), &
       &                              tolerance=1.0e-13_dp, chord=.true.))
  if (this_image() == 1) print '(a)', tree(M_h)
  call R_h % minimize(estimate, solution, continued=.true., by=M_h)

  names = [character(len=32) :: 'driver_4', 'driver_5', 'driver_6']
  reactions = solution % fields(names)
  print '(a, a, a, i0, a)', 'the blade as a ', trim(model), ', ', steps, ' steps:'
  print '(a, 3es24.16)', '   the driver''s rotational reactions at the last instant ', &
       & reactions % value(size(reactions % value, 1), :)
  if (trim(model) == 'beam') then
     names = [character(len=32) :: 'blade_u', 'blade_v', 'blade_w', 'blade_phi']
     tip_h = solution % fields(names)
     print '(a, 4es16.8)', '   the tip''s displacements and twist ', tip_h % value(size(tip_h % value, 1), :)
  end if

end program blade_on_hub
