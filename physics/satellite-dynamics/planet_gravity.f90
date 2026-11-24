!=====================================================================!
! A RIGID BODY IN A PLANET'S GRAVITY (multibody_dynamics,
! central_gravity), checked against the closed forms of orbital
! mechanics. The units are canonical: the gravitational parameter mu
! is one and so is the radius of the reference orbit a, so that its
! mean motion n = sqrt(mu / a^3) is one and its period is 2 pi. The
! planet's equatorial radius R is the Earth's beside an orbit of 7000
! km, R = 6378.137 / 7000, and its J2 the Earth's.
!
! THE CIRCULAR ORBIT: a body of no spread (a sphere, of equal
! moments) starts at a on the x axis at the circular speed along y,
! J2 zero. At every instant its distance from the centre is a, and
! after one period it returns to its start. Marched at two counts of
! instants, the errors of dirk(4) fall by sixteen, its order.
!
! THE REGRESSION OF THE NODE by J2: the orbit inclined at 51.6
! degrees, started at its ascending node, turns its plane about the
! pole at the secular rate
!
!      dOmega/dt = - 3/2 n J2 (R / p)^2 cos i,   p = a (1 - e^2),
!
! the node Omega = atan2(h_1, -h_2) of the angular momentum h = x x v.
! The node oscillates about that trend at twice the orbit's frequency,
! with an amplitude of the order J2 (R / a)^2, so the rate is measured
! between the first and the last of the orbit's ascending crossings of
! the equator, at one phase of that oscillation. The closed form reads
! the mean elements: the orbit started at the node at the circular
! speed of the point mass is circular in its osculating elements, and
! its mean semi-major axis is a - 3/2 J2 R^2 / a sin^2 i (Kozai), a
! rate larger by 0.3 per cent. The first-order theory agrees to the
! order J2. With J2 zero the node is fixed to the rounding.
!
! THE LIBRATION IN PITCH by the gravity gradient: a body whose axes
! are x along the radius, y along the track and z along the orbit's
! normal, its moments I_x < I_y, circles the planet pointing at it,
! turning about z at n. Started turning faster by delta, its pitch
! from the local vertical, theta = 2 atan2(eps_3, eta) - atan2(x_2,
! x_1), oscillates at
!
!      omega^2 = 3 n^2 (I_y - I_x) / I_z.
!
! Its moments are those of a body small beside its orbit, 1e-9 of m
! a^2: the gradient's force on its centre makes the orbit eccentric by
! that order, and an eccentricity forces the pitch at the orbit's
! frequency, near the libration's, so that moments of 1e-6 move the
! crossings by 4e-4 of the period. Delta is 0.005, so that the shift
! of the frequency by the amplitude theta_0, of omega theta_0^2 / 4,
! is 5e-6. The period is the mean spacing of the crossings of zero by
! theta, four hundred instants an orbit.
!
! Each march is solved by Newton's method to 1e-12, each step by
! dirk(4), its first instant by dirk(2), which takes no step and bears
! the initial data.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

program planet_gravity

  use util_precision        , only : dp
  use operation_manifold    , only : continuous_manifold, discrete_manifold, interval, points
  use operation_field       , only : continuous_field, discrete_field, operator(+)
  use operation_lagrangian  , only : continuous_residual, discrete_residual, operator(+)
  use operation_family      , only : dirk, chain
  use multibody_dynamics    , only : rigid_body, mechanism, central_gravity
  use operation_newton      , only : newton
  use operation_elimination , only : elimination
  use operation_dense_direct, only : dense_direct
  use operation_minimization, only : discrete_minimizer

  implicit none

  real(dp), parameter :: pi = acos(-1.0_dp), R = 6378.137_dp / 7000.0_dp, j2 = 1.08262668e-3_dp
  real(dp), parameter :: inclination = 51.6_dp * pi / 180.0_dp
  real(dp), parameter :: sphere(3,3) = reshape([0.1_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.1_dp, 0.0_dp, &
       &                                        0.0_dp, 0.0_dp, 0.1_dp], [3, 3])
  real(dp), allocatable :: t(:), x(:,:), v(:,:), pitch(:), node(:)
  real(dp) :: errors(2, 2), rate, mean_axis, delta, moments(3), inertia(3,3), period, w, at
  real(dp) :: first(2), last(2)
  integer  :: m, k, crossings
  type(central_gravity) :: planet

  ! the circular orbit, at two counts of instants a period
  print '(a)', 'the circular orbit, a = 1, one period:'
  print '(a)', '   instants   largest |r - a|   |x(T) - x(0)|'
  do m = 1, 2
     planet = central_gravity(gravitational_parameter=1.0_dp, equatorial_radius=R, j2=0.0_dp)
     call march(planet, sphere, [0.0_dp, 1.0_dp, 0.0_dp], [0.0_dp, 0.0_dp, 0.0_dp], 2 * pi, 25 * 2**m + 1, &
          & t, x, v, pitch)
     errors(1, m) = maxval(abs(norm2(x, dim=2) - 1.0_dp))
     errors(2, m) = norm2(x(size(t), :) - [1.0_dp, 0.0_dp, 0.0_dp])
     print '(i11, 2es18.6)', size(t), errors(:, m)
  end do
  print '(a, 2f8.3)', '   the errors fall by, of sixteen for dirk(4):', errors(:, 1) / errors(:, 2)

  ! the regression of the node over five orbits, with J2 and without
  print '(a)', 'the node of the orbit inclined at 51.6 degrees, five orbits:'
  mean_axis = 1.0_dp - 1.5_dp * j2 * R**2 * sin(inclination)**2
  rate = -1.5_dp * mean_axis**(-1.5_dp) * j2 * (R / mean_axis)**2 * cos(inclination)
  do m = 1, 2
     planet = central_gravity(gravitational_parameter=1.0_dp, equatorial_radius=R, j2=merge(j2, 0.0_dp, m == 1))
     call march(planet, sphere, [0.0_dp, cos(inclination), sin(inclination)], [0.0_dp, 0.0_dp, 0.0_dp], &
          & 10 * pi, 501, t, x, v, pitch)
     allocate(node(size(t)))
     do k = 1, size(t)
        associate (h => cross(x(k, :), v(k, :)))
          node(k) = atan2(h(1), -h(2))
        end associate
     end do
     ! the instant and the node at each ascending crossing, by the line
     ! through the instants about it
     crossings = 0
     do k = 2, size(t)
        if (x(k - 1, 3) < 0.0_dp .and. x(k, 3) >= 0.0_dp) then
           crossings = crossings + 1
           at   = -x(k - 1, 3) / (x(k, 3) - x(k - 1, 3))
           last = [t(k - 1) + at * (t(k) - t(k - 1)), node(k - 1) + at * (node(k) - node(k - 1))]
           if (crossings == 1) first = last
        end if
     end do
     if (m == 1) then
        print '(a, i0)',     '   J2: ascending crossings             ', crossings
        print '(a, es16.8)', '   J2: the node''s rate between them     ', (last(2) - first(2)) / (last(1) - first(1))
        print '(a, es16.8)', '   J2: - 3/2 n J2 (R/p)^2 cos i, mean a  ', rate
        print '(a, f10.5)',  '   their ratio                         ', &
             & (last(2) - first(2)) / (last(1) - first(1)) / rate
     else
        print '(a, es12.3)', '   no J2: the node''s largest change     ', maxval(abs(node - node(1)))
     end if
     deallocate(node)
  end do

  ! the libration in pitch, over three orbits
  print '(a)', 'the libration in pitch by the gravity gradient, three orbits:'
  moments = 1.0e-9_dp * [1.0_dp, 2.0_dp, 2.5_dp]
  inertia = 0.0_dp
  do k = 1, 3
     inertia(k, k) = moments(k)
  end do
  delta  = 0.005_dp
  planet = central_gravity(gravitational_parameter=1.0_dp, equatorial_radius=R, j2=0.0_dp)
  call march(planet, inertia, [0.0_dp, -delta, 0.0_dp], [0.0_dp, 0.0_dp, 1.0_dp + delta], 6 * pi, 1201, &
       & t, x, v, pitch)
  pitch = pitch - atan2(x(:, 2), x(:, 1))
  do k = 2, size(t)
     pitch(k) = pitch(k) - 2 * pi * nint((pitch(k) - pitch(k - 1)) / (2 * pi))
  end do
  crossings = 0
  period = 0.0_dp
  w = 0.0_dp
  do k = 2, size(t)
     if (pitch(k - 1) > 0.0_dp .neqv. pitch(k) > 0.0_dp) then
        crossings = crossings + 1
        ! the crossing, between the instants by the line through them
        associate (at => t(k - 1) - pitch(k - 1) * (t(k) - t(k - 1)) / (pitch(k) - pitch(k - 1)))
          if (crossings == 1) w = at
          period = at
        end associate
     end if
  end do
  period = 2.0_dp * (period - w) / (crossings - 1)
  print '(a, i0)',     '   crossings of zero                  ', crossings
  print '(a, es16.8)', '   the largest pitch                  ', maxval(abs(pitch))
  print '(a, f12.7)',  '   omega, from the crossings           ', 2 * pi / period
  print '(a, f12.7)',  '   omega = n sqrt(3 (I_y - I_x) / I_z)  ', sqrt(3 * (moments(2) - moments(1)) / moments(3))

contains

  ! the march of one body of mass one at a on the x axis in the planet's
  ! gravity over its duration at n instants, from the velocity of its point at
  ! the origin and its angular velocity: the instants, its centre, the
  ! centre's velocity, and its turn about z, 2 atan2(eps_3, eta)
  subroutine march(planet, inertia, velocity, angular_velocity, duration, n, t, x, v, turn)
    type(central_gravity), intent(in) :: planet
    real(dp), intent(in) :: inertia(3,3), velocity(3), angular_velocity(3), duration
    integer , intent(in) :: n
    real(dp), allocatable, intent(out) :: t(:), x(:,:), v(:,:), turn(:)
    type(continuous_manifold) :: omega, domega
    type(discrete_manifold)   :: omega_h
    type(continuous_field)    :: motion, f
    type(discrete_field)      :: estimate, solution, f_h
    type(continuous_residual) :: residual
    type(discrete_residual)   :: R_h
    type(discrete_minimizer)  :: M_h
    type(mechanism)           :: orbit
    type(rigid_body)          :: b
    type(chain)               :: families
    real(dp), allocatable :: eta(:), eps(:)
    integer :: k
    omega   = continuous_manifold(time=interval(0.0_dp, duration))
    domega  = omega % boundary(omega % coordinate('t'), 0.0_dp)
    omega_h = omega % discretize(time=points(n))
    orbit   = mechanism(omega % coordinate('t'), planet=planet)
    call orbit % body(omega, b, 'body', [1.0_dp, 0.0_dp, 0.0_dp], 1.0_dp, inertia, velocity=velocity, &
         & angular_velocity=angular_velocity)
    residual = continuous_residual(orbit % lagrangian()) + continuous_residual(domega, orbit % initial)
    families = chain([dirk(2), dirk(4)], from=[1, 2])
    R_h      = residual % discretize(omega_h, time=families % extension(n))
    motion   = orbit % estimate(omega)
    estimate = motion % discretize(omega_h)
    M_h = discrete_minimizer(R_h, newton(elimination(dense_direct()), tolerance=1.0e-12_dp))
    call R_h % minimize(estimate, solution, continued=.true., by=M_h)
    t = [(omega_h % instant(k), k = 1, n)]
    allocate(x(n, 3), v(n, 3), eta(n), eps(n))
    do k = 1, 3
       f   = b % u(k) + b % centre(k)
       f_h = f % at(solution)
       call f_h % values(x(:, k))
       f_h = b % velocity(k) % at(solution)
       call f_h % values(v(:, k))
    end do
    f_h = b % eta % at(solution)
    call f_h % values(eta)
    f_h = b % eps(3) % at(solution)
    call f_h % values(eps)
    turn = 2.0_dp * atan2(eps, eta)
    ! the turn continued through its branches
    do k = 2, n
       turn(k) = turn(k) - 2 * pi * nint((turn(k) - turn(k - 1)) / (2 * pi))
    end do
  end subroutine march

  pure function cross(a, b) result(c)
    real(dp), intent(in) :: a(3), b(3)
    real(dp) :: c(3)
    c = [a(2) * b(3) - a(3) * b(2), a(3) * b(1) - a(1) * b(3), a(1) * b(2) - a(2) * b(1)]
  end function cross

end program planet_gravity
