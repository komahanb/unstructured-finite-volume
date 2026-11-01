!=====================================================================!
! THE CLAMPED BEAM AND THE CLAMPED PLATE: laws of the fourth order
! along space solved through the isogeometric method, whose basis is
! C^(p-1) across its spans, so that the law is tested with the second
! derivatives of its test functions with no derivative among the
! coefficients, and the beam through the finite element method's
! Hermite cubic, the vertex jets of order one, the value and the slope
! at each point, C1 across its cells, converging at the order p + 1.
!
!      u_t + (D u_xx)_xx - f = 0              on [0, T] x [0, 1]
!      u_t + (D (u_xx + u_yy))_xx
!          + (D (u_xx + u_yy))_yy - f = 0     on [0, T] x [0, 1]^2
!
! the moment D u_xx, or D times the laplacian, the flux the law
! differentiates twice, the flexural rigidity D one,
!
! u and its derivative along the normal on every face but x = 1, and u
! at t = 0, the exact solution's; on the face x = 1 the beam's moment
! and shear, the flux the law differentiates twice along x and its
! first derivative, D u_xx and (D u_xx)_x, the free end of a
! cantilever under its load, and the plate's value and moment D lap u,
! an edge simply supported under its moment, the exact solution's, the
! moment and the shear natural conditions entering the law's rows by
! their work on the face (natural_load). The plate's shear on the face,
! (D lap u)_x, reads u_xyy, a derivative along two coordinates of
! space, which the jet of a point does not hold: the expression's leaf
! is a derivative along one coordinate. T = 1/10, f the law applied to
! it,
!
!      u = sin(1.3 x + 0.4) + x^2 / 2 + sin(pi x)^2 cos(t)              beam
!      u = cos(0.7 x + 0.4) sin(0.9 y + 0.5) + x y^2 / 2
!        + sin(pi x)^2 sin(pi y)^2 cos(t)                               plate
!
! neither zero on the faces with its slope, so that the law reads how
! the basis states the data: the value at a face's control points
! takes their rows, the slope the rows of the control points one place
! inward (face_rows, operation_isogeometric). The data on the faces are
! constant in time, the part that varies in time zero there with its
! slope: under data that vary in time on the faces a family's stages,
! of the first order, lower its order there, an error of the march and
! not of the basis. The forcing's part that varies in time has a
! fourth derivative not zero on the faces, which lowers the order too,
! so that the march is short and its steps small, 41 instants to
! T = 1/10, its error below the space's; the slowest mode of the clamped
! beam decays as exp(-500 t), of the plate as exp(-1300 t), so that at T
! the error is the space's. The time by Hairer and Wanner's
! DIRK of the fourth order. The geometry
! of each patch is formed once on two spans, every control point moved
! by 0.03 sin(2 pi g) along each axis, so that the map of the
! parameters is not affine, and refined to n spans by knots inserted,
! which keep it,
!
!      omega_h = omega % discretize(time=..., space=control_points(patch))
!      R_h     = residual % discretize(omega_h, time=..., space=isogeometric(patch))
!
! The Hermite beam reads the n + 1 points of the line, its moment and
! its shear on the face x = 1 entering the rows of the values and of
! the slopes, the cantilever of the rotor's blades,
!
!      omega_h = omega % discretize(time=..., space=points(n + 1))
!      R_h     = residual % discretize(omega_h, time=..., space=finite_element(degree=3))
!
! The error in L2 at T falls at the order p + 1 as the spans or the
! cells are halved, for p = 3 and 4; each case prints its errors and
! its rate.
!=====================================================================!

program fourth_order

  use util_precision      , only : dp
  use operation_manifold  , only : continuous_manifold, discrete_manifold, interval, region, points, &
       &                           control_points
  use operation_field     , only : continuous_field, discrete_field, integral
  use operation_field     , only : sin, cos, operator(+), operator(-), operator(*), operator(/), operator(**)
  use operation_lagrangian, only : continuous_residual, discrete_residual, operator(+)
  use operation_family    , only : dirk, chain
  use operation_isogeometric, only : isogeometric
  use operation_finite_element, only : finite_element
  use operation_spline    , only : knot_vector, spline_patch

  implicit none

  real(dp), parameter :: pi = acos(-1.0_dp), T_final = 0.1_dp, rigidity = 1.0_dp
  integer , parameter :: num_instants = 41
  integer :: nfail

  nfail = 0
  call converges('the clamped beam, B-splines of degree 3', 's', 1, 3, [8, 16], nfail)
  call converges('the clamped beam, B-splines of degree 4', 's', 1, 4, [8, 16], nfail)
  call converges('the clamped beam, the Hermite cubic', 'h', 1, 3, [8, 16], nfail)
  call converges('the clamped plate, B-splines of degree 3', 's', 2, 3, [8, 16], nfail)
  call converges('the clamped plate, B-splines of degree 4', 's', 2, 4, [8, 16], nfail)
  if (nfail > 0) error stop 1

contains

  !===================================================================!
  ! Reports the rate of the error of a basis between two divisions
  !===================================================================!

  subroutine converges(label, method, dimension, p, divisions, nfail)

    character(len=*), intent(in)    :: label, method
    integer         , intent(in)    :: dimension, p, divisions(2)
    integer         , intent(inout) :: nfail

    real(dp) :: error(2), rate
    integer  :: k

    do k = 1, 2
       error(k) = clamped_error(method, dimension, p, divisions(k))
    end do
    rate = log(error(1) / error(2)) / log(real(divisions(2), dp) / real(divisions(1), dp))
    if (abs(rate - real(p + 1, dp)) < 0.3_dp) then
       write(*,'(1x,a,a,a,2es10.2,a,f5.2,a,i0)') 'PASS : fourth order: ', label, ', errors ', error, ', rate ', &
            & rate, ', expected ', p + 1
    else
       write(*,'(1x,a,a,a,2es10.2,a,f5.2,a,i0)') 'FAIL : fourth order: ', label, ', errors ', error, ', rate ', &
            & rate, ', expected ', p + 1
       nfail = nfail + 1
    end if

  end subroutine converges

  !===================================================================!
  ! Returns the error in L2 at T of the clamped beam (dimension 1) or
  ! the clamped plate (dimension 2) by the basis of the method: 's', a
  ! patch of degree p of n spans a side; 'h', the Hermite cubic on the
  ! n segments of a line
  !===================================================================!

  real(dp) function clamped_error(method, dimension, p, n) result(error)

    character(len=*), intent(in) :: method
    integer         , intent(in) :: dimension, p, n

    type(continuous_manifold) :: omega, initial
    type(discrete_manifold)   :: omega_h
    type(continuous_field)    :: t, x, y, u, u_exact, exact, square, law, law_exact, moment, moment_exact
    type(continuous_field)    :: shear, shear_exact
    type(continuous_residual) :: residual
    type(discrete_field)      :: estimate, solution, functional
    type(discrete_residual)   :: R_h
    type(chain)               :: schemes
    type(spline_patch)        :: patch
    real(dp)                  :: J(1)
    integer                   :: k

    if (dimension == 1) then
       omega = continuous_manifold(time=interval(0.0_dp, T_final), space=region(interval(0.0_dp, 1.0_dp)))
    else
       omega = continuous_manifold(time=interval(0.0_dp, T_final), space=region('square.geo'))
    end if
    if (method == 'h') then
       omega_h = omega % discretize(time=points(num_instants), space=points(n + 1))
    else
       patch   = moved_patch(dimension, p, n)
       omega_h = omega % discretize(time=points(num_instants), space=control_points(patch))
    end if
    t       = omega % coordinate('t')
    x       = omega % coordinate('x')
    initial = omega % boundary(t, 0.0_dp)
    u       = omega % unknown('u')
    if (dimension == 1) then
       u_exact      = sin(1.3_dp * x + 0.4_dp) + x**2 / 2.0_dp + sin(pi * x)**2 * cos(t)
       ! the bending moment, the flexural rigidity one
       moment       = rigidity * u % derivative([x, x])
       moment_exact = rigidity * u_exact % derivative([x, x])
       law          = u % derivative([t]) + moment % derivative([x, x])
       law_exact    = u_exact % derivative([t]) + moment_exact % derivative([x, x])
       ! the value and the slope at x = 0, the moment and the shear at
       ! x = 1, the exact solution's
       shear        = moment % derivative([x])
       shear_exact  = moment_exact % derivative([x])
       residual     = continuous_residual(omega, [law - law_exact]) &
            &       + continuous_residual(initial, [u - u_exact]) &
            &       + continuous_residual(omega % boundary(x, 0.0_dp), [u - u_exact, &
            &                             u % derivative([x]) - u_exact % derivative([x])]) &
            &       + continuous_residual(omega % boundary(x, 1.0_dp), [moment - moment_exact, shear - shear_exact])
    else
       y         = omega % coordinate('y')
       u_exact      = cos(0.7_dp * x + 0.4_dp) * sin(0.9_dp * y + 0.5_dp) + x * y**2 / 2.0_dp &
            &       + sin(pi * x)**2 * sin(pi * y)**2 * cos(t)
       ! the moment, the flexural rigidity times the laplacian
       moment       = rigidity * (u % derivative([x, x]) + u % derivative([y, y]))
       moment_exact = rigidity * (u_exact % derivative([x, x]) + u_exact % derivative([y, y]))
       law          = u % derivative([t]) + moment % derivative([x, x]) + moment % derivative([y, y])
       law_exact    = u_exact % derivative([t]) + moment_exact % derivative([x, x]) + moment_exact % derivative([y, y])
       ! the value and the derivative along the normal on each face but
       ! x = 1, the value and the moment there, the exact solution's
       residual     = continuous_residual(omega, [law - law_exact]) &
            &       + continuous_residual(initial, [u - u_exact]) &
            &       + continuous_residual(omega % boundary(x, 0.0_dp), [u - u_exact, &
            &                             u % derivative([x]) - u_exact % derivative([x])]) &
            &       + continuous_residual(omega % boundary(x, 1.0_dp), [u - u_exact, moment - moment_exact]) &
            &       + continuous_residual(omega % boundary(y, 0.0_dp), [u - u_exact, &
            &                             u % derivative([y]) - u_exact % derivative([y])]) &
            &       + continuous_residual(omega % boundary(y, 1.0_dp), [u - u_exact, &
            &                             u % derivative([y]) - u_exact % derivative([y])])
    end if
    exact  = continuous_field(omega, [u_exact])
    square = integral((u - u_exact)**2 / 2.0_dp, over=omega % boundary(t, T_final))

    schemes  = chain([(dirk(4), k = 1, num_instants)], from=[(k, k = 1, num_instants)])
    estimate = exact % discretize(omega_h)
    if (method == 'h') then
       R_h = residual % discretize(omega_h, time=schemes, space=finite_element(degree=p))
    else
       R_h = residual % discretize(omega_h, time=schemes, space=isogeometric(patch))
    end if
    call R_h % minimize(estimate, solution)
    functional = square % at(solution)
    call functional % values(J)
    error = sqrt(2.0_dp * J(1))

  end function clamped_error

  !===================================================================!
  ! Returns the B-spline patch of degree p and n spans a side on the
  ! unit interval or the unit square, n even: its geometry on two
  ! spans, open knots, the control points at their Greville abscissae
  ! moved by 0.03 sin(2 pi g) along each axis, then the knots k / n
  ! inserted, the geometry kept
  !===================================================================!

  function moved_patch(dimension, p, n) result(patch)

    integer, intent(in) :: dimension, p, n
    type(spline_patch)  :: patch

    type(knot_vector)     :: axis
    real(dp), allocatable :: g(:), point(:,:), knots(:)
    integer               :: i, j, m, a

    axis = knot_vector(p, [spread(0.0_dp, 1, p + 1), [0.5_dp], spread(1.0_dp, 1, p + 1)])
    g    = axis % greville()
    m    = size(g)
    if (dimension == 1) then
       allocate(point(1, m))
       point(1, :) = g + 0.03_dp * sin(2.0_dp * pi * g)
       patch = spline_patch([axis], point)
    else
       allocate(point(2, m * m))
       do i = 1, m
          do j = 1, m
             point(:, (i - 1) * m + j) = [g(i), g(j)] + 0.03_dp * [sin(2.0_dp * pi * g(i)), sin(2.0_dp * pi * g(j))]
          end do
       end do
       patch = spline_patch([axis, axis], point)
    end if
    knots = pack([(real(i, dp) / n, i = 1, n - 1)], [(2 * i /= n, i = 1, n - 1)])
    do a = 1, dimension
       patch = patch % refined(a, patch % axis(a) % inserted(knots))
    end do

  end function moved_patch

end program fourth_order
