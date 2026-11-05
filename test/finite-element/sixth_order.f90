!=====================================================================!
! A LAW OF THE SIXTH ORDER BY SPLINES: the law tested with the third
! derivatives of its test functions through the map of a patch that is
! not affine, the derivatives along x of the third order the Taylor
! jets' (composed_jets, operation_reference_element),
!
!      u_t - (kappa u_xxx)_xxx - f = 0            on [0, T] x [0, 1],
!      u_t + sum over k of C(3, k) d^(k, 3-k) (kappa d^(k, 3-k) u) - f = 0
!                                                 on [0, T] x [0, 1]^2,
!
! kappa = 1 + x / 4, the second lap^3 u for kappa one, each term a
! flux tested with the multiplier's derivative of its multi-index;
! clamped on every face, the value and the first and second
! derivatives along the normal the exact solution's,
!
!      u = sin(1.3 x + 0.4) + x^3 / 6 + sin(pi x)^3 cos(t)          (line)
!      u = cos(0.7 x + 0.4) sin(0.9 y + 0.5) + x y^2 / 2
!        + sin(pi x)^3 sin(pi y)^3 cos(t)                            (square)
!
! f the law applied to the exact solution, a function of the
! coordinates (jet_form). The patch is of degree p, its geometry formed
! on two spans, every control point moved by 0.03 sin(2 pi g) along each
! axis, and refined to n spans by knots inserted; its basis is C^(p-1)
! across every span, C^2 the law's for p >= 3, and the clamped face
! takes the rows of the three outer layers of control points
! (face_rows). T = 1/400 at 11 instants of Hairer and Wanner's DIRK of
! the fourth order, the error in L2 at T the basis's: on the line the
! same to every printed digit at T = 1/100 and 41 instants.
!
! The error falls at the order min(p + 1, 2 (p + 1 - 3)) of a law of
! the order six, 4 at degree 4 and 6 at degree 5: on the line at 4.27
! and 5.81 from 8 to 16 spans, and on the square at degree 5 at 6.01;
! the square at degree 4, run once and not by default for its cost of
! 14 minutes, at 4.14 from 8 to 16 spans, at 3.62 from 4 to 8 where
! sin(3 pi x) is not yet resolved.
!
! The same law on the square's triangles by the vertex jets of the
! order four, of degree 9, C2 across the triangles (triangle_elements,
! operation_finite_element), P7 within them: a node stores every
! derivative to the total order four, and a clamped face fixes those
! its data determine, the derivatives along the face of the value and
! of the first and second derivatives along the normal (traces),
!
!      omega_h = omega % discretize(time=..., space=corners(mesh(file)))
!      R_h     = residual % discretize(omega_h, time=..., space=finite_element(degree=9))
!
! its error falling at the order 8 of P7 in L2, at 7.80 from 2 to 4
! cells a side; a polynomial of degree 7 it reproduces to 5e-13 under
! a direct solve of the rows equilibrated. From 4 to 8, run once and
! not by default for its cost of 107 minutes beside other programs, at
! 8.88, 2.80e-8 at 8 cells a side under the default minimizer, Newton
! over GMRES: each block's estimate, which supplies the values, is
! completed by the law to the derivatives a node stores
! (completed_estimate), so that Newton's tolerance is relative to a
! first residual of the error's scale, and the iteration ends at the
! rounding of the residual (operation_newton), 3 steps completing the
! estimate and 3 to 18 after them. With the derivative coefficients of
! the estimate zero, the first residual 3.7e16, it stopped at 5.2e-6.
!=====================================================================!

program sixth_order

  use util_precision        , only : dp
  use operation_manifold    , only : continuous_manifold, discrete_manifold, interval, region, points, control_points, &
       &                             mesh, corners
  use operation_field       , only : continuous_field, discrete_field, integral
  use operation_field       , only : sin, cos, operator(+), operator(-), operator(*), operator(/), operator(**)
  use operation_lagrangian  , only : continuous_residual, discrete_residual, operator(+)
  use operation_family      , only : dirk, chain
  use operation_isogeometric, only : isogeometric
  use operation_finite_element, only : finite_element
  use operation_spline      , only : knot_vector, spline_patch

  implicit none

  real(dp), parameter :: pi = acos(-1.0_dp), T_final = 0.0025_dp
  integer , parameter :: num_instants = 11
  integer :: nfail

  nfail = 0
  call converges('the line, B-splines of degree 4', 1, 4, [8, 16], 4, nfail)
  call converges('the line, B-splines of degree 5', 1, 5, [8, 16], 6, nfail)
  call converges('the square, B-splines of degree 5', 2, 5, [8, 16], 6, nfail)
  call converges('the square''s triangles, the vertex jets of the order four, C2', 2, 9, [2, 4], 8, nfail, 't')
  if (nfail > 0) error stop 1

contains

  !===================================================================!
  ! Reports the rate of the error between two divisions against the
  ! order expected, within 0.3
  !===================================================================!

  subroutine converges(label, dimension, p, divisions, expected, nfail, method)
    character(len=*), intent(in)           :: label
    integer         , intent(in)           :: dimension, p, divisions(2), expected
    integer         , intent(inout)        :: nfail
    character(len=1), intent(in), optional :: method
    real(dp)         :: error(2), rate
    integer          :: k
    character(len=1) :: by
    by = 's'
    if (present(method)) by = method
    do k = 1, 2
       error(k) = sixth_error(dimension, p, divisions(k), by)
    end do
    rate = log(error(1) / error(2)) / log(real(divisions(2), dp) / real(divisions(1), dp))
    if (abs(rate - real(expected, dp)) < 0.3_dp) then
       write(*,'(1x,a,a,a,2es10.2,a,f5.2,a,i0)') 'PASS : sixth order: ', label, ', errors ', error, ', rate ', rate, &
            & ', expected ', expected
    else
       write(*,'(1x,a,a,a,2es10.2,a,f5.2,a,i0)') 'FAIL : sixth order: ', label, ', errors ', error, ', rate ', rate, &
            & ', expected ', expected
       nfail = nfail + 1
    end if
  end subroutine converges

  !===================================================================!
  ! Returns the error in L2 at T of the law of the sixth order on the
  ! line or the square by the patch of degree p and n spans a side
  ! (method 's'), or on the square's triangles of n a side by the vertex
  ! jets of degree p, 9, C2 ('t')
  !===================================================================!

  real(dp) function sixth_error(dimension, p, n, method) result(error)
    integer         , intent(in) :: dimension, p, n
    character(len=1), intent(in) :: method
    type(continuous_manifold) :: omega
    type(discrete_manifold)   :: omega_h
    type(continuous_field)    :: t, x, y, u, u_exact, exact, square, law, law_exact, third, third_exact, kappa
    type(continuous_field)    :: at_x(3), at_y(3)
    type(continuous_residual) :: residual
    type(discrete_field)      :: estimate, solution, functional
    type(discrete_residual)   :: R_h
    type(chain)               :: schemes
    type(spline_patch)        :: patch
    real(dp)                  :: J(1)
    integer                   :: k
    character(len=32)         :: file
    if (dimension == 1) then
       omega = continuous_manifold(time=interval(0.0_dp, T_final), space=region(interval(0.0_dp, 1.0_dp)))
    else
       omega = continuous_manifold(time=interval(0.0_dp, T_final), space=region('square.geo'))
    end if
    if (method == 't') then
       write(file,'(a,i0,a)') 'square_t', n, '.msh'
       omega_h = omega % discretize(time=points(num_instants), space=corners(mesh(trim(file))))
    else
       patch   = moved_patch(dimension, p, n)
       omega_h = omega % discretize(time=points(num_instants), space=control_points(patch))
    end if
    t       = omega % coordinate('t')
    x       = omega % coordinate('x')
    u       = omega % unknown('u')
    kappa   = 1.0_dp + x / 4.0_dp
    if (dimension == 1) then
       u_exact     = sin(1.3_dp * x + 0.4_dp) + x**3 / 6.0_dp + sin(pi * x)**3 * cos(t)
       third       = kappa * u % derivative([x, x, x])
       third_exact = kappa * u_exact % derivative([x, x, x])
       law         = u % derivative([t]) - third % derivative([x, x, x])
       law_exact   = u_exact % derivative([t]) - third_exact % derivative([x, x, x])
       residual = continuous_residual(omega, [law - law_exact % jet_form()]) &
            &   + continuous_residual(omega % boundary(t, 0.0_dp), [u - u_exact]) &
            &   + continuous_residual(omega % boundary(x, 0.0_dp), clamped(u, u_exact, x)) &
            &   + continuous_residual(omega % boundary(x, 1.0_dp), clamped(u, u_exact, x))
    else
       y       = omega % coordinate('y')
       u_exact = cos(0.7_dp * x + 0.4_dp) * sin(0.9_dp * y + 0.5_dp) + x * y**2 / 2.0_dp &
            &  + sin(pi * x)**3 * sin(pi * y)**3 * cos(t)
       ! lap^3 u = sum over k of C(3, k) d^(k, 3-k) (kappa d^(k, 3-k) u)
       law       = u % derivative([t]) + cubed(u, kappa, x, y)
       law_exact = u_exact % derivative([t]) + cubed(u_exact, kappa, x, y)
       if (method == 't') then
          residual = continuous_residual(omega, [law - law_exact % jet_form()]) &
               &   + continuous_residual(omega % boundary(t, 0.0_dp), [u - u_exact]) &
               &   + continuous_residual(omega % boundary(x, 0.0_dp), traces(u, u_exact, x, y)) &
               &   + continuous_residual(omega % boundary(x, 1.0_dp), traces(u, u_exact, x, y)) &
               &   + continuous_residual(omega % boundary(y, 0.0_dp), traces(u, u_exact, y, x)) &
               &   + continuous_residual(omega % boundary(y, 1.0_dp), traces(u, u_exact, y, x))
       else
          residual = continuous_residual(omega, [law - law_exact % jet_form()]) &
               &   + continuous_residual(omega % boundary(t, 0.0_dp), [u - u_exact]) &
               &   + continuous_residual(omega % boundary(x, 0.0_dp), clamped(u, u_exact, x)) &
               &   + continuous_residual(omega % boundary(x, 1.0_dp), clamped(u, u_exact, x)) &
               &   + continuous_residual(omega % boundary(y, 0.0_dp), clamped(u, u_exact, y)) &
               &   + continuous_residual(omega % boundary(y, 1.0_dp), clamped(u, u_exact, y))
       end if
    end if
    exact   = continuous_field(omega, [u_exact])
    square   = integral((u - u_exact)**2 / 2.0_dp, over=omega % boundary(t, T_final))
    schemes  = chain([(dirk(4), k = 1, num_instants)], from=[(k, k = 1, num_instants)])
    estimate = exact % discretize(omega_h)
    if (method == 't') then
       R_h = residual % discretize(omega_h, time=schemes, space=finite_element(degree=p))
    else
       R_h = residual % discretize(omega_h, time=schemes, space=isogeometric(patch))
    end if
    call R_h % minimize(estimate, solution)
    functional = square % at(solution)
    call functional % values(J)
    error = sqrt(2.0_dp * J(1))

  end function sixth_error

  !===================================================================!
  ! Returns the value and the normal's first and second derivatives
  ! along the coordinate z of a face, less the exact solution's
  !===================================================================!

  function clamped(u, u_exact, z) result(laws)
    type(continuous_field), intent(in) :: u, u_exact, z
    type(continuous_field)             :: laws(3)
    laws = [u - u_exact, u % derivative([z]) - u_exact % derivative([z]), &
         &  u % derivative([z, z]) - u_exact % derivative([z, z])]
  end function clamped

  !===================================================================!
  ! Returns the traces a clamped face along the coordinate s, normal to
  ! the coordinate z, fixes in the vertex jets of the order four: the
  ! derivatives along s of the value and of the first and second
  ! derivatives along z, each of a total order four at most, less the
  ! exact solution's
  !
  !      z orders 0: u, u_s, u_ss, u_sss, u_ssss
  !               1: u_z, u_zs, u_zss, u_zsss
  !               2: u_zz, u_zzs, u_zzss
  !===================================================================!

  function traces(u, u_exact, z, s) result(laws)
    type(continuous_field), intent(in)  :: u, u_exact, z, s
    type(continuous_field), allocatable :: laws(:)
    type(continuous_field)              :: difference
    integer                             :: a, b
    allocate(laws(0))
    do a = 0, 2
       do b = 0, 4 - a
          if (a + b == 0) then
             difference = u - u_exact
          else
             difference = u % derivative([spread(z, 1, a), spread(s, 1, b)]) &
                  &     - u_exact % derivative([spread(z, 1, a), spread(s, 1, b)])
          end if
          laws = [laws, difference]
       end do
    end do
  end function traces

  !===================================================================!
  ! Returns lap^3 of a field in flux form, kappa its rigidity:
  ! sum over k of C(3, k) d^(k, 3-k) (kappa d^(k, 3-k) w)
  !===================================================================!

  function cubed(w, kappa, x, y) result(lap3)
    type(continuous_field), intent(in) :: w, kappa, x, y
    type(continuous_field)             :: lap3, flux
    integer, parameter                 :: binomial(0:3) = [1, 3, 3, 1]
    integer                            :: k
    do k = 0, 3
       flux = kappa * w % derivative([spread(x, 1, k), spread(y, 1, 3 - k)])
       flux = flux % derivative([spread(x, 1, k), spread(y, 1, 3 - k)])
       if (k == 0) then
          lap3 = real(binomial(k), dp) * flux
       else
          lap3 = lap3 + real(binomial(k), dp) * flux
       end if
    end do
  end function cubed

  !===================================================================!
  ! Returns the patch of degree p and n spans a side on the unit line
  ! or square, n even: its geometry on two spans, open knots, the
  ! control points at their Greville abscissae moved by 0.03 sin(2 pi g)
  ! along each axis, then the knots k / n inserted, the geometry kept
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

end program sixth_order
