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
! their work on the face (natural_load). The plate in this form is
! Kirchhoff's of Poisson's ratio one, whose energy, (D lap u)^2 / 2, is
! not coercive on a free edge; a free edge is the plate's below.
!
! The plate of Kirchhoff, of the moments M = D kappa, kappa = (u_xx,
! u_yy, 2 u_xy), D the symmetric matrix of the rigidities,
!
!      u_t + M_xx,xx + 2 M_xy,xy + M_yy,yy - f = 0,
!
! isotropic of Poisson's ratio nu = 0.3, D11 = D22 = 1, D12 = nu,
! D66 = (1 - nu) / 2, or a laminate's, D16 and D26 not zero, free at
! x = 1 under its moment M_xx and its effective shear
! V_x = M_xx,x + 2 M_xy,y, the forces conjugate there to the slope
! and to the value of the multiplier: the law tests 2 M_xy with the
! multiplier's derivative along x and y, and integrated by parts along
! the face's normal first its work on the face is the value's times
! 2 M_xy,y beside the value's times M_xx,x. Free at x = 1 and at y = 1
! too, the plate's corner (1, 1) where the two edges meet is under its
! force 2 M_xy, the term the integration by parts along each face's
! normal first leaves there,
!
!      - n_x n_y lambda 2 M_xy   at the corner,
!
! a natural condition on the intersection of the two faces,
! omega % boundary(x, 1) % boundary(y, 1); without it the plate's error
! at 8 spans is 9.0e-2 and not 2.0e-4. T = 1/10, f the law applied
! to the exact solution, a function of the coordinates (jet_form), so
! that the law's fluxes are the unknown's alone and the moment and the
! shear on a free edge are loads of the exact solution's values there,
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
! Kirchhoff's plate free at x = 1 reads the element of Bogner, Fox and
! Schmit too, the vertex jets of order one on the square's quadrangles,
! its corners the points: at each the value, the two slopes and the
! twist u_xy, a clamped face fixing the four with the derivatives of
! its data along the face,
!
!      omega_h = omega % discretize(time=..., space=corners(mesh(file)))
!      R_h     = residual % discretize(omega_h, time=..., space=finite_element(degree=3))
!
! and Bell's triangles on the triangles of the square's mesh, which no
! tensor element reads: at each corner u, u_x, u_xx, u_y, u_yy and
! u_xy, P5 with a cubic normal derivative along each edge, C1 across
! cells of any shapes, a clamped face x = const fixing u, u_x, u_y,
! u_xy and u_yy, the value, the slope along the normal and the
! derivatives of the data along the face, and its error falling at the
! order 5 of the quartics it contains, from 4 to 8 cells a side. Its
! errors near 1e-7 would meet the march's where the moments and shears
! on the free edges vary in time, as sin(pi x)^2 sin(pi y)^2 cos(t)
! makes them: at 16 cells under the corner's force 3.73e-7 at 41
! instants and 2.49e-7 at 81, the rate 4.48 from 8 cells at 41
! instants and 5.06 at 81; its law's part varying in time is
! sin(pi x)^4 sin(pi y)^4 cos(t), zero with its derivatives to the
! third on every face,
!
!      omega_h = omega % discretize(time=..., space=corners(mesh(file)))
!      R_h     = residual % discretize(omega_h, time=..., space=finite_element(degree=5))
!
! Kirchhoff's plate free at x = 1 reads two patches of degree 3 too,
! the unit square's halves meeting along the skewed face from (0.4, 0)
! to (0.6, 1), each the bilinear map of its quadrangle, each inner knot
! double, joined C1 (smooth_points, operation_spline): the joined
! space's gradient continuous across the face, its error falling at
! the order 4 of a patch C^(p-2) across its knots,
!
!      omega_h = omega % discretize(time=..., space=control_points(patches, 1))
!      R_h     = residual % discretize(omega_h, time=..., space=isogeometric(patches, 1))
!
! The Hermite beam reads the n + 1 points of the line, its moment and
! its shear on the face x = 1 entering the rows of the values and of
! the slopes, the cantilever of the rotor's blades,
!
!      omega_h = omega % discretize(time=..., space=points(n + 1))
!      R_h     = residual % discretize(omega_h, time=..., space=finite_element(degree=3))
!
! The error in L2 at T falls at the order p + 1 as the spans or the
! cells are halved, for p = 3 and 4, and at 5 for Bell's triangles;
! each case prints its errors and its rate.
!
! The elastic plate of operation_elasticity is a law written once and
! read by either method. Its energy is its membrane's, Green's strain
! E_ab = (H_ab + H_ba + H_ia H_ib) / 2 of the slopes H_ia of the
! displacement d = (u, v, w), and Kirchhoff's bending of w, h = 0.2,
! E = 1 and nu = 0.3. Its law is the stationarity of minus the energy
! in d (stationarity) less the force of a manufactured displacement
! d*, the divergence of the membrane's first Piola stress, with the
! bending's moments for w. The static law is stated over [0, 1] at two
! instants, the time by DIRK(2) from the first, so that the instants
! read one equilibrium. The plate is clamped on its four edges with d*
! and the slope of w across each, the vertex jets of Bogner, Fox and
! Schmit fixing too the slopes of u, v and w along the edge and the
! twist of w. It reads the square's quadrangles and a patch of degree
! 3 on the square, spline_patch(lower, upper, degree, spans); the
! error of d in L2 falls at the order 4 in each.
!=====================================================================!

program fourth_order

  use util_precision      , only : dp
  use operation_manifold  , only : continuous_manifold, discrete_manifold, interval, region, points, &
       &                           control_points, corners, mesh
  use operation_field     , only : continuous_field, discrete_field, integral
  use operation_field     , only : sin, cos, operator(+), operator(-), operator(*), operator(/), operator(**)
  use operation_lagrangian, only : continuous_residual, discrete_residual, operator(+)
  use operation_family    , only : dirk, chain
  use operation_isogeometric, only : isogeometric
  use operation_finite_element, only : finite_element
  use operation_spline    , only : knot_vector, spline_patch
  use operation_elasticity, only : elastic_body, elastic_plate, green_strain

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
  call converges('Kirchhoff''s plate, nu = 0.3, free at x = 1, B-splines of degree 3', 's', 2, 3, [8, 16], nfail, &
       & edge='kirchhoff')
  call converges('Kirchhoff''s plate, nu = 0.3, free at x = 1, B-splines of degree 4', 's', 2, 4, [8, 16], nfail, &
       & edge='kirchhoff')
  call converges('a laminate, D16 and D26 not zero, free at x = 1, B-splines of degree 3', 's', 2, 3, [8, 16], &
       & nfail, edge='laminate')
  call converges('Kirchhoff''s plate, nu = 0.3, free at x = 1, the vertex jets of Bogner, Fox and Schmit', 'b', 2, &
       & 3, [8, 16], nfail, edge='kirchhoff')
  call converges('Kirchhoff''s plate free at x = 1 and y = 1 under its corner''s force, B-splines of degree 3', 's', &
       & 2, 3, [8, 16], nfail, edge='corner')
  call converges('Kirchhoff''s plate free at x = 1 and y = 1 under its corner''s force, Bogner, Fox and Schmit', &
       & 'b', 2, 3, [8, 16], nfail, edge='corner')
  call converges('Kirchhoff''s plate, nu = 0.3, free at x = 1, Bell''s triangles', 'e', 2, 5, [4, 8], nfail, &
       & edge='kirchhoff', expected=5)
  call converges('Kirchhoff''s plate free at x = 1 and y = 1 under its corner''s force, Bell''s triangles', 'e', 2, &
       & 5, [4, 8], nfail, edge='corner', expected=5)
  call converges('Kirchhoff''s plate, nu = 0.3, free at x = 1, two patches of degree 3 joined C1 along a skewed face', &
       & 'j', 2, 3, [8, 16], nfail, edge='kirchhoff')
  call plate_converges('the elastic plate, Green''s membrane and Kirchhoff''s bending, Bogner, Fox and Schmit', &
       & 'b', 3, [8, 16], nfail)
  call plate_converges('the elastic plate, Green''s membrane and Kirchhoff''s bending, B-splines of degree 3', &
       & 's', 3, [8, 16], nfail)
  if (nfail > 0) error stop 1

contains

  !===================================================================!
  ! Reports the rate of the error of a basis between two divisions
  !===================================================================!

  subroutine converges(label, method, dimension, p, divisions, nfail, edge, expected)

    character(len=*), intent(in)           :: label, method
    integer         , intent(in)           :: dimension, p, divisions(2)
    integer         , intent(inout)        :: nfail
    character(len=*), intent(in), optional :: edge
    integer         , intent(in), optional :: expected

    real(dp) :: error(2)
    integer  :: k, order

    do k = 1, 2
       if (present(edge)) then
          error(k) = clamped_error(method, dimension, p, divisions(k), edge)
       else
          error(k) = clamped_error(method, dimension, p, divisions(k), 'simple')
       end if
    end do
    order = p + 1
    if (present(expected)) order = expected
    call reported_rate(label, error, divisions, order, nfail)

  end subroutine converges

  !===================================================================!
  ! Reports the rate of the error of the elastic plate of
  ! operation_elasticity between two divisions (plate_error), the order
  ! p + 1 of its basis
  !===================================================================!

  subroutine plate_converges(label, method, p, divisions, nfail)

    character(len=*), intent(in)    :: label, method
    integer         , intent(in)    :: p, divisions(2)
    integer         , intent(inout) :: nfail

    real(dp) :: error(2)
    integer  :: k

    do k = 1, 2
       error(k) = plate_error(method, p, divisions(k))
    end do
    call reported_rate(label, error, divisions, p + 1, nfail)

  end subroutine plate_converges

  !===================================================================!
  ! Reports the rate of two errors between two divisions against the
  ! order expected, a proposition true within 0.3 of it
  !===================================================================!

  subroutine reported_rate(label, error, divisions, order, nfail)

    character(len=*), intent(in)    :: label
    real(dp)        , intent(in)    :: error(2)
    integer         , intent(in)    :: divisions(2), order
    integer         , intent(inout) :: nfail

    real(dp) :: rate

    rate = log(error(1) / error(2)) / log(real(divisions(2), dp) / real(divisions(1), dp))
    if (abs(rate - real(order, dp)) < 0.3_dp) then
       write(*,'(1x,a,a,a,2es10.2,a,f5.2,a,i0)') 'PASS : fourth order: ', label, ', errors ', error, ', rate ', &
            & rate, ', expected ', order
    else
       write(*,'(1x,a,a,a,2es10.2,a,f5.2,a,i0)') 'FAIL : fourth order: ', label, ', errors ', error, ', rate ', &
            & rate, ', expected ', order
       nfail = nfail + 1
    end if

  end subroutine reported_rate

  !===================================================================!
  ! Returns the error in L2 at T of the clamped beam (dimension 1) or
  ! the clamped plate (dimension 2) by the basis of the method: 's', a
  ! patch of degree p of n spans a side; 'h', the Hermite cubic on the
  ! n segments of a line; 'b', the vertex jets of order one on the
  ! quadrangles of n cells a side; 'e', Bell's triangles of degree 5 on
  ! the triangles of the mesh of n cells a side; 'j', two patches of
  ! degree p joined C1 (joined_halves), n spans a side in all. The plate's edge
  ! x = 1: 'simple', its
  ! value and moment; 'kirchhoff' and 'laminate', Kirchhoff's plate free
  ! there, its moment M_xx and its effective shear; 'corner', free there
  ! and at y = 1, and its corner (1, 1) under its force 2 M_xy.
  !===================================================================!

  real(dp) function clamped_error(method, dimension, p, n, edge) result(error)

    character(len=*), intent(in) :: method, edge
    integer         , intent(in) :: dimension, p, n

    type(continuous_manifold) :: omega, initial, free_x
    type(discrete_manifold)   :: omega_h
    type(continuous_field)    :: t, x, y, u, u_exact, exact, square, law, law_exact, moment, moment_exact
    type(continuous_field)    :: shear, shear_exact, m(3), m_exact(3), at_edge(2), at_edge_exact(2), clamped(4)
    type(continuous_field)    :: traces_x(5), traces_y(5)
    type(continuous_field), allocatable :: at_x0(:), at_y0(:)
    real(dp)                  :: rigidities(6)
    character(len=32)         :: file
    type(continuous_residual) :: residual
    type(discrete_field)      :: estimate, solution, functional
    type(discrete_residual)   :: R_h
    type(chain)               :: schemes
    type(spline_patch)        :: patch, patches(2)
    real(dp)                  :: J(1)
    integer                   :: k

    if (dimension == 1) then
       omega = continuous_manifold(time=interval(0.0_dp, T_final), space=region(interval(0.0_dp, 1.0_dp)))
    else
       omega = continuous_manifold(time=interval(0.0_dp, T_final), space=region('square.geo'))
    end if
    if (method == 'h') then
       omega_h = omega % discretize(time=points(num_instants), space=points(n + 1))
    else if (method == 'b') then
       write(file,'(a,i0,a)') 'square_q', n, '.msh'
       omega_h = omega % discretize(time=points(num_instants), space=corners(mesh(trim(file))))
    else if (method == 'e') then
       write(file,'(a,i0,a)') 'square_t', n, '.msh'
       omega_h = omega % discretize(time=points(num_instants), space=corners(mesh(trim(file))))
    else if (method == 'j') then
       patches = joined_halves(p, n)
       omega_h = omega % discretize(time=points(num_instants), space=control_points(patches, 1))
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
       residual     = continuous_residual(omega, [law - law_exact % jet_form()]) &
            &       + continuous_residual(initial, [u - u_exact]) &
            &       + continuous_residual(omega % boundary(x, 0.0_dp), [u - u_exact, &
            &                             u % derivative([x]) - u_exact % derivative([x])]) &
            &       + continuous_residual(omega % boundary(x, 1.0_dp), [moment - moment_exact, shear - shear_exact])
    else
       y         = omega % coordinate('y')
       u_exact      = cos(0.7_dp * x + 0.4_dp) * sin(0.9_dp * y + 0.5_dp) + x * y**2 / 2.0_dp &
            &       + sin(pi * x)**2 * sin(pi * y)**2 * cos(t)
       ! Bell's errors, near 1e-7, meet the march's where the moments
       ! and shears on the free edges vary in time: the part varying in
       ! time zero with its derivatives to the third on every face
       if (method == 'e') u_exact = cos(0.7_dp * x + 0.4_dp) * sin(0.9_dp * y + 0.5_dp) + x * y**2 / 2.0_dp &
            &                     + sin(pi * x)**4 * sin(pi * y)**4 * cos(t)
       if (edge == 'kirchhoff' .or. edge == 'laminate' .or. edge == 'corner') then
          ! the moments of the curvatures, the rigidities D11, D22, D12,
          ! D66, D16 and D26
          if (edge == 'kirchhoff' .or. edge == 'corner') then
             rigidities = [1.0_dp, 1.0_dp, 0.3_dp, 0.35_dp, 0.0_dp, 0.0_dp]
          else
             rigidities = [1.0_dp, 0.8_dp, 0.3_dp, 0.35_dp, 0.1_dp, 0.05_dp]
          end if
          m       = moments(u, x, y, rigidities)
          m_exact = moments(u_exact, x, y, rigidities)
          law       = u % derivative([t]) + m(1) % derivative([x, x]) + 2.0_dp * m(3) % derivative([x, y]) &
               &    + m(2) % derivative([y, y])
          law_exact = u_exact % derivative([t]) + m_exact(1) % derivative([x, x]) &
               &    + 2.0_dp * m_exact(3) % derivative([x, y]) + m_exact(2) % derivative([y, y])
          ! free at x = 1: the moment M_xx and the effective shear
          ! M_xx,x + 2 M_xy,y
          at_edge       = [m(1), m(1) % derivative([x]) + 2.0_dp * m(3) % derivative([y])]
          at_edge_exact = [m_exact(1), m_exact(1) % derivative([x]) + 2.0_dp * m_exact(3) % derivative([y])]
       else
          ! the moment, the flexural rigidity times the laplacian
          moment       = rigidity * (u % derivative([x, x]) + u % derivative([y, y]))
          moment_exact = rigidity * (u_exact % derivative([x, x]) + u_exact % derivative([y, y]))
          law          = u % derivative([t]) + moment % derivative([x, x]) + moment % derivative([y, y])
          law_exact    = u_exact % derivative([t]) + moment_exact % derivative([x, x]) + moment_exact % derivative([y, y])
          ! the value and the moment
          at_edge       = [u, moment]
          at_edge_exact = [u_exact, moment_exact]
       end if
       ! the value and the derivative along the normal on each face but
       ! x = 1, the edge's conditions there, the exact solution's; the
       ! vertex jets of a clamped face fix its tangential slope and its
       ! twist too, the derivatives of its data along the face
       clamped = [u - u_exact, u % derivative([x]) - u_exact % derivative([x]), &
            &     u % derivative([y]) - u_exact % derivative([y]), &
            &     u % derivative([x, y]) - u_exact % derivative([x, y])]
       ! Bell's 2-jets of a clamped face x = const fix u_yy too, and of
       ! y = const u_xx, the second derivatives of its data along it
       traces_x = [clamped, u % derivative([y, y]) - u_exact % derivative([y, y])]
       traces_y = [clamped([1, 3, 2, 4]), u % derivative([x, x]) - u_exact % derivative([x, x])]
       if (edge == 'corner') then
          ! free at x = 1 and at y = 1 under the moment and the effective
          ! shear of each, and at the corner (1, 1) where they meet under
          ! its force 2 M_xy; clamped at x = 0 and y = 0
          free_x = omega % boundary(x, 1.0_dp)
          if (method == 'b') then
             at_x0 = clamped
             at_y0 = clamped([1, 3, 2, 4])
          else if (method == 'e') then
             at_x0 = traces_x
             at_y0 = traces_y
          else
             at_x0 = clamped(1:2)
             at_y0 = clamped([1, 3])
          end if
          residual = continuous_residual(omega, [law - law_exact % jet_form()]) &
               &   + continuous_residual(initial, [u - u_exact]) &
               &   + continuous_residual(omega % boundary(x, 0.0_dp), at_x0) &
               &   + continuous_residual(omega % boundary(x, 1.0_dp), [at_edge(1) - at_edge_exact(1), &
               &                         at_edge(2) - at_edge_exact(2)]) &
               &   + continuous_residual(omega % boundary(y, 0.0_dp), at_y0) &
               &   + continuous_residual(omega % boundary(y, 1.0_dp), [m(2) - m_exact(2), &
               &                         m(2) % derivative([y]) + 2.0_dp * m(3) % derivative([x]) &
               &                         - m_exact(2) % derivative([y]) - 2.0_dp * m_exact(3) % derivative([x])]) &
               &   + continuous_residual(free_x % boundary(y, 1.0_dp), &
               &                         [2.0_dp * (m(3) - m_exact(3))])
       else if (method == 'e') then
          residual = continuous_residual(omega, [law - law_exact % jet_form()]) &
               &   + continuous_residual(initial, [u - u_exact]) &
               &   + continuous_residual(omega % boundary(x, 0.0_dp), traces_x) &
               &   + continuous_residual(omega % boundary(x, 1.0_dp), [at_edge(1) - at_edge_exact(1), &
               &                         at_edge(2) - at_edge_exact(2)]) &
               &   + continuous_residual(omega % boundary(y, 0.0_dp), traces_y) &
               &   + continuous_residual(omega % boundary(y, 1.0_dp), traces_y)
       else if (method == 'b') then
          residual = continuous_residual(omega, [law - law_exact % jet_form()]) &
               &   + continuous_residual(initial, [u - u_exact]) &
               &   + continuous_residual(omega % boundary(x, 0.0_dp), clamped) &
               &   + continuous_residual(omega % boundary(x, 1.0_dp), [at_edge(1) - at_edge_exact(1), &
               &                         at_edge(2) - at_edge_exact(2)]) &
               &   + continuous_residual(omega % boundary(y, 0.0_dp), clamped([1, 3, 2, 4])) &
               &   + continuous_residual(omega % boundary(y, 1.0_dp), clamped([1, 3, 2, 4]))
       else
          residual = continuous_residual(omega, [law - law_exact % jet_form()]) &
               &   + continuous_residual(initial, [u - u_exact]) &
               &   + continuous_residual(omega % boundary(x, 0.0_dp), clamped(1:2)) &
               &   + continuous_residual(omega % boundary(x, 1.0_dp), [at_edge(1) - at_edge_exact(1), &
               &                         at_edge(2) - at_edge_exact(2)]) &
               &   + continuous_residual(omega % boundary(y, 0.0_dp), clamped([1, 3])) &
               &   + continuous_residual(omega % boundary(y, 1.0_dp), clamped([1, 3]))
       end if
    end if
    exact  = continuous_field(omega, [u_exact])
    square = integral((u - u_exact)**2 / 2.0_dp, over=omega % boundary(t, T_final))

    schemes  = chain([(dirk(4), k = 1, num_instants)], from=[(k, k = 1, num_instants)])
    estimate = exact % discretize(omega_h)
    if (method == 'h' .or. method == 'b' .or. method == 'e') then
       R_h = residual % discretize(omega_h, time=schemes, space=finite_element(degree=p))
    else if (method == 'j') then
       R_h = residual % discretize(omega_h, time=schemes, space=isogeometric(patches, 1))
    else
       R_h = residual % discretize(omega_h, time=schemes, space=isogeometric(patch))
    end if
    call R_h % minimize(estimate, solution)
    functional = square % at(solution)
    call functional % values(J)
    error = sqrt(2.0_dp * J(1))

  end function clamped_error

  !===================================================================!
  ! Returns the error in L2 of the elastic plate of operation_elasticity
  ! on the unit square, h = 0.2, E = 1, nu = 0.3, under the force of a
  ! manufactured displacement, clamped on its four edges with its data:
  ! 'b', the vertex jets of order one on the quadrangles of n cells a
  ! side, a clamped edge fixing too the slopes of u, v and w along it
  ! and the twist of w; 's', the square as a patch of degree p, n spans
  ! a side
  !===================================================================!

  real(dp) function plate_error(method, p, n) result(error)

    character(len=*), intent(in) :: method
    integer         , intent(in) :: p, n

    real(dp), parameter :: a = 0.1_dp, modulus = 1.0_dp, poisson = 0.3_dp, h = 0.2_dp

    type(continuous_manifold) :: omega
    type(discrete_manifold)   :: omega_h
    type(continuous_field)    :: x, y, c(2), exact(3), d(3), hs(3,2), es(2,2), ns(2,2), ps(3,2), ms(2,2), force(3)
    type(continuous_field)    :: lagrangian, law(3), rest, square, thickness
    type(continuous_field), allocatable :: clamp(:)
    type(continuous_residual) :: residual
    type(discrete_field)      :: estimate, solution, functional
    type(discrete_residual)   :: R_h
    type(elastic_body)        :: body
    type(spline_patch)        :: patch
    real(dp)                  :: J(1), membrane, bending
    integer                   :: i, b, e, f
    character(len=32)         :: file

    omega = continuous_manifold(time=interval(0.0_dp, 1.0_dp), space=region('square.geo'))
    if (method == 'b') then
       write(file,'(a,i0,a)') 'square_q', n, '.msh'
       omega_h = omega % discretize(time=points(2), space=corners(mesh(trim(file))))
    else
       patch   = spline_patch([0.0_dp, 0.0_dp], [1.0_dp, 1.0_dp], p, [n, n])
       omega_h = omega % discretize(time=points(2), space=control_points(patch))
    end if
    x = omega % coordinate('x')
    y = omega % coordinate('y')
    c = [x, y]
    thickness = h + 0.0_dp * x
    body = elastic_plate(omega, 'plate', x, y, 1.0_dp, modulus, poisson, thickness)
    d = [body % u, body % v, body % w]

    exact(1) = a * sin(x) * cos(y)
    exact(2) = a * cos(x) * sin(y + 0.3_dp)
    exact(3) = a * (cos(0.7_dp * x + 0.4_dp) * sin(0.9_dp * y + 0.5_dp) + x * y**2 / 2.0_dp)

    ! the exact force: the membrane's first Piola stress P = (I + H) N
    ! and the moments M, E_i = P_ia,a - (M_11,xx + M_22,yy + 2 M_12,xy)
    ! for i = 3
    membrane = modulus * h / (1.0_dp - poisson**2)
    bending  = modulus * h**3 / (12.0_dp * (1.0_dp - poisson**2))
    do i = 1, 3
       do b = 1, 2
          hs(i, b) = exact(i) % derivative([c(b)])
       end do
    end do
    es = green_strain(hs)
    ns(1,1) = membrane * (es(1,1) + poisson * es(2,2))
    ns(2,2) = membrane * (es(2,2) + poisson * es(1,1))
    ns(1,2) = (membrane * (1.0_dp - poisson)) * es(1,2)
    ns(2,1) = ns(1,2)
    do i = 1, 3
       do b = 1, 2
          ps(i, b) = hs(i, 1) * ns(1, b) + hs(i, 2) * ns(2, b)
          if (i <= 2) ps(i, b) = ps(i, b) + ns(i, b)
       end do
    end do
    ms(1,1) = bending * (exact(3) % derivative([x, x]) + poisson * exact(3) % derivative([y, y]))
    ms(2,2) = bending * (exact(3) % derivative([y, y]) + poisson * exact(3) % derivative([x, x]))
    ms(1,2) = (bending * (1.0_dp - poisson)) * exact(3) % derivative([x, y])
    do i = 1, 3
       force(i) = ps(i,1) % derivative([x]) + ps(i,2) % derivative([y])
    end do
    force(3) = force(3) - (ms(1,1) % derivative([x, x]) + ms(2,2) % derivative([y, y]) &
         & + 2.0_dp * ms(1,2) % derivative([x, y]))

    lagrangian = 0.0_dp - body % energy
    do i = 1, 3
       law(i) = lagrangian % stationarity(d(i), c) - force(i) % jet_form()
    end do
    residual = continuous_residual(omega, law)
    do f = 1, 2
       do e = 0, 1
          if (method == 'b') then
             clamp = [d(1) - exact(1), d(2) - exact(2), d(3) - exact(3), &
                  &   d(3) % derivative([c(f)]) - exact(3) % derivative([c(f)]), &
                  &   d(3) % derivative([c(3 - f)]) - exact(3) % derivative([c(3 - f)]), &
                  &   d(3) % derivative([x, y]) - exact(3) % derivative([x, y]), &
                  &   d(1) % derivative([c(3 - f)]) - exact(1) % derivative([c(3 - f)]), &
                  &   d(2) % derivative([c(3 - f)]) - exact(2) % derivative([c(3 - f)])]
          else
             clamp = [d(1) - exact(1), d(2) - exact(2), d(3) - exact(3), &
                  &   d(3) % derivative([c(f)]) - exact(3) % derivative([c(f)])]
          end if
          residual = residual + continuous_residual(omega % boundary(c(f), real(e, dp)), clamp)
       end do
    end do
    square = integral((d(1) - exact(1))**2 + (d(2) - exact(2))**2 + (d(3) - exact(3))**2, &
         & over=omega % boundary(omega % coordinate('t'), 1.0_dp))

    rest     = continuous_field(omega, [0.0_dp, 0.0_dp, 0.0_dp])
    estimate = rest % discretize(omega_h)
    if (method == 'b') then
       R_h = residual % discretize(omega_h, time=chain([dirk(2), dirk(2)], from=[1, 2]), space=finite_element(degree=3))
    else
       R_h = residual % discretize(omega_h, time=chain([dirk(2), dirk(2)], from=[1, 2]), space=isogeometric(patch))
    end if
    call R_h % minimize(estimate, solution)
    functional = square % at(solution)
    call functional % values(J)
    error = sqrt(J(1))

  end function plate_error


  !===================================================================!
  ! Returns the moments M_xx, M_yy and M_xy of a field's curvatures
  ! u_xx, u_yy and 2 u_xy along x and y, the rigidities D11, D22, D12,
  ! D66, D16 and D26
  !===================================================================!

  function moments(w, x, y, d) result(mo)

    type(continuous_field), intent(in) :: w, x, y
    real(dp)              , intent(in) :: d(6)
    type(continuous_field)             :: mo(3)

    type(continuous_field) :: curvature(3)

    curvature = [w % derivative([x, x]), w % derivative([y, y]), 2.0_dp * w % derivative([x, y])]
    mo(1) = d(1) * curvature(1) + d(3) * curvature(2) + d(5) * curvature(3)
    mo(2) = d(3) * curvature(1) + d(2) * curvature(2) + d(6) * curvature(3)
    mo(3) = d(5) * curvature(1) + d(6) * curvature(2) + d(4) * curvature(3)

  end function moments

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

  !===================================================================!
  ! Returns the unit square as two patches of degree p meeting along the
  ! skewed face from (0.4, 0) to (0.6, 1), each the bilinear map of its
  ! quadrangle, n / 2 spans along x and n along y, each inner knot
  ! double, C^(p-2) across it, the control points the map's images of
  ! the Greville abscissae
  !===================================================================!

  function joined_halves(p, n) result(patches)

    integer, intent(in) :: p, n
    type(spline_patch)  :: patches(2)

    type(knot_vector)     :: axis(2)
    real(dp), allocatable :: gx(:), gy(:), point(:,:)
    real(dp)              :: corner(2, 4)
    integer               :: b, i, j, a, spans(2)

    spans = [n / 2, n]
    do a = 1, 2
       axis(a) = knot_vector(p, [spread(0.0_dp, 1, p + 1), [((real(i, dp) / spans(a), j = 1, 2), &
            & i = 1, spans(a) - 1)], spread(1.0_dp, 1, p + 1)])
    end do
    gx = axis(1) % greville()
    gy = axis(2) % greville()
    do b = 1, 2
       if (b == 1) then
          corner = reshape([0.0_dp, 0.0_dp, 0.4_dp, 0.0_dp, 0.0_dp, 1.0_dp, 0.6_dp, 1.0_dp], [2, 4])
       else
          corner = reshape([0.4_dp, 0.0_dp, 1.0_dp, 0.0_dp, 0.6_dp, 1.0_dp, 1.0_dp, 1.0_dp], [2, 4])
       end if
       allocate(point(2, size(gx) * size(gy)))
       do i = 1, size(gx)
          do j = 1, size(gy)
             point(:, (i - 1) * size(gy) + j) = (1.0_dp - gx(i)) * (1.0_dp - gy(j)) * corner(:, 1) &
                  & + gx(i) * (1.0_dp - gy(j)) * corner(:, 2) + (1.0_dp - gx(i)) * gy(j) * corner(:, 3) &
                  & + gx(i) * gy(j) * corner(:, 4)
          end do
       end do
       patches(b) = spline_patch(axis, point)
       deallocate(point)
    end do

  end function joined_halves

end program fourth_order
