!=====================================================================!
! THE HEAT EQUATION BY THE ELEMENTS OF A DEGREE AND BY SPLINES: a law
! solved through the method on each new basis, converging at its order.
!
!      u_t - div(k grad u) - f = 0      on [0, T] x B,   k = 1 + x / 2,
!
! B the unit square, u at t = 0 and on its faces x = 0, y = 0 and y = 1
! the exact solution's, and on the face x = 1 its flux (1 + x/2) u_x, a
! natural condition, T = 1/2, f the law applied to the exact solution,
! a function of the coordinates (forcing), so that the law's fluxes are
! the unknown's alone and the flux on x = 1 is a load of the exact
! solution's value there; a forcing written in flux form, its own
! fluxes beside the unknown's, would leave the face's data zero
!
!      u = cos(0.7 x + 0.4) sin(0.9 y + 0.5) + sin(pi x / 2) sin(pi y) cos(t),
!
! not zero on the faces, so that the law reads how each basis states
! the data there: the lattice values at their nodes, the splines by
! the interpolant at the Greville abscissae of each face's trace
! (face_rows, operation_isogeometric), and the flux by its work on the
! face through the face's quadrature (natural_load,
! operation_lagrangian). The data on the faces are constant in time,
! the part that varies in time zero on them with its flux on x = 1:
! under data that vary in time on the faces a family's stages, of the
! first order, lower its order there, an error of the march and not of
! the basis. The time by Hairer and Wanner's DIRK of the fourth order,
! its error below the space's; the error is measured in L2 over the
! square at T, where the weights are the space's, all positive (over
! the manifold the family's weights, some negative, integrate an error
! below theirs to a negative number).
!
! The region is discretized at the nodes of the lattice values of
! degree p on the cells of a mesh of quadrangles, of triangles, or of
! both, the square's half x < 1/2 of quadrangles (mixed.geo),
!
!      omega_h = omega % discretize(time=..., space=nodes(mesh(file), p))
!      R_h     = residual % discretize(omega_h, time=..., space=finite_element(degree=p))
!
! or at the control points of a B-spline patch of degree p on the
! square, its geometry formed once on two spans, every control point
! moved by 0.03 sin(2 pi g) along each axis (zero at the faces' ends,
! along each face), so that the map of the parameters is not affine,
! and refined to n spans by knots inserted, which keep it,
!
!      omega_h = omega % discretize(time=..., space=control_points(patch))
!      R_h     = residual % discretize(omega_h, time=..., space=isogeometric(patch))
!
! In three coordinates B is the unit cube of hexahedra beside prisms,
! its layers along z (mixed.geo with solid = 1), and
! u = cos(0.7 x + 0.4) sin(0.9 y + 0.5) cos(0.6 z + 0.2)
!   + sin(pi x / 2) sin(pi y) sin(pi z) cos(t), its flux on x = 1 and
! its values on the other faces. On a line, the interval [0, 1], the
! law is u_t - (k u_x)_x - f = 0 and u = cos(0.7 x + 0.4)
! + sin(pi x / 2) cos(t), u at x = 0 and the flux k u_x at x = 1 the
! exact solution's, discretized at the nodes of the lattice values of
! degree p on the segments between n + 1 points,
!
!      omega_h = omega % discretize(time=..., space=nodes(points(n + 1), p))
!
! A law that reads a derivative along two coordinates of space,
!
!      u_t - (u_xx + u_yy + u_xy / 2) - f = 0,
!
! elliptic in space, on the periodic square of side 2 pi (periodic.geo)
! with u = cos(x + 0.4) sin(y + 0.5) + sin(x) cos(y) cos(t), is solved
! through the finite differences of the order p at the centres of its
! quadrangles, u_xy the fit's derivative of the multi-index (1, 1)
! (index_rows),
!
!      omega_h = omega % discretize(time=..., space=mesh(file))
!      R_h     = residual % discretize(omega_h, time=..., space=finite_difference(order=p))
!
! its error falling at the order p.
!
! The error falls at the order p + 1 as the cells or the spans are
! halved; each case prints its errors and its rate, the splines from 8
! spans, where their rates have settled. run.sh makes the meshes,
! square_q*.msh and square_t*.msh from the square of graph-scheme,
! mixed_s*.msh and mixed_c*.msh from mixed.geo and periodic_*.msh from
! periodic.geo.
!=====================================================================!

program heat_elements

  use util_precision          , only : dp
  use operation_manifold      , only : continuous_manifold, discrete_manifold, interval, region, points, mesh, &
       &                               nodes, control_points
  use operation_field         , only : continuous_field, discrete_field, integral
  use operation_field         , only : sin, cos, operator(+), operator(-), operator(*), operator(/), operator(**)
  use operation_lagrangian    , only : continuous_residual, discrete_residual, operator(+)
  use operation_family        , only : dirk, chain
  use operation_finite_element, only : finite_element
  use operation_isogeometric  , only : isogeometric
  use operation_finite_difference, only : finite_difference
  use operation_spline        , only : knot_vector, spline_patch

  implicit none

  real(dp), parameter :: pi = acos(-1.0_dp), T_final = 0.5_dp
  integer , parameter :: num_instants = 21
  integer :: nfail

  nfail = 0
  call converges('the values of degree 2 on quadrangles', 'q', 2, [4, 8], nfail)
  call converges('the values of degree 2 on triangles', 't', 2, [4, 8], nfail)
  call converges('the values of degree 3 on quadrangles', 'q', 3, [4, 8], nfail)
  call converges('the values of degree 2 on quadrangles beside triangles', 'm', 2, [4, 8], nfail)
  call converges('the values of degree 3 on quadrangles beside triangles', 'm', 3, [4, 8], nfail)
  call converges('the values of degree 2 on hexahedra beside prisms', 'c', 2, [2, 4], nfail)
  call converges('the values of degree 2 on a line', 'l', 2, [8, 16], nfail)
  call converges('the values of degree 3 on a line', 'l', 3, [8, 16], nfail)
  call converges('B-splines of degree 2', 's', 2, [8, 16], nfail)
  call converges('B-splines of degree 3', 's', 3, [8, 16], nfail)
  call converges('finite differences of order 2, reading u_xy', 'd', 2, [16, 32], nfail, expected=2)
  if (nfail > 0) error stop 1

contains

  !===================================================================!
  ! Reports the rate of the error of a basis between two divisions
  !===================================================================!

  subroutine converges(label, method, p, divisions, nfail, expected)

    character(len=*), intent(in)           :: label, method
    integer         , intent(in)           :: p, divisions(2)
    integer         , intent(inout)        :: nfail
    integer         , intent(in), optional :: expected

    real(dp) :: error(2), rate
    integer  :: k, order

    order = p + 1
    if (present(expected)) order = expected
    do k = 1, 2
       if (method == 'l') then
          error(k) = line_error(p, divisions(k))
       else if (method == 'c') then
          error(k) = solid_error(p, divisions(k))
       else if (method == 'd') then
          error(k) = cross_error(p, divisions(k))
       else
          error(k) = heat_error(method, p, divisions(k))
       end if
    end do
    rate = log(error(1) / error(2)) / log(real(divisions(2), dp) / real(divisions(1), dp))
    if (abs(rate - real(order, dp)) < 0.3_dp) then
       write(*,'(1x,a,a,a,2es10.2,a,f5.2,a,i0)') 'PASS : heat: ', label, ', errors ', error, ', rate ', rate, &
            & ', expected ', order
    else
       write(*,'(1x,a,a,a,2es10.2,a,f5.2,a,i0)') 'FAIL : heat: ', label, ', errors ', error, ', rate ', rate, &
            & ', expected ', order
       nfail = nfail + 1
    end if

  end subroutine converges

  !===================================================================!
  ! Returns the error in L2 over the square at T of the heat equation
  ! by the basis of the method ('q', 't' or 'm', the lattice values of
  ! degree p on the mesh of n cells a side of quadrangles, triangles or
  ! both; 's', a B-spline patch of degree p of n spans a side)
  !===================================================================!

  real(dp) function heat_error(method, p, n) result(error)

    character(len=*), intent(in) :: method
    integer         , intent(in) :: p, n

    type(continuous_manifold) :: omega, initial
    type(discrete_manifold)   :: omega_h
    type(continuous_field)    :: t, x, y, u, u_exact, exact, square, flux_law, flux_exact, q(2), q_exact(2)
    type(continuous_residual) :: r, ic, residual
    type(discrete_field)      :: estimate, solution, functional
    type(discrete_residual)   :: R_h
    type(chain)               :: schemes
    type(spline_patch)        :: patch
    real(dp)                  :: J(1)
    integer                   :: k
    character(len=32)         :: file

    omega = continuous_manifold(time=interval(0.0_dp, T_final), space=region('square.geo'))
    if (method == 's') then
       patch   = moved_square(p, n)
       omega_h = omega % discretize(time=points(num_instants), space=control_points(patch))
    else
       write(file,'(a,a,i0,a)') 'square_', method, n, '.msh'
       if (method == 'm') write(file,'(a,i0,a)') 'mixed_s', n, '.msh'
       omega_h = omega % discretize(time=points(num_instants), space=nodes(mesh(trim(file)), p))
    end if
    t       = omega % coordinate('t')
    x       = omega % coordinate('x')
    y       = omega % coordinate('y')
    initial = omega % boundary(t, 0.0_dp)
    u_exact = cos(0.7_dp * x + 0.4_dp) * sin(0.9_dp * y + 0.5_dp) + sin(pi * x / 2.0_dp) * sin(pi * y) * cos(t)
    exact   = continuous_field(omega, [u_exact])
    u       = omega % unknown('u')

    ! the law in flux form, f the law applied to the exact solution
    q(1)       = (1.0_dp + x / 2.0_dp) * u % derivative([x])
    q(2)       = (1.0_dp + x / 2.0_dp) * u % derivative([y])
    q_exact(1) = (1.0_dp + x / 2.0_dp) * u_exact % derivative([x])
    q_exact(2) = (1.0_dp + x / 2.0_dp) * u_exact % derivative([y])
    flux_law   = q(1) % derivative([x]) + q(2) % derivative([y])
    flux_exact = q_exact(1) % derivative([x]) + q_exact(2) % derivative([y])
    r  = continuous_residual(omega, [u % derivative([t]) - flux_law - forcing(u_exact % derivative([t]) - flux_exact)])
    ic = continuous_residual(initial, [u - u_exact])
    residual = r + ic + continuous_residual(omega % boundary(x, 0.0_dp), [u - u_exact]) &
         &   + continuous_residual(omega % boundary(x, 1.0_dp), [q(1) - q_exact(1)]) &
         &   + continuous_residual(omega % boundary(y, 0.0_dp), [u - u_exact]) &
         &   + continuous_residual(omega % boundary(y, 1.0_dp), [u - u_exact])
    square = integral((u - u_exact)**2 / 2.0_dp, over=omega % boundary(t, T_final))

    schemes  = chain([(dirk(4), k = 1, num_instants)], from=[(k, k = 1, num_instants)])
    estimate = exact % discretize(omega_h)
    if (method == 's') then
       R_h = residual % discretize(omega_h, time=schemes, space=isogeometric(patch))
    else
       R_h = residual % discretize(omega_h, time=schemes, space=finite_element(degree=p))
    end if
    call R_h % minimize(estimate, solution)
    functional = square % at(solution)
    call functional % values(J)
    error = sqrt(2.0_dp * J(1))

  end function heat_error

  !===================================================================!
  ! Returns the error in L2 over the cube at T of the heat equation by
  ! the lattice values of degree p on the hexahedra and prisms of n
  ! cells a side
  !===================================================================!

  real(dp) function solid_error(p, n) result(error)

    integer, intent(in) :: p, n

    type(continuous_manifold) :: omega, initial
    type(discrete_manifold)   :: omega_h
    type(continuous_field)    :: t, x, y, z, u, u_exact, exact, square, flux_law, flux_exact, q(3), q_exact(3)
    type(continuous_residual) :: residual
    type(discrete_field)      :: estimate, solution, functional
    type(discrete_residual)   :: R_h
    type(chain)               :: schemes
    real(dp)                  :: J(1)
    integer                   :: k
    character(len=32)         :: file

    omega = continuous_manifold(time=interval(0.0_dp, T_final), space=region('cube.geo'))
    write(file,'(a,i0,a)') 'mixed_c', n, '.msh'
    omega_h = omega % discretize(time=points(num_instants), space=nodes(mesh(trim(file)), p))
    t       = omega % coordinate('t')
    x       = omega % coordinate('x')
    y       = omega % coordinate('y')
    z       = omega % coordinate('z')
    initial = omega % boundary(t, 0.0_dp)
    u_exact = cos(0.7_dp * x + 0.4_dp) * sin(0.9_dp * y + 0.5_dp) * cos(0.6_dp * z + 0.2_dp) &
         &  + sin(pi * x / 2.0_dp) * sin(pi * y) * sin(pi * z) * cos(t)
    exact   = continuous_field(omega, [u_exact])
    u       = omega % unknown('u')

    ! the law in flux form, f the law applied to the exact solution
    q(1)       = (1.0_dp + x / 2.0_dp) * u % derivative([x])
    q(2)       = (1.0_dp + x / 2.0_dp) * u % derivative([y])
    q(3)       = (1.0_dp + x / 2.0_dp) * u % derivative([z])
    q_exact(1) = (1.0_dp + x / 2.0_dp) * u_exact % derivative([x])
    q_exact(2) = (1.0_dp + x / 2.0_dp) * u_exact % derivative([y])
    q_exact(3) = (1.0_dp + x / 2.0_dp) * u_exact % derivative([z])
    flux_law   = q(1) % derivative([x]) + q(2) % derivative([y]) + q(3) % derivative([z])
    flux_exact = q_exact(1) % derivative([x]) + q_exact(2) % derivative([y]) + q_exact(3) % derivative([z])
    residual = continuous_residual(omega, [u % derivative([t]) - flux_law - forcing(u_exact % derivative([t]) - flux_exact)]) &
         &   + continuous_residual(initial, [u - u_exact]) &
         &   + continuous_residual(omega % boundary(x, 0.0_dp), [u - u_exact]) &
         &   + continuous_residual(omega % boundary(x, 1.0_dp), [q(1) - q_exact(1)]) &
         &   + continuous_residual(omega % boundary(y, 0.0_dp), [u - u_exact]) &
         &   + continuous_residual(omega % boundary(y, 1.0_dp), [u - u_exact]) &
         &   + continuous_residual(omega % boundary(z, 0.0_dp), [u - u_exact]) &
         &   + continuous_residual(omega % boundary(z, 1.0_dp), [u - u_exact])
    square = integral((u - u_exact)**2 / 2.0_dp, over=omega % boundary(t, T_final))

    schemes  = chain([(dirk(4), k = 1, num_instants)], from=[(k, k = 1, num_instants)])
    estimate = exact % discretize(omega_h)
    R_h      = residual % discretize(omega_h, time=schemes, space=finite_element(degree=p))
    call R_h % minimize(estimate, solution)
    functional = square % at(solution)
    call functional % values(J)
    error = sqrt(2.0_dp * J(1))

  end function solid_error

  !===================================================================!
  ! Returns the error in L2 over the periodic square at T of the law
  ! reading u_xy by the finite differences of the order p at the centres
  ! of its quadrangles, n a side
  !===================================================================!

  real(dp) function cross_error(p, n) result(error)

    integer, intent(in) :: p, n

    type(continuous_manifold) :: omega
    type(discrete_manifold)   :: omega_h
    type(continuous_field)    :: t, x, y, u, u_exact, exact, square, law, law_exact
    type(continuous_residual) :: residual
    type(discrete_field)      :: estimate, solution, functional
    type(discrete_residual)   :: R_h
    type(chain)               :: schemes
    real(dp)                  :: J(1)
    integer                   :: k
    character(len=32)         :: file

    omega = continuous_manifold(time=interval(0.0_dp, T_final), space=region('periodic.geo'))
    write(file,'(a,i0,a)') 'periodic_', n, '.msh'
    omega_h = omega % discretize(time=points(num_instants), space=mesh(trim(file)))
    t       = omega % coordinate('t')
    x       = omega % coordinate('x')
    y       = omega % coordinate('y')
    u_exact = cos(x + 0.4_dp) * sin(y + 0.5_dp) + sin(x) * cos(y) * cos(t)
    exact   = continuous_field(omega, [u_exact])
    u       = omega % unknown('u')

    law       = u % derivative([x, x]) + u % derivative([y, y]) + u % derivative([x, y]) / 2.0_dp
    law_exact = u_exact % derivative([x, x]) + u_exact % derivative([y, y]) + u_exact % derivative([x, y]) / 2.0_dp
    residual = continuous_residual(omega, [u % derivative([t]) - law - forcing(u_exact % derivative([t]) - law_exact)]) &
         &   + continuous_residual(omega % boundary(t, 0.0_dp), [u - u_exact])
    square = integral((u - u_exact)**2 / 2.0_dp, over=omega % boundary(t, T_final))

    schemes  = chain([(dirk(4), k = 1, num_instants)], from=[(k, k = 1, num_instants)])
    estimate = exact % discretize(omega_h)
    R_h      = residual % discretize(omega_h, time=schemes, space=finite_difference(order=p))
    call R_h % minimize(estimate, solution)
    functional = square % at(solution)
    call functional % values(J)
    error = sqrt(2.0_dp * J(1))

  end function cross_error

  !===================================================================!
  ! Returns the error in L2 over the line at T of the heat equation by
  ! the lattice values of degree p on n segments
  !===================================================================!

  real(dp) function line_error(p, n) result(error)

    integer, intent(in) :: p, n

    type(continuous_manifold) :: omega, initial
    type(discrete_manifold)   :: omega_h
    type(continuous_field)    :: t, x, u, u_exact, exact, square, flux_law, flux_exact, q, q_exact
    type(continuous_residual) :: residual
    type(discrete_field)      :: estimate, solution, functional
    type(discrete_residual)   :: R_h
    type(chain)               :: schemes
    real(dp)                  :: J(1)
    integer                   :: k

    omega   = continuous_manifold(time=interval(0.0_dp, T_final), space=region(interval(0.0_dp, 1.0_dp)))
    omega_h = omega % discretize(time=points(num_instants), space=nodes(points(n + 1), p))
    t       = omega % coordinate('t')
    x       = omega % coordinate('x')
    initial = omega % boundary(t, 0.0_dp)
    u_exact = cos(0.7_dp * x + 0.4_dp) + sin(pi * x / 2.0_dp) * cos(t)
    exact   = continuous_field(omega, [u_exact])
    u       = omega % unknown('u')

    ! the law in flux form, f the law applied to the exact solution
    q          = (1.0_dp + x / 2.0_dp) * u % derivative([x])
    q_exact    = (1.0_dp + x / 2.0_dp) * u_exact % derivative([x])
    flux_law   = q % derivative([x])
    flux_exact = q_exact % derivative([x])
    residual = continuous_residual(omega, [u % derivative([t]) - flux_law - forcing(u_exact % derivative([t]) - flux_exact)]) &
         &   + continuous_residual(initial, [u - u_exact]) &
         &   + continuous_residual(omega % boundary(x, 0.0_dp), [u - u_exact]) &
         &   + continuous_residual(omega % boundary(x, 1.0_dp), [q - q_exact])
    square = integral((u - u_exact)**2 / 2.0_dp, over=omega % boundary(t, T_final))

    schemes  = chain([(dirk(4), k = 1, num_instants)], from=[(k, k = 1, num_instants)])
    estimate = exact % discretize(omega_h)
    R_h      = residual % discretize(omega_h, time=schemes, space=finite_element(degree=p))
    call R_h % minimize(estimate, solution)
    functional = square % at(solution)
    call functional % values(J)
    error = sqrt(2.0_dp * J(1))

  end function line_error

  !===================================================================!
  ! Returns the forcing of a law, its value at the exact solution, as a
  ! function of the coordinates: every derivative of the exact solution
  ! taken, so that no flux of it is a flux of the law
  !===================================================================!

  function forcing(at_exact) result(f)

    type(continuous_field), intent(in) :: at_exact
    type(continuous_field)             :: f

    f = at_exact % jet_form()

  end function forcing

  !===================================================================!
  ! Returns the B-spline patch of degree p and n spans a side on the
  ! unit square, n even: its geometry on two spans, open knots, the
  ! control points at their Greville abscissae moved by 0.03 sin(2 pi g)
  ! along each axis, then the knots k / n inserted, the geometry kept
  !===================================================================!

  function moved_square(p, n) result(patch)

    integer, intent(in) :: p, n
    type(spline_patch)  :: patch

    type(knot_vector)     :: axis
    real(dp), allocatable :: g(:), point(:,:), knots(:)
    integer               :: i, j, m

    axis = knot_vector(p, [spread(0.0_dp, 1, p + 1), [0.5_dp], spread(1.0_dp, 1, p + 1)])
    g    = axis % greville()
    m    = size(g)
    allocate(point(2, m * m))
    do i = 1, m
       do j = 1, m
          point(:, (i - 1) * m + j) = [g(i), g(j)] + 0.03_dp * [sin(2.0_dp * pi * g(i)), sin(2.0_dp * pi * g(j))]
       end do
    end do
    patch = spline_patch([axis, axis], point)
    knots = pack([(real(i, dp) / n, i = 1, n - 1)], [(2 * i /= n, i = 1, n - 1)])
    patch = patch % refined(1, patch % axis(1) % inserted(knots))
    patch = patch % refined(2, patch % axis(2) % inserted(knots))

  end function moved_square

end program heat_elements
