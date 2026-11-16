!=====================================================================!
! LAWS OF THE SECOND ORDER BY THE ELEMENTS OF A DEGREE AND BY SPLINES:
! the heat equation and the elastic solid, each solved through the
! method on each new basis, converging at its order.
!
! The heat equation,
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
! or at the control points of four patches, one a quadrant, each moved
! the same way and joined to its neighbours along the faces they share,
! their control points there the same (joined_points),
!
!      omega_h = omega % discretize(time=..., space=control_points(patches))
!      R_h     = residual % discretize(omega_h, time=..., space=isogeometric(patches))
!
! In three coordinates B is the unit cube of hexahedra beside prisms,
! its layers along z (mixed.geo with solid = 1), or of hexahedra beside
! pyramids, each cube of its half x > 1/2 six of them about its centre
! and two tetrahedra on the face x = 1 (hybrid.py), the pyramids of
! degree 2 those of Bergot, Cohen and Durufle, and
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
! its error falling at the order p. The same finite differences at the
! corners of the square's quadrangles solve u_t - lap u - f = 0 with
! the values on the faces x = 0, y = 0 and y = 1 and on x = 1 the value
! or the slope u_x; under the slope the second derivative along x at a
! point of x = 1 is fitted with the slope as a datum (datum_rows), and
! the point keeps its law's row, at the order p too.
!
! The flux on x = 1 is also stated with a design, (1 + x/2) u_x
! - s q_exact - w = 0 at s = 0.9 and w = 0, its data a load whose rate
! in the design the residual's design partial reads (natural_load):
! dJ/ds, J the integral of (u - u_exact)^2 / 2 over the manifold, by
! the expansion along the design, by the adjoint, -kappa_s, and by the
! central difference of J agree, and the flux condition's multiplier
! integrated over time is kappa_w = -dJ/dw, the condition's reaction
! to a shift of the flux at every point of its face.
!
! The Lagrangian partitions itself. On the line, its flux on x = 1
! stated as s times the exact solution's, the pin s = 1.3 paired with
! kappa and J the integral of (u - u_exact)^2 / 2 over the manifold,
! the manifold is cut at x = 1/2, and at 1/4 and 5/8 (partition), its
! image's points cut at the same values, the Lagrangian restricted to
! each part, the estimate restricted by position, and the join of the
! parts' images solved,
!
!      parts  = omega % partition(x, at=cuts)
!      images = omega_h % partition(parts)
!      L_h    = joined_lagrangian(Lagrangian % partition(parts), images, time=..., space=...)
!
! each later part's unknown the pullback of the first's across the cut
! before it, the field continuous there, and the parts' tested rows
! added at each cut by their shares of its point, so that the join's
! rows are the whole's: J, the sum of the parts' objectives, dJ/ds by
! the expansion and -kappa by the adjoint are the whole's to rounding,
! by the values of degree 1 and 2. Each part pins the design it reads,
! and the parts' multipliers are its shares, kappa = sum over p of
! kappa_p; a bound on the design, s <= 0.9 paired with mu in place of
! the pin, is stated once, on the first part, and the design iteration
! moves the one design of the parts, its members: the design found and
! mu are the whole's. The linear solution u = 0.3 + 0.7 x, which the
! values of degree 1 state exactly, is exact in two parts of unequal
! spacing, 1/4 beside 1/16, at s = 1: the rows of the cut add only by
! their shares.
!
! The error falls at the order p + 1 as the cells or the spans are
! halved; each case prints its errors and its rate, the splines from 8
! spans, where their rates have settled. run.sh makes the meshes,
! square_q*.msh, to 64 a side, and square_t*.msh from the square of
! graph-scheme,
! mixed_s*.msh and mixed_c*.msh from mixed.geo and periodic_*.msh from
! periodic.geo.
!
! The elastic solid of operation_elasticity is a law written once and
! read by either method: St Venant and Kirchhoff's energy,
! lambda / 2 (tr E)^2 + mu E : E, of Green's strain
! E = (H + H^T + H^T H) / 2 of the slopes H of the displacement d,
! E = 1 and nu = 0.3. Its law is the stationarity of minus the energy
! in d (stationarity) less the force of a manufactured displacement
! d*, the divergence of its first Piola stress P = (I + H) S, on the
! unit cube. It is static, stated over [0, 1] at two instants, the
! time by DIRK(2) from the first, so that the instants read one
! equilibrium. It is clamped with d* on x = 0, and on its five other
! faces under the traction P n of d*, a natural condition. It reads
! the values of degree 1 and 2 on the cube's hexahedra,
! mesh(lower, upper, divisions), and a patch of degree 2,
! spline_patch(lower, upper, degree, spans), and the error of d in L2
! falls at the order p + 1 in each.
!=====================================================================!

program second_order

  use util_precision          , only : dp
  use operation_manifold      , only : continuous_manifold, discrete_manifold, interval, region, points, mesh, &
       &                               nodes, control_points, parameter, corners
  use operation_expansion     , only : expansion
  use operation_field         , only : continuous_field, discrete_field, integral
  use operation_field         , only : sin, cos, exp, operator(+), operator(-), operator(*), operator(/), operator(**)
  use operation_lagrangian    , only : continuous_residual, discrete_residual, continuous_lagrangian, &
       &                               discrete_lagrangian, joined_lagrangian, operator(+), operator(*)
  use operation_family        , only : dirk, chain
  use operation_finite_element, only : finite_element
  use operation_isogeometric  , only : isogeometric
  use operation_finite_difference, only : finite_difference
  use operation_spline        , only : knot_vector, spline_patch
  use operation_elasticity    , only : elastic_body, elastic_solid, first_piola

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
  call converges('the values of degree 2 on hexahedra, pyramids and tetrahedra', 'y', 2, [2, 4], nfail)
  call converges('the values of degree 2 on a line', 'l', 2, [8, 16], nfail)
  call converges('the values of degree 3 on a line', 'l', 3, [8, 16], nfail)
  call converges('B-splines of degree 2', 's', 2, [8, 16], nfail)
  call converges('B-splines of degree 3', 's', 3, [8, 16], nfail)
  call converges('B-splines of degree 2 on four patches joined', 'g', 2, [8, 16], nfail)
  call converges('B-splines of degree 3 on four patches joined', 'g', 3, [8, 16], nfail)
  call converges('finite differences of order 2, reading u_xy', 'd', 2, [16, 32], nfail, expected=2)
  call converges('finite differences of order 4, reading u_xy', 'd', 4, [16, 32], nfail, expected=4)
  call converges('finite differences of order 2, the values on every face', 'v', 2, [16, 32], nfail, expected=2)
  call converges('finite differences of order 4, the values on every face', 'v', 4, [32, 64], nfail, expected=4)
  call converges('finite differences of order 2, the slope on x = 1', 'n', 2, [16, 32], nfail, expected=2)
  call converges('finite differences of order 4, the slope on x = 1', 'n', 4, [16, 32], nfail, expected=4)
  call design_rate(nfail)
  call partitioned(nfail)
  call elastic_converges('the values of degree 1 on hexahedra', 'e', 1, [2, 4], nfail)
  call elastic_converges('the values of degree 2 on hexahedra', 'e', 2, [2, 4], nfail)
  call elastic_converges('B-splines of degree 2', 's', 2, [2, 4], nfail)
  if (nfail > 0) error stop 1

contains

  !===================================================================!
  ! Reports the design rates of a natural condition's data: the flux on
  ! x = 1 stated as s times the exact solution's plus a shift w,
  ! (1 + x/2) u_x - s q_exact - w = 0, by the values of degree 2 on the
  ! quadrangles of 8 a side, J the integral of (u - u_exact)^2 / 2 over
  ! the manifold, at s = 0.9 and w = 0. dJ/ds by the expansion of order
  ! one along the design, by the adjoint, -kappa_s, and by the central
  ! difference of J at s +- 1e-4 agree; and the condition's multiplier
  ! mu, integrated over time by the measure of its rows, is the
  ! condition's reaction to the shift, the work of a unit shift of the
  ! flux at every point of the face,
  !
  !      integral of mu dt = kappa_w = -dJ/dw
  !===================================================================!

  subroutine design_rate(nfail)

    integer, intent(inout) :: nfail

    real(dp), parameter :: h = 1.0e-4_dp
    real(dp)            :: plus(5), minus(5), at(5), central

    plus    = flux_design(0.9_dp + h)
    minus   = flux_design(0.9_dp - h)
    at      = flux_design(0.9_dp)
    central = (plus(1) - minus(1)) / (2.0_dp * h)
    call reported('the design rate of the flux on x = 1, dJ/ds by the expansion, by the adjoint and by central &
         &differences', abs(at(2) - at(3)) <= 1.0e-9_dp * abs(at(2)) .and. &
         & abs(at(2) - central) <= 1.0e-6_dp * abs(at(2)), [at(2), at(3), central], nfail)
    call reported('the multiplier of the flux on x = 1 integrated over time, and kappa_w = -dJ/dw', &
         & abs(at(4) - at(5)) <= 1.0e-9_dp * abs(at(5)), [at(4), at(5)], nfail)

  end subroutine design_rate

  !===================================================================!
  ! Reports the Lagrangian of the heat equation on a line partitioned:
  ! J, dJ/ds by the expansion and -kappa by the adjoint of the join of
  ! two parts and of three are the whole's, by the values of degree 1
  ! and 2, and so are J, the design found and mu under the bound s <=
  ! 0.9, which meets stationarity, dJ/ds + mu = 0, on the whole and on
  ! the parts' solutions assembled; every field of the parts' solutions
  ! assembled, its values and its jet, is the whole's; and the linear
  ! solution is exact in two parts of unequal spacing, its error within
  ! a hundred roundings of its largest value, one
  !===================================================================!

  subroutine partitioned(nfail)

    integer, intent(inout) :: nfail

    real(dp), allocatable :: uniform(:), unequal(:)
    type(discrete_field)  :: whole_h, two_h, three_h
    real(dp)              :: whole(3), two(3), three(3), linear(3), deviation(3), kkt(3)
    integer               :: p, k, b
    character(len=1)      :: degree

    uniform = [(0.0625_dp * k, k = 0, 16)]
    unequal = [0.0_dp, 0.25_dp, (0.5_dp + 0.0625_dp * k, k = 0, 8)]
    do b = 0, 1
       do p = 1, 2
          whole    = line_partitioned(p, uniform, [real(dp) ::], .false., b == 1, kkt(1), whole_h)
          two      = line_partitioned(p, uniform, [0.5_dp], .false., b == 1, kkt(2), two_h)
          three    = line_partitioned(p, uniform, [0.25_dp, 0.625_dp], .false., b == 1, kkt(3), three_h)
          deviation(1) = maxval(abs(two - whole) / abs(whole))
          deviation(2) = maxval(abs(three - whole) / abs(whole))
          deviation(3) = max(fields_deviation(two_h, whole_h), fields_deviation(three_h, whole_h))
          write(degree, '(i1)') p
          if (b == 0) then
             call reported('the Lagrangian on a line of degree ' // degree // ' cut into two parts and into three, &
                  &J, dJ/ds, -kappa and every field against the whole''s', all(deviation <= 1.0e-11_dp), &
                  & [whole(1), deviation], nfail)
          else
             call reported('the Lagrangian on a line of degree ' // degree // ' under s <= 0.9 cut into two parts &
                  &and into three, J, s, mu and every field against the whole''s, and |dJ/ds + mu| / mu', &
                  & all(deviation <= 1.0e-11_dp) .and. all(kkt <= 1.0e-11_dp), [whole(1), deviation, kkt], nfail)
          end if
       end do
    end do
    linear = line_partitioned(1, unequal, [0.5_dp], .true., .false.)
    call reported('the linear solution on a line in two parts of spacing 1/4 beside 1/16, the error sqrt(2 J)', &
         & sqrt(2.0_dp * linear(1)) <= 100.0_dp * epsilon(1.0_dp), [sqrt(2.0_dp * linear(1))], nfail)

  end subroutine partitioned

  !===================================================================!
  ! Returns J, dJ/ds by the expansion and -kappa by the adjoint of the
  ! Lagrangian of the heat equation on a line at the points given, by
  ! the values of degree p, its flux on x = 1 s times the exact
  ! solution's at the pin s = 1.3: of the whole where no cut is given,
  ! and otherwise of the join of its parts, which reads the whole's
  ! estimate and forms the whole's solution, its fields of the points
  ! by position, its multipliers on a factor the sums of the parts'
  ! shares and its nodes the parts'. Linear, of k = 1 and u = 0.3 +
  ! 0.7 x at the pin s = 1. Bounded, J, the design found and the
  ! multiplier mu_s of the bound s <= 0.9 in place of the pin, from s =
  ! 0.5, the bound stated by the first part; with stationarity, the
  ! largest of |dJ/ds + mu_s| / mu_s; with solved, the solution.
  !===================================================================!

  function line_partitioned(p, spaced, cuts, linear, bounded, stationarity, solved) result(rates)

    integer             , intent(in)            :: p
    real(dp)            , intent(in)            :: spaced(:), cuts(:)
    logical             , intent(in)            :: linear, bounded
    real(dp)            , intent(out), optional :: stationarity
    type(discrete_field), intent(out), optional :: solved
    real(dp)                                    :: rates(3)

    type(continuous_manifold)                :: omega
    type(continuous_manifold)  , allocatable :: parts(:)
    type(discrete_manifold)                  :: omega_h
    type(discrete_manifold)    , allocatable :: images(:)
    type(continuous_field)                   :: t, x, s, u, u_exact, exact, q, q_exact, square, kappa
    type(continuous_residual)                :: law, initial, left, right, design
    type(continuous_lagrangian)              :: Lagrangian
    type(continuous_lagrangian), allocatable :: pieces(:)
    type(discrete_field)                     :: estimate, solution, functional, kappa_h
    type(discrete_lagrangian)                :: L_h
    type(chain)                              :: schemes
    real(dp)                                 :: J(2), c, s0
    integer                                  :: k

    if (present(stationarity)) stationarity = 0.0_dp
    c       = merge(0.0_dp, 0.5_dp, linear)
    s0      = merge(1.0_dp, 1.3_dp, linear)
    if (bounded) s0 = 0.5_dp
    omega   = continuous_manifold(time=interval(0.0_dp, T_final), space=region(interval(0.0_dp, 1.0_dp)), &
         &                        design=[parameter('s', s0)])
    omega_h = omega % discretize(time=points(num_instants), space=nodes(points(spaced), p), design=expansion(order=1))
    t       = omega % coordinate('t')
    x       = omega % coordinate('x')
    s       = omega % coordinate('s')
    if (linear) then
       u_exact = 0.3_dp + 0.7_dp * x
    else
       u_exact = cos(0.7_dp * x + 0.4_dp) + sin(pi * x / 2.0_dp) * cos(t)
    end if
    exact   = continuous_field(omega, [u_exact])
    u       = omega % unknown('u')
    q       = (1.0_dp + c * x) * u % derivative([x])
    q_exact = (1.0_dp + c * x) * u_exact % derivative([x])
    law     = continuous_residual(omega, [u % derivative([t]) - q % derivative([x]) &
         &  - forcing(u_exact % derivative([t]) - q_exact % derivative([x]))])
    initial = continuous_residual(omega % boundary(t, 0.0_dp), [u - u_exact])
    left    = continuous_residual(omega % boundary(x, 0.0_dp), [u - u_exact])
    right   = continuous_residual(omega % boundary(x, 1.0_dp), [q - s * forcing(q_exact)])
    if (bounded) then
       design = continuous_residual(omega % design(), [s - 0.9_dp], inequality=.true.)
       kappa  = design % multiplier('mu_s')
    else
       design = continuous_residual(omega % design(), [s - s0])
       kappa  = design % multiplier('kappa')
    end if
    square  = integral((u - u_exact)**2 / 2.0_dp, over=omega)
    Lagrangian = square + law % multiplier('lambda') * law + initial % multiplier('mu') * initial &
         &     + left % multiplier('nu_0') * left + right % multiplier('nu_1') * right + kappa * design
    schemes  = chain([(dirk(4), k = 1, num_instants)], from=[(k, k = 1, num_instants)])
    estimate = exact % discretize(omega_h)
    if (size(cuts) == 0) then
       L_h = Lagrangian % discretize(omega_h, time=schemes, space=finite_element(degree=p))
    else
       parts  = omega % partition(x, at=cuts)
       images = omega_h % partition(parts)
       pieces = Lagrangian % partition(parts)
       L_h    = joined_lagrangian(pieces, images, time=schemes, space=finite_element(degree=p))
    end if
    call L_h % minimize(estimate, solution)
    if (present(solved)) solved = solution
    functional = square % at(solution)
    call functional % values(J)
    rates(1:2) = J(1:2)
    if (bounded) then
       kappa_h  = solution % fields(['mu_s'])
       rates(3) = kappa_h % value(1, 1)
       if (present(stationarity)) stationarity = abs(J(2) + rates(3)) / abs(rates(3))
       kappa_h  = solution % fields(['s'])
       rates(2) = kappa_h % value(1, 1)
    else
       kappa_h  = solution % fields(['kappa'])
       rates(3) = -kappa_h % value(1, 1)
    end if

  end function line_partitioned

  !===================================================================!
  ! Returns the largest difference between two solutions on one image,
  ! field by field by name, of the values over the largest value of the
  ! second's field and of the jet at each of its slots over the largest
  ! entry of the second's, each over one where it is zero
  !===================================================================!

  real(dp) function fields_deviation(a, b) result(largest)

    type(discrete_field), intent(in) :: a, b

    type(discrete_field) :: x, y
    integer              :: k, j

    largest = 0.0_dp
    do k = 1, size(b % name)
       if (any(b % name(1:k - 1) == b % name(k))) cycle
       x = a % fields([b % name(k)])
       y = b % fields([b % name(k)])
       if (size(x % value, 2) /= size(y % value, 2)) then
          largest = huge(1.0_dp)
          return
       end if
       largest = max(largest, maxval(abs(x % value - y % value)) / magnitude(y % value))
       do j = 1, size(y % name)
          largest = max(largest, maxval(abs(x % jet(x % slot(j), :, :) - y % jet(y % slot(j), :, :))) &
               & / magnitude(y % jet(y % slot(j), :, :)))
       end do
    end do

  end function fields_deviation

  !===================================================================!
  ! Returns the largest magnitude of the entries, one where it is zero
  !===================================================================!

  pure real(dp) function magnitude(v)

    real(dp), intent(in) :: v(:,:)

    magnitude = maxval(abs(v))
    if (magnitude == 0.0_dp) magnitude = 1.0_dp

  end function magnitude

  !===================================================================!
  ! Prints a proposition of the heat program and its numbers
  !===================================================================!

  subroutine reported(label, passes, numbers, nfail)
    character(len=*), intent(in)    :: label
    logical         , intent(in)    :: passes
    real(dp)        , intent(in)    :: numbers(:)
    integer         , intent(inout) :: nfail
    if (passes) then
       write(*,'(1x,a,a,3es20.12)') 'PASS : heat: ', label, numbers
    else
       write(*,'(1x,a,a,3es20.12)') 'FAIL : heat: ', label, numbers
       nfail = nfail + 1
    end if
  end subroutine reported

  !===================================================================!
  ! Returns at the design s0 of the heat equation whose flux on x = 1
  ! is s times the exact solution's plus w: J, dJ/ds by the expansion,
  ! dJ/ds by the adjoint, the integral over time of the flux
  ! condition's multiplier and kappa_w
  !===================================================================!

  function flux_design(s0) result(rates)

    real(dp), intent(in) :: s0
    real(dp)             :: rates(5)

    type(continuous_manifold)   :: omega, initial
    type(discrete_manifold)     :: omega_h
    type(continuous_field)      :: t, x, y, s, w, u, u_exact, exact, square, flux_law, flux_exact, q(2), q_exact(2)
    type(continuous_field)      :: kappa
    type(continuous_residual)   :: r, ic, design, faces(4)
    type(continuous_lagrangian) :: Lagrangian
    type(discrete_field)        :: estimate, solution, functional, kappa_h, mu_h, measure_h
    type(discrete_lagrangian)   :: L_h
    type(chain)                 :: schemes
    real(dp)                    :: J(3)
    integer                     :: k, p

    omega   = continuous_manifold(time=interval(0.0_dp, T_final), space=region('square.geo'), &
         &                        design=[parameter('s', s0), parameter('w', 0.0_dp)])
    omega_h = omega % discretize(time=points(num_instants), space=nodes(mesh('square_q8.msh'), 2), &
         &                       design=expansion(order=1))
    t       = omega % coordinate('t')
    x       = omega % coordinate('x')
    y       = omega % coordinate('y')
    s       = omega % coordinate('s')
    w       = omega % coordinate('w')
    initial = omega % boundary(t, 0.0_dp)
    u_exact = cos(0.7_dp * x + 0.4_dp) * sin(0.9_dp * y + 0.5_dp) + sin(pi * x / 2.0_dp) * sin(pi * y) * cos(t)
    exact   = continuous_field(omega, [u_exact])
    u       = omega % unknown('u')
    q(1)       = (1.0_dp + x / 2.0_dp) * u % derivative([x])
    q(2)       = (1.0_dp + x / 2.0_dp) * u % derivative([y])
    q_exact(1) = (1.0_dp + x / 2.0_dp) * u_exact % derivative([x])
    q_exact(2) = (1.0_dp + x / 2.0_dp) * u_exact % derivative([y])
    flux_law   = q(1) % derivative([x]) + q(2) % derivative([y])
    flux_exact = q_exact(1) % derivative([x]) + q_exact(2) % derivative([y])
    r  = continuous_residual(omega, [u % derivative([t]) - flux_law - forcing(u_exact % derivative([t]) - flux_exact)])
    ic = continuous_residual(initial, [u - u_exact])
    faces(1) = continuous_residual(omega % boundary(x, 0.0_dp), [u - u_exact])
    faces(2) = continuous_residual(omega % boundary(x, 1.0_dp), [q(1) - s * forcing(q_exact(1)) - w])
    faces(3) = continuous_residual(omega % boundary(y, 0.0_dp), [u - u_exact])
    faces(4) = continuous_residual(omega % boundary(y, 1.0_dp), [u - u_exact])
    square = integral((u - u_exact)**2 / 2.0_dp, over=omega)
    design = continuous_residual(omega % design(), [s - s0, w])
    kappa  = design % multiplier('kappa')
    Lagrangian = square + r % multiplier('adjoint') * r + ic % multiplier('lambda') * ic + kappa * design
    do k = 1, 4
       Lagrangian = Lagrangian + faces(k) % multiplier('mu_' // achar(iachar('0') + k)) * faces(k)
    end do
    schemes  = chain([(dirk(4), k = 1, num_instants)], from=[(k, k = 1, num_instants)])
    estimate = exact % discretize(omega_h)
    L_h      = Lagrangian % discretize(omega_h, time=schemes, space=finite_element(degree=2))
    call L_h % minimize(estimate, solution)
    functional = square % at(solution)
    call functional % values(J)
    kappa_h   = solution % fields(['kappa'])
    ! the flux condition's multiplier, a function of time alone, the
    ! same at every point of an instant
    mu_h      = solution % fields(['mu_2'])
    measure_h = L_h % measure('mu_2')
    rates(1:3) = [J(1), J(2), -kappa_h % value(1, 1)]
    rates(4)   = 0.0_dp
    do k = 1, num_instants
       p        = omega_h % point_of(k, 1)
       rates(4) = rates(4) + measure_h % value(p, 1) * mu_h % value(p, 1)
    end do
    rates(5) = kappa_h % value(1, 2)

  end function flux_design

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
       else if (method == 'c' .or. method == 'y') then
          error(k) = solid_error(method, p, divisions(k))
       else if (method == 'd') then
          error(k) = cross_error(p, divisions(k))
       else if (method == 'v' .or. method == 'n') then
          error(k) = difference_face_error(method, p, divisions(k))
       else
          error(k) = heat_error(method, p, divisions(k))
       end if
    end do
    call reported_rate('heat', label, error, divisions, order, nfail)

  end subroutine converges

  !===================================================================!
  ! Reports the rate of the error of the elastic solid between two
  ! divisions (elastic_solid_error), the order p + 1 of its basis
  !===================================================================!

  subroutine elastic_converges(label, method, p, divisions, nfail)

    character(len=*), intent(in)    :: label, method
    integer         , intent(in)    :: p, divisions(2)
    integer         , intent(inout) :: nfail

    real(dp) :: error(2)
    integer  :: k

    do k = 1, 2
       error(k) = elastic_solid_error(method, p, divisions(k))
    end do
    call reported_rate('elastic solid', label, error, divisions, p + 1, nfail)

  end subroutine elastic_converges

  !===================================================================!
  ! Reports the rate of two errors of a law between two divisions
  ! against the order expected, a proposition true within 0.3 of it
  !===================================================================!

  subroutine reported_rate(law, label, error, divisions, order, nfail)

    character(len=*), intent(in)    :: law, label
    real(dp)        , intent(in)    :: error(2)
    integer         , intent(in)    :: divisions(2), order
    integer         , intent(inout) :: nfail

    real(dp) :: rate

    rate = log(error(1) / error(2)) / log(real(divisions(2), dp) / real(divisions(1), dp))
    if (abs(rate - real(order, dp)) < 0.3_dp) then
       write(*,'(1x,a,a,a,a,a,2es10.2,a,f5.2,a,i0)') 'PASS : ', law, ': ', label, ', errors ', error, ', rate ', &
            & rate, ', expected ', order
    else
       write(*,'(1x,a,a,a,a,a,2es10.2,a,f5.2,a,i0)') 'FAIL : ', law, ': ', label, ', errors ', error, ', rate ', &
            & rate, ', expected ', order
       nfail = nfail + 1
    end if

  end subroutine reported_rate

  !===================================================================!
  ! Returns the error in L2 over the square at T of the heat equation
  ! by the basis of the method ('q', 't' or 'm', the lattice values of
  ! degree p on the mesh of n cells a side of quadrangles, triangles or
  ! both; 's', a B-spline patch of degree p of n spans a side; 'g',
  ! four patches of degree p joined, n spans a side in all)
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
    type(spline_patch)        :: patch, patches(4)
    real(dp)                  :: J(1)
    integer                   :: k
    character(len=32)         :: file

    omega = continuous_manifold(time=interval(0.0_dp, T_final), space=region('square.geo'))
    if (method == 's') then
       patch   = moved_square(p, n)
       omega_h = omega % discretize(time=points(num_instants), space=control_points(patch))
    else if (method == 'g') then
       patches = moved_quadrants(p, n)
       omega_h = omega % discretize(time=points(num_instants), space=control_points(patches))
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
    else if (method == 'g') then
       R_h = residual % discretize(omega_h, time=schemes, space=isogeometric(patches))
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
  ! cells a side ('c'), or on the hexahedra of its half x < 1/2 and the
  ! pyramids and tetrahedra of the other ('y')
  !===================================================================!

  real(dp) function solid_error(method, p, n) result(error)

    character(len=*), intent(in) :: method
    integer         , intent(in) :: p, n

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
    write(file,'(a,i0,a)') merge('mixed_c', 'hybrid_', method == 'c'), n, '.msh'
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
  ! Returns the error in L2 over the square at T of u_t - lap u - f = 0
  ! by the finite differences of the order p at the corners of its
  ! quadrangles, n a side: the values on the faces x = 0, y = 0 and
  ! y = 1, and on x = 1 the value ('v') or the slope u_x ('n'), the
  ! second derivative along x at a point of that face fitted with the
  ! slope as a datum (datum_rows), the point keeping its law's row. The
  ! data on the faces are constant in time: the part of u varying in
  ! time is sin(pi x / 2) sin(pi y) cos(t) under the slope, zero with
  ! its slope on x = 1, and sin(pi x) sin(pi y) cos(t) under the
  ! values.
  !===================================================================!

  real(dp) function difference_face_error(method, p, n) result(error)

    character(len=*), intent(in) :: method
    integer         , intent(in) :: p, n

    type(continuous_manifold) :: omega
    type(discrete_manifold)   :: omega_h
    type(continuous_field)    :: t, x, y, u, u_exact, exact, square, law, law_exact, at_x1
    type(continuous_residual) :: residual
    type(discrete_field)      :: estimate, solution, functional
    type(discrete_residual)   :: R_h
    type(chain)               :: schemes
    real(dp)                  :: J(1)
    integer                   :: k
    character(len=32)         :: file

    omega = continuous_manifold(time=interval(0.0_dp, T_final), space=region('square.geo'))
    write(file,'(a,i0,a)') 'square_q', n, '.msh'
    omega_h = omega % discretize(time=points(num_instants), space=corners(mesh(trim(file))))
    t       = omega % coordinate('t')
    x       = omega % coordinate('x')
    y       = omega % coordinate('y')
    u_exact = cos(0.7_dp * x + 0.4_dp) * sin(0.9_dp * y + 0.5_dp) + sin(pi * x / 2.0_dp) * sin(pi * y) * cos(t)
    exact   = continuous_field(omega, [u_exact])
    ! values on every face: the part varying in time zero on each
    if (method == 'v') u_exact = cos(0.7_dp * x + 0.4_dp) * sin(0.9_dp * y + 0.5_dp) &
         &                     + sin(pi * x) * sin(pi * y) * cos(t)
    exact   = continuous_field(omega, [u_exact])
    u       = omega % unknown('u')
    law       = u % derivative([x, x]) + u % derivative([y, y])
    law_exact = u_exact % derivative([x, x]) + u_exact % derivative([y, y])
    if (method == 'n') then
       at_x1 = u % derivative([x]) - forcing(u_exact % derivative([x]))
    else
       at_x1 = u - u_exact
    end if
    residual = continuous_residual(omega, [u % derivative([t]) - law - forcing(u_exact % derivative([t]) - law_exact)]) &
         &   + continuous_residual(omega % boundary(t, 0.0_dp), [u - u_exact]) &
         &   + continuous_residual(omega % boundary(x, 0.0_dp), [u - u_exact]) &
         &   + continuous_residual(omega % boundary(x, 1.0_dp), [at_x1]) &
         &   + continuous_residual(omega % boundary(y, 0.0_dp), [u - u_exact]) &
         &   + continuous_residual(omega % boundary(y, 1.0_dp), [u - u_exact])
    square = integral((u - u_exact)**2 / 2.0_dp, over=omega % boundary(t, T_final))

    schemes  = chain([(dirk(4), k = 1, num_instants)], from=[(k, k = 1, num_instants)])
    estimate = exact % discretize(omega_h)
    R_h      = residual % discretize(omega_h, time=schemes, space=finite_difference(order=p))
    call R_h % minimize(estimate, solution)
    functional = square % at(solution)
    call functional % values(J)
    error = sqrt(2.0_dp * J(1))

  end function difference_face_error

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
  ! Returns the error in L2 of the solid of St Venant and Kirchhoff of
  ! operation_elasticity on the unit cube, E = 1, nu = 0.3, under the
  ! force of a manufactured displacement, clamped with its data on
  ! x = 0, the five other faces under its traction P n: 'e', the values
  ! of degree p on the cube's mesh of n hexahedra a side; 's', the cube
  ! as a patch of degree p, n spans a side
  !===================================================================!

  real(dp) function elastic_solid_error(method, p, n) result(error)

    character(len=*), intent(in) :: method
    integer         , intent(in) :: p, n

    real(dp), parameter :: a = 0.1_dp, modulus = 1.0_dp, poisson = 0.3_dp

    type(continuous_manifold) :: omega
    type(discrete_manifold)   :: omega_h
    type(continuous_field)    :: x, y, z, c(3), exact(3), d(3), h(3,3), hs(3,3), ps(3,3), pu(3,3), law(3)
    type(continuous_field)    :: lagrangian, rest, square
    type(continuous_residual) :: residual
    type(discrete_field)      :: estimate, solution, functional
    type(discrete_residual)   :: R_h
    type(elastic_body)        :: body
    type(spline_patch)        :: patch
    real(dp)                  :: J(1)
    integer                   :: i, b, f

    omega = continuous_manifold(time=interval(0.0_dp, 1.0_dp), space=region('cube'))
    if (method == 'e') then
       omega_h = omega % discretize(time=points(2), space=nodes(mesh([0.0_dp, 0.0_dp, 0.0_dp], &
            & [1.0_dp, 1.0_dp, 1.0_dp], [n, n, n]), p))
    else
       patch   = spline_patch([0.0_dp, 0.0_dp, 0.0_dp], [1.0_dp, 1.0_dp, 1.0_dp], p, [n, n, n])
       omega_h = omega % discretize(time=points(2), space=control_points(patch))
    end if
    x = omega % coordinate('x')
    y = omega % coordinate('y')
    z = omega % coordinate('z')
    c = [x, y, z]
    body = elastic_solid(omega, 'solid', x, y, z, 1.0_dp, modulus, poisson)
    d = [body % u, body % v, body % w]

    exact(1) = a * sin(x) * cos(y) * exp(z / 2.0_dp)
    exact(2) = a * cos(x) * sin(z) * exp(y / 2.0_dp)
    exact(3) = a * sin(y) * cos(z) * exp(x / 2.0_dp)
    do i = 1, 3
       do b = 1, 3
          hs(i, b) = exact(i) % derivative([c(b)])
          h(i, b)  = d(i) % derivative([c(b)])
       end do
    end do
    ps = first_piola(hs, modulus, poisson)
    pu = first_piola(h, modulus, poisson)
    lagrangian = 0.0_dp - body % energy
    do i = 1, 3
       law(i) = lagrangian % stationarity(d(i), c) &
            & - (ps(i,1) % derivative([x]) + ps(i,2) % derivative([y]) + ps(i,3) % derivative([z]))
    end do
    residual = continuous_residual(omega, law) &
         & + continuous_residual(omega % boundary(x, 0.0_dp), [(d(i) - exact(i), i = 1, 3)])
    do f = 1, 3
       if (f > 1) residual = residual + continuous_residual(omega % boundary(c(f), 0.0_dp), &
            & [(pu(i, f) - ps(i, f), i = 1, 3)])
       residual = residual + continuous_residual(omega % boundary(c(f), 1.0_dp), [(pu(i, f) - ps(i, f), i = 1, 3)])
    end do
    square = integral((d(1) - exact(1))**2 + (d(2) - exact(2))**2 + (d(3) - exact(3))**2, &
         & over=omega % boundary(omega % coordinate('t'), 1.0_dp))

    rest     = continuous_field(omega, [0.0_dp, 0.0_dp, 0.0_dp])
    estimate = rest % discretize(omega_h)
    if (method == 'e') then
       R_h = residual % discretize(omega_h, time=chain([dirk(2), dirk(2)], from=[1, 2]), space=finite_element(degree=p))
    else
       R_h = residual % discretize(omega_h, time=chain([dirk(2), dirk(2)], from=[1, 2]), space=isogeometric(patch))
    end if
    call R_h % minimize(estimate, solution)
    functional = square % at(solution)
    call functional % values(J)
    error = sqrt(J(1))

  end function elastic_solid_error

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

  !===================================================================!
  ! Returns the unit square as four patches of degree p, one a quadrant,
  ! n / 2 spans a side each, n a multiple of 4: each quadrant's geometry
  ! on two spans, open knots, the control points at their Greville
  ! abscissae moved by 0.03 sin(2 pi g) along each axis, zero on the
  ! quadrants' shared faces, then the knots k / n inserted; the patches
  ! share the control points of the faces between them
  !
  !      +-----+-----+
  !      |  3  |  4  |
  !      +-----+-----+
  !      |  1  |  2  |
  !      +-----+-----+
  !===================================================================!

  function moved_quadrants(p, n) result(patches)

    integer, intent(in) :: p, n
    type(spline_patch)  :: patches(4)

    type(knot_vector)     :: axis(2)
    real(dp), allocatable :: gx(:), gy(:), point(:,:), knots(:)
    real(dp)              :: low(2)
    integer               :: b, i, j, m, a

    do b = 1, 4
       low = 0.5_dp * [real(mod(b - 1, 2), dp), real((b - 1) / 2, dp)]
       do a = 1, 2
          axis(a) = knot_vector(p, [spread(low(a), 1, p + 1), [low(a) + 0.25_dp], spread(low(a) + 0.5_dp, 1, p + 1)])
       end do
       gx = axis(1) % greville()
       gy = axis(2) % greville()
       m  = size(gx)
       if (allocated(point)) deallocate(point)
       allocate(point(2, m * m))
       do i = 1, m
          do j = 1, m
             point(:, (i - 1) * m + j) = [gx(i), gy(j)] + 0.03_dp * [sin(2.0_dp * pi * gx(i)), sin(2.0_dp * pi * gy(j))]
          end do
       end do
       patches(b) = spline_patch(axis, point)
       do a = 1, 2
          knots = pack([(low(a) + real(i, dp) / n, i = 1, n / 2 - 1)], [(4 * i /= n, i = 1, n / 2 - 1)])
          patches(b) = patches(b) % refined(a, patches(b) % axis(a) % inserted(knots))
       end do
    end do

  end function moved_quadrants

end program second_order
