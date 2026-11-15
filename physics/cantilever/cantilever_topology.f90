!=====================================================================!
! THE MATERIAL OF A CANTILEVER, FOUND BY THE STATIONARITY OF ONE
! LAGRANGIAN.
!
! The manifold is the region in which the body may exist, the
! rectangle [0, l] x [0, h], with three kinds of field on it: the
! geometry, the material and the physics. The geometry is given. The
! physics is the displacement (xi, eta) of an elastic solid in plane
! stress, which the laws settle. The material is the density rho,
! 0 where the region is void and 1 where it is solid. Its pin is
! released, so that the material is the design. A hole is a part of
! the region where rho = 0, and the region itself does not change.
!
! The material is a field in a basis of splines of degree 2 over the
! region, a density coefficient c_ij for each function,
!
!      rho(x, y) = sum_ij c_ij N_i(x / l) M_j(y / h),
!
! N_i and M_j the functions of the knots of m equal spans along x and
! m / 2 along y, m the entry material. The spline functions are
! not negative and sum to one, so that 0 <= c_ij <= 1 keeps rho
! between 0 and 1 everywhere. The smoothness of the material is that
! of its basis, and no filter is applied. The length of a span is the
! smallest feature the design can show.
!
! The stiffness is E(rho) = E_min + (1 - E_min) rho^3, E_min the
! stiffness of the void as a share of the solid's, and nu Poisson's
! ratio:
!
!      sigma_xx = E / (1 - nu^2) (xi_x + nu eta_y)
!      sigma_yy = E / (1 - nu^2) (eta_y + nu xi_x)
!      sigma_xy = E / (2 (1 + nu)) (xi_y + eta_x),   div sigma = 0
!
! The solid is clamped at x = 0, xi = eta = 0. On x = l it bears a
! load P downward on the band of half-width delta = h / 4 about the
! middle of the edge, the same at every size of the analysis; with
! spans a multiple of 8 the edges of the band are knots:
!
!      sigma . n - (0, -P / (2 delta)) = 0   on |y - h/2| < delta
!
! Elsewhere the faces are free. The objective J is the work of the
! load, which at the solution is the integral of sigma : epsilon over
! the region, the stiffness of the body as an inverse:
!
!      J = integral of sigma_xx xi_x + sigma_yy eta_y
!          + sigma_xy (xi_y + eta_x)
!
! The Lagrangian pairs every law with its multiplier. In the place of
! the material pin are the bounds and the volume of the material:
!
!      L = J + <lambda, r> + <lambda_l, r_l> + <lambda_0, r_0>
!            + Lambda (integral of rho - V_0)
!            + sum_ij mu_void,ij (0 - c_ij) + sum_ij mu_solid,ij (c_ij - 1)
!
! r the laws on the region, r_l the load on x = l, r_0 the clamp,
! V_0 = fraction l h the material available, Lambda >= 0 the rate at
! which J falls for each unit of material added to V_0, and mu >= 0
! the multipliers of the bounds. Its
! stationarity in the multipliers is the solid with its conditions,
! in the displacement the adjoint, and in each density coefficient
!
!      dJ/dc_ij + Lambda w_ij - mu_void,ij + mu_solid,ij = 0,
!      w_ij = integral of N_i M_j,
!
! so that where 0 < c_ij < 1 the rate at which J falls along c_ij is
! Lambda times the material it adds, -dJ/dc_ij = Lambda w_ij.
!
! The problem is static. Following the elastic section of the
! pitching airfoil, it is stated over the time [0, 1] at 2 instants,
! the laws at each. Under the projection on the spans the objective
! and the volume are integrals over the whole manifold; the solid is
! the same at both instants and rho constant along the time of
! length 1, so that each is its integral over the region.
!
! The design is found by the design iteration of minimize: at each
! iterate the solid at the design, one forward and one reverse sweep,
! the gradient of J from the reverse sweep and the hessian of the
! model by the BFGS update, each step the least of the quadratic model
! under the bounds and the volume linearized there.
!
! The setup. Each entry is declared once with its group, its default,
! its bounds and its meaning (telemetry_link). Each argument is
! name=value, or a file of such lines; with --describe the program
! writes its entries as JSON and stops.
!      spans=n           the spans of the analysis along x, n / 2 along
!                        y, n a multiple of 8 (8)
!      material=m        the spans of the material along x, m / 2
!                        along y, m even (4)
!      fraction=f        the share of the region that the material may
!                        fill (0.4)
!      hessian=h         bfgs: the hessian of the model by the BFGS
!                        update (bfgs); newton: by the expansion of
!                        order one along each density coefficient
!      material_design=d free: the density coefficients are the design (free);
!                        rate: each density coefficient pinned at f by
!                        c_ij - f = 0, paired with pi_ij, so that L
!                        gains sum_ij pi_ij (c_ij - f), the design takes
!                        no step and pi_ij = -dJ/dc_ij, the rate at
!                        which J falls where material is added
!      design_iterations=k  the most iterates of the design iteration,
!                        stated on the discrete minimizer (50); where
!                        the iteration ends there short of its
!                        tolerance, minimize prints that it did, and
!                        the program prints the last design it
!                        accepted
!
!      cantilever_topology fraction=0.3 design_iterations=60
!
! The records. The program writes cantilever_topology.jsonl, one JSON
! object a line: the setup received; response, J, the share of the
! region, Lambda and how the design iteration ended, stationary or
! most_iterates; control, each density coefficient with its weight's
! Lambda w_ij, its bounds' multipliers and, with material_design =
! rate or hessian = newton, -dJ/dc_ij; and material, rho at the
! centres of 40 by 20 cells of the region, row by row from y = 0.
!
! Measured. With every entry at its default, 24 density coefficients,
! the design iteration takes J from 582.62019972510, the uniform
! c = 0.4, to 242.60425156091 in 45 iterates, |dJ/ds + A^T mu| =
! 6.9e-8 at the last. The volume law is met with equality, the share
! 0.400000, Lambda = 773.35389. The design is symmetric about the
! middle of the depth to every digit, mu_void is above zero only
! where c = 0 and mu_solid only where c = 1. The material is two
! flanges from the clamped face, above and below, that meet toward
! the load.
! An iterate takes 1.9 s, the run 129 s. With material_design = rate
! at f = 0.4, the sum of pi is -dJ/df = 4302.3598338702; the central differences of J
! from f -+ 1e-3 and -+ 1e-4 differ from it by 2.0e-5 and 2.0e-7 of
! it, the gap falling by 100.005, and extrapolated in the square of
! the step by 1.0e-11 of it. Where J at the uniform c = 0.4 is 582.6
! with E(0.4) = 0.065, the full region would give J near 38.
!
! Limits. The design iteration ends at its most iterates, 50 unless
! design_iterations=k states another number. Where it ends there
! short of its tolerance, minimize prints that it did, and the
! program prints the last design it accepted. With
! design_iterations=5 at the defaults it ends with |dJ/ds + A^T mu| =
! 161 against the tolerance 1.1e-7, 1e-10 of the first, at J =
! 350.89564770. With fraction=0.3 the iteration takes 54 iterates, to
! J = 534.44567813 and |dJ/ds + A^T mu| = 3.0e-8, Lambda = 2525.4510,
! so that design_iterations=60 finds the design. With
! spans=16 material=6, 40 density coefficients, J falls from 583.65 to
! 220.63 at the fiftieth iterate, by 0.03 at the last, and
! |dJ/ds + A^T mu| = 4.4 there.
! The time of an iterate grows as the quadrature points times the
! density coefficients, since rho is the sum over every function at each
! point: 11.9 s at spans=16 material=6, 1.9 s at the defaults.
! With hessian = newton an iterate takes 117 s at the defaults.
!=====================================================================!

program cantilever_topology

  use util_precision        , only : dp
  use util_verbosity        , only : set_verbosity
  use operation_manifold    , only : continuous_manifold, discrete_manifold, interval, region, points, &
       &                             control_points, parameter
  use operation_expansion   , only : expansion
  use operation_field       , only : continuous_field, discrete_field, integral, heaviside, &
       &                             operator(+), operator(-), operator(*), operator(/), operator(**)
  use operation_lagrangian  , only : continuous_residual, continuous_lagrangian, discrete_lagrangian, &
       &                             operator(+), operator(*)
  use operation_family      , only : dirk, chain
  use operation_spline      , only : knot_vector, spline_patch
  use operation_isogeometric, only : isogeometric
  use operation_newton      , only : newton
  use operation_dense_direct, only : dense_direct
  use operation_minimization, only : discrete_minimizer
  use view_residual         , only : tree
  use telemetry_link        , only : command, downlink

  implicit none

  ! the region, the solid and the load
  real(dp), parameter :: length = 2.0_dp, depth = 1.0_dp
  real(dp), parameter :: E_min = 1.0e-3_dp, poisson = 0.3_dp, load = 1.0_dp
  integer , parameter :: degree = 2

  type(command)  :: setup
  type(downlink) :: link
  integer  :: spans_x, spans_y, material_x, material_y, most
  real(dp) :: fraction
  logical  :: quasi, pinned, converged

  type(knot_vector)           :: along_x, along_y, material_along_x, material_along_y
  type(spline_patch)          :: body
  type(continuous_manifold)   :: omega, clamped, tip
  type(discrete_manifold)     :: omega_h
  type(continuous_field)      :: x, y, xi, eta, rho, E, s_xx, s_yy, s_xy, work, band, rest
  type(continuous_field)      :: lambda, lambda_l, lambda_0, mu_volume, mu_void, mu_solid, pi_material, objective
  type(continuous_field)      :: inner
  type(continuous_field), allocatable :: c(:), basis_x(:), basis_y(:)
  type(continuous_residual)   :: r, r_l, r_0, volume, void, solid, pin
  type(continuous_lagrangian) :: Lagrangian
  type(discrete_lagrangian)   :: L_h
  type(discrete_minimizer)    :: M_h
  type(discrete_field)        :: estimate, solution, functional, c_h, volume_h, void_h, solid_h, pi_h
  character(len=16), allocatable :: names(:)
  real(dp), allocatable       :: g(:), point(:,:), found(:), weight(:), values(:), mu_v(:), mu_s(:), rate(:), cells(:)
  real(dp)                    :: delta, share, stiffness, shear, Lambda_found
  integer                     :: i, j, k, nx, ny, mx, my, nc

  ! the setup, each entry declared once
  call setup % declare('spans', 'discretization', 8, 'the spans of the analysis along x, half as many along y; &
       &a multiple of 8, so that the edges of the band of the load are knots', low=8, step=8)
  call setup % declare('material', 'design', 4, 'the spans of the splines of the material along x, half as many &
       &along y; even', low=2, step=2)
  call setup % declare('fraction', 'design', 0.4_dp, 'the share of the region that the material may fill', &
       &               low=0.0_dp, high=1.0_dp, open_low=.true.)
  call setup % declare('hessian', 'design', 'bfgs', [character(len=6) :: 'bfgs', 'newton'], 'bfgs: the hessian &
       &of the model by the BFGS update of the reverse sweeps'' gradients. newton: by the expansion of order one &
       &along each density coefficient, which also gives -dJ/dc')
  call setup % declare('material_design', 'design', 'free', [character(len=4) :: 'free', 'rate'], 'free: the &
       &density coefficients move within 0 and 1 under the volume. rate: each is pinned at the fraction, so that the &
       &multiplier of its pin is minus the rate of J along it')
  call setup % declare('design_iterations', 'design', 50, 'the most iterates of the design iteration. Where &
       &the iteration ends there short of its tolerance, the program prints that it did and reports the last &
       &design it accepted', low=1)
  call setup % receive('cantilever_topology')
  spans_x    = setup % whole('spans')
  material_x = setup % whole('material')
  fraction   = setup % number('fraction')
  quasi      = setup % word('hessian') == 'bfgs'
  pinned     = setup % word('material_design') == 'rate'
  most       = setup % whole('design_iterations')
  spans_y    = spans_x / 2
  material_y = material_x / 2

  if (this_image() == 1) then
     call set_verbosity(1)
     call link % open('cantilever_topology.jsonl')
     call setup % send(link)
  end if

  ! the analysis patch: the rectangle, its control points at the images
  ! of the Greville abscissae, so that the map is the identity scaled
  along_x = uniform(spans_x)
  along_y = uniform(spans_y)
  nx = along_x % num_functions()
  ny = along_y % num_functions()
  allocate(point(2, nx * ny))
  g = along_x % greville()
  do i = 1, nx
     do j = 1, ny
        point(1, (i - 1) * ny + j) = length * g(i)
     end do
  end do
  g = along_y % greville()
  do i = 1, nx
     do j = 1, ny
        point(2, (i - 1) * ny + j) = depth * g(j)
     end do
  end do
  body = spline_patch([along_x, along_y], point)

  ! the material's basis and its density coefficients, each a coordinate of
  ! the design from the share of the region the material may fill
  material_along_x = uniform(material_x)
  material_along_y = uniform(material_y)
  mx = material_along_x % num_functions()
  my = material_along_y % num_functions()
  nc = mx * my
  allocate(names(nc))
  do i = 1, mx
     do j = 1, my
        write(names((i - 1) * my + j), '(a, i0, a, i0)') 'c_', i, '_', j
     end do
  end do

  ! omega = [0, 1] x the rectangle x {c}; its faces the clamp at x = 0
  ! and the loaded edge at x = l
  omega   = continuous_manifold(time=interval(0.0_dp, 1.0_dp), space=region('cantilever'), &
       &                        design=[(parameter(trim(names(k)), fraction), k = 1, nc)])
  omega_h = omega % discretize(time=points(2), space=control_points(body), design=expansion(order=merge(0, 1, quasi)))
  x       = omega % coordinate('x')
  y       = omega % coordinate('y')
  clamped = omega % boundary(x, 0.0_dp)
  tip     = omega % boundary(x, length)

  ! the material field, rho = sum_i N_i (sum_j c_ij M_j)
  c = [(omega % coordinate(trim(names(k))), k = 1, nc)]
  basis_x = [(basis_function(x / length, material_along_x, i - 1), i = 1, mx)]
  basis_y = [(basis_function(y / depth, material_along_y, j - 1), j = 1, my)]
  rho = 0.0_dp * x
  do i = 1, mx
     inner = 0.0_dp * y
     do j = 1, my
        inner = inner + c((i - 1) * my + j) * basis_y(j)
     end do
     rho = rho + basis_x(i) * inner
  end do

  ! the solid's laws, the load on the band and the clamp
  xi        = omega % unknown('xi')
  eta       = omega % unknown('eta')
  E         = E_min + (1.0_dp - E_min) * rho**3
  stiffness = 1.0_dp / (1.0_dp - poisson**2)
  shear     = 1.0_dp / (2.0_dp * (1.0_dp + poisson))
  s_xx      = (stiffness * E) * (xi % derivative([x]) + poisson * eta % derivative([y]))
  s_yy      = (stiffness * E) * (eta % derivative([y]) + poisson * xi % derivative([x]))
  s_xy      = (shear * E) * (xi % derivative([y]) + eta % derivative([x]))
  delta     = depth / 4.0_dp
  band      = heaviside(y - (depth / 2.0_dp - delta)) - heaviside(y - (depth / 2.0_dp + delta))
  r   = continuous_residual(omega, [s_xx % derivative([x]) + s_xy % derivative([y]), &
       &                            s_xy % derivative([x]) + s_yy % derivative([y])])
  ! on x = l the outward normal is (1, 0), so that sigma . n is
  ! (sigma_xx, sigma_xy)
  r_l = continuous_residual(tip, [s_xx, s_xy + (load / (2.0_dp * delta)) * band])
  r_0 = continuous_residual(clamped, [xi, eta])

  ! the objective, the work of the load. Under the projection on the
  ! cells the objective, and an inequality on a functional, is an
  ! integral over the whole manifold. The solid is the same at both
  ! instants and rho constant along the time of length 1, so that each
  ! integral over omega is that over the region.
  work = s_xx * xi % derivative([x]) + s_yy * eta % derivative([y]) + s_xy * (xi % derivative([y]) + eta % derivative([x]))
  objective = integral(work, over=omega)

  ! the volume of the material and the bounds of each density coefficient
  volume = continuous_residual(omega % design(), [integral(rho - fraction, over=omega)], inequality=.true.)
  void   = continuous_residual(omega % design(), [(0.0_dp - c(k), k = 1, nc)], inequality=.true.)
  solid  = continuous_residual(omega % design(), [(c(k) - 1.0_dp, k = 1, nc)], inequality=.true.)

  ! the Lagrangian
  lambda   = r      % multiplier('lambda')
  lambda_l = r_l    % multiplier('lambda_l')
  lambda_0 = r_0    % multiplier('lambda_0')
  mu_volume = volume % multiplier('mu_volume')
  mu_void  = void   % multiplier('mu_void')
  mu_solid = solid  % multiplier('mu_solid')
  Lagrangian = objective + lambda*r + lambda_l*r_l + lambda_0*r_0 + mu_volume*volume + mu_void*void + mu_solid*solid
  ! with pinned, the material pin at its start, paired with pi
  if (pinned) then
     pin         = continuous_residual(omega % design(), [(c(k) - fraction, k = 1, nc)])
     pi_material = pin % multiplier('pi')
     Lagrangian  = Lagrangian + pi_material*pin
  end if

  L_h      = Lagrangian % discretize(omega_h, time=chain([dirk(2), dirk(2)], from=[1, 2]), space=isogeometric(body))
  rest     = continuous_field(omega, [0.0_dp, 0.0_dp])
  estimate = rest % discretize(omega_h)
  M_h      = discrete_minimizer(L_h, newton(dense_direct(equilibrated=.true., block_triangular=.true.)), &
       &                        design_iterations=most)
  if (this_image() == 1) print '(a)', tree(M_h)
  call L_h % minimize(estimate, solution, by=M_h, converged=converged)

  ! the design found, the multiplier of the volume and the bounds' multipliers
  c_h     = solution % fields(names)
  volume_h = solution % fields(['mu_volume'])
  void_h  = solution % fields(['mu_void'])
  solid_h = solution % fields(['mu_solid'])
  allocate(found(nc), mu_v(nc), mu_s(nc), weight(nc))
  do k = 1, nc
     found(k) = c_h % value(1, k)
     mu_v(k)  = void_h % value(1, k)
     mu_s(k)  = solid_h % value(1, k)
  end do
  Lambda_found = volume_h % value(1, 1)
  do i = 1, mx
     do j = 1, my
        weight((i - 1) * my + j) = length * integral_of(material_along_x, i - 1) * depth * integral_of(material_along_y, j - 1)
     end do
  end do
  functional = objective % at(solution)
  allocate(values(merge(1, 1 + nc, quasi)))
  call functional % values(values)
  share = dot_product(weight, found) / (length * depth)
  ! -dJ/dc, where it is measured apart from the design iteration: with
  ! pinned the pin's multiplier, with newton the expansion of order one.
  ! Under bfgs alone it is not printed, since the stationarity in c
  ! would return Lambda w - mu_void + mu_solid by construction.
  allocate(rate(nc), source=0.0_dp)
  if (pinned) then
     pi_h = solution % fields(['pi'])
     do k = 1, nc
        rate(k) = pi_h % value(1, k)
     end do
  else if (.not. quasi) then
     rate = -values(2:)
  end if

  ! the report and the records are image 1's; every image then ends the
  ! program together, since a stop on one image while another still
  ! writes ends both under the coarray runtime
  if (this_image() == 1) then
     print '(a, i0, a, i0, a, i0, a, i0, a, f6.3)', 'the cantilever: analysis ', spans_x, ' x ', spans_y, &
          & ' spans, material ', material_x, ' x ', material_y, ' spans, fraction ', fraction
     print '(a, es24.16)', 'J, the work of the load    = ', values(1)
     print '(a, es24.16)', 'the share of the region    = ', share
     print '(a, es24.16)', 'Lambda, of the volume law  = ', Lambda_found
     if (pinned) print '(a, es24.16)', 'the sum of pi = -dJ/df     = ', sum(rate)
     print '(a)', '   i   j         c_ij     -dJ/dc_ij   Lambda w_ij       mu_void      mu_solid'
     do i = 1, mx
        do j = 1, my
           k = (i - 1) * my + j
           if (pinned .or. .not. quasi) then
              print '(2i4, f13.8, 4es14.5)', i, j, found(k), rate(k), Lambda_found * weight(k), mu_v(k), mu_s(k)
           else
              print '(2i4, f13.8, 14x, 3es14.5)', i, j, found(k), Lambda_found * weight(k), mu_v(k), mu_s(k)
           end if
        end do
     end do
     call draw(found, cells)

     ! the records: J, the share, Lambda and how the iteration ended; each
     ! density coefficient; and rho at the cells of the drawing
     call link % begin('response')
     call link % put('J', values(1))
     call link % put('share', share)
     call link % put('Lambda', Lambda_found)
     if (pinned) call link % put('sum_pi', sum(rate))
     call link % put('ended', trim(merge('stationary   ', 'most_iterates', converged)))
     call link % send()
     do i = 1, mx
        do j = 1, my
           k = (i - 1) * my + j
           call link % begin('control')
           call link % put('i', i)
           call link % put('j', j)
           call link % put('c', found(k))
           call link % put('Lambda_w', Lambda_found * weight(k))
           call link % put('mu_void', mu_v(k))
           call link % put('mu_solid', mu_s(k))
           if (pinned .or. .not. quasi) call link % put('rate', rate(k))
           call link % send()
        end do
     end do
     call link % begin('material')
     call link % put('columns', 40)
     call link % put('rows', 20)
     call link % put('length', length)
     call link % put('depth', depth)
     call link % put('rho', cells)
     call link % send()
  end if

contains

  !===================================================================!
  ! Returns the open knots of degree 2 over [0, 1] in m equal spans
  !===================================================================!

  function uniform(m) result(knots)

    integer, intent(in) :: m
    type(knot_vector)   :: knots

    integer :: k

    knots = knot_vector(degree, [spread(0.0_dp, 1, degree + 1), [(real(k, dp) / m, k = 1, m - 1)], &
         &                       spread(1.0_dp, 1, degree + 1)])

  end function uniform

  !===================================================================!
  ! Returns the spline function N_i of a knot vector as a field of the
  ! coordinate z, over the spans on which it is not zero. On each span
  ! the Taylor expansion of its polynomial about the span's middle, of
  ! the degree of the knots, is exact. The first span is open below and
  ! the last above, so that the ends of the domain are covered.
  !===================================================================!

  function basis_function(z, knots, i) result(f)

    type(continuous_field), intent(in) :: z
    type(knot_vector)     , intent(in) :: knots
    integer               , intent(in) :: i
    type(continuous_field)             :: f

    type(continuous_field) :: piece, window
    real(dp), allocatable  :: jets(:,:)
    real(dp)               :: middle
    integer                :: k, s, q, m, factorial

    q = knots % degree
    f = 0.0_dp * z
    do k = 1, knots % num_spans()
       s = knots % span_knot(k)
       if (i < s - q .or. i > s) cycle
       middle = (knots % knot(s) + knots % knot(s + 1)) / 2.0_dp
       jets   = knots % basis_jets(s, middle, q)
       piece  = jets(1, i - s + q + 1) + 0.0_dp * z
       factorial = 1
       do m = 1, q
          factorial = factorial * m
          piece = piece + (jets(m + 1, i - s + q + 1) / factorial) * (z - middle)**m
       end do
       if (k == 1) then
          window = 1.0_dp - heaviside(z - knots % knot(s + 1))
       else if (k == knots % num_spans()) then
          window = heaviside(z - knots % knot(s))
       else
          window = heaviside(z - knots % knot(s)) - heaviside(z - knots % knot(s + 1))
       end if
       f = f + window * piece
    end do

  end function basis_function

  !===================================================================!
  ! Returns the integral of N_i over [0, 1], (u_(i+q+1) - u_i) / (q + 1)
  !===================================================================!

  pure real(dp) function integral_of(knots, i)
    type(knot_vector), intent(in) :: knots
    integer          , intent(in) :: i
    integral_of = (knots % knot(i + knots % degree + 1) - knots % knot(i)) / (knots % degree + 1)
  end function integral_of

  !===================================================================!
  ! Prints the material at the centres of 40 by 20 cells of the region:
  ! '#' where rho >= 3/4, '+' where rho >= 1/2, '.' where rho >= 1/4.
  ! Returns rho at each cell, row by row from y = 0
  !===================================================================!

  subroutine draw(control, cells)

    real(dp)             , intent(in)  :: control(:)
    real(dp), allocatable, intent(out) :: cells(:)

    real(dp), allocatable :: along_u(:,:), along_v(:,:)
    character(len=40)     :: line
    real(dp)              :: u, v, value
    integer               :: p, q, si, sj, ii, jj

    allocate(cells(40 * 20))
    print '(a)', 'the material at the cells of 40 by 20 (#: rho >= 3/4, +: >= 1/2, .: >= 1/4)'
    do q = 20, 1, -1
       v  = (q - 0.5_dp) / 20.0_dp
       sj = material_along_y % span_of(v)
       along_v = material_along_y % basis_jets(sj, v, 0)
       do p = 1, 40
          u  = (p - 0.5_dp) / 40.0_dp
          si = material_along_x % span_of(u)
          along_u = material_along_x % basis_jets(si, u, 0)
          value = 0.0_dp
          do ii = 0, degree
             do jj = 0, degree
                value = value + control((si - degree + ii) * my + sj - degree + jj + 1) * along_u(1, ii + 1) &
                     &                                                                   * along_v(1, jj + 1)
             end do
          end do
          cells((q - 1) * 40 + p) = value
          line(p:p) = merge('#', merge('+', merge('.', ' ', value >= 0.25_dp), value >= 0.5_dp), value >= 0.75_dp)
       end do
       print '(a, a, a)', '|', line, '|'
    end do

  end subroutine draw

end program cantilever_topology
