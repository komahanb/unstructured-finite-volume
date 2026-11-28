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
! The run takes 12 s on 2026-11-27, the reading down the tower
! included (129 s before the expression shared its vertices). With
! material_design = rate
! at f = 0.4, the sum of pi is -dJ/df = 4302.3598338702; the central differences of J
! from f -+ 1e-3 and -+ 1e-4 differ from it by 2.0e-5 and 2.0e-7 of
! it, the gap falling by 100.005, and extrapolated in the square of
! the step by 1.0e-11 of it. Where J at the uniform c = 0.4 is 582.6
! with E(0.4) = 0.065, the full region would give J near 38.
!
! THE PLACEMENT. The solid is the elastic tier of a body at rest in
! the region, x = X + (xi, eta), its measure dm = rho dA the material
! (physics/placement): the strain is the placement's, and the volume
! law bounds the mass of the material. The design found is then read
! down the tower of the placement. As a rigid body, its mass, centre
! and inertia, the moments of the mass matrix. As a beam along x, the
! moments of each section, A(x), its centroid and I(x), with the
! stiffness EI(x) = int E(rho) (y - y_c)^2 dy, and the section split at
! its middle into its two flanges, each a fiber, whose own moments and
! parallel axes recompose I. A point grown into a beam is a fiber; the
! design grows many points, and the stiff cantilever is the fibers it
! keeps. The integrals are exact, the splines integrated span by span.
! Measured at the defaults: the mass of the design found less the
! volume law's, 4.4e-16; as a rigid body its centre moves from x = 1
! to 0.965978 and its central inertia falls from 0.333333 to
! 0.315940, the material drawn toward the clamp; as a beam, I/A is
! 0.148 near the clamp against 0.0833 for the full section, the
! fibers at y = 0.128 and 0.872, and falls to 0.052 near the load,
! where the fibers meet toward the middle; the fibers recompose I to
! 3.5e-17.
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
  use operation_placement   , only : placement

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
  type(continuous_field)      :: inner, zero, one, identity(2, 2), strain(3)
  type(placement)             :: at_rest, solid_body

  ! the design read down the tower: its material manifold, the rigid
  ! tier's coordinates, and the moments of the body and of its sections
  type(continuous_manifold)   :: material
  type(continuous_field)      :: xm, ym, c1, c2, q, found_density, section_moment(3), fiber_moment(3, 2)
  type(continuous_field)      :: section_stiffness
  type(continuous_field), allocatable :: M_found(:,:), M_uniform(:,:)
  type(placement)             :: lumped, turning, uniform_body
  type(interval)              :: halves(2)
  real(dp)                    :: moments(4), uniform_moments(4), area, centroid, second, recomposed, flexural
  real(dp)                    :: fiber_area(2), fiber_centroid(2), fiber_second(2)
  integer                     :: station, half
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
  basis_x = [(material_along_x % basis_field(x / length, i - 1), i = 1, mx)]
  basis_y = [(material_along_y % basis_field(y / depth, j - 1), j = 1, my)]
  rho = 0.0_dp * x
  do i = 1, mx
     inner = 0.0_dp * y
     do j = 1, my
        inner = inner + c((i - 1) * my + j) * basis_y(j)
     end do
     rho = rho + basis_x(i) * inner
  end do

  ! the displacement, and the solid: the elastic tier of a body at rest
  ! in the region, its measure the material, deformed by (xi, eta)
  xi    = omega % unknown('xi')
  eta   = omega % unknown('eta')
  zero  = continuous_field(omega, [0.0_dp])
  one   = continuous_field(omega, [1.0_dp])
  identity(1, 1) = one
  identity(2, 1) = zero
  identity(1, 2) = zero
  identity(2, 2) = one
  at_rest    = placement(omega, [interval(0.0_dp, length), interval(0.0_dp, depth)], centre=[zero, zero], &
       &                 axes=identity, density=rho)
  solid_body = at_rest % deform(by=[xi, eta], in=[xi, eta])
  strain     = solid_body % strain()

  ! the solid's laws, the load on the band and the clamp
  E         = E_min + (1.0_dp - E_min) * rho**3
  stiffness = 1.0_dp / (1.0_dp - poisson**2)
  shear     = 1.0_dp / (2.0_dp * (1.0_dp + poisson))
  s_xx      = (stiffness * E) * (strain(1) + poisson * strain(2))
  s_yy      = (stiffness * E) * (strain(2) + poisson * strain(1))
  s_xy      = (shear * E) * strain(3)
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
  work = s_xx * strain(1) + s_yy * strain(2) + s_xy * strain(3)
  objective = integral(work, over=omega)

  ! the mass of the material, its measure integrated, and the bounds of
  ! each density coefficient
  volume = continuous_residual(omega % design(), [integral(solid_body % density - fraction, over=omega)], &
       &                       inequality=.true.)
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
     call read_down_the_tower()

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
  ! Prints the design found read down the tower of the placement: as a
  ! rigid body, the moments of its mass matrix against those of the
  ! uniform material; as a beam, the moments and the stiffness of its
  ! sections, each split into its two flanges, the fibers
  !===================================================================!

  subroutine read_down_the_tower()

    ! the material manifold of the design found, its density the
    ! splines at the coefficients found
    material = continuous_manifold(time=interval(0.0_dp, 1.0_dp), space=region('cantilever'))
    xm = material % coordinate('x')
    ym = material % coordinate('y')
    c1 = material % unknown('c1', [material % coordinate('t')])
    c2 = material % unknown('c2', [material % coordinate('t')])
    q  = material % unknown('q', [material % coordinate('t')])
    found_density = 0.0_dp * xm
    do i = 1, mx
       do j = 1, my
          found_density = found_density + found((i - 1) * my + j) * material_along_x % basis_field(xm / length, i - 1) &
               &                                                  * material_along_y % basis_field(ym / depth, j - 1)
       end do
    end do

    ! the rigid tier: m, the first moments and the polar moment about the
    ! clamped corner, from the mass matrix at q = 0
    lumped       = placement(material, [interval(0.0_dp, length), interval(0.0_dp, depth)], centre=[c1, c2], &
         &                   density=found_density)
    turning      = lumped % rotate(by=q)
    M_found      = turning % metric()
    moments      = [turning % sampled(M_found(1, 1)), turning % sampled(M_found(2, 3), fixing=[q], at=[0.0_dp]), &
         &          -turning % sampled(M_found(1, 3), fixing=[q], at=[0.0_dp]), turning % sampled(M_found(3, 3))]
    uniform_body = placement(material, [interval(0.0_dp, length), interval(0.0_dp, depth)], centre=[c1, c2], &
         &                   density=continuous_field(material, [fraction]))
    uniform_body = uniform_body % rotate(by=q)
    M_uniform    = uniform_body % metric()
    uniform_moments = [uniform_body % sampled(M_uniform(1, 1)), &
         &             uniform_body % sampled(M_uniform(2, 3), fixing=[q], at=[0.0_dp]), &
         &             -uniform_body % sampled(M_uniform(1, 3), fixing=[q], at=[0.0_dp]), &
         &             uniform_body % sampled(M_uniform(3, 3))]
    print '(a)', 'THE DESIGN AS A RIGID BODY: the moments of the mass matrix, exact over the splines'
    print '(a)', '                     mass        centre x    centre y    inertia about the centre'
    print '(a, 4f12.6)', '   uniform       ', uniform_moments(1), uniform_moments(2:3) / uniform_moments(1), &
         & uniform_moments(4) - sum(uniform_moments(2:3)**2) / uniform_moments(1)
    print '(a, 4f12.6)', '   design found  ', moments(1), moments(2:3) / moments(1), &
         & moments(4) - sum(moments(2:3)**2) / moments(1)
    print '(a, es10.2)', '   the mass less the share times the region, the volume law''s: ', moments(1) - share * length * depth

    ! the beam tier: the moments of each section and of its two flanges
    halves = [interval(0.0_dp, depth / 2.0_dp), interval(depth / 2.0_dp, depth)]
    section_moment = [material % integrate(found_density, along=ym, over=interval(0.0_dp, depth)), &
         &            material % integrate(found_density * ym, along=ym, over=interval(0.0_dp, depth)), &
         &            material % integrate(found_density * ym**2, along=ym, over=interval(0.0_dp, depth))]
    do half = 1, 2
       fiber_moment(:, half) = [material % integrate(found_density, along=ym, over=halves(half)), &
            &                   material % integrate(found_density * ym, along=ym, over=halves(half)), &
            &                   material % integrate(found_density * ym**2, along=ym, over=halves(half))]
    end do
    print '(a)', 'THE DESIGN AS A BEAM: each section''s moments, and its two flanges, the fibers'
    print '(a)', '      x       A      y_c       I     I/A    EI   |  lower fiber A, y_k  upper fiber A, y_k' // &
         &       '  | I recomposed less I'
    do station = 1, 10
       associate (at => [(0.1_dp + 0.2_dp * real(k - 1, dp), k = 1, 10)])
         area     = lumped % sampled(section_moment(1), placing=[xm], to=[at(station)])
         centroid = lumped % sampled(section_moment(2), placing=[xm], to=[at(station)]) / area
         second   = lumped % sampled(section_moment(3), placing=[xm], to=[at(station)]) - area * centroid**2
         section_stiffness = material % integrate((E_min + (1.0_dp - E_min) * found_density**3) * (ym - centroid)**2, &
              &                                   along=ym, over=interval(0.0_dp, depth))
         flexural = lumped % sampled(section_stiffness, placing=[xm], to=[at(station)])
         do half = 1, 2
            fiber_area(half)     = lumped % sampled(fiber_moment(1, half), placing=[xm], to=[at(station)])
            fiber_centroid(half) = lumped % sampled(fiber_moment(2, half), placing=[xm], to=[at(station)]) / fiber_area(half)
            fiber_second(half)   = lumped % sampled(fiber_moment(3, half), placing=[xm], to=[at(station)]) &
                 &               - fiber_area(half) * fiber_centroid(half)**2
         end do
         recomposed = sum(fiber_second + fiber_area * (fiber_centroid - centroid)**2)
         print '(f7.2, 2f8.4, 3f8.4, a, 2f8.4, 2x, 2f8.4, a, es10.2)', at(station), area, centroid, second, second / area, &
              & flexural, '   |', fiber_area(1), fiber_centroid(1), fiber_area(2), fiber_centroid(2), '  |', recomposed - second
       end associate
    end do
    print '(a, f8.4)', '   the full section: I/A = h^2/12 = ', depth**2 / 12.0_dp

  end subroutine read_down_the_tower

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
