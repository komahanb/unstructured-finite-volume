!=====================================================================!
! THE TIERS OF A PLACEMENT, and the beams at the end of the
! prolongation. A body is a material manifold, the reference point
! X = (x, y) of every particle on it, with its mass; a tier is one
! expression for the place x of the particle at X, each the one before
! it extended by one coordinate:
!
!      I,   a point        x = c
!      II,  a rigid body   x = c + C(q) X
!      III, elastic        x = c + C(q) (X + u(X))
!
! The Lagrangian density is the kinetic energy rho |x_t|^2 / 2 less
! the strain energy E (e_xx^2 + e_yy^2) / 2 + kappa G e_xy^2 / 2 of the
! deformation, the same for every tier; the laws are its stationarity
! in each coordinate, integrated over the material coordinates the
! coordinate does not depend on. Nothing else is stated: the mass, the
! moment of inertia and the beam's moments are integrals the laws
! read.
!
! A hypothesis on the deformation of a body at rest is a tier more,
! and gives a beam (section [-h/2, h/2], A = h, I = h^3 / 12):
!
!      u = (-y w_x, w)     rho A w_tt - rho I w_xxtt + E I w_xxxx = 0,
!                          the beam of Rayleigh
!      u = (-y phi, w)     rho A w_tt - kappa G A (w_x - phi)_x = 0,
!                          rho I phi_tt - E I phi_xx
!                            - kappa G A (w_x - phi) = 0, Timoshenko's
!
! The law of physics/beam/euler_bernoulli_beam, rho A w_tt +
! (E I w_xx)_xx = 0, is checked against the first: it is structured
! save the rotary inertia, its kinetic energy that of the sections'
! centres alone.
!
! THE ROUND TRIP. A point is prolonged to a rigid body and to an
! elastic body of one shape, u = eta psi with psi = (-2 x y, x^2 -
! L^2/12), the first free bending of the rectangle, which meets the
! mean-axis conditions; then restricted back, R v = M^-1 int rho P^T v
! dm. Two scalars return. The material's round trip returns the mass,
! int rho dm, the same at every tier. The energy's returns the energy:
! T_II = T_I + J q_t^2 / 2 and T_III = T_II + m_eta (eta_t^2 + eta^2
! q_t^2) / 2, the coarser tier's energy and the energy of the
! coordinates the restriction discards. Mass and energy are one: the
! mass matrix is the second derivative of the energy in the rates.
! The body cut in two recomposes its mass, first moment and inertia by
! the parallel axes, as the flight's two tiers do. The reference shape
! is named, never read: the integrals over it are exact over the
! rectangle span x section, and nothing is discretized.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

program placement_tiers

  use util_precision    , only : dp
  use operation_manifold, only : continuous_manifold, interval, region
  use operation_field   , only : continuous_field, operator(+), operator(-), operator(*), operator(**)
  use operation_placement, only : placement
  use material_body      , only : body
  use elastic_hypotheses , only : elastic_hypothesis
  use operation_elasticity, only : elastic_body, elastic_beam, elastic_plate, elastic_solid, &
       &                           BODY_BEAM, BODY_PLATE, BODY_SOLID
  use operation_expression, only : expression, jet_form

  implicit none

  ! the mass and the stiffness per volume, the shear's factor, the depth
  real(dp), parameter :: rho = 1.0_dp, modulus = 1.0_dp, shear_modulus = 0.5_dp, kappa = 5.0_dp / 6.0_dp
  real(dp), parameter :: depth = 1.0_dp, area = depth, inertia = depth**3 / 12.0_dp, length = 2.0_dp

  type(continuous_manifold) :: material
  type(interval)            :: span, section
  type(continuous_field)    :: t, x, y, c1, c2, q, u1, u2, w, phi, eta, zero, one, e(3), psi(2)
  type(continuous_field)    :: lagrangian, by_hand, rayleigh, components(4), identity(2, 2)
  type(continuous_field)    :: energy(3), mass(3), slope, curvature, density
  type(continuous_field), allocatable :: M_point(:,:), M_rigid(:,:), M_modal(:,:), M_left(:,:), M_right(:,:)
  type(continuous_field), allocatable :: M_own(:,:), p(:), rates(:)
  type(body)                :: point, rigid, elastic, rest, euler_bernoulli, timoshenko
  type(body)                :: modal, left, right, own
  real(dp)                  :: largest, m_eta
  integer                   :: i, j

  ! the material manifold: time, and the reference shape of the body
  material = continuous_manifold(time=interval(0.0_dp, 1.0_dp), space=region('reference_shape'))
  span     = interval(-length / 2.0_dp, length / 2.0_dp)
  section  = interval(-depth / 2.0_dp, depth / 2.0_dp)
  t        = material % coordinate('t')
  x        = material % coordinate('x')
  y        = material % coordinate('y')

  ! the coordinates of the tiers
  c1 = material % unknown('c1', [t])
  c2 = material % unknown('c2', [t])
  q  = material % unknown('q', [t])
  u1 = material % unknown('u1', [t, x, y])
  u2 = material % unknown('u2', [t, x, y])
  w  = material % unknown('w', [t, x])
  phi = material % unknown('phi', [t, x])
  eta = material % unknown('eta', [t])

  ! the measure of the material, dm = rho dA
  density = continuous_field(material, [rho])

  ! the three tiers, one expression extended
  point   = body(placement=placement(material, [span, section], centre=[c1, c2], density=density))
  rigid   = body(placement=point % rotate(by=q))
  elastic = body(placement=rigid % deform(by=[u1, u2], in=[u1, u2]))

  print '(a)', 'TIER I, a point: x = c'
  print '(a)', point % describe(of=point % kinetic_energy())
  print '(a)', 'TIER II, a rigid body: x = c + C(q) X'
  print '(a)', rigid % describe(of=rigid % kinetic_energy())
  print '(a)', 'TIER III, an elastic body: x = c + C(q) (X + u(X))'
  e = elastic % strain()
  lagrangian = elastic % kinetic_energy() - (0.5_dp * modulus) * (e(1)**2 + e(2)**2) &
       &     - (0.5_dp * kappa * shear_modulus) * e(3)**2
  print '(a)', elastic % describe(of=lagrangian)

  ! a body at rest in its reference shape, and the beams, hypotheses on
  ! its deformation
  zero = continuous_field(material, [0.0_dp])
  one  = continuous_field(material, [1.0_dp])
  identity(1, 1) = one
  identity(2, 1) = zero
  identity(1, 2) = zero
  identity(2, 2) = one
  rest = body(placement=placement(material, [span, section], centre=[zero, zero], axes=identity, density=density))

  euler_bernoulli = body(placement=rest % deform(by=[-1.0_dp * y * w % derivative([x]), w], in=[w]))
  e = euler_bernoulli % strain()
  lagrangian = euler_bernoulli % kinetic_energy() - (0.5_dp * modulus) * (e(1)**2 + e(2)**2) &
       &     - (0.5_dp * kappa * shear_modulus) * e(3)**2
  print '(a)', 'THE BEAM OF THE HYPOTHESIS u = (-y w_x, w)'
  print '(a)', euler_bernoulli % describe(of=lagrangian)
  print '(a, l1)', '   the square commutes, the section integrated before or after the stationarity: ', &
       & euler_bernoulli % commutes(of=lagrangian, in=w)

  ! the law of physics/beam by hand, and Rayleigh's, against it
  components = [w % derivative([t, t]), w % derivative([x, x, x, x]), w % derivative([t, t, x, x]), &
       &        w % derivative([x, x])]
  by_hand  = (rho * area) * w % derivative([t, t]) + (modulus * inertia) * w % derivative([x, x, x, x])
  rayleigh = by_hand - (rho * inertia) * w % derivative([t, t, x, x])
  print '(a)', '   the coefficients of w_tt, w_xxxx, w_ttxx and w_xx in the law less the law by hand:'
  print '(a, 4es12.4, a, l1)', '      rho A w_tt + E I w_xxxx           ', &
       & euler_bernoulli % discrepancy(by_hand, of=lagrangian, in=w, along=components), &
       & '   admitted: ', euler_bernoulli % admits(by_hand, of=lagrangian, in=w, along=components)
  print '(a, 4es12.4, a, l1)', '      ... - rho I w_ttxx (Rayleigh)     ', &
       & euler_bernoulli % discrepancy(rayleigh, of=lagrangian, in=w, along=components), &
       & '   admitted: ', euler_bernoulli % admits(rayleigh, of=lagrangian, in=w, along=components)

  timoshenko = body(placement=rest % deform(by=[-1.0_dp * y * phi, w], in=[w, phi]))
  e = timoshenko % strain()
  lagrangian = timoshenko % kinetic_energy() - (0.5_dp * modulus) * (e(1)**2 + e(2)**2) &
       &     - (0.5_dp * kappa * shear_modulus) * e(3)**2
  print '(a)', 'THE BEAM OF THE HYPOTHESIS u = (-y phi, w)'
  print '(a)', timoshenko % describe(of=lagrangian)
  print '(a, l1, a, l1)', '   the square commutes in w: ', timoshenko % commutes(of=lagrangian, in=w), &
       & ', in phi: ', timoshenko % commutes(of=lagrangian, in=phi)

  ! THE ROUND TRIP: the elastic body of one shape, meeting the
  ! mean-axis conditions int rho psi dm = 0 and int rho X x psi dm = 0
  psi   = [-2.0_dp * x * y, x**2 - (length**2 / 12.0_dp) * one]
  modal = body(placement=rigid % deform(by=[eta * psi(1), eta * psi(2)], in=[eta]))
  print '(a)', 'THE ROUND TRIP: a point prolonged to a rigid body and to an elastic one, u = eta psi, and restricted back'
  print '(a, f4.1, a, f4.1, a)', '   the body: the span along x ', length, ', the section along y ', depth, &
       & ', rho 1; psi = (-2 x y, x^2 - L^2/12), the first free bending'
  print '(a, 3es11.2)', '   the mean-axis conditions, int psi_1, int psi_2, int X x psi:    ', &
       & rigid % sampled(rigid % integrate(psi(1))), rigid % sampled(rigid % integrate(psi(2))), &
       & rigid % sampled(rigid % integrate(x * psi(2) - y * psi(1)))

  ! up: the mass matrices, the prolongations paired over the body
  M_point = point % metric()
  M_rigid = rigid % metric()
  M_modal = modal % metric()
  m_eta   = modal % sampled(M_modal(4, 4))
  print '(a)', 'UP, the prolongation P = dx/dxi, and the mass matrix M = int rho P^T P dm'
  print '(a, 2f10.6)', '   I    x = c                      M:  ', (point % sampled(M_point(i, i)), i = 1, 2)
  print '(a, 3f10.6)', '   II   x = c + C(q) X             M:  ', (rigid % sampled(M_rigid(i, i)), i = 1, 3)
  print '(a, 4f10.6)', '   III  x = c + C(q) (X + eta psi) M:  ', (modal % sampled(M_modal(i, i), fixing=[eta], &
       &                                                           at=[0.0_dp]), i = 1, 4)
  largest = 0.0_dp
  do i = 1, 4
     do j = 1, 4
        if (i /= j) largest = max(largest, abs(modal % sampled(M_modal(i, j))))
     end do
  end do
  print '(a, es10.2, a)', '        off the diagonal, at any state: ', largest, ' (the mean axes)'

  ! down: the restriction of the elastic velocity, M (R v) = p
  print '(a)', 'DOWN, the restriction R v = M^-1 int rho P^T v dm, as M (R v) - M xi_t, for v the elastic velocity'
  rates = [(rigid % coordinates(i) % derivative([t]), i = 1, 3)]
  p     = rigid % inner_products(with=modal % derivative([t]))
  print '(a, 3es11.2, a)', '   III -> II   ', (rigid % sampled(p(i) - (M_rigid(i, 1) * rates(1) + M_rigid(i, 2) * rates(2) &
       &                   + M_rigid(i, 3) * rates(3))), i = 1, 3), '   R v = (c1_t, c2_t, q_t), eta_t discarded'
  p = point % inner_products(with=rigid % derivative([t]))
  print '(a, 2es11.2, a)', '   II  -> I    ', (point % sampled(p(i) - M_point(i, i) * rates(i)), i = 1, 2), &
       & '              R v = (c1_t, c2_t), q_t discarded'
  p = point % inner_products(with=modal % derivative([t]))
  print '(a, 2es11.2, a)', '   III -> I    ', (point % sampled(p(i) - M_point(i, i) * rates(i)), i = 1, 2), &
       & '              the two restrictions composed'

  ! the material's round trip: the mass
  print '(a)', 'THE MATERIAL: prolonged and restricted, it returns the mass'
  mass = [point % integrate(one), rigid % integrate(one), modal % integrate(one)]
  print '(a, 3f10.6)', '   int rho dm at tiers I, II, III:                     ', (point % sampled(mass(i)), i = 1, 3)
  largest = 0.0_dp
  do i = 1, 3
     do j = 1, 3
        largest = max(largest, abs(modal % sampled(M_modal(i, j) - M_rigid(i, j), fixing=[eta], at=[0.0_dp])))
     end do
  end do
  print '(a, es10.2)', '   the mass matrix restricted, III -> II at eta = 0:   ', largest
  largest = 0.0_dp
  do i = 1, 2
     do j = 1, 2
        largest = max(largest, abs(rigid % sampled(M_rigid(i, j) - M_point(i, j))))
     end do
  end do
  print '(a, es10.2)', '   the mass matrix restricted, II -> I:                ', largest
  print '(a, es10.2, a)', '   at a deformed state, J(eta) - J - m_eta eta^2:      ', &
       & modal % sampled(M_modal(3, 3) - M_rigid(3, 3) - m_eta * eta**2), '   the inertia of the deformed shape'

  ! the energy's round trip: the energy
  print '(a)', 'THE ENERGY: prolonged and restricted, it returns the energy'
  energy = [point % material % integrate(point % material % integrate(point % kinetic_energy(), along=y, over=section), &
       &                                 along=x, over=span), &
       &    rigid % material % integrate(rigid % material % integrate(rigid % kinetic_energy(), along=y, over=section), &
       &                                 along=x, over=span), &
       &    modal % material % integrate(modal % material % integrate(modal % kinetic_energy(), along=y, over=section), &
       &                                 along=x, over=span)]
  print '(a, es10.2)', '   T_I - m (c1_t^2 + c2_t^2) / 2:                      ', &
       & point % sampled(energy(1) - (0.5_dp * point % sampled(mass(1))) * (rates(1)**2 + rates(2)**2))
  print '(a, es10.2)', '   T_II - T_I - J q_t^2 / 2:                           ', &
       & rigid % sampled(energy(2) - energy(1) - (0.5_dp * rigid % sampled(M_rigid(3, 3))) * rates(3)**2)
  print '(a, es10.2)', '   T_III - T_II - m_eta (eta_t^2 + eta^2 q_t^2) / 2:   ', &
       & modal % sampled(energy(3) - energy(2) - (0.5_dp * m_eta) * (eta % derivative([t])**2 + eta**2 * rates(3)**2))
  print '(a, es10.2)', '   at the reference shape, T_III - T_II - m_eta eta_t^2 / 2: ', &
       & modal % sampled(energy(3) - energy(2) - (0.5_dp * m_eta) * eta % derivative([t])**2, fixing=[eta], at=[0.0_dp])

  ! mass and energy: the mass matrix is the energy's second derivative
  ! in the rates
  print '(a)', 'MASS AND ENERGY: M_ij = d^2 T / d xi_t_i d xi_t_j'
  rates = [rates, eta % derivative([t])]
  largest = 0.0_dp
  do i = 1, 4
     slope = energy(3) % partial(rates(i))
     do j = 1, 4
        curvature = slope % partial(rates(j))
        largest   = max(largest, abs(modal % sampled(curvature - M_modal(i, j))))
     end do
  end do
  print '(a, es10.2)', '   the largest of |d^2 T_III / d xi_t d xi_t - M_III|:  ', largest

  ! the parts, the flight's two tiers: the body cut at x = 0, each half
  ! a rigid body of its own welded to the other
  left  = body(placement=placement(material, [interval(-length / 2.0_dp, 0.0_dp), section], centre=[c1, c2], &
       &                           density=density))
  left  = body(placement=left % rotate(by=q))
  right = body(placement=placement(material, [interval(0.0_dp, length / 2.0_dp), section], centre=[c1, c2], &
       &                           density=density))
  right = body(placement=right % rotate(by=q))
  own   = body(placement=placement(material, [interval(-length / 4.0_dp, length / 4.0_dp), section], centre=[c1, c2], &
       &                           density=density))
  own   = body(placement=own % rotate(by=q))
  M_left  = left % metric()
  M_right = right % metric()
  M_own   = own % metric()
  print '(a)', 'THE PARTS: the body cut at x = 0, the flight''s airframe and its flaps'
  largest = 0.0_dp
  do i = 1, 3
     do j = 1, 3
        largest = max(largest, abs(rigid % sampled(M_left(i, j) + M_right(i, j) - M_rigid(i, j))))
     end do
  end do
  print '(a, es10.2)', '   the halves'' mass matrices less the body''s:          ', largest
  print '(a, f9.6, a, f9.6, a, es10.2)', '   each half''s central inertia ', own % sampled(M_own(3, 3)), &
       & ', parallel axes ', own % sampled(M_own(1, 1)) * (length / 4.0_dp)**2, ', recomposed less J: ', &
       & rigid % sampled(M_rigid(3, 3)) - 2.0_dp * (own % sampled(M_own(3, 3)) &
       & + own % sampled(M_own(1, 1)) * (length / 4.0_dp)**2)

  ! the elastic hypotheses of the rotor's blade against its written laws
  call hypotheses_against_written()
  call galerkin_against_tiers()

contains

  !===================================================================!
  ! THE ELASTIC HYPOTHESES against the laws written by hand
  ! (operation_elasticity), on the box of the rotor's blade: the
  ! second derivatives of the strain energy in the components of the
  ! jet at rest, the small strain's stiffness, of the beam, the plate
  ! and the solid generated (elastic_hypotheses) and written, and the
  ! mass and the moments of the section. They agree but where a
  ! hypothesis differs: the thin strip's twist c h^3 / 3 against
  ! Saint-Venant's (1 - 0.63 h / c) c h^3 / 3, and the beam's warping
  ! held, E c^3 h^3 / 144 in phi_xx, which the written beam omits.
  !===================================================================!

  subroutine hypotheses_against_written()

    real(dp), parameter :: young = 70.0e9_dp, poisson = 0.3_dp, steel = 2500.0_dp
    real(dp), parameter :: chord = 0.121_dp, thickness = 0.02_dp, blade_length = 1.56_dp
    character(len=6), parameter :: kinds(3) = ['beam  ', 'plate ', 'solid ']
    type(continuous_manifold)  :: blade
    type(continuous_field)     :: bx, by, bz, chord_field, thickness_field
    type(elastic_hypothesis)   :: generated(3)
    type(elastic_body)         :: written(3)
    type(continuous_field), allocatable :: jets_generated(:), jets_written(:), moments_generated(:)
    character(len=8)      , allocatable :: names(:)
    type(continuous_field) :: energy_generated, first_generated, first_written
    real(dp), allocatable  :: stiffness(:,:,:)
    real(dp)               :: largest, scale, gaps(3)
    integer                :: kind, i, j

    blade = continuous_manifold(time=interval(0.0_dp, 1.0_dp), space=region('blade'))
    bx    = blade % coordinate('x')
    by    = blade % coordinate('y')
    bz    = blade % coordinate('z')
    chord_field     = continuous_field(blade, [chord])
    thickness_field = continuous_field(blade, [thickness])
    generated(1) = elastic_hypothesis(blade, 'gb', BODY_BEAM, interval(0.0_dp, blade_length), chord_field, &
         &                            thickness_field, steel, young, poisson)
    written(1)   = elastic_beam(blade, 'wb', bx, steel, young, poisson, chord, thickness_field)
    generated(2) = elastic_hypothesis(blade, 'gp', BODY_PLATE, interval(0.0_dp, blade_length), chord_field, &
         &                            thickness_field, steel, young, poisson)
    written(2)   = elastic_plate(blade, 'wp', bx, by, steel, young, poisson, thickness_field)
    generated(3) = elastic_hypothesis(blade, 'gs', BODY_SOLID, interval(0.0_dp, blade_length), chord_field, &
         &                            thickness_field, steel, young, poisson)
    written(3)   = elastic_solid(blade, 'ws', bx, by, bz, steel, young, poisson)

    print '(a)', 'THE ELASTIC HYPOTHESES against the written laws: the second derivatives of the strain energy in &
         &the jet at rest'
    do kind = 1, 3
       associate (g => generated(kind), w => written(kind))
         select case (kind)
         case (BODY_BEAM)
            names = ['u_x     ', 'v_xx    ', 'w_xx    ', 'phi_x   ', 'phi_xx  ']
            jets_generated = [g % u % derivative([bx]), g % v % derivative([bx, bx]), g % w % derivative([bx, bx]), &
                 &            g % phi % derivative([bx]), g % phi % derivative([bx, bx])]
            jets_written   = [w % u % derivative([bx]), w % v % derivative([bx, bx]), w % w % derivative([bx, bx]), &
                 &            w % phi % derivative([bx]), w % phi % derivative([bx, bx])]
         case (BODY_PLATE)
            names = ['u_x     ', 'u_y     ', 'v_x     ', 'v_y     ', 'w_xx    ', 'w_yy    ', 'w_xy    ']
            jets_generated = [g % u % derivative([bx]), g % u % derivative([by]), g % v % derivative([bx]), &
                 &            g % v % derivative([by]), g % w % derivative([bx, bx]), g % w % derivative([by, by]), &
                 &            g % w % derivative([bx, by])]
            jets_written   = [w % u % derivative([bx]), w % u % derivative([by]), w % v % derivative([bx]), &
                 &            w % v % derivative([by]), w % w % derivative([bx, bx]), w % w % derivative([by, by]), &
                 &            w % w % derivative([bx, by])]
         case default
            names = ['u_x     ', 'u_y     ', 'u_z     ', 'v_x     ', 'v_y     ', 'v_z     ', 'w_x     ', &
                 &   'w_y     ', 'w_z     ']
            jets_generated = [g % u % derivative([bx]), g % u % derivative([by]), g % u % derivative([bz]), &
                 &            g % v % derivative([bx]), g % v % derivative([by]), g % v % derivative([bz]), &
                 &            g % w % derivative([bx]), g % w % derivative([by]), g % w % derivative([bz])]
            jets_written   = [w % u % derivative([bx]), w % u % derivative([by]), w % u % derivative([bz]), &
                 &            w % v % derivative([bx]), w % v % derivative([by]), w % v % derivative([bz]), &
                 &            w % w % derivative([bx]), w % w % derivative([by]), w % w % derivative([bz])]
         end select

         ! the stiffness generated against the written, entry by entry
         energy_generated = g % strain_energy()
         allocate(stiffness(size(names), size(names), 2))
         do i = 1, size(names)
            first_generated = energy_generated % partial(jets_generated(i))
            first_written   = w % energy % partial(jets_written(i))
            do j = 1, size(names)
               stiffness(i, j, 1) = at_rest(first_generated % partial(jets_generated(j)))
               stiffness(i, j, 2) = at_rest(first_written % partial(jets_written(j)))
            end do
         end do
         scale   = maxval(abs(stiffness(:, :, 2)))
         largest = maxval(abs(stiffness(:, :, 1) - stiffness(:, :, 2)))
         do i = 1, size(names)
            do j = i, size(names)
               if (abs(stiffness(i, j, 1) - stiffness(i, j, 2)) > 1.0e-12_dp * scale) then
                  print '(3a, a8, a, a8, a, es16.8, a, es16.8)', '   ', kinds(kind), ' differs in ', names(i), ' x ', &
                       & names(j), ': generated ', stiffness(i, j, 1), ', written ', stiffness(i, j, 2)
               end if
            end do
         end do
         deallocate(stiffness)
         print '(3a, es10.2, a, es10.2)', '   ', kinds(kind), ' the largest difference ', largest / scale, &
              & ' of the largest entry ', scale

         ! the mass and the moments of the section
         moments_generated = g % moments()
         gaps = 0.0_dp
         do i = 1, 3
            if (allocated(w % moments(i) % component)) gaps(i) = g % sampled(moments_generated(i) - w % moments(i))
         end do
         print '(3a, es10.2, a, 3es10.2)', '   ', kinds(kind), ' the mass less the written ', &
              & g % sampled(g % mass() - w % mass), ', the moments less the written ', gaps
       end associate
    end do

  end subroutine hypotheses_against_written

  !===================================================================!
  ! THE COARSE OPERATOR OF GALERKIN against the tier's law. The beam's
  ! displacement is the plate's restricted to w = w_b + y phi, v = v_b,
  ! u = u_b - y v_b,x, and the plate's the solid's restricted to the
  ! Kirchhoff hypothesis: the displacement of the coarser kind is the
  ! prolongation P of its unknowns into the finer's, and the finer's
  ! law on it is P^T K P, the coarse operator of a two-grid correction.
  ! It differs from the coarser kind's own law by the stress each
  ! leaves free: E against E / (1 - nu^2) against lambda + 2 G along
  ! the span, the shear alike; and the beam of the plate by its warping
  ! as well, which the plate's normal fixes to the strip's, c h^3 / 3
  ! and c^3 h^3 / 144, where the beam and the beam of the solid find
  ! Saint-Venant's (elastic_hypotheses, twist_constants). The ratios
  ! printed, entry by entry of the diagonal at rest, are those of the
  ! closed forms and of the constants found.
  !===================================================================!

  subroutine galerkin_against_tiers()

    real(dp), parameter :: young = 70.0e9_dp, poisson = 0.3_dp, steel = 2500.0_dp
    real(dp), parameter :: chord = 0.121_dp, thickness = 0.02_dp, blade_length = 1.56_dp
    type(continuous_manifold) :: blade
    type(continuous_field)    :: bx, by, chord_field, thickness_field
    type(elastic_hypothesis)  :: beam, beam_of_plate, beam_of_solid, plate, plate_of_solid
    type(continuous_field)    :: constants(2)
    real(dp)                  :: plane_stress, plane_strain, uniaxial_strain, kirchhoff_twist, kirchhoff_warping
    real(dp), allocatable     :: tier(:), galerkin(:), predicted(:)
    character(len=8)          :: beam_names(5), plate_names(7)
    integer                   :: i

    blade = continuous_manifold(time=interval(0.0_dp, 1.0_dp), space=region('blade'))
    bx    = blade % coordinate('x')
    by    = blade % coordinate('y')
    chord_field     = continuous_field(blade, [chord])
    thickness_field = continuous_field(blade, [thickness])

    beam           = elastic_hypothesis(blade, 'cb', BODY_BEAM, interval(0.0_dp, blade_length), chord_field, &
         &                              thickness_field, steel, young, poisson)
    beam_of_plate  = elastic_hypothesis(blade, 'cq', BODY_BEAM, interval(0.0_dp, blade_length), chord_field, &
         &                              thickness_field, steel, young, poisson, law=BODY_PLATE)
    beam_of_solid  = elastic_hypothesis(blade, 'cr', BODY_BEAM, interval(0.0_dp, blade_length), chord_field, &
         &                              thickness_field, steel, young, poisson, law=BODY_SOLID)
    plate          = elastic_hypothesis(blade, 'cp', BODY_PLATE, interval(0.0_dp, blade_length), chord_field, &
         &                              thickness_field, steel, young, poisson)
    plate_of_solid = elastic_hypothesis(blade, 'cs', BODY_PLATE, interval(0.0_dp, blade_length), chord_field, &
         &                              thickness_field, steel, young, poisson, law=BODY_SOLID)

    ! the stiffness along the span: of uniaxial stress, plane stress and
    ! uniaxial strain, relative to the modulus
    plane_stress    = 1.0_dp / (1.0_dp - poisson**2)
    uniaxial_strain = (1.0_dp - poisson) / ((1.0_dp + poisson) * (1.0_dp - 2.0_dp * poisson))
    plane_strain    = uniaxial_strain / plane_stress

    ! the plate's twist and warping constants, the strip's, over the
    ! beam's, those of the warping it finds
    constants         = beam % twist_constants()
    kirchhoff_twist   = (chord * thickness**3 / 3.0_dp) / beam % sampled(constants(1))
    kirchhoff_warping = (chord**3 * thickness**3 / 144.0_dp) / beam % sampled(constants(2))

    print '(a)', 'THE COARSE OPERATOR OF GALERKIN against the tier''s law: the diagonal of the stiffness at rest, &
         &the finer law on the coarser displacement over the coarser law'
    beam_names = ['u_x     ', 'v_xx    ', 'w_xx    ', 'phi_x   ', 'phi_xx  ']
    tier       = diagonal_at_rest(beam, bx, by)

    galerkin  = diagonal_at_rest(beam_of_plate, bx, by)
    predicted = [plane_stress, plane_stress, plane_stress, kirchhoff_twist, plane_stress * kirchhoff_warping]
    do i = 1, size(beam_names)
       print '(a, a8, a, es16.8, a, es16.8, a, f10.6, a, f10.6)', '   beam of the plate  ', beam_names(i), ' tier ', &
            & tier(i), ' Galerkin ', galerkin(i), ' ratio ', galerkin(i) / tier(i), ' closed form ', predicted(i)
    end do

    galerkin  = diagonal_at_rest(beam_of_solid, bx, by)
    predicted = [uniaxial_strain, uniaxial_strain, uniaxial_strain, 1.0_dp, uniaxial_strain]
    do i = 1, size(beam_names)
       print '(a, a8, a, es16.8, a, es16.8, a, f10.6, a, f10.6)', '   beam of the solid  ', beam_names(i), ' tier ', &
            & tier(i), ' Galerkin ', galerkin(i), ' ratio ', galerkin(i) / tier(i), ' closed form ', predicted(i)
    end do

    plate_names = ['u_x     ', 'u_y     ', 'v_x     ', 'v_y     ', 'w_xx    ', 'w_yy    ', 'w_xy    ']
    tier        = diagonal_at_rest(plate, bx, by)
    galerkin    = diagonal_at_rest(plate_of_solid, bx, by)
    predicted   = [plane_strain, 1.0_dp, 1.0_dp, plane_strain, plane_strain, plane_strain, 1.0_dp]
    do i = 1, size(plate_names)
       print '(a, a8, a, es16.8, a, es16.8, a, f10.6, a, f10.6)', '   plate of the solid ', plate_names(i), ' tier ', &
            & tier(i), ' Galerkin ', galerkin(i), ' ratio ', galerkin(i) / tier(i), ' closed form ', predicted(i)
    end do

  end subroutine galerkin_against_tiers

  ! the diagonal of the stiffness at rest of a beam's or a plate's
  ! strain energy, along the jets its laws read
  function diagonal_at_rest(h, bx, by) result(d)
    type(elastic_hypothesis), intent(in) :: h
    type(continuous_field)  , intent(in) :: bx, by
    real(dp), allocatable                :: d(:)
    type(continuous_field), allocatable  :: jets(:)
    type(continuous_field)               :: energy, first
    integer                              :: i

    if (h % kind == BODY_BEAM) then
       jets = [h % u % derivative([bx]), h % v % derivative([bx, bx]), h % w % derivative([bx, bx]), &
            &  h % phi % derivative([bx]), h % phi % derivative([bx, bx])]
    else
       jets = [h % u % derivative([bx]), h % u % derivative([by]), h % v % derivative([bx]), &
            &  h % v % derivative([by]), h % w % derivative([bx, bx]), h % w % derivative([by, by]), &
            &  h % w % derivative([bx, by])]
    end if

    energy = h % strain_energy()
    allocate(d(size(jets)))
    do i = 1, size(jets)
       first = energy % partial(jets(i))
       d(i)  = at_rest(first % partial(jets(i)))
    end do
  end function diagonal_at_rest

  ! the value of a scalar field at rest, every component of the jet zero
  real(dp) function at_rest(f)
    type(continuous_field), intent(in) :: f
    type(expression)      :: g
    real(dp), allocatable :: q(:), gradient(:), position(:)
    integer               :: k
    g = jet_form(f % component(1))
    allocate(q(g % num_components()), source=0.0_dp)
    allocate(gradient(0:size(q) - 1))
    position = [(0.3_dp + 0.1_dp * real(k, dp), k = 1, max(3, g % num_position_coordinates()))]
    call g % gradient_at(q, [0.0_dp], at_rest, gradient, position)
  end function at_rest

end program placement_tiers
