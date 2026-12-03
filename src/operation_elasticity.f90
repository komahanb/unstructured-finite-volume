!=====================================================================!
! ELASTIC BODIES: the strain energy of a body that deforms, stated on
! the space of its manifold as a density of its displacement and of
! the derivatives of the displacement along that space. A body is
! written once, and every method of discretization reads the same
! statement. The kind of a body is the dimension of its space:
!
!      beam    a line: x along the span, a section of chord c and
!              thickness h at each point
!      plate   a surface: x along the span and y along the chord, a
!              thickness h at each point
!      solid   a volume: x, y and z
!
! The displacement d = (u, v, w) is along the body's three axes, the
! span, the chord and the thickness, at the reference point X =
! (x, 0, 0), (x, y, 0) or (x, y, z); a beam has also its twist phi
! about the span. Each kind states
!
!      energy     the strain energy per unit of its measure: of
!                 length, of area or of volume
!      mass       the mass per unit of that measure
!      moments    the moments of inertia per unit of that measure
!                 about the three axes, of the extent its space does
!                 not resolve: the section of a beam, the thickness of
!                 a plate; a solid resolves its whole extent
!      rotation   the rotation of its own about an axis that turns
!                 those moments: the twist of a beam, the slope w_y of
!                 a plate across the span
!      clamp      the fields zero where it is fixed: the displacement,
!                 and across the fixed edge the slopes of a beam and
!                 of a plate and the rate of a beam's twist, whose
!                 warping the fixed section restrains
!      stress     the von Mises function over the square of the yield
!                 stress, at the places of the greatest stress across
!                 its section
!
!      kind    space      unknowns        energy reads    basis
!      beam    x          u v w phi       d_xx            C1: Hermite, splines
!      plate   x y        u v w           d_ab            C1: Bogner-Fox-Schmit,
!                                                         Bell, splines
!      solid   x y z      u v w           d_a             C0: any
!
! Whatever states the motion forms the kinetic energy, the weight and
! the frame from the mass, the moments and the rotation: a mechanism
! that moves the body with the body it is fixed to, or a program
! alone. The law of each field is the stationarity of the kinetic
! energy less the strain energy along the body's space, in which the
! method of discretization reads the outer derivatives as fluxes.
!
! THE STRAIN. A beam's strain is that of its axis with the moderate
! rotations of its bending and its twist: its curvatures v_xx and
! w_xx, about the section's axes, which the twist turns as it turns
! the moments, so that the bending's energy twists the section by its
! partial in phi, (EI_l - EI_f) k_f k_l (Hodges and Dowell 1974); its
! rate of twist phi_x, whose helices stretch the fibres off
! the axis by (y^2 + z^2) phi_x^2 / 2, so that the axial force stiffens
! the twist (the trapeze effect); and the curvature of its twist
! phi_xx, which bends the warping that the clamp restrains. The
! section is the thin rectangle, with G = E / (2 (1 + nu)) and the
! first terms of Saint-Venant's series for its torsion and warping
! constants, within 2e-4 of the series for c / h of 3 and more,
!
!      eps = u_x + (v_x^2 + w_x^2) / 2
!      W   = E (c h eps^2 + I_p eps phi_x^2 + I_4 phi_x^4 / 4) / 2
!            + E c h^3 k_f^2 / 24 + E h c^3 k_l^2 / 24
!            + G (1 - 0.63 h / c) c h^3 phi_x^2 / 6
!            + E (1 - 4.8 (h / c)^2 + 4.579 (h / c)^3) c^3 h^3 phi_xx^2 / 288,
!      k_f = w_xx cos(phi) - v_xx sin(phi),   k_l = v_xx cos(phi) + w_xx sin(phi),
!      I_p = c h (c^2 + h^2) / 12,   I_4 = c h (c^4 + h^4) / 80 + c^3 h^3 / 72.
!
! A beam may instead read its section from tables along the span
! (beam_section), the constants of a built section that a rectangle
! of one material cannot give: its axial stiffness EA; its bending
! stiffnesses EI_f about the chord and EI_l about the thickness; its
! torsional stiffness GJ; its trapeze constant EA k_A^2, the integral
! of E (y^2 + z^2) over the section, which is EI_f + EI_l about the
! tension centre; its mass per unit length m and its moments about
! the elastic axis, polar, flapwise and edgewise; the offset e of its
! centre of mass toward the leading edge; the angle theta of its
! principal axes; and its pretwist p, the part of theta built into
! the fibres, whose helices the axis's strain stretches together with
! the twist's, so that the tension untwists a pretwisted blade. Its
! bending axes turn by theta + phi, as its point and its moments do,
! so that the partial of the bending's energy in the twist,
! (EI_l - EI_f) k_f k_l, twists the section (Hodges and Dowell 1974),
! and its warping and fourth-order constants are zero,
!
!      W = (EA eps^2 + EA k_A^2 eps (phi_x^2 + 2 p_x phi_x) + EI_f k_f^2 + EI_l k_l^2 + GJ phi_x^2) / 2,
!      k_f = w_xx cos(theta + phi) - v_xx sin(theta + phi),   k_l = v_xx cos(theta + phi) + w_xx sin(theta + phi),
!
! so that its torsion is of the second order and the rate of its
! twist is free at the clamp. Its point is its centre of mass, at e
! along the chord turned by theta + phi and tilted by the slopes, and
! its moments are about that centre: polar - m e^2, flapwise and
! edgewise - m e^2.
!
! A plate's and a solid's is Green's, E = (F^T F - I) / 2 with F =
! I + grad d, over the coordinates of the space: of a plate the strain
! of its middle surface, a and b over x and y and i over u, v and w,
!
!      E_ab = (d_a,b + d_b,a + d_i,a d_i,b) / 2,
!
! with the curvatures w_xx, w_yy and w_xy of Kirchhoff,
!
!      W = E h / (2 (1 - nu^2)) (E_xx^2 + E_yy^2 + 2 nu E_xx E_yy + 2 (1 - nu) E_xy^2)
!        + D / 2 (w_xx^2 + w_yy^2 + 2 nu w_xx w_yy + 2 (1 - nu) w_xy^2),
!
! D = E h^3 / (12 (1 - nu^2)), and of a solid the material of St
! Venant and Kirchhoff, with the constants of Lame lambda =
! E nu / ((1 + nu) (1 - 2 nu)) and mu = E / (2 (1 + nu)),
!
!      W = lambda (tr E)^2 / 2 + mu E : E,   S = lambda tr E I + 2 mu E,
!
! S the second stress of Piola and Kirchhoff and P = F S the first, the
! rate of W along grad d. A narrow plate is a beam: its free edges
! along the span relieve the strain across the chord, and its energy
! integrated over the chord is the beam's as h / c and the strain
! vanish.
!
! THE STRESS. A beam's normal stress E (eps - y v_xx - z w_xx) at the
! corners of its section and at the middles of its long sides, with
! the shear G h phi_x of the twist at the middles; a plate's in plane
! stress at its two faces z = -h/2 and h/2, the strain there E_ab -
! z w_ab; a solid's from S.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module operation_elasticity

  use util_precision    , only : dp
  use operation_manifold, only : continuous_manifold
  use operation_field   , only : continuous_field, operator(+), operator(-), operator(*), operator(/), operator(**), &
       & sin, cos

  implicit none

  private
  public :: elastic_body, elastic_beam, elastic_plate, elastic_solid
  public :: beam_section
  public :: green_strain, first_piola
  public :: BODY_BEAM, BODY_PLATE, BODY_SOLID

  ! the kinds of a body, the dimension of its space
  integer, parameter :: BODY_BEAM = 1, BODY_PLATE = 2, BODY_SOLID = 3

  !-------------------------------------------------------------------!
  ! Type that models a beam's section by its constants along the span,
  ! each a field of the span: the axial stiffness EA; the bending
  ! stiffnesses about the chord (flap) and about the thickness (lag);
  ! the torsional stiffness GJ; the trapeze constant EA k_A^2; the mass
  ! per unit length and its moments about the elastic axis, about the
  ! span (polar), the chord (flapwise) and the thickness (edgewise);
  ! the offset of the centre of mass from the elastic axis along the
  ! chord, toward the leading edge; the angle of the principal axes
  ! from the beam's axes, in radians, positive nose up; and the
  ! pretwist, the part of that angle built into the fibres, in radians,
  ! whose helices the axis's strain stretches together with the twist's
  !-------------------------------------------------------------------!

  type :: beam_section
     type(continuous_field) :: axial, flap, lag, torsion, trapeze
     type(continuous_field) :: mass, polar, flapwise, edgewise, offset, angle, pretwist
  end type beam_section

  ! a beam of the solid rectangle of one material, or of a section
  ! stated by its constants
  interface elastic_beam
     module procedure rectangular_beam
     module procedure sectioned_beam
  end interface elastic_beam

  !-------------------------------------------------------------------!
  ! Type that models an elastic body: its kind, its material, the
  ! coordinates of its space, its fields, and the densities and
  ! conditions of its kind
  !-------------------------------------------------------------------!

  type :: elastic_body
     ! its name, which its unknowns begin with, and its kind
     character(len=:), allocatable :: name
     integer  :: kind = 0
     real(dp) :: density = 0.0_dp, modulus = 0.0_dp, poisson = 0.0_dp, chord = 0.0_dp
     ! the coordinates of its space, x, y and z of a solid
     type(continuous_field), allocatable :: coordinate(:)
     ! the displacement along its axes, the twist of a beam, and the
     ! thickness of a beam's section or of a plate
     type(continuous_field) :: u, v, w, phi, thickness
     type(continuous_field), allocatable :: unknowns(:)
     ! the strain energy and the mass per unit of its measure, the
     ! moments of inertia about its axes and its rotation about them,
     ! each stated where rotary and turning are
     type(continuous_field) :: energy, mass
     type(continuous_field) :: moments(3), rotation(3)
     logical :: rotary(3) = .false., turning(3) = .false.
     ! the fields zero where it is fixed
     type(continuous_field), allocatable :: clamp(:)
     ! the section of a beam stated by its constants, absent for the
     ! rectangle
     type(beam_section), allocatable :: section
   contains
     procedure :: position
     procedure :: gradient
     procedure :: stress
  end type elastic_body

contains

  !===================================================================!
  ! A BEAM along the span x, of the section of chord c and the
  ! thickness h, a field of the span and of the design; its unknowns
  ! name_u, name_v, name_w and name_phi of the manifold omega
  !===================================================================!

  function rectangular_beam(omega, name, x, density, modulus, poisson, chord, thickness) result(body)

    class(continuous_manifold), intent(inout) :: omega
    character(len=*)          , intent(in)    :: name
    type(continuous_field)    , intent(in)    :: x, thickness
    real(dp)                  , intent(in)    :: density, modulus, poisson, chord
    type(elastic_body) :: body

    type(continuous_field) :: slope_v, slope_w, twist_rate, strain, area, polar, quartic, aspect, warping
    type(continuous_field) :: cosine, sine, flap, lag
    real(dp) :: shear

    call declared(body, omega, name, BODY_BEAM, [x], density, modulus, poisson)
    body % phi       = omega % unknown(name // '_phi')
    body % unknowns  = [body % u, body % v, body % w, body % phi]
    body % chord     = chord
    body % thickness = thickness

    ! the section's constants: the area, the polar moments of the
    ! second and the fourth order, and the warping constant
    shear   = modulus / (2.0_dp * (1.0_dp + poisson))
    area    = chord * thickness
    polar   = chord * thickness * (chord**2 + thickness**2) / 12.0_dp
    quartic = chord * thickness * (chord**4 + thickness**4) / 80.0_dp + chord**3 * thickness**3 / 72.0_dp
    aspect  = thickness / chord
    warping = (1.0_dp - 4.8_dp * aspect**2 + 4.579_dp * aspect**3) * chord**3 * thickness**3 / 144.0_dp

    ! the strain of the axis, and the stretch of the fibres off it that
    ! the twist's helices add, integrated over the section; the
    ! curvatures about the section's axes, turned by the twist as the
    ! moments are
    slope_v    = body % v % derivative([x])
    slope_w    = body % w % derivative([x])
    twist_rate = body % phi % derivative([x])
    strain     = body % u % derivative([x]) + (slope_v * slope_v + slope_w * slope_w) / 2.0_dp
    cosine     = cos(body % phi)
    sine       = sin(body % phi)
    flap       = body % w % derivative([x, x]) * cosine - body % v % derivative([x, x]) * sine
    lag        = body % v % derivative([x, x]) * cosine + body % w % derivative([x, x]) * sine
    body % energy = (modulus / 2.0_dp) * (area * strain * strain + polar * strain * twist_rate**2 &
         &                                + (quartic / 4.0_dp) * twist_rate**4) &
         & + (modulus * chord * thickness**3 / 24.0_dp) * flap**2 &
         & + (modulus * thickness * chord**3 / 24.0_dp) * lag**2 &
         & + (shear * (1.0_dp - 0.63_dp * thickness / chord) * chord * thickness**3 / 6.0_dp) * twist_rate**2 &
         & + (modulus / 2.0_dp) * warping * body % phi % derivative([x, x])**2
    body % mass = density * area

    ! the section's moments about the span, the chord and the
    ! thickness, the first turned by the twist
    body % moments(1) = density * ((chord * thickness**3 + thickness * chord**3) / 12.0_dp)
    body % moments(2) = density * (chord * thickness**3 / 12.0_dp)
    body % moments(3) = density * (thickness * chord**3 / 12.0_dp)
    body % rotary      = .true.
    body % rotation(1) = body % phi
    body % turning(1)  = .true.

    body % clamp = [body % u, body % v, body % w, body % phi, slope_v, slope_w, twist_rate]

  end function rectangular_beam

  !===================================================================!
  ! A BEAM along the span x of a section stated by its constants; its
  ! unknowns name_u, name_v, name_w and name_phi of the manifold omega
  !===================================================================!

  function sectioned_beam(omega, name, x, section) result(body)

    class(continuous_manifold), intent(inout) :: omega
    character(len=*)          , intent(in)    :: name
    type(continuous_field)    , intent(in)    :: x
    type(beam_section)        , intent(in)    :: section
    type(elastic_body) :: body

    type(continuous_field) :: slope_v, slope_w, twist_rate, pretwist_rate, strain, cosine, sine, flap, lag
    type(continuous_field) :: offset_square

    call declared(body, omega, name, BODY_BEAM, [x], 0.0_dp, 0.0_dp, 0.0_dp)
    body % phi      = omega % unknown(name // '_phi')
    body % unknowns = [body % u, body % v, body % w, body % phi]
    body % section  = section

    ! the strain of the axis and the stretch of the fibres off it that
    ! the twist's helices add to the pretwist's, (y^2 + z^2) (p' phi' +
    ! phi'^2 / 2) at a fibre a distance (y, z) from the axis, p the
    ! pretwist, whose integral over the section with the modulus the
    ! trapeze constant states: the tension's moment that untwists a
    ! pretwisted blade; the curvatures about the principal axes, turned
    ! by the section's angle and the beam's twist, as the section's
    ! point and moments are
    slope_v       = body % v % derivative([x])
    slope_w       = body % w % derivative([x])
    twist_rate    = body % phi % derivative([x])
    pretwist_rate = section % pretwist % derivative([x])
    strain        = body % u % derivative([x]) + (slope_v * slope_v + slope_w * slope_w) / 2.0_dp
    cosine        = cos(section % angle + body % phi)
    sine          = sin(section % angle + body % phi)
    flap          = body % w % derivative([x, x]) * cosine - body % v % derivative([x, x]) * sine
    lag           = body % v % derivative([x, x]) * cosine + body % w % derivative([x, x]) * sine
    body % energy = (section % axial * strain * strain &
         &           + section % trapeze * strain * (twist_rate**2 + 2.0_dp * pretwist_rate * twist_rate) &
         &           + section % flap * flap * flap + section % lag * lag * lag &
         &           + section % torsion * twist_rate**2) / 2.0_dp
    body % mass = section % mass

    ! the moments about the centre of mass, about the span, the chord
    ! and the thickness, turned by the angle and the twist
    offset_square     = section % offset * section % offset
    body % moments(1) = section % polar - section % mass * offset_square
    body % moments(2) = section % flapwise
    body % moments(3) = section % edgewise - section % mass * offset_square
    body % rotary      = .true.
    body % rotation(1) = section % angle + body % phi
    body % turning(1)  = .true.

    body % clamp = [body % u, body % v, body % w, body % phi, slope_v, slope_w]

  end function sectioned_beam

  !===================================================================!
  ! A PLATE over the span x and the chord y, of the thickness h, a
  ! field of its surface and of the design; its unknowns name_u,
  ! name_v and name_w of the manifold omega
  !===================================================================!

  function elastic_plate(omega, name, x, y, density, modulus, poisson, thickness) result(body)

    class(continuous_manifold), intent(inout) :: omega
    character(len=*)          , intent(in)    :: name
    type(continuous_field)    , intent(in)    :: x, y, thickness
    real(dp)                  , intent(in)    :: density, modulus, poisson
    type(elastic_body) :: body

    type(continuous_field) :: strain(2,2), w_xx, w_yy, w_xy, membrane, bending

    call declared(body, omega, name, BODY_PLATE, [x, y], density, modulus, poisson)
    body % unknowns  = [body % u, body % v, body % w]
    body % thickness = thickness

    strain = green_strain(body % gradient())
    w_xx = body % w % derivative([x, x])
    w_yy = body % w % derivative([y, y])
    w_xy = body % w % derivative([x, y])
    membrane = strain(1,1)**2 + strain(2,2)**2 + (2.0_dp * poisson) * strain(1,1) * strain(2,2) &
         & + (2.0_dp * (1.0_dp - poisson)) * strain(1,2)**2
    bending  = w_xx**2 + w_yy**2 + (2.0_dp * poisson) * w_xx * w_yy + (2.0_dp * (1.0_dp - poisson)) * w_xy**2
    body % energy = (modulus / (2.0_dp * (1.0_dp - poisson**2))) * thickness * membrane &
         & + (modulus / (24.0_dp * (1.0_dp - poisson**2))) * thickness**3 * bending
    body % mass = density * thickness

    ! the moments of the thickness about the span and the chord, the
    ! first turned by the slope across the span
    body % moments(1)  = density * (thickness**3 / 12.0_dp)
    body % moments(2)  = body % moments(1)
    body % rotary(1:2) = .true.
    body % rotation(1) = body % w % derivative([y])
    body % turning(1)  = .true.

    body % clamp = [body % u, body % v, body % w, body % w % derivative([x])]

  end function elastic_plate

  !===================================================================!
  ! A SOLID over x, y and z; its unknowns name_u, name_v and name_w of
  ! the manifold omega
  !===================================================================!

  function elastic_solid(omega, name, x, y, z, density, modulus, poisson) result(body)

    class(continuous_manifold), intent(inout) :: omega
    character(len=*)          , intent(in)    :: name
    type(continuous_field)    , intent(in)    :: x, y, z
    real(dp)                  , intent(in)    :: density, modulus, poisson
    type(elastic_body) :: body

    type(continuous_field) :: strain(3,3), trace, square
    real(dp) :: lambda, mu
    integer  :: a, b

    call declared(body, omega, name, BODY_SOLID, [x, y, z], density, modulus, poisson)
    body % unknowns = [body % u, body % v, body % w]

    call lame(modulus, poisson, lambda, mu)
    strain = green_strain(body % gradient())
    trace  = strain(1,1) + strain(2,2) + strain(3,3)
    square = strain(1,1)**2
    do a = 1, 3
       do b = 1, 3
          if (a == 1 .and. b == 1) cycle
          square = square + strain(a,b)**2
       end do
    end do
    body % energy = (lambda / 2.0_dp) * trace**2 + mu * square
    body % mass   = continuous_field(omega, [density])
    body % clamp  = [body % u, body % v, body % w]

  end function elastic_solid

  ! states what every kind shares: the kind, the material, the
  ! coordinates and the displacement
  subroutine declared(body, omega, name, kind, coordinate, density, modulus, poisson)
    type(elastic_body)        , intent(inout) :: body
    class(continuous_manifold), intent(inout) :: omega
    character(len=*)          , intent(in)    :: name
    integer                   , intent(in)    :: kind
    type(continuous_field)    , intent(in)    :: coordinate(:)
    real(dp)                  , intent(in)    :: density, modulus, poisson
    body % name       = name
    body % kind       = kind
    body % density    = density
    body % modulus    = modulus
    body % poisson    = poisson
    body % coordinate = coordinate
    body % u = omega % unknown(name // '_u')
    body % v = omega % unknown(name // '_v')
    body % w = omega % unknown(name // '_w')
  end subroutine declared

  ! the constants of Lame of the modulus and Poisson's ratio
  pure subroutine lame(modulus, poisson, lambda, mu)
    real(dp), intent(in)  :: modulus, poisson
    real(dp), intent(out) :: lambda, mu
    lambda = modulus * poisson / ((1.0_dp + poisson) * (1.0_dp - 2.0_dp * poisson))
    mu     = modulus / (2.0_dp * (1.0_dp + poisson))
  end subroutine lame

  !===================================================================!
  ! THE POSITION of the body's point in its axes, X + d: (x + u, v, w)
  ! of a beam, (x + u, y + v, w) of a plate, (x + u, y + v, z + w) of a
  ! solid; of a beam of a stated section its centre of mass, at the
  ! offset e along the chord turned by the angle and the twist, theta +
  ! phi, and tilted by the slopes,
  !
  !      (x + u - e (v_x c + w_x s), v + e c, w + e s),
  !
  ! c and s the cosine and sine of theta + phi
  !===================================================================!

  function position(body) result(p)
    class(elastic_body), intent(in) :: body
    type(continuous_field) :: p(3)
    type(continuous_field) :: cosine, sine
    p = [body % coordinate(1) + body % u, body % v, body % w]
    if (body % kind >= BODY_PLATE) p(2) = body % coordinate(2) + body % v
    if (body % kind == BODY_SOLID) p(3) = body % coordinate(3) + body % w
    if (body % kind == BODY_BEAM .and. allocated(body % section)) then
       cosine = cos(body % rotation(1))
       sine   = sin(body % rotation(1))
       p(1) = p(1) - body % section % offset * (body % v % derivative([body % coordinate(1)]) * cosine &
            &                                 + body % w % derivative([body % coordinate(1)]) * sine)
       p(2) = p(2) + body % section % offset * cosine
       p(3) = p(3) + body % section % offset * sine
    end if
  end function position

  !===================================================================!
  ! THE GRADIENT of the displacement along the body's space, H(i, a) =
  ! d_i,a, i over u, v and w and a over its coordinates
  !===================================================================!

  function gradient(body) result(h)
    class(elastic_body), intent(in) :: body
    type(continuous_field) :: h(3, size(body % coordinate))
    integer :: a
    do a = 1, size(body % coordinate)
       h(1, a) = body % u % derivative([body % coordinate(a)])
       h(2, a) = body % v % derivative([body % coordinate(a)])
       h(3, a) = body % w % derivative([body % coordinate(a)])
    end do
  end function gradient

  !===================================================================!
  ! GREEN'S STRAIN of the gradient h of a displacement, E_ab = (h_ab +
  ! h_ba + h_ia h_ib) / 2, a and b over the coordinates of the space,
  ! the columns of h, and i over the components, its rows
  !===================================================================!

  function green_strain(h) result(e)
    type(continuous_field), intent(in) :: h(:,:)
    type(continuous_field) :: e(size(h, 2), size(h, 2))
    type(continuous_field) :: quadratic
    integer :: a, b, i
    do a = 1, size(h, 2)
       do b = a, size(h, 2)
          quadratic = h(1, a) * h(1, b)
          do i = 2, size(h, 1)
             quadratic = quadratic + h(i, a) * h(i, b)
          end do
          e(a, b) = (h(a, b) + h(b, a) + quadratic) / 2.0_dp
          e(b, a) = e(a, b)
       end do
    end do
  end function green_strain

  !===================================================================!
  ! THE FIRST STRESS OF PIOLA AND KIRCHHOFF of St Venant and Kirchhoff's
  ! material at the gradient h of a displacement in three dimensions,
  ! P = (I + h) S, S = lambda tr E I + 2 mu E, the rate of the energy W
  ! along h: the divergence of its rows is the force per volume of the
  ! strain
  !===================================================================!

  function first_piola(h, modulus, poisson) result(p)
    type(continuous_field), intent(in) :: h(3,3)
    real(dp)              , intent(in) :: modulus, poisson
    type(continuous_field) :: p(3,3)
    type(continuous_field) :: e(3,3), s(3,3), trace
    real(dp) :: lambda, mu
    integer  :: i, a, b
    call lame(modulus, poisson, lambda, mu)
    e     = green_strain(h)
    trace = e(1,1) + e(2,2) + e(3,3)
    do a = 1, 3
       do b = 1, 3
          s(a, b) = (2.0_dp * mu) * e(a, b)
          if (a == b) s(a, b) = s(a, b) + lambda * trace
       end do
    end do
    do i = 1, 3
       do b = 1, 3
          p(i, b) = s(i, b)
          do a = 1, 3
             p(i, b) = p(i, b) + h(i, a) * s(a, b)
          end do
       end do
    end do
  end function first_piola

  !===================================================================!
  ! THE STRESS of the body, the von Mises function over yield^2: of a
  ! beam at the four corners of its section and at the middles of its
  ! long sides, six fields; of a plate at its faces z = -h/2 and h/2,
  ! two; of a solid, one. A section stated by its constants does not
  ! state its fibres or their material, so its stress is not stated.
  !===================================================================!

  function stress(body, yield) result(f)

    class(elastic_body), intent(in) :: body
    real(dp)           , intent(in) :: yield
    type(continuous_field), allocatable :: f(:)

    type(continuous_field) :: x, slope_v, slope_w, strain, lag, flap, twist
    type(continuous_field) :: e(3,3), s(3,3), curvature(2,2), z, trace, normal(2,2)
    real(dp) :: shear, stiffness, lambda, mu
    integer  :: k, a, b

    if (allocated(body % section)) error stop 'operation_elasticity: the stress of a beam of a section stated by &
         &its constants is not stated, since the section does not state its fibres'
    shear = body % modulus / (2.0_dp * (1.0_dp + body % poisson))
    select case (body % kind)
    case (BODY_BEAM)
       x       = body % coordinate(1)
       slope_v = body % v % derivative([x])
       slope_w = body % w % derivative([x])
       strain  = body % u % derivative([x]) + (slope_v * slope_v + slope_w * slope_w) / 2.0_dp
       lag     = (body % chord / 2.0_dp) * body % v % derivative([x, x])
       flap    = (body % thickness / 2.0_dp) * body % w % derivative([x, x])
       twist   = shear * body % thickness * body % phi % derivative([x])
       allocate(f(6))
       f(1) = (body % modulus * (strain - lag - flap))**2 / yield**2
       f(2) = (body % modulus * (strain + lag - flap))**2 / yield**2
       f(3) = (body % modulus * (strain - lag + flap))**2 / yield**2
       f(4) = (body % modulus * (strain + lag + flap))**2 / yield**2
       f(5) = ((body % modulus * (strain - flap))**2 + 3.0_dp * twist**2) / yield**2
       f(6) = ((body % modulus * (strain + flap))**2 + 3.0_dp * twist**2) / yield**2
    case (BODY_PLATE)
       e(1:2, 1:2) = green_strain(body % gradient())
       do a = 1, 2
          do b = 1, 2
             curvature(a, b) = body % w % derivative([body % coordinate(a), body % coordinate(b)])
          end do
       end do
       stiffness = body % modulus / (1.0_dp - body % poisson**2)
       allocate(f(2))
       do k = 1, 2
          z = (real(2 * k - 3, dp) / 2.0_dp) * body % thickness
          do a = 1, 2
             do b = 1, 2
                normal(a, b) = e(a, b) - z * curvature(a, b)
             end do
          end do
          s(1,1) = stiffness * (normal(1,1) + body % poisson * normal(2,2))
          s(2,2) = stiffness * (normal(2,2) + body % poisson * normal(1,1))
          s(1,2) = (2.0_dp * shear) * normal(1,2)
          f(k) = (s(1,1)**2 + s(2,2)**2 - s(1,1) * s(2,2) + 3.0_dp * s(1,2)**2) / yield**2
       end do
    case (BODY_SOLID)
       call lame(body % modulus, body % poisson, lambda, mu)
       e     = green_strain(body % gradient())
       trace = e(1,1) + e(2,2) + e(3,3)
       do a = 1, 3
          do b = 1, 3
             s(a, b) = (2.0_dp * mu) * e(a, b)
             if (a == b) s(a, b) = s(a, b) + lambda * trace
          end do
       end do
       allocate(f(1))
       f(1) = (((s(1,1) - s(2,2))**2 + (s(2,2) - s(3,3))**2 + (s(3,3) - s(1,1))**2) / 2.0_dp &
            & + 3.0_dp * (s(1,2)**2 + s(2,3)**2 + s(1,3)**2)) / yield**2
    end select

  end function stress

end module operation_elasticity
