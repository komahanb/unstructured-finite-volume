!=====================================================================!
! THE ELASTIC HYPOTHESES: a beam, a plate and a solid, each the body
! of one placement of the blade's material box, x = X + u(X), in the
! axes of its root, with a hypothesis on the displacement u. The box
! is the span, the chord and the thickness, x along the span, y
! across the chord and z across the thickness, each from its middle,
! the section's two scaled by the chord c and the thickness h, fields
! of the span and of the design (operation_placement, scale):
!
!      kind    u                                         resolves    stress
!      beam    (u - y v_x - z w_x - y z phi_x,            x           uniaxial
!               v - z phi, w + y phi)
!      plate   (u - z w_x, v - z w_y, w)                  x y         plane
!      solid   (u, v, w)                                  x y z       triaxial
!
! The beam's section turns by the twist phi and warps by -y z phi_x,
! the warping of a thin strip of Saint-Venant; the plate's normal
! stays normal (Kirchhoff). Everything else is generated from the
! placement: the strain is Green's of the whole placement
! (green_strain), the strain energy is the material's in the stress
! the hypothesis leaves, integrated over the coordinates it does not
! resolve (strain_energy),
!
!      uniaxial  W = E E_11^2 / 2 + 2 G (E_12^2 + E_13^2)
!      plane     W = E / (2 (1 - nu^2)) (E_11^2 + E_22^2 + 2 nu E_11 E_22 + 2 (1 - nu) E_12^2)
!      triaxial  W = lambda (tr E)^2 / 2 + mu E : E
!
! and the mass, the moments of the section and the stress at the
! points of the section are its integrals and its values there. The
! clamp of the root is the displacement zero over the root's section:
! of the beam the coefficients of 1, y, z and y z, so u, v, w, phi,
! v_x, w_x and phi_x, the warping held; of the plate u, v, w and w_x.
! The kinetic energy is the mechanism's, of the mass, the moments and
! the rotation of the section (multibody_dynamics), and elastic gives
! the body it reads, the energy generated in place of the one written
! by hand (operation_elasticity). A narrow section's twist is the thin
! strip's, c h^3 / 3, where Saint-Venant's series gives (1 - 0.63 h /
! c) c h^3 / 3, the edges of the section relieved.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module elastic_hypotheses

  use util_precision      , only : dp
  use operation_manifold  , only : continuous_manifold, interval
  use operation_field     , only : continuous_field, operator(+), operator(-), operator(*), operator(**)
  use operation_placement , only : placement
  use operation_elasticity, only : elastic_body, BODY_BEAM, BODY_PLATE, BODY_SOLID
  use material_body       , only : body

  implicit none

  private

  public :: elastic_hypothesis

  !-------------------------------------------------------------------!
  ! Type that models an elastic body of a hypothesis: the body of the
  ! placement, its kind, the kind whose constitutive law states its
  ! energy, its material, the scales of its section, its unknowns and
  ! the coordinates it resolves and does not
  !-------------------------------------------------------------------!

  type, extends(body) :: elastic_hypothesis
     character(len=:), allocatable       :: prefix
     integer                             :: kind = 0, law = 0
     real(dp)                            :: mass_density = 0.0_dp, modulus = 0.0_dp, poisson = 0.0_dp
     type(continuous_field)              :: chord, thickness
     type(continuous_field)              :: u, v, w, phi
     type(continuous_field), allocatable :: unknowns(:), resolved(:), unresolved(:)
   contains
     ! the densities generated: the strain energy, the mass and the
     ! moments of the section per unit of the resolved measure
     procedure :: strain_energy
     procedure :: mass
     procedure :: moments

     ! the von Mises function over yield^2 at the points of the section
     procedure :: stress

     ! the elastic body the mechanism reads
     procedure :: elastic

     ! a field at a point of the section
     procedure, private, non_overridable :: at_section_point
  end type elastic_hypothesis

  interface elastic_hypothesis
     module procedure create_elastic_hypothesis
  end interface elastic_hypothesis

contains

  !===================================================================!
  ! Creates the elastic body of the kind on the manifold omega, of x,
  ! y and z: its unknowns name_u, name_v, name_w and a beam's name_phi,
  ! its box the span and the section of the chord and the thickness
  ! given, its material of the density, modulus and Poisson's ratio
  ! given. With law, the energy is that kind's constitutive law on this
  ! kind's displacement: a plate's or a solid's law on a beam's
  ! displacement is the finer body restricted to the beam, the coarse
  ! operator of Galerkin, P^T K P, of the prolongation P the beam's
  ! displacement states. Invalid input: a kind other than a beam, a
  ! plate or a solid.
  !===================================================================!

  function create_elastic_hypothesis(omega, name, kind, span, chord, thickness, density, modulus, poisson, law) &
       & result(this)

    class(continuous_manifold), intent(inout) :: omega
    character(len=*)          , intent(in)    :: name
    integer                   , intent(in)    :: kind
    type(interval)            , intent(in)    :: span
    type(continuous_field)    , intent(in)    :: chord, thickness
    real(dp)                  , intent(in)    :: density, modulus, poisson
    integer         , optional, intent(in)    :: law
    type(elastic_hypothesis)                  :: this

    type(continuous_field) :: x, y, z, zero, one, identity(3, 3), displacement(3)
    type(placement)        :: rest
    integer                :: i, j

    ! the material coordinates and the material
    x    = omega % coordinate('x')
    y    = omega % coordinate('y')
    z    = omega % coordinate('z')
    zero = continuous_field(omega, [0.0_dp])
    one  = continuous_field(omega, [1.0_dp])
    this % prefix       = name
    this % kind         = kind
    this % law          = kind
    if (present(law)) this % law = law
    this % mass_density = density
    this % modulus      = modulus
    this % poisson      = poisson
    this % chord        = chord
    this % thickness    = thickness

    ! the unknowns, and the hypothesis on the displacement
    this % u = omega % unknown(name // '_u')
    this % v = omega % unknown(name // '_v')
    this % w = omega % unknown(name // '_w')
    associate (u => this % u, v => this % v, w => this % w)
      select case (kind)
      case (BODY_BEAM)
         this % phi        = omega % unknown(name // '_phi')
         this % unknowns   = [u, v, w, this % phi]
         this % resolved   = [x]
         this % unresolved = [y, z]
         displacement = [u - y * v % derivative([x]) - z * w % derivative([x]) &
              &           - (y * z) * this % phi % derivative([x]), &
              &          v - z * this % phi, &
              &          w + y * this % phi]
      case (BODY_PLATE)
         this % unknowns   = [u, v, w]
         this % resolved   = [x, y]
         this % unresolved = [z]
         displacement = [u - z * w % derivative([x]), v - z * w % derivative([y]), w]
      case (BODY_SOLID)
         this % unknowns   = [u, v, w]
         this % resolved   = [x, y, z]
         allocate(this % unresolved(0))
         displacement = [u, v, w]
      case default
         error stop 'elastic_hypotheses: an elastic body is a beam, a plate or a solid'
      end select
    end associate

    ! the placement of the box in the root's axes, displaced
    do i = 1, 3
       do j = 1, 3
          identity(i, j) = zero
          if (i == j) identity(i, j) = one
       end do
    end do
    rest = placement(omega, [span, interval(-0.5_dp, 0.5_dp), interval(-0.5_dp, 0.5_dp)], &
         &           centre=[zero, zero, zero], axes=identity, density=density * one, &
         &           scale=[one, chord, thickness])
    this % body = body(placement=rest % deform(by=displacement, in=this % unknowns))

  end function create_elastic_hypothesis

  !===================================================================!
  ! Returns the strain energy per unit of the resolved measure: the
  ! material's energy of Green's strain in the stress the hypothesis
  ! leaves, integrated over the coordinates it does not resolve
  !===================================================================!

  function strain_energy(this) result(energy)

    class(elastic_hypothesis), intent(in) :: this
    type(continuous_field)                :: energy

    type(continuous_field), allocatable :: e(:,:)
    type(continuous_field)              :: trace
    real(dp)                            :: shear, lambda
    integer                             :: a, b

    e     = this % green_strain()
    shear = this % modulus / (2.0_dp * (1.0_dp + this % poisson))
    select case (this % law)
    case (BODY_BEAM)
       energy = (this % modulus / 2.0_dp) * e(1, 1)**2 + (2.0_dp * shear) * (e(1, 2)**2 + e(1, 3)**2)
    case (BODY_PLATE)
       energy = (this % modulus / (2.0_dp * (1.0_dp - this % poisson**2))) &
            & * (e(1, 1)**2 + e(2, 2)**2 + (2.0_dp * this % poisson) * e(1, 1) * e(2, 2) &
            &    + (2.0_dp * (1.0_dp - this % poisson)) * e(1, 2)**2)
    case default
       lambda = this % modulus * this % poisson / ((1.0_dp + this % poisson) * (1.0_dp - 2.0_dp * this % poisson))
       trace  = e(1, 1) + e(2, 2) + e(3, 3)
       energy = (lambda / 2.0_dp) * trace**2
       do a = 1, 3
          do b = 1, 3
             energy = energy + shear * e(a, b)**2
          end do
       end do
    end select
    if (size(this % unresolved) > 0) energy = this % integrate_volume(energy, along=this % unresolved)

  end function strain_energy

  !===================================================================!
  ! Returns the mass per unit of the resolved measure, the density
  ! integrated over the coordinates the hypothesis does not resolve
  !===================================================================!

  function mass(this) result(m)

    class(elastic_hypothesis), intent(in) :: this
    type(continuous_field)                :: m

    if (size(this % unresolved) > 0) then
       m = this % integrate(continuous_field(this % material, [1.0_dp]), along=this % unresolved)
    else
       m = this % density
    end if

  end function mass

  !===================================================================!
  ! Returns the moments of inertia per unit of the resolved measure
  ! about the span, the chord and the thickness, of the extent the
  ! hypothesis does not resolve: of a beam's section int rho (y^2 +
  ! z^2), int rho z^2 and int rho y^2; of a plate's thickness int rho
  ! z^2 about the span and the chord; a solid's none
  !===================================================================!

  function moments(this) result(j)

    class(elastic_hypothesis), intent(in) :: this
    type(continuous_field)                :: j(3)

    associate (y => this % y, z => this % z)
      j = continuous_field(this % material, [0.0_dp])
      select case (this % kind)
      case (BODY_BEAM)
         j(1) = this % integrate(y * y + z * z, along=this % unresolved)
         j(2) = this % integrate(z * z, along=this % unresolved)
         j(3) = this % integrate(y * y, along=this % unresolved)
      case (BODY_PLATE)
         j(1) = this % integrate(z * z, along=this % unresolved)
         j(2) = j(1)
      end select
    end associate

  end function moments

  !===================================================================!
  ! Returns the von Mises function over yield^2 of the stress of
  ! Green's strain at the points of the section: of a beam the
  ! uniaxial stress E E_11 and the shears 2 G E_12 and 2 G E_13 at the
  ! four corners and the middles of the long sides; of a plate the
  ! plane stress at its two faces; of a solid the stress of St Venant
  ! and Kirchhoff, at every point
  !===================================================================!

  function stress(this, yield) result(f)

    class(elastic_hypothesis), intent(in) :: this
    real(dp)                 , intent(in) :: yield
    type(continuous_field), allocatable   :: f(:)

    type(continuous_field), allocatable :: e(:,:)
    type(continuous_field)              :: s(3, 3), trace, failure
    real(dp)                            :: shear, lambda, plane
    real(dp), parameter                 :: across(6)  = [0.5_dp, -0.5_dp, 0.5_dp, -0.5_dp, 0.0_dp, 0.0_dp]
    real(dp), parameter                 :: through(6) = [0.5_dp, 0.5_dp, -0.5_dp, -0.5_dp, 0.5_dp, -0.5_dp]
    integer                             :: k, a, b

    e     = this % green_strain()
    shear = this % modulus / (2.0_dp * (1.0_dp + this % poisson))
    select case (this % kind)
    case (BODY_BEAM)
       failure = ((this % modulus * e(1, 1))**2 + 3.0_dp * (2.0_dp * shear)**2 * (e(1, 2)**2 + e(1, 3)**2)) &
            & * (1.0_dp / yield**2)
       allocate(f(6))
       do k = 1, 6
          f(k) = this % at_section_point(failure, across(k), through(k))
       end do
    case (BODY_PLATE)
       plane  = this % modulus / (1.0_dp - this % poisson**2)
       s(1, 1) = plane * (e(1, 1) + this % poisson * e(2, 2))
       s(2, 2) = plane * (e(2, 2) + this % poisson * e(1, 1))
       s(1, 2) = (2.0_dp * shear) * e(1, 2)
       failure = (s(1, 1)**2 + s(2, 2)**2 - s(1, 1) * s(2, 2) + 3.0_dp * s(1, 2)**2) * (1.0_dp / yield**2)
       allocate(f(2))
       f(1) = this % at_section_point(failure, 0.0_dp, -0.5_dp)
       f(2) = this % at_section_point(failure, 0.0_dp, 0.5_dp)
    case default
       lambda = this % modulus * this % poisson / ((1.0_dp + this % poisson) * (1.0_dp - 2.0_dp * this % poisson))
       trace  = e(1, 1) + e(2, 2) + e(3, 3)
       do a = 1, 3
          do b = 1, 3
             s(a, b) = (2.0_dp * shear) * e(a, b)
             if (a == b) s(a, b) = s(a, b) + lambda * trace
          end do
       end do
       allocate(f(1))
       f(1) = (((s(1, 1) - s(2, 2))**2 + (s(2, 2) - s(3, 3))**2 + (s(3, 3) - s(1, 1))**2) * 0.5_dp &
            &  + 3.0_dp * (s(1, 2)**2 + s(2, 3)**2 + s(1, 3)**2)) * (1.0_dp / yield**2)
    end select

  end function stress

  !===================================================================!
  ! Returns a field at the point of the section across the chord and
  ! through the thickness, each a fraction of its scale from the
  ! middle: the field restricted to y = across c and, for a beam, to
  ! z = through h, of a plate to z = through h alone
  !===================================================================!

  function at_section_point(this, f, across, through) result(g)

    class(elastic_hypothesis), intent(in) :: this
    type(continuous_field)   , intent(in) :: f
    real(dp)                 , intent(in) :: across, through

    type(continuous_field) :: g, level
    integer                :: c

    g = f
    if (this % kind == BODY_BEAM) then
       level = across * this % chord
       do c = 1, size(g % component)
          g % component(c) = g % component(c) % restricted(this % y % coordinate, level % component(1))
       end do
    end if
    level = through * this % thickness
    do c = 1, size(g % component)
       g % component(c) = g % component(c) % restricted(this % z % coordinate, level % component(1))
    end do

  end function at_section_point

  !===================================================================!
  ! Returns the elastic body the mechanism reads: the strain energy,
  ! the mass and the moments generated, the rotation of the section
  ! that turns its moments (a beam's twist, a plate's slope w_y across
  ! the span), and the clamp of the root; chord the chord a drawing of
  ! the body reads
  !===================================================================!

  function elastic(this, chord) result(b)

    class(elastic_hypothesis), intent(in) :: this
    real(dp)                 , intent(in) :: chord
    type(elastic_body)                    :: b

    type(continuous_field) :: slope_v, slope_w

    b % name       = this % prefix
    b % kind       = this % kind
    b % density    = this % mass_density
    b % modulus    = this % modulus
    b % poisson    = this % poisson
    b % chord      = chord
    b % coordinate = this % resolved
    b % u          = this % u
    b % v          = this % v
    b % w          = this % w
    b % thickness  = this % thickness
    b % unknowns   = this % unknowns
    b % energy     = this % strain_energy()
    b % mass       = this % mass()
    b % moments    = this % moments()
    select case (this % kind)
    case (BODY_BEAM)
       slope_v = this % v % derivative([this % x])
       slope_w = this % w % derivative([this % x])
       b % phi         = this % phi
       b % rotary      = .true.
       b % rotation(1) = this % phi
       b % turning(1)  = .true.
       b % clamp       = [this % u, this % v, this % w, this % phi, slope_v, slope_w, &
            &             this % phi % derivative([this % x])]
    case (BODY_PLATE)
       b % rotary(1:2) = .true.
       b % rotation(1) = this % w % derivative([this % y])
       b % turning(1)  = .true.
       b % clamp       = [this % u, this % v, this % w, this % w % derivative([this % x])]
    case default
       b % clamp = [this % u, this % v, this % w]
    end select

  end function elastic

end module elastic_hypotheses
