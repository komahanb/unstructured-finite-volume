!=====================================================================!
! THE BODY: a placement whose measure is mass. The placement (src,
! operation_placement) is the geometry of a tier, the field of
! position of a material manifold with its measure; the body names the
! measure mass, dm = rho dA, so that the metric of its tier is the
! mass matrix, its inner products with a velocity the generalized
! momentum, and half the inner product of its own velocity the density
! of the kinetic energy. A body extends its placement and holds it, as
! its parent component:
!
!      rigid = rest % rotate(by=q)
!      solid = body(placement=rigid)
!      M     = solid % metric()              the mass matrix
!      T     = solid % kinetic_energy()      rho |x_t|^2 / 2
!
! The laws of every tier are the stationarity of one Lagrangian
! density in each of its coordinates, integrated over the material
! coordinates that coordinate does not depend on (laws):
!
!      a coordinate of t alone       the integral over the body
!      a coordinate of t and x       the integral over the section y,
!                                    exact, the moments A and I
!      a coordinate of t, x and y    none: the law of the continuum
!
! A hypothesis on the displacement is one more prolongation: u =
! (-y w_x, w) gives the beam of Rayleigh, u = (-y phi, w) the beam of
! Timoshenko. A law supplied by hand is structured when it is the law
! of a body: admits compares it with the body's law, and discrepancy
! gives the coefficient of each component of the jet at which they
! differ.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module material_body

  use util_precision      , only : dp
  use operation_field     , only : continuous_field, integral, operator(-), operator(*)
  use operation_placement , only : placement
  use operation_lagrangian, only : continuous_residual
  use view_residual       , only : formula

  implicit none

  private

  public :: body

  !-------------------------------------------------------------------!
  ! Type that models a body: a placement whose measure is mass, its
  ! kinetic energy and the laws of its tier
  !-------------------------------------------------------------------!

  type, extends(placement) :: body
   contains
     ! the kinetic energy and the laws
     procedure :: kinetic_energy
     procedure :: laws

     ! a law supplied by hand against the body's
     procedure :: admits
     procedure :: discrepancy
     procedure :: commutes

     ! the place and the laws as formulas
     procedure :: describe
     procedure, private, non_overridable :: written
  end type body

contains

  !===================================================================!
  ! Returns the density of the kinetic energy, rho |x_t|^2 / 2
  !===================================================================!

  function kinetic_energy(this) result(T)

    class(body), intent(in) :: this
    type(continuous_field)  :: T

    type(continuous_field) :: v

    v = this % derivative([this % t])
    T = (0.5_dp * this % density) * v % dot(v)

  end function kinetic_energy

  !===================================================================!
  ! Returns the law of every coordinate, Lagrange's equation of it,
  ! D (dL/dxi_t) - dL/dxi = 0: the stationarity of the Lagrangian
  ! density in it along the coordinates it is a function of, negated so
  ! that the inertia enters with its own sign, integrated over the
  ! material coordinates it is not a function of: over the body for a
  ! coordinate of time alone, exactly over the section for one of t and
  ! x, not at all for one of t, x and y.
  !===================================================================!

  function laws(this, of) result(rows)

    class(body)           , intent(in)  :: this
    type(continuous_field), intent(in)  :: of
    type(continuous_field), allocatable :: rows(:)

    type(continuous_field) :: over_section
    integer                :: k

    allocate(rows(size(this % coordinates)))
    do k = 1, size(this % coordinates)
       associate (xi => this % coordinates(k), arguments => this % coordinates(k) % argument)
         if (any(arguments == 'y')) then
            rows(k) = (-1.0_dp) * of % stationarity(xi, [this % t, this % x, this % y])
         else if (any(arguments == 'x')) then
            over_section = this % material % integrate(of, along=this % y, over=this % region(2))
            rows(k) = (-1.0_dp) * over_section % stationarity(xi, [this % t, this % x])
         else
            rows(k) = integral((-1.0_dp) * of % stationarity(xi, this % t), over=this % material % space())
         end if
       end associate
    end do

  end function laws

  !===================================================================!
  ! Returns the discrepancy of a law supplied by hand from the body's
  ! law of a coordinate under a Lagrangian density: the partial of
  ! their difference in each component of the jet given, at a point of
  ! the jet, the coefficient of that component in the difference where
  ! both are linear. Zero in every component given, the supplied law is
  ! the body's in them.
  !===================================================================!

  function discrepancy(this, law, of, in, along) result(coefficients)

    class(body)           , intent(in) :: this
    type(continuous_field), intent(in) :: law, of, in, along(:)
    real(dp), allocatable              :: coefficients(:)

    type(continuous_field), allocatable :: rows(:)
    type(continuous_field)              :: difference
    integer                             :: k

    rows = this % laws(of)
    difference = rows(findloc([(this % coordinates(k) % name == in % name, k = 1, size(this % coordinates))], &
         &                    .true., dim=1)) - law
    allocate(coefficients(size(along)))
    do k = 1, size(along)
       coefficients(k) = this % sampled(difference % partial(along(k)))
    end do

  end function discrepancy

  !===================================================================!
  ! Returns whether a law supplied by hand is the body's law of a
  ! coordinate: their difference zero at a point of the jet, and its
  ! partial in each component given, each to the arithmetic of the
  ! largest coefficient of the body's law in them
  !===================================================================!

  logical function admits(this, law, of, in, along)

    class(body)           , intent(in) :: this
    type(continuous_field), intent(in) :: law, of, in, along(:)

    type(continuous_field), allocatable :: rows(:)
    real(dp), allocatable               :: scale(:)
    integer                             :: k, j

    rows  = this % laws(of)
    j     = findloc([(this % coordinates(k) % name == in % name, k = 1, size(this % coordinates))], .true., dim=1)
    scale = [(abs(this % sampled(rows(j) % partial(along(k)))), k = 1, size(along))]
    admits = all(abs(this % discrepancy(law, of, in, along)) <= 64.0_dp * epsilon(1.0_dp) * maxval(scale))

  end function admits

  !===================================================================!
  ! Returns whether the law of a coordinate of t and x is the same by
  ! either path of the square: the density integrated over the section
  ! and then made stationary (laws), or made stationary and then
  ! integrated. Leibniz's rule, the measure dm being free of the tier's
  ! coordinates; the two compared at a point of the jet, to the
  ! arithmetic of the law there. Invalid input: a coordinate that is
  ! not a function of t and x alone.
  !===================================================================!

  logical function commutes(this, of, in)

    class(body)           , intent(in) :: this
    type(continuous_field), intent(in) :: of, in

    type(continuous_field), allocatable :: rows(:)
    type(continuous_field)              :: stationary, other_path
    integer                             :: k

    if (any(in % argument == 'y') .or. .not. any(in % argument == 'x')) then
       error stop 'material_body: the square of the section is of a coordinate of t and x alone'
    end if
    rows       = this % laws(of)
    stationary = (-1.0_dp) * of % stationarity(in, [this % t, this % x])
    other_path = this % material % integrate(stationary, along=this % y, over=this % region(2))
    k          = findloc([(this % coordinates(k) % name == in % name, k = 1, size(this % coordinates))], .true., dim=1)
    commutes   = abs(this % sampled(rows(k) - other_path)) <= 64.0_dp * epsilon(1.0_dp) * abs(this % sampled(rows(k)))

  end function commutes

  !===================================================================!
  ! Returns the place and the law of every coordinate as formulas, one
  ! a line, each named: the place's components, each the inner product
  ! of the placement with the axis of space it is along
  !===================================================================!

  function describe(this, of) result(text)

    class(body)           , intent(in) :: this
    type(continuous_field), intent(in) :: of
    character(len=:), allocatable      :: text

    type(continuous_field), allocatable :: rows(:)
    integer                             :: k

    text = '   x_1 = ' // this % written(this % dot(continuous_field(this % material, [1.0_dp, 0.0_dp]))) &
         & // new_line('a') &
         & // '   x_2 = ' // this % written(this % dot(continuous_field(this % material, [0.0_dp, 1.0_dp])))
    rows = this % laws(of)
    do k = 1, size(rows)
       text = text // new_line('a') // '   the law of ' // this % coordinates(k) % name // ':  ' &
            & // this % written(rows(k)) // ' = 0'
    end do

  end function describe

  !===================================================================!
  ! Returns a scalar field as a formula: the residual's formula of it
  ! alone, without the brackets and the state
  !===================================================================!

  function written(this, f) result(text)

    class(body)           , intent(in) :: this
    type(continuous_field), intent(in) :: f
    character(len=:), allocatable      :: text

    integer :: last

    text = formula(continuous_residual(this % material, [f]))
    last = index(text, new_line('a')) - 1
    if (last < 0) last = len(text)
    text = text(7:last - 2)

  end function written

end module material_body
