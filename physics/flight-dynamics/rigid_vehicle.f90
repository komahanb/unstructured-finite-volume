!=====================================================================!
! A RIGID VEHICLE: a machine that flies as one rigid body, whose shape
! is skins of NURBS patches and whose mass is those skins' and its
! point masses'. An aircraft is one, a spacecraft another; a rotorcraft
! or a rocket that flies as one rigid body would be a third.
!
! What every vehicle shares is stated here once, as the bindings of
! the abstract type vehicle:
!
!   - its MASS, its CENTRE OF MASS and its INERTIA about that centre,
!     from the moments of its mass,
!
!          m = sum of int rho_A dA + sum of m_k,
!          c = (sum of int rho_A x dA + m_k x_k) / m,
!          J = (tr S) I - S,  S = sum of int rho_A r r^T dA + m_k r_k r_k^T,
!
!     r = x - c, the skins' share by the vehicle and the point masses'
!     here, the skins first;
!
!   - its engine, a place and an axis along which the thrust acts;
!
!   - the kinematics and the statics its load reads: the velocity of
!     its point at r from the centre, V + omega x r; the moment r x F
!     of a force F at r; and the moment of the thrust about the centre.
!
! What each vehicle states for itself is deferred:
!
!   - add_skins: the moments of its skins, added to the moments given;
!
!   - load: the force and the moment on it, about its centre of mass
!     and in its body's axes, of its airspeed and its rate of turning in
!     those axes, in a medium of a density, by its controls - three
!     moments and a thrust, fields of time. Where the medium's density
!     varies along the flight, as with the height of a rocket or of a
!     satellite, the density given is a reference and density_ratio, a
!     field, the ratio sigma of the density to it; absent, sigma is one;
!
!   - lose: the vehicle loses a part, or the stretch of a part between
!     two places, at an incident of its flight.
!
! THE SKINS of every vehicle are of two kinds, stated here once:
!
!   - a SKIN, a patch of two parameters in space with an areal
!     density, whose moments are Gauss's rule on each cell of it;
!
!   - a SHEET, a skin whose parameter u runs along its span and v
!     across it, from one edge (v = 0) to the other (v = 1), of degree
!     1 along v, so that each section is a straight chord: a lifting
!     surface of an aircraft, a solar panel of a spacecraft. A sheet may
!     LOSE A STRETCH of its span, an interval of u it no longer has, so
!     that its strips and its skin are those of the stretches retained,
!     and its mass, its area and its span are those of what remains. Its
!     STRIPS are the sections at the Gauss points along u, each with its
!     point at a stated chord parameter, its chord vector, its span
!     tangent dx/du and its weight along u.
!
! The load is a body_load, its force and its moment fields of the
! unknowns of the flight. The program states the airspeed and the
! rate of turning as unknowns with laws of their own, so that the load
! reads six leaves and not the body's rotation at every point of it.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module rigid_vehicle

  use util_precision             , only : dp
  use operation_field            , only : continuous_field, operator(+), operator(-), operator(*)
  use operation_spline           , only : spline_patch
  use operation_reference_element, only : quadrature_rule, CELL_SEGMENT, CELL_QUADRANGLE

  implicit none

  private
  public :: vehicle, body_load, skin, sheet

  ! a load on a body: its force at the centre of mass and its moment
  ! about the centre of mass, both in the body's axes
  type :: body_load
     type(continuous_field) :: force(3), moment(3)
  end type body_load

  ! a skin: its patch and its areal density
  type :: skin
     type(spline_patch) :: patch
     real(dp) :: areal_density = 0.0_dp
   contains
     procedure :: add_moments => skin_moments
  end type skin

  ! a sheet, a skin of u along its span and v across it: the Gauss
  ! points of a strip along each cell of the span, and the stretches of
  ! the span lost, each an interval of u a column
  type, extends(skin) :: sheet
     integer :: stations = 3
     real(dp), allocatable :: lost(:,:)
   contains
     procedure :: add_moments => sheet_moments
     procedure :: parameter_at
     procedure :: lose_stretch
     procedure :: remains
     procedure :: strips
     procedure :: area
     procedure :: span
  end type sheet

  ! a vehicle: its point masses and their places, a column each, and
  ! its engine's place and axis
  type, abstract :: vehicle
     real(dp), allocatable :: masses(:), places(:,:)
     real(dp) :: engine_place(3) = 0.0_dp, engine_axis(3) = [1.0_dp, 0.0_dp, 0.0_dp]
   contains
     procedure(skins_added), deferred :: add_skins
     procedure(load_of)    , deferred :: load
     procedure(part_lost)  , deferred :: lose
     procedure, non_overridable :: moments
     procedure, non_overridable :: mass
     procedure, non_overridable :: centre
     procedure, non_overridable :: inertia
     procedure, non_overridable :: velocity_at
     procedure, non_overridable :: moment_of
     procedure, non_overridable :: thrust_moment
  end type vehicle

  abstract interface

     ! the moments of the vehicle's skins - the mass, the first moment and
     ! the second moment sum of rho_A x x^T dA - added to those given
     subroutine skins_added(this, zeroth, first, second)
       import :: vehicle, dp
       class(vehicle), intent(in)    :: this
       real(dp)      , intent(inout) :: zeroth, first(3), second(3,3)
     end subroutine skins_added

     ! the load on the vehicle about its centre of mass cm, in its body's
     ! axes, at its airspeed and its rate of turning in those axes, in a
     ! medium of the density given times density_ratio, by its controls
     function load_of(this, cm, airspeed, turning, density, controls, density_ratio) result(q)
       import :: vehicle, body_load, continuous_field, dp
       class(vehicle)        , intent(in)           :: this
       real(dp)              , intent(in)           :: cm(3), density
       type(continuous_field), intent(in)           :: airspeed(3), turning(3), controls(:)
       type(continuous_field), intent(in), optional :: density_ratio
       type(body_load) :: q
     end function load_of

     ! the vehicle loses its part, or the stretch of it between the places
     ! from and to
     subroutine part_lost(this, part, from, to)
       import :: vehicle, dp
       class(vehicle)  , intent(inout) :: this
       character(len=*), intent(in)    :: part
       real(dp)        , intent(in)    :: from, to
     end subroutine part_lost

  end interface

contains

  !===================================================================!
  ! THE MOMENTS OF A SKIN of an areal density: its mass, its first
  ! moment and its second moment sum of rho_A x x^T dA, by Gauss's rule
  ! on each cell of the patch, added to those given
  !===================================================================!

  subroutine skin_moments(this, zeroth, first, second)

    class(skin), intent(in)    :: this
    real(dp)   , intent(inout) :: zeroth, first(3), second(3,3)

    type(quadrature_rule) :: rule
    real(dp), allocatable :: weight(:), position(:,:), jet(:,:,:)
    integer , allocatable :: global(:)
    integer :: beta(3, 1), e, q, i

    beta = 0
    rule = quadrature_rule(CELL_QUADRANGLE, 4)
    do e = 1, this % patch % num_cells()
       call this % patch % mapped(e, rule, beta, weight, position, jet, global)
       do q = 1, size(weight)
          zeroth = zeroth + this % areal_density * weight(q)
          first  = first + this % areal_density * weight(q) * position(:, q)
          do i = 1, 3
             second(:, i) = second(:, i) + this % areal_density * weight(q) * position(:, q) * position(i, q)
          end do
       end do
    end do

  end subroutine skin_moments

  ! the moments of a sheet: a skin's where it has lost nothing; else
  ! Gauss's rule along u on each stretch retained within each cell of the
  ! span, and along v, the area element |x_u x x_v|
  subroutine sheet_moments(this, zeroth, first, second)
    class(sheet), intent(in)    :: this
    real(dp)    , intent(inout) :: zeroth, first(3), second(3,3)
    type(quadrature_rule) :: rule
    real(dp), allocatable :: knots(:), retained(:,:), jet(:,:), t(:,:)
    integer , allocatable :: global(:)
    real(dp) :: u, v, w, x(3)
    integer  :: beta(3, 1), e, j, q, r, i
    if (stretches(this % lost) == 0) then
       call skin_moments(this, zeroth, first, second)
       return
    end if
    beta  = 0
    rule  = quadrature_rule(CELL_SEGMENT, 4)
    knots = distinct(this % patch % axis(1) % knot)
    do e = 1, size(knots) - 1
       retained = retained_within(knots(e), knots(e + 1), this % lost)
       do j = 1, size(retained, 2)
          do q = 1, size(rule % weight)
             u = retained(1, j) + (retained(2, j) - retained(1, j)) * rule % point(1, q)
             do r = 1, size(rule % weight)
                v = rule % point(1, r)
                call this % patch % jets_at([u, v], beta, jet, global, t)
                x = this % patch % position_at([u, v])
                w = this % areal_density * (retained(2, j) - retained(1, j)) * rule % weight(q) * rule % weight(r) &
                     & * norm2(cross(t(:, 1), t(:, 2)))
                zeroth = zeroth + w
                first  = first + w * x
                do i = 1, 3
                   second(:, i) = second(:, i) + w * x * x(i)
                end do
             end do
          end do
       end do
    end do
  end subroutine sheet_moments

  !===================================================================!
  ! THE STRIPS OF A SHEET: at each Gauss point u along each cell of the
  ! span, or of each stretch retained within it, the point at the chord
  ! parameter at, the chord vector, the span tangent dx/du there, the
  ! weight of the strip along u, and its parameter u
  !===================================================================!

  subroutine strips(this, at, place, chord, tangent, weight, parameters)

    class(sheet), intent(in) :: this
    real(dp)    , intent(in) :: at
    real(dp), allocatable, intent(out) :: place(:,:), chord(:,:), tangent(:,:), weight(:)
    real(dp), allocatable, intent(out), optional :: parameters(:)

    type(quadrature_rule) :: rule
    real(dp), allocatable :: jet(:,:), t(:,:), knots(:), retained(:,:), us(:), lengths(:)
    integer , allocatable :: global(:)
    real(dp) :: u, length
    integer :: beta(3, 1), e, q, n, j

    beta  = 0
    rule  = quadrature_rule(CELL_SEGMENT, this % stations)
    knots = distinct(this % patch % axis(1) % knot)
    ! the strips' parameters: on each cell of the span, or on each stretch
    ! retained within it
    allocate(us(0), lengths(0))
    do e = 1, size(knots) - 1
       if (stretches(this % lost) > 0) then
          retained = retained_within(knots(e), knots(e + 1), this % lost)
       else
          retained = reshape([knots(e), knots(e + 1)], [2, 1])
       end if
       do j = 1, size(retained, 2)
          length = retained(2, j) - retained(1, j)
          do q = 1, this % stations
             us      = [us, retained(1, j) + length * rule % point(1, q)]
             lengths = [lengths, length * rule % weight(q)]
          end do
       end do
    end do
    n = size(us)
    allocate(place(3, n), chord(3, n), tangent(3, n), weight(n))
    do n = 1, size(us)
       u = us(n)
       place(:, n) = this % patch % position_at([u, at])
       chord(:, n) = this % patch % position_at([u, 1.0_dp]) - this % patch % position_at([u, 0.0_dp])
       call this % patch % jets_at([u, at], beta, jet, global, t)
       tangent(:, n) = t(:, 1)
       weight(n) = lengths(n)
    end do
    if (present(parameters)) parameters = us

  end subroutine strips

  ! the span parameter u at which the quarter-chord line reaches the
  ! place at along its coordinate axis (2 for y, 3 for z), by bisection
  ! along the span, on which that coordinate is monotone
  real(dp) function parameter_at(this, axis, at) result(u)
    class(sheet), intent(in) :: this
    integer , intent(in) :: axis
    real(dp), intent(in) :: at
    real(dp) :: a, b, xa(3), xm(3)
    integer  :: k
    a  = 0.0_dp
    b  = 1.0_dp
    xa = this % patch % position_at([a, 0.25_dp])
    do k = 1, 60
       u  = (a + b) / 2.0_dp
       xm = this % patch % position_at([u, 0.25_dp])
       if ((xm(axis) - at) * (xa(axis) - at) > 0.0_dp) then
          a  = u
          xa = xm
       else
          b = u
       end if
    end do
  end function parameter_at

  ! the span parameters [u_from, u_to], in order, of the stretch between
  ! the places from and to along a coordinate axis; the sheet LOSES that
  ! stretch
  subroutine lose_stretch(this, axis, from, to)
    class(sheet), intent(inout) :: this
    integer , intent(in) :: axis
    real(dp), intent(in) :: from, to
    real(dp) :: u(2)
    u = [this % parameter_at(axis, from), this % parameter_at(axis, to)]
    u = [minval(u), maxval(u)]
    if (.not. allocated(this % lost)) allocate(this % lost(2, 0))
    this % lost = reshape([this % lost, u], [2, size(this % lost, 2) + 1])
  end subroutine lose_stretch

  ! the share of the span parameter the sheet keeps
  real(dp) function remains(this)
    class(sheet), intent(in) :: this
    real(dp), allocatable :: retained(:,:)
    if (stretches(this % lost) == 0) then
       remains = 1.0_dp
       return
    end if
    retained = retained_within(0.0_dp, 1.0_dp, this % lost)
    remains = sum(retained(2, :) - retained(1, :))
  end function remains

  ! the area of a sheet, the integral of |c x s| along u
  real(dp) function area(this)
    class(sheet), intent(in) :: this
    real(dp), allocatable :: place(:,:), chord(:,:), tangent(:,:), weight(:)
    integer :: k
    call this % strips(0.25_dp, place, chord, tangent, weight)
    area = 0.0_dp
    do k = 1, size(weight)
       area = area + weight(k) * norm2(cross(tangent(:, k), chord(:, k)))
    end do
  end function area

  ! its span, the integral of |s| along u
  real(dp) function span(this)
    class(sheet), intent(in) :: this
    real(dp), allocatable :: place(:,:), chord(:,:), tangent(:,:), weight(:)
    integer :: k
    call this % strips(0.25_dp, place, chord, tangent, weight)
    span = 0.0_dp
    do k = 1, size(weight)
       span = span + weight(k) * norm2(tangent(:, k))
    end do
  end function span

  ! the number of stretches of a list, none where it is not allocated
  pure integer function stretches(list)
    real(dp), allocatable, intent(in) :: list(:,:)
    stretches = 0
    if (allocated(list)) stretches = size(list, 2)
  end function stretches

  ! the stretches of the interval [a, b] outside every stretch lost, a
  ! column each
  pure function retained_within(a, b, lost) result(retained)
    real(dp), intent(in) :: a, b, lost(:,:)
    real(dp), allocatable :: retained(:,:), next(:,:)
    integer :: j, i
    retained = reshape([a, b], [2, 1])
    do j = 1, size(lost, 2)
       allocate(next(2, 0))
       do i = 1, size(retained, 2)
          if (lost(2, j) <= retained(1, i) .or. lost(1, j) >= retained(2, i)) then
             next = reshape([next, retained(:, i)], [2, size(next, 2) + 1])
             cycle
          end if
          if (lost(1, j) > retained(1, i)) next = reshape([next, retained(1, i), lost(1, j)], [2, size(next, 2) + 1])
          if (lost(2, j) < retained(2, i)) next = reshape([next, lost(2, j), retained(2, i)], [2, size(next, 2) + 1])
       end do
       call move_alloc(next, retained)
    end do
  end function retained_within

  ! the knots of a knot vector without repetition
  pure function distinct(knot) result(d)
    real(dp), intent(in) :: knot(:)
    real(dp), allocatable :: d(:)
    integer :: k
    d = [knot(1)]
    do k = 2, size(knot)
       if (knot(k) > d(size(d))) d = [d, knot(k)]
    end do
  end function distinct

  ! a x b
  pure function cross(a, b) result(c)
    real(dp), intent(in) :: a(3), b(3)
    real(dp) :: c(3)
    c = [a(2) * b(3) - a(3) * b(2), a(3) * b(1) - a(1) * b(3), a(1) * b(2) - a(2) * b(1)]
  end function cross

  ! the moments of every skin and point mass of the vehicle, the skins
  ! first
  subroutine moments(this, zeroth, first, second)
    class(vehicle), intent(in)  :: this
    real(dp)      , intent(out) :: zeroth, first(3), second(3,3)
    integer :: k, i
    zeroth = 0.0_dp
    first  = 0.0_dp
    second = 0.0_dp
    call this % add_skins(zeroth, first, second)
    do k = 1, size(this % masses)
       zeroth = zeroth + this % masses(k)
       first  = first + this % masses(k) * this % places(:, k)
       do i = 1, 3
          second(:, i) = second(:, i) + this % masses(k) * this % places(:, k) * this % places(i, k)
       end do
    end do
  end subroutine moments

  ! the vehicle's mass
  real(dp) function mass(this)
    class(vehicle), intent(in) :: this
    real(dp) :: first(3), second(3,3)
    call this % moments(mass, first, second)
  end function mass

  ! its centre of mass
  function centre(this) result(c)
    class(vehicle), intent(in) :: this
    real(dp) :: c(3), m, second(3,3)
    call this % moments(m, c, second)
    c = c / m
  end function centre

  ! its inertia about its centre of mass, (tr S) I - S of the second
  ! moment S about the centre
  function inertia(this) result(j)
    class(vehicle), intent(in) :: this
    real(dp) :: j(3,3), m, first(3), second(3,3), c(3)
    integer :: i
    call this % moments(m, first, second)
    c = first / m
    do i = 1, 3
       second(:, i) = second(:, i) - m * c * c(i)
    end do
    j = -second
    do i = 1, 3
       j(i, i) = j(i, i) + (second(1, 1) + second(2, 2) + second(3, 3))
    end do
  end function inertia

  !===================================================================!
  ! THE KINEMATICS AND THE STATICS of a load, in the body's axes
  !===================================================================!

  ! the velocity of the vehicle's point at r from its centre of mass,
  ! V + omega x r, of its airspeed V and its rate of turning omega
  function velocity_at(this, r, airspeed, turning) result(v)
    class(vehicle)        , intent(in) :: this
    real(dp)              , intent(in) :: r(3)
    type(continuous_field), intent(in) :: airspeed(3), turning(3)
    type(continuous_field) :: v(3)
    integer :: i
    v(1) = r(3) * turning(2) - r(2) * turning(3)
    v(2) = r(1) * turning(3) - r(3) * turning(1)
    v(3) = r(2) * turning(1) - r(1) * turning(2)
    do i = 1, 3
       v(i) = airspeed(i) + v(i)
    end do
  end function velocity_at

  ! the moment r x F, about the centre of mass, of a force F at r
  function moment_of(this, force, at) result(c)
    class(vehicle)        , intent(in) :: this
    type(continuous_field), intent(in) :: force(3)
    real(dp)              , intent(in) :: at(3)
    type(continuous_field) :: c(3)
    c(1) = at(2) * force(3) - at(3) * force(2)
    c(2) = at(3) * force(1) - at(1) * force(3)
    c(3) = at(1) * force(2) - at(2) * force(1)
  end function moment_of

  ! the moment, about the centre of mass cm, of the thrust T along the
  ! engine's axis e at its place p: ((p - cm) x e) T
  function thrust_moment(this, cm, thrust) result(c)
    class(vehicle)        , intent(in) :: this
    real(dp)              , intent(in) :: cm(3)
    type(continuous_field), intent(in) :: thrust
    type(continuous_field) :: c(3)
    real(dp) :: x(3)
    integer :: i
    x = cross(this % engine_place - cm, this % engine_axis)
    do i = 1, 3
       c(i) = x(i) * thrust
    end do
  end function thrust_moment

end module rigid_vehicle
