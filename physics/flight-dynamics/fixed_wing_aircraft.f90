!=====================================================================!
! A FIXED-WING AIRCRAFT whose geometry is NURBS: its lifting surfaces
! and its fuselage are patches of operation_spline, and every quantity
! the flight reads - the mass, the centre of mass, the inertia, the
! lift, the drag and their moments - is an integral over those
! patches. Moving a control point moves the flight.
!
! A LIFTING SURFACE is a sheet, a patch of two parameters in space: u
! along the span and v from the leading edge (v = 0) to the trailing
! edge (v = 1), of degree 1 along v, so that each section is a
! straight chord. A wing, a tailplane and a fin are each one sheet;
! twist, taper, sweep and dihedral are places of control points. Its
! skin has an areal density.
!
! THE FUSELAGE is a closed tube, u along its length and v around it,
! closed along v, each section a NURBS circle: nine control points of
! weights 1 and sqrt(2)/2, exact. Its skin has an areal density, and it
! has a drag area.
!
! The aircraft's axes are its body's: x forward, y to port, z up. In
! the reference configuration they are the ground's.
!
! THE MASS AND THE INERTIA are the skins' integrals and the point
! masses' sums,
!
!      m = sum over skins of int rho_A dA + sum of m_k,
!      c = (sum of int rho_A x dA + m_k x_k) / m,
!      J = sum of int rho_A (|r|^2 I - r r^T) dA + m_k (...),  r = x - c,
!
! each integral by Gauss's rule on each cell of the patch.
!
! THE AIR'S LOAD, by strip theory. A strip of a lifting surface at the
! span parameter u has its quarter-chord point x(u, 1/4), its chord
! vector c = x(u, 1) - x(u, 0) of length c, its span tangent s =
! dx/du of length |s|, and its normal n = s x c / |s x c|. Its point
! moves at v = V + omega x (x - c_m) in the body's axes, V the velocity
! of the centre of mass and omega the angular velocity; v_p = v - (v.s)
! s/|s|^2 is the part normal to the span. The angle of attack is
! sin alpha = -v_p.n/|v_p|, and the section's lift coefficient
!
!      c_l = a (sin alpha + alpha_0 + tau delta),
!
! a the lift slope of the surface, alpha_0 its sections' zero-lift
! angle, delta the deflection of the control that moves it and tau that
! control's effectiveness, of opposite signs on the two sides of an
! aileron. The slope is the section's a_0 of the finite surface,
! a = a_0 / (1 + a_0 / (pi A)), A = b^2 / S its aspect ratio from its
! own span b and area S. The lift and the drag per unit span are
!
!      dL = rho/2 c c_l |v_p| (v_p x s/|s|),
!      dD = -rho/2 c (c_d0 + c_l^2 / (pi e A)) |v_p| v_p,
!
! the lift normal to v_p and to the span, the drag against v_p. Their
! sum over the strips, weighted by |s| times the Gauss weights along
! u, is the air's force on the surface; the sum of (x - c_m) x dF its
! moment about the centre of mass. The derivatives of the load in the
! rates - the damping in roll, pitch and yaw - are those of this
! integral and are not stated apart. The fuselage's drag is
! -rho/2 C_D A |V| V at the centre of mass. The thrust T(t) acts along
! the engine's axis at its place.
!
! A STRETCH OF A SURFACE MAY BE LOST, an interval of its span parameter
! u that the surface no longer has: its strips and its skin are those of
! the stretches retained, so that its mass, its area, its span and its lift
! slope are those of what remains, the slope by the aspect ratio of the
! remaining span and area, as strip theory reads it. A stretch may
! instead lose its control: the surface remains, and the control no
! longer deflects it there.
!
! The load is in the body's axes, of the airspeed and the rate of
! turning in the body's axes, unknowns of their own with laws of their
! own: an expression here is a tree, every operand copied into its
! reader, so that a load written on the body's rotation at every strip
! would copy that rotation into every strip and every derivative. The
! program turns the force to the ground's axes by C^T, the direction of
! each body axis, for mechanism % virtual_work.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module fixed_wing_aircraft

  use util_precision             , only : dp
  use operation_field            , only : continuous_field, sqrt, operator(+), operator(-), operator(*), operator(/)
  use operation_spline           , only : knot_vector, spline_patch
  use operation_reference_element, only : quadrature_rule, CELL_SEGMENT, CELL_QUADRANGLE

  implicit none

  private
  public :: lifting_surface, fuselage, aircraft, body_load
  public :: CONTROL_NONE, CONTROL_ELEVATOR, CONTROL_AILERON, CONTROL_RUDDER

  real(dp), parameter :: pi = acos(-1.0_dp)

  ! the control that deflects a lifting surface
  integer, parameter :: CONTROL_NONE = 0, CONTROL_ELEVATOR = 1, CONTROL_AILERON = 2, CONTROL_RUDDER = 3

  ! a lifting surface: its sheet, u along the span and v from the
  ! leading edge to the trailing edge; its skin's areal density; its
  ! sections' lift slope, zero-lift angle and profile drag; Oswald's
  ! factor; the control that deflects it and that control's
  ! effectiveness; the Gauss points of a strip along each cell of the
  ! span; the stretches of the span lost, and those where the control
  ! no longer deflects the surface, each an interval of u a column
  type :: lifting_surface
     character(len=:), allocatable :: name
     type(spline_patch) :: sheet
     real(dp) :: areal_density   = 0.0_dp
     real(dp) :: section_slope   = 2.0_dp * acos(-1.0_dp)
     real(dp) :: zero_lift_angle = 0.0_dp
     real(dp) :: profile_drag    = 0.01_dp
     real(dp) :: oswald          = 0.8_dp
     integer  :: control         = CONTROL_NONE
     real(dp) :: effectiveness   = 0.0_dp
     integer  :: stations        = 3
     real(dp), allocatable :: lost(:,:), undeflected(:,:)
   contains
     procedure :: area
     procedure :: parameter_at
     procedure :: lose
     procedure :: remains
     procedure :: span
     procedure :: lift_slope
     procedure, private, non_overridable :: strips
  end type lifting_surface

  ! the fuselage: its tube, u along its length and v around it; its
  ! skin's areal density; its drag area C_D A
  type :: fuselage
     type(spline_patch) :: tube
     real(dp) :: areal_density = 0.0_dp
     real(dp) :: drag_area     = 0.0_dp
  end type fuselage

  ! the aircraft: its lifting surfaces, its fuselage, its point masses
  ! and their places, and its engine's place and axis
  type :: aircraft
     type(lifting_surface), allocatable :: surfaces(:)
     type(fuselage) :: body
     real(dp), allocatable :: masses(:), places(:,:)
     real(dp) :: engine_place(3) = 0.0_dp, engine_axis(3) = [1.0_dp, 0.0_dp, 0.0_dp]
   contains
     procedure :: mass
     procedure :: centre
     procedure :: inertia
     procedure :: load
     procedure, private, non_overridable :: moments
  end type aircraft

  ! a load on a body: its force at the centre of mass and its moment
  ! about the centre of mass, both in the body's axes
  type :: body_load
     type(continuous_field) :: force(3), moment(3)
  end type body_load

contains

  !===================================================================!
  ! THE MOMENTS OF A SKIN of an areal density: its mass, its first
  ! moment and its second moment sum of rho_A x x^T dA, by Gauss's rule
  ! on each cell of the patch
  !===================================================================!

  subroutine skin_moments(patch, density, zeroth, first, second)

    type(spline_patch), intent(in)    :: patch
    real(dp)          , intent(in)    :: density
    real(dp)          , intent(inout) :: zeroth, first(3), second(3,3)

    type(quadrature_rule) :: rule
    real(dp), allocatable :: weight(:), position(:,:), jet(:,:,:)
    integer , allocatable :: global(:)
    integer :: beta(3, 1), e, q, i

    beta = 0
    rule = quadrature_rule(CELL_QUADRANGLE, 4)
    do e = 1, patch % num_cells()
       call patch % mapped(e, rule, beta, weight, position, jet, global)
       do q = 1, size(weight)
          zeroth = zeroth + density * weight(q)
          first  = first + density * weight(q) * position(:, q)
          do i = 1, 3
             second(:, i) = second(:, i) + density * weight(q) * position(:, q) * position(i, q)
          end do
       end do
    end do

  end subroutine skin_moments

  ! the moments of the skin of a lifting surface that has lost stretches
  ! of its span: Gauss's rule along u on each stretch retained within each
  ! cell of the span, and along v, the area element |x_u x x_v|
  subroutine retained_moments(f, zeroth, first, second)
    class(lifting_surface), intent(in)    :: f
    real(dp)              , intent(inout) :: zeroth, first(3), second(3,3)
    type(quadrature_rule) :: rule
    real(dp), allocatable :: knots(:), retained(:,:), jet(:,:), t(:,:)
    integer , allocatable :: global(:)
    real(dp) :: u, v, w, x(3)
    integer  :: beta(3, 1), e, j, q, r, i
    beta  = 0
    rule  = quadrature_rule(CELL_SEGMENT, 4)
    knots = distinct(f % sheet % axis(1) % knot)
    do e = 1, size(knots) - 1
       retained = retained_within(knots(e), knots(e + 1), f % lost)
       do j = 1, size(retained, 2)
          do q = 1, size(rule % weight)
             u = retained(1, j) + (retained(2, j) - retained(1, j)) * rule % point(1, q)
             do r = 1, size(rule % weight)
                v = rule % point(1, r)
                call f % sheet % jets_at([u, v], beta, jet, global, t)
                x = f % sheet % position_at([u, v])
                w = f % areal_density * (retained(2, j) - retained(1, j)) * rule % weight(q) * rule % weight(r) &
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
  end subroutine retained_moments

  ! the moments of every skin and point mass of the aircraft
  subroutine moments(this, zeroth, first, second)
    class(aircraft), intent(in)  :: this
    real(dp)       , intent(out) :: zeroth, first(3), second(3,3)
    integer :: k, i
    zeroth = 0.0_dp
    first  = 0.0_dp
    second = 0.0_dp
    do k = 1, size(this % surfaces)
       if (stretches(this % surfaces(k) % lost) > 0) then
          call retained_moments(this % surfaces(k), zeroth, first, second)
       else
          call skin_moments(this % surfaces(k) % sheet, this % surfaces(k) % areal_density, zeroth, first, second)
       end if
    end do
    call skin_moments(this % body % tube, this % body % areal_density, zeroth, first, second)
    do k = 1, size(this % masses)
       zeroth = zeroth + this % masses(k)
       first  = first + this % masses(k) * this % places(:, k)
       do i = 1, 3
          second(:, i) = second(:, i) + this % masses(k) * this % places(:, k) * this % places(i, k)
       end do
    end do
  end subroutine moments

  ! the aircraft's mass
  real(dp) function mass(this)
    class(aircraft), intent(in) :: this
    real(dp) :: first(3), second(3,3)
    call this % moments(mass, first, second)
  end function mass

  ! its centre of mass
  function centre(this) result(c)
    class(aircraft), intent(in) :: this
    real(dp) :: c(3), m, second(3,3)
    call this % moments(m, c, second)
    c = c / m
  end function centre

  ! its inertia about its centre of mass, (tr S) I - S of the second
  ! moment S about the centre
  function inertia(this) result(j)
    class(aircraft), intent(in) :: this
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
  ! THE STRIPS OF A LIFTING SURFACE: at each Gauss point u along each
  ! cell of the span, the quarter-chord point, the chord vector, the
  ! span tangent dx/du and the weight of the strip along u
  !===================================================================!

  subroutine strips(this, place, chord, tangent, weight, deflected)

    class(lifting_surface), intent(in) :: this
    real(dp), allocatable , intent(out) :: place(:,:), chord(:,:), tangent(:,:), weight(:)
    logical , allocatable , intent(out), optional :: deflected(:)

    type(quadrature_rule) :: rule
    real(dp), allocatable :: jet(:,:), t(:,:), knots(:), retained(:,:), us(:), lengths(:)
    integer , allocatable :: global(:)
    real(dp) :: u, length
    integer :: beta(3, 1), e, q, n, j

    beta  = 0
    rule  = quadrature_rule(CELL_SEGMENT, this % stations)
    knots = distinct(this % sheet % axis(1) % knot)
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
       place(:, n) = this % sheet % position_at([u, 0.25_dp])
       chord(:, n) = this % sheet % position_at([u, 1.0_dp]) - this % sheet % position_at([u, 0.0_dp])
       call this % sheet % jets_at([u, 0.25_dp], beta, jet, global, t)
       tangent(:, n) = t(:, 1)
       weight(n) = lengths(n)
    end do
    if (present(deflected)) then
       allocate(deflected(size(us)))
       do n = 1, size(us)
          deflected(n) = .true.
          if (stretches(this % undeflected) == 0) cycle
          do j = 1, size(this % undeflected, 2)
             if (us(n) > this % undeflected(1, j) .and. us(n) < this % undeflected(2, j)) deflected(n) = .false.
          end do
       end do
    end if

  end subroutine strips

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

  ! the span parameter u at which the quarter-chord line reaches the
  ! place at along its coordinate axis (2 for y, 3 for z), by bisection
  ! along the span, on which that coordinate is monotone
  real(dp) function parameter_at(this, axis, at) result(u)
    class(lifting_surface), intent(in) :: this
    integer , intent(in) :: axis
    real(dp), intent(in) :: at
    real(dp) :: a, b, xa(3), xm(3)
    integer  :: k
    a  = 0.0_dp
    b  = 1.0_dp
    xa = this % sheet % position_at([a, 0.25_dp])
    do k = 1, 60
       u  = (a + b) / 2.0_dp
       xm = this % sheet % position_at([u, 0.25_dp])
       if ((xm(axis) - at) * (xa(axis) - at) > 0.0_dp) then
          a  = u
          xa = xm
       else
          b = u
       end if
    end do
  end function parameter_at

  ! LOSE a stretch of the span between the places from and to along a
  ! coordinate axis: the surface itself, or only its control's
  ! deflection there
  subroutine lose(this, axis, from, to, control_only)
    class(lifting_surface), intent(inout) :: this
    integer , intent(in) :: axis
    real(dp), intent(in) :: from, to
    logical , intent(in) :: control_only
    real(dp) :: u(2)
    u = [this % parameter_at(axis, from), this % parameter_at(axis, to)]
    u = [minval(u), maxval(u)]
    if (control_only) then
       if (.not. allocated(this % undeflected)) allocate(this % undeflected(2, 0))
       this % undeflected = reshape([this % undeflected, u], [2, size(this % undeflected, 2) + 1])
    else
       if (.not. allocated(this % lost)) allocate(this % lost(2, 0))
       this % lost = reshape([this % lost, u], [2, size(this % lost, 2) + 1])
    end if
  end subroutine lose

  ! the share of the span parameter the surface keeps
  real(dp) function remains(this)
    class(lifting_surface), intent(in) :: this
    real(dp), allocatable :: retained(:,:)
    if (stretches(this % lost) == 0) then
       remains = 1.0_dp
       return
    end if
    retained = retained_within(0.0_dp, 1.0_dp, this % lost)
    remains = sum(retained(2, :) - retained(1, :))
  end function remains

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

  ! the area of a lifting surface, the integral of |c x s| along u
  real(dp) function area(this)
    class(lifting_surface), intent(in) :: this
    real(dp), allocatable :: place(:,:), chord(:,:), tangent(:,:), weight(:)
    integer :: k
    call this % strips(place, chord, tangent, weight)
    area = 0.0_dp
    do k = 1, size(weight)
       area = area + weight(k) * norm2(cross(tangent(:, k), chord(:, k)))
    end do
  end function area

  ! its span, the integral of |s| along u
  real(dp) function span(this)
    class(lifting_surface), intent(in) :: this
    real(dp), allocatable :: place(:,:), chord(:,:), tangent(:,:), weight(:)
    integer :: k
    call this % strips(place, chord, tangent, weight)
    span = 0.0_dp
    do k = 1, size(weight)
       span = span + weight(k) * norm2(tangent(:, k))
    end do
  end function span

  ! its lift slope, a_0 / (1 + a_0 / (pi A)), A = b^2 / S
  real(dp) function lift_slope(this)
    class(lifting_surface), intent(in) :: this
    lift_slope = this % section_slope / (1.0_dp + this % section_slope / (pi * this % span()**2 / this % area()))
  end function lift_slope

  !===================================================================!
  ! THE LOAD OF THE AIR AND OF THE ENGINE on the aircraft, in its body's
  ! axes, about its centre of mass c_m: of its airspeed V and its rate
  ! of turning omega in the body's axes, in the air's density rho, by
  ! the controls - the deflections of the elevator, the ailerons and the
  ! rudder, and the thrust - fields of time. V and omega are unknowns of
  ! their own, tied to the body's coordinates by laws the program
  ! states, so that the load reads six leaves and not the body's
  ! rotation at every strip.
  !===================================================================!

  function load(this, cm, airspeed, turning, rho, controls) result(q)

    class(aircraft)       , intent(in) :: this
    real(dp)              , intent(in) :: cm(3), rho
    type(continuous_field), intent(in) :: airspeed(3), turning(3), controls(4)
    type(body_load) :: q

    type(continuous_field) :: v(3), along, vp(3), speed, normal, c_l, df(3), lifted(3), arm(3)
    real(dp), allocatable  :: place(:,:), chord(:,:), tangent(:,:), weight(:)
    logical , allocatable  :: deflected(:)
    real(dp) :: r(3), s(3), n(3), c, a, induced, side
    integer  :: k, i, j

    ! the fuselage's drag at the centre of mass, and the thrust along the
    ! engine's axis at its place
    speed = sqrt(airspeed(1) * airspeed(1) + airspeed(2) * airspeed(2) + airspeed(3) * airspeed(3))
    do i = 1, 3
       q % force(i) = (-rho / 2.0_dp * this % body % drag_area) * speed * airspeed(i) &
            &       + this % engine_axis(i) * controls(4)
    end do
    q % moment = crossed_fields(this % engine_place - cm, this % engine_axis, controls(4))

    ! the strips of each lifting surface
    do k = 1, size(this % surfaces)
       associate (f => this % surfaces(k))
         call f % strips(place, chord, tangent, weight, deflected)
         a       = f % lift_slope()
         induced = 1.0_dp / (pi * f % oswald * f % span()**2 / f % area())
         do j = 1, size(weight)

            ! the strip's geometry about the centre of mass
            r = place(:, j) - cm
            s = tangent(:, j)
            c = norm2(chord(:, j))
            n = cross(s, chord(:, j))
            n = n / norm2(n)

            ! its velocity V + omega x r, the part normal to the span and
            ! its speed
            v = fields_cross(turning, r)
            do i = 1, 3
               v(i) = airspeed(i) + v(i)
            end do
            along = (s(1) * v(1) + s(2) * v(2) + s(3) * v(3)) / dot_product(s, s)
            do i = 1, 3
               vp(i) = v(i) - s(i) * along
            end do
            speed = sqrt(vp(1) * vp(1) + vp(2) * vp(2) + vp(3) * vp(3))

            ! its lift coefficient, of the angle of attack, the zero-lift
            ! angle and the control's deflection
            normal = n(1) * vp(1) + n(2) * vp(2) + n(3) * vp(3)
            c_l    = (-a) * normal / speed + a * f % zero_lift_angle
            if (f % control /= CONTROL_NONE .and. deflected(j)) then
               side = 1.0_dp
               if (f % control == CONTROL_AILERON) side = sign(1.0_dp, place(2, j))
               c_l = c_l + (a * f % effectiveness * side) * controls(f % control)
            end if

            ! its lift, normal to v_p and to the span, and its drag
            ! against v_p, times the strip's span
            lifted = fields_cross_real(vp, s / norm2(s))
            do i = 1, 3
               df(i) = (rho / 2.0_dp * c * weight(j) * norm2(s)) * speed &
                    & * (c_l * lifted(i) - (f % profile_drag + induced * c_l * c_l) * vp(i))
            end do
            arm = crossed_fields_by(r, df)
            do i = 1, 3
               q % force(i)  = q % force(i) + df(i)
               q % moment(i) = q % moment(i) + arm(i)
            end do
         end do
       end associate
    end do

  end function load

  !===================================================================!
  ! Cross products of numbers and fields
  !===================================================================!

  pure function cross(a, b) result(c)
    real(dp), intent(in) :: a(3), b(3)
    real(dp) :: c(3)
    c = [a(2) * b(3) - a(3) * b(2), a(3) * b(1) - a(1) * b(3), a(1) * b(2) - a(2) * b(1)]
  end function cross

  ! a x b of two fields of vectors
  function fields_cross(a, r) result(c)
    type(continuous_field), intent(in) :: a(3)
    real(dp)              , intent(in) :: r(3)
    type(continuous_field) :: c(3)
    c(1) = r(3) * a(2) - r(2) * a(3)
    c(2) = r(1) * a(3) - r(3) * a(1)
    c(3) = r(2) * a(1) - r(1) * a(2)
  end function fields_cross

  ! a x b of a field of vectors a and a vector b
  function fields_cross_real(a, b) result(c)
    type(continuous_field), intent(in) :: a(3)
    real(dp)              , intent(in) :: b(3)
    type(continuous_field) :: c(3)
    c(1) = b(3) * a(2) - b(2) * a(3)
    c(2) = b(1) * a(3) - b(3) * a(1)
    c(3) = b(2) * a(1) - b(1) * a(2)
  end function fields_cross_real

  ! r x f of a vector r and a field of vectors f
  function crossed_fields_by(r, f) result(c)
    real(dp)              , intent(in) :: r(3)
    type(continuous_field), intent(in) :: f(3)
    type(continuous_field) :: c(3)
    c(1) = r(2) * f(3) - r(3) * f(2)
    c(2) = r(3) * f(1) - r(1) * f(3)
    c(3) = r(1) * f(2) - r(2) * f(1)
  end function crossed_fields_by

  ! (r x e) times a field t
  function crossed_fields(r, e, t) result(c)
    real(dp)              , intent(in) :: r(3), e(3)
    type(continuous_field), intent(in) :: t
    type(continuous_field) :: c(3)
    real(dp) :: x(3)
    integer :: i
    x = cross(r, e)
    do i = 1, 3
       c(i) = x(i) * t
    end do
  end function crossed_fields

end module fixed_wing_aircraft
