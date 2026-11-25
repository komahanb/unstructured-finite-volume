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
  use rigid_vehicle              , only : vehicle, body_load, skin, sheet

  implicit none

  private
  public :: lifting_surface, fuselage, aircraft, control_part
  public :: CONTROL_NONE, CONTROL_ELEVATOR, CONTROL_AILERON, CONTROL_RUDDER

  real(dp), parameter :: pi = acos(-1.0_dp)

  ! the control that deflects a lifting surface
  integer, parameter :: CONTROL_NONE = 0, CONTROL_ELEVATOR = 1, CONTROL_AILERON = 2, CONTROL_RUDDER = 3

  ! a lifting surface, a sheet of u along the span and v from the
  ! leading edge to the trailing edge, beside its patch, its skin's areal
  ! density, its strips and the stretches of its span lost: its name;
  ! its sections' lift slope, zero-lift angle and profile drag; Oswald's
  ! factor; the control that deflects it and that control's
  ! effectiveness; and the stretches where the control no longer
  ! deflects it, each an interval of u a column
  type, extends(sheet) :: lifting_surface
     character(len=:), allocatable :: name
     real(dp) :: section_slope   = 2.0_dp * acos(-1.0_dp)
     real(dp) :: zero_lift_angle = 0.0_dp
     real(dp) :: profile_drag    = 0.01_dp
     real(dp) :: oswald          = 0.8_dp
     integer  :: control         = CONTROL_NONE
     real(dp) :: effectiveness   = 0.0_dp
     real(dp), allocatable :: undeflected(:,:)
   contains
     procedure :: lose
     procedure :: lift_slope
     procedure :: hinge_fraction
     procedure :: flap_loading
     procedure, private, non_overridable :: deflected
  end type lifting_surface

  ! the fuselage, a skin of u along its length and v around it: its
  ! drag area C_D A
  type, extends(skin) :: fuselage
     real(dp) :: drag_area = 0.0_dp
  end type fuselage

  ! the aircraft, a vehicle: its lifting surfaces and its fuselage,
  ! beside the point masses and the engine of every vehicle
  type, extends(vehicle) :: aircraft
     type(lifting_surface), allocatable :: surfaces(:)
     type(fuselage) :: body
   contains
     procedure :: add_skins => aircraft_skins
     procedure :: load
     procedure :: lose      => aircraft_loses
     procedure :: control_parts
     procedure :: airframe
     procedure :: flap_shares
     procedure, private :: flow_past
  end type aircraft

  ! A CONTROL SURFACE AS A PART of its own (RIGID_PARTS): the aft stretch
  ! of its lifting surface behind the hinge, v from 1 - E to the trailing
  ! edge, over the span its control deflects, and for the ailerons each
  ! side of the root apart. E is the hinge chord fraction of the
  ! control's effectiveness tau by thin-airfoil theory,
  !
  !      tau = 1 - (theta_f - sin theta_f) / pi,   cos theta_f = 2 E - 1,
  !
  ! so that the part is the flap the effectiveness already states. Its
  ! skin is its surface's. Its hinge is the straight line through the
  ! points at v = 1 - E at the two ends of its span, its axis along
  ! -dx/du, so that a positive deflection turns the trailing edge
  ! against the surface's normal, the side the lift of a positive
  ! deflection is on. It is named by its surface, and by its side for
  ! an aileron; side is the sign its deflection takes of the control's,
  ! as the load reads it.
  ! the air past a strip: its velocity normal to the span, its speed and
  ! its component along the strip's normal
  type :: strip_flow
     type(continuous_field) :: vp(3), speed, normal
  end type strip_flow

  type :: control_part
     character(len=:), allocatable :: name
     integer  :: control = CONTROL_NONE
     real(dp) :: side = 1.0_dp
     real(dp) :: mass = 0.0_dp, centre(3) = 0.0_dp, inertia(3,3) = 0.0_dp
     real(dp) :: zeroth = 0.0_dp, first(3) = 0.0_dp, second(3,3) = 0.0_dp
     real(dp) :: hinge(3) = 0.0_dp, axis(3) = 0.0_dp
  end type control_part

contains

  ! the moments of the aircraft's skins, its lifting surfaces' and its
  ! fuselage's, added to those given
  subroutine aircraft_skins(this, zeroth, first, second)
    class(aircraft), intent(in)    :: this
    real(dp)       , intent(inout) :: zeroth, first(3), second(3,3)
    integer :: k
    do k = 1, size(this % surfaces)
       call this % surfaces(k) % add_moments(zeroth, first, second)
    end do
    call this % body % add_moments(zeroth, first, second)
  end subroutine aircraft_skins

  ! LOSE a stretch of the span between the places from and to along a
  ! coordinate axis: the surface itself, or only its control's
  ! deflection there
  subroutine lose(this, axis, from, to, control_only)
    class(lifting_surface), intent(inout) :: this
    integer , intent(in) :: axis
    real(dp), intent(in) :: from, to
    logical , intent(in) :: control_only
    real(dp) :: u(2)
    if (control_only) then
       u = [this % parameter_at(axis, from), this % parameter_at(axis, to)]
       u = [minval(u), maxval(u)]
       if (.not. allocated(this % undeflected)) allocate(this % undeflected(2, 0))
       this % undeflected = reshape([this % undeflected, u], [2, size(this % undeflected, 2) + 1])
    else
       call this % lose_stretch(axis, from, to)
    end if
  end subroutine lose

  ! whether the control deflects the surface at each span parameter u of
  ! a list: everywhere but in the stretches where it no longer does
  function deflected(this, us) result(on)
    class(lifting_surface), intent(in) :: this
    real(dp)              , intent(in) :: us(:)
    logical :: on(size(us))
    integer :: n, j
    do n = 1, size(us)
       on(n) = .true.
       if (.not. allocated(this % undeflected)) cycle
       do j = 1, size(this % undeflected, 2)
          if (us(n) > this % undeflected(1, j) .and. us(n) < this % undeflected(2, j)) on(n) = .false.
       end do
    end do
  end function deflected

  ! the hinge chord fraction E of its control's effectiveness tau, by
  ! thin-airfoil theory, tau = 1 - (theta_f - sin theta_f)/pi with
  ! cos theta_f = 2 E - 1, rising in E from 0 to 1: solved by bisection
  real(dp) function hinge_fraction(this)
    class(lifting_surface), intent(in) :: this
    real(dp) :: lo, hi, theta
    integer  :: k
    if (this % effectiveness <= 0.0_dp .or. this % effectiveness >= 1.0_dp) error stop 'fixed_wing_aircraft: &
         &a control surface of its own needs an effectiveness between 0 and 1, the flap a part of the chord'
    lo = 0.0_dp
    hi = 1.0_dp
    do k = 1, 60
       hinge_fraction = 0.5_dp * (lo + hi)
       theta = acos(2.0_dp * hinge_fraction - 1.0_dp)
       if (1.0_dp - (theta - sin(theta)) / pi < this % effectiveness) then
          lo = hinge_fraction
       else
          hi = hinge_fraction
       end if
    end do
  end function hinge_fraction

  ! the flap's share of the section's lift by thin-airfoil theory, its
  ! hinge at x_h = 1 - E, cos theta_h = 2 E - 1. The loading of the
  ! angle of attack, 4 alpha cot(theta/2), puts the share
  ! f_a = (pi - theta_h - sin theta_h)/pi on the flap at its centre x_a;
  ! the loading of the deflection delta,
  !
  !    (4 delta / pi) [(pi - theta_h) cot(theta/2)
  !                    + ln |sin((theta + theta_h)/2) / sin((theta - theta_h)/2)|],
  !
  ! whose whole is 2 pi tau delta, puts the share f_d on it at x_d,
  ! integrated by the midpoint rule in t, theta = theta_h + (pi -
  ! theta_h) t^2, which clears the logarithm at the hinge
  subroutine flap_loading(this, f_a, x_a, f_d, x_d)
    class(lifting_surface), intent(in)  :: this
    real(dp)              , intent(out) :: f_a, x_a, f_d, x_d
    integer, parameter :: n = 20000
    real(dp) :: e, theta_h, tau, t, theta, d_theta, loading, dx, lift, moment
    integer  :: k
    e       = this % hinge_fraction()
    theta_h = acos(2.0_dp * e - 1.0_dp)
    tau     = 1.0_dp - (theta_h - sin(theta_h)) / pi
    f_a = (pi - theta_h - sin(theta_h)) / pi
    x_a = ((pi - theta_h) / 4.0_dp + sin(2.0_dp * theta_h) / 8.0_dp) / (pi - theta_h - sin(theta_h))
    lift   = 0.0_dp
    moment = 0.0_dp
    do k = 1, n
       t       = (k - 0.5_dp) / n
       theta   = theta_h + (pi - theta_h) * t * t
       d_theta = 2.0_dp * (pi - theta_h) * t / n
       loading = (4.0_dp / pi) * ((pi - theta_h) / tan(0.5_dp * theta) &
            &  + log(abs(sin(0.5_dp * (theta + theta_h)) / sin(0.5_dp * (theta - theta_h)))))
       dx      = 0.5_dp * sin(theta) * d_theta
       lift    = lift + loading * dx
       moment  = moment + loading * 0.5_dp * (1.0_dp - cos(theta)) * dx
    end do
    f_d = lift / (2.0_dp * pi * tau)
    x_d = moment / lift
  end subroutine flap_loading

  ! its lift slope, a_0 / (1 + a_0 / (pi A)), A = b^2 / S
  real(dp) function lift_slope(this)
    class(lifting_surface), intent(in) :: this
    lift_slope = this % section_slope / (1.0_dp + this % section_slope / (pi * this % span()**2 / this % area()))
  end function lift_slope

  !===================================================================!
  ! THE LOAD OF THE AIR AND OF THE ENGINE on the aircraft, in its body's
  ! axes, about its centre of mass c_m: of its airspeed V and its rate
  ! of turning omega in the body's axes, in the air's density rho times
  ! the density ratio where one is given, by the controls - the
  ! deflections of the elevator, the ailerons and the rudder, and the
  ! thrust - fields of time. V and omega are unknowns of their own, tied
  ! to the body's coordinates by laws the program states, so that the
  ! load reads six leaves and not the body's rotation at every strip.
  !===================================================================!

  function load(this, cm, airspeed, turning, density, controls, density_ratio) result(q)

    class(aircraft)       , intent(in)           :: this
    real(dp)              , intent(in)           :: cm(3), density
    type(continuous_field), intent(in)           :: airspeed(3), turning(3), controls(:)
    type(continuous_field), intent(in), optional :: density_ratio
    type(body_load) :: q

    type(continuous_field) :: vp(3), speed, normal, c_l, df(3), lifted(3), arm(3)
    type(strip_flow)       :: flow
    real(dp), allocatable  :: place(:,:), chord(:,:), tangent(:,:), weight(:), us(:)
    logical , allocatable  :: deflected(:)
    real(dp) :: r(3), s(3), c, a, induced, side, rho
    integer  :: k, i, j

    ! the fuselage's drag at the centre of mass, and the thrust along the
    ! engine's axis at its place
    rho   = density
    speed = sqrt(airspeed(1) * airspeed(1) + airspeed(2) * airspeed(2) + airspeed(3) * airspeed(3))
    do i = 1, 3
       if (present(density_ratio)) then
          q % force(i) = (-rho / 2.0_dp * this % body % drag_area) * density_ratio * speed * airspeed(i) &
               &       + this % engine_axis(i) * controls(4)
       else
          q % force(i) = (-rho / 2.0_dp * this % body % drag_area) * speed * airspeed(i) &
               &       + this % engine_axis(i) * controls(4)
       end if
    end do
    q % moment = this % thrust_moment(cm, controls(4))

    ! the strips of each lifting surface
    do k = 1, size(this % surfaces)
       associate (f => this % surfaces(k))
         ! an aileron's surface split at the root, where the deflection
         ! changes sign
         if (f % control == CONTROL_AILERON) then
            call f % strips(0.25_dp, place, chord, tangent, weight, us, breaks=[f % parameter_at(2, 0.0_dp)])
         else
            call f % strips(0.25_dp, place, chord, tangent, weight, us)
         end if
         deflected = f % deflected(us)
         a       = f % lift_slope()
         induced = 1.0_dp / (pi * f % oswald * f % span()**2 / f % area())
         do j = 1, size(weight)

            ! the strip's geometry about the centre of mass, and the air
            ! past it
            r = place(:, j) - cm
            s = tangent(:, j)
            c = norm2(chord(:, j))
            flow   = this % flow_past(r, s, chord(:, j), airspeed, turning)
            vp     = flow % vp
            speed  = flow % speed
            normal = flow % normal

            ! its lift coefficient, of the angle of attack, the zero-lift
            ! angle and the control's deflection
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
               if (present(density_ratio)) df(i) = density_ratio * df(i)
            end do
            arm = this % moment_of(df, at=r)
            do i = 1, 3
               q % force(i)  = q % force(i) + df(i)
               q % moment(i) = q % moment(i) + arm(i)
            end do
         end do
       end associate
    end do

  end function load

  ! the air past a strip at r from the centre of mass, of span tangent s
  ! and chord vector ch: its velocity V + omega x r, the part v_p normal
  ! to the span, its speed and its component along the strip's normal
  ! n = s x ch / |s x ch|
  function flow_past(this, r, s, ch, airspeed, turning) result(flow)
    class(aircraft)       , intent(in) :: this
    real(dp)              , intent(in) :: r(3), s(3), ch(3)
    type(continuous_field), intent(in) :: airspeed(3), turning(3)
    type(strip_flow) :: flow
    type(continuous_field) :: v(3), along
    real(dp) :: n(3)
    integer  :: i
    n = cross(s, ch)
    n = n / norm2(n)
    v = this % velocity_at(r, airspeed, turning)
    along = (s(1) * v(1) + s(2) * v(2) + s(3) * v(3)) / dot_product(s, s)
    do i = 1, 3
       flow % vp(i) = v(i) - s(i) * along
    end do
    flow % speed  = sqrt(flow % vp(1) * flow % vp(1) + flow % vp(2) * flow % vp(2) + flow % vp(3) * flow % vp(3))
    flow % normal = n(1) * flow % vp(1) + n(2) * flow % vp(2) + n(3) * flow % vp(3)
  end function flow_past

  !===================================================================!
  ! THE FLAPS' SHARE OF THE LOAD (RIGID_PARTS): of each strip a control
  ! deflects, the lift its flap bears, aft of the hinge, by thin-airfoil
  ! theory (lifting_surface % flap_loading): the share f_a of the lift
  ! of the angle of attack and of the zero-lift angle at its centre of
  ! pressure x_a, and the share f_d of the lift of the deflection at
  ! x_d, both chord fractions from the leading edge. Each part's share
  ! is a force F in the aircraft's axes and its moment N about the
  ! part's hinge, at the reference configuration's points; the load of
  ! one body is the sum of the airframe's and the parts', so that the
  ! airframe bears the load less F and less the moment of F at those
  ! points. The drag of a strip remains the airframe's. The strips are
  ! the load's, an aileron's surface split at the root, and an aileron
  ! takes those of its own side.
  !===================================================================!

  function flap_shares(this, cm, airspeed, turning, density, controls, parts) result(shares)

    class(aircraft)       , intent(in) :: this
    real(dp)              , intent(in) :: cm(3), density
    type(continuous_field), intent(in) :: airspeed(3), turning(3), controls(:)
    class(control_part)   , intent(in) :: parts(:)
    type(body_load) :: shares(size(parts))

    type(lifting_surface)  :: f
    type(continuous_field) :: lift_of_angle, lift_of_deflection, lifted(3), share(3), arm(3)
    type(strip_flow)       :: flow
    real(dp), allocatable  :: place(:,:), chord(:,:), tangent(:,:), weight(:), us(:)
    logical , allocatable  :: deflected(:)
    real(dp) :: s(3), c, a, f_a, x_a, f_d, x_d, scale
    integer  :: k, i, j, m

    do m = 1, size(parts)
       do i = 1, 3
          shares(m) % force(i)  = 0.0_dp * controls(4)
          shares(m) % moment(i) = 0.0_dp * controls(4)
       end do
       ! the part's surface, its strips those of the load, an aileron's
       ! split at the root, and of an aileron the strips of its own side
       do k = 1, size(this % surfaces)
          if (this % surfaces(k) % control == parts(m) % control) exit
       end do
       if (k > size(this % surfaces)) error stop 'fixed_wing_aircraft: a control part of no surface'
       f = this % surfaces(k)
       if (f % control == CONTROL_AILERON) then
          call f % strips(0.25_dp, place, chord, tangent, weight, us, breaks=[f % parameter_at(2, 0.0_dp)])
       else
          call f % strips(0.25_dp, place, chord, tangent, weight, us)
       end if
       call f % flap_loading(f_a, x_a, f_d, x_d)
       deflected = f % deflected(us)
       a = f % lift_slope()
       do j = 1, size(weight)
          if (.not. deflected(j)) cycle
          if (f % control == CONTROL_AILERON .and. sign(1.0_dp, place(2, j)) /= parts(m) % side) cycle
          s = tangent(:, j)
          c = norm2(chord(:, j))
          flow = this % flow_past(place(:, j) - cm, s, chord(:, j), airspeed, turning)
          lifted = fields_cross_real(flow % vp, s / norm2(s))
          scale  = density / 2.0_dp * c * weight(j) * norm2(s)
          ! the flap's lift of the angle of attack at x_a, of the
          ! deflection at x_d
          lift_of_angle      = (scale * f_a) * flow % speed * ((-a) * flow % normal / flow % speed &
               &                                              + a * f % zero_lift_angle)
          lift_of_deflection = (scale * f_d * a * f % effectiveness * parts(m) % side) * flow % speed &
               &             * controls(f % control)
          do i = 1, 3
             share(i) = lift_of_angle * lifted(i)
          end do
          arm = this % moment_of(share, at=place(:, j) + (x_a - 0.25_dp) * chord(:, j) - parts(m) % hinge)
          do i = 1, 3
             shares(m) % force(i)  = shares(m) % force(i) + share(i)
             shares(m) % moment(i) = shares(m) % moment(i) + arm(i)
             share(i) = lift_of_deflection * lifted(i)
          end do
          arm = this % moment_of(share, at=place(:, j) + (x_d - 0.25_dp) * chord(:, j) - parts(m) % hinge)
          do i = 1, 3
             shares(m) % force(i)  = shares(m) % force(i) + share(i)
             shares(m) % moment(i) = shares(m) % moment(i) + arm(i)
          end do
       end do
    end do

  end function flap_shares

  !===================================================================!
  ! THE CONTROL PARTS of the aircraft, a control surface of its own each
  ! (control_part): the elevator, the rudder and the two ailerons, each
  ! with its moments, its mass, centre and inertia about its centre, and
  ! its hinge
  !===================================================================!

  function control_parts(this) result(parts)

    class(aircraft), intent(in) :: this
    type(control_part), allocatable :: parts(:)

    type(control_part) :: p
    real(dp) :: e, root, ends(2,2), p0(3), p1(3)
    integer  :: k, j, n

    allocate(parts(0))
    do k = 1, size(this % surfaces)
       associate (f => this % surfaces(k))
         if (f % control == CONTROL_NONE) cycle
         e = f % hinge_fraction()
         if (f % control == CONTROL_AILERON) then
            root = f % parameter_at(2, 0.0_dp)
            ends(:, 1) = [0.0_dp, root]
            ends(:, 2) = [root, 1.0_dp]
            n = 2
         else
            ends(:, 1) = [0.0_dp, 1.0_dp]
            n = 1
         end if
         do j = 1, n
            p = control_part()
            p % control = f % control
            call f % part_moments(ends(1, j), ends(2, j), 1.0_dp - e, p % zeroth, p % first, p % second)
            p % mass   = p % zeroth
            p % centre = p % first / p % mass
            p % inertia = central_inertia(p % mass, p % centre, p % second)
            p0 = f % patch % position_at([ends(1, j), 1.0_dp - e])
            p1 = f % patch % position_at([ends(2, j), 1.0_dp - e])
            p % hinge = 0.5_dp * (p0 + p1)
            p % axis  = -(p1 - p0) / norm2(p1 - p0)
            p % name  = f % name // '_flap'
            if (f % control == CONTROL_AILERON) then
               p % side = sign(1.0_dp, p % centre(2))
               p % name = merge('port_aileron     ', 'starboard_aileron', p % side > 0.0_dp)
               p % name = trim(p % name)
            end if
            parts = [parts, p]
         end do
       end associate
    end do

  end function control_parts

  ! the airframe, the aircraft less its control parts: its mass, its
  ! centre of mass and its inertia about it
  subroutine airframe(this, parts, mass, centre, inertia)
    class(aircraft)   , intent(in)  :: this
    type(control_part), intent(in)  :: parts(:)
    real(dp)          , intent(out) :: mass, centre(3), inertia(3,3)
    real(dp) :: first(3), second(3,3)
    integer  :: j
    call this % moments(mass, first, second)
    do j = 1, size(parts)
       mass   = mass - parts(j) % zeroth
       first  = first - parts(j) % first
       second = second - parts(j) % second
    end do
    centre  = first / mass
    inertia = central_inertia(mass, centre, second)
  end subroutine airframe

  ! the inertia about the centre c of a mass m of second moment S about
  ! the origin: (tr S_c) I - S_c, S_c = S - m c c^T
  pure function central_inertia(m, c, second) result(j)
    real(dp), intent(in) :: m, c(3), second(3,3)
    real(dp) :: j(3,3), s(3,3)
    integer  :: i
    do i = 1, 3
       s(:, i) = second(:, i) - m * c * c(i)
    end do
    j = -s
    do i = 1, 3
       j(i, i) = j(i, i) + (s(1, 1) + s(2, 2) + s(3, 3))
    end do
  end function central_inertia

  !===================================================================!
  ! THE INCIDENT that befalls the aircraft: it loses the stretch of a
  ! lifting surface between two places along its span, y for the wing
  ! and the tailplane and z for the fin, or a control loses that stretch
  ! of the surface it deflects. A surface that keeps nothing leaves the
  ! aircraft.
  !===================================================================!

  subroutine aircraft_loses(this, part, from, to)
    class(aircraft) , intent(inout) :: this
    character(len=*), intent(in)    :: part
    real(dp)        , intent(in)    :: from, to
    integer :: k, j, axis
    logical :: control_only, retained(size(this % surfaces))
    type(lifting_surface), allocatable :: next(:)
    axis = 2
    if (part == 'fin' .or. part == 'rudder') axis = 3
    control_only = part == 'aileron' .or. part == 'elevator' .or. part == 'rudder'
    do k = 1, size(this % surfaces)
       associate (f => this % surfaces(k))
         if (part == f % name .or. (part == 'aileron' .and. f % control == CONTROL_AILERON) &
              & .or. (part == 'elevator' .and. f % control == CONTROL_ELEVATOR) &
              & .or. (part == 'rudder' .and. f % control == CONTROL_RUDDER)) call f % lose(axis, from, to, control_only)
       end associate
       retained(k) = this % surfaces(k) % remains() > 1.0e-9_dp
    end do
    ! the surfaces retained, copied one by one: pack loses the length of
    ! a deferred-length component
    allocate(next(count(retained)))
    j = 0
    do k = 1, size(this % surfaces)
       if (.not. retained(k)) cycle
       j = j + 1
       next(j) = this % surfaces(k)
       next(j) % name = this % surfaces(k) % name
    end do
    call move_alloc(next, this % surfaces)
  end subroutine aircraft_loses

  !===================================================================!
  ! Cross products of numbers, and of a field and a number
  !===================================================================!

  pure function cross(a, b) result(c)
    real(dp), intent(in) :: a(3), b(3)
    real(dp) :: c(3)
    c = [a(2) * b(3) - a(3) * b(2), a(3) * b(1) - a(1) * b(3), a(1) * b(2) - a(2) * b(1)]
  end function cross

  ! a x b of a field of vectors a and a vector b
  function fields_cross_real(a, b) result(c)
    type(continuous_field), intent(in) :: a(3)
    real(dp)              , intent(in) :: b(3)
    type(continuous_field) :: c(3)
    c(1) = b(3) * a(2) - b(2) * a(3)
    c(2) = b(1) * a(3) - b(3) * a(1)
    c(3) = b(2) * a(1) - b(1) * a(2)
  end function fields_cross_real

end module fixed_wing_aircraft
