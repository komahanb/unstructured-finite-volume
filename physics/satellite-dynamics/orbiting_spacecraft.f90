!=====================================================================!
! A SPACECRAFT IN ORBIT whose geometry is NURBS, the mirror of the
! fixed-wing aircraft: a vehicle (rigid_vehicle) whose bus and solar
! panels are patches of operation_spline, so that its mass, its centre
! of mass, its inertia and the drag of the thin air on it are integrals
! over those patches. Moving a control point moves the orbit and the
! attitude.
!
! THE BUS is a closed tube, u along its length and v around it, each
! section a NURBS circle, as the aircraft's fuselage: a skin of an
! areal density, with a drag area C_D A at the centre of mass.
!
! A SOLAR PANEL is a sheet, u along its span from its root at the bus
! to its tip and v across its width, of degree 1 across. Its skin has
! an areal density, and it may lose a stretch of its span, as a
! lifting surface may.
!
! The spacecraft's axes are its body's. Its point masses are its
! components; its engine is its thruster, a place and an axis.
!
! THE LOAD OF THE AIR AND OF THE CONTROLS, in the body's axes about the
! centre of mass. The air at an orbit's height is so thin that its
! molecules strike the spacecraft without striking one another: a
! strip of a panel at the chord parameter 1/2, its chord c, its span
! tangent s and its normal n = s x c / |s x c|, moving at v = V + omega
! x r, meets the molecules that its area projected across v sweeps,
!
!      dF = -rho sigma / 2 C_D |n . v| v dA,   dA = |c x s| du,
!
! the drag of a flat plate in free-molecular flow, against v, of the
! drag coefficient C_D, about 2.2. Its derivative in v is that of the
! integral, so the damping of the attitude by the air is stated nowhere
! apart. |n . v| is sqrt((n . v)^2 + e^2), e a speed small beside the
! orbit's, so that a panel edge-on to the flow has a derivative. The
! bus's drag is -rho sigma / 2 C_D A |V| V at the centre of mass. rho
! is the density at a reference height and sigma, the density ratio,
! a field of the height that the program states; absent, sigma is one.
!
! THE CONTROLS are three torques about the body's axes, of torquers
! that act on the spacecraft from outside it, such as magnetic
! torquers or pairs of thrusters, and the thrust of its thruster along
! its axis at its place. A reaction wheel is no torquer: it exchanges
! angular momentum with the body and changes none of the whole's, and
! it is a body of its own on a joint, not a load.
!
! A REACTION WHEEL is a disc about an axis of the body's, at a place,
! of a mass, an axial and a transverse moment of inertia, spun by its
! motor. A wheel symmetric about its axis enters the bus's motion only
! through its angular momentum about that axis, h = I_a (e . omega_w),
! and its transverse moment: the angular momentum of the bus and the
! wheel is (J_bus + J_wheel,transverse) omega + h e, and the motor's
! torque is dh/dt. So its EQUIVALENT WHEEL, of the axial moment k I_a
! and of the spin about its axis h / (k I_a), moves the bus exactly as
! it does, k the wheel's scale: the march then follows a spin k times
! slower, its steps those of the bus. Its spin relative to the bus is
! h / I_a - e . omega_bus, and the energy of its spin h^2 / (2 I_a); in
! the planet's gravity it is attracted as the wheel itself.
!
! AN INCIDENT: the spacecraft loses the stretch of a solar panel
! between two places along its span, a panel that keeps nothing
! leaving it; a control fails, a torquer or the thruster, which then
! acts no more, or sticks on, at the amplitude of its pulse; or a
! wheel's motor fails, the wheel then spinning free.
!
! Gravity is no load here. It has a potential, and the program states
! it in the Lagrangian.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module orbiting_spacecraft

  use util_precision , only : dp
  use operation_field, only : continuous_field, sqrt, operator(+), operator(-), operator(*), operator(/)
  use rigid_vehicle  , only : vehicle, body_load, skin, sheet, ONE_BODY

  implicit none

  private
  public :: solar_panel, cylindrical_bus, reaction_wheel, spacecraft
  public :: CONTROL_TORQUE_X, CONTROL_TORQUE_Y, CONTROL_TORQUE_Z, CONTROL_THRUST

  ! the controls: the torques about the body's x, y and z, and the thrust
  integer, parameter :: CONTROL_TORQUE_X = 1, CONTROL_TORQUE_Y = 2, CONTROL_TORQUE_Z = 3, CONTROL_THRUST = 4
  character(len=*), parameter :: control_names(4) = [character(len=8) :: 'torque_x', 'torque_y', 'torque_z', 'thruster']

  ! a solar panel, a sheet of u along its span from root to tip and v
  ! across its width: its name, its drag coefficient, and the speed e
  ! that smooths |n . v| edge-on
  type, extends(sheet) :: solar_panel
     character(len=:), allocatable :: name
     real(dp) :: drag_coefficient = 2.2_dp
     real(dp) :: edge_speed       = 1.0_dp
  end type solar_panel

  ! the bus, a skin of u along its length and v around it: its drag
  ! area C_D A
  type, extends(skin) :: cylindrical_bus
     real(dp) :: drag_area = 0.0_dp
  end type cylindrical_bus

  ! a reaction wheel: its name, its axis and its place in the body's
  ! axes, its mass, its axial and transverse moments of inertia, its
  ! scale k, and whether its motor has failed
  type :: reaction_wheel
     character(len=:), allocatable :: name
     real(dp) :: axis(3) = [1.0_dp, 0.0_dp, 0.0_dp], place(3) = 0.0_dp
     real(dp) :: mass = 0.0_dp, axial = 0.0_dp, transverse = 0.0_dp, scale = 1.0_dp
     logical  :: failed = .false.
   contains
     procedure :: inertia => wheel_inertia
     procedure :: spread  => wheel_spread
     procedure :: add_moments => wheel_add_moments
     procedure, private :: moments => wheel_moments
  end type reaction_wheel

  ! the spacecraft, a vehicle: its solar panels and its bus, beside the
  ! point masses and the engine of every vehicle; its reaction wheels,
  ! bodies of their own on its joints; and which of its four controls
  ! have failed and which stick on
  type, extends(vehicle) :: spacecraft
     type(solar_panel), allocatable :: panels(:)
     type(cylindrical_bus) :: bus
     type(reaction_wheel), allocatable :: wheels(:)
     logical :: failed(4) = .false., stuck(4) = .false.
   contains
     procedure :: add_skins => spacecraft_skins
     procedure :: load
     procedure :: lose      => spacecraft_loses
  end type spacecraft

contains

  ! the moments of the spacecraft's skins, its panels' and its bus's,
  ! added to those given
  subroutine spacecraft_skins(this, zeroth, first, second)
    class(spacecraft), intent(in)    :: this
    real(dp)         , intent(inout) :: zeroth, first(3), second(3,3)
    integer :: k
    do k = 1, size(this % panels)
       call this % panels(k) % add_moments(zeroth, first, second)
    end do
    call this % bus % add_moments(zeroth, first, second)
    ! one body (tier I): each wheel's mass at its place, and its second
    ! moment about its centre less its axial moment, which its angular
    ! momentum about its axis, a load, accounts for
    if (this % bodies == ONE_BODY .and. allocated(this % wheels)) then
       do k = 1, size(this % wheels)
          call this % wheels(k) % add_moments(zeroth, first, second)
       end do
    end if
  end subroutine spacecraft_skins

  !===================================================================!
  ! THE LOAD OF THE AIR AND OF THE CONTROLS on the spacecraft, in its
  ! body's axes, about its centre of mass cm: of its airspeed V, its
  ! velocity relative to the air, and its rate of turning omega in the
  ! body's axes, in the density rho at the reference height times the
  ! density ratio sigma where one is given, by the controls - three
  ! torques and the thrust - fields of time
  !===================================================================!

  function load(this, cm, airspeed, turning, density, controls, density_ratio) result(q)

    class(spacecraft)     , intent(in)           :: this
    real(dp)              , intent(in)           :: cm(3), density
    type(continuous_field), intent(in)           :: airspeed(3), turning(3), controls(:)
    type(continuous_field), intent(in), optional :: density_ratio
    type(body_load) :: q

    type(continuous_field) :: v(3), speed, normal, swept, df(3), arm(3), thrust(3), bus_force(3)
    real(dp), allocatable  :: place(:,:), chord(:,:), tangent(:,:), weight(:)
    real(dp) :: r(3), n(3), area_element, c_d, zeroth, first(3), second(3,3)
    integer  :: k, i, j
    logical  :: offset

    ! the bus's drag at the whole spacecraft's centre of mass, its
    ! wheels' masses with the rest, so that it passes through the same
    ! point at either fidelity: at one body that is cm itself; among
    ! rigid parts cm is the bus's, without its wheels, and the drag has
    ! a moment about it. Then the thrust along the thruster's axis at
    ! its place, unless the thruster has failed
    offset = this % bodies /= ONE_BODY .and. allocated(this % wheels)
    if (offset) then
       call this % moments(zeroth, first, second)
       do k = 1, size(this % wheels)
          call this % wheels(k) % add_moments(zeroth, first, second)
       end do
       r = first / zeroth - cm
       v = this % velocity_at(r, airspeed, turning)
    else
       v = airspeed
    end if
    speed = sqrt(v(1) * v(1) + v(2) * v(2) + v(3) * v(3))
    do i = 1, 3
       bus_force(i) = (-density / 2.0_dp * this % bus % drag_area) * speed * v(i)
       if (present(density_ratio)) bus_force(i) = density_ratio * bus_force(i)
       q % force(i) = bus_force(i)
    end do
    if (.not. this % failed(CONTROL_THRUST)) then
       q % moment = this % thrust_moment(cm, controls(CONTROL_THRUST))
       do i = 1, 3
          q % force(i) = q % force(i) + this % engine_axis(i) * controls(CONTROL_THRUST)
       end do
    else
       do i = 1, 3
          q % moment(i) = 0.0_dp * controls(CONTROL_THRUST)
       end do
    end if

    ! the bus's drag's moment about cm, r x F, where it is off cm
    if (offset) then
       q % moment(1) = q % moment(1) + (r(2) * bus_force(3) - r(3) * bus_force(2))
       q % moment(2) = q % moment(2) + (r(3) * bus_force(1) - r(1) * bus_force(3))
       q % moment(3) = q % moment(3) + (r(1) * bus_force(2) - r(2) * bus_force(1))
    end if

    ! the torquers' moments, each unless it has failed
    do i = 1, 3
       if (.not. this % failed(i)) q % moment(i) = q % moment(i) + controls(i)
    end do

    ! the strips of each solar panel, at the middle of the chord
    do k = 1, size(this % panels)
       associate (f => this % panels(k))
         call f % strips(0.5_dp, place, chord, tangent, weight)
         c_d = f % drag_coefficient
         do j = 1, size(weight)
            r = place(:, j) - cm
            n = cross(tangent(:, j), chord(:, j))
            area_element = norm2(n) * weight(j)
            n = n / norm2(n)
            ! the strip's velocity, its part along the normal, and the
            ! speed at which its projected area sweeps the air
            v      = this % velocity_at(r, airspeed, turning)
            normal = n(1) * v(1) + n(2) * v(2) + n(3) * v(3)
            swept  = sqrt(normal * normal + f % edge_speed * f % edge_speed)
            do i = 1, 3
               df(i) = (-density / 2.0_dp * c_d * area_element) * swept * v(i)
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

  !===================================================================!
  ! THE INCIDENT that befalls the spacecraft: a solar panel, named,
  ! loses the stretch between two places along the coordinate on which
  ! its span runs furthest from root to tip, signed, a panel that keeps
  ! nothing leaving the spacecraft; a control, named torque_x, torque_y,
  ! torque_z or thruster, fails, or sticks on, named stuck_ before; or a
  ! wheel's motor, named by the wheel, fails; from and to unread but for
  ! a panel. A stretch that misses the panel's span stops the program,
  ! naming the span: no loss is announced that removes nothing
  !===================================================================!

  subroutine spacecraft_loses(this, part, from, to)
    class(spacecraft), intent(inout) :: this
    character(len=*) , intent(in)    :: part
    real(dp)         , intent(in)    :: from, to
    integer :: k, j, axis
    logical :: retained(size(this % panels))
    type(solar_panel), allocatable :: next(:)
    real(dp) :: root(3), tip(3), before
    do k = 1, 4
       if (part == trim(control_names(k))) then
          this % failed(k) = .true.
          return
       end if
       if (part == 'stuck_' // trim(control_names(k))) then
          this % stuck(k) = .true.
          return
       end if
    end do
    if (allocated(this % wheels)) then
       do k = 1, size(this % wheels)
          if (part == this % wheels(k) % name) then
             this % wheels(k) % failed = .true.
             return
          end if
       end do
    end if
    if (.not. any([(part == this % panels(k) % name, k = 1, size(this % panels))])) &
         & error stop 'orbiting_spacecraft: the part lost is a panel of the spacecraft, a control or a wheel'
    do k = 1, size(this % panels)
       associate (f => this % panels(k))
         if (part == f % name) then
            root = f % patch % position_at([0.0_dp, 0.25_dp])
            tip  = f % patch % position_at([1.0_dp, 0.25_dp])
            axis = maxloc(abs(tip - root), dim=1)
            before = f % remains()
            call f % lose_stretch(axis, from, to)
            if (f % remains() == before) then
               print '(a, a, a, 2f10.4, a, a, a, 2f10.4)', 'incident: the stretch of the ', part, ' from ', from, to, &
                    & ' misses its span, along ', 'xyz'(axis:axis), ' from ', root(axis), tip(axis)
               error stop 'orbiting_spacecraft: a panel''s stretch lost misses its span: give the places along it, signed'
            end if
         end if
       end associate
       retained(k) = this % panels(k) % remains() > 1.0e-9_dp
    end do
    ! the panels retained, copied one by one: pack loses the length of a
    ! deferred-length component
    allocate(next(count(retained)))
    j = 0
    do k = 1, size(this % panels)
       if (.not. retained(k)) cycle
       j = j + 1
       next(j) = this % panels(k)
       next(j) % name = this % panels(k) % name
    end do
    call move_alloc(next, this % panels)
  end subroutine spacecraft_loses

  ! the inertia of the wheel's equivalent, about its centre in the body's
  ! axes: its transverse moment across its axis e and k times its axial
  ! moment along it, I_t (I - e e^T) + k I_a e e^T
  function wheel_inertia(this) result(j)
    class(reaction_wheel), intent(in) :: this
    real(dp) :: j(3,3)
    j = this % moments(this % scale * this % axial)
  end function wheel_inertia

  ! the inertia of a wheel of the axial moment given about its axis e:
  ! I_t (I - e e^T) + I_axial e e^T
  function wheel_moments(this, axial) result(j)
    class(reaction_wheel), intent(in) :: this
    real(dp)             , intent(in) :: axial
    real(dp) :: j(3,3), e(3)
    integer  :: i
    e = this % axis / norm2(this % axis)
    do i = 1, 3
       j(:, i) = (axial - this % transverse) * e * e(i)
       j(i, i) = j(i, i) + this % transverse
    end do
  end function wheel_moments

  ! the wheel's moments added to the moments given, the vehicle's when it
  ! is one body: its mass at its place, and the second moment of its
  ! transverse inertia about its centre, I_t (I - e e^T), whose second
  ! moment S = (tr J / 2) I - J is I_t e e^T
  subroutine wheel_add_moments(this, zeroth, first, second)
    class(reaction_wheel), intent(in)    :: this
    real(dp)             , intent(inout) :: zeroth, first(3), second(3,3)
    real(dp) :: e(3)
    integer  :: i
    e = this % axis / norm2(this % axis)
    zeroth = zeroth + this % mass
    first  = first + this % mass * this % place
    do i = 1, 3
       second(:, i) = second(:, i) + this % mass * this % place * this % place(i) + this % transverse * e * e(i)
    end do
  end subroutine wheel_add_moments

  ! the inertia of the wheel's spread, the wheel itself, of k one
  function wheel_spread(this) result(j)
    class(reaction_wheel), intent(in) :: this
    real(dp) :: j(3,3)
    j = this % moments(this % axial)
  end function wheel_spread

  ! a x b
  pure function cross(a, b) result(c)
    real(dp), intent(in) :: a(3), b(3)
    real(dp) :: c(3)
    c = [a(2) * b(3) - a(3) * b(2), a(3) * b(1) - a(1) * b(3), a(1) * b(2) - a(2) * b(1)]
  end function cross

end module orbiting_spacecraft
