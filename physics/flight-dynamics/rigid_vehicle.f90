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
! THE SHAPES of the skins from their control points: a sheet FORMED
! through rows of control points, two a station along its span, the
! leading edge first; a skin FORMED AS A TUBE through its sections,
! each a NURBS circle of a centre and a radius.
!
! A CONTROL PULSE of an amplitude, a start and a length, sin^2 in its
! time, the deflection of a surface or the torque of a torquer; and its
! IMPULSE, its integral from before its start,
!
!      P(t) = A ((t - s)/2 - l/(4 pi) sin(2 pi (t - s)/l))   over it,
!      P(t) = A l / 2                                        after it.
!
! THE FIDELITY of a vehicle's statement is an axis of its own,
! orthogonal to the vehicle: every vehicle is stated whole at every
! tier, and only the model of its bodies changes. Its first coordinate
! is how many bodies the vehicle is (bodies):
!
!   - ONE_BODY (tier I): the vehicle one rigid body; a moving part,
!     an elevator or a reaction wheel, does not move apart from it. Its mass and
!     its first and second moments are among the vehicle's, and what it
!     exchanges with the vehicle - the elevator's air load, the wheel's
!     angular momentum - is a load on the one body, known from its
!     command;
!
!   - RIGID_PARTS (tier II): each moving part a rigid body of its own
!     on a joint to the vehicle, its motion among the unknowns, so that
!     what tier I took as a load is the joint's reaction.
!
! What tier II takes into its unknowns tier I takes as a load, so the
! energy E less the work W of what remains outside the unknowns is the
! same at both: E(t) - W(t) = E(0), each tier its own split of the
! same balance. Whether a body deforms (tier III, flexible bodies) is
! the axis's next coordinate, orthogonal to the first.
!
! The tiers are joined by the motion that locks every joint, P, which
! moves each part rigidly with the vehicle: tier I's mass and moments
! are tier II's parts locked together, P^T M_II P, the Galerkin
! operator of tier II on the rigid motions, as a coarse grid's is
! P^T A P of the fine. So tier I's inverse is a cheap approximation of
! tier II's, a coarse correction for tier II
! in a cycle across tiers, as a lower tier is for every tier above.
!
! Measured on the spacecraft's reaction wheels (satellite_dynamics):
! tier I's mass, centre and inertia equal tier II's bus and wheels
! locked, to
! 1e-13 of 1361 kg m^2; flown at both tiers, the attitude agrees to
! 2e-10 and the rates to 2e-12 rad/s, a wheel spun at 3000 rpm
! stiffening the bus alike to 2e-8 rad/s, the work of the load to
! 4.5e-8 J and E - W at every instant to 5e-5 J; and tier I flies the
! day untrimmed at 210 km at 60 s, which tier II's equivalent wheels do
! not.
!
! THE FLIGHT IN PHASES (incident_schedule): the incidents of a flight
! in the order of their times, each at the instant of the march nearest
! its time, so that every phase spans one step at least. At an incident
! the vehicle loses a part; its motion CONTINUES from the motion the
! phase before it ended with, its centre of mass where the body's point
! at the new centre was,
!
!      u_+ = c_- + u_- + R (c_+ - c_-) - c_+,
!      du_+/dt = du_-/dt + R (omega x (c_+ - c_-)),
!
! its Euler parameters and their rates unchanged, omega the angular
! velocity in the body's axes; a body of a mechanism whose centre does
! not move, as a wheel's, continues as it ended. The work of the load
! over the flight is the sum of the trapezoids of its power, each phase
! from the power it began with.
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
  use operation_field            , only : continuous_field, sin, cos, heaviside, operator(+), operator(-), operator(*)
  use operation_manifold         , only : continuous_manifold
  use operation_lagrangian       , only : continuous_residual, continuous_lagrangian, operator(+), operator(*)
  use operation_spline           , only : knot_vector, spline_patch
  use operation_reference_element, only : quadrature_rule, CELL_SEGMENT, CELL_QUADRANGLE
  use operation_family           , only : family, chain, START_BY_DIRK, START_BY_LOWER_ORDERS
  use telemetry_link             , only : command

  implicit none

  private
  public :: vehicle, body_load, skin, sheet, control_pulse, incident_schedule, energy_supply, time_march
  public :: ONE_BODY, RIGID_PARTS

  real(dp), parameter :: pi = acos(-1.0_dp)

  ! the fidelity's first coordinate: the vehicle one rigid body, or its
  ! moving parts rigid bodies of their own on joints
  integer, parameter :: ONE_BODY = 1, RIGID_PARTS = 2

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
     procedure :: form_tube
  end type skin

  ! a sheet, a skin of u along its span and v across it: the Gauss
  ! points of a strip along each cell of the span, and the stretches of
  ! the span lost, each an interval of u a column
  type, extends(skin) :: sheet
     integer :: stations = 3
     real(dp), allocatable :: lost(:,:)
   contains
     procedure :: add_moments => sheet_moments
     procedure :: part_moments
     procedure :: form_sheet
     procedure :: parameter_at
     procedure :: lose_stretch
     procedure :: remains
     procedure :: strips
     procedure :: area
     procedure :: span
  end type sheet

  ! a vehicle: its point masses and their places, a column each, its
  ! engine's place and axis, and how many bodies it is stated as, the
  ! fidelity's first coordinate, which a program declares on its command
  ! as the entry bodies and reads from it, each vehicle saying what one
  ! body and its parts are
  type, abstract :: vehicle
     real(dp), allocatable :: masses(:), places(:,:)
     real(dp) :: engine_place(3) = 0.0_dp, engine_axis(3) = [1.0_dp, 0.0_dp, 0.0_dp]
     integer  :: bodies = ONE_BODY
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
     procedure, non_overridable :: continue_motion
     procedure, non_overridable :: declare_bodies
     procedure, non_overridable :: read_bodies
  end type vehicle

  ! a pulse of a control: its amplitude, its start and its length, in
  ! the control's units and in s
  type :: control_pulse
     real(dp) :: amplitude = 0.0_dp, start = 0.0_dp, length = 0.0_dp
   contains
     procedure :: value   => pulse_value
     procedure :: rate    => pulse_rate
     procedure :: acceleration => pulse_acceleration
     procedure :: impulse => pulse_impulse
     procedure :: impulse_until
  end type control_pulse

  interface control_pulse
     module procedure pulse_of
  end interface control_pulse

  ! the incidents of a flight marched in phases: the part each loses,
  ! its time and the places from and to of its stretch, as stated; their
  ! order in time; and the first instant of each phase, and the last
  ! instant of the march
  type :: incident_schedule
     character(len=32), allocatable :: parts(:)
     real(dp), allocatable :: times(:), from(:), to(:)
     integer , allocatable :: order(:), bounds(:)
   contains
     procedure :: phases
     procedure :: first_instant
     procedure :: part
     procedure :: stretch
     procedure :: work
  end type incident_schedule

  ! THE SUPPLY W of a vehicle's march: the work of everything outside
  ! its unknowns' energy E, an unknown of the march by its own law,
  !
  !      W' = P on each phase,   W(t_a) = what was supplied before it,
  !
  ! P the power of that supply, so that the march integrates W as it
  ! does E and the work-energy theorem of the solution,
  !
  !      E(t) - E(0) = W(t) - D(t),
  !
  ! D the energy of the parts lost, is judged on the solution itself
  ! rather than on a quadrature after it. Its defect, the largest
  ! |E(t) - E(0) - W(t) + D(t)|, is judged against the rounding of E.
  ! The defect's rate is the power of the scheme, the energy the march
  ! itself creates (positive) or destroys (negative) per unit time,
  ! beside the power P of the supply: a scheme's consumption, as a
  ! device's is labelled, by which a scheme and a step are chosen
  type :: energy_supply
     type(continuous_field) :: work
     real(dp)               :: before = 0.0_dp
   contains
     procedure :: lagrangian => supply_lagrangian
     procedure :: defect     => supply_defect
     procedure :: rounding   => supply_rounding
     procedure :: scheme_power
  end type energy_supply

  ! THE MARCH OF A VEHICLE: the family of each step, chosen by the
  ! entries scheme, start and order that the march declares on a
  ! program's command, and the chain it builds from them, dirk(2) on the
  ! first instant, a multistep family's start, then the family. So the
  ! entries a page offers and the march a program flies are one choice,
  ! stated once for every vehicle. Its name is the scheme and its order,
  ! dirk4, by which the scheme's power is labelled.
  type :: time_march
   contains
     procedure :: declare  => march_declare
     procedure :: families => march_families
     procedure :: name     => march_name
  end type time_march

  interface incident_schedule
     module procedure schedule_of
  end interface incident_schedule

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

  ! the moments of a part of a sheet, the stretch of its span from u_from
  ! to u_to and of its chord from v_from to the trailing edge, where it
  ! is retained: Gauss's rule along u on each piece of each cell within
  ! the part, and along v, the area element |x_u x x_v|, added to those
  ! given
  subroutine part_moments(this, u_from, u_to, v_from, zeroth, first, second)
    class(sheet), intent(in)    :: this
    real(dp)    , intent(in)    :: u_from, u_to, v_from
    real(dp)    , intent(inout) :: zeroth, first(3), second(3,3)
    type(quadrature_rule) :: rule
    real(dp), allocatable :: knots(:), retained(:,:), jet(:,:), t(:,:)
    integer , allocatable :: global(:)
    real(dp) :: u, v, w, x(3), lo, hi
    integer  :: beta(3, 1), e, j, q, r, i
    beta  = 0
    rule  = quadrature_rule(CELL_SEGMENT, 4)
    knots = distinct(this % patch % axis(1) % knot)
    do e = 1, size(knots) - 1
       lo = max(knots(e), u_from)
       hi = min(knots(e + 1), u_to)
       if (hi <= lo) cycle
       if (stretches(this % lost) > 0) then
          retained = retained_within(lo, hi, this % lost)
       else
          retained = reshape([lo, hi], [2, 1])
       end if
       do j = 1, size(retained, 2)
          do q = 1, size(rule % weight)
             u = retained(1, j) + (retained(2, j) - retained(1, j)) * rule % point(1, q)
             do r = 1, size(rule % weight)
                v = v_from + (1.0_dp - v_from) * rule % point(1, r)
                call this % patch % jets_at([u, v], beta, jet, global, t)
                x = this % patch % position_at([u, v])
                w = this % areal_density * (retained(2, j) - retained(1, j)) * (1.0_dp - v_from) &
                     & * rule % weight(q) * rule % weight(r) * norm2(cross(t(:, 1), t(:, 2)))
                zeroth = zeroth + w
                first  = first + w * x
                do i = 1, 3
                   second(:, i) = second(:, i) + w * x * x(i)
                end do
             end do
          end do
       end do
    end do
  end subroutine part_moments

  !===================================================================!
  ! THE STRIPS OF A SHEET: at each Gauss point u along each cell of the
  ! span, or of each stretch retained within it, the point at the chord
  ! parameter at, the chord vector, the span tangent dx/du there, the
  ! weight of the strip along u, and its parameter u. A stretch is split
  ! at each of the breaks within it, the places along u where what the
  ! strips integrate jumps, as an aileron's deflection does at the root,
  ! so that no Gauss point falls on a jump.
  !===================================================================!

  subroutine strips(this, at, place, chord, tangent, weight, parameters, breaks)

    class(sheet), intent(in) :: this
    real(dp)    , intent(in) :: at
    real(dp), allocatable, intent(out) :: place(:,:), chord(:,:), tangent(:,:), weight(:)
    real(dp), allocatable, intent(out), optional :: parameters(:)
    real(dp), intent(in), optional :: breaks(:)

    type(quadrature_rule) :: rule
    real(dp), allocatable :: jet(:,:), t(:,:), knots(:), retained(:,:), us(:), lengths(:), ends(:)
    integer , allocatable :: global(:)
    real(dp) :: u, length
    integer :: beta(3, 1), e, q, n, j, b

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
          ! the stretch's pieces between the breaks within it
          ends = [retained(1, j)]
          if (present(breaks)) then
             do b = 1, size(breaks)
                if (breaks(b) > retained(1, j) .and. breaks(b) < retained(2, j)) ends = [ends, breaks(b)]
             end do
          end if
          ends = [ends, retained(2, j)]
          do b = 1, size(ends) - 1
             length = ends(b + 1) - ends(b)
             do q = 1, this % stations
                us      = [us, ends(b) + length * rule % point(1, q)]
                lengths = [lengths, length * rule % weight(q)]
             end do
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

  ! R v, the vector v of the body's axes in the ground's, the rotation
  ! of the Euler parameters eta and eps
  pure function rotated(eta, eps, v) result(w)
    real(dp), intent(in) :: eta, eps(3), v(3)
    real(dp) :: w(3)
    w = v + 2.0_dp * (eta * cross(eps, v) + cross(eps, cross(eps, v)))
  end function rotated

  ! the uniform open knots of n functions of degree p
  pure function open_knots(n, p) result(knots)
    integer, intent(in) :: n, p
    real(dp) :: knots(n + p + 1)
    integer :: k
    knots(1:p + 1) = 0.0_dp
    do k = 1, n - p - 1
       knots(p + 1 + k) = real(k, dp) / (n - p)
    end do
    knots(n + 1:) = 1.0_dp
  end function open_knots

  !===================================================================!
  ! THE SHAPES of the skins from their control points.
  !===================================================================!

  ! the sheet formed through its control points, a row each of x y z
  ! weight, two a station along the span, leading edge first: of degree
  ! min(2, stations - 1) along the span on uniform open knots, and 1
  ! along the chord
  subroutine form_sheet(this, through)
    class(sheet), intent(inout) :: this
    real(dp)    , intent(in)    :: through(:,:)
    type(knot_vector) :: axes(2)
    integer :: stations
    if (mod(size(through, 2), 2) /= 0) error stop 'rigid_vehicle: a sheet has two control points a station'
    stations = size(through, 2) / 2
    axes(1) = knot_vector(min(2, stations - 1), open_knots(stations, min(2, stations - 1)))
    axes(2) = knot_vector(1, [0.0_dp, 0.0_dp, 1.0_dp, 1.0_dp])
    this % patch = spline_patch(axes, through(1:3, :), through(4, :))
  end subroutine form_sheet

  ! the skin formed as a tube through its sections, a row each of x, z
  ! and the radius: of degree min(2, sections - 1) along its length,
  ! each section a NURBS circle of nine control points, closed around
  subroutine form_tube(this, through)
    class(skin), intent(inout) :: this
    real(dp)   , intent(in)    :: through(:,:)
    type(knot_vector) :: axes(2)
    real(dp), parameter :: c(2, 9) = reshape([1, 0, 1, 1, 0, 1, -1, 1, -1, 0, -1, -1, 0, -1, 1, -1, 1, 0], [2, 9])
    real(dp) :: point(3, 9 * size(through, 2)), weight(9 * size(through, 2))
    integer :: sections, j, m
    sections = size(through, 2)
    axes(1) = knot_vector(min(2, sections - 1), open_knots(sections, min(2, sections - 1)))
    axes(2) = knot_vector(2, [0.0_dp, 0.0_dp, 0.0_dp, 0.25_dp, 0.25_dp, 0.5_dp, 0.5_dp, 0.75_dp, 0.75_dp, &
         &                    1.0_dp, 1.0_dp, 1.0_dp])
    do j = 1, sections
       do m = 1, 9
          point(:, 9 * (j - 1) + m) = [through(1, j), through(3, j) * c(1, m), through(2, j) + through(3, j) * c(2, m)]
          weight(9 * (j - 1) + m) = merge(1.0_dp, sqrt(0.5_dp), mod(m, 2) == 1)
       end do
    end do
    this % patch = spline_patch(axes, point, weight, closed=[.false., .true.])
  end subroutine form_tube

  !===================================================================!
  ! A CONTROL PULSE.
  !===================================================================!

  ! the pulse of a row as a setup states it: its amplitude, its start
  ! and its length
  function pulse_of(row) result(this)
    real(dp), intent(in) :: row(:,:)
    type(control_pulse) :: this
    this % amplitude = row(1, 1)
    this % start     = row(2, 1)
    this % length    = row(3, 1)
  end function pulse_of

  ! the pulse at the time t, a field: zero where its amplitude is zero
  ! or its length is not positive
  function pulse_value(this, at) result(f)
    class(control_pulse)  , intent(in) :: this
    type(continuous_field), intent(in) :: at
    type(continuous_field) :: f
    if (this % amplitude == 0.0_dp .or. this % length <= 0.0_dp) then
       f = 0.0_dp * at
       return
    end if
    f = this % amplitude * sin((pi / this % length) * (at - this % start)) &
         & * sin((pi / this % length) * (at - this % start)) &
         & * (heaviside(at - this % start) - heaviside(at - (this % start + this % length)))
  end function pulse_value

  ! the pulse's rate at the time t, a field, A (pi/l) sin(2 pi (t - s)/l)
  ! over it, and its acceleration, A 2 (pi/l)^2 cos(2 pi (t - s)/l) over
  ! it; each stated, so that no step is differentiated
  function pulse_rate(this, at) result(f)
    class(control_pulse)  , intent(in) :: this
    type(continuous_field), intent(in) :: at
    type(continuous_field) :: f
    if (this % amplitude == 0.0_dp .or. this % length <= 0.0_dp) then
       f = 0.0_dp * at
       return
    end if
    f = (this % amplitude * pi / this % length) * sin((2.0_dp * pi / this % length) * (at - this % start)) &
         & * (heaviside(at - this % start) - heaviside(at - (this % start + this % length)))
  end function pulse_rate

  function pulse_acceleration(this, at) result(f)
    class(control_pulse)  , intent(in) :: this
    type(continuous_field), intent(in) :: at
    type(continuous_field) :: f
    if (this % amplitude == 0.0_dp .or. this % length <= 0.0_dp) then
       f = 0.0_dp * at
       return
    end if
    f = (2.0_dp * this % amplitude * (pi / this % length)**2) * cos((2.0_dp * pi / this % length) * (at - this % start)) &
         & * (heaviside(at - this % start) - heaviside(at - (this % start + this % length)))
  end function pulse_acceleration

  ! the pulse's impulse at the time t, a field: its integral from
  ! before its start
  function pulse_impulse(this, at) result(f)
    class(control_pulse)  , intent(in) :: this
    type(continuous_field), intent(in) :: at
    type(continuous_field) :: f
    if (this % amplitude == 0.0_dp .or. this % length <= 0.0_dp) then
       f = 0.0_dp * at
       return
    end if
    f = this % amplitude * (0.5_dp * (at - this % start) - (this % length / (4.0_dp * pi)) &
         &                  * sin((2.0_dp * pi / this % length) * (at - this % start))) &
         & * (heaviside(at - this % start) - heaviside(at - (this % start + this % length))) &
         & + (0.5_dp * this % amplitude * this % length) * heaviside(at - (this % start + this % length))
  end function pulse_impulse

  ! the pulse's impulse until the time given
  pure real(dp) function impulse_until(this, time) result(p)
    class(control_pulse), intent(in) :: this
    real(dp)            , intent(in) :: time
    real(dp) :: tau
    p = 0.0_dp
    if (this % amplitude == 0.0_dp .or. this % length <= 0.0_dp) return
    tau = min(max(time - this % start, 0.0_dp), this % length)
    p = this % amplitude * (0.5_dp * tau - this % length / (4.0_dp * pi) * sin(2.0_dp * pi * tau / this % length))
  end function impulse_until

  !===================================================================!
  ! THE FLIGHT IN PHASES.
  !===================================================================!

  ! the schedule of the incidents stated - the part each loses, the
  ! time of each and the places from and to of its stretch, the part
  ! none an incident absent - over a march of the duration at its
  ! instants. Each incident in the order of their times goes to the
  ! instant of the march nearest its time, within the second instant
  ! and the last but one, so that every phase spans one step at least;
  ! an incident whose instant another has taken goes to the next. An
  ! incident flown at another time than its own is announced, and one
  ! that cannot be placed stops the program: none is left out of the
  ! flight unannounced.
  function schedule_of(parts, times, from, to, duration, instants) result(this)
    character(len=*), intent(in) :: parts(:)
    real(dp)        , intent(in) :: times(:), from(:), to(:), duration
    integer         , intent(in) :: instants
    type(incident_schedule) :: this
    real(dp) :: step
    integer  :: i, k, n
    n    = instants
    step = duration / (n - 1)
    this % parts = parts
    this % times = times
    this % from  = from
    this % to    = to
    this % bounds = [1]
    allocate(this % order(0))
    do i = 1, size(parts)
       if (parts(i) == 'none') cycle
       do k = 1, size(this % order)
          if (times(this % order(k)) > times(i)) exit
       end do
       this % order = [this % order(1:k - 1), i, this % order(k:)]
    end do
    do k = 1, size(this % order)
       associate (at => times(this % order(k)), lost => parts(this % order(k)))
         i = max(min(max(nint(at / step) + 1, 2), n - 1), this % bounds(size(this % bounds)) + 1)
         if (at >= duration .or. i > n - 1) then
            print '(a, a, a, f10.4, a, i0, a)', 'incident: the loss of the ', trim(lost), ' at ', at, &
                 & ' s finds no instant of the march between the start and the end that another incident has not &
                 &taken (', n - 1, ' steps)'
            error stop 'an incident finds no free instant: give it a time inside the flight, or more steps'
         end if
         if (abs((i - 1) * step - at) > 0.5_dp * step + 1.0e-9_dp * duration) &
              & print '(a, a, a, f10.4, a, f10.4, a)', 'incident: the loss of the ', trim(lost), ' at ', &
              & at, ' s is flown at ', (i - 1) * step, ' s, the nearest instant free for it'
       end associate
       this % bounds = [this % bounds, i]
    end do
    this % bounds = [this % bounds, n]
  end function schedule_of

  ! the count of the phases of the flight
  integer function phases(this)
    class(incident_schedule), intent(in) :: this
    phases = size(this % bounds) - 1
  end function phases

  ! the first instant of the j-th phase; of the phase after the last,
  ! the last instant of the march
  integer function first_instant(this, j)
    class(incident_schedule), intent(in) :: this
    integer                 , intent(in) :: j
    first_instant = this % bounds(j)
  end function first_instant

  ! the part lost at the incident that begins the j-th phase
  function part(this, j) result(name)
    class(incident_schedule), intent(in) :: this
    integer                 , intent(in) :: j
    character(len=:), allocatable :: name
    name = trim(this % parts(this % order(j - 1)))
  end function part

  ! the places from and to of the stretch lost at the incident that
  ! begins the j-th phase
  function stretch(this, j) result(places)
    class(incident_schedule), intent(in) :: this
    integer                 , intent(in) :: j
    real(dp) :: places(2)
    places = [this % from(this % order(j - 1)), this % to(this % order(j - 1))]
  end function stretch

  ! the work of the load at each instant of the march, from its power
  ! at the instants: the trapezoids of the power, each phase's first
  ! from the power the phase before it ended at, ending(j)
  function work(this, times, power, ending) result(w)
    class(incident_schedule), intent(in) :: this
    real(dp)                , intent(in) :: times(:), power(:), ending(:)
    real(dp) :: w(size(times))
    integer  :: k, j
    w(1) = 0.0_dp
    do k = 2, size(times)
       w(k) = w(k - 1) + (power(k) + power(k - 1)) / 2.0_dp * (times(k) - times(k - 1))
       do j = 2, this % phases()
          if (k == this % bounds(j)) w(k) = w(k - 1) + (ending(j - 1) + power(k - 1)) / 2.0_dp &
               &                                      * (times(k) - times(k - 1))
       end do
    end do
  end function work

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

  ! the motion of the vehicle's body continued after it lost a part,
  ! from the coordinates and the velocities the phase before ended with
  ! and the centre of mass from which it moved: the displacement and
  ! its rate of the body's point at the new centre, the Euler
  ! parameters and their rates unchanged. Each phase's body is centred
  ! at the vehicle's centre of mass in one placing of its reference
  ! configuration, at the origin or at a place of its orbit, which the
  ! displacement does not read
  subroutine continue_motion(this, ended, rates, from, coordinates, velocities)
    class(vehicle), intent(in)  :: this
    real(dp)      , intent(in)  :: ended(7), rates(7), from(3)
    real(dp)      , intent(out) :: coordinates(7), velocities(7)
    real(dp) :: d(3), w(3)
    d = this % centre() - from
    w = 2.0_dp * (ended(4) * rates(5:7) - rates(4) * ended(5:7) - cross(ended(5:7), rates(5:7)))
    coordinates(1:3) = from + ended(1:3) + rotated(ended(4), ended(5:7), d) - this % centre()
    coordinates(4:7) = ended(4:7)
    velocities(1:3)  = rates(1:3) + rotated(ended(4), ended(5:7), cross(w, d))
    velocities(4:7)  = rates(4:7)
  end subroutine continue_motion

  ! the supply's law and its start, each paired with its multiplier:
  ! W, the unknown 'supplied' of time, with W' = P on omega and
  ! W = before on domega, the phase's start
  function supply_lagrangian(this, omega, domega, power) result(L)
    class(energy_supply)     , intent(inout) :: this
    type(continuous_manifold), intent(inout) :: omega
    type(continuous_manifold), intent(in)    :: domega
    type(continuous_field)   , intent(in)    :: power
    type(continuous_lagrangian) :: L
    type(continuous_residual)   :: law, start
    type(continuous_field)      :: t
    t = omega % coordinate('t')
    this % work = omega % unknown('supplied', [t])
    law   = continuous_residual(omega, [this % work % derivative([t]) - power])
    start = continuous_residual(domega, [this % work - this % before])
    L = law % multiplier('lambda_supply') * law + start % multiplier('lambda_supply_start') * start
  end function supply_lagrangian

  ! the work-energy theorem's defect at the instants: the largest
  ! |E - E(0) - W + D|, the energy, the supply and the departed energy
  ! there
  real(dp) function supply_defect(this, energy, supplied, departed)
    class(energy_supply), intent(in) :: this
    real(dp)            , intent(in) :: energy(:), supplied(:), departed(:)
    supply_defect = maxval(abs(energy - energy(1) - supplied + departed))
  end function supply_defect

  ! the energy's rounding, the scale the defect is judged against: 16
  ! roundings of the largest energy, the defect of a sum of a few terms
  ! of that size
  real(dp) function supply_rounding(this, energy)
    class(energy_supply), intent(in) :: this
    real(dp)            , intent(in) :: energy(:)
    supply_rounding = 16.0_dp * epsilon(1.0_dp) * maxval(abs(energy))
  end function supply_rounding

  ! the power of the scheme over the instants: its mean, the defect at
  ! the end over the duration, and its largest, the defect's largest
  ! change over a step of the instants per unit time
  subroutine scheme_power(this, energy, supplied, departed, times, mean, largest)
    class(energy_supply), intent(in)  :: this
    real(dp)            , intent(in)  :: energy(:), supplied(:), departed(:), times(:)
    real(dp)            , intent(out) :: mean, largest
    real(dp) :: d(size(times))
    integer  :: n
    n = size(times)
    d = energy - energy(1) - supplied + departed
    mean = (d(n) - d(1)) / (times(n) - times(1))
    largest = maxval(abs(d(2:) - d(:n - 1)) / (times(2:) - times(:n - 1)))
  end subroutine scheme_power

!===================================================================!
  ! THE MARCH'S ENTRIES, declared on a program's command: scheme (dirk,
  ! bdf, bdf_blend, adams), start (dirk, lower_orders; for the multistep
  ! schemes) and order, by default dirk of order 4
  !===================================================================!

  subroutine march_declare(this, setup)
    class(time_march), intent(in)    :: this
    class(command)   , intent(inout) :: setup

    call setup % declare('scheme', 'march', 'dirk', [character(len=9) :: 'dirk', 'bdf', 'bdf_blend', 'adams'], &
         &'the family of each step: dirk, a diagonally implicit Runge-Kutta tableau; bdf, the backward &
         &differences; bdf_blend, bdf of the order and of the order above it blended by the weights that cancel &
         &the leading term of their dissipation, near lossless on an oscillation; adams, Adams-Moulton. A multistep family is &
         &started as start states. Results labels the scheme by its power, &
         &the energy the march creates or destroys per second beside the power of the supply')
    call setup % declare('start', 'march', 'dirk', [character(len=12) :: 'dirk', 'lower_orders'], 'how a &
         &multistep scheme starts before it has the instants it reads: dirk, by the DIRK of its order (2 to 4); &
         &lower_orders, by its own lower orders, each the highest the instants admit', &
         &applies='scheme=bdf|bdf_blend|adams')
    call setup % declare('order', 'march', 4, 'the order of accuracy of the scheme: 2 to 4 for dirk, 1 to 6 for &
         &bdf, 2 for bdf_blend, 1 or 2 for adams', low=1, high=6)

  end subroutine march_declare

  !===================================================================!
  ! THE MARCH'S CHAIN from the entries received: dirk(2) on the first
  ! instant, the start, then the family, stated for its first instants
  ! and extended to any count. Adams above order 2 is refused: its
  ! sigma has a root of modulus 1.72 at order 3 and 2.37 at order 4, so
  ! the rounding of the algebraic laws grows that much a step. The
  ! blend of bdf is offered at order 2 alone: at order 4 it gains energy
  !===================================================================!

  function march_families(this, setup) result(march)
    class(time_march), intent(in) :: this
    class(command)   , intent(in) :: setup
    type(chain)                   :: march

    if (trim(setup % word('scheme')) == 'adams' .and. setup % whole('order') > 2) error stop 'rigid_vehicle: &
         &adams above order 2 is unstable on the algebraic laws (the joints, the norm, the load): its sigma has a &
         &root of modulus 1.72 at order 3 and 2.37 at order 4, so their rounding grows that much a step; its &
         &scheme''s power jumps and a block turns singular after some tens of steps. Choose adams 1 or 2, bdf or dirk'
    if (trim(setup % word('scheme')) == 'bdf_blend' .and. setup % whole('order') /= 2) error stop 'rigid_vehicle: &
         &bdf_blend is offered at order 2: at order 4 the blend of bdf(4) and bdf(5) gains energy on an oscillation, &
         &O((wh)^8) a step, and is only A(61 degrees)-stable, so that it is not near lossless. Choose bdf_blend 2, &
         &bdf or dirk'
    march = chain(of=family(setup % word('scheme'), setup % whole('order')), &
         &        start=merge(START_BY_DIRK, START_BY_LOWER_ORDERS, trim(setup % word('start')) == 'dirk'))

  end function march_families

  !===================================================================!
  ! THE MARCH'S NAME, its scheme and its order, as dirk4
  !===================================================================!

  function march_name(this, setup) result(name)
    class(time_march), intent(in)  :: this
    class(command)   , intent(in)  :: setup
    character(len=:) , allocatable :: name

    character(len=12) :: order

    write(order, '(i0)') setup % whole('order')
    name = trim(setup % word('scheme')) // trim(order)

  end function march_name

  !===================================================================!
  ! THE FIDELITY'S FIRST CONSEQUENCE ON A COMMAND: the entry bodies, one
  ! or parts, declared in a group with its default, each choice
  ! described by what it makes of this vehicle, and where given the
  ! entries it applies under; and read back, ONE_BODY for one and
  ! RIGID_PARTS for parts
  !===================================================================!

  subroutine declare_bodies(this, setup, group, default, one, parts, applies)
    class(vehicle)  , intent(in)           :: this
    class(command)  , intent(inout)        :: setup
    character(len=*), intent(in)           :: group, default, one, parts
    character(len=*), intent(in), optional :: applies

    call setup % declare('bodies', group, default, [character(len=5) :: 'one', 'parts'], 'the fidelity''s &
         &first coordinate. one (tier I): ' // one // '; parts (tier II): ' // parts, applies=applies)

  end subroutine declare_bodies

  subroutine read_bodies(this, setup)
    class(vehicle), intent(inout) :: this
    class(command), intent(in)    :: setup

    this % bodies = RIGID_PARTS
    if (trim(setup % word('bodies')) == 'one') this % bodies = ONE_BODY

  end subroutine read_bodies

end module rigid_vehicle
