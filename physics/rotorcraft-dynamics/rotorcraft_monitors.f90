!=====================================================================!
! THE MONITORED QUANTITIES OF THE ROTOR: what its assembly carries and
! what its drivers deliver, fields of time read from the reactions of
! its joints (multibody_dynamics, force and rate_of_work), each
! evaluated on a solution as any field is. The loads of a blade reach
! the frame along two paths: through the control chain to the servos,
! and through the hub to the shaft.
!
!   blade -- cap -- pitch horn -- pitch link -- upper swashplate
!                  (upper_link)  (lower_link)        |
!                                              lower swashplate
!                                                    |
!                                         push rods -- servos -- frame
!
!   blade -- cap -- pitch horn -- hub -- shaft (hub_driver) ---- frame
!
!      shaft torque           the hub driver's rate of work over the
!                             hub's prescribed rate, N m
!      shaft power            the hub driver's rate of work, W
!      shaft force x, y, z    the hub driver's force on the hub, N
!      airframe force x, y, z the force of every joint to the frame on
!                             the bodies (multibody_dynamics, frame), N
!      airframe moment x, y, z
!                             the moment of every joint to the frame on
!                             the bodies about the hub's centre, where
!                             the shaft's axis meets the plane of the
!                             caps, in the ground's axes (frame_moment
!                             less the centre x the frame's force), N m:
!                             x and y the rolling and pitching moments
!                             a rotor balance trims, z the torque
!      drivers' power         every driver's rate of work, W
!      virtual work on rates  the reactions' work per unit time on the
!                             part of the computed rate the conditions
!                             forbid (multibody_dynamics, defect), W
!      virtual work on        the same on the part of the computed
!        accelerations        acceleration they forbid, W/s; both zero
!                             for an exact motion, the certificate of
!                             the loads above at each instant
!      translation x, y, z    the virtual work of a translation of every
!                             body by a unit vector, the bodies'
!                             momentum's rate less gravity less the
!                             frame's force, N: zero by the form of the
!                             equations, to the solve's tolerance; with
!                             every blade rigid alone, a beam's momentum
!                             being an integral over its span, which a
!                             field evaluated at the points omits
!      pitch link <deg>       the pitch horn's force on the pitch link
!                             of the blade at <deg> along the link's
!                             axis, tension positive, N
!      servo <deg>            the driver's force on the push rod at
!                             <deg> along the shaft's axis, N
!
! The pitch link at the blade of azimuth d is the body lower_link_<d +
! 30>, joined to its pitch horn by links_<d>; its axis is the shaft's
! in the reference configuration, so that the direction z of the body
! is its axis as it moves.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module rotorcraft_monitors

  use util_precision    , only : dp
  use operation_field   , only : continuous_field, operator(+), operator(-), operator(*), operator(/)
  use multibody_dynamics, only : mechanism

  implicit none

  private
  public :: monitored, rotor_monitors

  ! the monitored quantities: the name and the unit of each, and its
  ! field
  type :: monitored
     character(len=32)     , allocatable :: name(:)
     character(len=8)      , allocatable :: unit(:)
     type(continuous_field), allocatable :: field(:)
  end type monitored

contains

  !===================================================================!
  ! THE MONITORED QUANTITIES of the rotor turning at the rate speed,
  ! in the order of the table above, the pitch links of the blades at
  ! 0, 90, 180 and 270 degrees and the servos at 90, 180 and 270
  !===================================================================!

  function rotor_monitors(rotor, speed, centre) result(m)

    type(mechanism), intent(in) :: rotor
    real(dp)       , intent(in) :: speed, centre(3)
    type(monitored)             :: m

    character(len=1), parameter :: axis(3) = ['x', 'y', 'z']
    type(continuous_field) :: shaft(3), pull(3), along(3), servo(3)
    character(len=3) :: deg, link
    integer :: k, d, b

    allocate(m % name(0), m % unit(0), m % field(0))
    call listed('shaft torque', 'N m', rotor % rate_of_work('hub_driver') / speed)
    call listed('shaft power', 'W', rotor % rate_of_work('hub_driver'))
    shaft = rotor % force('hub_driver', 'hub')
    do d = 1, 3
       call listed('shaft force ' // axis(d), 'N', shaft(d))
    end do
    do d = 1, 3
       call listed('airframe force ' // axis(d), 'N', rotor % frame(d))
    end do
    call listed('airframe moment x', 'N m', rotor % frame_moment(1) &
         & - (centre(2) * rotor % frame(3) - centre(3) * rotor % frame(2)))
    call listed('airframe moment y', 'N m', rotor % frame_moment(2) &
         & - (centre(3) * rotor % frame(1) - centre(1) * rotor % frame(3)))
    call listed('airframe moment z', 'N m', rotor % frame_moment(3) &
         & - (centre(1) * rotor % frame(2) - centre(2) * rotor % frame(1)))
    call listed('drivers'' power', 'W', rotor % power)
    call listed('virtual work on rates', 'W', rotor % defect(1))
    call listed('virtual work on accelerations', 'W/s', rotor % defect(2))
    if (size(rotor % parts) == 0) then
       do d = 1, 3
          call listed('translation ' // axis(d), 'N', rotor % momentum(d) - rotor % frame(d))
       end do
    end if
    do k = 0, 3
       write(deg , '(i0)') 90 * k
       write(link, '(i0)') 90 * k + 30
       pull = rotor % force('links_' // trim(deg), 'lower_link_' // trim(link))
       b = body_number(rotor, 'lower_link_' // trim(link))
       along = rotor % bodies(b) % direction([0.0_dp, 0.0_dp, 1.0_dp])
       call listed('pitch link ' // trim(deg), 'N', pull(1) * along(1) + pull(2) * along(2) + pull(3) * along(3))
    end do
    do k = 1, 3
       write(deg, '(i0)') 90 * k
       servo = rotor % force('rod_driver_' // trim(deg), 'push_rod_' // trim(deg))
       call listed('servo ' // trim(deg), 'N', servo(3))
    end do

  contains

    subroutine listed(name, unit, field)
      character(len=*)      , intent(in) :: name, unit
      type(continuous_field), intent(in) :: field
      m % name  = [m % name, [character(len=32) :: name]]
      m % unit  = [m % unit, [character(len=8) :: unit]]
      m % field = [m % field, field]
    end subroutine listed

  end function rotor_monitors

  ! the number of a body among the rotor's, by its name
  integer function body_number(rotor, name)
    type(mechanism) , intent(in) :: rotor
    character(len=*), intent(in) :: name
    integer :: b
    body_number = 0
    do b = 1, size(rotor % bodies)
       if (rotor % bodies(b) % name == name) body_number = b
    end do
    if (body_number == 0) error stop 'rotorcraft_monitors: no body of the rotor is named ' // name
  end function body_number

end module rotorcraft_monitors
