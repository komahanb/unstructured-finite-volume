!=====================================================================!
! ENGINEERING: MEASURE. A measurand, the limits on it, the monitor
! that watches it, and the record a test writes, physical or
! simulated, as a rotorcraft workshop keeps them.
!
!   sample ---> data point ----------------> condition
!               a statistic of the samples    the data points at one
!               over the revolutions          set of conditions
!
! A measurand has one identity across every test that measures it:
! its name, unit, sign convention, frame and position, as the HART II
! and UH-60A airloads releases publish each parameter with its units
! and positive direction. A row of a record is one statistic of one
! measurand at one grain: steady, the mean; vibratory, half the peak
! to peak; the least and the greatest with the azimuth of each, the
! steady and vibratory loads of AC 29.571B. Beside every simulated
! row is its certificate, the virtual work defect of the march at
! the samples it reduces (multibody_dynamics, defect), as a measured
! value has the state of its transducer: a row whose certificate
! exceeds the test's tolerance is not valid, as damaged transducers
! were excluded from the airloads releases. A limit has its source,
! the facility, the rig, the article, the maintenance manual or the
! design, and the governing limit of a monitor is the tightest of its
! limits, with its source. A record has an author and a distinct
! checker, as compliance data has (EASA FAQ 20109); unchecked it is
! not valid. The means of compliance of a simulated record is MC8.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module engineering_measure

  use util_precision , only : dp
  use operation_field, only : continuous_field, discrete_field

  implicit none

  private
  public :: measurand, limit, monitor, measurement, record, reduced
  public :: FRAME_FIXED, FRAME_ROTATING
  public :: GRAIN_SAMPLE, GRAIN_DATA_POINT, GRAIN_CONDITION
  public :: STATISTIC_STEADY, STATISTIC_VIBRATORY, STATISTIC_LEAST, STATISTIC_GREATEST
  public :: SOURCE_FACILITY, SOURCE_RIG, SOURCE_ARTICLE, SOURCE_MANUAL, SOURCE_DESIGN
  public :: CATEGORY_DEVELOPMENT, CATEGORY_QUALIFICATION, CATEGORY_ACCEPTANCE, CATEGORY_CERTIFICATION
  public :: LEVEL_COMPONENT, LEVEL_FULL_SCALE, LEVEL_AIRCRAFT_GROUND, LEVEL_FLIGHT
  public :: MC5_GROUND, MC6_FLIGHT, MC8_SIMULATION

  ! the frame a measurand is resolved in: rotating and fixed
  ! instrumentation, the rotating and airframe data systems of flight
  ! test
  integer, parameter :: FRAME_FIXED = 1, FRAME_ROTATING = 2

  ! the grain of a value
  integer, parameter :: GRAIN_SAMPLE = 1, GRAIN_DATA_POINT = 2, GRAIN_CONDITION = 3

  ! the statistic of a data point
  integer, parameter :: STATISTIC_STEADY = 1, STATISTIC_VIBRATORY = 2, STATISTIC_LEAST = 3, STATISTIC_GREATEST = 4

  ! the source of a limit: facility > rig > article each sets one, the
  ! maintenance manual another, the design a third
  integer, parameter :: SOURCE_FACILITY = 1, SOURCE_RIG = 2, SOURCE_ARTICLE = 3, SOURCE_MANUAL = 4, &
       &                SOURCE_DESIGN = 5

  ! the category of a test, its level of assembly and its means of
  ! compliance (AC 29-2C; AC 29.573's building block; the means of
  ! compliance MC0 to MC9 of AMC 21.A.15(b))
  integer, parameter :: CATEGORY_DEVELOPMENT = 1, CATEGORY_QUALIFICATION = 2, CATEGORY_ACCEPTANCE = 3, &
       &                CATEGORY_CERTIFICATION = 4
  integer, parameter :: LEVEL_COMPONENT = 1, LEVEL_FULL_SCALE = 2, LEVEL_AIRCRAFT_GROUND = 3, LEVEL_FLIGHT = 4
  integer, parameter :: MC5_GROUND = 5, MC6_FLIGHT = 6, MC8_SIMULATION = 8

  ! A MEASURAND: a physical quantity with one identity across the tests
  ! that measure it, and its field, a field of time read from the
  ! reactions, the motion or the energy of a law
  type :: measurand
     character(len=:), allocatable :: name       ! 'shaft torque'
     character(len=:), allocatable :: unit       ! 'N m'
     character(len=:), allocatable :: sign       ! 'driving positive'
     character(len=:), allocatable :: position   ! 'hub', a usage
     integer :: frame = FRAME_FIXED
     type(continuous_field) :: field
   contains
     procedure :: sampled   ! its samples at the instants of a solution
  end type measurand

  ! A LIMIT on a measurand from one source, and the document that sets
  ! it: the rating of equipment, the allowable of an article and the
  ! limit of a maintenance manual are all limits
  type :: limit
     character(len=:), allocatable :: document
     real(dp) :: lower = -huge(1.0_dp), upper = huge(1.0_dp)
     integer  :: source = SOURCE_DESIGN
  end type limit

  ! A MONITOR: a measurand watched against its limits. It adds no work
  ! to the law; a sample past the governing limit is an alert, as a
  ! display of a test control centre alerts on a parameter past its
  ! threshold
  type :: monitor
     type(measurand)          :: quantity
     type(limit), allocatable :: limits(:)
   contains
     procedure :: governing   ! the tightest of its limits, with their sources
     procedure :: exceeded    ! the samples past the governing limit
  end type monitor

  ! A MEASUREMENT: one row of a record, one statistic of one measurand
  ! at one grain, its azimuth where it is the least or the greatest,
  ! the certificate of the samples it reduces, the count of its samples
  ! past the governing limit, and the limit's source
  type :: measurement
     character(len=:), allocatable :: measurand, unit
     integer  :: grain = GRAIN_DATA_POINT, statistic = STATISTIC_STEADY
     real(dp) :: value = 0.0_dp, azimuth = 0.0_dp
     real(dp) :: certificate = 0.0_dp
     logical  :: valid = .true.
     integer  :: alerts = 0, source = 0
  end type measurement

  ! A RECORD: what a test writes. Its header names the test, the
  ! condition, the article, the rig and the acquisition (a march, for a
  ! simulated record), its category, level and means, the tolerance of
  ! its certificate, its author and its checker
  type :: record
     character(len=:), allocatable :: test, condition, article, rig, acquisition
     character(len=:), allocatable :: author, checker
     integer  :: category = CATEGORY_DEVELOPMENT, level = LEVEL_COMPONENT, means = MC8_SIMULATION
     real(dp) :: tolerance = huge(1.0_dp)
     type(measurement), allocatable :: rows(:)
   contains
     procedure :: added     ! the rows of a monitor's data point
     procedure :: value     ! a statistic of a measurand
     procedure :: valid     ! every row valid, and checked by another than its author
     procedure :: printed   ! the header and the rows, one a line
  end type record

contains

  !===================================================================!
  ! Returns the samples of a measurand at the instants of a solution:
  ! its field evaluated there, at the first point of each instant of a
  ! manifold of time and space, a measurand being a field of time
  !===================================================================!

  function sampled(this, solution, points_per_instant) result(samples)

    class(measurand)    , intent(in) :: this
    type(discrete_field), intent(in) :: solution
    integer             , intent(in) :: points_per_instant
    real(dp), allocatable            :: samples(:)

    type(discrete_field)  :: values_h
    real(dp), allocatable :: v(:)

    values_h = this % field % at(solution)
    allocate(v(size(values_h % value)))
    call values_h % values(v)
    samples = v(1::points_per_instant)

  end function sampled

  !===================================================================!
  ! Returns a statistic of the samples, and the azimuth of the sample
  ! that is the least or the greatest: steady, their mean; vibratory,
  ! half their peak to peak
  !===================================================================!

  subroutine reduced(samples, azimuths, statistic, value, azimuth)

    real(dp), intent(in)  :: samples(:), azimuths(:)
    integer , intent(in)  :: statistic
    real(dp), intent(out) :: value, azimuth

    azimuth = 0.0_dp
    select case (statistic)
    case (STATISTIC_STEADY)
       value = sum(samples) / size(samples)
    case (STATISTIC_VIBRATORY)
       value = (maxval(samples) - minval(samples)) / 2.0_dp
    case (STATISTIC_LEAST)
       value   = minval(samples)
       azimuth = azimuths(minloc(samples, 1))
    case (STATISTIC_GREATEST)
       value   = maxval(samples)
       azimuth = azimuths(maxloc(samples, 1))
    case default
       error stop 'engineering_measure: a statistic is steady, vibratory, the least or the greatest'
    end select

  end subroutine reduced

  !===================================================================!
  ! Returns the governing limit of a monitor: the greatest of its lower
  ! limits and the least of its upper ones, each with the source and
  ! the document that set it. Without limits, the governing limit is
  ! no limit.
  !===================================================================!

  subroutine governing(this, lower, upper)

    class(monitor), intent(in)  :: this
    type(limit)   , intent(out) :: lower, upper

    integer :: k

    lower % document = 'none'
    upper % document = 'none'
    if (.not. allocated(this % limits)) return
    do k = 1, size(this % limits)
       if (this % limits(k) % lower > lower % lower) lower = this % limits(k)
       if (this % limits(k) % upper < upper % upper) upper = this % limits(k)
    end do

  end subroutine governing

  !===================================================================!
  ! Returns the samples past the governing limit, the alerts, and the
  ! source of the limit the first of them passes, zero where none does
  !===================================================================!

  subroutine exceeded(this, samples, alerts, source)

    class(monitor), intent(in)  :: this
    real(dp)      , intent(in)  :: samples(:)
    logical, allocatable, intent(out) :: alerts(:)
    integer       , intent(out) :: source

    type(limit) :: lower, upper
    integer     :: k

    call this % governing(lower, upper)
    alerts = samples < lower % lower .or. samples > upper % upper
    source = 0
    do k = 1, size(samples)
       if (.not. alerts(k)) cycle
       source = merge(lower % source, upper % source, samples(k) < lower % lower)
       return
    end do

  end subroutine exceeded

  !===================================================================!
  ! Adds to the record the data point of a monitor over the samples at
  ! the azimuths: its steady, vibratory, least and greatest rows, each
  ! with the certificate, the largest magnitude of the samples of the
  ! certificate, valid where that is within the record's tolerance,
  ! and the count of the samples past the governing limit
  !===================================================================!

  subroutine added(this, watched, samples, azimuths, certificate)

    class(record) , intent(inout) :: this
    type(monitor) , intent(in)    :: watched
    real(dp)      , intent(in)    :: samples(:), azimuths(:), certificate(:)

    type(measurement)    :: row
    logical, allocatable :: alerts(:)
    integer              :: statistic, source

    if (.not. allocated(this % rows)) allocate(this % rows(0))
    call watched % exceeded(samples, alerts, source)
    do statistic = STATISTIC_STEADY, STATISTIC_GREATEST
       row % measurand   = watched % quantity % name
       row % unit        = watched % quantity % unit
       row % grain       = GRAIN_DATA_POINT
       row % statistic   = statistic
       call reduced(samples, azimuths, statistic, row % value, row % azimuth)
       row % certificate = maxval(abs(certificate))
       row % valid       = row % certificate <= this % tolerance
       row % alerts      = count(alerts)
       row % source      = source
       this % rows = [this % rows, row]
    end do

  end subroutine added

  !===================================================================!
  ! Returns a statistic of a measurand from the record. Invalid input:
  ! a measurand or statistic the record has no row of.
  !===================================================================!

  real(dp) function value(this, name, statistic)

    class(record)   , intent(in) :: this
    character(len=*), intent(in) :: name
    integer         , intent(in) :: statistic

    integer :: k

    do k = 1, size(this % rows)
       if (this % rows(k) % measurand == name .and. this % rows(k) % statistic == statistic) then
          value = this % rows(k) % value
          return
       end if
    end do
    error stop 'engineering_measure: the record has no row of ' // name

  end function value

  !===================================================================!
  ! Returns whether the record is valid: every row's certificate within
  ! the tolerance, and a checker named who is not the author
  !===================================================================!

  logical function valid(this)

    class(record), intent(in) :: this

    valid = .false.
    if (.not. (allocated(this % author) .and. allocated(this % checker))) return
    if (len_trim(this % checker) == 0 .or. this % checker == this % author) return
    valid = all(this % rows % valid)

  end function valid

  !===================================================================!
  ! Prints the record: its header, then a row a line
  !===================================================================!

  subroutine printed(this)

    class(record), intent(in) :: this

    character(len=10), parameter :: statistic(4) = [character(len=10) :: 'steady', 'vibratory', 'least', &
         & 'greatest']
    character(len=9) , parameter :: source(0:5) = [character(len=9) :: '', 'facility', 'rig', 'article', &
         & 'manual', 'design']
    character(len=:), allocatable :: checker
    integer :: k

    checker = 'none'
    if (allocated(this % checker)) then
       if (len_trim(this % checker) > 0) checker = this % checker
    end if
    print '(a)', 'the record of ' // this % test // ', ' // this % condition
    print '(a)', '   article ' // this % article // '; rig ' // this % rig
    print '(a)', '   acquisition ' // this % acquisition
    print '(a, i0, a, i0, a, i0, a, es9.2)', '   category ', this % category, ', level ', this % level, &
         & ', means MC', this % means, ', tolerance of the certificate ', this % tolerance
    print '(a)', '   author ' // this % author // ', checker ' // checker // merge(', valid    ', ', not valid', &
         & this % valid())
    print '(3x, a30, a6, a11, a16, a8, a12, a6, a7, 1x, a)', 'measurand', 'unit', 'statistic', 'value', &
         & 'azimuth', 'certificate', 'valid', 'alerts', 'limit'
    do k = 1, size(this % rows)
       associate (r => this % rows(k))
         print '(3x, a30, a6, a11, es16.7, f8.1, es12.3, l6, i7, 1x, a)', r % measurand, r % unit, &
              & statistic(r % statistic), r % value, r % azimuth, r % certificate, r % valid, r % alerts, &
              & trim(source(r % source))
       end associate
    end do

  end subroutine printed

end module engineering_measure
