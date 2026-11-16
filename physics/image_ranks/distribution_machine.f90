!=====================================================================!
! The machine's side of the distribution: what the hardware brings to
! the partition Lagrangian, as quantities on the image axis.
!
! The supply comes from the machine: the speed of each processing
! image, the memory of its node shared among the images there, the
! images without capacity, the time of a value exchanged and of a
! degree of freedom moved, and the power of its cores under a cap. The
! demand comes from the program (distribution_program); the partition
! Lagrangian pairs the two, and neither can be read from the other: the
! program knows no speed, and the machine no degree of freedom.
!
!      supply                        on the image axis          from
!      speed c_r                     the metric of the axis     a chain of multiply-adds, measured
!      memory M_r                    per image                  the node, shared among its images
!      absent images                 capacity zero              the launcher
!      exchange time                 per value                  the network
!      move time                     per degree of freedom      the network
!      power k f^3, cap W            per image, in all          the cores and the supply of power
!      a competing process           its share of one image     another program on the same core
!
! A competing process occupies a share o(t) of one image, modelled as
! o(t) = o_max (1 - cos(2 pi t / T)) / 2 over its period T, so that the
! image's capacity at time t is its speed times 1 - o(t): the chosen
! model, the share of the core the process takes (a scheduler of fair
! shares would give 1 / (1 + o) instead). The peak o_max < 1, since
! an image of no capacity is the absent image.
!
! Each image measures its own speed, all of them at once, so that each
! measures the capacity that the other images and any other task leave
! free. With these in the Lagrangian the distribution adapts to the
! machine it runs on, with no case written for any machine.
!=====================================================================!

module distribution_machine

  use util_precision, only : dp

  implicit none

  private
  public :: machine_supply, uniform_machine, measured_machine

  !-------------------------------------------------------------------!
  ! The machine's supply: each image's speed and memory, and the times
  ! and the power the network and the cores impose
  !-------------------------------------------------------------------!

  type :: machine_supply
     real(dp), allocatable :: speed(:)                ! c_r, chained multiply-adds per unit of time
     real(dp), allocatable :: memory(:)               ! M_r, bytes available to image r
     integer , allocatable :: node(:)                 ! the node of image r, by its first image
     logical , allocatable :: absent(:)               ! an image without capacity
     real(dp)              :: exchange_time = 0.0_dp  ! the time of one value exchanged, in times of one degree of freedom
     real(dp)              :: move_time     = 0.0_dp  ! the time of one degree of freedom moved
     real(dp)              :: power_scale   = 1.0_dp  ! k, the power of an image at unit frequency
     real(dp)              :: power_cap     = 0.0_dp  ! W, the power of all the images at most
     integer               :: occupied      = 0       ! the image a competing process shares, none where 0
     real(dp)              :: occupancy_peak   = 0.0_dp  ! o_max, the largest share of it the process takes
     real(dp)              :: occupancy_period = 1.0_dp  ! T, the period of the share
   contains
     procedure :: image_count
     procedure :: without_capacity
     procedure :: image_capacities
     procedure :: occupancy
     procedure :: machine_at_instant
  end type machine_supply

contains

  !===================================================================!
  ! Returns the number of images, and whether image r has no capacity
  !===================================================================!

  pure integer function image_count(this)
    class(machine_supply), intent(in) :: this
    image_count = size(this % speed)
  end function image_count

  pure logical function without_capacity(this, r)
    class(machine_supply), intent(in) :: this
    integer              , intent(in) :: r
    without_capacity = .false.
    if (allocated(this % absent)) without_capacity = this % absent(r)
  end function without_capacity

  !===================================================================!
  ! Returns the capacity of every image: its speed, zero where it is
  ! absent, the metric of the image axis
  !===================================================================!

  pure function image_capacities(this) result(c)
    class(machine_supply), intent(in) :: this
    real(dp)                          :: c(size(this % speed))
    integer                           :: r
    c = [(merge(0.0_dp, this % speed(r), this % without_capacity(r)), r = 1, size(this % speed))]
  end function image_capacities

  !===================================================================!
  ! Returns o(t), the share of its image the competing process takes at
  ! time t
  !===================================================================!

  pure real(dp) function occupancy(this, t)
    class(machine_supply), intent(in) :: this
    real(dp)             , intent(in) :: t
    real(dp), parameter               :: pi = acos(-1.0_dp)
    occupancy = this % occupancy_peak * (1.0_dp - cos(2.0_dp * pi * t / this % occupancy_period)) / 2.0_dp
  end function occupancy

  !===================================================================!
  ! Returns the machine as measured at time t: the occupied image's
  ! speed times 1 - o(t), every other quantity as it is
  !===================================================================!

  pure function machine_at_instant(this, t) result(now)
    class(machine_supply), intent(in) :: this
    real(dp)             , intent(in) :: t
    type(machine_supply)              :: now
    now = this
    if (this % occupied > 0) now % speed(this % occupied) = this % speed(this % occupied) * (1.0_dp - this % occupancy(t))
    now % occupied = 0
  end function machine_at_instant

  !===================================================================!
  ! Returns a machine of P images of unit speed
  !===================================================================!

  pure function uniform_machine(P) result(this)
    integer, intent(in)  :: P
    type(machine_supply) :: this
    integer              :: r
    this % speed = [(1.0_dp, r = 1, P)]
  end function uniform_machine

  !===================================================================!
  ! Returns the machine of P images, measured. Each image measures its
  ! own speed, all of them at once, and reads its node: the memory
  ! available, the limit of its control group, and the name of the
  ! node. The images' records are summed into every image, and the
  ! memory of a node is shared among the images there. On one image the
  ! P images share this node, each the speed measured times its share
  ! of the cores.
  !===================================================================!

  function measured_machine(P) result(this)

    integer, intent(in)  :: P
    type(machine_supply) :: this

    real(dp) :: speed(P), cores, available(P), name(P)
    integer  :: r, here

    ! this image's speed and node
    speed     = 0.0_dp
    available = 0.0_dp
    name      = 0.0_dp
    cores     = lines_beginning_with('/proc/cpuinfo', 'processor')
    if (num_images() == 1) then
       speed     = chained_multiply_add_rate() * min(1.0_dp, cores / real(P, dp))
       available = available_node_memory()
       name      = node_name_code()
    else
       sync all
       speed(this_image())     = chained_multiply_add_rate()
       available(this_image()) = available_node_memory()
       name(this_image())      = node_name_code()
       call co_sum(speed)
       call co_sum(available)
       call co_sum(name)
    end if

    ! each image's share of its node's memory
    allocate(this % speed(P), this % memory(P), this % node(P))
    do r = 1, P
       here = count(name == name(r))
       this % speed(r)  = speed(r)
       this % memory(r) = available(r) / real(here, dp)
       this % node(r)   = findloc(name, name(r), dim=1)
    end do

  end function measured_machine

  !===================================================================!
  ! Returns the rate of a chain of multiply-adds, each reading the one
  ! before, per nanosecond. The chain doubles until it takes at least a
  ! thousand ticks of the clock and the kernel's time slice, so that
  ! the share the scheduler gives this image is averaged, not sampled
  !===================================================================!

  real(dp) function chained_multiply_add_rate() result(rate)

    integer(8) :: begun, ended, per_second, links
    real(dp)   :: slice, x

    ! the least time: the kernel's round-robin slice, in seconds
    slice = number_after_key('/proc/sys/kernel/sched_rr_timeslice_ms', '') / 1.0e3_dp
    links = 1024

    ! the chain, doubled until it lasts long enough; the start read from
    ! the clock, so that no compiler folds the chain
    do
       call system_clock(begun)
       x = 1.0_dp + 1.0e-9_dp * real(mod(begun, 7_8), dp)
       call system_clock(begun, per_second)
       call multiply_add_chain(x, links)
       call system_clock(ended)
       if (ended - begun >= 1000 .and. real(ended - begun, dp) / real(per_second, dp) >= slice) exit
       links = 2 * links
    end do
    if (x < 0.0_dp) print *, x
    rate = real(links, dp) / (1.0e9_dp * real(ended - begun, dp) / real(per_second, dp))

  end function chained_multiply_add_rate

  subroutine multiply_add_chain(x, links)
    !GCC$ ATTRIBUTES noinline :: multiply_add_chain
    real(dp)  , intent(inout) :: x
    integer(8), intent(in)    :: links
    integer(8)                :: k
    do k = 1, links
       x = x * 0.999999_dp + 1.0e-6_dp
    end do
  end subroutine multiply_add_chain

  !===================================================================!
  ! Returns the bytes available on this node: the memory the kernel
  ! states available, at most the limit of the control group
  !===================================================================!

  real(dp) function available_node_memory() result(available)

    real(dp) :: limit

    available = 1024.0_dp * number_after_key('/proc/meminfo', 'MemAvailable:')
    limit     = number_after_key('/sys/fs/cgroup/memory.max', '')
    if (limit > 0.0_dp) available = min(available, limit)

  end function available_node_memory

  !===================================================================!
  ! Returns the name of this node as a number, the same on every image
  ! of the node: its characters as the digits of a base 131
  !===================================================================!

  real(dp) function node_name_code() result(code)

    character(len=256) :: line
    integer            :: unit, status, k

    code = 0.0_dp
    open(newunit=unit, file='/proc/sys/kernel/hostname', action='read', iostat=status)
    if (status /= 0) return
    read(unit, '(a)', iostat=status) line
    close(unit)
    do k = 1, len_trim(line)
       code = mod(131.0_dp * code + real(ichar(line(k:k)), dp), 2.0_dp**40)
    end do

  end function node_name_code

  !===================================================================!
  ! Returns the number after the key on the first line of a file that
  ! begins with it, the first line's where the key is empty, and zero
  ! where the file or the key is absent
  !===================================================================!

  real(dp) function number_after_key(file, key) result(value)

    character(len=*), intent(in) :: file, key
    character(len=256)           :: line
    integer                      :: unit, status

    value = 0.0_dp
    open(newunit=unit, file=file, action='read', iostat=status)
    if (status /= 0) return
    do
       read(unit, '(a)', iostat=status) line
       if (status /= 0) exit
       if (len(key) == 0) then
          read(line, *, iostat=status) value
          if (status /= 0) value = 0.0_dp
          exit
       end if
       if (index(line, key) == 1) then
          read(line(len(key) + 1:), *, iostat=status) value
          exit
       end if
    end do
    close(unit)

  end function number_after_key

  !===================================================================!
  ! Returns the number of lines of a file that begin with the key
  !===================================================================!

  real(dp) function lines_beginning_with(file, key) result(total)

    character(len=*), intent(in) :: file, key
    character(len=256)           :: line
    integer                      :: unit, status

    total = 0.0_dp
    open(newunit=unit, file=file, action='read', iostat=status)
    if (status /= 0) return
    do
       read(unit, '(a)', iostat=status) line
       if (status /= 0) exit
       if (index(line, key) == 1) total = total + 1.0_dp
    end do
    close(unit)

  end function lines_beginning_with

end module distribution_machine
