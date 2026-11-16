!=====================================================================!
! The distribution of the degrees of freedom over the images, as the
! stationary point of a Lagrangian.
!
! Euler, 1744: "nothing at all takes place in the universe in which
! some rule of maximum or minimum does not appear". The rule here is
! that the degrees of freedom lie uniformly along the axis of the
! image ranks, unless a law of the machine or of the user says
! otherwise.
!
! The points of a discretization, every body of a join alike, lie in
! their order and carry N degrees of freedom in all. The axis of the
! ranks [0, P] is cut at the integers into the images, the partition
! view: image r is the manifold [r - 1, r]. The cuts s_1 < ... <
! s_(P-1), counted in degrees of freedom, are the design all the
! images share, s_0 = 0 and s_P = N; image r owns the points whose
! degrees of freedom lie in [s_(r-1), s_r). The unknown n(sigma) on
! image r is the density of degrees of freedom along the axis of the
! ranks.
!
! On image r of speed c_r:
!
!      E_r[n] = int_(r-1)^r n(sigma)^2 / (2 c_r) dsigma
!      law      n - (s_r - s_(r-1)) = 0           lambda_r(sigma)
!
! and L = sum over r of (E_r + lambda_r law) + the terms of the
! scenario. The stationarity in n gives lambda_r = -n / c_r, minus the
! time image r takes for its share; the stationarity in the cuts makes
! that time the same on every image. Each scenario adds a law with
! its multiplier, or a term of the objective, never a rule:
!
!      scenario            term                                  multiplier
!      speeds              c_r in E_r                            -
!      preference          s_k - S = 0, a pin                    kappa = -dE/ds_k
!      memory              M(s_r) - M(s_(r-1)) - M_r <= 0         mu_r >= 0
!      a body whole        s_1 - B_1 <= 0, B_2 - s_2 <= 0         mu_r >= 0
!      communication       alpha gamma(s_r), each cut            -
!      a second phase      beta (V(s_r) - V(s_(r-1)))^2 / 2 c_r   -
!      migration           a (s_r - s_r^0)^2 / 2, each cut       -
!      an absent image     s_a - s_(a-1) <= 0                     mu_a >= 0
!
! M and V are the cumulative memory and second-phase work as functions
! of the cumulative degrees of freedom, B_1 and B_2 the ends of a body,
! gamma(s) the values a cut at s exchanges and alpha the time of one
! value exchanged per unit of time of one degree of freedom, a that of
! one degree of freedom moved.
!
! Hardware abstraction. The speeds c_r and the memory M_r are data of
! the machine, read by each image: its clock, the cores and the memory
! of its node shared among the images there, and the limit of its
! control group. With them in the Lagrangian the distribution adapts
! to the machine it runs on, with no case written for any machine.
!
! The design iteration of minimize finds the cuts, its stop the
! conditions of Karush, Kuhn and Tucker. Every scenario has a closed
! form, derived from those conditions, and the program prints the
! cuts' distance from it. The problem is static: each image is stated
! on two instants, as the cantilever is, and the law reads no
! derivative along time.
!=====================================================================!

program rank_distribution

  use util_precision          , only : dp
  use operation_manifold      , only : continuous_manifold, discrete_manifold, interval, region, points, nodes, &
       &                               parameter
  use operation_field         , only : continuous_field, discrete_field, integral, sqrt
  use operation_field         , only : operator(+), operator(-), operator(*), operator(/)
  use operation_lagrangian    , only : continuous_residual, continuous_lagrangian, discrete_lagrangian, &
       &                               operator(+), operator(*), minimize_together
  use operation_expansion     , only : expansion
  use operation_family        , only : dirk, chain
  use operation_finite_element, only : finite_element
  use operation_newton        , only : newton
  use operation_dense_direct  , only : dense_direct
  use operation_minimization  , only : discrete_minimizer

  implicit none

  ! the points of the Lagrangian distributed: a beam, a plate and a
  ! solid, of 10, 12 and 20 points with 6, 15 and 24 degrees of freedom
  integer , parameter :: counts(3) = [10, 12, 20], dofs(3) = [6, 15, 24]

  ! their memory and second-phase work per degree of freedom, and the
  ! bytes per degree of freedom, a row of its point's block
  real(dp), parameter :: memory(3) = [1.0_dp, 2.0_dp, 4.0_dp], phase(3) = [3.0_dp, 1.0_dp, 1.0_dp]
  real(dp), parameter :: bytes(3)  = 8.0_dp * dofs

  !-------------------------------------------------------------------!
  ! The terms a scenario adds to the Lagrangian, and its data
  !-------------------------------------------------------------------!

  type :: setting
     character(len=24)     :: name   = ''
     real(dp), allocatable :: speeds(:)          ! c_r
     real(dp), allocatable :: caps(:)            ! M_r, no law where absent
     real(dp)              :: density(3) = 0.0_dp ! memory per degree of freedom
     integer               :: pinned = 0         ! the cut a preference pins
     real(dp)              :: at     = 0.0_dp    ! its value
     logical               :: whole  = .false.   ! the plate on image 2
     real(dp)              :: alpha  = 0.0_dp    ! time of one value exchanged
     real(dp)              :: beta   = 0.0_dp    ! weight of the second phase
     real(dp)              :: moved  = 0.0_dp    ! time of one degree moved
     real(dp), allocatable :: before(:)          ! s^0, the cuts before
     integer               :: absent = 0         ! an image without capacity
  end type setting

  !-------------------------------------------------------------------!
  ! The machine each image runs on
  !-------------------------------------------------------------------!

  type :: machine
     real(dp), allocatable :: speed(:)    ! chained multiply-adds per nanosecond, measured
     real(dp), allocatable :: memory(:)   ! bytes available to the image
     integer , allocatable :: node(:)     ! the node, by its name
  end type machine

  real(dp)      :: N, ends(2)
  type(setting) :: case
  type(machine) :: hardware
  integer       :: P, k
  character(len=16) :: argument
  logical       :: alone

  N    = real(sum(counts * dofs), dp)
  ends = [real(counts(1) * dofs(1), dp), real(counts(1) * dofs(1) + counts(2) * dofs(2), dp)]

  ! with the argument machine, the machine's scenario alone
  alone = .false.
  if (command_argument_count() >= 1) then
     call get_command_argument(1, argument)
     alone = trim(argument) == 'machine'
  end if

  ! the uniform distribution on two, three and four images
  if (.not. alone) then
  do P = 2, 4
     call distributed(P, setting('uniform', speeds=unit(P)), [(real(k, dp) * N / real(P, dp), k = 1, P - 1)])
  end do

  ! each scenario on four images, against its closed form
  P = 4
  call distributed(P, setting('speeds', speeds=[1.0_dp, 2.0_dp, 1.0_dp, 1.0_dp]), [144.0_dp, 432.0_dp, 576.0_dp])
  call distributed(P, setting('preference', speeds=unit(P), pinned=1, at=ends(2)), [240.0_dp, 400.0_dp, 560.0_dp])
  call distributed(P, setting('memory', speeds=unit(P), caps=[(650.0_dp, k = 1, P)], density=memory), &
       & [225.0_dp, 395.0_dp, 557.5_dp])
  call distributed(P, setting('a body whole', speeds=unit(P), whole=.true.), [60.0_dp, 280.0_dp, 500.0_dp])
  call distributed(P, setting('communication', speeds=unit(P), alpha=20.0_dp), [150.0_dp, 320.0_dp, 510.0_dp])
  call distributed(P, setting('a second phase', speeds=unit(P), beta=1.0_dp), [135.0_dp, 330.0_dp, 525.0_dp])

  case = setting('migration', speeds=unit(P), moved=1.0_dp, before=[100.0_dp, 300.0_dp, 500.0_dp])
  call distributed(P, case, migrated(case % before, case % moved))

  call distributed(P, setting('an absent image', speeds=unit(P), absent=2), [240.0_dp, 240.0_dp, 480.0_dp])
  end if

  ! the machine this runs on: its images, or four sharing this node
  P = num_images()
  if (P == 1) P = 4
  hardware = machine_of(P)
  if (this_image() == 1) then
     write(*,'(a,i0,a)') ' the machine, ', P, ' images'
     write(*,'(a,*(f10.4))')  '   speed, per nanosecond     ', hardware % speed
     write(*,'(a,*(es10.3))') '   memory, bytes             ', hardware % memory
     write(*,'(a,*(i10))')    '   node                      ', hardware % node
  end if
  call distributed(P, setting('this machine', speeds=hardware % speed, caps=hardware % memory, density=bytes), &
       & speed_shares(hardware % speed))

contains

  !===================================================================!
  ! States the Lagrangian of each image under the scenario, minimizes
  ! their sum over the cuts, and prints the cuts, their distance from
  ! the closed form, the loads, the time of each image, the memory, the
  ! multipliers and the degrees of freedom each image owns
  !===================================================================!

  subroutine distributed(P, set, expected)

    integer      , intent(in) :: P
    type(setting), intent(in) :: set
    real(dp)     , intent(in) :: expected(:)

    type(continuous_manifold)   , allocatable :: omega(:)
    type(discrete_manifold)     , allocatable :: omega_h(:)
    type(continuous_lagrangian) , allocatable :: L(:)
    type(discrete_lagrangian)   , allocatable :: L_h(:)
    type(discrete_field)        , allocatable :: estimates(:), solutions(:)
    type(continuous_field)      , allocatable :: s(:)
    type(continuous_field)      :: rho, load, objective, rest
    type(continuous_residual)   :: law, rule
    type(discrete_minimizer)    :: M_h
    type(discrete_field)        :: chosen
    character(len=16)           :: names(P - 1), label
    real(dp)                    :: start(P - 1), found(P - 1), cut(0:P), share(P), resident(P), mu(P), time(P)
    integer                     :: owner, r, k, j, b
    logical                     :: converged

    ! the design: the cuts, from the uniform distribution or the pin
    do k = 1, P - 1
       write(names(k), '(a,i0)') 's', k
       start(k) = real(k, dp) * N / real(P, dp)
    end do
    if (set % pinned > 0) start(set % pinned) = set % at
    allocate(omega(P), omega_h(P), L(P), L_h(P), estimates(P), solutions(P), s(P - 1))

    do r = 1, P

       ! image r, its manifold and its cuts
       omega(r)   = continuous_manifold(time=interval(0.0_dp, 1.0_dp), &
            &                           space=region(interval(real(r - 1, dp), real(r, dp))), &
            &                           design=[(parameter(trim(names(k)), start(k)), k = 1, P - 1)])
       omega_h(r) = omega(r) % discretize(time=points(2), &
            &                             space=nodes(points([real(r - 1, dp), r - 0.5_dp, real(r, dp)]), 1), &
            &                             design=expansion(order=1))
       do k = 1, P - 1
          s(k) = omega(r) % coordinate(trim(names(k)))
       end do

       ! the load of the image, s_r - s_(r-1), and the law of its density
       load = loaded(r, P, s)
       rho  = omega(r) % unknown('n')
       law  = continuous_residual(omega(r), [rho - load])

       ! Euler's scalar of the image, with the terms of the scenario
       objective = rho * rho / (2.0_dp * set % speeds(r))
       if (r < P .and. set % alpha > 0.0_dp) objective = objective + set % alpha * s(r)
       if (r < P .and. set % moved > 0.0_dp) &
            & objective = objective + set % moved * (s(r) - set % before(r)) * (s(r) - set % before(r)) / 2.0_dp
       if (set % beta > 0.0_dp) &
            & objective = objective + set % beta * difference(r, P, s, phase) * difference(r, P, s, phase) &
            &                         / (2.0_dp * set % speeds(r))

       ! the Lagrangian of the image
       write(label, '(a,i0)') '_', r
       L(r) = integral(objective, over=omega(r)) + law % multiplier('lambda' // trim(label)) * law

       ! the laws of the scenario, each with its multiplier
       if (set % pinned > 0 .and. r == 1) then
          rule = continuous_residual(omega(r) % design(), [s(set % pinned) - set % at])
          L(r) = L(r) + rule % multiplier('kappa') * rule
       end if
       if (allocated(set % caps)) then
          rule = continuous_residual(omega(r) % design(), [difference(r, P, s, set % density) - set % caps(r)], &
               &                     inequality=.true.)
          L(r) = L(r) + rule % multiplier('mu' // trim(label)) * rule
       end if
       if (set % whole .and. r == 1) then
          rule = continuous_residual(omega(r) % design(), [s(1) - ends(1)], inequality=.true.)
          L(r) = L(r) + rule % multiplier('mu' // trim(label)) * rule
       end if
       if (set % whole .and. r == 2) then
          rule = continuous_residual(omega(r) % design(), [ends(2) - s(2)], inequality=.true.)
          L(r) = L(r) + rule % multiplier('mu' // trim(label)) * rule
       end if
       if (set % absent == r) then
          rule = continuous_residual(omega(r) % design(), [s(r) - s(r - 1)], inequality=.true.)
          L(r) = L(r) + rule % multiplier('mu' // trim(label)) * rule
       end if

       ! the discrete counterparts, the estimate the load at the start
       L_h(r) = L(r) % discretize(omega_h(r), time=chain([dirk(2), dirk(2)], from=[1, 2]), &
            &                     space=finite_element(degree=1))
       cut(0) = 0.0_dp
       cut(P) = N
       cut(1:P - 1) = start
       rest = continuous_field(omega(r), [(cut(r) - cut(r - 1)) + 0.0_dp * s(1)])
       estimates(r) = rest % discretize(omega_h(r))

    end do

    ! the stationary point of the sum over the images
    M_h = discrete_minimizer(L_h(1), newton(dense_direct()), design_iterations=100)
    call minimize_together(L_h, estimates, solutions, by=M_h, converged=converged)

    ! the cuts, the loads, the memory, the time of each image and the
    ! multipliers of its laws
    chosen = solutions(1) % fields(names)
    found  = [(chosen % value(1, k), k = 1, P - 1)]
    cut(1:P - 1) = found
    mu = 0.0_dp
    do r = 1, P
       share(r) = cut(r) - cut(r - 1)
       resident(r)  = cumulative(cut(r), set % density) - cumulative(cut(r - 1), set % density)
       write(label, '(a,i0)') 'lambda_', r
       chosen  = solutions(r) % fields([label])
       time(r) = -chosen % value(chosen % num_points(), 1)
       write(label, '(a,i0)') 'mu_', r
       if (any(solutions(r) % name == label)) then
          chosen = solutions(r) % fields([label])
          mu(r)  = chosen % value(1, 1)
       end if
    end do

    ! image 1 prints them
    if (this_image() == 1) then
       write(*,'(a,a,a,i0,a,l1)') ' ', trim(set % name), ', P = ', P, ', converged ', converged
       write(*,'(a,*(f10.4))')  '   cuts                      ', found
       write(*,'(a,es10.3)')    '   |cuts - closed form|      ', maxval(abs(found - expected))
       write(*,'(a,*(f10.4))')  '   loads                     ', share
       write(*,'(a,*(es10.3))') '   time, -lambda             ', time
       if (allocated(set % caps)) write(*,'(a,*(es10.3))') '   memory                    ', resident
       if (set % beta > 0.0_dp) write(*,'(a,*(f10.4))') '   second-phase work         ', &
            & [(cumulative(cut(r), phase) - cumulative(cut(r - 1), phase), r = 1, P)]
       if (any(mu /= 0.0_dp)) write(*,'(a,*(f10.4))') '   mu by image               ', mu
       if (set % pinned > 0) then
          chosen = solutions(1) % fields(['kappa'])
          write(*,'(a,f10.4,a,f10.4)') '   kappa ', chosen % value(1, 1), ', its closed form ', &
               & -(share(1) / set % speeds(1) - share(2) / set % speeds(2))
       end if
    end if

    ! the points to the images: a point's degrees of freedom about its
    ! middle, owned by the image whose interval holds the middle
    share = 0.0_dp
    j = 0
    do b = 1, 3
       do k = 1, counts(b)
          owner = 1 + count(cut(1:P - 1) <= real(j, dp) + 0.5_dp * dofs(b))
          share(owner) = share(owner) + real(dofs(b), dp)
          j = j + dofs(b)
       end do
    end do
    if (this_image() == 1) write(*,'(a,*(f10.4))') '   degrees of freedom owned  ', share

  end subroutine distributed

  !===================================================================!
  ! Returns the load of image r, s_r - s_(r-1), as a field of the cuts
  !===================================================================!

  function loaded(r, P, s) result(d)

    integer               , intent(in) :: r, P
    type(continuous_field), intent(in) :: s(:)
    type(continuous_field)             :: d

    if (r == 1) then
       d = s(1) - 0.0_dp
    else if (r == P) then
       d = N - s(P - 1)
    else
       d = s(r) - s(r - 1)
    end if

  end function loaded

  !===================================================================!
  ! Returns the quantity of density per degree of freedom given that
  ! image r holds, X(s_r) - X(s_(r-1)), as a field of the cuts
  !===================================================================!

  function difference(r, P, s, density) result(d)

    integer               , intent(in) :: r, P
    type(continuous_field), intent(in) :: s(:)
    real(dp)              , intent(in) :: density(3)
    type(continuous_field)             :: d

    if (r == 1) then
       d = accumulated(s(1), density)
    else if (r == P) then
       d = cumulative(N, density) - accumulated(s(P - 1), density)
    else
       d = accumulated(s(r), density) - accumulated(s(r - 1), density)
    end if

  end function difference

  !===================================================================!
  ! Returns X(z), the quantity on the first z degrees of freedom, as a
  ! field of a cut z and as a number of a count. The density changes
  ! at the ends of the bodies, each change entering by the ramp
  ! (t + |t|) / 2 of the distance past its end
  !===================================================================!

  function accumulated(z, density) result(X)

    type(continuous_field), intent(in) :: z
    real(dp)              , intent(in) :: density(3)
    type(continuous_field)             :: X

    X = density(1) * z + (density(2) - density(1)) * ramp(z - ends(1)) &
         &             + (density(3) - density(2)) * ramp(z - ends(2))

  end function accumulated

  function ramp(t) result(h)
    type(continuous_field), intent(in) :: t
    type(continuous_field)             :: h
    h = (t + sqrt(t * t)) / 2.0_dp
  end function ramp

  pure real(dp) function cumulative(z, density)
    real(dp), intent(in) :: z, density(3)
    cumulative = density(1) * z + (density(2) - density(1)) * max(0.0_dp, z - ends(1)) &
         &     + (density(3) - density(2)) * max(0.0_dp, z - ends(2))
  end function cumulative

  !===================================================================!
  ! Returns the machine of P images. Each image measures its own speed,
  ! all of them at once, so that each measures what the others and any
  ! other task leave it, and reads its node: the memory available, the
  ! limit of its control group, and the name of the node. The images'
  ! records are summed into every image, and the memory of a node is
  ! shared among the images there. On one image the P images share this
  ! node, each the speed measured times its share of the cores.
  !===================================================================!

  function machine_of(P) result(this)

    integer, intent(in) :: P
    type(machine)       :: this

    real(dp) :: speed(P), cores, available(P), name(P)
    integer  :: r, here

    ! this image's speed and node
    speed     = 0.0_dp
    available = 0.0_dp
    name      = 0.0_dp
    cores     = count_of('/proc/cpuinfo', 'processor')
    if (num_images() == 1) then
       speed     = measured_rate() * min(1.0_dp, cores / real(P, dp))
       available = node_memory()
       name      = node_name()
    else
       sync all
       speed(this_image())     = measured_rate()
       available(this_image()) = node_memory()
       name(this_image())      = node_name()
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

  end function machine_of

  !===================================================================!
  ! Returns the rate of a chain of multiply-adds, each reading the one
  ! before, per nanosecond. The chain doubles until it takes at least a
  ! thousand ticks of the clock and the kernel's time slice, so that
  ! the share the scheduler gives this image is averaged, not sampled
  !===================================================================!

  real(dp) function measured_rate() result(rate)

    integer(8) :: begun, ended, per_second, links
    real(dp)   :: slice, x

    ! the least time: the kernel's round-robin slice, in seconds
    slice = read_number('/proc/sys/kernel/sched_rr_timeslice_ms', '') / 1.0e3_dp
    links = 1024

    ! the chain, doubled until it lasts long enough
    ! the start read from the clock, so that no compiler folds the chain
    do
       call system_clock(begun)
       x = 1.0_dp + 1.0e-9_dp * real(mod(begun, 7_8), dp)
       call system_clock(begun, per_second)
       call chained(x, links)
       call system_clock(ended)
       if (ended - begun >= 1000 .and. real(ended - begun, dp) / real(per_second, dp) >= slice) exit
       links = 2 * links
    end do
    if (x < 0.0_dp) print *, x
    rate = real(links, dp) / (1.0e9_dp * real(ended - begun, dp) / real(per_second, dp))

  end function measured_rate

  subroutine chained(x, links)
    !GCC$ ATTRIBUTES noinline :: chained
    real(dp)  , intent(inout) :: x
    integer(8), intent(in)    :: links
    integer(8)                :: k
    do k = 1, links
       x = x * 0.999999_dp + 1.0e-6_dp
    end do
  end subroutine chained

  !===================================================================!
  ! Returns the bytes available on this node: the memory the kernel
  ! states available, at most the limit of the control group
  !===================================================================!

  real(dp) function node_memory() result(available)

    real(dp) :: limit

    available = 1024.0_dp * read_number('/proc/meminfo', 'MemAvailable:')
    limit     = read_number('/sys/fs/cgroup/memory.max', '')
    if (limit > 0.0_dp) available = min(available, limit)

  end function node_memory

  !===================================================================!
  ! Returns the name of this node as a number, the same on every image
  ! of the node: its characters as the digits of a base 131
  !===================================================================!

  real(dp) function node_name() result(code)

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

  end function node_name

  !===================================================================!
  ! Returns the number after the key on the first line of a file that
  ! begins with it, the first line's where the key is empty, and zero
  ! where the file or the key is absent
  !===================================================================!

  real(dp) function read_number(file, key) result(value)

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

  end function read_number

  !===================================================================!
  ! Returns the number of lines of a file that begin with the key
  !===================================================================!

  real(dp) function count_of(file, key) result(total)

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

  end function count_of

  !===================================================================!
  ! Returns the unit speeds of P images
  !===================================================================!

  pure function unit(P) result(c)
    integer, intent(in) :: P
    real(dp)            :: c(P)
    c = 1.0_dp
  end function unit

  !===================================================================!
  ! Returns the cuts at which each image's load is its share of the
  ! speed, the stationary point where no memory law is active
  !===================================================================!

  pure function speed_shares(c) result(s)
    real(dp), intent(in) :: c(:)
    real(dp)             :: s(size(c) - 1)
    integer              :: k
    s = [(N * sum(c(1:k)) / sum(c), k = 1, size(c) - 1)]
  end function speed_shares

  !===================================================================!
  ! Returns the cuts that migration from s^0 makes stationary on images
  ! of unit speed, (2 + a) s_r - s_(r-1) - s_(r+1) = a s_r^0 with s_0 =
  ! 0 and s_P = N, by elimination of the tridiagonal system
  !===================================================================!

  pure function migrated(before, a) result(s)

    real(dp), intent(in) :: before(:), a
    real(dp)             :: s(size(before)), diagonal(size(before)), side(size(before))
    integer              :: k, m

    ! the system: the diagonal, and the right side with s_P = N
    m        = size(before)
    diagonal = 2.0_dp + a
    side     = a * before
    side(m)  = side(m) + N

    ! forward elimination, then back substitution
    do k = 2, m
       diagonal(k) = diagonal(k) - 1.0_dp / diagonal(k - 1)
       side(k)     = side(k) + side(k - 1) / diagonal(k - 1)
    end do
    s(m) = side(m) / diagonal(m)
    do k = m - 1, 1, -1
       s(k) = (side(k) + s(k + 1)) / diagonal(k)
    end do

  end function migrated

end program rank_distribution
