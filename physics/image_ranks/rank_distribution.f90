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
! and L = sum over r of (E_r + lambda_r law), with the objectives and
! the constraints of the scenario. The stationarity in n gives lambda_r
! = -n / c_r, minus the time image r takes for its share; the
! stationarity in the cuts makes that time the same on every image.
! Each scenario adds a constraint with its multiplier, or an
! objective, never a rule. They are written from the catalogue of
! objectives and constraints on the manifold of an image,
! distribution_catalogue:
!
!      scenario            from the catalogue                     multiplier
!      speeds              c_r in load_energy                     -
!      preference          pinned_cut, s_k - S = 0                kappa = -dE/ds_k
!      memory              memory_capacity, M(s_r) - M(s_(r-1)) <= M_r   mu_r >= 0
!      a body undivided    undivided_body, s_1 <= B_1, s_2 >= B_2  mu_r >= 0
!      communication       exchange_volume, alpha s_r, each cut   -
!      a second phase      phase_energy, beta V^2 / 2 c_r         -
!      migration           migration_cost, a (s_r - s_r^0)^2 / 2  -
!      an absent image     absent_image, s_a - s_(a-1) <= 0       mu_a >= 0
!
! M and V are the cumulative memory and second-phase work as functions
! of the cumulative degrees of freedom, B_1 and B_2 the ends of a body,
! alpha s_r the values a cut at s_r exchanges, alpha the time of one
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
  use operation_field         , only : continuous_field, discrete_field, integral
  use operation_field         , only : operator(+), operator(-), operator(*), operator(/)
  use operation_lagrangian    , only : continuous_residual, continuous_lagrangian, discrete_lagrangian, &
       &                               operator(+), operator(*), minimize_together
  use operation_expansion     , only : expansion
  use operation_family        , only : dirk, chain
  use operation_finite_element, only : finite_element
  use operation_newton        , only : newton
  use operation_dense_direct  , only : dense_direct
  use operation_minimization  , only : discrete_minimizer
  use distribution_catalogue  , only : ranked_image, any_design, any_objective, any_constraint, &
       &                               cut_position, time_bound, image_frequency, &
       &                               load_energy, makespan, exchange_volume, migration_cost, phase_energy, &
       &                               density_law, pinned_cut, memory_capacity, undivided_body, absent_image, &
       &                               image_time, power_cap

  implicit none

  ! the points of the Lagrangian distributed: a beam, a plate and a
  ! solid, of 10, 12 and 20 points with 6, 15 and 24 degrees of freedom
  integer , parameter :: counts(3) = [10, 12, 20], dofs(3) = [6, 15, 24]

  ! their memory and second-phase work per degree of freedom, and the
  ! bytes per degree of freedom, a row of its point's block
  real(dp), parameter :: memory(3) = [1.0_dp, 2.0_dp, 4.0_dp], phase(3) = [3.0_dp, 1.0_dp, 1.0_dp]
  real(dp), parameter :: bytes(3)  = 8.0_dp * dofs

  !-------------------------------------------------------------------!
  ! A scenario: the speeds of its images, and the design variables,
  ! the objectives and the constraints it adds to the uniform
  ! distribution's, a minimization statement
  !-------------------------------------------------------------------!

  type :: scenario
     character(len=24)                 :: name = ''
     real(dp)            , allocatable :: speeds(:)        ! c_r
     type(any_design)    , allocatable :: designs(:)
     type(any_objective) , allocatable :: objectives(:)
     type(any_constraint), allocatable :: constraints(:)
  end type scenario

  !-------------------------------------------------------------------!
  ! The machine each image runs on
  !-------------------------------------------------------------------!

  type :: machine
     real(dp), allocatable :: speed(:)    ! chained multiply-adds per nanosecond, measured
     real(dp), allocatable :: memory(:)   ! bytes available to the image
     integer , allocatable :: node(:)     ! the node, by its name
  end type machine

  real(dp)      :: N, ends(2)
  real(dp)      :: before(3)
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
     call distributed(P, scenario('uniform', unit(P)), [(real(k, dp) * N / real(P, dp), k = 1, P - 1)])
  end do

  ! each scenario on four images, a list of models, against its closed form
  P = 4
  call distributed(P, scenario('speeds', [1.0_dp, 2.0_dp, 1.0_dp, 1.0_dp]), [144.0_dp, 432.0_dp, 576.0_dp])

  call distributed(P, scenario('preference', unit(P), constraints=[any_constraint(pinned_cut(cut=1, at=ends(2)))]), &
       & [240.0_dp, 400.0_dp, 560.0_dp])

  call distributed(P, scenario('memory', unit(P), &
       &                       constraints=[any_constraint(memory_capacity([(650.0_dp, k = 1, P)], memory, ends))]), &
       & [225.0_dp, 395.0_dp, 557.5_dp])

  call distributed(P, scenario('a body undivided', unit(P), &
       &                       constraints=[any_constraint(undivided_body(image=2, first=ends(1), last=ends(2)))]), &
       & [60.0_dp, 280.0_dp, 500.0_dp])

  call distributed(P, scenario('communication', unit(P), objectives=[any_objective(exchange_volume(alpha=20.0_dp))]), &
       & [150.0_dp, 320.0_dp, 510.0_dp])

  call distributed(P, scenario('a second phase', unit(P), objectives=[any_objective(phase_energy(1.0_dp, phase, ends))]), &
       & [135.0_dp, 330.0_dp, 525.0_dp])

  before = [100.0_dp, 300.0_dp, 500.0_dp]
  call distributed(P, scenario('migration', unit(P), objectives=[any_objective(migration_cost(moved=1.0_dp, before=before))]), &
       & migrated(before, 1.0_dp))

  call distributed(P, scenario('an absent image', unit(P), constraints=[any_constraint(absent_image(image=2))]), &
       & [240.0_dp, 240.0_dp, 480.0_dp])

  ! the makespan, by the epigraph: the time bound T, each image's time
  ! at most T; mu_time_r = c_r / sum of c, and T = N / sum of c
  call distributed(P, scenario('makespan', [1.0_dp, 2.0_dp, 1.0_dp, 1.0_dp], &
       &                       designs=[any_design(time_bound())], objectives=[any_objective(makespan())], &
       &                       constraints=[any_constraint(image_time())]), [144.0_dp, 432.0_dp, 576.0_dp])

  ! the frequencies under a power cap of 32, k = 1: f_r = 2, and
  ! mu_power = E / (3 W) = 32400 / 96 = 337.5
  call distributed(P, scenario('power', unit(P), designs=[any_design(image_frequency())], &
       &                       constraints=[any_constraint(power_cap(scale=1.0_dp, cap=32.0_dp))]), &
       & [180.0_dp, 360.0_dp, 540.0_dp])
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
  call distributed(P, scenario('this machine', hardware % speed, &
       &                       constraints=[any_constraint(memory_capacity(hardware % memory, bytes, ends))]), &
       & speed_shares(hardware % speed))

contains

  !===================================================================!
  ! States the Lagrangian of each image under the scenario, minimizes
  ! their sum over the cuts, and prints the cuts, their distance from
  ! the closed form, the loads, the time of each image, the memory, the
  ! multipliers and the degrees of freedom each image owns
  !===================================================================!

  subroutine distributed(P, setup, expected)

    integer      , intent(in) :: P
    type(scenario), intent(in) :: setup
    real(dp)     , intent(in) :: expected(:)

    type(continuous_manifold)   , allocatable :: omega(:)
    type(discrete_manifold)     , allocatable :: omega_h(:)
    type(continuous_lagrangian) , allocatable :: L(:)
    type(discrete_lagrangian)   , allocatable :: L_h(:)
    type(discrete_field)        , allocatable :: estimates(:), solutions(:)
    type(continuous_field)      , allocatable :: s(:)
    type(any_design)            , allocatable :: designs(:)
    type(any_objective)         , allocatable :: objectives(:)
    type(any_constraint)        , allocatable :: constraints(:)
    type(continuous_field)      :: integrand, rest
    type(continuous_residual)   :: c
    type(ranked_image)          :: image
    type(discrete_minimizer)    :: M_h
    type(discrete_field)        :: chosen
    character(len=16)           , allocatable :: coordinates(:), more(:)
    real(dp)                    , allocatable :: starts(:), added(:)
    character(len=16)           :: names(P - 1), label
    real(dp)                    :: start(P - 1), found(P - 1), cut(0:P), share(P), mu(P), time(P)
    integer                     :: owner, r, k, j, b, m
    logical                     :: converged, first

    ! the design space: the cut positions, then the scenario's design
    ! variables, each declaring its coordinates and their start
    designs = [any_design(cut_position())]
    if (allocated(setup % designs)) designs = [designs, setup % designs]
    allocate(coordinates(0), starts(0))
    do m = 1, size(designs)
       call designs(m) % entry % declared(P, N, setup % speeds, more, added)
       coordinates = [coordinates, more]
       starts      = [starts, added]
    end do

    ! the uniform distribution's objective and constraint, then the
    ! scenario's
    objectives  = [any_objective(load_energy())]
    constraints = [any_constraint(density_law())]
    if (allocated(setup % objectives))  objectives  = [objectives, setup % objectives]
    if (allocated(setup % constraints)) constraints = [constraints, setup % constraints]
    do m = 1, size(constraints)
       call constraints(m) % entry % started(coordinates, starts)
    end do

    ! the cuts, their names and their start
    names = coordinates(1:P - 1)
    start = starts(1:P - 1)
    allocate(omega(P), omega_h(P), L(P), L_h(P), estimates(P), solutions(P), s(P - 1))

    do r = 1, P

       ! image r, its manifold and its cuts
       omega(r)   = continuous_manifold(time=interval(0.0_dp, 1.0_dp), &
            &                           space=region(interval(real(r - 1, dp), real(r, dp))), &
            &                           design=[(parameter(trim(coordinates(k)), starts(k)), k = 1, size(starts))])
       omega_h(r) = omega(r) % discretize(time=points(2), &
            &                             space=nodes(points([real(r - 1, dp), r - 0.5_dp, real(r, dp)]), 1), &
            &                             design=expansion(order=1))
       do k = 1, P - 1
          s(k) = omega(r) % coordinate(trim(names(k)))
       end do

       ! the image: its density, declared on its manifold first, then
       ! its manifold, speed and cuts
       rest  = omega(r) % unknown('n')
       image = ranked_image(r=r, P=P, total=N, speed=setup % speeds(r), omega=omega(r), density=rest, &
            &               rate=setup % speeds(r) + 0.0_dp * s(1), s=s)

       ! the rate c_r, scaled by the design variables that vary it
       do m = 1, size(designs)
          call designs(m) % entry % scaled(image)
       end do

       ! each constraint that restricts the image, paired with its multiplier
       first = .true.
       do m = 1, size(constraints)
          if (.not. constraints(m) % entry % restricts(image)) cycle
          c = constraints(m) % entry % residual(image)
          if (first) then
             L(r) = c % multiplier(constraints(m) % entry % multiplier(image)) * c
          else
             L(r) = L(r) + c % multiplier(constraints(m) % entry % multiplier(image)) * c
          end if
          first = .false.
       end do

       ! the objective, the integral of the objectives' integrands
       integrand = objectives(1) % entry % integrand(image)
       do m = 2, size(objectives)
          integrand = integrand + objectives(m) % entry % integrand(image)
       end do
       L(r) = integral(integrand, over=omega(r)) + L(r)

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
       write(label, '(a,i0)') 'lambda_', r
       chosen  = solutions(r) % fields([label])
       time(r) = -chosen % value(chosen % num_points(), 1)
       do k = 1, size(solutions(r) % name)
          if (index(solutions(r) % name(k), 'mu_') /= 1) cycle
          chosen = solutions(r) % fields([solutions(r) % name(k)])
          mu(r)  = mu(r) + chosen % value(1, 1)
       end do
    end do

    ! image 1 prints them
    if (this_image() == 1) then
       write(*,'(a,a,a,i0,a,l1)') ' ', trim(setup % name), ', P = ', P, ', converged ', converged
       do m = 2, size(designs)
          write(*,'(a,a,a,a,a)') '   design variable           ', designs(m) % entry % description(), ' (', &
               &                 designs(m) % entry % classification_text(), ')'
       end do
       do m = 2, size(objectives)
          write(*,'(a,a)')     '   objective                 ', objectives(m) % entry % description()
       end do
       do m = 2, size(constraints)
          write(*,'(a,a)')     '   constraint                ', constraints(m) % entry % description()
       end do
       write(*,'(a,*(f10.4))')  '   cuts                      ', found
       write(*,'(a,es10.3)')    '   |cuts - closed form|      ', maxval(abs(found - expected))
       write(*,'(a,*(f10.4))')  '   loads                     ', share
       write(*,'(a,*(es10.3))') '   time, -lambda             ', time
       if (any(mu /= 0.0_dp)) write(*,'(a,*(f10.4))') '   mu by image               ', mu
       do m = 1, size(designs)
          call designs(m) % entry % report(P, solutions(1))
       end do
       do m = 1, size(objectives)
          call objectives(m) % entry % report(cut, setup % speeds, solutions(1))
       end do
       do m = 1, size(constraints)
          call constraints(m) % entry % report(cut, setup % speeds, solutions(1))
       end do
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
