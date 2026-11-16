!=====================================================================!
! The distribution of the degrees of freedom over the processing
! images, by finding the stationary point of a Lagrangian.
!
! Euler, 1744: "nothing at all takes place in the universe in which
! some rule of maximum or minimum does not appear". The rule here is
! that the degrees of freedom lie uniformly along the axis of the
! image ranks, unless a law of the machine or of the program states
! otherwise.
!
! The partition Lagrangian pairs a program with a machine. The program
! supplies the demand, as densities on the domain of the discrete
! Lagrangian partitioned: its degrees of freedom, their memory and
! second-phase work, the values a cut exposes, its previous cuts, its
! preferences (distribution_program). The machine supplies the
! capacity, on the image axis: the speed of each image, its memory,
! its absent images, the time of a value exchanged and of a degree of
! freedom moved, its power under a cap (distribution_machine). Neither
! is read from the other; the stationary point matches the program's
! cumulative demand to the machine's cumulative capacity, and each
! multiplier is the rate at which one is exchanged for the other.
!
! The points of the discrete Lagrangian, every body of a join alike,
! lie in their order, N degrees of freedom in all. The axis
! of the ranks [0, P] is cut at the integers into the images: image r
! is the manifold [r - 1, r]. The cuts s_1 < ... < s_(P-1), counted
! in degrees of freedom, are the design all the images share, s_0 = 0
! and s_P = N; image r owns the points whose degrees of freedom lie in
! [s_(r-1), s_r). The unknown n(sigma) on image r is the density of
! degrees of freedom along the axis of the ranks. On image r of speed
! c_r:
!
!      E_r[n] = int_(r-1)^r n(sigma)^2 / (2 c_r) dsigma
!      law      n - (s_r - s_(r-1)) = 0           lambda_r(sigma)
!
! and L = sum over r of (E_r + lambda_r law), with the objectives and
! the constraints of the scenario. The stationarity in n gives
! lambda_r = -n / c_r, minus the time image r takes for its share; the
! stationarity in the cuts makes that time the same on every image.
! Each scenario pairs one program with one machine and adds a
! constraint with its multiplier, or an objective, never a rule
! (distribution_catalogue):
!
!      scenario            the program's demand      the machine's capacity     multiplier
!      speeds              the load                  c_r                        -
!      preference          a cut at a body's end     -                          kappa = -dE/ds_k
!      memory              memory per dof            M_r                        mu_r, time per byte
!      a body undivided    a body's ends             -                          mu_r
!      communication       the values a cut exposes  the time of one value      -
!      a second phase      second-phase work         c_r                        -
!      migration           the previous cuts         the time of a dof moved    -
!      an absent image     -                         an image of no capacity    mu_a
!      makespan            the load                  c_r, under the bound T     mu_time_r = c_r / sum of c
!      power               -                         k f_r^3 under the cap W    mu_power, time per watt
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
  use distribution_program    , only : program_demand, beam_plate_solid
  use distribution_machine    , only : machine_supply, uniform_machine, measured_machine
  use distribution_catalogue  , only : ranked_image, any_design, any_objective, any_constraint, &
       &                               cut_position, time_bound, image_frequency, &
       &                               load_energy, makespan, exchange_volume, migration_cost, phase_energy, &
       &                               density_law, pinned_cut, memory_capacity, undivided_body, absent_image, &
       &                               image_time, power_cap

  implicit none

  !-------------------------------------------------------------------!
  ! A scenario: a program paired with a machine, and the design
  ! variables, the objectives and the constraints it adds to the
  ! uniform distribution's, a minimization statement
  !-------------------------------------------------------------------!

  type :: scenario
     character(len=24)                 :: name = ''
     type(program_demand)              :: program
     type(machine_supply)              :: machine
     type(any_design)    , allocatable :: designs(:)
     type(any_objective) , allocatable :: objectives(:)
     type(any_constraint), allocatable :: constraints(:)
  end type scenario

  type(program_demand) :: demand
  type(machine_supply) :: hardware
  real(dp)             :: N, ends(2), before(3)
  integer              :: P, k
  character(len=16)    :: argument
  logical              :: alone

  ! the program: a beam, a plate and a solid
  demand = beam_plate_solid()
  N      = demand % degrees_of_freedom()
  ends   = demand % body_ends()

  ! with the argument machine, the machine's scenario alone
  alone = .false.
  if (command_argument_count() >= 1) then
     call get_command_argument(1, argument)
     alone = trim(argument) == 'machine'
  end if

  if (.not. alone) then

  ! the program on uniform machines of two, three and four images
  do P = 2, 4
     call find_stationary_distribution(scenario('uniform', demand, uniform_machine(P)), &
          &                            [(real(k, dp) * N / real(P, dp), k = 1, P - 1)])
  end do

  ! each scenario on four images, a list of models, against its closed form
  P = 4

  ! the machine's speeds, the metric of the image axis
  call find_stationary_distribution(scenario('speeds', demand, machine_supply(speed=[1.0_dp, 2.0_dp, 1.0_dp, 1.0_dp])), &
       & [144.0_dp, 432.0_dp, 576.0_dp])

  ! the program's preference: the first cut at the plate's end
  call find_stationary_distribution(scenario('preference', demand, uniform_machine(P), &
       &                                     constraints=[any_constraint(pinned_cut(cut=1, at=ends(2)))]), &
       & [240.0_dp, 400.0_dp, 560.0_dp])

  ! the program's memory per degree of freedom against the machine's memory of each image
  call find_stationary_distribution(scenario('memory', demand, &
       &                                     machine_supply(speed=unit_speeds(P), memory=[(650.0_dp, k = 1, P)]), &
       &                                     constraints=[any_constraint(memory_capacity())]), &
       & [225.0_dp, 395.0_dp, 557.5_dp])

  ! the program's plate undivided on image 2
  call find_stationary_distribution(scenario('a body undivided', demand, uniform_machine(P), &
       &                                     constraints=[any_constraint(undivided_body(body=2, image=2))]), &
       & [60.0_dp, 280.0_dp, 500.0_dp])

  ! the values a cut exposes against the machine's time of one value
  call find_stationary_distribution(scenario('communication', demand, &
       &                                     machine_supply(speed=unit_speeds(P), exchange_time=20.0_dp), &
       &                                     objectives=[any_objective(exchange_volume())]), &
       & [150.0_dp, 320.0_dp, 510.0_dp])

  ! the program's second-phase work against the machine's speeds
  call find_stationary_distribution(scenario('a second phase', demand, uniform_machine(P), &
       &                                     objectives=[any_objective(phase_energy())]), &
       & [135.0_dp, 330.0_dp, 525.0_dp])

  ! the program's previous cuts against the machine's time of a degree of freedom moved
  before = [100.0_dp, 300.0_dp, 500.0_dp]
  call find_stationary_distribution(scenario('migration', beam_plate_solid(before=before), &
       &                                     machine_supply(speed=unit_speeds(P), move_time=1.0_dp), &
       &                                     objectives=[any_objective(migration_cost())]), &
       & cuts_after_migration(before, 1.0_dp))

  ! an image the machine reports without capacity
  call find_stationary_distribution(scenario('an absent image', demand, &
       &                                     machine_supply(speed=unit_speeds(P), absent=[.false., .true., .false., .false.]), &
       &                                     constraints=[any_constraint(absent_image())]), &
       & [240.0_dp, 240.0_dp, 480.0_dp])

  ! the makespan, by the epigraph: the time bound T, each image's time
  ! at most T; mu_time_r = c_r / sum of c, and T = N / sum of c
  call find_stationary_distribution(scenario('makespan', demand, machine_supply(speed=[1.0_dp, 2.0_dp, 1.0_dp, 1.0_dp]), &
       &                                     designs=[any_design(time_bound())], objectives=[any_objective(makespan())], &
       &                                     constraints=[any_constraint(image_time())]), &
       & [144.0_dp, 432.0_dp, 576.0_dp])

  ! the frequencies under the machine's power cap of 32, k = 1: f_r = 2,
  ! and mu_power = E / (3 W) = 32400 / 96 = 337.5
  call find_stationary_distribution(scenario('power', demand, &
       &                                     machine_supply(speed=unit_speeds(P), power_scale=1.0_dp, power_cap=32.0_dp), &
       &                                     designs=[any_design(image_frequency())], &
       &                                     constraints=[any_constraint(power_cap())]), &
       & [180.0_dp, 360.0_dp, 540.0_dp])

  end if

  ! the machine this runs on, measured: its images, or four sharing
  ! this node; the program's memory a row of eight bytes a degree of
  ! freedom
  P = num_images()
  if (P == 1) P = 4
  hardware = measured_machine(P)
  if (this_image() == 1) then
     write(*,'(a,i0,a)') ' the machine, ', P, ' images'
     write(*,'(a,*(f10.4))')  '   speed, per nanosecond     ', hardware % speed
     write(*,'(a,*(es10.3))') '   memory, bytes             ', hardware % memory
     write(*,'(a,*(i10))')    '   node                      ', hardware % node
  end if
  call find_stationary_distribution(scenario('this machine', beam_plate_solid(memory=8.0_dp * demand % dofs), hardware, &
       &                                     constraints=[any_constraint(memory_capacity())]), &
       & cuts_by_speed_share(hardware % speed))

contains

  !===================================================================!
  ! States the Lagrangian of each image for the scenario's program on
  ! its machine, finds the stationary point of their sum over the cuts,
  ! and prints the cuts, their distance from the closed form, the loads,
  ! the time of each image, the multipliers, the values each entry
  ! states and the degrees of freedom each image owns
  !===================================================================!

  subroutine find_stationary_distribution(setup, expected)

    type(scenario), intent(in) :: setup
    real(dp)      , intent(in) :: expected(:)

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
    character(len=16)           , allocatable :: names(:)
    real(dp)                    , allocatable :: start(:), found(:), cut(:), share(:), mu(:), time(:)
    character(len=16)           :: label
    real(dp)                    :: N
    integer                     :: P, owner, r, k, j, b, m
    logical                     :: converged, first

    ! the machine's images and the program's degrees of freedom
    P = setup % machine % image_count()
    N = setup % program % degrees_of_freedom()
    allocate(names(P - 1), start(P - 1), found(P - 1), cut(0:P), share(P), mu(P), time(P))

    ! the design space: the cut positions, then the scenario's design
    ! variables, each declaring its coordinates and their start
    designs = [any_design(cut_position())]
    if (allocated(setup % designs)) designs = [designs, setup % designs]
    allocate(coordinates(0), starts(0))
    do m = 1, size(designs)
       call designs(m) % entry % declare_coordinates(setup % program, setup % machine, more, added)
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
       call constraints(m) % entry % move_design_start(coordinates, starts)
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
       ! the program and the machine it pairs, its manifold, its rate and
       ! its cuts
       rest  = omega(r) % unknown('n')
       image = ranked_image(r=r, P=P, program=setup % program, machine=setup % machine, omega=omega(r), &
            &               density=rest, rate=setup % machine % speed(r) + 0.0_dp * s(1), s=s)

       ! the rate c_r, scaled by the design variables that vary it
       do m = 1, size(designs)
          call designs(m) % entry % scale_image_rate(image)
       end do

       ! each constraint that restricts the image, paired with its multiplier
       first = .true.
       do m = 1, size(constraints)
          if (.not. constraints(m) % entry % restricts_image(image)) cycle
          c = constraints(m) % entry % constraint_function(image)
          if (first) then
             L(r) = c % multiplier(constraints(m) % entry % multiplier_name(image)) * c
          else
             L(r) = L(r) + c % multiplier(constraints(m) % entry % multiplier_name(image)) * c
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
               &                 designs(m) % entry % classification_description(), ')'
       end do
       do m = 2, size(objectives)
          write(*,'(a,a)')     '   objective                 ', &
               & objectives(m) % entry % description(setup % program, setup % machine)
       end do
       do m = 2, size(constraints)
          write(*,'(a,a)')     '   constraint                ', &
               & constraints(m) % entry % description(setup % program, setup % machine)
       end do
       write(*,'(a,*(f10.4))')  '   cuts                      ', found
       write(*,'(a,es10.3)')    '   |cuts - closed form|      ', maxval(abs(found - expected))
       write(*,'(a,*(f10.4))')  '   loads                     ', share
       write(*,'(a,*(es10.3))') '   time, -lambda             ', time
       if (any(mu /= 0.0_dp)) write(*,'(a,*(f10.4))') '   mu by image               ', mu
       do m = 1, size(designs)
          call designs(m) % entry % print_stated_quantity(P, solutions(1))
       end do
       do m = 1, size(objectives)
          call objectives(m) % entry % print_stated_quantity(cut, setup % program, setup % machine, solutions(1))
       end do
       do m = 1, size(constraints)
          call constraints(m) % entry % print_stated_quantity(cut, setup % program, setup % machine, solutions(1))
       end do
    end if

    ! the points to the images: a point's degrees of freedom about its
    ! middle, owned by the image whose interval contains the middle
    share = 0.0_dp
    j = 0
    associate (counts => setup % program % counts, dofs => setup % program % dofs)
      do b = 1, size(counts)
         do k = 1, counts(b)
            owner = 1 + count(cut(1:P - 1) <= real(j, dp) + 0.5_dp * dofs(b))
            share(owner) = share(owner) + real(dofs(b), dp)
            j = j + dofs(b)
         end do
      end do
    end associate
    if (this_image() == 1) write(*,'(a,*(f10.4))') '   degrees of freedom owned  ', share

  end subroutine find_stationary_distribution


  !===================================================================!
  ! Returns the unit speeds of P images
  !===================================================================!

  pure function unit_speeds(P) result(c)
    integer, intent(in) :: P
    real(dp)            :: c(P)
    c = 1.0_dp
  end function unit_speeds

  !===================================================================!
  ! Returns the cuts at which each image's load is its share of the
  ! speed, the stationary point where no memory law is active
  !===================================================================!

  pure function cuts_by_speed_share(c) result(s)
    real(dp), intent(in) :: c(:)
    real(dp)             :: s(size(c) - 1)
    integer              :: k
    s = [(N * sum(c(1:k)) / sum(c), k = 1, size(c) - 1)]
  end function cuts_by_speed_share

  !===================================================================!
  ! Returns the cuts that migration from s^0 makes stationary on images
  ! of unit speed, (2 + a) s_r - s_(r-1) - s_(r+1) = a s_r^0 with s_0 =
  ! 0 and s_P = N, by elimination of the tridiagonal system
  !===================================================================!

  pure function cuts_after_migration(before, a) result(s)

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

  end function cuts_after_migration

end program rank_distribution
