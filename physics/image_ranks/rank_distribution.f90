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
! the constraints the partition Lagrangian adds. The stationarity in n gives
! lambda_r = -n / c_r, minus the time image r takes for its share; the
! stationarity in the cuts makes that time the same on every image.
! Each partition Lagrangian pairs one program with one machine and adds a
! constraint with its multiplier, or an objective, never a rule
! (distribution_catalogue):
!
!      Lagrangian          the program's demand      the machine's capacity     multiplier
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
! conditions of Karush, Kuhn and Tucker. Every partition Lagrangian has a closed
! form, derived from those conditions, and the program prints the
! cuts' distance from it. The problem is static: each image is stated
! on two instants, as the cantilever is, and the law reads no
! derivative along time.
!=====================================================================!

program rank_distribution

  use util_precision          , only : dp
  use distribution_program    , only : program_demand, beam_plate_solid
  use distribution_machine    , only : machine_supply, uniform_machine, measured_machine
  use distribution_catalogue  , only : any_design, any_objective, any_constraint, &
       &                               time_bound, image_frequency, &
       &                               makespan, exchange_volume, migration_cost, phase_energy, &
       &                               pinned_cut, memory_capacity, undivided_body, absent_image, &
       &                               image_time, power_cap, round_count, link_time, transit_memory, round_bound, &
       &                               partners_in_move, move_bound, move_time
  use distribution_inputs     , only : physics_lagrangian, solver_lagrangian, hardware_lagrangian
  use distribution_lagrangian , only : partition_lagrangian

  implicit none

  type(program_demand) :: demand
  type(machine_supply) :: hardware
  type(partition_lagrangian) :: L_rho
  real(dp)             :: N, ends(2), before(3), given(2), chosen(2)
  integer              :: P, k
  character(len=16)    :: argument
  logical              :: alone

  ! the program: a beam, a plate and a solid
  demand = beam_plate_solid()
  N      = demand % degrees_of_freedom()
  ends   = demand % body_ends()

  ! with the argument machine, the machine's partition Lagrangian alone
  alone = .false.
  if (command_argument_count() >= 1) then
     call get_command_argument(1, argument)
     alone = trim(argument) == 'machine'
  end if

  if (.not. alone) then

  ! the program on uniform machines of two, three and four images
  do P = 2, 4
     L_rho = partition_lagrangian('uniform', physics_lagrangian(demand), hardware_lagrangian(uniform_machine(P)))
     call L_rho % minimize(against=[(real(k, dp) * N / real(P, dp), k = 1, P - 1)])
  end do

  ! each partition Lagrangian on four images, against its closed form
  P = 4

  ! the machine's speeds, the metric of the image axis
  L_rho = partition_lagrangian('speeds', physics_lagrangian(demand), &
       &                       hardware_lagrangian(machine_supply(speed=[1.0_dp, 2.0_dp, 1.0_dp, 1.0_dp])))
  call L_rho % minimize(against=[144.0_dp, 432.0_dp, 576.0_dp])

  ! the program's preference: the first cut at the plate's end
  L_rho = partition_lagrangian('preference', &
       &                       physics_lagrangian(demand, constraints=[any_constraint(pinned_cut(cut=1, at=ends(2)))]), &
       &                       hardware_lagrangian(uniform_machine(P)))
  call L_rho % minimize(against=[240.0_dp, 400.0_dp, 560.0_dp])

  ! the program's memory per degree of freedom against the machine's memory of each image
  L_rho = partition_lagrangian('memory', physics_lagrangian(demand), &
       &                       hardware_lagrangian(machine_supply(speed=unit_speeds(P), memory=[(650.0_dp, k = 1, P)])), &
       &                       constraints=[any_constraint(memory_capacity())])
  call L_rho % minimize(against=[225.0_dp, 395.0_dp, 557.5_dp])

  ! the program's plate undivided on image 2
  L_rho = partition_lagrangian('a body undivided', &
       &                       physics_lagrangian(demand, constraints=[any_constraint(undivided_body(body=2, image=2))]), &
       &                       hardware_lagrangian(uniform_machine(P)))
  call L_rho % minimize(against=[60.0_dp, 280.0_dp, 500.0_dp])

  ! the values a cut exposes against the machine's time of one value
  L_rho = partition_lagrangian('communication', physics_lagrangian(demand), &
       &                       hardware_lagrangian(machine_supply(speed=unit_speeds(P), exchange_time=20.0_dp)), &
       &                       objectives=[any_objective(exchange_volume())])
  call L_rho % minimize(against=[150.0_dp, 320.0_dp, 510.0_dp])

  ! the solver's second-phase work, 3, 1, 1 a degree of freedom, against the machine's speeds
  L_rho = partition_lagrangian('a second phase', physics_lagrangian(demand), hardware_lagrangian(uniform_machine(P)), &
       &                       solver=solver_lagrangian('two phases', &
       &                       objectives=[any_objective(phase_energy(work=[3.0_dp, 1.0_dp, 1.0_dp]))]))
  call L_rho % minimize(against=[135.0_dp, 330.0_dp, 525.0_dp])

  ! the partition's previous cuts against the machine's time of a degree of freedom moved
  before = [100.0_dp, 300.0_dp, 500.0_dp]
  L_rho = partition_lagrangian('migration', physics_lagrangian(demand), &
       &                       hardware_lagrangian(machine_supply(speed=unit_speeds(P), move_time=1.0_dp)), &
       &                       objectives=[any_objective(migration_cost(before=before))])
  call L_rho % minimize(against=L_rho % cuts_after_migration(before))

  ! an image the machine reports without capacity
  L_rho = partition_lagrangian('an absent image', physics_lagrangian(demand), &
       &                       hardware_lagrangian(machine_supply(speed=unit_speeds(P), &
       &                                                          absent=[.false., .true., .false., .false.]), &
       &                                           constraints=[any_constraint(absent_image())]))
  call L_rho % minimize(against=[240.0_dp, 240.0_dp, 480.0_dp])

  ! the makespan, by the epigraph: the time bound T, each image's time
  ! at most T; mu_time_r = c_r / sum of c, and T = N / sum of c
  L_rho = partition_lagrangian('makespan', physics_lagrangian(demand), &
       &                       hardware_lagrangian(machine_supply(speed=[1.0_dp, 2.0_dp, 1.0_dp, 1.0_dp])), &
       &                       solver=solver_lagrangian('synchronized', designs=[any_design(time_bound())], &
       &                                                objectives=[any_objective(makespan())], &
       &                                                constraints=[any_constraint(image_time())]))
  call L_rho % minimize(against=[144.0_dp, 432.0_dp, 576.0_dp])

  ! the frequencies under the machine's power cap of 32, k = 1: f_r = 2,
  ! and mu_power = E / (3 W) = 32400 / 96 = 337.5
  L_rho = partition_lagrangian('power', physics_lagrangian(demand), &
       &                       hardware_lagrangian(machine_supply(speed=unit_speeds(P), power_scale=1.0_dp, &
       &                                                          power_cap=32.0_dp), &
       &                                           designs=[any_design(image_frequency())], &
       &                                           constraints=[any_constraint(power_cap())]))
  call L_rho % minimize(against=[180.0_dp, 360.0_dp, 540.0_dp])

  ! the move Lagrangian on three images, from the cuts 300, 560 to the
  ! cuts 240, 480 pinned, alpha = 1000 and beta = 0.5 a byte, b = 8
  ! bytes a degree of freedom: image 1 sends 60 to image 2, image 2
  ! receives them and sends 80 to image 3, the partners 1, 2, 1. With
  ! ample memory one round, C = alpha 2 + 4 80 = 2320, the bottleneck
  ! image 2; with the memory of image 3 at 960, its free memory 320 of
  ! the 640 bytes it receives, K = 2, C = 4320 and mu_transit_3 =
  ! alpha 2 / 320 = 6.25
  given  = [300.0_dp, 560.0_dp]
  chosen = [240.0_dp, 480.0_dp]
  L_rho = partition_lagrangian('a move, ample memory', physics_lagrangian(demand), &
       &                       hardware_lagrangian(machine_supply(speed=unit_speeds(3), memory=[(1.0e6_dp, k = 1, 3)], &
       &                                                          latency=1000.0_dp, byte_time=0.5_dp)), &
       &                       designs=[any_design(move_bound()), any_design(round_count())], &
       &                       objectives=[any_objective(move_time())], &
       &                       constraints=[any_constraint(pinned_cut(cut=1, at=chosen(1))), &
       &                                    any_constraint(pinned_cut(cut=2, at=chosen(2))), &
       &                                    any_constraint(link_time(before=given, partners=partners_in_move(given, chosen, N))), &
       &                                    any_constraint(transit_memory(before=given)), any_constraint(round_bound())])
  call L_rho % minimize(against=chosen)
  L_rho = partition_lagrangian('a move, tight memory', physics_lagrangian(demand), &
       &                       hardware_lagrangian(machine_supply(speed=unit_speeds(3), memory=[2000.0_dp, 2000.0_dp, 960.0_dp], &
       &                                                          latency=1000.0_dp, byte_time=0.5_dp)), &
       &                       designs=[any_design(move_bound()), any_design(round_count())], &
       &                       objectives=[any_objective(move_time())], &
       &                       constraints=[any_constraint(pinned_cut(cut=1, at=chosen(1))), &
       &                                    any_constraint(pinned_cut(cut=2, at=chosen(2))), &
       &                                    any_constraint(link_time(before=given, partners=partners_in_move(given, chosen, N))), &
       &                                    any_constraint(transit_memory(before=given)), any_constraint(round_bound())])
  call L_rho % minimize(against=chosen)

  ! the move within the partition: the cuts free, the step's makespan T
  ! and the move's time C over the S = 6 steps the partition serves,
  ! T + C / S, the makespan measuring the step in place of the load
  ! energy. Raising the second cut from 480 by 2 d and the first from
  ! 240 by d lengthens the step by d and shortens image 2's sending by
  ! 2 d, of beta b = 4 a degree of freedom: 1 against 8 / 6, so the cuts
  ! rise until image 2 sends as much as it receives, at 260, 520;
  ! raising both further lengthens the step by d and shortens the move
  ! by 4 d / 6, so they rise no further. T = 260, C = 2160, mu_link_2 =
  ! 1 / S between its sending and its receiving, mu_rounds = 2 alpha /
  ! S, the times of images 1 and 2 equal
  chosen = [260.0_dp, 520.0_dp]
  L_rho = partition_lagrangian('a move in the partition', physics_lagrangian(demand), &
       &                       hardware_lagrangian(machine_supply(speed=unit_speeds(3), memory=[(1.0e6_dp, k = 1, 3)], &
       &                                                          latency=1000.0_dp, byte_time=0.5_dp)), &
       &                       solver=solver_lagrangian('synchronized', designs=[any_design(time_bound())], &
       &                                                objectives=[any_objective(makespan())], &
       &                                                constraints=[any_constraint(image_time())]), &
       &                       designs=[any_design(move_bound()), any_design(round_count())], &
       &                       objectives=[any_objective(move_time(steps=6.0_dp))], &
       &                       constraints=[any_constraint(link_time(before=given, partners=partners_in_move(given, chosen, N))), &
       &                                    any_constraint(transit_memory(before=given)), any_constraint(round_bound())])
  call L_rho % minimize(against=chosen)

  ! the same move over S = 3 steps: raising both cuts lengthens the step
  ! by d and shortens the move by 4 d / 3, so they rise to their places
  ! before, 300 and 560, and nothing moves: T = 300, C = 2 alpha, the
  ! latency of image 2's partners alone, mu_time_1 = 1, mu_link_2 = 1 / S
  ! among the laws that meet at the corner, mu_rounds = 2 alpha / S. The
  ! cuts sit on the corner of every part of the move, where a law on the
  ! positive parts had a slope from one side only and did not converge
  L_rho = partition_lagrangian('a move not made', physics_lagrangian(demand), &
       &                       hardware_lagrangian(machine_supply(speed=unit_speeds(3), memory=[(1.0e6_dp, k = 1, 3)], &
       &                                                          latency=1000.0_dp, byte_time=0.5_dp)), &
       &                       solver=solver_lagrangian('synchronized', designs=[any_design(time_bound())], &
       &                                                objectives=[any_objective(makespan())], &
       &                                                constraints=[any_constraint(image_time())]), &
       &                       designs=[any_design(move_bound()), any_design(round_count())], &
       &                       objectives=[any_objective(move_time(steps=3.0_dp))], &
       &                       constraints=[any_constraint(link_time(before=given, partners=partners_in_move(given, chosen, N))), &
       &                                    any_constraint(transit_memory(before=given)), any_constraint(round_bound())])
  call L_rho % minimize(against=given)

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
     write(*,'(a,es10.3)')    '   latency alpha, ns         ', hardware % latency
     write(*,'(a,es10.3)')    '   byte time beta, ns        ', hardware % byte_time
     write(*,'(a,f10.1)')     '   bytes moved b, per dof    ', demand % moved
     write(*,'(a,es10.3)')    '   time to move a dof, ns    ', hardware % time_to_move(demand % moved)
  end if
  L_rho = partition_lagrangian('this machine', physics_lagrangian(beam_plate_solid(memory=8.0_dp * demand % dofs)), &
       &                       hardware_lagrangian(hardware), &
       &                       constraints=[any_constraint(memory_capacity())])
  call L_rho % minimize(against=L_rho % cuts_by_capacity_share())

contains

  !===================================================================!
  ! Returns the unit speeds of P images
  !===================================================================!

  pure function unit_speeds(P) result(c)
    integer, intent(in) :: P
    real(dp)            :: c(P)
    c = 1.0_dp
  end function unit_speeds

end program rank_distribution
