!=====================================================================!
! The partition as the incidence of the points and the images: the
! share f_kr of point k's degrees of freedom on image r is the design,
! and the cuts and the loads are its views.
!
! The rank form (rank_distribution) reads the incidence from the
! images: each image owns an interval of the degrees of freedom, its
! cuts the design. The field form reads it from the points: each
! point's capacity is the part of each image's capacity its degrees of
! freedom take, rho_xi,k = sum over r of w_k f_kr / t_r, rho its
! cumulative sum, and each point the image of rho at it. On one axis,
! with the images in order, the two are one monotone map and its
! inverse; in general, where a point is split between images, only the
! incidence exists, and the two forms are its transposes. The field
! form as a design of its own, rho_xi constant on each point, smeared
! a jump of the images' times within a point, and its objective had a
! kink at each point's end the level sets crossed (9334424); here it
! is the view, its level sets rho = C_r printed as cuts beside the
! rank view's. Predicted: the two equal where the plan is ordered, the
! uniform, preference and exposed cases, and differ where it mixes the
! bodies, since there the field view is no inverse of the plan.
! Outcome: where every image takes the same time, rho_xi,k = w_k / t
! whatever the plan, and the field view is the rank view's to 8.5e-11,
! the mixed plans of the memory, the second phase and the plate among
! them; the prediction missed that. They differ where a mixed plan's
! times differ, by 7.8 with the exchange and 10.1 with migration, and
! within a point split between images of different times: with the
! memory and the exposure the cut 395 splits the solid's point [384,
! 408], 11 degrees of freedom on image 2 at t = 170 and 13 on image 3
! at 162.5, and rho linear on the point places the level set at 384 +
! 24 (11 / 170) / (11 / 170 + 13 / 162.5) = 394.732, as printed. The
! field view resolves the point, not the degree of freedom.
!
! Each image's load is n_r = sum over the points of w_k f_kr, image
! P's share of a point the rest, 1 - sum of f_kr over r < P, so that
! each point is placed whole; the shares are never negative. The
! entries of the catalogue that read only the loads (the speeds, an
! absent image, the makespan, the power cap) have the rank form's
! stationary loads, since every ordered plan is an incidence; the plan
! is then not unique, and the cuts printed are the cumulative loads,
! the monotone plan of those loads. The exchange, alpha s_r below each
! cut, and migration, a (s_r - s_r^0)^2 / 2, read the cuts, which here
! are the cumulative loads: the rank form's models, of the loads alone.
!
! The entries that read which points an image owns are stated on the
! shares: the memory and the second-phase work an image owns, sum of
! q_k w_k f_kr, and a body undivided on image q, 1 - f_kq <= 0 for each
! of its points. Every ordered plan is an incidence, so that their
! least objective is at most the rank form's, and less where the
! order binds: the incidence may mix the bodies on an image, which no
! interval does. Their closed forms, the relaxed ones:
!   - memory, 1, 2 and 4 a degree of freedom, 2340 in all, 585 an image
!     at the uniform loads, below M_r = 650: the loads 180, E = 64800,
!     every mu_memory_r zero (the rank form's E = 66169.84);
!   - the second phase, 3, 1 and 1, 840 in all: n_r = 180 and V_r = 210
!     on every image, fifteen of the beam's degrees of freedom on each,
!     J = 153000 (the rank form's 155700 at 135, 330, 525);
!   - the plate whole on image 2, its 180 degrees of freedom image 2's
!     load, the others 180 each: E = 64800 (the rank form's 74400).
! The preference, the first cut at the plate's end, is image 1's share
! of each point its part below 240, f_k1 - S_k = 0, an equality on a
! design coordinate: its loads the rank form's, 240, 160, 160, 160, and
! kappa_k / w_k = -(t_1 - t_P) = -80 at each point whose bounds are not
! active, the rank form's kappa a degree of freedom; where a bound is
! active too, the pair's multipliers are not unique.
! Their cuts are the cumulative loads, 180, 360, 540; the plan is not
! unique, and its departure from an assignment is printed, the points
! split and the exposure 1 - sum of f_kr f_(k+1)r over the edges, P - 1
! of an ordered plan.
!
! The communication of the program's graph restores the intervals: an
! edge (k, k + 1) exposes 1 - sum of f_kr f_(k+1)r, the part of its
! ends on different images, one at each cut of an ordered plan, within
! a point or at its end, so that every ordered plan exposes P - 1 and
! the order of the loads is decided by the other entries alone; the
! mixed plans expose more. With alpha_e = N^2 / (2 P), E at the uniform
! loads, above the gain of any extra cut in these cases (the plate's
! 9600), the stationary plan has P - 1 cuts. The exposure orders the
! points, not the images: the rank form's image 2 is the second along
! the axis, the incidence's a label. The exposure is not convex: each
! edge of a point split between two images, theta and 1 - theta, costs
! 2 theta (1 - theta) alpha_e, a barrier between the contiguous plans,
! and the descent from the ordered start finds the nearest. Predicted,
! from that start, with the images in their order: the memory at the
! rank form's 225, 395, 557.5, E = 66169.84 + 3 alpha_e; the second
! phase at 135, 330, 525, J = 155700 + 3 alpha_e; the plate whole on
! image 2 at 60, 280, 500, E = 74400 + 3 alpha_e, the rank form's,
! where the least plan, image 2 the beam and the plate, 240, and the
! solid in thirds to the other three, E = 67200 + 3 alpha_e, lies
! beyond the barrier of the beam's ten edges.
!
! Outcome: the twelve cases of the loads and of the shares are as
! predicted. The rank form's cuts in the nine of the loads, to 1.6e-10
! at most, the start stationary on uniform machines, and the
! multipliers its own: mu_time_r = 0.2, 0.4, 0.2, 0.2, mu_power = 337.5,
! mu_absent = 240. The three of the shares at the relaxed closed forms:
! the loads 180 on every image; with the memory, 452, 641, 650 and 597
! against 650, the multipliers zero; with the second phase, V_r = 210
! on every image. Their plans mix the bodies, every point split, the
! exposure 11 to 21 against 3, as the relaxation allows. The owned
! degrees of freedom are the loads, and the image of each point its
! largest share, * where it is split. With the exposure, each of the
! three is as predicted, three cuts and the exposure 3: the memory at
! 225, 395, 557.5 to 4.9e-10, images 2 to 4 at their 650; the second
! phase at 135, 330, 525 to 8.2e-9; the plate whole on image 2 at 60,
! 280, 500 to 2.0e-8, the rank form's, the plan beyond the barrier not
! found. They settle since the dual method of the design's
! inequalities tests a normal's dependence by the normals alone; by
! H's metric, of condition 2e8 here, it cycled.
!
! Predictions, stated before the run, against rank_distribution's
! closed forms: the cuts N r / P on uniform machines of two, three and
! four images; 144, 432, 576 on the speeds 1, 2, 1, 1 and with the
! makespan, T = 144; 240, 240, 480 with image 2 absent; 180, 360, 540
! under the power cap, f_r = 2; 150, 320, 510 with the exchange;
! 139.0476, 317.1429, 512.3810 with migration from 100, 300, 500. The design iteration starts at the
! monotone plan of the uniform cuts, its stationary point found where
! E's gradient in every share of a point is the time of its image,
! the shares placed on the images of the least time; on uniform
! machines the start is stationary, and no share moves.
!=====================================================================!

program partition_incidence

  use util_precision          , only : dp
  use distribution_program    , only : program_demand, beam_plate_solid
  use distribution_machine    , only : machine_supply, uniform_machine
  use distribution_catalogue  , only : any_design, any_objective, any_constraint, incidence_share, &
       &                               time_bound, image_frequency, makespan, absent_image, image_time, power_cap, &
       &                               exchange_volume, migration_cost, memory_capacity, phase_energy, undivided_body, &
       &                               edge_exposure, pinned_cut, share_support
  use distribution_inputs     , only : physics_lagrangian, solver_lagrangian, hardware_lagrangian
  use distribution_lagrangian , only : partition_lagrangian

  implicit none

  type(physics_lagrangian)   :: physics
  type(partition_lagrangian) :: L_rho
  real(dp)                   :: N, ends(2), alpha_e
  integer                    :: P, k
  real(dp), allocatable      :: plan(:, :), cuts(:), cuts_before(:)
  integer                    :: step

  ! the physics: a beam, a plate and a solid
  physics = physics_lagrangian(beam_plate_solid())
  N       = physics % demand % degrees_of_freedom()
  ends    = physics % demand % body_ends()
  alpha_e = N * N / 8.0_dp

  ! the physics on uniform machines of two, three and four images
  do P = 2, 4
     L_rho = partition_lagrangian('uniform', physics, hardware_lagrangian(uniform_machine(P)), partition=incidence())
     if (chosen(L_rho % name)) call L_rho % minimize(against=[(real(k, dp) * N / real(P, dp), k = 1, P - 1)])
  end do

  ! the machine's speeds
  L_rho = partition_lagrangian('speeds', physics, &
       &                       hardware_lagrangian(machine_supply(speed=[1.0_dp, 2.0_dp, 1.0_dp, 1.0_dp])), &
       &                       partition=incidence())
  if (chosen(L_rho % name)) call L_rho % minimize(against=[144.0_dp, 432.0_dp, 576.0_dp])

  ! an image the machine reports without capacity
  L_rho = partition_lagrangian('an absent image', physics, &
       &                       hardware_lagrangian(machine_supply(speed=[(1.0_dp, k = 1, 4)], &
       &                                                          absent=[.false., .true., .false., .false.]), &
       &                                           constraints=[any_constraint(absent_image())]), &
       &                       partition=incidence())
  if (chosen(L_rho % name)) call L_rho % minimize(against=[240.0_dp, 240.0_dp, 480.0_dp])

  ! the synchronized solver's makespan
  L_rho = partition_lagrangian('makespan', physics, &
       &                       hardware_lagrangian(machine_supply(speed=[1.0_dp, 2.0_dp, 1.0_dp, 1.0_dp])), &
       &                       solver=synchronized(), partition=incidence())
  if (chosen(L_rho % name)) call L_rho % minimize(against=[144.0_dp, 432.0_dp, 576.0_dp])

  ! the hardware's frequencies under its power cap of 32, k = 1
  L_rho = partition_lagrangian('power', physics, &
       &                       hardware_lagrangian(machine_supply(speed=[(1.0_dp, k = 1, 4)], power_scale=1.0_dp, &
       &                                                          power_cap=32.0_dp), &
       &                                           designs=[any_design(image_frequency())], &
       &                                           constraints=[any_constraint(power_cap())]), &
       &                       partition=incidence())
  if (chosen(L_rho % name)) call L_rho % minimize(against=[180.0_dp, 360.0_dp, 540.0_dp])

  ! the values a cut exposes against the hardware's time of one value
  L_rho = partition_lagrangian('communication', physics, &
       &                       hardware_lagrangian(machine_supply(speed=[(1.0_dp, k = 1, 4)], exchange_time=20.0_dp)), &
       &                       objectives=[any_objective(exchange_volume())], partition=incidence())
  if (chosen(L_rho % name)) call L_rho % minimize(against=[150.0_dp, 320.0_dp, 510.0_dp])

  ! the partition's previous cuts against the hardware's time of a
  ! degree of freedom moved
  L_rho = partition_lagrangian('migration', physics, &
       &                       hardware_lagrangian(machine_supply(speed=[(1.0_dp, k = 1, 4)], move_time=1.0_dp)), &
       &                       objectives=[any_objective(migration_cost(before=[100.0_dp, 300.0_dp, 500.0_dp]))], &
       &                       partition=incidence())
  if (chosen(L_rho % name)) call L_rho % minimize(against=L_rho % cuts_after_migration([100.0_dp, 300.0_dp, 500.0_dp]))

  ! the physics' memory against the hardware's memory of each image,
  ! against the relaxed closed form
  L_rho = partition_lagrangian('memory', physics, &
       &                       hardware_lagrangian(machine_supply(speed=[(1.0_dp, k = 1, 4)], memory=[(650.0_dp, k = 1, 4)])), &
       &                       constraints=[any_constraint(memory_capacity())], partition=incidence())
  if (chosen(L_rho % name)) call L_rho % minimize(against=[180.0_dp, 360.0_dp, 540.0_dp])

  ! the solver's second phase, against the relaxed closed form
  L_rho = partition_lagrangian('a second phase', physics, hardware_lagrangian(uniform_machine(4)), &
       &                       solver=two_phases(), partition=incidence())
  if (chosen(L_rho % name)) call L_rho % minimize(against=[180.0_dp, 360.0_dp, 540.0_dp])

  ! the physics' plate whole on image 2, against the relaxed closed form
  L_rho = partition_lagrangian('a body undivided', &
       &                       physics_lagrangian(physics % demand, constraints=[any_constraint(undivided_body(body=2, image=2))]), &
       &                       hardware_lagrangian(uniform_machine(4)), partition=incidence())
  if (chosen(L_rho % name)) call L_rho % minimize(against=[180.0_dp, 360.0_dp, 540.0_dp])

  ! the physics' preference: the first cut at the plate's end
  L_rho = partition_lagrangian('preference', &
       &                       physics_lagrangian(physics % demand, constraints=[any_constraint(pinned_cut(cut=1, at=ends(2)))]), &
       &                       hardware_lagrangian(uniform_machine(4)), partition=incidence())
  if (chosen(L_rho % name)) call L_rho % minimize(against=[240.0_dp, 400.0_dp, 560.0_dp])

  ! the same three with the exposure of the physics' edges, alpha_e =
  ! N^2 / (2 P), against the rank form's ordered closed forms
  L_rho = partition_lagrangian('memory, exposed', &
       &                       physics_lagrangian(physics % demand, objectives=[any_objective(edge_exposure(weight=alpha_e))]), &
       &                       hardware_lagrangian(machine_supply(speed=[(1.0_dp, k = 1, 4)], memory=[(650.0_dp, k = 1, 4)])), &
       &                       constraints=[any_constraint(memory_capacity())], partition=incidence())
  if (chosen(L_rho % name)) call L_rho % minimize(against=[225.0_dp, 395.0_dp, 557.5_dp])

  L_rho = partition_lagrangian('a second phase, exposed', &
       &                       physics_lagrangian(physics % demand, objectives=[any_objective(edge_exposure(weight=alpha_e))]), &
       &                       hardware_lagrangian(uniform_machine(4)), solver=two_phases(), partition=incidence())
  if (chosen(L_rho % name)) call L_rho % minimize(against=[135.0_dp, 330.0_dp, 525.0_dp])

  L_rho = partition_lagrangian('undivided, exposed', &
       &                       physics_lagrangian(physics % demand, objectives=[any_objective(edge_exposure(weight=alpha_e))], &
       &                                          constraints=[any_constraint(undivided_body(body=2, image=2))]), &
       &                       hardware_lagrangian(uniform_machine(4)), partition=incidence())
  if (chosen(L_rho % name)) call L_rho % minimize(against=[60.0_dp, 280.0_dp, 500.0_dp])

  ! the support of the incidence, each point shared only within one
  ! step of the starting plan, the locality a massively parallel solve
  ! needs: on equal images the optimum is the starting plan, which the
  ! support binds nowhere
  L_rho = partition_lagrangian('uniform, supported', physics, hardware_lagrangian(uniform_machine(4)), &
       &                       constraints=[any_constraint(share_support())], partition=incidence())
  if (chosen(L_rho % name)) call L_rho % minimize(against=[180.0_dp, 360.0_dp, 540.0_dp])

  ! on the speeds 1, 2, 1, 1 the optimum lies beyond one step: one
  ! solve gives the nearest reachable plan, the march the optimum
  L_rho = partition_lagrangian('speeds, supported', physics, &
       &                       hardware_lagrangian(machine_supply(speed=[1.0_dp, 2.0_dp, 1.0_dp, 1.0_dp])), &
       &                       constraints=[any_constraint(share_support())], partition=incidence())
  if (chosen(L_rho % name)) call L_rho % minimize(against=[144.0_dp, 432.0_dp, 576.0_dp])

  ! the march on the supported incidence: each step's plan the next
  ! step's start and the centre of its support, so that work moves one
  ! step of neighbours a solve and the plan reaches the optimum over
  ! steps; on the speeds 1, 2, 1, 1, from 165, 384, 552 after the first
  ! step to 144, 432, 576
  if (chosen('speeds, marched')) then
     allocate(cuts(3), cuts_before(3))
     cuts_before = [180.0_dp, 360.0_dp, 540.0_dp]
     do step = 1, 12
        if (allocated(plan)) then
           L_rho = partition_lagrangian('speeds, marched', physics, &
                &                       hardware_lagrangian(machine_supply(speed=[1.0_dp, 2.0_dp, 1.0_dp, 1.0_dp])), &
                &                       constraints=[any_constraint(share_support(before=plan))], &
                &                       partition=any_design(incidence_share(before=plan)))
        else
           L_rho = partition_lagrangian('speeds, marched', physics, &
                &                       hardware_lagrangian(machine_supply(speed=[1.0_dp, 2.0_dp, 1.0_dp, 1.0_dp])), &
                &                       constraints=[any_constraint(share_support())], partition=incidence())
        end if
        call L_rho % minimize(cuts=cuts, shares=plan, quiet=.true.)
        write(*,'(a,i3,a,3f10.4,a,es10.3)') ' speeds, marched, step', step, ', cuts ', cuts, &
             & ', |cuts - closed form| ', maxval(abs(cuts - [144.0_dp, 432.0_dp, 576.0_dp]))
        if (maxval(abs(cuts - cuts_before)) < 1.0e-9_dp * N) exit
        cuts_before = cuts
     end do
  end if

contains

  !===================================================================!
  ! Returns the partition, the incidence; the solver of a second phase
  ! of work 3, 1, 1 a degree of freedom; and the solver whose images
  ! wait on the slowest at each step, the makespan by the epigraph of
  ! the time bound T. Functions, each call a new entry: gfortran-15
  ! frees a polymorphic entry of a variable passed to a structure
  ! constructor, and a second pass frees it again
  !===================================================================!

  function incidence() result(partition)
    type(any_design) :: partition
    partition = any_design(incidence_share())
  end function incidence

  function two_phases() result(M_h)
    type(solver_lagrangian) :: M_h
    M_h = solver_lagrangian('two phases', objectives=[any_objective(phase_energy(work=[3.0_dp, 1.0_dp, 1.0_dp]))])
  end function two_phases

  function synchronized() result(M_h)
    type(solver_lagrangian) :: M_h
    M_h = solver_lagrangian('synchronized', designs=[any_design(time_bound())], &
         &                  objectives=[any_objective(makespan())], constraints=[any_constraint(image_time())])
  end function synchronized

  !===================================================================!
  ! Returns whether the case named is run: every case without an
  ! argument, else the cases whose name contains it
  !===================================================================!

  logical function chosen(name)
    character(len=*), intent(in) :: name
    character(len=64)            :: argument
    chosen = command_argument_count() == 0
    if (chosen) return
    call get_command_argument(1, argument)
    chosen = index(name, trim(argument)) > 0
  end function chosen

end program partition_incidence
