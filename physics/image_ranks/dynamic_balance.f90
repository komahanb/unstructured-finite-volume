!=====================================================================!
! Dynamic balancing: the distribution of the degrees of freedom over
! four processing images while a competing process occupies one of
! them, by finding the stationary point of the partition Lagrangian at
! each instant the machine is measured.
!
! The images are numbered 0 to 3, as the ranks of the launcher number
! them; rank q is the Fortran image q + 1. A competing process on
! rank 3 takes the share o(t) = o_max (1 - cos(2 pi t / T)) / 2 of its
! core, so that the machine measured at t has the speeds 1, 1, 1 and
! 1 - o(t) (distribution_machine). The balancer cannot read the
! future: at each instant t_k it states rank_distribution's
! Lagrangian for the machine measured then, with the migration cost
! a (s_r - s_r^0)^2 / 2 from the cuts of the instant before, a the
! machine's time of one degree of freedom moved. Its stationarity in
! cut r is
!
!      t_r - t_(r+1) + a (s_r - s_r^0) = 0,    t_r = n_r / c_r,
!
! the migration's multiplier the jump of the images' times across the
! cut. With a = alpha / dt this is one step of backward Euler of the
! gradient flow alpha ds_r/dt = t_(r+1) - t_r: the cuts relax toward
! the balance of the instant, and load moves only between neighbours.
!
! Predictions, stated before the run, for T = 40 instants, o_max = 0.8
! and a = 4:
!   - the ideal, a = 0, gives rank 3 the load N c_3 / (3 + c_3), from
!     180 at t = 0 to 45 at t = 20 and 60, the others 225;
!   - the balancer's cuts equal the closed form of the tridiagonal
!     system at every instant, to the stop of the design iteration;
!   - load reaches rank 2 first and most, rank 0 last and least: at the
!     instant of rank 3's least ideal load the gains are ordered
!     rank 2 > rank 1 > rank 0, since migration couples neighbours;
!   - the slowest mode of the chain, eigenvalue 2 - sqrt(2) of the
!     cuts' stiffness on unit speeds, relaxes by a / (a + 0.586) = 0.87
!     an instant, a time of about 7 instants against the period's 40 /
!     (2 pi) = 6.4: rank 3's least load lags the ideal's by 3 to 5
!     instants and its swing, in the second period, is 70 to 85 per
!     cent of the ideal's 135.
! Outcome: the cuts equal the closed form to 3.4e-13 and the gains at
! t = 60 are 58.6, 40.6 and 30.3 for ranks 2, 1 and 0, as predicted;
! the lag is 1 instant and the swing 86 per cent, outside the predicted
! 3 to 5 and 70 to 85. The prediction linearized about unit speeds;
! at the dip c_3 = 0.2, and the cut beside rank 3 has the stiffness
! 1 / c_3 + 1 = 6, so that it relaxes by a / (a + 6) = 0.4 an instant,
! within one instant of the balance. The response is asymmetric: as
! rank 3 recovers its stiffness falls back to 2, and at t = 80 the
! loads are still 196, 189, 175 and 160 against the balance of 180.
!
! The loop over the instants is the balancer's, not the framework's: a
! balancer decides at the instants it measures. Its statement in the
! framework's language is a march with the cuts as unknowns of time,
! the gap this program names.
!=====================================================================!

program dynamic_balance

  use util_precision          , only : dp
  use distribution_program    , only : program_demand, beam_plate_solid
  use distribution_machine    , only : machine_supply
  use distribution_catalogue  , only : any_objective, migration_cost
  use distribution_inputs     , only : physics_lagrangian, hardware_lagrangian
  use distribution_lagrangian , only : partition_lagrangian

  implicit none

  integer , parameter  :: P = 4, last_instant = 80
  type(program_demand) :: demand
  type(machine_supply) :: shared_machine, machine_measured
  type(partition_lagrangian) :: balancer, ideal
  real(dp)             :: N, t, previous_cuts(P - 1), balanced_cuts(P - 1), ideal_cuts(P - 1), owned_dofs(P), capacity(P)
  real(dp)             :: balanced_load(0:last_instant, P), ideal_load(0:last_instant, P), closed_form_distance
  integer              :: k, r, least_ideal_instant, least_balanced_instant

  ! the program, and the machine whose rank 3 a competing process
  ! shares
  demand         = beam_plate_solid()
  N              = demand % degrees_of_freedom()
  shared_machine = machine_supply(speed=[(1.0_dp, r = 1, P)], move_time=4.0_dp, occupied=4, occupancy_peak=0.8_dp, &
       &                          occupancy_period=40.0_dp)

  ! the balance before the process starts
  previous_cuts        = [(real(r, dp) * N / real(P, dp), r = 1, P - 1)]
  closed_form_distance = 0.0_dp

  write(*,'(a)') '   t   c_3      load 0    load 1    load 2    load 3   owned 0 owned 1 owned 2 owned 3' // &
       &         '   ideal 0   ideal 1   ideal 2   ideal 3    time 0    time 1    time 2    time 3'

  do k = 0, last_instant

     ! the machine measured at this instant
     t                = real(k, dp)
     machine_measured = shared_machine % machine_at_instant(t)
     capacity         = machine_measured % image_capacities()

     ! the balancer: the partition Lagrangian with migration from the
     ! previous cuts, and its stationary point
     balancer = partition_lagrangian('rebalance', physics_lagrangian(demand), hardware_lagrangian(machine_measured), &
          &                          objectives=[any_objective(migration_cost(before=previous_cuts))])
     call balancer % minimize(against=balancer % cuts_after_migration(previous_cuts), cuts=balanced_cuts, &
          &                   owned=owned_dofs, quiet=.true.)
     closed_form_distance = max(closed_form_distance, &
          &                     maxval(abs(balanced_cuts - balancer % cuts_after_migration(previous_cuts))))

     ! the ideal: the partition Lagrangian without migration
     ideal = partition_lagrangian('ideal', physics_lagrangian(demand), hardware_lagrangian(machine_measured))
     call ideal % minimize(against=ideal % cuts_by_capacity_share(), cuts=ideal_cuts, quiet=.true.)
     closed_form_distance = max(closed_form_distance, maxval(abs(ideal_cuts - ideal % cuts_by_capacity_share())))

     ! the loads, the degrees of freedom owned, the ideal loads and the
     ! images' times
     balanced_load(k, :) = [balanced_cuts(1), balanced_cuts(2:) - balanced_cuts(:P - 2), N - balanced_cuts(P - 1)]
     ideal_load(k, :)    = [ideal_cuts(1), ideal_cuts(2:) - ideal_cuts(:P - 2), N - ideal_cuts(P - 1)]
     write(*,'(i4,f6.3,4f10.4,4i8,8f10.4)') k, capacity(P), balanced_load(k, :), nint(owned_dofs), ideal_load(k, :), &
          &                                 balanced_load(k, :) / capacity
     previous_cuts = balanced_cuts

  end do

  ! the checks against the predictions, in the second period
  least_ideal_instant    = 40 + minloc(ideal_load(40:, P), dim=1) - 1
  least_balanced_instant = 40 + minloc(balanced_load(40:, P), dim=1) - 1
  write(*,'(a,es10.3)')     ' |cuts - closed form|, every instant  ', closed_form_distance
  write(*,'(a,f10.4,a,i0)') ' rank 3, least ideal load              ', ideal_load(least_ideal_instant, P), &
       &                    ' at t = ', least_ideal_instant
  write(*,'(a,f10.4,a,i0)') ' rank 3, least balanced load           ', balanced_load(least_balanced_instant, P), &
       &                    ' at t = ', least_balanced_instant
  write(*,'(a,i0)')         ' lag of the balancer, instants         ', least_balanced_instant - least_ideal_instant
  write(*,'(a,f10.4)')      ' swing, balanced over ideal            ', &
       & (maxval(balanced_load(40:, P)) - minval(balanced_load(40:, P))) / (maxval(ideal_load(40:, P)) - minval(ideal_load(40:, P)))
  write(*,'(a,3f10.4)')     ' gains of ranks 0, 1, 2 at that instant', balanced_load(least_ideal_instant, 1:P - 1) - N / real(P, dp)

end program dynamic_balance
