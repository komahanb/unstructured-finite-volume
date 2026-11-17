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
! The balancer is a march: the cuts are unknowns of time, s_r(t), the
! capacities c_r(t) fields of time the machine states, and
! the law of each is the partition Lagrangian's stationarity with the
! migration as its rate,
!
!      alpha ds_r/dt + t_r - t_(r+1) = 0,    t_r = (s_r - s_(r-1)) / c_r(t),
!
! s_0 = 0, s_P = N, the cuts at t = 0 the uniform N r / P, each law
! paired with its multiplier; backward Euler, bdf(1), on the instants
! 0, 1, ..., 80 is the balancer of the earlier loop over the instants
! (the stationary point of the partition Lagrangian at each instant
! with the migration a (s_r - s_r^0)^2 / 2, a = alpha / dt), and
! minimize marches it; a step reads only the past, as a balancer must.
! The ideal is the capacity share N c_r / sum of c at each instant.
! Predicted before the march: its loads the loop's at every instant to
! the stop of the solve, and the checks the loop printed: rank 3's
! least load 49.2965 at t = 61, the lag 1, the swing 0.8646, the gains
! 30.3393, 40.6376 and 58.6268. The march states the cuts, the rank
! form; the incidence as an unknown of time, and the catalogue's
! entries stated on the march, are open.
! Outcome: the loads are the loop's at all 81 instants to the printed
! 1e-4, the law of backward Euler met to 6.8e-13, and the checks as
! predicted; the march takes 0.03 s.
!=====================================================================!

program dynamic_balance

  use util_precision          , only : dp
  use operation_manifold      , only : continuous_manifold, discrete_manifold, interval, points
  use operation_field         , only : continuous_field, discrete_field
  use operation_field         , only : operator(+), operator(-), operator(*), operator(/)
  use operation_lagrangian    , only : continuous_residual, continuous_lagrangian, discrete_lagrangian, &
       &                               operator(+), operator(*)
  use operation_family        , only : bdf, chain
  use distribution_program    , only : program_demand, beam_plate_solid
  use distribution_machine    , only : machine_supply

  implicit none

  integer , parameter                 :: last_instant = 80
  real(dp), parameter                 :: dt = 1.0_dp          ! the interval between the instants the machine is measured
  type(program_demand)                :: demand
  type(machine_supply)                :: machine
  type(continuous_manifold)           :: omega
  type(discrete_manifold)             :: omega_h
  type(continuous_field)              :: t, lambda, lambda_0, start, capacity_fields
  type(continuous_field), allocatable :: s(:), c(:), law(:)
  type(continuous_residual)           :: r_law, ic
  type(continuous_lagrangian)         :: L
  type(discrete_lagrangian)           :: L_h
  type(discrete_field)                :: estimate, solution, capacity_h
  type(discrete_field), allocatable   :: s_h(:)
  real(dp), allocatable               :: cuts(:), previous(:), capacity(:), balanced_load(:, :), ideal_load(:, :)
  character(len=16)                   :: name
  real(dp)                            :: N, alpha, law_residual
  integer                             :: P, k, r, least_ideal_instant, least_balanced_instant

  ! the program, and the machine whose rank 3 a competing process
  ! shares; alpha the time of a degree of freedom moved over an interval
  demand  = beam_plate_solid()
  N       = demand % degrees_of_freedom()
  machine = machine_supply(speed=[1.0_dp, 1.0_dp, 1.0_dp, 1.0_dp], move_time=4.0_dp, occupied=4, &
       &                   occupancy_peak=0.8_dp, occupancy_period=40.0_dp)
  P       = machine % image_count()
  alpha   = machine % move_time * dt
  allocate(s(0:P), c(P), law(P - 1), s_h(P - 1), cuts(P - 1), previous(P - 1), capacity(P), &
       &   balanced_load(0:last_instant, P), ideal_load(0:last_instant, P))

  ! the time of the march, the cuts, unknowns of time, between the ends
  ! s_0 = 0 and s_P = N, and each image's capacity as the machine states it
  omega = continuous_manifold(time=interval(0.0_dp, last_instant * dt))
  t     = omega % coordinate('t')
  s(0)  = 0.0_dp * t
  s(P)  = N + 0.0_dp * t
  do r = 1, P - 1
     write(name, '(a,i0)') 's', r
     s(r) = omega % unknown(trim(name), [t])
  end do
  do r = 1, P
     c(r) = machine % capacity_in_time(r, t)
  end do

  ! the law of each cut, the migration's rate against the jump of the
  ! images' times across it, and the uniform cuts at t = 0
  do r = 1, P - 1
     law(r) = alpha * s(r) % derivative([t]) + (s(r) - s(r - 1)) / c(r) - (s(r + 1) - s(r)) / c(r + 1)
  end do
  r_law = continuous_residual(omega, law)
  ic    = continuous_residual(omega % boundary(t, 0.0_dp), [(s(r) - real(r, dp) * N / real(P, dp), r = 1, P - 1)])

  ! the laws paired with their multipliers, the march by backward Euler
  ! on the instants the machine is measured, from the uniform cuts
  lambda   = r_law % multiplier('lambda', [t])
  lambda_0 = ic    % multiplier('lambda_0')
  L        = lambda * r_law + lambda_0 * ic
  omega_h  = omega % discretize(time=points(last_instant + 1))
  L_h      = L % discretize(omega_h, time=chain([(bdf(1), k = 1, last_instant)], from=[(k, k = 1, last_instant)]))
  start    = continuous_field(omega, [(real(r, dp) * N / real(P, dp), r = 1, P - 1)])
  estimate = start % discretize(omega_h)
  call L_h % minimize(estimate, solution)

  ! the cuts and the capacities at the instants
  do r = 1, P - 1
     write(name, '(a,i0)') 's', r
     s_h(r) = solution % fields([name])
  end do
  capacity_fields = continuous_field(omega, c)
  capacity_h      = capacity_fields % discretize(omega_h)

  ! the loads, the ideal loads and the images' times at each instant
  write(*,'(a)') '   t   c_3      load 0    load 1    load 2    load 3' // &
       &         '   ideal 0   ideal 1   ideal 2   ideal 3    time 0    time 1    time 2    time 3'
  law_residual = 0.0_dp
  do k = 0, last_instant
     cuts     = [(s_h(r) % value(k + 1, 1), r = 1, P - 1)]
     capacity = [(capacity_h % value(k + 1, r), r = 1, P)]
     balanced_load(k, :) = [cuts(1), cuts(2:) - cuts(:P - 2), N - cuts(P - 1)]
     ideal_load(k, :)    = N * capacity / sum(capacity)
     write(*,'(i4,f6.3,12f10.4)') k, capacity(P), balanced_load(k, :), ideal_load(k, :), balanced_load(k, :) / capacity

     ! the law of backward Euler at the instant, alpha (s_r - s_r^0) /
     ! dt + t_r - t_(r+1), the times those of the instant's capacities
     if (k > 0) law_residual = max(law_residual, maxval(abs(alpha * (cuts - previous) / dt &
          &                        + balanced_load(k, 1:P - 1) / capacity(1:P - 1) - balanced_load(k, 2:P) / capacity(2:P))))
     previous = cuts
  end do
  write(*,'(a,es10.3)')     ' |law of backward Euler|, every instant', law_residual

  ! the checks against the predictions, in the second period
  least_ideal_instant    = 40 + minloc(ideal_load(40:, P), dim=1) - 1
  least_balanced_instant = 40 + minloc(balanced_load(40:, P), dim=1) - 1
  write(*,'(a,f10.4,a,i0)') ' rank 3, least ideal load              ', ideal_load(least_ideal_instant, P), &
       &                    ' at t = ', least_ideal_instant
  write(*,'(a,f10.4,a,i0)') ' rank 3, least balanced load           ', balanced_load(least_balanced_instant, P), &
       &                    ' at t = ', least_balanced_instant
  write(*,'(a,i0)')         ' lag of the balancer, instants         ', least_balanced_instant - least_ideal_instant
  write(*,'(a,f10.4)')      ' swing, balanced over ideal            ', &
       & (maxval(balanced_load(40:, P)) - minval(balanced_load(40:, P))) / (maxval(ideal_load(40:, P)) - minval(ideal_load(40:, P)))
  write(*,'(a,3f10.4)')     ' gains of ranks 0, 1, 2 at that instant', balanced_load(least_ideal_instant, 1:P - 1) - N / real(P, dp)

end program dynamic_balance
