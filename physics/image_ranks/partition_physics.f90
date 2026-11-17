!=====================================================================!
! The partition of a discrete Lagrangian read as the physics: a beam
! clamped at both ends, rho A w_tt + EI w_xxxx = q with its
! representation laws along x and its multipliers, on 17 points and
! five instants, whose points, degrees of freedom, memory and edges
! the partition Lagrangian reads from its rows (distribution_physics)
! rather than from a hand-stated program.
!
! Predictions, stated before the run: the stride 7 at each point of a
! block of one moment, as the rows report it, so w = 7 and N = 119;
! the memory between 7 and 21 entries a degree of freedom, a point's
! own unknowns and at most those of its two neighbours; the edges the
! 16 of the chain, the two boundary faces of one cell each exposing
! nothing. On a uniform machine of four images the incidence's loads
! N / 4 = 29.75, the cuts 29.75, 59.5, 89.25; with the exposure of the
! edges, alpha_e = N^2 / (2 P), the plan ordered, the cuts within
! points 5, 9 and 13 and the exposure 3; on the speeds 1, 2, 1, 1 the
! cuts N (1, 3, 4) / 5 = 23.8, 71.4, 95.2.
!
! Outcome: w = 7, N = 119, the 16 edges of the chain; the cuts as
! predicted, to 0 on the uniform machine, with and without the
! exposure, points 5, 9 and 13 split and the exposure 3, and to 4.4e-12
! on the speeds, where every point is split, each image's time 23.8,
! and the field view the rank view's, as every image takes one time.
! The memory missed its prediction: 3.71 entries a degree of freedom,
! 26 for a point's 7 unknowns, since a row of the representation laws
! reads two to four unknowns, not a point's block and its neighbours'.
! The stride decomposed by function: without the clamped ends' laws it
! is 7, so no unknown of a face is copied at the points, against the
! prediction of 5; with the law of first order in time it is 6, so one
! of the 7 is w_t and the rest w and its representation along x.
!
! The relaxation rounded (rounded_owners), predicted before the run:
! point 5 to image 2 and point 13 to image 3, point 9 split in half,
! its centre at C_2, to image 3 by the half-open interval; the loads
! 28, 28, 35, 28, each within w = 7 of 29.75, and E = 1788.5 against
! the relaxed 1770.125, 1.04 per cent; as printed. On the speeds,
! not predicted, the loads 21, 49, 28, 21 and E 1433.25 against
! 1416.1, 1.2 per cent.
!=====================================================================!

program partition_physics

  use util_precision             , only : dp
  use operation_manifold         , only : continuous_manifold, discrete_manifold, interval, region, points
  use operation_field            , only : continuous_field, discrete_field, representation
  use operation_field            , only : sin, cos, operator(+), operator(-), operator(*), operator(/), operator(**)
  use operation_lagrangian       , only : continuous_residual, continuous_lagrangian, discrete_lagrangian, &
       &                                  operator(+), operator(*)
  use operation_family           , only : dirk, chain
  use operation_segment_trapezoid, only : segment_trapezoid
  use distribution_program       , only : program_demand
  use distribution_machine       , only : machine_supply, uniform_machine
  use distribution_catalogue     , only : any_design, any_objective, incidence_share, edge_exposure
  use distribution_inputs        , only : physics_lagrangian, hardware_lagrangian
  use distribution_physics       , only : demand_of_lagrangian
  use distribution_lagrangian    , only : partition_lagrangian

  implicit none

  type(discrete_lagrangian)  :: L_h
  type(discrete_field)       :: estimate
  type(program_demand)       :: demand
  type(partition_lagrangian) :: L_rho
  real(dp)                   :: N
  integer                    :: k

  ! the beam's discrete Lagrangian, and the demand of its points
  call beam_lagrangian(L_h, estimate)
  demand = demand_of_lagrangian(L_h, estimate)
  N      = demand % degrees_of_freedom()
  write(*,'(a,i0,a,i0,a,f0.1)') ' the beam: points ', demand % counts(1), ', degrees of freedom of each ', &
       &                        demand % dofs(1), ', N = ', N
  write(*,'(a,f0.4)')           '   memory, coupling entries per degree of freedom ', demand % memory(1)
  write(*,'(a,i0,a,*(i0,"-",i0,1x))') '   edges ', size(demand % edges, 2), ': ', demand % edges

  ! on a uniform machine of four images, the incidence, without and
  ! with the exposure of the beam's edges
  L_rho = partition_lagrangian('beam, uniform', physics_lagrangian(demand), hardware_lagrangian(uniform_machine(4)), &
       &                       partition=any_design(incidence_share()))
  call L_rho % minimize(against=[(real(k, dp) * N / 4.0_dp, k = 1, 3)])

  L_rho = partition_lagrangian('beam, exposed', &
       &                       physics_lagrangian(demand, objectives=[any_objective(edge_exposure(weight=N * N / 8.0_dp))]), &
       &                       hardware_lagrangian(uniform_machine(4)), partition=any_design(incidence_share()))
  call L_rho % minimize(against=[(real(k, dp) * N / 4.0_dp, k = 1, 3)])

  ! on the speeds 1, 2, 1, 1
  L_rho = partition_lagrangian('beam, speeds', physics_lagrangian(demand), &
       &                       hardware_lagrangian(machine_supply(speed=[1.0_dp, 2.0_dp, 1.0_dp, 1.0_dp])), &
       &                       partition=any_design(incidence_share()))
  call L_rho % minimize(against=N * [1.0_dp, 3.0_dp, 4.0_dp] / 5.0_dp)

contains

  !===================================================================!
  ! Returns the beam's discrete Lagrangian, its laws paired with their
  ! multipliers, and the estimate its rows are formed at
  !===================================================================!

  subroutine beam_lagrangian(L_h, estimate)

    type(discrete_lagrangian), intent(out) :: L_h
    type(discrete_field)     , intent(out) :: estimate

    real(dp), parameter         :: pi = acos(-1.0_dp), L = 2.0_dp, EI = 2.0_dp, rhoA = 1.5_dp
    integer , parameter         :: num_points = 17, num_instants = 5
    type(continuous_manifold)   :: omega, initial, left, right
    type(discrete_manifold)     :: omega_h
    type(continuous_field)      :: t, x, w, w_exact, exact, load
    type(continuous_field)      :: adjoint, mu_x, lambda, lambda_0, lambda_L
    type(continuous_residual)   :: r, r_x, ic, bc_0, bc_L
    type(continuous_lagrangian) :: Lagrangian
    integer                     :: i, k

    ! the beamline and its five instants
    omega   = continuous_manifold(time=interval(0.0_dp, 1.0_dp), space=region(interval(0.0_dp, L)))
    t       = omega % coordinate('t')
    x       = omega % coordinate('x')
    initial = omega % boundary(t, 0.0_dp)
    left    = omega % boundary(x, 0.0_dp)
    right   = omega % boundary(x, L)
    omega_h = omega % discretize(time=points(num_instants), &
         &                       space=points([(L * i / (num_points - 1.0_dp), i = 0, num_points - 1)]))

    ! a chosen solution, clamped at both ends, and the load it needs
    w_exact = sin(pi * (x / L)**2)**2 * cos(t)
    exact   = continuous_field(omega, [w_exact])
    load    = rhoA * w_exact % derivative([t, t]) + EI * w_exact % derivative([x, x, x, x])

    ! the laws, each paired with its multiplier
    w        = omega % unknown('w', [t, x])
    r        = continuous_residual(omega, [rhoA * w % derivative([t, t]) + EI * w % derivative([x, x, x, x]) - load])
    r_x      = continuous_residual(omega, representation(w, x, 4))
    ic       = continuous_residual(initial, [w - w_exact, w % derivative([t])])
    bc_0     = continuous_residual(left , [w, w % derivative([x])])
    bc_L     = continuous_residual(right, [w, w % derivative([x])])
    adjoint  = r    % multiplier('adjoint', [t, x])
    mu_x     = r_x  % multiplier('mu_x', [t, x])
    lambda   = ic   % multiplier('lambda', [x])
    lambda_0 = bc_0 % multiplier('lambda_0', [t])
    lambda_L = bc_L % multiplier('lambda_L', [t])
    Lagrangian = adjoint*r + mu_x*r_x + lambda*ic + lambda_0*bc_0 + lambda_L*bc_L

    ! its discretization, and the estimate
    L_h      = Lagrangian % discretize(omega_h, time=chain([(dirk(2), k = 1, num_instants - 1)], &
         &                             from=[(k, k = 1, num_instants - 1)]), space=segment_trapezoid())
    estimate = exact % discretize(omega_h)

  end subroutine beam_lagrangian

end program partition_physics
