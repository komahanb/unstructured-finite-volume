!=====================================================================!
! The march begun from an estimate: the values a solution gives at its
! nodes, the instants and the stages of a staged family's steps, begin
! a march of the same discretization at its solution.
!
! THE RESTART LAW. A solution given back as the estimate, with its
! values at the nodes in field order (node_value, read from the
! solution by node_values), is met by every block within one Newton
! step to an absolute tolerance: the values at every instant and
! stage are the solution's, and the rows are linear in the rates once
! the values are fixed, the rates the march begins as it does without
! them. The same solution given without its values at the nodes is
! not: the stages then begin from the values of each step's first
! instant, and one step does not meet the tolerance. So the law
! measures the contract, not the problem.
!
! The problem is Van der Pol's oscillator on [0, 1], nu = 1, u(0) = 2,
! u'(0) = 0, at h = 0.05, under dirk(2), dirk(3) and dirk(4).
!
!      estimate                         one Newton step, absolute 1e-9
!      the rest, u = 2                  not met
!      the solution, no node values     not met
!      the solution and node_value      met, every block
!
! A march that cannot honour the values refuses them loudly: given the
! argument 'continued', the program gives them to a continued march,
! which extrapolates its history in their place, and stops.
!
! THE PREDICTOR LAW. A continued march begins each block from its
! history extrapolated; with a predictor, from the predictor's solution
! of the block, the predictor begun at the block from the march's own
! history. A predictor that is the discretization itself, solved by
! Newton to 1e-13, predicts every block exactly: one Newton step to an
! absolute 1e-9 meets every block, where from the extrapolation it does
! not, and the solutions agree to the tolerance of the solves. The
! chains are of one block per instant, dirk(2) on the first, as the
! vehicles march.
!
!      chain                       one step, absolute 1e-9
!                                  extrapolated    predicted
!      dirk(2), dirk(k), ...       not met         met       k = 2, 3, 4
!      dirk(2), bdf(1), bdf(2) ... not met         met
!
! THE RESTRICTION LAW. A predictor with fields of its own begins them at
! each block from their restrictions, evaluated with their derivatives
! along time on the march's history. Two masses, m1 = 1 and m2 = 2, on
! a stiff spring k = 100 of rest length 0.3, each on a cubic spring to
! its place, are predicted by one lumped mass c, their centre, with the
! laws x1 = c + d1, x2 = c + d2 placing them (d1 = -0.2, d2 = 0.1, so
! that m1 d1 + m2 d2 = 0 and the restriction of the prolongation is c
! itself):
!
!      restriction(of=c, from=(m1*x1 + m2*x2) / (m1 + m2))
!
! The masses begin 1e-6 apart from their places on the spring, so that
! the predictor's motion is the march's to that order, where the
! extrapolation of the history is not. One Newton step to an absolute
! 1e-9 meets every block predicted and not every block extrapolated,
! and the solutions agree to 1e-9.
!
!      chain                       one step, absolute 1e-9      the
!                                  extrapolated    predicted    solutions
!      dirk(2), dirk(k), ...       not met         met          2.6e-13
!      dirk(2), bdf(1), bdf(2) ... not met         met          1.4e-13
!
! THE PROLONGATION LAW. A field of the march that its predictor does
! not have is begun at each block from its prolongation, evaluated with
! its derivatives along time on the predictor's solution at each
! instant and stage. The masses are predicted by their centre alone, a
! predictor of the one field c, the masses placed on it by
!
!      prolongation(of=x1, from=c + d1), prolongation(of=x2, from=c + d2)
!
! rather than by laws of the predictor's; one Newton step meets every
! block, and the solutions agree with the march's. To a tolerance
! relative to the start the history would have given, two steps meet
! every block, which a tolerance relative to the predicted start, below
! the rounding of the residual, would not.
!
! THE PLACEMENTS. Both maps are read from the placements of the masses
! and their centre (operation_placement), the masses on boxes of one
! material centred at d_k, of masses m_k, placed at x_k + (X - d_k),
! the centre's tier c + X over both, its rest centred, m1 d1 + m2 d2 =
! 0. Down, the centre is the projection of the masses' places onto its
! tier; up, each mass the projection of the centre's place onto its
! own:
!
!      c   = M^-1 sum_k int P^T x_k dmu_k = (m1 x1 + m2 x2) / (m1 + m2)
!      x_k = M_k^-1 int P_k^T (c + X) dmu_k = c + d_k
!
! the metric and the inner products of each tier; the refusals alone
! state maps by hand.
!
! THE MEASURE. The masses' rows measured by the jacobian's diagonal,
! w_i = 1 / sqrt(|J_ii|), rather than by their Euclidean length: under
! every scheme the march reaches the same solution, since Newton's step
! descends any measure.
!
! THE CORRECTION CYCLE. The derivatives of the prolongations span a
! coarse space of each block's unknowns, x1 and x2 each reading c with
! weight one, and a two-grid cycle along it, smoothing by Jacobi and
! solving P^T A P directly, preconditions GMRES on each block's linear
! systems; under dirk(4) the march reaches the solution of the direct
! solve.
!
! A predictor's field without a source, or with two, refuses loudly:
! given the argument 'unrestricted', the program states the lumped mass
! without the restriction of c; given 'twice', with a restriction of x1
! besides, a field the masses have; given 'prolonged', with a
! prolongation of x1 besides, a field the lumped mass has.
!=====================================================================!

program march_estimates

  use util_precision        , only : dp
  use operation_manifold    , only : continuous_manifold, discrete_manifold, interval, points, region
  use operation_field       , only : continuous_field, discrete_field, restriction, prolongation, monitor, operator(+), &
       & operator(-), operator(*), operator(/), operator(**)
  use util_verbosity        , only : set_verbosity
  use operation_lagrangian  , only : continuous_residual, discrete_residual, operator(+)
  use operation_family      , only : dirk, bdf, chain, family
  use operation_newton      , only : newton
  use operation_elimination , only : elimination
  use operation_dense_direct, only : dense_direct
  use operation_minimizer   , only : absolute, diagonal_measure
  use operation_gmres       , only : gmres
  use operation_jacobi      , only : jacobi
  use operation_multigrid   , only : multigrid
  use operation_minimization, only : discrete_minimizer
  use operation_placement   , only : placement

  implicit none

  real(dp), parameter :: nu = 1.0_dp, u_initial = 2.0_dp, v_initial = 0.0_dp, h = 0.05_dp
  real(dp), parameter :: tolerance = 1.0e-9_dp
  real(dp), parameter :: m1 = 1.0_dp, m2 = 2.0_dp, k_spring = 100.0_dp, rest_length = 0.3_dp
  real(dp), parameter :: d1 = -m2 * rest_length / (m1 + m2), d2 = m1 * rest_length / (m1 + m2), apart = 1.0e-6_dp

  type(continuous_manifold) :: omega, domega
  type(discrete_manifold)   :: omega_h
  type(continuous_field)    :: t, u, oscillator, rest
  type(continuous_residual) :: r, g, residual
  type(discrete_field)      :: estimate, solution, again, centred
  type(continuous_residual) :: lumped_tiers, masses_tiers
  type(discrete_residual)   :: tiered_h
  type(discrete_minimizer)  :: M_h, M_one
  type(newton)              :: one_step
  type(chain)               :: start, march
  logical                   :: converged, from_rest, without, with_nodes, extrapolated, predicted
  integer                   :: order, n, num_failures
  real(dp)                  :: gap
  character(len=32)         :: refused
  type(continuous_manifold) :: pair, dpair, lumped, dlumped, centre, dcentre
  type(discrete_manifold)   :: pair_h, lumped_h, centre_h
  type(continuous_field)    :: x1, x2, c, y1, y2, cc, masses_rest
  type(continuous_residual) :: masses, lumped_mass, centre_mass
  logical                   :: prolonged, relatively, corrected, measured, chained, begun_alike
  type(newton)              :: two_steps, weighed
  type(gmres)               :: krylov
  type(multigrid)           :: levels
  type(continuous_field)    :: energy
  type(discrete_field)      :: energy_h
  real(dp), allocatable     :: energies(:)
  integer                   :: k
  type(restriction) , allocatable :: to_centre(:), to_lumped(:), lumped_to_centre(:)
  type(prolongation), allocatable :: from_centre(:), from_lumped(:), lumped_from_centre(:)

  num_failures = 0
  refused = ''
  if (command_argument_count() > 0) call get_command_argument(1, refused)
  n = nint(1.0_dp / h) + 1
  omega   = continuous_manifold(time=interval(0.0_dp, 1.0_dp))
  domega  = omega % boundary(omega % coordinate('t'), 0.0_dp)
  omega_h = omega % discretize(time=points(n))
  t = omega % coordinate('t')
  u = omega % unknown('u', [t])
  oscillator = u % derivative([t, t]) - nu * (1.0_dp - u * u) * u % derivative([t]) + u
  r = continuous_residual(omega, [oscillator])
  g = continuous_residual(domega, [u - u_initial, u % derivative([t]) - v_initial])
  residual = r + g
  rest = continuous_field(omega, [u_initial])

  ! one Newton step to an absolute tolerance
  one_step = newton(elimination(dense_direct()), tolerance=tolerance)
  one_step % criterion      = absolute
  one_step % max_iterations = 1
  ! two Newton steps to the default criterion, relative to the start
  two_steps = newton(elimination(dense_direct()), tolerance=1.0e-12_dp)
  two_steps % max_iterations = 2

  ! the rate of the oscillator's energy over each block, followed at
  ! each iterate and printed, and then recomputed from the solution, for
  ! run.sh to compare the last iterate's of each block with
  if (trim(refused) == 'monitored') then
     march = chain([dirk(4), dirk(4)], from=[1, 2])
     march = march % extension(n)
     associate (R_h => residual % discretize(omega_h, time=march))
       energy = 0.5_dp * (u % derivative([t]) * u % derivative([t]) + u * u)
       M_h = discrete_minimizer(R_h, newton(elimination(dense_direct()), tolerance=1.0e-13_dp), &
            & monitors=[monitor(of=energy, named='rate of the energy')])
       estimate = rest % discretize(omega_h)
       call set_verbosity(1)
       call R_h % minimize(estimate, solution, continued=.true., by=M_h, converged=converged)
       call set_verbosity(0)
       energy_h = energy % at(solution)
       allocate(energies(energy_h % num_points()))
       call energy_h % values(energies)
       do k = 2, size(energies)
          print '(a, es24.15)', 'recomputed rate ', (energies(k) - energies(k - 1)) / h
       end do
     end associate
     stop
  end if

  if (trim(refused) == 'continued') then
     associate (R_h => residual % discretize(omega_h, time=chain([dirk(4)], from=[1])))
       M_h = discrete_minimizer(R_h, newton(elimination(dense_direct()), tolerance=1.0e-13_dp))
       estimate = rest % discretize(omega_h)
       call R_h % minimize(estimate, solution, continued=.false., by=M_h, converged=converged)
       estimate = solution
       estimate % node_value = solution % node_values()
       call R_h % minimize(estimate, again, continued=.true., by=M_h, converged=converged)
     end associate
     error stop 'march_estimates: a continued march accepted the values at the nodes'
  end if

  do order = 2, 4
     associate (R_h => residual % discretize(omega_h, time=chain([dirk(order)], from=[1])))
       M_h   = discrete_minimizer(R_h, newton(elimination(dense_direct()), tolerance=1.0e-13_dp))
       M_one = discrete_minimizer(R_h, one_step)
       estimate = rest % discretize(omega_h)
       call R_h % minimize(estimate, solution, continued=.false., by=M_h, converged=converged)
       call report(converged, 'the march from the rest converges', num_failures)

       call R_h % minimize(estimate, again, continued=.false., by=M_one, converged=from_rest)
       estimate = solution
       call R_h % minimize(estimate, again, continued=.false., by=M_one, converged=without)
       estimate % node_value = solution % node_values()
       call R_h % minimize(estimate, again, continued=.false., by=M_one, converged=with_nodes)
       print '(a, i0, a, l2, a, l2, a, l2)', 'dirk(', order, '), met in one step: from the rest', from_rest, &
            & ', from the solution without node values', without, ', with them', with_nodes
       call report(.not. from_rest, 'one step does not meet the march from the rest', num_failures)
       call report(.not. without, 'one step does not meet the march from the solution without its node values', &
            & num_failures)
       call report(with_nodes, 'one step meets the march from the solution with its node values', num_failures)
     end associate
  end do

  ! the predictor law: a continued march predicted by itself
  do order = 1, 4
     if (order == 1) then
        start = chain([dirk(2), bdf(1), bdf(2)], from=[1, 2, 3])
     else
        start = chain([dirk(2), dirk(order), dirk(order)], from=[1, 2, 3])
     end if
     march = start % extension(n)
     associate (R_h => residual % discretize(omega_h, time=march))
       M_h = discrete_minimizer(R_h, newton(elimination(dense_direct()), tolerance=1.0e-13_dp))
       estimate = rest % discretize(omega_h)
       call R_h % minimize(estimate, solution, continued=.true., by=M_h, converged=converged)
       M_one = discrete_minimizer(R_h, one_step)
       call R_h % minimize(estimate, again, continued=.true., by=M_one, converged=extrapolated)
       M_one = discrete_minimizer(R_h, one_step, predictor=R_h, &
            & predictor_minimizer=newton(elimination(dense_direct()), tolerance=1.0e-13_dp))
       call R_h % minimize(estimate, again, continued=.true., by=M_one, converged=predicted)
       gap = huge(1.0_dp)
       if (predicted) gap = maxval(abs(again % value - solution % value))
       if (order == 1) then
          print '(a, l2, a, l2, a, es9.2)', 'bdf(2), met in one step: extrapolated', extrapolated, ', predicted', &
               & predicted, '; the solutions differ by', gap
       else
          print '(a, i0, a, l2, a, l2, a, es9.2)', 'dirk(', order, '), met in one step: extrapolated', extrapolated, &
               & ', predicted', predicted, '; the solutions differ by', gap
       end if
       call report(.not. extrapolated, 'one step does not meet a continued march from its extrapolated history', &
            & num_failures)
       call report(predicted, 'one step meets a continued march predicted by itself', num_failures)
       call report(gap < 1.0e-9_dp, 'the predicted march''s solution is the march''s', num_failures)
     end associate
  end do

  ! the restriction law: two masses predicted by their centre
  pair   = continuous_manifold(time=interval(0.0_dp, 1.0_dp))
  dpair  = pair % boundary(pair % coordinate('t'), 0.0_dp)
  pair_h = pair % discretize(time=points(n))
  t  = pair % coordinate('t')
  x1 = pair % unknown('x1', [t])
  x2 = pair % unknown('x2', [t])
  masses = continuous_residual(pair, [m1 * x1 % derivative([t, t]) + m1 * ((x1 - d1) + (x1 - d1)**3) &
       &                              - k_spring * (x2 - x1 - rest_length), &
       &                              m2 * x2 % derivative([t, t]) + m2 * ((x2 - d2) + (x2 - d2)**3) &
       &                              + k_spring * (x2 - x1 - rest_length)]) &
       & + continuous_residual(dpair, [x1 - (1.0_dp + d1 + apart), x2 - (1.0_dp + d2 - apart * m1 / m2), &
       &                               x1 % derivative([t]), x2 % derivative([t])])
  masses_rest = continuous_field(pair, [1.0_dp + d1, 1.0_dp + d2])
  lumped  = continuous_manifold(time=interval(0.0_dp, 1.0_dp))
  dlumped = lumped % boundary(lumped % coordinate('t'), 0.0_dp)
  lumped_h = lumped % discretize(time=points(n))
  c  = lumped % unknown('c', [lumped % coordinate('t')])
  y1 = lumped % unknown('x1', [lumped % coordinate('t')])
  y2 = lumped % unknown('x2', [lumped % coordinate('t')])
  lumped_mass = continuous_residual(lumped, [(m1 + m2) * c % derivative([lumped % coordinate('t'), &
       &                                       lumped % coordinate('t')]) + (m1 + m2) * (c + c**3), &
       &                                     y1 - (c + d1), y2 - (c + d2)]) &
       & + continuous_residual(dlumped, [c - 1.0_dp, c % derivative([lumped % coordinate('t')])])
  ! the centre alone, the masses prolonged from it
  centre  = continuous_manifold(time=interval(0.0_dp, 1.0_dp))
  dcentre = centre % boundary(centre % coordinate('t'), 0.0_dp)
  centre_h = centre % discretize(time=points(n))
  cc = centre % unknown('c', [centre % coordinate('t')])
  centre_mass = continuous_residual(centre, [(m1 + m2) * cc % derivative([centre % coordinate('t'), &
       &                                       centre % coordinate('t')]) + (m1 + m2) * (cc + cc**3)]) &
       & + continuous_residual(dcentre, [cc - 1.0_dp, cc % derivative([centre % coordinate('t')])])

  ! the maps of the placements: the masses and their centre, the masses
  ! and the lumped masses' centre, the lumped masses and the centre
  call centre_maps(x1, x2, cc, pair, centre, to_centre, from_centre)
  call centre_maps(x1, x2, c, pair, lumped, to_lumped, from_lumped)
  call centre_maps(y1, y2, cc, lumped, centre, lumped_to_centre, lumped_from_centre)
  if (trim(refused) == 'prolonged') then
     march = chain([dirk(2), dirk(2), dirk(2)], from=[1, 2, 3])
     march = march % extension(n)
     associate (R_h => masses % discretize(pair_h, time=march), P_h => lumped_mass % discretize(lumped_h, time=march))
       estimate = masses_rest % discretize(pair_h)
       M_one = discrete_minimizer(R_h, one_step, predictor=P_h, &
            & restrictions=[restriction(of=c, from=(m1 * x1 + m2 * x2) / (m1 + m2))], &
            & prolongations=[prolongation(of=x1, from=c + d1)])
       call R_h % minimize(estimate, again, continued=.true., by=M_one, converged=predicted)
     end associate
     error stop 'march_estimates: a field of the march was begun from two sources'
  end if
  if (trim(refused) == 'unrestricted' .or. trim(refused) == 'twice') then
     march = chain([dirk(2), dirk(2), dirk(2)], from=[1, 2, 3])
     march = march % extension(n)
     associate (R_h => masses % discretize(pair_h, time=march), P_h => lumped_mass % discretize(lumped_h, time=march))
       estimate = masses_rest % discretize(pair_h)
       if (trim(refused) == 'unrestricted') then
          M_one = discrete_minimizer(R_h, one_step, predictor=P_h)
       else
          M_one = discrete_minimizer(R_h, one_step, predictor=P_h, &
               & restrictions=[restriction(of=c, from=(m1 * x1 + m2 * x2) / (m1 + m2)), restriction(of=y1, from=x1)])
       end if
       call R_h % minimize(estimate, again, continued=.true., by=M_one, converged=predicted)
     end associate
     error stop 'march_estimates: a predictor''s field was begun without one source'
  end if
  do order = 1, 4
     if (order == 1) then
        start = chain([dirk(2), bdf(1), bdf(2)], from=[1, 2, 3])
     else
        start = chain([dirk(2), dirk(order), dirk(order)], from=[1, 2, 3])
     end if
     march = start % extension(n)
     associate (R_h => masses % discretize(pair_h, time=march), P_h => lumped_mass % discretize(lumped_h, time=march))
       M_h = discrete_minimizer(R_h, newton(elimination(dense_direct()), tolerance=1.0e-13_dp))
       estimate = masses_rest % discretize(pair_h)
       call R_h % minimize(estimate, solution, continued=.true., by=M_h, converged=converged)
       call report(converged, 'the two masses converge', num_failures)
       ! the same rows measured by the jacobian's diagonal: the march
       ! reaches the same solution, Newton's line search valid under
       ! the measure
       weighed = newton(elimination(dense_direct()), tolerance=1.0e-13_dp)
       allocate(weighed % measure, source=diagonal_measure())
       M_one = discrete_minimizer(R_h, weighed)
       call R_h % minimize(estimate, again, continued=.true., by=M_one, converged=measured)
       if (measured) measured = maxval(abs(again % value - solution % value)) < 1.0e-9_dp
       call report(measured, 'measured by the jacobian''s diagonal, the two masses reach the same solution', &
            & num_failures)
       M_one = discrete_minimizer(R_h, one_step)
       call R_h % minimize(estimate, again, continued=.true., by=M_one, converged=extrapolated)
       M_one = discrete_minimizer(R_h, one_step, predictor=P_h, &
            & predictor_minimizer=newton(elimination(dense_direct()), tolerance=1.0e-13_dp), &
            & restrictions=to_lumped)
       call R_h % minimize(estimate, again, continued=.true., by=M_one, converged=predicted)
       gap = huge(1.0_dp)
       if (predicted) gap = maxval(abs(again % value - solution % value))
       ! the masses prolonged from their centre alone
       associate (C_h => centre_mass % discretize(centre_h, time=march))
         M_one = discrete_minimizer(R_h, one_step, predictor=C_h, &
              & predictor_minimizer=newton(elimination(dense_direct()), tolerance=1.0e-13_dp), &
              & restrictions=to_centre, prolongations=from_centre)
         call R_h % minimize(estimate, again, continued=.true., by=M_one, converged=prolonged)
         if (prolonged) gap = max(gap, maxval(abs(again % value - solution % value)))
         ! the same, to a tolerance relative to the start the history
         ! would have given, which a start already near the solution
         ! meets rather than divides
         M_one = discrete_minimizer(R_h, two_steps, predictor=C_h, &
              & predictor_minimizer=newton(elimination(dense_direct()), tolerance=1.0e-13_dp), &
              & restrictions=to_centre, prolongations=from_centre)
         call R_h % minimize(estimate, again, continued=.true., by=M_one, converged=relatively)
         ! the graded chain: the masses composing the lumped masses,
         ! composing their centre, through the continuous residual's
         ! constructor, the chain discretized once, on the masses'
         ! instants and chain; no predictor stated to the minimizer. The lumped masses are their
         ! centre's prolongation, so that the chain begins the masses
         ! where their centre begins them, and one step meets them
         if (order == 2) then
            M_one = discrete_minimizer(R_h, one_step, predictor=C_h, &
                 & predictor_minimizer=newton(elimination(dense_direct()), tolerance=1.0e-13_dp), &
                 & restrictions=to_centre, prolongations=from_centre)
            call R_h % minimize(estimate, centred, continued=.true., by=M_one, converged=begun_alike)
            lumped_tiers = continuous_residual(of=lumped_mass, coarser=centre_mass, prolongations=lumped_from_centre)
            masses_tiers = continuous_residual(of=masses, coarser=lumped_tiers, restrictions=to_lumped)
            tiered_h = masses_tiers % discretize(pair_h, time=march)
            M_one = discrete_minimizer(tiered_h, one_step, &
                 & predictor_minimizer=newton(elimination(dense_direct()), tolerance=1.0e-13_dp))
            call tiered_h % minimize(estimate, again, continued=.true., by=M_one, converged=chained)
            if (chained) chained = maxval(abs(again % value - solution % value)) < 1.0e-9_dp
            if (begun_alike) begun_alike = maxval(abs(again % value - centred % value)) < 1.0e-12_dp
            call report(chained, 'one step meets the two masses predicted along the chain of their centre, the &
                 &lumped masses and the masses, each tier composing the next coarser by its constructor', num_failures)
            call report(begun_alike, 'the chain begins the masses where their centre begins them, the lumped &
                 &masses being the centre''s prolongation', num_failures)
         end if
         ! each block's linear systems solved by GMRES along a two-grid
         ! cycle whose coarse space the centre's solution spans
         if (order == 4) then
            levels = multigrid()
            allocate(levels % smoother, source=jacobi())
            allocate(levels % coarse, source=dense_direct())
            levels % max_iterations = 1
            krylov = gmres(preconditioner=levels, restart=60, tolerance=1.0e-12_dp)
            M_one = discrete_minimizer(R_h, newton(elimination(krylov), tolerance=1.0e-12_dp), predictor=C_h, &
                 & predictor_minimizer=newton(elimination(dense_direct()), tolerance=1.0e-13_dp), &
                 & restrictions=to_centre, prolongations=from_centre)
            call R_h % minimize(estimate, again, continued=.true., by=M_one, converged=corrected)
            if (corrected) corrected = maxval(abs(again % value - solution % value)) < 1.0e-9_dp
            call report(corrected, 'the masses corrected along the space their centre spans reach the march''s &
                 &solution', num_failures)
         end if
       end associate
       if (order == 1) then
          print '(a, l2, a, l2, a, l2, a, es9.2)', 'two masses, bdf(2), met in one step: extrapolated', extrapolated, &
               & ', predicted by their centre', predicted, ', prolonged from it', prolonged, &
               & '; the solutions differ by', gap
       else
          print '(a, i0, a, l2, a, l2, a, l2, a, es9.2)', 'two masses, dirk(', order, '), met in one step: &
               &extrapolated', extrapolated, ', predicted by their centre', predicted, ', prolonged from it', &
               & prolonged, '; the solutions differ by', gap
       end if
       call report(.not. extrapolated, 'one step does not meet the two masses from their extrapolated history', &
            & num_failures)
       call report(predicted, 'one step meets the two masses predicted by their centre', num_failures)
       call report(prolonged, 'one step meets the two masses prolonged from their centre', num_failures)
       call report(relatively, 'two steps meet the prolonged masses to a tolerance relative to their history''s &
            &start', num_failures)
       call report(gap < 1.0e-9_dp, 'the predicted masses'' solution is the march''s', num_failures)
     end associate
  end do

  if (num_failures > 0) then
     print '(i0, a)', num_failures, ' propositions failed'
     error stop 'march_estimates: a proposition failed'
  end if
  print '(a)', 'march_estimates: the restart law holds under dirk(2), dirk(3) and dirk(4), and the predictor law &
       &under dirk(2), dirk(3), dirk(4) and bdf(2), with and without fields of the predictor''s own, and &
       &the prolongation law, to a tolerance relative to the history''s start, and along the correction cycle its &
       &derivatives span; and the masses measured by the jacobian''s diagonal'

contains

  !===================================================================!
  ! Returns the maps between two masses and a centre, read from their
  ! placements on one material: each mass on a box centred at d_k, of
  ! mass m_k, placed at first or second plus X - d_k; the centre's tier
  ! c + X, of the centre over. Down (by), the centre the projection of
  ! the masses' places onto its tier, read on the masses' manifold
  ! fine; up (onto), each mass the projection of the centre's place
  ! onto its own, read on the centre's manifold coarse.
  !===================================================================!

  subroutine centre_maps(first, second, over, fine, coarse, by, onto)

    type(continuous_field)         , intent(in)  :: first, second, over
    type(continuous_manifold)      , intent(in)  :: fine, coarse
    type(restriction) , allocatable, intent(out) :: by(:)
    type(prolongation), allocatable, intent(out) :: onto(:)

    real(dp), parameter :: half = 0.05_dp
    type(continuous_manifold) :: material
    type(continuous_field)    :: given(2), placed(2), centre_of, still, frame(3, 3)
    type(continuous_field), allocatable :: xi(:)
    type(placement)           :: masses(2), centre_tier
    real(dp)                  :: d(2), m(2)
    integer                   :: i, k

    d = [d1, d2]
    m = [m1, m2]
    given(1) = first
    given(2) = second
    material  = continuous_manifold(time=interval(0.0_dp, 1.0_dp), space=region('masses'))
    do k = 1, 2
       placed(k) = material % pullback(given(k))
    end do
    centre_of = material % pullback(over)
    still     = continuous_field(material, [0.0_dp])
    frame     = still
    do i = 1, 3
       frame(i, i) = continuous_field(material, [1.0_dp])
    end do

    ! the masses and the centre's tier
    do k = 1, 2
       masses(k) = placement(material, [interval(d(k) - half, d(k) + half), interval(-half, half), &
            &                           interval(-half, half)], [still, still, still], axes=frame, &
            &                density=continuous_field(material, [m(k) / (2.0_dp * half)**3]))
       masses(k) = masses(k) % deform(by=[placed(k) - d(k), still, still], in=[placed(k)])
    end do
    centre_tier = placement(material, [interval(-half, half), interval(-half, half), interval(-half, half)], &
         &                  [centre_of, still, still], axes=frame)

    ! down, the centre; up, each mass
    xi = centre_tier % projection(of=[masses(1) % continuous_field, masses(2) % continuous_field], over=masses)
    by = [restriction(of=over, from=fine % descent(of=xi(1), from=material))]
    allocate(onto(2))
    do k = 1, 2
       xi      = masses(k) % projection(of=[centre_tier % continuous_field])
       onto(k) = prolongation(of=given(k), from=coarse % lift(of=xi(1), from=material))
    end do

  end subroutine centre_maps

  subroutine report(passed, message, num_failures)
    logical         , intent(in)    :: passed
    character(len=*), intent(in)    :: message
    integer         , intent(inout) :: num_failures
    if (passed) then
       print '(a, a)', ' PASS : ', message
    else
       print '(a, a)', ' FAIL : ', message
       num_failures = num_failures + 1
    end if
  end subroutine report

end program march_estimates
