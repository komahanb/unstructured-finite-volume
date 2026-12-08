# Burn-aligned instants: design-dependent instants for physics that reads the time

The library change is commit b294976, and the programs are in c68e914. Both are on graph-time-integrators and
neither is pushed. Every satellite run uses one binary, built from those sources (worktree commits 24ec0d9 and
331c083, identical sources). It is kept untracked as
`../sat_operational_full_logs/bin/satellite_dynamics_burn_aligned_24ec0d9`, md5
95c290b99b4fe89c2e5c587b2e3b9714. Every run is at Newton's tolerance 1e-14. `burn_aligned_collect.py` asserts
the tolerance and the md5 of every run it reads, and writes every CSV from the logs. Each run folder holds
`setup.txt`, `provenance.txt`, `time.log`, `run.log.gz` and `satellite_dynamics.jsonl.gz`. The two optimization
logs are thinned (see `THINNED.txt` in each), and their full copies are kept untracked in
`../sat_operational_full_logs/burn_aligned_full/`.

The marches:

- D is burn-aligned DIRK(4) on the windows [0, t_a], [t_a, t_s], [t_s, t_s+dt], [t_s+dt, t_b] and [t_b, T], with
  60, 80, 79, 80 and 60 equal steps, where t_a = 2395.6 s and t_b = 3595.6 s.
- B is a DIRK(4) start, then the BDF(4)/BDF(5) blend, on the same windows with 479, 80, 79, 80 and 480 steps.
- D16 is D with every count times 16.
- U9600 is uniform DIRK(4) with 9600 steps.

| Item | Request | Files |
|---|---|---|
| A.1-A.3 | dR/dt from the expression graph; the moving and pinned instants, forward, tangent and adjoint; the functionals' term w_n dF/dt dt_node/dt_m at every node, stage nodes included (addendum); the two refusals removed | commit b294976 (`src/operation_*.f90`) |
| A.4a | dR/dt of sin(wt) and of the sin^2 clamp, inside and outside the burn: tangent sweep = reverse pass = symbolic, exactly; central differences agree to about 1e-10 of the scale (7.9e-7 at the clamp's two ends, its one-sided curvature) | `forced_oscillator/partial.log` |
| A.4b | q'' + q = sin(wt): dG/dt_n at every interior instant for G = int q^2 dt and G2 = int q sin(wt) dt, on DIRK(4) and BDF(3). max abs(A-T)/max abs(C): 3.9e-11, 1.7e-11, 2.4e-14, 2.1e-14. max abs(A-C)/max abs(C): 1.2e-7, 5.4e-8, 8.6e-11, 2.0e-10 | `forced_oscillator/instants.log` |
| A.4c | the Eq. (18) estimate against the true error, adaptive DIRK(4) to a tolerance of 1e-8 relative: G, estimate -5.503e-9 against the true -5.48e-9 (264 instants); G2, estimate 1.240e-8 against the true 1.24e-8 (283 instants) | `forced_oscillator/adaptive.log` |
| B.5 | instants pinned to functions of the design, t_k - tau_k(z) = 0, dG/dz = -kappa - sum pi_k dtau_k/dz; the windows table `burn_windows`; a non-positive step stops the program. The admissible range is printed (`march:` line). In the burn study the bounds of t_s are t_a <= t_s and t_s + dt <= t_b, in place of 0 <= t_s and t_s + dt <= T | commits b294976 and c68e914 |
| B.6 | the clamp at the burn's ends needs no change: with the instants on the ends, the clamp's argument is exactly 0 or 1 there and moves with t_s and dt, so its jet is zero, and sin(pi phi) = 0 makes the one-sided derivatives agree | (none) |
| C.7 | t_s + k h/8 = k 0.625 s, k = 0..8, dt fixed, D against U9600 at the same shift | `c7_shift.csv`, `c7_shift_summary.csv`; runs `work_base_D`, `shift_k*_D`, `../followup2/runs/shift_k*_U9600`, `ref_base_U9600` |
| C.8 | counts times 2^j, j = 0..4, and the observed order | `c8_convergence.csv`; runs `work_base_D`, `converge_j*_D` |
| C.9 | dW_nc/dz and dI/dz at the baseline and at each optimum: tangent, adjoint, central differences | `c9_derivatives.csv`; runs `work_*`, `impulse_*`, `cd_*` |
| C.10 | the baseline and each optimum on its own march, on D16 and on U9600 | `c10_references.csv`; runs `ref_*` |
| D.11 | the optimizations on D and on B: history, KKT conditions, multipliers, the optimum on the references, the cost of one forward and one adjoint solve | `d11_history_D.csv`, `d11_history_B.csv`, `d11_totals.json`; runs `opt_D`, `opt_B`, `timing_D`, `timing_B` |
| D.12 | optional, not done | |

The scripts:

- `burn_aligned_runs.sh` runs the stages smoke, baseline, optima and timing.
- `burn_aligned_timing.py` times one forward and one adjoint solve.
- `burn_aligned_collect.py` writes the CSVs. Its output is in `burn_aligned_collect.log`.
- The optima are `optimum_burn_D.txt` and `optimum_burn_B.txt`.

The forced oscillator's binary is described in `forced_oscillator/binary_md5.txt`.

## Results

**C.7.** On D, W_nc - W_U9600 changes smoothly with the shift, from -1.11e-2 to -7.5e-3 J and back to
-9.1e-3 J, a spread of 3.6e-3 J. The mean absolute difference is 8.6e-3 J and the largest is 1.11e-2 J. On the
earlier variable-step march A, the mean was 7.7e-3 J and the largest 1.53e-2 J, with a change of sign. So the
aligned instants remove the jitter, but not the level of the error: the level is set by the 40 s coast steps.
U9600 on this binary equals U9600 on the second follow-up's binary to all digits printed.

**C.8.** The successive differences are 1.79e-2, -1.95e-2, -6.56e-3 and -1.76e-3 J. The observed orders are
-0.12, 1.57 and 1.90. This is second order, not the fourth order expected. The follow-up below names the term
that limits it.

**C.9.** The tangent and the adjoint agree to between 1e-13 and 2.5e-10 relative on D. B agrees less well along
t_s: 2.7e-7 at the baseline and 2.1e-3 at its optimum, where the value is small. Against central differences:
- along F_b and dt, agreement is to between 1e-11 and 1e-8 relative;
- along t_s at the baseline, D agrees to 4.7e-8 and B to 3e-5;
- dI/dz equals the exact (dt/2, 0, F_b/2) on D.

At the optimum of D, dW_nc/dt_s = -2.1e-8 J/s (tangent and adjoint), which is stationary. The central
differences there give -5.6e-8 J/s, about 4e-7 of the derivative's scale at the baseline: they are at their
noise. At the optimum of B, dW_nc/dt_s = 2.43e-5 J/s by the tangent, the adjoint and the central differences
alike (to 7%).

**C.10.** On the fine marches, dW/dt_s at the optimum of D is +1.58e-3 J/s (D16) and +1.50e-3 J/s (U9600). At
the optimum of B it is -1.58e-4 and -1.44e-4 J/s. Interpolation puts the converged stationary start at about
t_s = 2927.55 s. That agrees with the earlier windows optima (2927.58 and 2927.56 s). D's t_s is 2.6 s early and
B's is 0.26 s late.
- D's optimum on U9600: W_nc = +3.7e-3 J, feasible.
- B's optimum on U9600: W_nc = -3.0e-3 J, infeasible by g_E = 4.0e-7.

**D.11.** Both optimizations meet the KKT conditions with F_b on its bound (multipliers 4.5e-4 and 4.0e-4).

| | Iterates | Stationarity | t_s | dt | I | mu_E | Wall time |
|---|---|---|---|---|---|---|---|
| D | 24 | 2.25e-8 | 2924.985 s | 397.331 s | 0.99332817 N s | 0.9523 | 113 s |
| B | 29 | 1.12e-8 | 2927.808 s | 397.331 s | 0.99332727 N s | | 403 s |

One solve, one process:
- D: forward 1.17 s, adjoint 0.56 s (360 blocks);
- B: forward 3.78 s, adjoint 2.32 s (1199 blocks).

**The optimization on B, resolved.** See the follow-up below. The KKT point is genuine, and the gap between the
march inside the optimization and a fresh march came from where the instants were placed. The variable-step
coefficients were not stale.

## Follow-up: the blend, the order of C.8, and the source

The library is commit d46712f, and the programs are in fbec325 (worktree commits e0c153d and f9dd5f1, identical
sources). The binary is `../sat_operational_full_logs/bin/satellite_dynamics_burn_aligned_f9dd5f1`, md5
01636998bccc4b8467145fe5344d5cba. The runs are in `runs_f9dd5f1/`, made by `blend_rerun.sh`. The tables are
written by `blend_rerun_collect.py` (its output is in `blend_rerun_collect.log`).

**The variable-step coefficients are formed again whenever the instants move.**
- `block_rows` forms each block's weights from the current steps (`weights_of` with `points % step`) at every
  march. Nothing is cached.
- Their derivatives in the steps, which reach dG/dz through the dtau/dz term, are formed the same way
  (`weight_table` along the expansion, `instant_table` in the instants).

**The KKT point on B was genuine.** On B the impulse's quadrature is not exact: I depends on t_s, dI/dt_s =
3.1e-9 N s/s, against 1e-17 on D. So at B's optimum dW/dt_s = 2.43e-5 J/s does not vanish. The objective's term
along t_s, dJ/ds_2 = (dI/dt_s) T / I_0 = 1.8740e-5, balances the energy's, mu_E dg_E/ds_2 = -1.8736e-5. The sum
is 3e-9, within the stationarity tolerance (`d11b_totals.json`, `along_t_s`).

**The gap between the march inside the optimization and a fresh march came from the placement of the instants.**
The two placements were:
- inside the optimization, t_k0 + R (s - s0), from the instants at the starting design;
- in a fresh march, window by window, from the windows' ends.

They differed by about 1e-13 s. The multistep weights read the ratios of the steps, which moved W by 7e-9 J at
the same design. A march started at B's former optimum without moving the instants gave the fresh value to the
bit. Commit d46712f places the instants by one sum, t = c + R s, at every design. The program supplies the
offset c, a constant of the windows.

At each optimum, the march inside the optimization against a fresh march (`d11b_agreement.csv`):

| | W_nc | I |
|---|---|---|
| B | equal to the bit | equal to the bit |
| D | differs by 7.6e-10 J, 1e-13 of the 7.8e3 J work flows (Newton's tolerance, the two solves started from different estimates) | equal to the bit |

**D.11(b) again** (`d11b_history_B.csv`, `d11b_totals.json`):

| | Iterates | Stationarity | t_s | dt | I | mu_E | Wall time | One forward + adjoint solve |
|---|---|---|---|---|---|---|---|---|
| B | 38 | 2.4e-9 | 2927.80759 s | 397.33082 s | 0.99332727 N s | 0.95228 | 378 s | 3.54 s + 2.15 s |

F_b is on its bound, with multiplier 4.05e-4. The optimum moved by 1.3e-5 s from the first run. D's optimum on
this binary moved by 2.3e-9 s.

**C.10 for the blend again** (`c10b_references.csv`):

| Design | March | W_nc | g_E | Feasible | dW/dt_s |
|---|---|---|---|---|---|
| B's optimum | U9600 | -2.97e-3 J | 4.0e-7 | no | -1.44e-4 J/s |
| B's optimum | D16 | -4.20e-3 J | | no | -1.58e-4 J/s |
| D's optimum (first run) | U9600 | | | | +1.50e-3 J/s |

The converged stationary start therefore lies between the two optima, at about 2927.55 s.

**C.8 by term** (`c8_convergence_by_term.csv`; runs `coast_j*_D` and `coast_rigid_j*_D` on binary 95c290b9). The
observed orders at j = 1..3:

| Flight | Thrust work | Drag work |
|---|---|---|
| D, the baseline burn | 2.15, 2.03, 1.99 | 0.40, 1.54, 1.90 |
| Coast only (a thrust of 1e-15 N, whose work is 1.6e-9 J) | 2.15, 2.03, 1.99 | 0.40, 1.54, 1.90 |
| Coast only, without the reaction wheels (one rigid body, no joint) | 2.15, 2.03, 1.99 | 0.52, 1.54, 1.89 |

The thrust work has the same relative error, 7.66e-7, with and without the burn's effect on the orbit. So the
order is a property of the march, and these causes are ruled out:
- the clamp;
- the burn;
- the joints of the wheels;
- the trim, which is solved on its own grid of 0, 10 and 20 s, with the same torques at every count;
- the integrator: on the forced oscillator, a law of degree two like the satellite's, DIRK(4) gives 4.00 on
  uniform instants and on windows whose steps change eightfold at their ends (`forced_oscillator/order.log`).

**The term that limits the order is the way each body's Euler-parameter norm, eta^2 + eps.eps - 1 = 0, is stated**
(`body` and `normalized` in `multibody_dynamics.f90`, and every joint's conditions in `joint`). The condition is
stated at three levels: D^2 c, c and Dc. Each has its own multiplier (`norm`, `norm_mu`, `norm_nu`), and the
reactions enter the motion, the rates and the kinematics. The single rigid body has this condition, so it is
present without the wheels' joints. The pendulum in Cartesian coordinates, its length a condition, isolates
the effect on the same DIRK(4) (`forced_oscillator/pendulum*.log`):

| The pendulum's length stated as | Observed orders |
|---|---|
| c alone, with one multiplier (index three) | 1.62, 1.36, 1.15, 1.06 |
| c, Dc and D^2 c, each with its own multiplier, as the mechanism states it | 2.49, 2.36, 2.23, 2.13 |
| D^2 c alone, with one multiplier (index one) | 4.90, 4.97, 5.06, 5.21 |

The three-level form converges at order 2, the order of the satellite's thrust and drag works. The index-one
law alone converges at order 4 or better, and the three forms tend to the same limit.

The forced oscillator's binary for `order.log` and `pendulum.log` is described in
`forced_oscillator/binary_md5_order.txt`.

## C.8 with each body's norm by its law of index one

Commit efa9ea6 adds `norm_law` to the mechanism. `levels` is the default and the law before: D^2 c, c and Dc,
each with a multiplier. `acceleration` is D^2 c alone with its multiplier, the law of index one. The runs are
in `runs_index_one/`, made by `burn_aligned_runs.sh index_one`, on binary
`../sat_operational_full_logs/bin/satellite_dynamics_norm_law` (md5 a3383f54568eec90487269a73d5f19a8,
library d46712f). Their rows in `c8_convergence_by_term.csv` have `norm_law = acceleration`.

**The index-one law does not converge on the satellite.** As the counts double, the thrust work moves by
1.2e-3, 4.2e-3, 3.0e-2 and 5.7e-2 J, away from the limit of the levels form. On the pendulum the same law
reached order 4 or better.

**The cause is drift-off.** Nothing restores c, so any error in the law D^2 c = 0 is integrated twice over
the orbit. The program's record march (600 uniform steps) ends with |q|^2 = 0.99956 under `acceleration`,
against 1.00000 under `levels`. The error that drives it is Newton's. On the rigid coast at j1 (the
`tolerance_*` runs):

| Newton's tolerance | Drag work, acceleration | Drag work, levels |
|---|---|---|
| 1e-12 | -7793.3316 J | -7796.12016 J |
| 1e-13 | -7796.0106 J | |
| 1e-14 | -7796.0862 J | -7796.11986 J |
| 1e-15 | -7796.0851 J | |

The tolerance is balanced over the whole block, so the orbital rows dominate it. The residual left in the
attitude's D^2 c row is then large compared with the norm, and over thousands of steps its double integral
outgrows the truncation error. The more steps, the larger it grows. In the levels form c is itself a row at
every moment, so the same tolerance moves the work by only 3e-4 J. On the pendulum, with unit scales, at
most 385 steps and t = 6, the floor never showed.

So neither law gives the satellite order 4 under DIRK(4). The three levels hold c and lose order at the
stages. D^2 c alone keeps the order of each step but loses c over the orbit.

## A.4 the baseline's shortfall by its parts, at Newton's tolerance 1e-14

**Where the numbers come from.**
- Runs: `runs_a4/`, made by `burn_aligned_runs.sh a4`, at the baseline burn (F_b = 5 mN, t_s = 2797.3181377 s,
  dt = 396.4744291 s). Each baseline is paired with the flight without a burn, a thrust of 1e-15 N at the same
  start and length.
- Table: `a4_shortfall.csv`, written by `a4_collect.py`, with every number mapped to its run.
- Binary: `../sat_operational_full_logs/bin/satellite_dynamics_a4`, md5 b47b888595eb47c9f968c592adcc12b4
  (library d46712f, program 8f4d96a). Program 8f4d96a adds two integrals by the march's own quadrature,
  int f e.v dt and int f |v| dt, and prints t, f, r, |v|, e.v and |e| at every instant within ten seconds of the
  burn. The march is unchanged.

**Agreement with the binary of the other items, 95c290b9** (`a4_same_march.csv`):
- On U9600, W_nc and the thrust work agree to the bit.
- On D, W_nc differs by 2.9e-10 J. That is the 1e-13 s placement change of d46712f.

**The decomposition.** Write f for the thrust, e for the engine's axis, v for the centre's velocity, I = int f dt
and v_p for the speed at the perigee. The rest of the supply, W_D, is the drag; the torquers' trim torques are
below 1.2e-6 N m. Then

    S = -W_nc = misalignment + speed - (W_D,burn - W_D,0) + sizing - W_M

where:
- misalignment = int f |v| (1 - cos theta) dt;
- speed = int f (v_p - |v|) dt;
- sizing = |W_D,0| - v_p I;
- W_M is the work of the thrust's moment about the centre.

The perigee is the least r over the march's instants, refined by a parabola through three instants (1.25 s
apart on U9600, 10 s on D).

| | U9600 | D |
|---|---|---|
| S = -W_nc | 21.822417 J | 21.833526 J |
| W_T = int f e.v dt (the moment's work is 8e-11 J) | 7777.902271 J | 7777.894521 J |
| W_D,burn | -7799.724688 J | -7799.728047 J |
| W_D,0 | -7799.741856 J | -7799.745220 J |
| I | 0.991186073 N s | 0.991186073 N s |
| v_p | 7869.0991 m/s | 7869.0981 m/s |
| theta at the perigee | 4.1525 deg | 4.1532 deg |
| misalignment | 20.5675 J | 20.5743 J |
| speed | 1.2716 J | 1.2716 J |
| -(W_D,burn - W_D,0) | -0.0172 J | -0.0172 J |
| sizing, \|W_D,0\| - v_p I | 0.0004 J | 0.0047 J |
| residual, S less the parts | -1.6e-13 J | -3.5e-13 J |

The paper's 20.57 J and 1.28 J are the misalignment and the speed. They agree with these to 0.003 J and 0.008 J.
They sum to 21.84 J, more than S. The difference is the third part, which the paper leaves out: the burn
lowers the drag's work by 0.0172 J, because it changes the orbit after it. The sizing of the impulse
is 4e-4 J on U9600: the baseline's impulse at the perigee's speed matches the drag's work without a burn to
5e-8 of it. The paper's 21.76 J predates the 1e-14 runs. At this tolerance S is 21.822 J on U9600 and 21.834 J
on D.

On D, the perigee is read from instants 10 s apart, so the split between speed and sizing moves by about
4e-3 J against U9600. Their sum agrees to 2e-3 J.
