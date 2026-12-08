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
-0.12, 1.57 and 1.90. **This is not the expected fourth order**: either the march is not yet asymptotic, or a
non-smooth term elsewhere in the physics limits it. That question is open.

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

**Open: an inconsistency in the optimization on B.** At B's optimum, the march inside the optimization gives
W_nc = 1.160e-7 J, while a fresh march at the same design gives 1.234e-7 J. Its stationarity also disagrees with
the fresh sensitivity, dW/dt_s = 2.4e-5 J/s, which the KKT residual of 1.1e-8 excludes. On D the two marches
agree to 9e-11 J. The leading hypothesis: when the design iteration moves the instants (`instants_at_design`),
the variable-step BDF coefficients, which depend on the step ratios, are not formed again, so B's march is the
one of the old instants. DIRK has no such dependence. This is not yet verified.
