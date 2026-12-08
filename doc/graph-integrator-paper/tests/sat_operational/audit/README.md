# Audit of the two burn optimizations

Two optimizations of the orbit-maintenance burn, the same problem and the same starting burn, differing in the
march only:

- `dirk4/`: DIRK(4) on three windows, 40 s steps on the coasts and 5 s steps from 2395.6 s to 3595.6 s about the
  perigee (`10_opt_windows_dirk40_dirk5`, the optimum of `results.md`).
- `bdfblend4/`: a DIRK(4) start, then the blend of BDF(4) and BDF(5), 5 s steps over the whole orbit
  (`10_opt_windows_bdfblend4_5`).
- `comparison/`: item 7, item 8 and every evaluation of one design on another march.

Every number below is in a CSV, a JSON or a log of these folders. `audit_runs.sh` runs the evaluations,
`audit_timing.py` the timing runs, and `audit_collect.py` writes every CSV and JSON from the logs (run from
`sat_operational/`). Logs above 1 MB compressed are thinned of Newton's per-step rows. The full copies are
untracked, in `../../sat_operational_full_logs/audit/`.

## Flags

The reference is uniform DIRK(4) at 9600 steps, h = 0.625 s. At 2400, 4800 and 9600 steps W_nc is not
monotone, and it moves the same way at both optima: +6.33e-3, +4.41e-3, +5.88e-3 J and −59.59e-3, −61.51e-3,
−60.04e-3 J. The reference is therefore known to within its spread, 1.9e-3 J. The error estimate of each run
grid is its difference from the reference: 0.0059 J for the DIRK(4) windows and 0.0600 J for the blend.

1. **Item 8, DIRK(4) windows: the halved grid's shortfall is clearly larger than the estimate.** On the halved
   windows the optimum gives W_nc = −0.0214 J, g_E = +2.9e-6. That is 3.6 times the estimate of 0.0059 J. The
   halved windowed march disagrees with the reference by 0.027 J. On the reference the optimum is feasible,
   W_nc = +0.0059 J. The disagreement is measured and is not explained here.
2. **Item 7: the two designs differ by more than the halving difference of the DIRK(4) windows.** The impulses
   differ by 9.5e-6 N s (relative 9.5e-6) and t_s by 0.022 s. The halving of the DIRK(4) windows moves W_nc by
   0.0214 J, or 0.0214 × μ_E / v_c = 2.7e-6 N s of impulse. The halving of the blend moves W_nc by 0.106 J,
   or 1.35e-5 N s, which is larger than the difference of the designs.
3. **Item 8, blend: no flag.** On its halved grid the blended optimum has no shortfall, W_nc = +0.106 J. On the
   reference it lacks 0.0600 J, g_E = +8.1e-6, which equals its estimated error, so it is discretization error.
   It is ten times the error of the DIRK(4) windows. With the constraint tightened by it, energy_gain = 0.0600 J,
   the blended optimum's impulse rises by 7.64e-6 N s to 0.99332656 N s, 1.8e-6 N s below the DIRK(4) optimum
   (`bdfblend4/runs/opt_energy_gain_0.0600`). μ_E ΔW/v_c = 0.95228 × 0.0600 / 7474.4 = 7.6e-6 N s predicts the
   rise.
4. **Eq. (18) is not provided by this program.** Eq. (18) needs the second derivatives of the objective
   functional with respect to the instants, held by constraints. The laws of the satellite read t, and the library
   refuses to move the instants of such laws. The difference from the reference stands in its place.

## Item 1. The scheme used (`*/config/`, `*/item1_march.csv`, `*/item1_summary.json`)

| | dirk4 | bdfblend4 |
|---|---|---|
| configuration | `dirk4/config/setup.txt` | `bdfblend4/config/setup.txt` |
| commit of the audited run (`config/provenance.txt`) | 725edd1 with uncommitted edits of `satellite_dynamics.f90`, not recorded | 9a0d711 with uncommitted edits of `satellite_dynamics.f90`, not recorded |
| rerun at a clean commit | `dirk4/runs/opt_clean_b04de0c`, at 73e05ce, whose program is that of b04de0c | `bdfblend4/runs/opt_clean_b04de0c`, likewise |
| chain | DIRK(4) on every step | DIRK(4) on steps 1–4, which end at 19.9926 s. Then the blend on steps 5–1200 |
| instants, steps | 361, 360 | 1201, 1200 |
| h_n | 39.927 s to 2395.6 s, 5.000 s to 3595.6 s, 40.036 s to the end | 4.998157 s throughout |

The blend weight is fixed by the family and is not a default or a choice of an adaptive pool. The blend
`blend(of=[bdf(4), bdf(5)], cancelling=DISSIPATION)` solves for the weights that cancel the term of the power 6
of the dissipation. That term is 6! C_6 = 240 for BDF(4) and −120 for BDF(5), so θ = 1/3 on BDF(4) and 2/3 on
BDF(5) (`src/operation_family.f90`, the comment above `family_blended_cancelling`). The program uses no pool. The
march is the `windows` entry of the setup.

Newton's tolerance is the same in every block: 1e-12, balanced, |F| ≤ 10⁻¹² (|F_0| + ‖ |J| |x| + |rhs| ‖), with
the chord (`newton(elimination(dense_direct()), tolerance=1.0e-12_dp, chord=.true.)` in the program). Two of the
1196 blend blocks accept with |F|/|F_0| = 1. They are the first two, at t < 30 s, with |F| = 0.374 and 0.709
(`*/runs/timing/run_timed.log.gz`). The 361 DIRK(4) blocks reduce every residual.

Each clean rerun reproduces its audited run's burn record (thrust, start, length, impulse, W_nc and μ_E) to
every printed digit, at the same iterate.

Why this scheme: the DIRK(4) windows are the configured march of `results.md`, chosen by the refinement
criterion of the brief. The blend was asked for as a second reference. It is set by configuration, the `windows`
entry `bdf_blend 4 5 5997.788`. The program refuses this blend as a flight's `scheme`, because it gains energy on
an oscillation and is only A(61°)-stable. The `windows` entry admits it.

## Item 2. The design iteration (`*/item2_history.csv`, `*/item2_totals.json`)

`item2_history.csv` gives, per iterate: z = (F_b/F_max, t_s/T, Δt/T), I/I_0, g_E, the stationarity residual
|dJ/ds + Aᵀμ|, the active bounds, μ_E and the multipliers of the six bounds. The residual is the KKT stationarity residual
the program prints, the norm of the gradient of the Lagrangian with the multipliers of the iterate. I_0 = I_s = F_b Δt/2 of the
starting burn, 0.99118607 N s, so I/I_0 is the program's J.

| | dirk4 | bdfblend4 |
|---|---|---|
| iterations, function evaluations, gradient evaluations | 38, 38, 38 | 32, 32, 32 |
| termination | KKT, residual 3.0e-10 | KKT, residual 1.1e-9 |
| μ_E | 0.9522811 | 0.9522802 |
| μ of the active bound F_b ≤ F_max | 4.088e-4 | 4.086e-4 |

Each evaluation is one march with its tangent and its adjoint, so the counts are equal. The trim's iteration
before it is excluded.

## Item 3. Gradients (`*/item3_gradients.csv`)

dW_nc/dz and dI/dz, at the starting and the optimal burn. T is the tangent (the expansion), A the adjoint (the
reverse sweep) and C the central differences, at relative steps of F_b and of 100 s for t_s and Δt. The plateau
step is the step of the least |C(h) − C(10 h)|, chosen without A. The column `exact_pulse_dI` is dI/dz of the
continuous sin² pulse, Δt/2, 0 and F_b/2.

At the plateau steps:

| | | dirk4 \|A−T\|/\|T\| | dirk4 \|A−C\|/\|C\| | bdfblend4 \|A−T\|/\|T\| | bdfblend4 \|A−C\|/\|C\| |
|---|---|---|---|---|---|
| start, W_nc | F_b, t_s, Δt | 3.5e-12, 2.3e-8, 3.2e-11 | 7.3e-12, 4.5e-7, 2.8e-8 | 6.4e-13, 4.3e-10, 1.1e-12 | 2.4e-9, 1.4e-5, 5.5e-8 |
| start, I | F_b, t_s, Δt | 4.3e-16, 3.2e-13, 2.1e-15 | 4.3e-14, 2.1e-8, 1.4e-10 | 0, 5.1e-14, 3.5e-16 | 7.2e-13, 3.4e-8, 1.3e-10 |
| optimum, W_nc | F_b, t_s, Δt | 5.8e-14, 8.8e-8, 1.5e-11 | 1.1e-10, 2.3e-6, 1.6e-8 | 3.8e-14, 1.4e-8, 1.9e-13 | 9.7e-10, 4.3e-5, 6.1e-9 |
| optimum, I | F_b, t_s, Δt | 0, 4.9e-12, 3.5e-16 | 2.9e-12, 2.7e-8, 1.9e-10 | 0, 4.4e-12, 0 | 1.2e-12, 8.1e-8, 1.8e-10 |

At the optimum, dW_nc/dt_s is small, −5.9e-3 J/s and −1.6e-3 J/s, as stationarity requires. Its relative central
difference error is the largest of the table for that reason. The other entries agree to the rounding of the
differences.

## Item 4. The optimum on the halved grid (`*/item4_halved.csv`)

The windows' steps are halved and the scheme held fixed: A2 = DIRK(4) at 20 s and 2.5 s, B2 = the blend at
2.49908 s, 2400 steps.

| | march | instants | W_nc (J) | I (N s) | g_E | g_E ≤ 0 |
|---|---|---|---|---|---|---|
| dirk4 optimum | A | 361 | +2.4e-10 | 0.99332832 | −3.2e-14 | yes |
| | A2 | 721 | −0.021382 | 0.99332851 | +2.9e-6 | **no** |
| bdfblend4 optimum | B | 1201 | −4.6e-10 | 0.99331892 | +6.2e-14 | yes, on the bound |
| | B2 | 2401 | +0.106061 | 0.99332013 | −1.4e-5 | yes |

## Item 5. Physics (`*/item5_physics.csv`, `*/item5_events.csv`)

E(t) − E(0) in J, the power P(t) in W, the thrust f(t) in mN and the altitude in km, against t in s, for the
baseline and the optimum, at the 601 recorded instants (9.996 s apart). These instants are of the flight that
follows each study, which flies the burn found on uniform DIRK(4) at 600 steps (`steps`, `scheme`, `order` of
the setup), not of the windowed march. E, P and the altitude are read from the instant records of
`satellite_dynamics.jsonl.gz`. f(t) is computed from the burn by its sin² law, F_b sin²(π (t − t_s)/Δt) on the
arc. The events give the perigee time
2995.555 s, the baseline burn 2797.318 s to 3193.793 s, and the optimal burn 2927.578 s to 3324.909 s (dirk4)
and 2927.556 s to 3324.884 s (bdfblend4).

## Item 6. Cost (`*/item6_cost.json`)

One process on an otherwise idle 4-core machine, `audit_timing.py`, with the first march of the burn's design
iteration. The forward solve runs from its first block to its first adjoint block, and the adjoint solve from
there to the end of the march.

| | dirk4 | bdfblend4 |
|---|---|---|
| forward solve (s) | 0.956 | 1.786 |
| adjoint solve (s) | 0.327 | 0.841 |
| linear solves per forward solve (factorizations) | 2769 (18) | 2955 (11) |
| linear solves per adjoint solve | 361 | 1201 |

The times include the output of the per-step Newton rows, at verbosity 1.

## Item 7. Comparison (`comparison/item7_designs.csv`, `comparison/item7_cost.csv`, `comparison/item7_cross.csv`)

| | dirk4 | bdfblend4 | relative difference |
|---|---|---|---|
| F_b/F_max | 1 | 1 | 0 |
| t_s/T | 0.48810963 | 0.48810592 | 7.6e-6 |
| Δt/T | 0.066246325 | 0.066245765 | 8.5e-6 |
| I/I_0 | 1.00216130 | 1.00215181 | 9.5e-6 |
| g_E | −3.2e-14 | +6.2e-14 | both on the bound |
| μ_E | 0.95228115 | 0.95228020 | 1.0e-6 |
| μ (F_b ≤ F_max) | 4.0882e-4 | 4.0862e-4 | 4.7e-4 |

Wall time per iteration: 7.6 s and 7.3 s in the optimizations (cores shared with other runs), and 1.28 s and
2.63 s for a forward and an adjoint solve alone (item 6).

Each optimum under each march (`item7_cross.csv`):

| design | A | A2 | B | B2 | uniform 2400 | uniform 4800 | uniform 9600 |
|---|---|---|---|---|---|---|---|
| dirk4 optimum, W_nc (J) | +2.4e-10 | −0.0214 | +0.0659 | +0.1720 | +0.0063 | +0.0044 | +0.0059 |
| bdfblend4 optimum, W_nc (J) | −0.0658 | −0.0873 | −4.6e-10 | +0.1061 | −0.0596 | −0.0615 | −0.0600 |

I and g_E for all fourteen, with uniform 2400, are in the CSV. See flags 1 to 3.

## Item 8. The energy constraint under refinement (`comparison/item8_energy_constraint.csv`)

E_gain = 0 in both optimizations, so W_nc − E_gain = W_nc. E_s = 7408.507 J and the drag loss over one orbit is
|W_D| = 7799.741 J.

| optimum | march | W_nc − E_gain (J) | / E_s | / \|W_D\| | difference from uniform 9600 (J) |
|---|---|---|---|---|---|
| dirk4 | run grid A | +2.4e-10 | 3.2e-14 | 3.1e-14 | −0.0059 |
| | halved A2 | −0.0214 | −2.9e-6 | −2.7e-6 | −0.0273 |
| bdfblend4 | run grid B | −4.6e-10 | −6.2e-14 | −5.9e-14 | +0.0600 |
| | halved B2 | +0.1061 | +1.4e-5 | +1.4e-5 | +0.1661 |

Eq. (18) is not available (flag 4). The estimate of each run grid's error is its difference from the
reference, 0.0059 J (DIRK(4) windows) and 0.0600 J (blend), with the reference's spread of 1.9e-3 J.

- DIRK(4) windows: the halved grid's shortfall, 0.0214 J, is clearly larger than the estimate, 0.0059 J. This is
  flagged (flag 1). The optimum is feasible on the reference.
- Blend: the halved grid shows no shortfall. The shortfall on the reference, 0.0600 J, or 8.1e-6 of E_s and
  7.7e-6 of the drag loss, equals the estimate and is discretization error (flag 3).

The optional run with W_nc ≥ E_gain + 0.0600 J (`bdfblend4/runs/opt_energy_gain_0.0600`) meets KKT at iterate 32.
It gives I = 0.99332656 N s, so I/I_0 rises from 1.00215181 to 1.00215952, by 7.7e-6.
