# Review reruns R1 to R6

Every run of this folder is on one build, library 8d1b9f4 and programs 9cabe99, whose binaries are pinned in
`../sat_operational_full_logs/bin/review/` (MD5 in each run's `provenance.txt`):

| Binary | MD5 |
|---|---|
| satellite_dynamics | f0f783d9238274216dd075ee99a027c3 |
| van_der_pol | f7c033f4b0165836b2f57d57bebf0e85 |
| van_der_pol_stiff | 95c807fa3c13900cf0282e623ea2fd38 |
| van_der_pol_schemes | f3e1d41a8b2266cc6f3d688390b399c0 |

The spacecraft is marched at the Newton tolerance 1e-14 throughout, as the burn-aligned items are. The paper is not
edited. Where a figure or a table of the paper disagrees with a run, the correction is stated here as a proposal.

**Reconciliation.** The baseline on burn-aligned DIRK(4) (D) on this binary, `r0/base_D`, gives W_nc, W_T, the drag's
work and the impulse equal to the bit to those of `runs_a4/base_D` on binary b47b8885 (`r0_reconcile.csv`). The
changes of 8d1b9f4 and 9cabe99 therefore leave the spacecraft's march unchanged, and the items of A.4 stand.

Scripts: `r1_runs.sh`, `sat_runs.sh STAGE` and the collectors `r1_collect.py`, `r5_collect.py`, `sat_collect.py`.

## R1 The pool ranked by the Lagrangian's stationary value

The ranking of a family f at a step is now its Lagrangian per unit time at the steps per unit time n after the
stability bound,

    l_f = w_f n + lambda a_f n^(-p_f),     n = max(n_acc, max(sigma_(k-1), sigma_k) / zeta_f),
    n_acc = (lambda p_f a_f / w_f)^(1/(p_f+1)),

with w_f the solutions per step, a_f the adjoint-weighted error density of the step and lambda the multiplier of the
tolerance. The ranking before (`ranking = 'accuracy'`) is (1 + 1/p_f) w_f n, which equals l_f where n = n_acc. The two
therefore differ only on the steps where the stability bound raises n.

Runs: `r1/<case>_<stability term>_<ranking>_<Newton tolerance>/`, each with `run.log`, the instants of the design
(`stiff_adaptive_*.csv` at z = 10, `pool_instants.csv` at z = 1) and `provenance.txt`. `r1_designs.csv` holds the rows
below, and `r1_steps_<run>.csv` each step of each run: its ends, h, its family, h omega and zeta (the data of Figs. 12,
13 and 14). The stiff case is `van_der_pol_stiff 10 20 401 bdf2 1e-6 adaptive 1 <yes|no> <ranking> <tol>`, the z = 1
case is design (g) of `van_der_pol 11 2 0 1 0.5 <tol> <ranking>`. The paper's runs are at Newton tolerances 1e-12
(z = 10) and 1e-13 (z = 1), so each case is run at that tolerance and at 1e-14.

The counts of a family are read from the pool's line of runs of the design returned (they sum to the instants less
one). The error is G_ref - G with G_ref = 52.055143619 (z = 10) and 3.0969362409 (z = 1), the references of the paper.
A step is beyond its interval of absolute stability where h max(omega_(k-1), omega_k) > zeta, with omega = max(z (q^2 -
1), 0) at the instants of the design, and zeta = 6 for AM(3), 3 for AM(4), unbounded for DIRK, AM(2) and BDF. AM(p) is
the implicit Adams-Moulton family the paper calls ABM(p).

| z | Stability term | Ranking | Newton tol. | Instants | Solutions | Steps of each family | G_ref - G | Estimate | Beyond | Beyond by family |
|---|---|---|---|---|---|---|---|---|---|---|
| 10 | no | accuracy | 1e-12 | 521 | 582 | AM(2) 13, AM(3) 12, AM(4) 473, DIRK(2) 2, DIRK(3) 10, DIRK(4) 10 | 4.45e-5 | 4.42e-5 | 28 | AM(3) 1, AM(4) 27 |
| 10 | no | lagrangian | 1e-12 | 521 | 582 | the same | 4.45e-5 | 4.42e-5 | 28 | the same |
| 10 | no | accuracy | 1e-14 | 531 | 637 | AM(2) 4, AM(3) 32, AM(4) 462, BDF(2) 1, DIRK(2) 1, DIRK(3) 7, DIRK(4) 23 | 9.17e-6 | 9.40e-6 | 18 | AM(3) 8, AM(4) 10 |
| 10 | no | lagrangian | 1e-14 | 531 | 637 | the same | 9.17e-6 | 9.40e-6 | 18 | the same |
| 10 | yes | accuracy | 1e-12 | 523 | 599 | AM(2) 5, AM(3) 31, AM(4) 461, DIRK(2) 3, DIRK(3) 7, DIRK(4) 15 | 3.56e-5 | 3.51e-5 | 3 | AM(3) 1, AM(4) 2 |
| 10 | yes | lagrangian | 1e-12 | 529 | 622 | AM(2) 4, AM(3) 38, AM(4) 458, DIRK(2) 2, DIRK(3) 6, DIRK(4) 20 | -3.88e-5 | -3.92e-5 | 7 | AM(3) 6, AM(4) 1 |
| 10 | yes | accuracy | 1e-14 | 527 | 603 | AM(2) 4, AM(3) 29, AM(4) 470, DIRK(2) 3, DIRK(3) 3, DIRK(4) 17 | -2.98e-5 | -3.06e-5 | 1 | AM(4) 1 |
| 10 | yes | lagrangian | 1e-14 | 528 | 620 | AM(2) 4, AM(3) 36, AM(4) 458, DIRK(2) 3, DIRK(3) 7, DIRK(4) 19 | -8.96e-5 | -9.00e-5 | 7 | AM(3) 5, AM(4) 2 |
| 1 | no | accuracy | 1e-13 | 50 | 57 | AM(3) 1, AM(4) 46, DIRK(4) 2 | -1.31e-6 | -1.35e-6 | 0 | |
| 1 | no | lagrangian | 1e-13 | 50 | 57 | the same | -1.31e-6 | -1.35e-6 | 0 | |
| 1 | no | either | 1e-14 | 50 | 57 | the same | -1.31e-6 | -1.35e-6 | 0 | |

Paper (Table 7, Fig. 12): without the stability term 521, 582, 4.45e-5, 28 beyond. With it 523, 599, 3.56e-5, 3
beyond. At z = 1, 50 instants, 57 solutions, error 1.31e-6, estimate 1.35e-6. The paper prints the error's magnitude.

1. **The old ranking reproduces the paper.** At the paper's Newton tolerances the accuracy ranking gives Table 7 and the
   57-solution design to every printed digit, the 28 and the 3 steps beyond included.
2. **The rankings coincide wherever the stability bound is off.** Without the stability term, and at z = 1, the two
   rankings give the same design to the bit, at both tolerances, as l_f = (1 + 1/p_f) w_f n where n = n_acc.
3. **With the stability term the Lagrangian ranking is worse on this case.** It takes 622 against 599 solutions at
   1e-12 and 620 against 603 at 1e-14, with 7 steps beyond their interval against 3 and 1, and errors of 3.9e-5 against
   3.6e-5 and 9.0e-5 against 3.0e-5. The counts show the mechanism. The old measure charged a family whose n the bound
   raised by (1 + 1/p) w n, more than its Lagrangian. Without that overcharge AM(3), whose interval is twice that of
   AM(4), wins more of the stiff steps (31 to 38 and 29 to 36), and its steps beyond rise from 1 to 6 and from 0 to 5.
   The steps beyond are marginal (the largest h omega is 6.5 against zeta = 6 for AM(3) and 3.45 against 3 for AM(4)),
   since the bound reads the decay rate of the round before on that round's instants.
4. **The tolerance is missed once.** At 1e-14 with the Lagrangian ranking, round 4 met the tolerance by its sum over
   the steps of |e_k|, 4.68e-5 against 5.21e-5, and was returned. The march of that design estimates its error as
   -9.00e-5, and the reference gives -8.96e-5. The sum of |e_k| of the round, formed on the round's base solution,
   understated the error of the design it chose by half. In every other run the returned design meets the tolerance.
5. **The stiff design depends on the Newton tolerance.** From 1e-12 to 1e-14 the design without the stability term
   moves from 521 to 531 instants and its error from 4.5e-5 to 9.2e-6, and the steps beyond fall from 28 to 18. The
   rounds' choices are discrete, so that a change of the estimates by the Newton residual flips choices near a tie.
   The estimate tracks the error within 5 % in every run, so that each design is estimated correctly. What changes is
   the design.

By the rule that measurement picks the default, these runs favour `accuracy` as the default of the ranking, with
`lagrangian` kept as the option. The committed default (8d1b9f4) is `lagrangian` and is left for your decision.

## R5 Fig. 11 against Table 4

Runs (`van_der_pol_schemes`):

| Run | Form | Instants of the adaptive scheme |
|---|---|---|
| `r5/` (`rates`) | v and a stated as unknowns, the form of Table 4 and Fig. 10 | placed again at each perturbed design |
| `r5/frozen/` (`rates frozen`) | the same | those placed at z = 1, held fixed (`r5/frozen.txt`) |
| `r5/eliminated/` | v and a eliminated | placed again |
| `r5/eliminated/frozen/` | v and a eliminated | held fixed |

The program's sixth scheme, frozen, reads `frozen.txt`. The first run had none and stopped there with exit 2
(`r5/run.log`, line 610) after it had written the five other schemes. `frozen.txt` was then written from the instants of
`r5/rates_adaptive.csv` and the families of that run's pool line, and the frozen scheme was run alone.

`r5_relative_differences.csv` recomputes |A - T|/|T| and |A - C|/|C| for every form, scheme and degree from the A, T
and C columns, and asserts that they equal the program's own two columns. `r5_maxima.csv` gives the maxima.

| max over r = 1..4 of \|A - T\|/\|T\| | Chained | Blended | Chained, variable step | Adaptive |
|---|---|---|---|---|
| Table 4 | 6.3e-15 | 1.3e-13 | 1.1e-13 | 3.5e-16 |
| rates (the bars of Fig. 11) | 4.8e-15 | 8.3e-15 | 1.8e-14 | 1.7e-15 (frozen 4.2e-15) |
| eliminated | 6.3e-15 | 1.3e-13 | 1.1e-13 | 2.1e-15 (frozen 8.5e-16) |

1. **The two come from different forms.** The derivatives of Table 4 are those of the rates form to every printed
   digit (both forms agree to them). The solid bars of Fig. 11 are the rates form's |A - T|/|T|, value for value. The
   maxima row of Table 4 is the eliminated form's for three schemes (6.30e-15, 1.35e-13, 1.12e-13). Its adaptive
   3.5e-16 is reproduced by neither form on this build: the per-degree values are 1.7e-15, 9.9e-16, 7.1e-16 and
   2.2e-16 (rates), 4.2e-15 at most on the frozen instants, 2.1e-15 and 8.5e-16 eliminated. Differences at round-off
   move with any change of the build, and the row was made on an earlier one.
2. **The adaptive column of Fig. 11 mixes two runs.** Its solid bars are those of the adaptive run, whose instants are
   placed again at each perturbed design. Its hatched bars, 6.0e-11, 1.2e-10, 1.2e-6 and 8.8e-5, are those of the
   frozen run, as the text of Table 4 states. The adaptive run's own central differences differ by 1.5e-5, 5.6e-5,
   3.4e-4 and 9.0e-5, since they also differentiate the change of the placement.
3. **r = 0 does not enter a maximum.** At r = 0 the program prints G as both A and T and no difference, since there is
   no adjoint route of degree 0. Were r = 0 entered as the zero A - T it would change no maximum.
4. **Zeros.** The caption draws a zero difference at the floor of the axis. No difference drawn in Fig. 11 is zero.
   One zero occurs in these runs, |A - T| = 0 exactly at r = 1 on the frozen instants (rates form).
5. **The hatched bars at r = 3 and 4 are nearly equal across the schemes, and this is correct.** The relative
   differences are 1.20e-6, 1.20e-6, 1.23e-6 and 1.23e-6 at r = 3, and 8.79e-5, 8.79e-5, 8.76e-5 and 8.76e-5 at r = 4.
   They are the truncation errors of the central differences, eps^2 d^(r+2)G/dz^(r+2) / 6 relative to d^rG/dz^r, a
   property of G and the perturbation and not of the scheme.

**Proposal.** Draw both and tabulate both from one CSV, the rates form with the adaptive column from its frozen run,
whose A, T and C are all derivatives of one discrete problem. `r5_fig11.png` and `r5_fig11.svg` are that figure,
with a zero drawn as an open marker at the floor. The maxima row of Table 4 becomes 4.8e-15, 8.3e-15, 1.8e-14 and
4.2e-15.

## R2 dW_nc/dt_s on burn-aligned DIRK(4) by central differences

Runs: `r2/cd_start_<h>_plus` and `_minus`, the baseline on D with t_s moved by +h and -h, h = 1e-6 to 1e1 s, and the
adjoint at `r0/base_D`. `r2_timing_derivative.csv` holds the table and the decomposition. The adjoint gives
dW_nc/dt_s = 0.0773977395961 J/s, and the expansion (tangent) 0.0773977395816 J/s.

| h (s) | Central difference (J/s) | Relative difference from the adjoint |
|---|---|---|
| 1e-6 | 0.0768697 | 6.8e-3 |
| 1e-5 | 0.0772175 | 2.3e-3 |
| 1e-4 | 0.0773828 | 1.9e-4 |
| 1e-3 | 0.07739716 | 7.5e-6 |
| 1e-2 | 0.077397696 | 5.6e-7 |
| 1e-1 | 0.0773893 | 1.1e-4 |
| 1e0 | 0.0765604 | 1.1e-2 |
| 1e1 | 0.0747454 | 3.4e-2 |

From h = 1e-1 to 1e0 the difference grows by 99, the h^2 of a central difference on a smooth W_nc(t_s). Below 1e-3
the difference times 2h |dW/dt_s| is a noise of 1e-9 to 4e-9 J in W_nc, 4e-13 of |W_T| = 7778 J, which the Newton
residual at 1e-14 leaves over the march. At h = 1e-2 the two meet: the truncation expected from 1e-1 is 1.1e-6, and the
difference is 5.6e-7. The adjoint is therefore verified to 5.6e-7 on the burn-aligned march, where no instant moves
across an end of the burn.

**Decomposition.** Moving the pulse on a fixed trajectory changes the thrust's work W_F = int f(t - t_s) e.v dt by
-int f' e.v dt = int f (e.v)' dt, by parts with f zero at both ends. Hence

| Part | J/s |
|---|---|
| int f e.a dt, the pulse moved along the fixed trajectory (the acceleration term) | -0.62100609 |
| int f (de/dt).v dt, the pulse moved along the fixed trajectory (the turning of the axis) | +0.69600987 |
| the response, the change of the trajectory and the attitude: the adjoint less the two | +0.00239396 |
| dW_nc/dt_s by the adjoint | +0.07739774 |

The two direct terms nearly cancel. The first is the rate of change of the velocity along the axis, the second the
rate at which the axis turns relative to the velocity, each weighted by the pulse. The response is 3 % of the total.

**Branchwise differentiation at stage crossings.** Yes, on the fixed-instant marches the pulse is differentiated
branchwise. `designed_burn` writes the phase as (max(0, t - t_s) - max(0, t - t_s - dt))/dt, and the expression
library differentiates max(0, a) as H(a) with H(0) = 1, the derivative from the right (`operation_expression`, line
187). At a stage time inside the burn df/dt_s = -(pi F/dt) sin(2 pi phase), and outside it is zero. The sin^2 pulse has
a double zero at both ends, so that df/dt_s is continuous as a stage time crosses an end: the jump of d(phase)/dt_s is
multiplied by sin(2 pi phase) = 0. The branch therefore does not change dW_nc/dt_s. It enters only the second
derivative, which jumps by 2 pi^2 F/dt^2 times the stage's weight at each crossing (the omitted measure term is
multiplied by the same zero). On fixed instants W_nc(t_s) is thus once but not twice continuously differentiable, and a
central difference whose stencil straddles a crossing loses its h^2 behaviour. On burn-aligned instants no stage crosses
an end, which the h^2 above shows.

## R3 The baseline made feasible by its thrust

Runs: `r3/base_U9600`, the baseline (t_s = 2797.3181377 s, dt = 396.4744291 s) on uniform DIRK(4) at 9600 steps, and
`r3/F1_U9600`, the same timing at the thrust of one Newton step from it, F_1 = F_b - W_nc / (dW_nc/dF_b), with the
adjoint's dW_nc/dF_b. `r3_feasible_baseline.csv` holds the table.

| Quantity | Value |
|---|---|
| W_nc at the baseline, F_b = 5 mN (J) | -21.822417 |
| dW_nc/dF_b by the adjoint (J/N) | 1.5555840e6 |
| F_b at W_nc = E_gain = 0 (mN) | 5.0140284 |
| W_nc there (J) | 4.4e-9 |
| F_b / F_max | 1.0028057 |
| Its impulse (N s) | 0.99396703 |
| The impulse of the optimum of R6 (N s) | 0.99332829 |
| Saving of the optimum against this baseline (N s) | 6.387e-4 (0.064 %) |

One Newton step suffices: W_nc at F_1 is 4.4e-9 J, below the discretization error of U9600 (about 4e-5 J, Table 12),
since W_nc is nearly linear in F_b at fixed timing. The baseline that meets the energy constraint at its timing needs
5.014 mN, 0.28 % above the peak-thrust bound F_max = 5 mN, so that it is feasible in the energy and infeasible in the
thrust. The optimum meets both and saves 6.4e-4 N s, 0.064 % of the impulse. The optimum's W_nc of +8.3e-3 J on U9600
is worth about 1e-6 N s at dI/dW_nc = 1/v_p, which does not change the saving at its printed digits.

## R4 The torquers' work in W_nc and the closure of the energy

**Eq. (40)'s W_nc includes M_C . omega.** The torquers' controls are added to the bodies' moment in the load of the
spacecraft (`orbiting_spacecraft`, `load`), the virtual work adds moment . omega to the power, and the supply power that
W_nc integrates is that power with the wheels' terms. The new prints of 9cabe99 give int M_C . omega dt and the
bodies' energy at the first and the last instant. `r4_energy_closure.csv` holds the table.

| Design, on U9600 | W_nc (J) | int M_C . omega dt (J) | E(T) - E(0) (J) | E(T) - E(0) - W_nc (J) | E(T) - E(0) - (W_nc less M_C . omega) (J) |
|---|---|---|---|---|---|
| Baseline (`r3/base_U9600`) | -21.822417 | -1.4498e-6 | -21.821674 | 7.424e-4 | 7.409e-4 |
| Optimum of R6 (`r6/opt_U9600`) | +8.336e-3 | -1.4498e-6 | +8.835e-3 | 4.989e-4 | 4.975e-4 |

The torquers' work is -1.45e-6 J at both designs, so that it changes W_nc and the closure by that amount only. On
U9600 the energy closes to 7.4e-4 J and 5.0e-4 J. That is 4e-14 of |E| = 1.69e10 J, and E(T) - E(0) is resolved to
about 4e-6 J by the double precision of E. The same closure on burn-aligned DIRK(4), whose coasts take 40 s steps, is
117.9 J (`r0/base_D`), so that the closure measures the march's error in the orbital energy and not a missing term.
Its convergence over the uniform marches is in the Table 12 section below.

## R6 The optimization of variable-step DIRK(4) on fixed instants at 1e-14

Run: `r6/opt`, the setup of `../sat_operational/10_opt_windows_dirk40_dirk5` with `newton_tolerance = 1e-14` added (the
only difference, by `diff` of the two setups). The optimum is marched again on U9600 in `r6/opt_U9600`.
`r6_optimum.csv` holds the column.

| Quantity | 1e-14 (`r6/opt`) | Table 14 run (default 1e-12) |
|---|---|---|
| F_b (mN) | 5.000 | 5.000 |
| t_s (s) | 2927.5780157 | 2927.5780652 |
| dt (s) | 397.3313995 | 397.3314112 |
| Centre t_s + dt/2 (s) | 3126.2437155 | 3126.2437708 |
| Centre - t_p, t_p = 2995.56 s the perigee without a burn (s) | 130.684 | 130.684 |
| Centre less the perigee on the march of the optimum, 2995.5559 s (s) | 130.688 | 130.688 |
| I (N s) | 0.99332829 | 0.99332832 |
| mu_E | 0.95228115 | 0.95228115 |
| mu of F_b <= F_max | 4.0882e-4 | 4.0882e-4 |
| W_nc on its own march (J) | -1.1e-9 | 2.4e-10 |
| W_nc on U9600 (J) | +8.34e-3 | +8.6e-3 |
| Iterations | 38 | 38 |
| Stationarity residual | 2.33e-9 | 3.00e-10 |

The optimal start is 2927.5780157 s, 1.6e-5 s after the 2927.578 s of Table 14 and 4.9e-5 s before the unrounded start
of its run. Every entry of Table 14 stands at its printed digits, except W_nc on U9600, which is +8.3e-3 J. The
multiplier of the peak-thrust bound is in the scaled design: the impulse I/I_0 falls by 4.09e-4 per unit increase of
F_max/F_max, so that 1 % more peak thrust saves 4.05e-6 N s.

**Fig. 24.** `fig24_baseline_instants.csv` (the baseline on the same fixed instants, `r6/base_windows`) and
`fig24_optimum_instants.csv` (`r6/opt`) give at each of the 361 instants t, the place (x, y, z, r), the thrust and the
energy less its initial value. The collector asserts that each thrust column is the sin^2 pulse of the design of its
run to 1e-12 of F_b.

## Tableaux of the pool and Table 6

The tableaux are in `src/operation_family.f90`:

| Family | Function | Tableau | Source |
|---|---|---|---|
| DIRK(2) | `alexander_two_stage` | g = 1 - 1/sqrt(2). c = (g, 1), A = [[g, 0], [1 - g, g]], b = (1 - g, g). L-stable, stiffly accurate | R. Alexander, SIAM J. Numer. Anal. 14 (1977) 1006 |
| DIRK(3) | `alexander_three_stage` | g = 0.4358665215084590, the root of g^3 - 3g^2 + 3g/2 - 1/6 in (1/6, 1/2). c = (g, (1+g)/2, 1), A = [[g], [(1-g)/2, g], [b1, b2, g]], b1 = -(6g^2 - 16g + 1)/4, b2 = (6g^2 - 20g + 5)/4. L-stable, stiffly accurate | the same |
| DIRK(4) | `hairer_wanner_five_stage` | five stages, every diagonal entry 1/4. Rows 1/4. 1/2, 1/4. 17/50, -1/25, 1/4. 371/1360, -137/2720, 15/544, 1/4. 25/24, -49/48, 125/16, -85/12, 1/4. b the last row. L-stable, stiffly accurate | Hairer and Wanner, Solving ODEs II, Section IV.6, the L-stable method of order 4 with five stages and diagonal 1/4 |

The paper cites only [2] (Hairer and Wanner) for the pool. Alexander's paper is the source of DIRK(2) and DIRK(3).

**Table 6's error constants** are the normalized error constants C_(p+1)/sigma(1) of the implicit Adams-Moulton and
the BDF families (Hairer, Norsett and Wanner, Solving ODEs I, Section III.2): |C| = 1/12, 1/24 and 19/720 for AM(2),
AM(3) and AM(4), and 2/9 and 3/22 for BDF(2) and BDF(3). The pool does not read them. Its ranking uses the error
density a_f of each family at each step, e_f / h^(p_f + 1) with e_f the adjoint-weighted error of the step estimated
by the enrichment of the family (`operation_lagrangian`, `psi` and `density_mean`), which contains the family's
constant. Table 6 therefore explains the choices and does not enter them. The paper's ABM(p) is the implicit
Adams-Moulton family, solved by Newton's method at each step.

## The stationarity residual of Table 14 and Fig. 25

It is the Euclidean norm, in the scaled design s = (F_b/F_max, t_s/T, dt/T), of the gradient of the Lagrangian of
the design problem at the design and the multipliers returned,

    |grad_s J + A^T mu|_2,     J = I / I_0,     A the Jacobian of the inequalities c(s) <= 0,

with c the energy constraint (E_gain - W_nc)/E_scale and the bounds of Eq. (44), and mu by least squares on the
inequalities active in the step (`operation_lagrangian`, `design_iteration`, line 5107: `stationarity =
norm2(gradient + matmul(transpose(a), mu))`). The iteration stops where it falls below the design tolerance times the larger of one and |grad_s J| at the
first iterate (line 5009), here 1e-8 times 15.15, 1.515e-7 (`r6/opt/run.log`), with the feasibility, sign and
complementarity conditions also met.

## Table 12: work, wall and processor times, and the energy's closure

Runs: `t12/<march>`, each march of Table 12 at the baseline, one after another (`sat_runs.sh table12`, through
`../sat_operational/run_timed.sh`, which records the processor time in `cpu.log`). Other sessions loaded the machine to
a load average of 12 to 16 on its 4 cores throughout, so that the wall times are inflated and the processor time is
the measure to quote. Both are of the whole run: reading the setup, the trim, the march, its expansions and the
adjoint. `table12_times.csv` holds the table.

| March | Instants | W_nc (J) | Error against U9600 (J) | Processor time (s) | Wall time, loaded (s) | E(T) - E(0) - W_nc (J) |
|---|---|---|---|---|---|---|
| Uniform DIRK(4), 600 steps | 601 | -21.756049 | 6.64e-2 | 31.7 | 54.8 | 1.66e-1 |
| Uniform DIRK(4), 1200 steps | 1201 | -21.816578 | 5.84e-3 | 62.6 | 108.0 | 5.12e-3 |
| Uniform DIRK(4), 2400 steps | 2401 | -21.822172 | 2.44e-4 | 124.9 | 228.8 | 2.84e-4 |
| Uniform DIRK(4), 4800 steps | 4801 | -21.822379 | 3.73e-5 | 253.6 | 425.2 | 2.02e-4 |
| Uniform DIRK(4), 9600 steps | 9601 | -21.822417 | reference | 518.3 | 605.7 | 7.42e-4 |
| Variable-step DIRK(4), fixed instants | 361 | -21.829964 | -7.55e-3 | 19.3 | 20.0 | 117.9 |
| DIRK(4), blended BDF(4) and BDF(5), fixed instants | 1201 | -21.829961 | -7.54e-3 | 19.1 | 20.1 | -7.96e-3 |
| Burn-aligned DIRK(4) | 360 | -21.833526 | -1.11e-2 | 22.5 | 23.7 | 117.9 |
| Burn-aligned blend | 1199 | -21.825007 | -2.59e-3 | 24.7 | 25.3 | -2.62e-2 |

The processor time of the uniform marches is linear in the steps, 0.053 to 0.054 s a step. Every W_nc equals Table 12 at its
printed digits, except that of the fixed-instant blend.

**The fixed-instant blend does not reproduce.** Table 12 gives -21.625319 J, an error of 0.197 J, from
`../sat_operational/followup2/runs/table12_B` on binary 7a1f7db4 (commit f460027). This build gives -21.829961 J, an
error of -7.54e-3 J. The setups differ only by `sensitivity_of = work`. Each binary gives its own value on either setup,
so that the binary decides (`r12_blend_binaries/new_on_theirs`, `old_on_mine`). Every pinned binary from 10:43 on gives
-21.829961 J, and 7a1f7db4 of 07:16 gives -21.625319 J (`r12_blend_binaries/binaries.txt`). The one commit between
them is 24ec0d9, "Instants that move or are pinned under laws and functionals that read the time", which changes how a
law that reads the time is evaluated at the nodes of a step (`node_time_instant`, the time jet of `at_instant`). The
mechanism within 24ec0d9 is not isolated here. Two consequences follow for the paper. The blend's row of Table 12 and
the shift test's 0.197 J on fixed instants are of the build before 24ec0d9. On this build the fixed-instant blend's
error, -7.54e-3 J, equals that of variable-step DIRK(4) on fixed instants within 3.4e-6 J, while the energy's closures
of the two marches differ (-8.0e-3 J and 117.9 J), so that the sentence "the effect is largest on the multistep blend"
does not hold on this build. The near equality of the two errors is itself unexplained and is worth a check.

**The energy's closure converges to a floor.** On the uniform marches E(T) - E(0) - W_nc falls from 1.66e-1 J to
5.1e-3 J and 2.8e-4 J as the steps double (ratios 32 and 18), and then stays between 2e-4 and 7e-4 J, 1e-14 to 4e-14
of |E|, the floor that the Newton tolerance 1e-14 and the rounding of E (about 4e-6 J) leave over the march. A term
missing from W_nc would hold the closure at its size as the steps shrink. Any such term is therefore below 2e-4 J. The
torquers' work (-1.45e-6 J) is included and lies below that floor.

## Hardware of Table 12

Intel Core i5-7500 at 3.4 GHz (3.8 GHz turbo), 4 cores, 1 thread each, 6 MiB L3, 31 GiB of memory, Linux 5.15,
gfortran 15.2.0 at -O3, one process for each run (`-fcoarray=single`).
