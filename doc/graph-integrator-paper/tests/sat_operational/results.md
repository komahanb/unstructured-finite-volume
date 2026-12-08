# Orbit-maintenance burn: results for Section V.B

Runs of 7 and 8 December 2026 on `vaigai` (Linux 5.15.0-204-generic, 4 cores), program
`physics/satellite-dynamics/satellite_dynamics` built from the working tree on top of commit 725edd1,
the program's changes committed with these files. Each run directory holds `setup.txt` (the setup
read), `provenance.txt` (command line, overrides, commit, machine, date), `run.log`, `time.log` and,
where the program writes one, `satellite_dynamics.jsonl`. Every run is `satellite_dynamics setup.txt`,
`setup.txt` written by `run.sh NAME name=value ...` from `base.json` (the reference setup
`burn_timing_orbit_keeping.json` with `rates = 0 0 0`). Several runs shared the 4 cores, so the run
times compare only roughly. Runs `01` to `05` and `09` ran on earlier builds of the same working tree,
before the windows were added (the adaptive placement under trial, then withdrawn). Their uniform march
is unchanged: `08_check_one_window_600` on the final build reproduces `05_uniform_dirk4_600` bit for bit.

Run 1, the smoke test (`01_smoke_sensitivity`, the reference setup unchanged, `study = sensitivity`):
W_nc = 3812.70 J, and the expansion and the reverse sweep agree to 2.1e-11, 1.1e-9 and 2.4e-11 relative
along F_b, t_s and Δt, as the program's header states (3e-11).

## 0. The scheme, and what changed from the brief

The brief's chained DIRK(4) → AM(4) cannot march this model. Adams–Moulton of order 3 and 4 is unstable
on the algebraic laws of the spacecraft (the Euler-parameter norm, the wheels' joints, the load laws),
and `rigid_vehicle` refuses Adams above order 2 for this reason.

The library's adaptive placement (`equidistribution`, the march of Section IV.C) was tried next, at the
user's request, and refused twice:

1. `operation_lagrangian: an expansion moves the instants of laws that read no coordinate`. The
   estimate of the error of the objective reads the multipliers of the pins of the instants, which
   requires the laws differentiated as the instants move. The thrust pulse, the torquers' pulses and the
   designed burn read the time t itself, and the library does not form that term.
2. With t replaced by a clock state (τ' = 1), `operation_expression: a step is a function of the
   coordinates and the design alone`. The clamp of the burn phase ψ and the pulses are steps, and a step
   of a state is refused.

The clock was withdrawn and nothing of it remains in the program. Both refusals are library limits. The
fix belongs in the library (the time partial of the laws as the instants move, and steps of a state),
not in the physics.

The march used is the brief's own design without AM(4): a table of windows of fixed instants, each with
its family and step, DIRK(4) in each window, history carried across the window ends (setup
`march_placement = windows`, `windows = scheme order step end, ...`, modeled on `van_der_pol_studies`).
The chosen march is DIRK(4) at a coast step h_c = 40 s on [0, 2395.6] s and [3595.6, T] s and a window
step h_w = 5 s on the window [t_p − 600, t_p + 600] s = [2395.6, 3595.6] s: 361 instants and 1800 stage
solves. The instants do not move with the design. Check `08_check_one_window_600`: one window at the
uniform step reproduces uniform DIRK(4) at 600 steps bit for bit (W_nc, T and A).

The chosen march is one family, DIRK(4), at variable step. A composite of different families on one graph
was run as well: DIRK(4) start, BDF(4) at 5 s on the coast, DIRK(4) at 5 s in the window, BDF(4) again
after it (`07_windows_bdf5_dirk5`, 1200 instants, 2171 stage solves, W_nc = −21.81982 J, 6.8e-3 J from
the reference, A and T agreeing to 4.0e-14, 2.4e-8 and 1.1e-11 relative). Its optimum is in Table 4. With
BDF(4) at 20 s on the coast (`07_windows_bdf20_dirk5`) W_nc is 0.27 J from the reference.

## 1. Baseline (runs `02_flight_no_burn`, `04_flight_baseline`, script `size_baseline.py`, `shortfall.py`)

Uniform DIRK(4), 600 steps, `study = flight`.

| Quantity | Value | Source |
|---|---|---|
| W_D, drag work over one orbit without a burn | −7799.7406 J | `02_flight_no_burn`, balance record `work` (the march's own supply, `supplied`, is −7799.7443 J) |
| t_p, perigee time (least altitude, parabola through the records) | 2995.555 s | `02_flight_no_burn/baseline.json` |
| perigee altitude | 390.749 km | same |
| v_p, perigee speed (greatest speed, parabola) | 7869.098 m/s, at 2995.492 s | same |
| pitch of the body x axis from the local horizontal at perigee | 4.137° | same |
| cos∠(e_x, v) at perigee | 0.99741 | same |
| I_b = \|W_D\|/v_p | 0.9911861 N s | same |
| Δt_b = 2 I_b / F_max | 396.4744 s | same |
| t_s = t_p − Δt_b/2 | 2797.3181 s | same, `baseline_burn.txt` |
| W_nc(T) of the baseline flight | −21.756 J | `04_flight_baseline`, `supplied` |
| W_nc(T) on the chosen march | −21.830 J | `07_windows_dirk40_dirk5` |
| W_nc(T) on uniform DIRK(4), 4800 steps | −21.827 J | `05_uniform_dirk4_4800` |

The baseline falls 21.76 J short (`04_flight_baseline/shortfall.txt`, a trapezoid on the 10 s records):

| Item | J |
|---|---|
| impulsive estimate I_b v_p | 7799.74 |
| ∫ f \|v\| dt, the thrust along the velocity at each instant | 7798.47 |
| loss of the finite duration (the speed over the arc below v_p) | 1.28 |
| ∫ f e_x·v dt, the thrust's work | 7777.90 |
| loss of the misalignment of e_x with v | 20.57 |
| change of the drag work caused by the burn | +0.02 |

At the local-vertical rate alone, the thrust axis is pitched about 4° from the velocity at perigee
(Fig. `sat_baseline_physics.svg` (c)), and 1 − cos 4.1° ≈ 2.6e-3 of 7800 J is the 20 J lost.

## 2. Scheme (script `plot_scheme.py`, `scheme_table.csv`, Fig. `sat_scheme.svg`)

`study = sensitivity` at the baseline burn. The error is against uniform DIRK(4) at 4800 steps
(W_nc = −21.82657 J). A run at 9600 steps was stopped for time and is not reported.

| March | h_c (s) | h_w (s) | instants | stage solves | W_nc (J) | \|W_nc − W_ref\| (J) |
|---|---|---|---|---|---|---|
| uniform DIRK(4) | 10.0 | 10.0 | 601 | 3000 | −21.755985 | 7.1e-2 |
| uniform DIRK(4) | 5.0 | 5.0 | 1201 | 6000 | −21.817113 | 9.5e-3 |
| uniform DIRK(4) | 2.5 | 2.5 | 2401 | 12000 | −21.824425 | 2.1e-3 |
| uniform DIRK(4) | 1.25 | 1.25 | 4801 | 24000 | −21.826572 | reference |
| DIRK(4) windows | 40 | 10 | 241 | 1200 | −21.829181 | 2.6e-3 |
| **DIRK(4) windows (chosen)** | **40** | **5** | **361** | **1800** | **−21.830195** | **3.6e-3** |
| DIRK(4) windows | 20 | 10 | 361 | 1800 | −21.848249 | 2.2e-2 |
| DIRK(4) windows | 20 | 5 | 481 | 2400 | −21.848897 | 2.2e-2 |
| DIRK(4) windows | 10 | 10 | 601 | 3000 | −21.827989 | 1.4e-3 |
| DIRK(4) windows | 10 | 2.5 | 961 | 4800 | −21.832121 | 5.5e-3 |
| BDF(4) coast, DIRK(4) window | 5 | 5 | 1200 | 2171 | −21.819817 | 6.8e-3 |
| BDF(4) coast, DIRK(4) window | 20 | 5 | 481 | 1452 | −21.561229 | 2.7e-1 |
| DIRK(4) start, blended BDF(4) | 5 | 5 | 1201 | 1216 | −21.759178 | 6.7e-2 |

W_nc does not converge at fourth order, and the windows' errors scatter instead of falling with the
step. Two sources, both of the model as stated:

1. The burn's ends. f = F_b sin²ψ is once continuously differentiable at the ends of the clamp, and the
   jump of its second derivative falls between instants at a place that depends on the march. Uniform
   600 against the 10 s windows differs by 0.072 J, of the size of v_p times the difference of their
   quadratures of the impulse (1.02e-5 N s × 7870 m/s ≈ 0.080 J).
2. The panels' drag. The free-molecular drag reads |n·v| as √((n·v)² + e²), e small. In nadir pointing
   the panels meet the flow nearly edge-on, and the ±5° pitch carries n·v through zero, where the law
   bends over a speed e. The no-burn flight (`09_noburn_flight_*`) shows the energy theorem's defect
   falling at fourth order (5.32, 0.23, 0.011 J at 300, 600, 1200 steps) while W_nc itself scatters by
   about 5e-3 J at 1200 to 4800 steps. This near-kink is the likely cause of the scatter, not an
   established one. The offset of 0.02 J of the windows with a 20 s coast is unexplained: no run isolated
   it, and in the no-burn sweep the steps of 40, 30 and 25 s are further from the fine steps than 20 s.

The march was therefore chosen by the brief's criterion on the optimum (Table 4), not on W_nc at the
baseline. The windows 40 s / 5 s meet it against both refinements: the optimal t_s moves by 0.0064 s
(h_w → 2.5 s) and 0.019 s (h_c → 10 s), less than 0.1 s, and I by 4.4e-7 and 1.3e-7 relative, less than
1e-6. The windows 40 s / 10 s do not: the design iteration stalls (Table 4).

At equal accuracy in W_nc, within the 3.6e-3 J of the chosen march, uniform DIRK(4) needs between 1200
and 2400 steps (6000 to 12000 stage solves), 3.3 to 6.7 times the 1800 of the chosen march. That
statement is limited by the 5e-3 J scatter above.

## 3. Derivatives at the baseline (runs `07_windows_dirk40_dirk5`, `12_cd_*`, script `plot_derivatives.py`, `derivatives_table.csv`, Fig. `sat_derivatives.png`)

The chosen march, `study = sensitivity`, z pinned. T is the expansion (the forward traversal), A the
reverse sweep, C the central difference of W_nc from `study = sensitivity` runs on the same march
(`central_differences.sh`), at the step h of the least |C(h) − C(10h)| of the sweep, chosen without A. Relative steps of
1e-5 to 1e-1, of F_b for the peak thrust and of 100 s for t_s and Δt.

| Variable | T | A | C | step of C | \|A−T\|/\|T\| | \|A−C\|/\|C\| |
|---|---|---|---|---|---|---|
| F_b (J/N) | 1555582.505286 | 1555582.505281 | 1555582.505269 | 5e-6 N | 3.5e-12 | 7.3e-12 |
| t_s (J/s) | 0.0592577718 | 0.0592577731 | 0.0592577996 | 0.01 s | 2.3e-8 | 4.5e-7 |
| Δt (J/s) | 19.63733796 | 19.63733796 | 19.63733741 | 0.001 s | 3.2e-11 | 2.8e-8 |

∂W_nc/∂t_s is a near-cancellation: the difference of the thrust's power at the burn's two ends, each
about 40 W. Its \|A−T\| is 1.3e-9 J/s, about 3e-11 of those terms. A lies midway between C at
0.01 s (0.0592577996) and C at 0.1 s (0.0592577456), each 2.7e-8 J/s from A, and C at 0.001 s departs
by 1.4e-5 relative as round-off grows. At steps of 1 s and 10 s, C along t_s and Δt errs by up to 17%: there the ends of the burn
cross the stage abscissae of the steps, where W_nc is only once differentiable.

## 4. Optimum (runs `10_opt_*`, `11_opt_*`, script `plot_optimization.py`, `design_history_*.csv`, Figs. `sat_optimization.svg`, `sat_baseline_vs_optimum.svg`, `sat_orbit.png`)

`study = burn`, BFGS, design tolerance 1e-8, at most 100 iterates. I_0 = I_b = 0.9911861 N s.

| | chosen march, from the baseline | chosen march, from 4 mN | h_w = 2.5 s | h_c = 10 s | h_w = 10 s | composite BDF(4) 5 s / DIRK(4) 5 s |
|---|---|---|---|---|---|---|
| run | `10_opt_windows_dirk40_dirk5` | `11_opt_windows_dirk40_dirk5_from_4mN` | `10_opt_windows_dirk40_dirk2.5` | `10_opt_windows_dirk10_dirk5` | `10_opt_windows_dirk40_dirk10` | `10_opt_windows_bdf5_dirk5` |
| F_b (mN) | 5.000 (bound) | 4.101 | 5.000 | 5.000 | 4.9997 | 5.000 (bound) |
| t_s (s) | 2927.578 | 2884.620 | 2927.572 | 2927.559 | 2921.025 | 2927.558 |
| Δt (s) | 397.331 | 484.449 | 397.332 | 397.331 | 397.358 | 397.331 |
| burn midpoint − t_p (s) | 130.69 | 131.29 | 130.68 | 130.67 | 124.15 | 130.67 |
| I (N s) | 0.99332832 | 0.99342035 | 0.99332876 | 0.99332819 | 0.99332877 | 0.99332711 |
| I against the baseline | +0.2161% | +0.2254% | +0.2162% | +0.2161% | +0.2162% | +0.2160% |
| W_nc(T) on the march (J) | 2.4e-10 | −5.1e-2 | 2.6e-7 | 2.0e-10 | 2.5e-3 | 7.5e-12 |
| μ_E | 0.952281 | 0.952596 | 0.952281 | 0.952280 | 0.952182 | 0.952280 |
| multiplier of F_b ≤ F_max | 4.09e-4 | 9.77e-4 | 4.09e-4 | 4.09e-4 | 3.03e-4 | 4.09e-4 |
| other bound multipliers | 0 | 0 | 0 | 0 | 0 | 0 |
| design iterates | 38 | 100 (cap) | 13 | 54 | 100 (cap) | 55 |
| termination | KKT, residual 3.0e-10 | cap, residual 6.4e-3 | KKT, 3.2e-9 | KKT, 5.0e-9 | cap, residual 3.2e-3 | KKT, 3.2e-10 |
| run time (s, cores shared) | 290 | 455 | 126 | 490 | 401 | 599 |

The start from 4 mN ends at the cap 9.2e-5 N s above the optimum and 0.05 J short of feasible. It
crawls along the flat split between the peak thrust and the duration, as the earlier study on the tuned
attitude recorded (4.08 mN, 9.3e-5 N s above, at the cap). It is not converged, and it is reported as
such.

The composite march, a chain of different families on one graph, finds the same optimum as the
uniform DIRK(4) reference: 0.0069 s in t_s and 8.6e-7 in I from run 8 (Section 5).

The flight that follows each study is marched uniformly (600 steps). On it the optimal burn gives
W_nc(T) = +0.017 J, the difference of the two marches.

At the optimum ∂W_nc/∂t_s = −5.9e-3 J/s on the chosen march (`13_windows_40_5_at_optimum`), not zero.
The program minimizes the march's quadrature of I, which depends on t_s through where the ends fall,
and stationarity requires ∂I_h/∂t_s = μ_E (I_s/E_s) ∂W_nc/∂t_s ≈ −7.6e-7 N s/s, a property of the
quadrature.

## 5. Scheme independence (runs `14_opt_uniform4800_from_windows_optimum`, `13_reference_uniform4800_at_optimum`, `13_windows_40_5_at_optimum`)

Run 8: `study = burn` on uniform DIRK(4) at 4800 steps, begun at the optimum of the chosen march
(`optimum_burn.txt`), not at the baseline. A start at the baseline would take about as many iterates as
on the chosen march (38) at 24000 stage solves each, and was not run.

| | chosen march, 40 s / 5 s | uniform DIRK(4), 4800 steps | difference |
|---|---|---|---|
| stage solves per march | 1800 | 24000 | |
| F_b (mN) | 5.000 (bound) | 5.000 (bound) | |
| t_s (s) | 2927.5781 | 2927.5512 | 0.027 s |
| Δt (s) | 397.3314 | 397.3312 | 2.2e-4 s |
| burn midpoint − t_p (s) | 130.69 | 130.66 | |
| I (N s) | 0.99332832 | 0.99332797 | 3.5e-7 relative |
| W_nc(T) on the march (J) | 2.4e-10 | 1.5e-10 | |
| μ_E | 0.952281 | 0.952280 | |
| multiplier of F_b ≤ F_max | 4.09e-4 | 4.08e-4 | |
| design iterates, termination | 38 from the baseline, KKT | 8 from the chosen optimum, KKT (residual 6.0e-8) | |
| run time (s, cores shared) | 290 | 603 | |

The two optima agree within the tolerance of Section 2: 0.027 s in t_s (against 0.1 s) and 3.5e-7 in
I (against 1e-6).

The evaluation before the run, the chosen optimum on the reference march (`study = sensitivity`), had
predicted this:

| | chosen march | uniform DIRK(4), 4800 steps |
|---|---|---|
| W_nc(T) (J) | 2.4e-10 | 4.4e-3 |
| I, the march's quadrature (N s) | 0.993328319 | 0.993328528 |
| ∂W_nc/∂F_b, A (J/N) | 1559948.5448 | 1559950.2328 |
| ∂W_nc/∂t_s, A (J/s) | −5.94e-3 | 5.92e-6 |
| ∂W_nc/∂Δt, A (J/s) | 19.625393 | 19.622476 |
| \|A−T\|/\|T\| along F_b, t_s, Δt | 5.8e-14, 8.8e-8, 1.5e-11 | 1.9e-10, 1.7e-4, 2.3e-11 |

On the reference march the chosen optimum is feasible by 4.4e-3 J, within the scatter of Section 2, and
∂W_nc/∂t_s is 5.9e-6 J/s, zero to the accuracy of the march: the exact impulse does not depend on t_s,
so this is the stationarity of the continuous problem along t_s. On the chosen march ∂W_nc/∂t_s is
−5.9e-3 J/s, the quadrature's part described in Section 4. Along t_s, \|A−T\|/\|T\| on the reference
is 1.7e-4 because the derivative itself is 5.9e-6 J/s, a cancellation of terms of about 40 W, and the
absolute difference is 1.0e-9 J/s.

### Blended BDF(4) reference (runs `07_windows_bdfblend4_5`, `10_opt_windows_bdfblend4_5`)

A DIRK(4) start, then the blend of BDF(4) and BDF(5) that cancels the leading term of their
dissipation, at 5 s over the whole orbit (`windows = bdf_blend 4 5 5997.788`). The program refuses this
blend as the `scheme` of a flight, since it gains energy on an oscillation and is only A(61°)-stable.
The windows table admits it for this comparison.

| | DIRK(4) windows 40 s / 5 s | blended BDF(4), 5 s | uniform DIRK(4), 4800 steps |
|---|---|---|---|
| stage solves per march | 1800 | 1216 | 24000 |
| W_nc at the baseline burn (J) | −21.830195 | −21.759178 | −21.826572 |
| \|A−T\|/\|T\| along F_b, t_s, Δt at the baseline | 3.5e-12, 2.3e-8, 3.2e-11 | 6.4e-13, 4.3e-10, 1.1e-12 | |
| t_s (s) | 2927.5781 | 2927.5558 | 2927.5512 |
| Δt (s) | 397.3314 | 397.3281 | 397.3312 |
| burn midpoint − t_p (s) | 130.69 | 130.66 | 130.66 |
| I (N s) | 0.99332832 | 0.99331892 | 0.99332797 |
| μ_E | 0.952281 | 0.952280 | 0.952280 |
| design iterates, termination | 38, KKT | 32, KKT (residual 1.1e-9) | 8 from the chosen optimum, KKT |
| run time (s, cores shared) | 290 | 233 | 603 |

The blended march places the burn as the others do, within 0.005 s of run 8 in t_s and 3.1e-3 s in Δt.
Its impulse is 9.1e-6 below run 8, outside the tolerance of 1e-6. That is its error in W_nc at the
baseline, 0.067 J, over v_p (8.5e-6 N s): the march leaves W_nc less negative, and the optimum needs
less impulse to close it. Of the 0.067 J, the quadrature of the impulse accounts for 0.004 J.

## 6. Interpretation

**Where the burn goes.** The optimum centres the burn 130.7 s after perigee, not at it
(`sat_baseline_vs_optimum.svg`). The thrust's work is ∫ f e_x·v dt, v the inertial velocity: the
speed times the alignment cos∠(e_x, v). The speed peaks at perigee (panel (a)). Under the
local-vertical attitude the thrust axis e_x is pitched from the flight path through perigee
(cos∠(e_x, v) = 0.9974 there), and the two coincide at 3419 s, where cos∠(e_x, v) = 1 (panel (c),
dashed). Their product e_x·v peaks at 3128.8 s on the baseline flight's records, and the optimum
centres the burn there, at 3126.2 s. The same 131 s offset was recorded for this attitude on the
earlier, uniform march (program header). The velocity relative to the air v_r (dotted) moves the drag,
not the thrust's work.

**Why the peak thrust sits at its bound.** A shorter, stronger pulse keeps the burn where e_x·v is
largest. Every millinewton of thrust saves impulse: the multiplier of F_b ≤ F_max gives
dI/dF_max = −μ I_s/F_max ≈ −0.081 N s per N, so another 1 mN would save about 8e-5 N s.

**The energy multiplier.** g_E is scaled by E_s = I_s √(GM_⊕/a) and I by I_s, so μ_E =
(dI/dE_gain) √(GM_⊕/a), the marginal impulse per joule times the circular speed (7474.4 m/s).
An ideal impulse at perigee along the velocity would give √(GM_⊕/a)/v_p = 0.9498. The optimum's 0.9523
is 0.26% higher, the cost of the remaining misalignment and of the finite duration. Each further joule
of energy gain would cost 1.274e-4 N s.

**The cost of the operational plan.** The impulsive plan falls 21.8 J short of maintaining the orbit,
almost all of it from the misalignment. The optimum restores the energy at 0.216% more impulse, placed
later and longer: Δt grows from 396.5 s to 397.3 s, and the start moves from 2797.3 s to 2927.6 s.

## 7. Files

| File | Content |
|---|---|
| `base.json`, `run.sh` | the operational setup and the driver of every run |
| `size_baseline.py`, `shortfall.py` | Section 1 |
| `parse_run.py` | the lines of a run log the tables read |
| `central_differences.sh` | the central-difference runs `12_cd_*` |
| `plot_physics.py` | `sat_baseline_physics.svg`, `sat_baseline_vs_optimum.svg` |
| `plot_scheme.py` | `sat_scheme.svg`, `scheme_table.csv` |
| `plot_derivatives.py` | `sat_derivatives.png`, `derivatives_table.csv` |
| `plot_optimization.py` | `sat_optimization.svg`, `design_history_*.csv` |
| `plot_orbit.py` | `sat_orbit.png` |
| `optimum_burn.txt`, `baseline_burn.txt` | the burns the later runs read |
| `stopped/` | runs stopped for time or superseded: the 4 mN start and the central differences on the 40 s / 10 s windows, and the optimizations on 10 s / 2.5 s and 20 s / 5 s, each incomplete |

The run logs and records are kept gzipped (`run.log.gz`, `satellite_dynamics.jsonl.gz`), as in
`../sat`. Unzip them (`find . -name '*.gz' -exec gunzip -k {} +`) before running the scripts. In the logs above 1 MB
compressed, the per-step lines of Newton's method were removed (every other line is kept). The full logs
are kept on `vaigai` in `../sat_operational_full_logs/`, untracked. Figure
commands:

```
python3 plot_physics.py sat_baseline_physics.svg 04_flight_baseline
python3 plot_physics.py sat_baseline_vs_optimum.svg 04_flight_baseline 10_opt_windows_dirk40_dirk5
python3 plot_scheme.py sat_scheme.svg 07_windows_dirk40_dirk5 05_uniform_dirk4_4800 05_uniform_dirk4_600 05_uniform_dirk4_1200 05_uniform_dirk4_2400 07_windows_dirk*
python3 plot_derivatives.py sat_derivatives.png 07_windows_dirk40_dirk5 12_cd
python3 plot_optimization.py sat_optimization.svg 0.99118607270225 from_baseline=10_opt_windows_dirk40_dirk5 from_4_mN=11_opt_windows_dirk40_dirk5_from_4mN
python3 plot_orbit.py sat_orbit.png 10_opt_windows_dirk40_dirk5 0.005 2927.578065209462 397.331411154561
```

The optional independent reference (run 9, a SciPy centre-of-mass integration) was not run in this
session.
