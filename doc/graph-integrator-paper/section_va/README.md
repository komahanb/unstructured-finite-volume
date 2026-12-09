Section VI.A, "Flexible Rotor Blades in Swashplate Maneuvers", of the paper "Graph Structured Time Integration and
Sensitivity Analysis for Physics Constrained Design Optimizations" (artifact 5275f122-6ccc-44ba-9e49-cec92b50363e,
https://claude.ai/artifact/BBbGUL4U9T9tG17x9g73uF), with the runs and scripts its numbers and figures come from.

The source is that of the live version 1796762398-1e01 (the paper session's commit "Section VI.A source: sync with
the paper", with its later wording ported from the rendered page), revised by the reruns RR1 to RR4 below. The
revision is not yet on the page.

To merge it into a page built from other sources:

- va_section.src.html: the section, from `<h3>A. Flexible Rotor Blades in Swashplate Maneuvers</h3>` to just before
  `<h3>B. Orbit-Maintenance Burn of a Spacecraft</h3>`, with the mathematics as `$...$` and `$$...$$`.
- va_section.html: the same rendered by scripts/render_math.cjs (KaTeX 0.16, output 'html'):
  `NODE_PATH=<katex>/node_modules node scripts/render_math.cjs va_section.src.html va_section.html`.
- figures/: figR2.svg (Fig. 18, the setup, which does not depend on the design), rotor_fan_designs.png (Fig. 19),
  rotor_fields.png (Fig. 20) and rotor_contours.png (Fig. 21), served at figures/ beside index.html. The section
  reads them with the cache keys ?v=4, ?v=5, ?v=4 and ?v=5.

Outside the section, the page must keep:

1. Table 3, the row of the rotor (table3_rotor_row.html).
2. Ref. [44], Boopathy and Kennedy, AIAA Journal 2019 (ref42.html, numbered [42] when it was written; the section
   cites it as [44]).
3. Ref. [45], new with this revision, appended after [44] (ref45.html): Carpenter, P. J., "Lift and Profile-Drag
   Characteristics of an NACA 0012 Airfoil Section as Derived from Measured Helicopter-Rotor Hovering Performance,"
   NACA TN 4357, September 1958. Its Eq. (1) is c_d,0 = 0.0087 - 0.0216 alpha + 0.400 alpha^2 (alpha in radians),
   "a good approximation of the low Mach number section drag up to angles of attack from 8 to 10 degrees", which it
   calls the conventional drag polar of Bailey, NACA Rep. 716, 1941 (checked on the scanned page,
   https://ntrs.nasa.gov/citations/19930085275). The program's drag_polar default is 0.0081, -0.0216, 0.4: its d_0
   differs from Carpenter's, and the repository does not record where 0.0081 came from. The section says so.
4. Section VI.A holds Eqs. (24) to (31), Figs. 18 to 21 and Tables 10 and 11.
5. Two passages outside the section quote the optimum of version 1e01 and change with RR1:
   - Abstract: "The blades of the rotor are lightened by 60.4% within the bounds on the stress aggregate and on the
     thrust in three maneuvers, with the stress exceeding its allowable value by up to 5.1% at one point of the
     root, and ..." becomes "The blades of the rotor are lightened by 58.1% within the bounds on the stress
     aggregate and on the thrust in three maneuvers, with the stress within its allowable value at every point,
     and ...".
   - VII. Conclusions, Structural sizing: "The optimization converges in fourteen iterations and reduces the mass of
     the blades by 60.4%. The design meets the bound on the stress aggregate, whereas the stress exceeds its
     allowable value by up to 5.1% at one point of the root, since the aggregate lies below the largest failure
     index." becomes "The optimization converges in eighteen iterations and reduces the mass of the blades by 58.1%.
     Since the aggregate lies below the largest failure index, its bound is lowered by a margin of 0.12, so that the
     stress stays within its allowable value at every point, at 0.85 kg more mass than with the bound at one." The
     sentence on the multipliers that follows still holds.

## The reruns RR1 to RR4 (8 December 2026)

All on scripts/rr/binary_provenance.txt: physics/rotorcraft-dynamics/rotorcraft_dynamics of commit 2e642cb against
the library of 159d7b1 (a continued block whose history another family wrote starts from the estimate). Its 36-step
march of the design of the first optimization reproduces that design's functionals in every printed digit
(runs/rr2_current_36 against runs/march_it14).

RR1, a design whose largest failure index is at most one. The aggregate of Eq. (29) is a mean over the span and the
revolution, so it lies below the largest failure index for every rho_KS: a larger rho_KS narrows the gap but cannot
close it. The bound is therefore lowered to KS <= 1 - delta, run as ks_bound = 0.5 sqrt(1 - delta) and ks_weight =
100 (1 - delta), which is exactly KS_100(f) <= 1 - delta (f scales by 1/(1 - delta)); the march at ks_bound = 0.5
gives the longitudinal aggregate 0.880000 and 0.860000, as it must. The multiplier of KS <= 1 - delta is the run's
mu_ks over (1 - delta); the thrust multipliers are the run's.

| delta | iterations | J, kg s | mass, kg | max f longitudinal | max f lateral |
|---|---|---|---|---|---|
| 0 (the first optimization) | 14 (KKT met at 15) | 0.8618 | 14.97 | 1.105 | 1.015 |
| 0.12, adopted | 18 | 0.9109 | 15.82 | 0.982 | 0.942 |
| 0.14 | 17 | 0.9212 | 16.00 | 0.962 | 0.928 |

The starting estimate 0.12 came from the ratio max f / KS of the lateral maneuver at the first optimum (1.13), the
larger of the two; 0.12 met max f <= 1 at once, so the smaller margin is adopted. delta = 0.12: the stationarity
|dJ/ds + A^T mu| from 13.7 to 5.9e-12 at iterate 18, the largest violation 1.1e-14, the mass reduction 58.1% (from
37.75 kg), d = 13.37 12.37 11.37 10.37 10.00 10.00 10.00 10.00 mm, c = 121.0 111.0 101.0 91.0 89.7 81.1 71.1 61.1 mm.
runs/rr1_opt_d12 and runs/rr1_opt_d14 hold the optimizations, runs/rr2_rr1_36 and runs/rr2_d14_36 their designs
marched at ks_bound = 0.5 (Table 11, Figs. 20 and 21), runs/fan_rr1 the fan of the adopted design (Fig. 19).

RR2, the step count. Each design marched in the three maneuvers at 36, 114 and 360 steps, the chain of thirds
unchanged; the observed order p from f(h) = f* + C h^p on the three unequal ratios, and the extrapolated f*
(scripts/rr/order.py; runs/rr2_current_* and runs/rr2_rr1_*).

| Design | Maneuver | Functional | 36 | 114 | 360 | p | f* |
|---|---|---|---|---|---|---|---|
| first optimum | collective | KS | 0.5862 | 0.5832 | 0.5829 | 2.09 | 0.5829 |
| | | max f | 0.6527 | 0.6498 | 0.6495 | 1.82 | 0.6494 |
| | | least thrust, N | 1387.74 | 1387.95 | 1387.96 | 2.12 | 1387.97 |
| | longitudinal | KS | 1.0000 | 1.0060 | 1.0067 | 1.89 | 1.0068 |
| | | max f | 1.1047 | 1.1105 | 1.1110 | 2.00 | 1.1111 |
| | | least thrust, N | 980.88 | 981.39 | 981.44 | 2.07 | 981.44 |
| | lateral | KS | 0.8964 | 0.9069 | 0.9044 | not monotone | |
| | | max f | 1.0146 | 1.0362 | 1.0385 | 1.93 | 1.0388 |
| | | least thrust, N | 617.60 | 617.49 | 617.47 | 1.48 | 617.46 |
| RR1 optimum | collective | KS | 0.5216 | 0.5193 | 0.5191 | 2.10 | 0.5191 |
| | | max f | 0.5879 | 0.5883 | 0.5883 | 2.00 | 0.5883 |
| | | least thrust, N | 1389.44 | 1389.62 | 1389.64 | 2.16 | 1389.64 |
| | longitudinal | KS | 0.8800 | 0.8849 | 0.8854 | 1.97 | 0.8854 |
| | | max f | 0.9820 | 0.9883 | 0.9890 | 1.97 | 0.9890 |
| | | least thrust, N | 981.25 | 981.72 | 981.76 | 2.10 | 981.76 |
| | lateral | KS | 0.8235 | 0.8297 | 0.8278 | not monotone | |
| | | max f | 0.9417 | 0.9585 | 0.9601 | 2.04 | 0.9602 |
| | | least thrust, N | 617.60 | 617.43 | 617.40 | 1.59 | 617.39 |

The march attains the second order on the aggregates, the largest indices and the thrusts, save the lateral
aggregate, which is not monotone in the step, and the lateral thrust (1.5 to 1.6). At 360 steps both optima exceed
their own active constraints a little: the aggregate by 0.7% and 0.6% and the thrust floor by 0.13 N and 0.20 N.
The RR1 optimum keeps the largest failure index below one at every step count (0.989 at 360 steps). The 36-step
marches take 8 min, 114 steps 21 to 32 min and 360 steps 55 min on one core of the shared machine. The sentence of
VI.A.5 "The order that the march attains on the equations of index 3 and on their multipliers is not measured here"
is kept as written: these marches measure the order of the functionals (the aggregate, the largest index, the
thrust), not of the states and the multipliers it names. VI.A.5 still quotes only the initial design's 36 against 360
steps; whether the optimum's mesh check belongs there is open.

RR3, the optimizer. Every constraint enters the optimizer as a row of c with its own multiplier, 75 rows in the
order: 1-16 the lower bounds of d_1..d_8, c_1..c_8; 17-32 their upper bounds; 33-39 d_i - d_(i+1) <= 1 mm; 40-46
c_i - c_(i+1) <= 10 mm; 47-53 and 54-60 the opposite differences; then for each maneuver (collective, longitudinal,
lateral) its aggregate and the thrusts of the blades at 0, 90, 180 and 270 degrees (61-75). The bounds and the
differences are the inequality residuals within and smooth of the rotor's design Lagrangian, with the multipliers
mu_bounds and mu_smooth (rotorcraft_dynamics.f90, the statement of j = 0). The reported stationarity is
norm2(gradient + A^T mu) over all 75 rows (operation_lagrangian.f90, the design iteration), so it includes them; the
printed value is that of the step's quadratic program, and the multipliers returned at the stop solve
dJ/ds + A^T mu = 0 by least squares on the active rows.

The active set of the first optimum (16 rows, as many as the design variables): d_4..d_8 at 10 mm (mu 8.551, 7.023,
6.628, 5.098, 3.571), c_1 at 121 mm (1.858), d_1 - d_2 and d_2 - d_3 at 1 mm (37.10, 9.108), c_1 - c_2 to c_4 - c_5
at 10 mm (1.974, 0.523, 0.197, 0.0102), c_6 - c_7 and c_7 - c_8 at 10 mm (0.0083, 0.0443), the longitudinal
aggregate (0.348) and the thrust of the blade at 90 degrees in the lateral maneuver (1.335). The rows c_4 - c_5 and
c_6 - c_7 are active with multipliers near zero.

The active set of the RR1 optimum (15 rows, one fewer than the design variables; the remaining direction is fixed by
stationarity): d_5..d_8 at 10 mm (7.287, 5.880, 4.222, 2.567), c_1 at 121 mm (3.031), d_1 - d_2, d_2 - d_3 and
d_3 - d_4 at 1 mm (52.68, 17.36, 8.394), c_1 - c_2 to c_3 - c_4 at 10 mm (2.315, 0.475, 0.140), c_6 - c_7 and
c_7 - c_8 at 10 mm (0.057, 0.103), the longitudinal aggregate (0.446 for KS/0.88 <= 1, so 0.507 for KS <= 0.88) and
the thrust of the blade at 90 degrees in the lateral maneuver (1.548). Units: kg s per unit of each row (rows in m
for the bounds and differences).

RR4, the figures. Fig. 19 marks the reference speed (dotted) and draws the fourth multiple as a heavier dashed ray;
Fig. 20 draws the allowable 0.5 on each stress panel; both captions say so.

## Scripts

- scripts/plots/: draw_fan.py (Fig. 19) and draw_fields.py (Fig. 20) of the paper session, with the RR4 marks, and
  their styles paperstyle.py (Latin Modern, /usr/share/texmf) and paperstyle_sans.py (Fira Sans, FIRA_SANS or
  ~/.local/share/fonts/firasans).
  `python3 draw_fan.py out.png fan_initial fan_rr1`;
  `python3 draw_fields.py out.png longitudinal initial.jsonl optimized.jsonl 0.02 <d> 0.121 <c>`.
- scripts/rotorviz/draw_contours.sh runs_dir initial_run optimized_run out.png work_dir: Fig. 21, the paper
  session's three.js pipeline (extract.py, shoot.js, compose.py) with its paths as arguments; the hub meshes are read
  from ~/_git/rotorcraft-optimization/deterministic-optimization/data/mesh, three.js and Playwright are installed in
  work_dir, and Chrome is CHROME or /usr/bin/google-chrome.
- scripts/rr/: launch.sh, march_setups.sh, design_of.py, history.py (the iterates, the multipliers and the active
  set), functions.py, order.py, fan_sweep_parallel.sh and stage.sh (the records kept here: whole for the
  optimizations and the 36-step marches, the functions and stress records alone for 114 and 360 steps).
- scripts/draw_fan.py, draw_fields.py, final_march.sh, fan_sweep_parallel.sh, postprocess.sh: those of the first
  optimization (Section V.A, version d844).

## The first optimization (Section V.A of version d844)

- runs/opt_d: thickness and chord of 8 strips, the blade element theory in the three maneuvers, ks_bound = 0.5,
  pitch = 3, thrust = 617.6, the chain dirk 2 / bdf 2 / dirk 2 in thirds of a revolution at 36 steps: 15 design
  iterates in 3 h 57 min, converged at the 14th.
- runs/march_initial and runs/march_it14: study = physics at the initial and the converged design, ks_bound = 0.5.
- runs/fan_initial and runs/fan_it14: hover in vacuo with gravity, modes = yes, bdf 2 1 96, at 0.1 to 1.2 times
  109.12 rad/s; modes.jsonl keeps the setup and modes records of each run.
- The program of those runs is that of commit 2e642cb on the library before 159d7b1; the functionals at the initial
  design are the same on both to ten digits.
