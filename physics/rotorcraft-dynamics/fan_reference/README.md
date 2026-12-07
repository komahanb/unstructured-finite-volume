# The rotating strip against DYMORE: the evidence of the fan plot

A fan plot, or Campbell diagram, draws a blade's natural frequencies against the speed of its hub. The program is
rotorcraft_dynamics, the rotor simulator of this repository, built from physics/rotorcraft-dynamics/ on the library in
src/. This directory contains the evidence behind the fan plot on the Verification tab of the rotorcraft page
(artifact 66hxo7cbsbL6m3eXBFrhYY): the program's frequencies for DYMORE's rotating strip (0.1 x 0.01 x 2 m, Omega_ref
109.12 rad/s, twelve speeds from 0.1 to 1.2 Omega_ref; examples/rotating_beam of TACS), before and after the closure
of commit aa7592a, J = R(phi) J0 R(phi)^T, which turns the moments of inertia of a beam's section with its twist, and
the records of the independent models that checked those frequencies. The strip is clamped at the shaft, which the
program admits up to commit 968c601; later commits clamp every blade at its cap's outer face (setups/, under Data).
Since version 46 the directory also contains the sources of the page's Fan plot tab and its recorded sweep, a uniform
solid blade with HART-II's radius, root cut-out and chord, clamped at its cap's outer face; it is not HART-II's blade,
whose section, mass and stiffness differ.

The Python scripts that computed these records, the independent finite-element models of the strip (Euler-Bernoulli,
the program's complete terms about the stretched equilibrium, DYMORE's Timoshenko bending and scaled torsion, the
HART-II planform blade), the symbolic derivation of the energy terms, the fit of the natural frequencies to a free-vibration
record, and the builders of the page's versions 42 to 53, were removed on 2026-12-05. Git history keeps them: commit
f074e38 is the last that holds them, with this README's earlier sections Models, Scripts and Old names. The records
they wrote stay. The Rotorcraft connector's service fits the natural frequencies with its own installed copy of the
fit (~/rotor-service), since the program has no eigen solver.

## Results

- fan.json: the program installed at 00:45:06 EST on 2026-11-30, before the closure (page v42), from twelve
  service runs (runs_service.json, under ~/rotor-service/runs).
- fan_fix.json: the program with the closure, from the sweep of the twelve closure runs (runs_fix.json names them;
  sweep_fix.log and fan_fix_assemble.log are its logs). Its assembly from the records of that sweep gave fan_fix.json
  exactly, in 17 s, on 2026-11-30. Those records are no longer stored.
- fan_generated.json: the program of commit 968c601, installed at 17:40:51 EST on 2026-11-30 (the kinetic energy
  derived from the kinematic description), from its sweep of the twelve speeds on the setups of runs_fix
  (runs_v44/rNN_generated hold its modes). The installed binary writes the sweep's record at Omega_ref byte for byte
  (runs_v44/checks/r10). Page v44 sets it against fan_fix.json speed by speed.
- torsion_gap_by_term.txt: the gap of the two torsion modes to DYMORE before and after the closure, and the fraction of
  each torsion term in the model of the complete terms, each that model against it without the term. The warping
  restraint is removed with its root condition, the slope at the root free: 1.26, 1.15 and 1.11 per cent of torsion 1
  at 0.1, 1.0 and 1.2 Omega_ref. The first version of this output removed it with the slope still clamped (1.21, 1.10,
  1.06).
- checks_v43.json, checks_v43.txt: the checks at Omega_ref on the installed binary: the listed settings write service
  run 20261130-095149-f7b881's free-vibration record byte for byte, twice the step and ten times the initial rates, and 65
  span points against 33.
- energy_terms.json: every term of the strip's strain and kinetic energy that the structural calculus generates from
  three placements, carried out symbolically, each matched to a named term, and under its own key (twist_first) the
  terms of the program's beam since commit 968c601. frequency_shift_of_missing_terms.json: how much each term the
  program lacks moves the strip's frequencies, in the model of its complete terms. Table 1 of page v43 is built from
  both.
- check_generated_kinetic_energy.json and .txt: the build of commit 968c601, whose kinetic energy is generated from the
  beam's placement as its strain energy is, against the program then installed (09:51:32 EST, the "installed" of the
  json; page v44 calls it the previous program) at Omega_ref, mode by mode; each shift beside the shift that the model
  of the program's terms gives for the terms the generated kinetic energy adds. Lag 2 falls by 3.383e-3 against the
  model's 3.384e-3; every mode agrees within 1.3e-6 but flap 3 and torsion 1, which cross near Omega_ref (within
  1.5e-5).
- frequency_shift_of_generated_kinetic_energy.json: the shift of every frequency that the terms of the derived kinetic
  energy cause in the model of the program's terms, at the twelve speeds. Page v44's model of the installed program's
  terms is fan_fix.json's model times these shifts.
- program_setup_2026-11-30_174051.json: the rotor program's setup after the install of 17:40:51 EST, its
  `rotorcraft_dynamics --describe` with the service's installed time and limits; program_setup through the service gave
  the same entries. Page v44 records it as the page's own copy. program_setup_2026-11-30_225103.json: the same after
  the install of 22:51:03 EST (commit 998632f, the root fixed at the caps' outer face, 0.44 m), page v45's copy.
- checks_v44.json and .txt: the checks of page v44 at Omega_ref on the program installed at 17:40:51 EST (runs_v44/
  checks): the listed settings give the sweep's frequencies exactly, twice the step moves none by more than 7.8e-5 and
  ten times the initial rates by 4.0e-4, flap 3 most in both; the torsion lies 0.033 per cent above the model of the
  installed terms at 33 span points and 0.004 at 65.
- fan_fix.png: the figure of fan_fix.json.
- closure_smoke_tests.txt: the closure on setups the fan plot does not cover (plates, written laws, the collective),
  and the 19 per cent between the twists of the written and the generated beams under the same moment, separated term
  by term and closed on 2026-12-01: 1.00521 at 9 span points and 1.00074 at 33, from 1.18981.
- term_stiffness_fractions.json and .txt: each mode's stiffness by the physical terms of the beam, for the uniform blade of 2 cm
  (term_stiffness_fractions_setup_initial.txt, 32 strips) and the blade of least mass that the program's optimization found from it
  (term_stiffness_fractions_setup_optimized.txt, the thicknesses of iterate 105, where the conditions of optimality hold to
  2.4e-10; 15 strips at the least thickness, 1 cm, from strip 18 outward; the mass 37.4 per cent less), each free-vibration
  at Omega_ref in a run with stiffness_fractions = yes by the build linked at 19:54 EST on 2026-12-01, whose record of the uniform
  blade this commit's build reproduces key by key (term_stiffness_fractions_checks.txt, [1]), the modes up to 20/rev. The split
  L = T - V - V_g is exact in both, and each mode's law from the second variation alone has a residual of 1.0e-5 or
  less, but the optimized blade's flap 5, a weak mode beside its lag 2, 1.5e-3. The initial blade's frequencies equal
  those of one strip of 2 cm.
- term_stiffness_fractions_pairing.txt: the pairing of the two designs' modes by name, checked. Each mode of the optimized blade has
  as many sign changes of its dominant field along the span as the initial blade's mode of the same name, and the
  modal assurance criterion between the two, weighted by the nodes' weights, lies between 0.883 (flap 4) and 0.999
  (lag 1). The optimized blade's flap 5 and torsion 2 lie below 20/rev, and the initial blade's above.
- term_stiffness_fractions_optimization.txt: the optimization that found the optimized blade, its setup, the first and last
  iterates' J, the line of its conditions of optimality and its final report, verbatim from its log, with the stress
  lines of the two free-vibration simulations. Its smooth maximum of the failure index reaches its bound, 1.000, whereas the largest
  index at the nodes is 1.028.
- term_stiffness_fractions_checks.txt: the second variation checked beyond the two designs. The uniform blade's free-vibration record is
  the 19:54 build's, key by key. In gravity the split's defect is 2.0e-16 and each mode's law from the second
  variation alone has a residual of 2.0e-6 or less; at 9 span points 1.5e-6, on the written laws and finite elements
  9.3e-5, and in a solid blade 7.2e-5. Before plates were refused, a plate's flap modes missed their laws by 3.6e-4 to
  4.1e-3 at every rank of the fit: a plate's strain energy reads w_xy, which its solution does not store at the nodes
  and jet_slots gives no slot, and the twisting term so lost, D (1 - nu) w_xy^2, accounts for 97 to 100 per cent of
  each miss. With stiffness_fractions = no the regression's setups give the same logs and records, on the build linked at 20:24 [7]
  and on the program offered for install [8].
- fan_real_life.json: the Fan plot tab's recorded sweep, each speed's natural frequencies beside the model of the
  program's terms for that blade on a grid of speeds from 0 to 1.35 Omega_ref; every recorded frequency lies within
  0.013 per cent of the model. The sweep predates commit 1bdfaf0, whose warping found lowers both torsion frequencies
  of this blade by 5.2 to 5.4 per cent in the model.

## The page

The page's sources that stay here: verify_panel.html, verify.js and verify.css (the Verification tab of version 42);
verify_panel_v43.html, verify_v43.js and verify_v43.css (version 43); verify_panel_v44.html and verify_v44.js (version
44); fan_sweep_panel.html, fan_sweep.js and fan_sweep.css (the Fan plot tab, version 46); designer_nurbs_core.js
(the blade designer's NURBS curves, version 47), checked by `node check_nurbs_core.js`: with unit weights at the
Greville abscissae it reproduces the B-spline of version 46 within 5.55e-15, and the quarter circle is exact; and
section_core.js, designer_section.js and section_presets.json (the designer's section, version 48), checked by
`node check_section_core.js` against Saint-Venant's series for the rectangle and the closed forms of the ellipse, its
presets fitted by `node fit_sections.js <directory> [more]`. Each published version of the page, inside the artifact
service's wrapper, is telemetry/pages/rotorcraft_dynamics.html at the commit of that version.

## Data

- setups/: the setups of the sweep. Each clamps the strip at the shaft (root = 0), as DYMORE's strip is clamped.
  The program of commit 968c601 is the last that admits them: from the next commit on, every blade is clamped at its
  cap's outer face, 0.44 m, as on HART-II's hub, and a root of 0 is refused.
- runs_fix/: for each of the twelve closure runs (r01 to r12), r10_fine (65 span points) and the two hover
  regressions (regress, regress2), its setup, bodies and time, and the plain log of each regression. The records
  are not stored. Any commit from aa7592a to de39778, built (the library and the rotor's sources are unchanged in
  between), writes them again from these setups, byte for byte, as a rerun at Omega_ref showed on 2026-11-30. The fourteen runs with a time.txt took 0.99 h in all.
- runs/: the setups of v42's local checks (runs_local.json: b10 at Omega_ref; b10h, b10k and the short k0, lag90
  and regress runs) and the plain logs of the short runs, without the records, which the program of v42 (commit
  7d65427) wrote.
- runs_v43/: the four checks of page v43 (r10, r10h, r10k, r10_fine), each its setup, time, extract.txt and
  modes.json, without the records; the installed binary, ~/rotor-service/programs/rotorcraft_dynamics, wrote them.
- runs_v44/: the runs at Omega_ref of the build of commit 968c601 (r10_generated) and of its two negative controls,
  the placement linear in the twist (r10_linear_placement) and the rows that drop the term D_x D(dL/df_xt)
  (r10_rows_before), each its setup, time, extract.txt and modes.json, without the records; the sweep of that build at
  the other eleven speeds (r01_generated to r12_generated), on the setups of runs_fix, in the same form; and
  checks.txt, every check of that commit with its numbers; and checks/, the four checks of page v44 (r10, r10h, r10k,
  r10_fine), run with the binary installed at 17:40:51 EST, in the same form.
- runs_fix.json and runs_local.json name the run directories here, so a rerun writes its records into them.
- runs_real_life.json, setups_real_life.json: the Fan plot tab's recorded sweep, twelve runs of the program installed
  at 22:51:03 EST through the Rotorcraft connector's service, 0.1 to 1.2 Omega_ref, from 2026-11-30 23:07 to
  2026-12-01 01:01 EST: each run's id, state, time, instants and the modes the service returned, and each setup sent.
  The records are not stored here; the service stores each run's under ~/rotor-service/runs/<id>. fan_real_life.json
  is assembled from the two.
- Not stored: ref/, PNG copies of TACS's fan plots, whose originals are in
  ~/_git/tacs/examples/rotating_beam; describe/, the program's description of its entries.
