# The rotating strip against DYMORE: the evidence of the fan plot

A fan plot, or Campbell diagram, draws a blade's natural frequencies against the speed of its hub. The program is
rotorcraft_dynamics, the rotor simulator of this repository, built from physics/rotorcraft-dynamics/ on the library in
src/. This directory contains the evidence behind the fan plot on the Verification tab of the rotorcraft page
(artifact 66hxo7cbsbL6m3eXBFrhYY): the program's frequencies for DYMORE's rotating strip (0.1 x 0.01 x 2 m, Omega_ref
109.12 rad/s, twelve speeds from 0.1 to 1.2 Omega_ref; examples/rotating_beam of TACS), before and after the closure
of commit aa7592a, J = R(phi) J0 R(phi)^T, which turns the moments of inertia of a beam's section with its twist; the
independent models that check those frequencies; and the scripts that build the page. Made in the session's scratchpad
and committed on 2026-11-30. Run every script with python3 -I from any directory. The scripts were renamed on
2026-11-30 so that each name states what the script does; the section Old names maps the earlier names. The strip is
clamped at the shaft, which the program admits up to commit 968c601; later commits clamp every blade at its cap's
outer face (setups/, under Data). Since version 46 the directory also contains the sources of the page's Fan plot tab
and its recorded sweep, a uniform solid blade with HART-II's radius, root cut-out and chord, clamped at its cap's
outer face, with the model that checks that sweep; it is not HART-II's blade, whose section, mass and stiffness
differ.

## Results

- fan.json: the program installed at 00:45:06 EST on 2026-11-30, before the closure (page v42), from twelve
  service runs (runs_service.json, under ~/rotor-service/runs).
- fan_fix.json: the program with the closure, from the sweep of run_closure_sweep.sh (runs_fix.json names its runs).
  From the records of that sweep, `python3 -I assemble_fan_data.py <this directory> runs_fix.json <out.json>` gave
  fan_fix.json exactly, in 17 s, on 2026-11-30, before and after the renaming of its local names for the vocabulary
  check. Those records are no longer stored. After the renaming of the scripts, assemble_fan_data.py on one run gave
  every entry of fan_fix.json that does not depend on the runs identically: DYMORE's named frequencies, the models'
  branches and the near crossings.
- fan_generated.json: the program of commit 968c601, installed at 17:40:51 EST on 2026-11-30 (the kinetic energy
  derived from the kinematic description), from its sweep of the twelve speeds on the setups of runs_fix
  (runs_v44/rNN_generated hold its modes). The installed binary writes the sweep's record at Omega_ref byte for byte
  (runs_v44/checks/r10). `python3 -I assemble_fan_data.py <this directory> <runs.json> <out.json>` gave it in 22 s on
  2026-11-30, its runs.json naming the sweep's directories in the session's scratchpad; those records are not stored.
  Page v44 sets it against fan_fix.json speed by speed.
- torsion_gap_by_term.txt: the gap of the two torsion modes to DYMORE before and after the closure, and the share of
  each torsion term in the model of the complete terms, each that model against it without the term
  (torsion_gap_by_term.py). The warping restraint is removed with its root condition, the slope at the root free:
  1.26, 1.15 and 1.11 per cent of torsion 1 at 0.1, 1.0 and 1.2 Omega_ref. The first version of this output
  (gap_terms.txt) removed it with the slope still clamped (1.21, 1.10, 1.06).
- checks_v43.json, checks_v43.txt: the checks at Omega_ref on the installed binary (run_reference_speed_checks_v43.sh,
  check_reference_speed_v43.py): the listed settings write service run 20261130-095149-f7b881's ringing record byte
  for byte, twice the step and ten times the initial rates, and 65 span points against 33.
- energy_terms.json: every term of the strip's strain and kinetic energy that the structural calculus generates from
  three placements (derive_energy_terms.py), each matched to a named term, and under its own key (twist_first) the
  terms of the program's beam since commit 968c601. frequency_shift_of_missing_terms.json: how
  much each term the program lacks moves the strip's frequencies, in the model of its complete terms
  (frequency_shift_of_missing_terms.py). Table 1 of page v43 is built from both.
- check_generated_kinetic_energy.json and .txt: the build of commit 968c601, whose kinetic energy is generated from the
  beam's placement as its strain energy is, against the program then installed (09:51:32 EST, the "installed" of the
  json; page v44 calls it the previous program) at Omega_ref, mode by mode; each shift beside
  the shift that the model of the program's terms gives for the terms the generated kinetic energy adds
  (check_generated_kinetic_energy.py). Lag 2 falls by 3.383e-3 against the model's 3.384e-3; every mode agrees within
  1.3e-6 but flap 3 and torsion 1, which cross near Omega_ref (within 1.5e-5).
- frequency_shift_of_generated_kinetic_energy.json: the shift of every frequency that the terms of the derived kinetic
  energy cause in the model of the program's terms, at the twelve speeds (frequency_shift_of_generated_kinetic_energy.py).
  Page v44's model of the installed program's terms is fan_fix.json's model times these shifts.
- program_setup_2026-11-30_174051.json: the rotor program's setup after the install of 17:40:51 EST, its
  `rotorcraft_dynamics --describe` with the service's installed time and limits; program_setup through the service gave
  the same entries. Page v44 records it as the page's own copy.
- checks_v44.json and .txt: the checks of page v44 at Omega_ref on the program installed at 17:40:51 EST
  (check_reference_speed_v44.py on runs_v44/checks): the listed settings give the sweep's frequencies exactly, twice
  the step moves none by more than 7.8e-5 and ten times the initial rates by 4.0e-4, flap 3 most in both; the torsion
  lies 0.033 per cent above the model of the installed terms at 33 span points and 0.004 at 65.
- fan_fix.png: the figure, `python3 -I draw_fan_figure.py <this directory> <out.png> fan_fix.json`.
- closure_smoke_tests.txt: the closure on setups the fan plot does not cover (plates, written laws, the collective),
  and the 19 per cent between the twists of the written and the generated beams under the same moment, separated term
  by term and closed on 2026-12-01: 1.00521 at 9 span points and 1.00074 at 33, from 1.18981.
- term_shares.json and .txt: each mode's stiffness by the physical terms of the beam, for the uniform blade of 2 cm
  (term_shares_setup_initial.txt, 32 strips) and the blade of least mass that the program's optimization found from it
  (term_shares_setup_optimized.txt, the thicknesses of iterate 105, where the conditions of optimality hold to
  2.4e-10; 15 strips at the least thickness, 1 cm, from strip 18 outward; the mass 37.4 per cent less), each ringing
  at Omega_ref in a run with shares = yes by the build linked at 19:54 EST on 2026-12-01, whose record of the uniform
  blade this commit's build reproduces key by key (term_shares_checks.txt, [1]), the modes up to 20/rev (`python3 -I
  term_shares.py ... --names initial optimized --top 20`). The split L = T - V - V_g is exact in both, and each mode's
  law from the second variation alone has a residual of 1.0e-5 or less, but the optimized blade's flap 5, a weak mode
  beside its lag 2, 1.5e-3. The initial blade's frequencies equal those of one strip of 2 cm.
- term_shares_pairing.txt: the pairing of the two designs' modes by name, checked (check_mode_pairing.py). Each mode
  of the optimized blade has as many sign changes of its dominant field along the span as the initial blade's mode of
  the same name, and the modal assurance criterion between the two, weighted by the nodes' weights, lies between 0.883
  (flap 4) and 0.999 (lag 1). The optimized blade's flap 5 and torsion 2 lie below 20/rev, and the initial blade's
  above.
- term_shares_optimization.txt: the optimization that found the optimized blade, its setup, the first and last
  iterates' J, the line of its conditions of optimality and its final report, verbatim from its log, with the stress
  lines of the two ringing runs. Its smooth maximum of the failure index reaches its bound, 1.000, whereas the largest
  index at the nodes is 1.028.
- term_shares_checks.txt: the second variation checked beyond the two designs, on this commit's build. The uniform
  blade's ringing record is the 19:54 build's, key by key. In gravity the split's defect is 2.0e-16 and each mode's
  law from the second variation alone has a residual of 2.0e-6 or less; at 9 span points 1.5e-6, on the written laws
  and finite elements 9.3e-5, and in a solid blade 7.2e-5. Before plates were refused, a plate's flap modes missed
  their laws by 3.6e-4 to 4.1e-3 at every rank of the fit: a plate's strain energy reads w_xy, which its solution does
  not store at the nodes and jet_slots gives no slot, and the twisting term so lost, D (1 - nu) w_xy^2, accounts for
  97 to 100 per cent of each miss (check_plate_twisting.py). With shares = no the regression's setups give the same
  logs and records, on the build linked at 20:24 [7] and on the program offered for install [8].

## Models

Independent finite-element models of the strip in Python, for checking the program's fan and DYMORE's; the scripts
below import them. program_beam_model.py and the two models of DYMORE's terms read this directory from their first
argument (sys.argv[1]), also when imported, to find rotating_beam_model.py.

- rotating_beam_model.py: Euler-Bernoulli bending in flap and lag, the axial stretch and Saint-Venant torsion of the
  rotating strip, linear about the stretched equilibrium, with the elements the other models share (Hermite cubics,
  Gauss points) and the strip's data (BEAM, OMEGA_REF).
- program_beam_model.py: the model of the program's complete terms, about the equilibrium that the spinning stretches
  (Green's strain, a material linear in it); its torsion(r, 1, 1) is the one the closure matches within 0.035 per
  cent at all twelve speeds.
- dymore_bending_model.py: the model of DYMORE's bending terms, Timoshenko's beam, whose section shears and has rotary
  inertia.
- dymore_torsion_model.py: the model of DYMORE's torsion terms, the strip's torsion with each speed term scaled (the
  trapeze effect by alpha, the propeller moment by beta), and the fit of alpha and beta to two frequencies.
- hart_blade_model.py: the model of the program's terms for the blade of the Fan plot tab's recorded sweep, a uniform
  solid blade with HART-II's radius, root cut-out and chord, of the program's default section (0.121 x 0.02 m) and
  material, clamped at its cap's outer face, r = 0.44 m, to its tip at 2 m, under the generated laws. It is
  program_beam_model.py's beam with the root moved out, the recorded program's torsion constant c t^3/3 and warping
  constant c^3 t^3/144 (with found=True, those of the warping found by the section's stationarity, since 2026-12-01),
  and the rotary terms of the section turned by its slopes (968c601); it imports rotating_beam_model.py and
  twist_gap_model.py from its own directory. `python3 -I hart_blade_model.py [fan_real_life.json]` prints each
  recorded frequency against it, without and with the rotary terms, about 0.3 s a speed, then the torsion of the
  warping found against the strip's: 5.36 per cent lower at rest and 5.17 (torsion 1) and 5.26 (torsion 2) at
  1.2 Omega_ref.
- twist_gap_model.py: the static twist of the written and the generated beams under the cap's propeller moment, each
  with its own terms on its own discretization (Hermite cubics against cubic splines), term by term before the fix of
  2026-12-01 and after it, with the Ritz system of the section's stationarity that elastic_hypotheses.f90 solves
  (found_constants) and Saint-Venant's series for J and Gamma (series_constants). `python3 -I twist_gap_model.py`.

## Scripts

- extract_natural_frequencies.py: the natural frequencies of a blade from one run. The run kicks the blade and
  records its ringing; the script fits the blade's law of motion about its equilibrium, x_t = A x + b with x its
  stored values and their rates, to that record by least squares, so that the eigenvalues of A are the blade's,
  independent of the time step, and names each mode by the field that bears most of its kinetic energy (axial, lag,
  flap or torsion). `python3 -I extract_natural_frequencies.py rotorcraft_ringing.jsonl [--cut 1e-10] [--json out]`.
  A run with shares = yes also records the second variation of each term of the blade's Lagrangian, L = T - V - V_g,
  at the nodes of the first instant (multibody_dynamics, second_variation) and the blade's jet at those nodes at
  every instant; each mode, a sum of the centred instants, then has its jet at the nodes as the same sum, and its
  stiffness divides among the terms, the state (at rest, or the change by the deformation) and the pairs of rows of
  the jet, signed, with the residual of the mode's law from the second variation alone as the check (stiffness;
  `--shares 6` prints the six largest shares of each mode).
- term_shares.py: each mode's stiffness by the physical terms of a beam (flap and lag bending, torsion, the
  warping's restraint, extension, the tension on the slopes and on the twist rate, the spin's softening, the
  propeller moment, the couplings), from runs with shares = yes, compared between designs mode by mode.
  `python3 -I term_shares.py <ringing.jsonl> ... --names initial optimized [--top 20] [--json out]`.
- check_mode_pairing.py: the pairing of two designs' modes by name, checked by the sign changes of each mode's
  dominant field along the span and by the modal assurance criterion between the modes of the same name, weighted by
  the nodes' weights. `python3 -I check_mode_pairing.py <this directory> <initial ringing.jsonl> <optimized
  ringing.jsonl>`.
- check_plate_twisting.py: the twisting term of a plate's bending energy, D (1 - nu) w_xy^2, which the second
  variation at the nodes could not see before plates were refused, rebuilt from each mode's w_x at the four nodes
  across each of two chord cells and set beside the residual of each mode's law. `python3 -I check_plate_twisting.py
  <this directory> <plate ringing.jsonl>`.
- assemble_fan_data.py: the data of the fan plot, the program's frequencies at the twelve speeds against DYMORE's ten
  (~/_git/tacs/examples/rotating_beam/dymore_freq.dat), each mode named by the independent models, with the models'
  branches.
- assemble_real_fan.py: the recorded sweep of the Fan plot tab, fan_real_life.json, from runs_real_life.json and
  setups_real_life.json (under Data): each speed's natural frequencies, the model of hart_blade_model.py on a grid of
  speeds from 0 to 1.35 Omega_ref, the largest difference between the two, and the caption's sentences on the blade,
  its torsion constant and the model. `OPENBLAS_NUM_THREADS=1 python3 -I assemble_real_fan.py [runs] [out]`.
- draw_fan_figure.py: the fan plot and the two torsion modes term by term, as a PNG.
- derive_energy_terms.py: every term of the strip's strain and kinetic energy that the structural calculus generates,
  carried out symbolically (sympy) on four placements of the section: the program's beam as it stood until commit
  968c601, linear in the twist and the slopes; the same section turned to second order; Timoshenko's section, turned
  by free rotations; and the program's beam since 968c601, twisted first and then turned by its slopes, which
  generates the terms of the turned section with its total derivative in time twice as large. The strain is Green's of the whole placement and the strain energy the uniaxial density
  integrated over the section; the kinetic energy is that of the same placement on the turning hub; each is taken to
  second order about the stretched equilibrium, and each term generated is matched to a named term, its coefficient
  exactly. `python3 -I derive_energy_terms.py <out.json>`, 10 s.
- frequency_shift_of_missing_terms.py: how much each term that the calculus generates and the program of page v43
  lacks moves the strip's frequencies at the twelve speeds: the rotary inertia of bending, the warping inertia, the
  gyroscopic pair of flap and twist (also where flap 3 and torsion 1 cross) and the kinetic energy of the linear
  placement, with Coriolis, which the program has, for scale. Each is the model of the program's complete terms with
  the term against it without. `python3 -I frequency_shift_of_missing_terms.py <this directory> <out.json>`, 3.5 min
  while other runs shared the processor. Imported, it gives those models with each term on or off (equilibrium,
  flap, lag, torsion_forms, torsion, flap_torsion); the importer's sys.argv[1] is then this directory.
- check_generated_kinetic_energy.py: the check of the generated kinetic energy at Omega_ref, above.
  `python3 -I check_generated_kinetic_energy.py <this directory> runs_v43/r10/modes.json runs_v44/r10_generated/modes.json
  <out.json>`, 9 s. Imported, it gives named(path), the modes of a run by name, and flap_and_torsion(generated,
  ratio), the model's coupled flap and torsion at any speed.
- frequency_shift_of_generated_kinetic_energy.py: the shifts above at every speed.
  `python3 -I frequency_shift_of_generated_kinetic_energy.py <this directory> <out.json>`.
- check_reference_speed_v44.py: the checks of page v44 above, from the modes of the four runs of
  run_reference_speed_checks_v43.sh with the installed binary.
  `python3 -I check_reference_speed_v44.py <this directory> runs_v44/checks <out.json>`.
- torsion_gap_by_term.py: the gap of the program's torsion to DYMORE before and after the closure, and the share of
  each torsion term (the warping restraint, the trapeze effect, the propeller moment) in the model of the program's
  complete terms.
- check_reference_speed_v43.py, run_reference_speed_checks_v43.sh: the checks of page v43 at Omega_ref;
  `run_reference_speed_checks_v43.sh OUT [BIN]` runs four checks at once (about 5 min) and writes their records under
  OUT, and check_reference_speed_v43.py reads the modes extracted from them.
- run_closure_sweep.sh: one speed of the closure's sweep per call, the main record sent to /dev/null and the ringing
  record gzipped; its paths are those of the scratchpad run, to be edited before a rerun.
- check_closure_sweep.py: runs of that sweep against the model of the program's complete terms, the program before
  the closure (fan.json) and DYMORE. compare_records.py: two runs' records compared kind by kind.
  write_benchmark_setup.py: the benchmark's setup at one speed.

## The page

- build_page_v42.py: version 42 of the rotorcraft page from version 41's source, the Verification tab filled from
  fan.json and the check runs, and the blade-element case of the Results tab from the service run
  20261130-004612-59553a. `python3 -I build_page_v42.py <v41.html> <fan.json> <out.html>`; version 41 is in the
  artifact's history. verify_panel.html, verify.js and verify.css are the tab's sources; build_stress_views.py adds
  the stress, loads and pitch views of the Results tab; write_page_test_copy.py writes a test copy of a page for
  headless Chrome. Two local names of build_page_v42.py were renamed for the vocabulary check, its syntax tree
  otherwise unchanged. After the renaming of the scripts it writes version 42 from version 41's source byte for byte:
  inside the wrapper that the artifact service adds, it is telemetry/pages/rotorcraft_dynamics.html at commit 7d65427.
- build_page_v43.py: version 43 from version 42 (the live page's read-back, which
  telemetry/pages/rotorcraft_dynamics.html was at commit 7d65427), the Verification tab of the installed program
  filled from fan_fix.json, checks_v43.json, energy_terms.json, frequency_shift_of_missing_terms.json and
  closure_smoke_tests.txt, the program before the closure (fan.json) drawn for reference.
  `python3 -I build_page_v43.py <v42.html> <checks_v43.json> <out.html>`, 30 s. Its sources are verify_panel_v43.html,
  verify_v43.js and verify_v43.css; version 42's are left for build_page_v42.py. After the renaming of the scripts it
  writes version 43 byte for byte: inside the artifact service's wrapper, it is
  telemetry/pages/rotorcraft_dynamics.html at commit de39778. The text it publishes names two scripts by their old
  names (calculus_terms.py, term_sizes.py), as version 43 did.
- build_page_v44.py: version 44 from the live page as another session left it (version 1796077158-0586, read at 18:13
  EST on 2026-11-30; telemetry/pages/rotorcraft_dynamics.html at the commit before version 44). It merges that
  session's two graphs, headings and styles, and restates the Verification tab for the program installed at 17:40:51
  EST, which derives both energies from the kinematic description: its sweep from fan_generated.json against the model
  of its terms (fan_fix.json's times frequency_shift_of_generated_kinetic_energy.json), the previous program in the
  third view of Figure 4 and in Table 2, the checks from checks_v44.json, Table 1 with a column for each program and
  shear computed alone (DYMORE's models against Rayleigh beams), and the glossary. The page's own copy of the program's
  setup, which the Set up tab draws until the connector gives the live one, becomes the installed program's
  (program_setup_2026-11-30_174051.json).
  `python3 -I build_page_v44.py <live.html> <checks_v44.json> <check_generated_kinetic_energy.json> <out.html>`. Its
  sources are verify_panel_v44.html and verify_v44.js, with verify_v43.css; version 43's are left for build_page_v43.py.
  Published as version 52 (1796083344-a67a); inside the service's wrapper, the published page is
  telemetry/pages/rotorcraft_dynamics.html at the commit of that version.
- build_page_v45.py: version 45 from version 52's read-back. The page's copy of the program's setup becomes the
  program installed at 22:51:03 EST on 2026-11-30 (program_setup_2026-11-30_225103.json; commit 998632f, the root
  fixed at the caps' outer face, 0.44 m), the Verification tab states that this program no longer runs the benchmark,
  and the scene zooms by narrowing its field of view, so that a blade passing near the camera is not magnified into
  a wedge. `python3 -I build_page_v45.py <live page> <out page>`. Published as version 53 (1796097765-07aa) with
  commit ca9e53f.
- build_page_v46.py: version 46 from version 53's read-back, the Fan plot tab. The tab sweeps the rotor speed through
  the Rotorcraft connector, one run a speed, the blade at 0 degrees ringing from its equilibrium in the turning cap;
  the connector's service fits the blade's linear law to the ringing record and returns its natural frequencies
  (extract_natural_frequencies.py, `rotor.modes` of run_results), since the program has no eigen solver. Its sources
  are fan_sweep_panel.html, fan_sweep.js and fan_sweep.css. It opens on the recorded sweep, fan_real_life.json, with
  the frequencies of hart_blade_model.py dashed beneath it; every recorded frequency lies within 0.013 per cent of
  them. `python3 -I build_page_v46.py <v45 page> <out page>`. Published as version 55 (1796104965-c1e7), after an
  interim version 54 of the same build with three speeds; inside the service's wrapper, the published page is
  telemetry/pages/rotorcraft_dynamics.html at the commit of that version.
- build_page_v47.py: version 47 from version 55's read-back (v46). The blade designer's curves become NURBS
  (designer_nurbs_core.js): a degree of 1 to 3, a weight for each point, points movable along the span, and a form
  in JSON to paste or copy. check_nurbs_core.js checks the core: with unit weights at the Greville abscissae it
  reproduces the B-spline of version 46 within 5.55e-15, its rational curves agree with a trapezoid rule and central
  differences, and the quarter circle is exact. `node check_nurbs_core.js`;
  `python3 -I build_page_v47.py <v46 page> <out page>`. Published as version 56 (1796105311-be26); inside the
  service's wrapper, the published page is telemetry/pages/rotorcraft_dynamics.html at the commit of that version.
- build_page_v48.py: version 48 from version 56's read-back (v47). The designer gains the section, a browser preview
  (section_core.js, designer_section.js): a solid section between two NURBS curves along the chord, scaled to each
  strip's chord and greatest thickness, with its area, centroid, second moments and Saint-Venant's torsion constant
  from the warping on linear triangles, by Richardson's extrapolation from meshes of 48 by 8 and 96 by 16. Its
  presets are the program's rectangle, an exact ellipse, NACA 0012 and NACA 23012 (section_presets.json, fitted by
  `node fit_sections.js <directory> [more]`, which writes the fit of NACA 0012, 12 points a side, and with more that
  of NACA 23012, 16 points a side; the presets are those fits rounded to seven decimals). `node check_section_core.js`
  checks the rectangle against Saint-Venant's series and the ellipse against its closed forms. A run still receives
  the rectangle, whose torsion constant the program takes as (1 - 0.63 t/c) c t^3/3 under the written laws and as the
  thin strip's c t^3/3 under the generated laws. `python3 -I build_page_v48.py <v47 page> <out page>`. Published as
  version 57 (1796105472-0a1a); inside the service's wrapper, the published page is
  telemetry/pages/rotorcraft_dynamics.html at the commit of that version.
- build_page_v49.py: version 49 from version 57's read-back (v48). The Fan plot tab stops presenting its recorded
  sweep as HART-II's blade: the blade is a uniform solid blade of HART-II's planform (radius 2.0 m, root cut-out
  0.44 m, chord 0.121 m, from DLR's rotor definition data), whereas HART-II's blade is bolted to its hub at 0.15 m and
  its section, mass and stiffness differ; the speeds are fractions of the reference speed, 109.12 rad/s, where
  HART-II's nominal speed is 109.0 rad/s; the Verification tab's clamp at 0.44 m is at HART-II's root cut-out, not on
  its hub. The caption states that the sweep predates commit 1bdfaf0, whose warping found lowers both torsion
  frequencies of this blade by 5.2 to 5.4 per cent in the model. The page's copy of the program's setup, and the
  statements of the thin strip's constant for the runs of the installed program, change at the next install.
  `python3 -I build_page_v49.py <v48 page> <out page> <fan_real_life.json of v48>`. Published as version 58
  (1796170826-e301).
- build_page_v50.py: version 50 from version 58's read-back (v49). The Fan plot tab gains a section, the stiffness of
  each mode term by term: Figure 2 gives each term's share of the mode's stiffness, the uniform blade of the recorded
  sweep against the blade of least mass that the program's optimization found from it, in the seven modes that both
  designs have below 20/rev, with a table of every share, the findings and the method. Every number of its prose is
  formatted from term_shares.json, term_shares_pairing.txt, term_shares_optimization.txt, term_shares_checks.txt and
  the two setups, and the section states that a plate is refused (term_shares_checks.txt, [6]).
  `python3 -I build_page_v50.py <v49 page> <out page> <commit of the shares entry>`. Published as version 59
  (1796178067-d604) with commit cbfa49e; inside the service's wrapper, the published page is
  telemetry/pages/rotorcraft_dynamics.html at the commit of that version.

## Old names

The pages up to version 43 and the commits before the renaming use the old names. compare_records.py is unchanged.

| old name | new name | what it is for |
|---|---|---|
| rotating_beam.py | rotating_beam_model.py | the independent model of the rotating strip (Euler-Bernoulli), and the elements the models share |
| stretch_model.py | program_beam_model.py | the model of the program's complete terms, about the stretched equilibrium |
| timoshenko.py | dymore_bending_model.py | the model of DYMORE's bending, Timoshenko's beam |
| fan_torsion.py | dymore_torsion_model.py | the model of DYMORE's torsion, each speed term scaled and fitted to two frequencies |
| calculus_terms.py | derive_energy_terms.py | derives every energy term the structural calculus generates from three placements |
| calculus_terms.json | energy_terms.json | the output of derive_energy_terms.py |
| term_sizes.py | frequency_shift_of_missing_terms.py | how much each term the program lacks moves each frequency |
| term_sizes.json | frequency_shift_of_missing_terms.json | the output of frequency_shift_of_missing_terms.py |
| gap_terms.py | torsion_gap_by_term.py | the program's torsion against DYMORE's, and the share of each torsion term |
| gap_terms.txt | torsion_gap_by_term.txt | the output of torsion_gap_by_term.py |
| fan_extract.py | extract_natural_frequencies.py | the natural frequencies of a run, from its ringing record |
| fan_assemble.py | assemble_fan_data.py | the data of the fan plot: the program, DYMORE and the models at the twelve speeds |
| fan_fix_figure.py | draw_fan_figure.py | draws the fan plot as a PNG |
| check_fix.py | check_closure_sweep.py | runs of the closure's sweep against the models, the program before it and DYMORE |
| check_v43.py | check_reference_speed_v43.py | the checks of page v43 at Omega_ref, from the modes of their runs |
| run_checks_v43.sh | run_reference_speed_checks_v43.sh | runs those checks |
| run_fix.sh | run_closure_sweep.sh | runs one speed of the closure's sweep |
| make_setup.py | write_benchmark_setup.py | writes the benchmark's setup at one speed |
| make_shot.py | write_page_test_copy.py | writes a test copy of a page for a headless browser |
| integrate_post.py | build_stress_views.py | adds the stress, loads and pitch views to the page's Results tab |
| build_v42.py | build_page_v42.py | builds version 42 of the page |
| build_v43.py | build_page_v43.py | builds version 43 of the page |

## Data

- setups/: the setups of the sweep. Each clamps the strip at the shaft (root = 0), as DYMORE's strip is clamped.
  The program of commit 968c601 is the last that admits them: from the next commit on, every blade is clamped at its
  cap's outer face, 0.44 m, as on HART-II's hub, and a root of 0 is refused.
- runs_fix/: for each of the twelve closure runs (r01 to r12), r10_fine (65 span points) and the two hover
  regressions (regress, regress2), its setup, bodies and time, and the plain log of each regression. The records
  are not stored. Any commit from aa7592a to de39778, built (the library and the rotor's sources are unchanged in
  between), writes them again from these setups by run_closure_sweep.sh, byte for byte, as a rerun at Omega_ref
  showed on 2026-11-30. The fourteen runs with a time.txt took 0.99 h in all.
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
  r10_fine) that run_reference_speed_checks_v43.sh ran with the binary installed at 17:40:51 EST, in the same form.
- runs_fix.json and runs_local.json name the run directories here, so a rerun writes its records into them.
- runs_real_life.json, setups_real_life.json: the Fan plot tab's recorded sweep, twelve runs of the program installed
  at 22:51:03 EST through the Rotorcraft connector's service, 0.1 to 1.2 Omega_ref, from 2026-11-30 23:07 to
  2026-12-01 01:01 EST: each run's id, state, time, instants and the modes the service returned, and each setup sent.
  The records are not stored here; the service stores each run's under ~/rotor-service/runs/<id>. fan_real_life.json
  is assembled from the two by assemble_real_fan.py.
- Not stored: ref/, PNG copies of TACS's fan plots, whose originals are in
  ~/_git/tacs/examples/rotating_beam; describe/, the program's description of its entries.
