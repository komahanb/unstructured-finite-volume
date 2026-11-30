# The rotating strip against DYMORE: the evidence of the fan plot

DYMORE's rotating strip (0.1 x 0.01 x 2 m, Omega_ref 109.12 rad/s, twelve speeds from 0.1 to 1.2 Omega_ref;
examples/rotating_beam of TACS) and the program's frequencies, before and after the closure of commit aa7592a,
J = R(phi) J0 R(phi)^T. Made in the session's scratchpad and committed on 2026-11-30. Run every script with
python3 -I from any directory.

## Results

- fan.json: the program installed at 00:45:06 EST on 2026-11-30, before the closure (page v42), from twelve
  service runs (runs_service.json, under ~/rotor-service/runs).
- fan_fix.json: the program with the closure, from the sweep of run_fix.sh (runs_fix.json names its runs). From the
  records of that sweep, `python3 -I fan_assemble.py <this directory> runs_fix.json <out.json>` gave fan_fix.json
  exactly, in 17 s, on 2026-11-30, before and after the renaming of its local names for the vocabulary check.
- gap_terms.txt: the gap of torsion 1 to DYMORE and the shares of the terms DYMORE does not have.
- fan_fix.png: the figure, `python3 -I fan_fix_figure.py <this directory> <out.png> fan_fix.json`.
- closure_smoke_tests.txt: the closure on setups the fan plot does not cover (plates, written laws, the collective).

## Models and scripts

- fan_extract.py: the least-squares law of motion of a run's ringing record, its modes named by kinetic energy.
- fan_assemble.py: the twelve speeds against DYMORE's ten frequencies
  (~/_git/tacs/examples/rotating_beam/dymore_freq.dat), each mode named by the independent models.
- stretch_model.py: the model of the program's complete terms; its torsion(r, 1, 1) is the one the closure
  matches within 0.035 per cent at all twelve speeds. fan_torsion.py, rotating_beam.py, timoshenko.py: the model
  of DYMORE's terms, the bending of the rotating beam and its shear.
- run_fix.sh: the sweep, one run at a time, the main record sent to /dev/null and the ringing record gzipped;
  its paths are those of the scratchpad run, to be edited before a rerun.
- check_fix.py, compare_records.py, make_setup.py: checks of the records and the setups of the sweep.

## The page

- build_v42.py: version 42 of the rotorcraft page (artifact 66hxo7cbsbL6m3eXBFrhYY) from version 41's source, the
  Verification tab filled from fan.json and the check runs, and the blade-element case of the Results tab from the
  service run 20261130-004612-59553a. `python3 -I build_v42.py <v41.html> <fan.json> <out.html>`; version 41 is in
  the artifact's history. verify_panel.html, verify.js and verify.css are the tab's sources; integrate_post.py adds
  the stress, loads and pitch views of the Results tab; make_shot.py makes a test copy of a page for headless Chrome.
  Two local names of build_v42.py were renamed for the vocabulary check, its syntax tree otherwise unchanged.

## Data

- setups/: the setups of the sweep.
- runs_fix/: for each of the twelve closure runs (r01 to r12), r10_fine (65 span points) and the two hover
  regressions (regress, regress2), its setup, bodies and time, and the plain log of each regression. The records
  are not stored. Any commit from aa7592a onwards, built (the library and the rotor's sources are unchanged since),
  writes them again from these setups by run_fix.sh, byte for byte, as a rerun at Omega_ref showed on 2026-11-30.
  The fourteen runs with a time.txt took 0.99 h in all.
- runs/: the setups of v42's local checks (runs_local.json: b10 at Omega_ref; b10h, b10k and the short k0, lag90
  and regress runs) and the plain logs of the short runs, without the records, which the program of v42 (commit
  7d65427) wrote.
- runs_fix.json and runs_local.json name the run directories here, so a rerun writes its records into them.
- Not stored: ref/, PNG copies of TACS's fan plots, whose originals are in
  ~/_git/tacs/examples/rotating_beam; describe/, the program's description of its entries.
