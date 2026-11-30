The working files of "The Graph Integrator Paper", the review and writing plan of the paper "Graph Structured Time
Integration and Sensitivity Analysis for Physics Constrained Design Optimizations" (AIAA SciTech), published as
https://claude.ai/artifact/99dX2kT9zd9m7ZxVzYp4Kn: its page, the paper's outline, the figures of its applications and
the records their numbers come from. Made on 28 and 29 November 2026 in a worktree (ufv-applications) and moved here
on 30 November 2026.

- paper/outline.v1.html: the manuscript in outline.
- page/: index.v15.html, equal to the live page on 30 November 2026; section10.html (the two applications: the van
  der Pol control and the rotor blade under the loads of the air) and section11.html (the spacecraft's burn), the
  sources of its last two sections; fill.json, assemble.py and assemble11.py (python3 -I assemble.py <dir with
  gp/...>; written for the scratchpad layout), finish_005.py (the 0.005 kg/W run against the stress-blind reference
  at the program's thickness) and final_fill.py. index.v15.html is the source of record: the scratchpad's gp/, which
  assemble.py read, is not stored, and the earlier versions are in the artifact's history.
- figs/: vdp_svg.py (Figure 1, from two van_der_pol_studies.jsonl of tests/vdp), planform_svg.py and
  planform_specs.json (Figure 2), burn_svg.py and burn.svg (the burn, from tests/sat). figs/rotor and figs/sat: the
  extraction scripts, the post-processed records (rotor_post.json, section.json, weight.json, weight_runs.json,
  sat_post.json), the figures' scripts, the rendered images (figs/rotor/img, which rotor_svg.py reads), the view
  (figs/rotor/vtk/rotor_physical.pvsm) and the companion pages (page/: template, fragments, assemble.py and the
  assembled index.html). Not stored, since the scripts build them again: the ParaView meshes (rotor_vtk.py), the
  raw renders (rotor_render.py, then rotor_crop.py), and figs/rotor/page/img, a copy of figs/rotor/img made before
  the page is assembled.
- rotor_post.json names its sources by their scratchpad paths. Their copies are tests/rotor/pitch/
  hover_uniform_12_combined (initial), tests/rotor/service_aero_rate_0.05 (power, service run
  20261128-140133-fa35e0), tests/rotor/service_aero_rate_0.005 (physical, service run 20261128-134435-efe86c) and
  tests/rotor/pitch/hover_sens_12 (sensitivity).
- tests/: to_setup.py (service JSON to setup.txt), and the setups, records and summary logs of the runs:
  - vdp/*: pinned, free, floored by BFGS and by the exact Hessian, verification; exact_floor_h0025 (half the step
    from zero, stalled at 200) and exact_floor_h0025_warm (half the step from the full step's optimum, 5 iterates);
    service_exact_floor (service run 20261128-140715-0d55e7); B_* (the pinned and free controls on the rebuilt
    binary).
  - rotor/*: blade element on both binaries, uniform 1 and 2 cm, 64 strips, the capped chord run, the power-ruling
    chord run; service_aero_rate_0.005 and service_aero_rate_0.05; info_005.json; B_* (the blade element, the
    capped run and the 0.05 optimum on the rebuilt binary); steps (the step study); sources (the rotor and library
    sources of the binaries, as diffs against commits, and sources.txt, which maps each binary to its sources, its
    library and its runs).
  - rotor/weight: the mass a watt costs and the density, read by figs/rotor/rotor_weight_runs.py.
  - rotor/pitch: the blade element reading the cap's pitch through the swashplate (28 November): summary.txt, the
    chains, the setups and multibody_host_pullback.diff. Its records are not stored, save those of the two runs
    named above.
  - sat/*: the burn of Section 11 (the sensitivity over the full orbit, the designs from the limit and from 4 mN,
    the flights with the burn off, the derivative checks, the sweep and the reference); see sat/README.md.
  - B_build.txt, rotor_B_checks.sh and rotor_B_compare.py: how both programs were rebuilt against the memoized-sweep
    library of session unstructured-finite-volume-26, and the bit-for-bit comparison.
- The records (*.jsonl) of the rotor and the satellite and every run.log are gzipped; gunzip them before running
  the extraction scripts, which read the plain files. The van der Pol records are plain. The run scripts name the
  scratchpad paths of their original runs. Three scripts had local names renamed for the vocabulary check
  (rotor_extract.py, rotor_weight_runs.py, tests/sat/tools/mk_setup.py); their syntax trees are otherwise unchanged.
- The references are in physics/van_der_pol/control_reference, physics/rotorcraft-dynamics/aero_reference and
  physics/satellite-dynamics/burn_reference, and the setups beside them in each program's setups/.
