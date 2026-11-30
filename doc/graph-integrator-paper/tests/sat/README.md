# The spacecraft's burn timing (Section 11 of the review page)

Runs of 28 November 2026 with `satellite_dynamics` of the worktree (branch applications-2026-11-28,
uncommitted), the studies `sensitivity` and `burn` added, built against the frozen library of the
rebuilt programs of Section 10 (`B_build.txt`).

- `design_from_limit/`: study = burn begun at the thrust's limit, 5 mN from 1500 s for 600 s. The
  design iteration met the conditions of Karush, Kuhn and Tucker at its iterate 76: 5 mN, start
  2808.172 s, length 376.656 s, impulse 0.9416411 N s (record `burn`).
- `design_from_4mN/`: the same begun at 4 mN; it ends at the cap of 100 iterates, 4.08 mN.
  `run_design_lines.log` contains the design lines of the full logs (92 and 70 MB, not copied).
- `flight_burn_off_settled/`: the flight without the burn, pitch rate 1.162e-4 rad/s beside the
  local vertical's; the reference reads its attitude and drag.
- `flight_burn_off_unsettled/`: the same at the local vertical's rate alone (4.1 deg at perigee).
- `sensitivity_full_orbit/`: study = sensitivity at 4 mN from 1500 s for 600 s (Table 8, bottom).
- `derivative_check_generic_ends/`: 800 s about the perigee, 80 steps, burn 4 mN from 153.4567 s
  for 401.6789 s; `sens` and the twelve flights of the central differences (Table 8, top).
- `derivative_check_end_on_stage/`: the same with the burn from 153.3 s for 401.7 s, its end on a
  stage of SDIRK(4); the differences there are first order.
- `sweep/`: 25 starts at 5 mN for 376.655144 s (`tools/sweep.sh`), the start, supplied and work.
- `reference/`: `physics/satellite-dynamics/burn_reference/burn_timing.py` on both flights,
  with the program's attitude and nadir (`ref_study_*`), and on the unsettled flight.
- `rebuild_check/`: the rebuild from the final source against the first build, records equal.
- `tools/`: `mk_setup.py`, `sweep.sh`, `pitch.py` (the pitch at perigee and the misalignment).

The page's figure: `../../figs/burn_svg.py sweep/sweep.txt reference/ref_study_attitude.json
design_from_4mN/run_design_lines.log design_from_limit/run_design_lines.log 376.655144`.
