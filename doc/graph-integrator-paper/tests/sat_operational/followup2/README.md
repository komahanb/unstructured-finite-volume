# Second follow-up: Table 12, the shift test and the blended optima at Newton's tolerance 1e-14

Every run is study = sensitivity at newton_tolerance = 1e-14. All runs use the binary of the first follow-up,
built 2026-12-08 07:16 before library commit 159d7b1 (md5 7a1f7db4b1757b7c7b77420bc4dd6871). An untracked copy
is kept in `../sat_operational_full_logs/bin/satellite_dynamics_0716`. `followup2_runs.sh` checks the md5 before
any run. Each run folder holds `setup.txt`, `provenance.txt` (binary, md5, build time), `time.log`, and
`run.log.gz`. The reference W_U9600 is uniform DIRK(4) at 9600 steps.

| Item | Request | Files |
|---|---|---|
| 1 | Table 12 at the baseline burn: instants, stage solves, W_nc and W_nc - W_U9600 | `item1_table12.csv`; runs `table12_*`, `shift_k0_U9600` |
| 2 | t_s shifted by k h/8 = k 0.625 s, k = 0..8, dt fixed; each march against U9600 at the same shift | `item2_shift.csv`, `item2_shift_summary.csv` (mean and largest abs W_nc - W_ref); runs `shift_k*_{A,B,U1200,U2400,U9600}` |
| 3 | The blended optimum and the tightened blended optimum (energy_gain = 0.0600 J) on uniform DIRK(4), 9600 steps: W_nc, I, g_E | `item3_blend_on_reference.csv`; runs `blend_optimum_U9600`, `blend_optimum_gain0.06_U9600`; the burns are `../optimum_burn_bdfblend4.txt` and `../optimum_burn_bdfblend4_gain0.06.txt` |

The marches:

- A is variable-step DIRK(4), 40 s / 5 s / 40 s.
- B is a DIRK(4) start, then the BDF(4)/BDF(5) blend at 5 s.

`followup2_collect.py` reads every number from a `run.log.gz` and writes the CSVs. It asserts the tolerance
and the md5 of every run it reads.
