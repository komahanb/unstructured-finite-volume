#!/bin/bash
# followup2_runs.sh: the evaluations of the second follow-up (README.md), study = sensitivity, at Newton's
# tolerance 1e-14, on the binary of the first follow-up, built 2026-12-08 07:16 before library commit 159d7b1
# (md5 7a1f7db4b1757b7c7b77420bc4dd6871, kept untracked in ../sat_operational_full_logs/bin), four at a time,
# longest first.
set -u
cd "$(dirname "$0")/.."
export PROGRAM=$(cd .. && pwd)/sat_operational_full_logs/bin/satellite_dynamics_0716
[ "$(md5sum "$PROGRAM" | cut -d' ' -f1)" = 7a1f7db4b1757b7c7b77420bc4dd6871 ] || { echo 'not the binary of the follow-up'; exit 1; }
TOL=1e-14
A='[["dirk",4,40,2395.6],["dirk",4,5,3595.6],["dirk",4,40,5997.788]]'
B='[["bdf_blend",4,5,5997.788]]'
z0=$(cat baseline_burn.txt)
read F S L < <(python3 -c "import json;print(*json.loads('$z0')[0])")
shifted() { python3 -c "print('[[%r,%r,%r]]' % ($F, $S + $1 * 5.0 / 8, $L))"; }
jobs=()
# 1 and 2: the references, uniform DIRK(4) at 9600 steps, at the baseline burn shifted by k 5/8 s
for k in 0 1 2 3 4 5 6 7 8; do jobs+=("followup2/runs/shift_k${k}_U9600|$(shifted $k)|uniform|9600"); done
# 3: the blended optimum and the tightened blended optimum on the reference
jobs+=("followup2/runs/blend_optimum_U9600|$(cat optimum_burn_bdfblend4.txt)|uniform|9600")
jobs+=("followup2/runs/blend_optimum_gain0.06_U9600|$(cat optimum_burn_bdfblend4_gain0.06.txt)|uniform|9600")
# 1: Table 12 at the baseline burn
for n in 4800 2400 1200 600; do jobs+=("followup2/runs/table12_U$n|$z0|uniform|$n"); done
jobs+=("followup2/runs/table12_A|$z0|windows|$A" "followup2/runs/table12_B|$z0|windows|$B")
# 2: the shifts on the four marches
for k in 0 1 2 3 4 5 6 7 8; do
  jobs+=("followup2/runs/shift_k${k}_U2400|$(shifted $k)|uniform|2400" "followup2/runs/shift_k${k}_U1200|$(shifted $k)|uniform|1200")
  jobs+=("followup2/runs/shift_k${k}_A|$(shifted $k)|windows|$A" "followup2/runs/shift_k${k}_B|$(shifted $k)|windows|$B")
done
for job in "${jobs[@]}"; do
  while [ "$(jobs -rp | wc -l)" -ge 4 ]; do wait -n; done
  IFS='|' read name burn placement march <<< "$job"
  [ -f "$name/time.log" ] && continue
  if [ "$placement" = uniform ]; then
    ./run.sh "$name" study=sensitivity "burn=$burn" march_placement=uniform "steps=$march" "newton_tolerance=$TOL" > /dev/null &
  else
    ./run.sh "$name" study=sensitivity "burn=$burn" march_placement=windows "windows=$march" "newton_tolerance=$TOL" > /dev/null &
  fi
done
wait
echo followup2 runs done
