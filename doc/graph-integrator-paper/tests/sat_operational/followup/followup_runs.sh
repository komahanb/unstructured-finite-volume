#!/bin/bash
# followup_runs.sh: the evaluations of the follow-up on flag 2 of the audit (README.md), study = sensitivity,
# four at a time, longest first. Every run prints W_nc, the work of the thrust and the rest of the supply.
# TOL=1e-14 SUF=_tight followup_runs.sh repeats items 3 and 4 at that Newton tolerance, in runs named with SUF.
set -u
cd "$(dirname "$0")/.."
TOL=${TOL:-1e-12}
SUF=${SUF:-}
A='[["dirk",4,40,2395.6],["dirk",4,5,3595.6],["dirk",4,40,5997.788]]'
B='[["bdf_blend",4,5,5997.788]]'
zA=$(cat optimum_burn.txt); zB=$(cat optimum_burn_bdfblend4.txt)
read F S L < <(python3 -c "import json;print(*json.loads('$zA')[0])")
jobs=()
# 3. the clamp: t_s shifted by k h/8, h = 5 s of the window about the perigee, dt fixed, on the reference
for k in 1 2 3 4 5 6 7 8; do
  s=$(python3 -c "print(repr($S + $k * 5.0 / 8))")
  jobs+=("followup/runs/kink_k${k}_U9600$SUF|[[$F,$s,$L]]|uniform|9600|$TOL")
done
# 2. the noise floor: the uniform sequence at the DIRK(4) optimum with Newton's tolerance 1e-14
[ -z "$SUF" ] && for n in 9600 4800 2400; do jobs+=("followup/runs/tight_zA_U$n|$zA|uniform|$n|1e-14"); done
# the reference at the optimum, k = 0, with the split of the work
jobs+=("followup/runs/kink_k0_U9600$SUF|$zA|uniform|9600|$TOL")
# 4. convergence: every window's step scaled by 8^(-j/5), j = 0..5
for j in 0 1 2 3 4 5; do
  w=$(python3 -c "f=8**(-$j/5);print('[[\"dirk\",4,%r,2395.6],[\"dirk\",4,%r,3595.6],[\"dirk\",4,%r,5997.788]]'%(40*f,5*f,40*f))")
  jobs+=("followup/runs/converge_j${j}$SUF|$zA|windows|$w|$TOL")
done
# 3. the clamp on the run grid
for k in 0 1 2 3 4 5 6 7 8; do
  s=$(python3 -c "print(repr($S + $k * 5.0 / 8))")
  jobs+=("followup/runs/kink_k${k}_A$SUF|[[$F,$s,$L]]|windows|$A|$TOL")
done
# 1. the scale at both optima on their run grids
[ -z "$SUF" ] && jobs+=("followup/runs/scale_zA_on_A|$zA|windows|$A|1e-12" "followup/runs/scale_zB_on_B|$zB|windows|$B|1e-12")
for job in "${jobs[@]}"; do
  while [ "$(jobs -rp | wc -l)" -ge 4 ]; do wait -n; done
  IFS='|' read name burn placement march tol <<< "$job"
  [ -f "$name/time.log" ] && continue
  if [ "$placement" = uniform ]; then
    ./run.sh "$name" study=sensitivity "burn=$burn" march_placement=uniform "steps=$march" "newton_tolerance=$tol" > /dev/null &
  else
    ./run.sh "$name" study=sensitivity "burn=$burn" march_placement=windows "windows=$march" "newton_tolerance=$tol" > /dev/null &
  fi
done
wait
echo followup runs done
