#!/bin/bash
# audit_runs.sh: the runs of the audit of the two optimizations (README of audit/dirk4, audit/bdfblend4,
# audit/comparison), study = sensitivity on four marches, four at a time
set -u
here=$(cd "$(dirname "$0")/.." && pwd)
cd "$here"
A='[["dirk",4,40,2395.6],["dirk",4,5,3595.6],["dirk",4,40,5997.788]]'
A2='[["dirk",4,20,2395.6],["dirk",4,2.5,3595.6],["dirk",4,20,5997.788]]'
B='[["bdf_blend",4,5,5997.788]]'
B2='[["bdf_blend",4,2.49908,5997.788]]'
z0=$(cat baseline_burn.txt); zA=$(cat optimum_burn.txt); zB=$(cat optimum_burn_bdfblend4.txt)
jobs=()
# item 4 and 7: each optimum on each march
for z in zA zB; do for m in A A2 B B2; do
  jobs+=("audit/comparison/runs/${z}_on_${m}|${!z}|${!m}|work"); done; done
# item 3: the impulse's derivatives by the adjoint and the tangent, at the start and at each optimum
jobs+=("audit/dirk4/runs/impulse_at_start|$z0|$A|impulse" "audit/dirk4/runs/impulse_at_optimum|$zA|$A|impulse")
jobs+=("audit/bdfblend4/runs/impulse_at_start|$z0|$B|impulse" "audit/bdfblend4/runs/impulse_at_optimum|$zB|$B|impulse")
jobs+=("audit/bdfblend4/runs/work_at_start|$z0|$B|work")
# item 3: central differences, relative steps of F_b and of 100 s for t_s and dt
for spec in "audit/dirk4/runs/cd_optimum|zA|A" "audit/bdfblend4/runs/cd_start|z0|B" "audit/bdfblend4/runs/cd_optimum|zB|B"; do
  IFS='|' read prefix z m <<< "$spec"
  read F S L < <(python3 -c "import json;print(*json.loads('${!z}')[0])")
  for h in 1e-3 1e-4 1e-5; do for o in 1 -1; do
    sign=$([ $o = 1 ] && echo plus || echo minus)
    jobs+=("${prefix}_thrust_${h}_${sign}|[[$(python3 -c "print(repr($F+$o*$h*$F))"),$S,$L]]|${!m}|work")
    jobs+=("${prefix}_start_${h}_${sign}|[[$F,$(python3 -c "print(repr($S+$o*$h*100))"),$L]]|${!m}|work")
    jobs+=("${prefix}_duration_${h}_${sign}|[[$F,$S,$(python3 -c "print(repr($L+$o*$h*100))")]]|${!m}|work")
  done; done
done
for job in "${jobs[@]}"; do
  while [ "$(jobs -rp | wc -l)" -ge 4 ]; do wait -n; done
  IFS='|' read name burn windows of <<< "$job"
  ./run.sh "$name" study=sensitivity "burn=$burn" march_placement=windows "windows=$windows" "sensitivity_of=$of" > /dev/null &
done
wait
echo audit runs done
