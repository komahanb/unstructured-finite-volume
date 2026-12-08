#!/bin/bash
# sat_runs.sh STAGE: the spacecraft's reruns R2, R3, R4, R6 and the times of Table 12, on the binary PROGRAM at
# Newton's tolerance 1e-14, through ../sat_operational/run.sh (base.json and the overrides), into review_reruns/.
#   reconcile  the baseline on burn-aligned DIRK(4) (D), against runs_a4/base_D of the binary b47b8885
#   r2         central differences of W_nc in t_s on D at the baseline, steps of 1e-6 to 1e1 s
#   r3         the baseline on U9600, then the thrust at which W_nc = E_gain = 0 by Newton's step in F_b from it
#   r6         the optimization of variable-step DIRK(4) on fixed instants (10_opt_windows_dirk40_dirk5), and the
#              baseline on the same instants
#   r6_after   the optimum of r6 on U9600 (W_nc, R4 at the optimum)
#   table12    each march of Table 12 at the baseline, one at a time, with the processor time (run_timed.sh)
set -u
stage=$1
here=$(cd "$(dirname "$0")" && pwd)
ops=$here/../sat_operational
: "${PROGRAM:?PROGRAM names the binary}"
export PROGRAM
TOL=newton_tolerance=1e-14
z0=$(cat $ops/baseline_burn.txt)
D='[["dirk",4,60,"time",2395.6],["dirk",4,80,"start",0],["dirk",4,79,"stop",0],["dirk",4,80,"time",3595.6],["dirk",4,60,"time",5997.788]]'
B='[["bdf_blend",4,479,"time",2395.6],["bdf_blend",4,80,"start",0],["bdf_blend",4,79,"stop",0],["bdf_blend",4,80,"time",3595.6],["bdf_blend",4,480,"time",5997.788]]'
WINDOWS='dirk 4 40 2395.6, dirk 4 5 3595.6, dirk 4 40 5997.788'
run() { "$ops/${RUNNER:-run.sh}" "../review_reruns/$1" "${@:2}" > /dev/null; }
burn_with() {  # burn index value: the baseline burn with one entry replaced
  python3 -c "import json,sys;z=json.loads('$z0');z[0][int(sys.argv[1])]=float(sys.argv[2]);print(json.dumps(z))" "$1" "$2"
}
case $stage in
reconcile)
  run r0/base_D study=sensitivity "burn=$z0" march_placement=burn "burn_windows=$D" sensitivity_of=work $TOL ;;
r2)
  ts=$(python3 -c "import json;print(repr(json.loads('$z0')[0][1]))")
  n=0
  for h in 1e-6 1e-5 1e-4 1e-3 1e-2 1e-1 1e0 1e1; do
    for o in plus minus; do
      v=$(python3 -c "print(repr($ts + (1 if '$o' == 'plus' else -1) * $h))")
      run r2/cd_start_${h}_$o study=sensitivity "burn=$(burn_with 1 $v)" march_placement=burn "burn_windows=$D" \
        sensitivity_of=work $TOL &
      n=$((n + 1)); [ $((n % 4)) -eq 0 ] && wait
    done
  done
  wait ;;
r3)
  run r3/base_U9600 study=sensitivity "burn=$z0" march_placement=uniform steps=9600 sensitivity_of=work $TOL
  F1=$(python3 - "$here/r3/base_U9600" <<'PY'
import json, sys, gzip, os
p = sys.argv[1] + '/satellite_dynamics.jsonl'
r = [json.loads(l) for l in open(p) if '"sensitivity"' in l][-1]
W, dW = r['work'], r['work_reverse'][0]
print(repr(r['burn'][0] - W / dW))
PY
)
  echo "$F1" > $here/r3/newton_thrust.txt
  run r3/F1_U9600 study=sensitivity "burn=$(burn_with 0 $F1)" march_placement=uniform steps=9600 sensitivity_of=work $TOL ;;
r6)
  run r6/opt study=burn "burn=$z0" march_placement=windows "windows=$WINDOWS" design_iterations=100 design_tolerance=1e-8 \
    $TOL &
  run r6/base_windows study=sensitivity "burn=$z0" march_placement=windows "windows=$WINDOWS" sensitivity_of=work $TOL &
  wait ;;
r6_after)
  zo=$(python3 -c "
import json
r=[json.loads(l) for l in open('$here/r6/opt/satellite_dynamics.jsonl') if '\"burn\"' in l]
b=[x for x in r if x.get('record')=='burn'][-1]; print('[['+','.join(repr(v) for v in b['burn'])+']]')")
  echo "$zo" > $here/r6/optimum_burn.txt
  run r6/opt_U9600 study=sensitivity "burn=$zo" march_placement=uniform steps=9600 sensitivity_of=work $TOL ;;
table12)
  RUNNER=run_timed.sh   # the wall time and, in cpu.log, the processor time
  for s in 600 1200 2400 4800 9600; do
    run t12/uniform_$s study=sensitivity "burn=$z0" march_placement=uniform steps=$s sensitivity_of=work $TOL
  done
  run t12/windows_dirk40_dirk5 study=sensitivity "burn=$z0" march_placement=windows "windows=$WINDOWS" sensitivity_of=work $TOL
  run t12/windows_bdfblend4_5 study=sensitivity "burn=$z0" march_placement=windows "windows=bdf_blend 4 5 5997.788" \
    sensitivity_of=work $TOL
  run t12/burn_aligned_D study=sensitivity "burn=$z0" march_placement=burn "burn_windows=$D" sensitivity_of=work $TOL
  run t12/burn_aligned_B study=sensitivity "burn=$z0" march_placement=burn "burn_windows=$B" sensitivity_of=work $TOL ;;
esac
echo "sat_runs $stage done"
