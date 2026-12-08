#!/bin/bash
# blend_rerun.sh STAGE: D.11(b) and C.10 for the blend again, on the binary named by PROGRAM (library e0c153d, the
# instants of the burn-aligned march placed by one sum at every design), into runs_f9dd5f1/. STAGE is
#   optimize   the optimizations on B and on D, and each march at the baseline
#   optima     each optimum on its own march (the agreement of the march inside the optimization with a march
#              begun at its optimum), B's optimum on D16 and on U9600, and B's cost of one solve
set -u
stage=$1
here=$(cd "$(dirname "$0")/.." && pwd)
cd "$here"
: "${PROGRAM:?PROGRAM names the binary}"
export PROGRAM
TOL=newton_tolerance=1e-14
R=burn_aligned/runs_f9dd5f1
z0=$(cat baseline_burn.txt)
D='[["dirk",4,60,"time",2395.6],["dirk",4,80,"start",0],["dirk",4,79,"stop",0],["dirk",4,80,"time",3595.6],["dirk",4,60,"time",5997.788]]'
B='[["bdf_blend",4,479,"time",2395.6],["bdf_blend",4,80,"start",0],["bdf_blend",4,79,"stop",0],["bdf_blend",4,80,"time",3595.6],["bdf_blend",4,480,"time",5997.788]]'
D16='[["dirk",4,960,"time",2395.6],["dirk",4,1280,"start",0],["dirk",4,1264,"stop",0],["dirk",4,1280,"time",3595.6],["dirk",4,960,"time",5997.788]]'
optimum() { python3 -c "
import json
r=[json.loads(l) for l in open('$R/opt_$1/satellite_dynamics.jsonl')]
b=[x for x in r if x.get('record')=='burn'][-1]; print('[['+','.join(repr(v) for v in b['burn'])+']]')"; }
aligned() { ./run.sh "$1" study=$2 "burn=$3" march_placement=burn "burn_windows=$4" "sensitivity_of=$5" $TOL > /dev/null; }
case $stage in
optimize)
  aligned $R/opt_B burn "$z0" "$B" work &
  aligned $R/opt_D burn "$z0" "$D" work &
  aligned $R/work_base_B sensitivity "$z0" "$B" work &
  aligned $R/work_base_D sensitivity "$z0" "$D" work &
  wait ;;
optima)
  zB=$(optimum B); zD=$(optimum D)
  echo "$zB" > $R/optimum_burn_B.txt; echo "$zD" > $R/optimum_burn_D.txt
  aligned $R/work_opt_B sensitivity "$zB" "$B" work &
  aligned $R/impulse_opt_B sensitivity "$zB" "$B" impulse &
  aligned $R/work_opt_D sensitivity "$zD" "$D" work &
  ./run.sh $R/ref_opt_B_U9600 study=sensitivity "burn=$zB" march_placement=uniform steps=9600 sensitivity_of=work \
    $TOL > /dev/null &
  wait
  aligned $R/ref_opt_B_D16 sensitivity "$zB" "$D16" work
  d=$R/timing_B
  mkdir -p $d
  python3 ../to_setup.py base.json $d/setup.txt study=burn "burn=$z0" march_placement=burn "burn_windows=$B" \
    design_iterations=1 $TOL > /dev/null
  echo "binary: $PROGRAM md5 $(md5sum "$PROGRAM" | cut -d' ' -f1)" > $d/provenance.txt
  python3 burn_aligned/burn_aligned_timing.py $d ;;
esac
echo "blend_rerun $stage done"
