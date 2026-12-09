#!/bin/bash
# rotation_runs.sh STAGE: the order of the spacecraft's march under each law of a body's norm, on the binary
# PROGRAM, through ../run.sh, into rotation/runs/. Newton's tolerance 1e-14, burn-aligned DIRK(4) with the counts of
# D (60, 80, 79, 80, 60) times 2^j.
#   gate1   the coast without the reaction wheels (one rigid body, no joint), j = 0..4, norm_law levels and
#           homogeneous
#   wheels  the coast with the reaction wheels, j = 0..4, levels and homogeneous, at Newton's tolerance TOL
#           (default 1e-14)
#   burn    the baseline burn with the wheels, j = 0..4, levels and homogeneous, at TOL (default 1e-14)
#   tol     the rigid coast at j = 3 under homogeneous at Newton's tolerances 1e-13 and 1e-15
#   parts   the coast with each wheel a rigid body on a revolute joint to the bus (bodies=parts), j = 0..4, levels
#           and homogeneous, at TOL (default 1e-20)
#   tight   gate1 at Newton's tolerance TOL (default 1e-20, below the rounding of the residual, so that Newton ends
#           at its rounding floor and the attitude's rows are resolved to their own digits), and j = 3 at 1e-22
set -u
stage=$1
here=$(cd "$(dirname "$0")" && pwd)
ops=$here/..
: "${PROGRAM:?PROGRAM names the binary}"
export PROGRAM
z0=$(cat $ops/baseline_burn.txt)
z00=$(python3 -c "import json;z=json.loads('$z0')[0];print(json.dumps([[1e-15,z[1],z[2]]]))")
windows() {  # factor
  python3 -c "
import json, sys
f = int(sys.argv[1])
c = [x * f for x in (60, 80, 79, 80, 60)]
print(json.dumps([['dirk', 4, c[0], 'time', 2395.6], ['dirk', 4, c[1], 'start', 0], ['dirk', 4, c[2], 'stop', 0],
                  ['dirk', 4, c[3], 'time', 3595.6], ['dirk', 4, c[4], 'time', 5997.788]]))
" "$1"
}
jobs=()
case $stage in
gate1)
  for law in levels homogeneous; do for j in 0 1 2 3 4; do
    jobs+=("rotation/runs/rigid_${law}_j$j|$z00|$(windows $((2**j)))|newton_tolerance=1e-14 norm_law=$law reaction_wheels=no")
  done; done ;;
wheels)
  T=${TOL:-1e-14}; sfx=${TOL:+_tol$TOL}
  for law in levels homogeneous; do for j in 0 1 2 3 4; do
    jobs+=("rotation/runs/wheels_${law}_j$j$sfx|$z00|$(windows $((2**j)))|newton_tolerance=$T norm_law=$law")
  done; done ;;
burn)
  T=${TOL:-1e-14}; sfx=${TOL:+_tol$TOL}
  for law in levels homogeneous; do for j in 0 1 2 3 4; do
    jobs+=("rotation/runs/burn_${law}_j$j$sfx|$z0|$(windows $((2**j)))|newton_tolerance=$T norm_law=$law")
  done; done ;;
tol)
  for tol in 1e-13 1e-15; do
    jobs+=("rotation/runs/rigid_homogeneous_j3_tol$tol|$z00|$(windows 8)|newton_tolerance=$tol norm_law=homogeneous reaction_wheels=no")
  done ;;
parts)
  T=${TOL:-1e-20}
  for law in levels homogeneous; do for j in 0 1 2 3 4; do
    jobs+=("rotation/runs/parts_${law}_j${j}_tol$T|$z00|$(windows $((2**j)))|newton_tolerance=$T norm_law=$law bodies=parts")
  done; done ;;
tight)
  T=${TOL:-1e-20}
  for law in levels homogeneous; do for j in 0 1 2 3 4; do
    jobs+=("rotation/runs/rigid_${law}_j${j}_tol$T|$z00|$(windows $((2**j)))|newton_tolerance=$T norm_law=$law reaction_wheels=no")
  done; done
  jobs+=("rotation/runs/rigid_homogeneous_j3_tol1e-22|$z00|$(windows 8)|newton_tolerance=1e-22 norm_law=homogeneous reaction_wheels=no") ;;
esac
for job in "${jobs[@]}"; do
  while [ "$(jobs -rp | wc -l)" -ge 4 ]; do wait -n; done
  IFS='|' read name burn march extra <<< "$job"
  "$ops/run.sh" "$name" study=sensitivity "burn=$burn" march_placement=burn "burn_windows=$march" sensitivity_of=work \
    $extra > /dev/null &
done
wait
echo "rotation $stage runs done"
