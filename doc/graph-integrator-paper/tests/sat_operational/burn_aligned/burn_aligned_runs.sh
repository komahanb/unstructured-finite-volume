#!/bin/bash
# burn_aligned_runs.sh STAGE: the runs of the burn-aligned march (README.md), at Newton's tolerance 1e-14,
# on the binary named by PROGRAM, four at a time. STAGE is one of
#   smoke       the baseline burn on the burn-aligned DIRK(4) march, W and I with their derivatives
#   baseline    C.7 the shifts of t_s, C.8 the counts scaled by 2^j, C.9 the derivatives at the baseline,
#               D.11 the two optimizations
#   optima      C.9 the derivatives at each optimum, C.10 the references at each optimum
#   coast       C.8 the coast-only flight, no thrust, on the counts of D times 2^j
#   coast_rigid C.8 the coast-only flight without the reaction wheels
#   index_one   C.8 again, each body's norm by D^2 c alone (norm_law=acceleration), the burn and both coasts
#   a4          A.4 the baseline's shortfall by its parts: the baseline and the flight without a burn, U9600 and D
#   timing      D.11 the cost of one forward and one adjoint solve, one process at a time
# The marches: D, DIRK(4) on the windows of burn_windows, whose middle three end at the burn's start and stop;
# B, a DIRK(4) start, then the BDF(4)/BDF(5) blend, on windows of about 5 s throughout. The counts are those at
# the baseline burn, kept at every design, so that the instants move with t_s and dt.
set -u
stage=$1
here=$(cd "$(dirname "$0")/.." && pwd)
cd "$here"
: "${PROGRAM:?PROGRAM names the binary}"
export PROGRAM
TOL=newton_tolerance=1e-14
z0=$(cat baseline_burn.txt)
# the windows: a count of equal steps each, the ends a time or the burn's start or stop
windows() {  # scheme coast_count near_count burn_count near_count coast_count factor
  python3 -c "
import json, sys
s, f = sys.argv[1], int(sys.argv[7])
c = [int(x) * f for x in sys.argv[2:7]]
print(json.dumps([[s if s == 'dirk' else s, 4, c[0], 'time', 2395.6], [s, 4, c[1], 'start', 0],
                  [s, 4, c[2], 'stop', 0], [s, 4, c[3], 'time', 3595.6], [s, 4, c[4], 'time', 5997.788]]))
" "$@"
}
D=$(windows dirk 60 80 79 80 60 1)
B=$(windows bdf_blend 479 80 79 80 480 1)
jobs=()
cd_jobs() {  # prefix burn march: central differences, relative steps of F_b and of 100 s for t_s and dt
  read F S L < <(python3 -c "import json;print(*json.loads('$2')[0])")
  for h in 1e-3 1e-4 1e-5; do for o in 1 -1; do
    sign=$([ $o = 1 ] && echo plus || echo minus)
    jobs+=("$1_thrust_${h}_${sign}|[[$(python3 -c "print(repr($F+$o*$h*$F))"),$S,$L]]|$3|sensitivity|work")
    jobs+=("$1_start_${h}_${sign}|[[$F,$(python3 -c "print(repr($S+$o*$h*100))"),$L]]|$3|sensitivity|work")
    jobs+=("$1_duration_${h}_${sign}|[[$F,$S,$(python3 -c "print(repr($L+$o*$h*100))")]]|$3|sensitivity|work")
  done; done
}
case $stage in
smoke)
  jobs+=("burn_aligned/runs/smoke_D|$z0|$D|sensitivity|work") ;;
baseline)
  jobs+=("burn_aligned/runs/opt_D|$z0|$D|burn|work" "burn_aligned/runs/opt_B|$z0|$B|burn|work")
  # C.9 at the baseline: W and I with their derivatives, and central differences
  for m in D B; do
    jobs+=("burn_aligned/runs/work_base_$m|$z0|${!m}|sensitivity|work")
    jobs+=("burn_aligned/runs/impulse_base_$m|$z0|${!m}|sensitivity|impulse")
  done
  # C.8: the counts of D scaled by 2^j
  for j in 1 2 3 4; do
    jobs+=("burn_aligned/runs/converge_j${j}_D|$z0|$(windows dirk 60 80 79 80 60 $((2**j)))|sensitivity|work"); done
  # C.7: t_s shifted by k h/8 = k 0.625 s, dt fixed, the burns of the second follow-up
  for k in 1 2 3 4 5 6 7 8; do
    burn=$(grep '^burn = ' followup2/runs/shift_k${k}_U9600/setup.txt | python3 -c "import sys;print('[['+','.join(sys.stdin.read().split()[2:])+']]')")
    jobs+=("burn_aligned/runs/shift_k${k}_D|$burn|$D|sensitivity|work"); done
  # the reference at the baseline on this binary, to compare with the second follow-up's
  jobs+=("burn_aligned/runs/ref_base_U9600|$z0|uniform|sensitivity|work")
  cd_jobs burn_aligned/runs/cd_base_D "$z0" "$D"
  cd_jobs burn_aligned/runs/cd_base_B "$z0" "$B" ;;
optima)
  for m in D B; do
    z=$(cat burn_aligned/optimum_burn_$m.txt)
    jobs+=("burn_aligned/runs/work_opt_$m|$z|${!m}|sensitivity|work")
    jobs+=("burn_aligned/runs/impulse_opt_$m|$z|${!m}|sensitivity|impulse")
    jobs+=("burn_aligned/runs/ref_opt_${m}_U9600|$z|uniform|sensitivity|work")
    jobs+=("burn_aligned/runs/ref_opt_${m}_D16|$z|$(windows dirk 60 80 79 80 60 16)|sensitivity|work")
    cd_jobs burn_aligned/runs/cd_opt_$m "$z" "${!m}"
  done
  jobs+=("burn_aligned/runs/ref_base_D16|$z0|$(windows dirk 60 80 79 80 60 16)|sensitivity|work") ;;
coast)
  # C.8 the coast-only flight: a thrust of 1e-15 N (the study scales by a positive thrust; its work is about
  # 2e-9 J), the burn-aligned counts of D times 2^j, j = 0..4
  z00=$(python3 -c "import json;z=json.loads('$z0')[0];print(json.dumps([[1e-15,z[1],z[2]]]))")
  for j in 0 1 2 3 4; do
    jobs+=("burn_aligned/runs/coast_j${j}_D|$z00|$(windows dirk 60 80 79 80 60 $((2**j)))|sensitivity|work"); done ;;
coast_rigid)
  # C.8 the coast-only flight without the reaction wheels, one rigid body and no joints, as coast
  z00=$(python3 -c "import json;z=json.loads('$z0')[0];print(json.dumps([[1e-15,z[1],z[2]]]))")
  for j in 0 1 2 3 4; do
    jobs+=("burn_aligned/runs/coast_rigid_j${j}_D|$z00|$(windows dirk 60 80 79 80 60 $((2**j)))|sensitivity|work|reaction_wheels=no")
  done ;;
index_one)
  # C.8 with each body's norm by its law of index one, D^2 c alone (norm_law=acceleration), into runs_index_one/:
  # the baseline burn on D times 2^j, the coast-only flight, and the coast-only flight without the reaction wheels
  z00=$(python3 -c "import json;z=json.loads('$z0')[0];print(json.dumps([[1e-15,z[1],z[2]]]))")
  for j in 0 1 2 3 4; do
    w=$(windows dirk 60 80 79 80 60 $((2**j)))
    jobs+=("burn_aligned/runs_index_one/converge_j${j}_D|$z0|$w|sensitivity|work|norm_law=acceleration")
    jobs+=("burn_aligned/runs_index_one/coast_j${j}_D|$z00|$w|sensitivity|work|norm_law=acceleration")
    jobs+=("burn_aligned/runs_index_one/coast_rigid_j${j}_D|$z00|$w|sensitivity|work|norm_law=acceleration reaction_wheels=no")
  done ;;
a4)
  # A.4 the baseline's shortfall by its parts, into runs_a4/: the baseline and the flight without a burn (a thrust
  # of 1e-15 N at the baseline's start and length), on U9600 and on D
  z00=$(python3 -c "import json;z=json.loads('$z0')[0];print(json.dumps([[1e-15,z[1],z[2]]]))")
  jobs+=("burn_aligned/runs_a4/base_U9600|$z0|uniform|sensitivity|work")
  jobs+=("burn_aligned/runs_a4/coast_U9600|$z00|uniform|sensitivity|work")
  jobs+=("burn_aligned/runs_a4/base_D|$z0|$D|sensitivity|work")
  jobs+=("burn_aligned/runs_a4/coast_D|$z00|$D|sensitivity|work") ;;
timing)
  # D.11 the cost of one forward and one adjoint solve: the burn's study, one design iterate, one process at a
  # time on the otherwise idle machine
  for m in D B; do
    d=burn_aligned/runs/timing_$m
    mkdir -p $d
    python3 ../to_setup.py base.json $d/setup.txt study=burn "burn=$z0" march_placement=burn "burn_windows=${!m}" \
      design_iterations=1 $TOL > /dev/null
    echo "binary: $PROGRAM md5 $(md5sum "$PROGRAM" | cut -d' ' -f1)" > $d/provenance.txt
    python3 burn_aligned/burn_aligned_timing.py $d
  done ;;
esac
for job in "${jobs[@]}"; do
  while [ "$(jobs -rp | wc -l)" -ge 4 ]; do wait -n; done
  IFS='|' read name burn march study of extra <<< "$job"
  if [ "$march" = uniform ]; then
    ./run.sh "$name" study=$study "burn=$burn" march_placement=uniform steps=9600 \
      "sensitivity_of=$of" $TOL $extra > /dev/null &
  else
    ./run.sh "$name" study=$study "burn=$burn" march_placement=burn "burn_windows=$march" "sensitivity_of=$of" \
      $TOL $extra > /dev/null &
  fi
done
wait
echo "burn_aligned $stage runs done"
