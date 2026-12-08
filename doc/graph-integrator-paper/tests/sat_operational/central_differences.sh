#!/bin/bash
# central_differences.sh PREFIX F_b t_s dt [name=value ...]: the central differences of W_nc along the
# peak thrust, the start and the duration at the burn (F_b, t_s, dt), for each step of the sweep, each
# W_nc from study = sensitivity on the march the overrides state, as the T and A derivatives are. Runs
# PREFIX_<variable>_<step>_{plus,minus}, four at a time.
set -u
here=$(cd "$(dirname "$0")" && pwd)
prefix=$1; F=$2; s=$3; l=$4; shift 4
extra=("$@")
jobs=()
for h in 1e-1 1e-2 1e-3 1e-4 1e-5; do
  # relative steps: F_b by h F_b, t_s and dt by h * 100 s
  dF=$(python3 -c "print($h*$F)"); dS=$(python3 -c "print($h*100)")
  for sign in plus minus; do
    o=$([ $sign = plus ] && echo 1 || echo -1)
    jobs+=("${prefix}_thrust_${h}_${sign} burn=[[$(python3 -c "print(repr($F+$o*$dF))"),$s,$l]]")
    jobs+=("${prefix}_start_${h}_${sign} burn=[[$F,$(python3 -c "print(repr($s+$o*$dS))"),$l]]")
    jobs+=("${prefix}_duration_${h}_${sign} burn=[[$F,$s,$(python3 -c "print(repr($l+$o*$dS))")]]")
  done
done
for job in "${jobs[@]}"; do
  while [ "$(jobs -rp | wc -l)" -ge "${PARALLEL:-4}" ]; do wait -n; done
  set -- $job "${extra[@]}"
  "$here/run.sh" "$1" study=sensitivity "${@:2}" &
done
wait
