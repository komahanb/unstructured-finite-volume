#!/bin/bash
# The checks of page v43 at Omega_ref on the installed program (the closure of aa7592a, installed 2026-11-30
# 09:51:32 EST), each in its own directory under OUT, four at once:
#   r10       the listed settings (setups/r10.txt), whose ringing record is compared with service run
#             20261130-095149-f7b881's
#   r10h      twice the step (runs/b10h/setup.txt)
#   r10k      ten times the initial rates (runs/b10k/setup.txt)
#   r10_fine  65 span points (runs_fix/r10_fine/setup.txt)
# The full record is discarded at its source (a link to /dev/null); the ringing record is left for
# extract_natural_frequencies.py.
#   run_reference_speed_checks_v43.sh OUT [BIN]
set -u
here=$(cd "$(dirname "$0")" && pwd)
out=${1:?usage: run_reference_speed_checks_v43.sh OUT [BIN]}
bin=${2:-/home/komahan/rotor-service/programs/rotorcraft_dynamics}
mkdir -p -- "$out" || exit 1
one() {
  local name=$1 setup=$2
  local d="$out/$name"
  rm -rf -- "${d:?}" && mkdir -p -- "$d" && cd -- "$d" || return 1
  cp -- "$setup" setup.txt
  cp -- "$here/runs/b10/rotor_bodies.txt" .
  ln -s /dev/null rotorcraft_dynamics.jsonl
  /usr/bin/time -v -o time.txt "$bin" setup.txt > log.txt 2>&1
  local status=$?
  echo "$name exit $status $(grep -o 'Elapsed.*' time.txt)"
}
one r10 "$here/setups/r10.txt" &
one r10h "$here/runs/b10h/setup.txt" &
one r10k "$here/runs/b10k/setup.txt" &
one r10_fine "$here/runs_fix/r10_fine/setup.txt" &
wait
