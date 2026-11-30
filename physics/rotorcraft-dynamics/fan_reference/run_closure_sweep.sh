#!/bin/bash
# one benchmark speed on the patched program (the section's moments turned by its twist), in its own directory:
#   run_closure_sweep.sh NN    (NN = 01 .. 12 but 10, the service's setup setups/rNN.txt)
# The volume is nearly full, so the full record is discarded at its source (a link to /dev/null), the ringing
# record and the log are compressed as soon as the run ends, and a run whose expected ringing record would
# leave less than FLOOR_MB free is skipped. Expected sizes are those of the installed program's records of the
# same setups (rotor-service runs of 2026-11-30, 00:46-01:47), in KiB.
F=/tmp/claude-1000/-home-komahan-git-Structural-Surrogate/20a15d70-2985-43d3-9d3d-3dfc78e1d110/scratchpad/fan
BIN=/tmp/claude-1000/-home-komahan-git-Structural-Surrogate/20a15d70-2985-43d3-9d3d-3dfc78e1d110/scratchpad/fix_root/physics/rotorcraft-dynamics/rotorcraft_dynamics
FLOOR_MB=40
declare -A EXPECT=([01]=38679 [02]=19354 [03]=12915 [04]=9690 [05]=7756 [06]=6463 [07]=11063 [08]=9690 [09]=8624 [11]=7049 [12]=6464)
case "$1" in
  10) echo "r10 refused: it is the finished closure run at the reference speed"; exit 2 ;;
  01|02|03|04|05|06|07|08|09|11|12) ;;
  *) echo "usage: run_closure_sweep.sh NN (01..12 but 10)"; exit 2 ;;
esac
avail=$(df --output=avail -k / | tail -1)
need=$(( ${EXPECT[$1]} * 11 / 10 + FLOOR_MB * 1024 ))
if (( avail < need )); then
  echo "r$1 skipped: $(( avail / 1024 )) MB free, its ringing record needs about $(( ${EXPECT[$1]} / 1024 )) MB above the ${FLOOR_MB} MB floor"
  exit 3
fi
D="$F/runs_fix/r$1"
rm -rf -- "${D:?}" && mkdir -p -- "$D" && cd -- "$D" || exit 1
cp "$F/setups/r$1.txt" setup.txt
cp "$F/runs/b10/rotor_bodies.txt" .
ln -s /dev/null rotorcraft_dynamics.jsonl
/usr/bin/time -v -o time.txt "$BIN" setup.txt > log.txt 2>&1
status=$?
gzip -6 -f log.txt
[ -f rotorcraft_ringing.jsonl ] && gzip -6 -f rotorcraft_ringing.jsonl
echo "r$1 exit $status $(grep -o 'Elapsed.*' time.txt) ringing.gz $(stat -c %s rotorcraft_ringing.jsonl.gz 2>/dev/null || echo none) free $(( $(df --output=avail -k / | tail -1) / 1024 )) MB"
exit $status
