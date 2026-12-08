#!/bin/bash
# run.sh NAME [name=value ...]: one run of satellite_dynamics in the directory NAME, from base.json
# with the overrides, its setup, log, records, time and provenance kept there. PROGRAM names another binary.
set -u
here=$(cd "$(dirname "$0")" && pwd)
name=$1; shift
program=${PROGRAM:-$here/../../../../physics/satellite-dynamics/satellite_dynamics}
mkdir -p "$here/$name" && cd "$here/$name"
python3 "$here/../to_setup.py" "$here/base.json" setup.txt "$@" > /dev/null
{
  echo "command: satellite_dynamics setup.txt"
  echo "overrides: $*"
  echo "commit: $(git -C "$here" rev-parse HEAD) (working tree of satellite_dynamics.f90 modified: $(git -C "$here" status --short ../../../../physics/satellite-dynamics/satellite_dynamics.f90 | wc -l))"
  echo "binary: $program md5 $(md5sum "$program" | cut -d' ' -f1) built $(date -r "$program" -Iseconds)"
  echo "machine: $(hostname) $(uname -sr) $(nproc) cores"
  echo "date: $(date -Iseconds)"
} > provenance.txt
start=$(date +%s.%N)
/usr/bin/time -f "cpu: user %U s, system %S s, max resident %M kB" -o cpu.log "$program" setup.txt > run.log 2>&1
status=$?
end=$(date +%s.%N)
echo "exit $status, $(echo "$end - $start" | bc) s" > time.log
cat time.log
