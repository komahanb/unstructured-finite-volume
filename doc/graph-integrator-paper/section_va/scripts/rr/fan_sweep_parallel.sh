#!/bin/bash
# fan_sweep_parallel.sh <dir> "<strip entries, newline separated>" [jobs] : one hover march per speed, in vacuo with gravity, modes of the assembly at its last block
R=/tmp/claude-1000/s/366783975560/scratchpad/runs; S=/tmp/claude-1000/s/366783975560/scratchpad/mesh
out=$1; strips=$2; jobs=${3:-4}
one() {
  ratio=$1; d=$out/r$ratio; mkdir -p $d; cp $S/d2b2d2/rotor_bodies.txt $d/
  speed=$(python3 -c "print(round(109.12*$ratio,6))")
  grep -v -E "^(collective|longitudinal|lateral|study|intervals|thickness|chord)" $S/d2b2d2/setup.txt > $d/setup.txt
  printf "%s\n" "$strips" "hover = yes" "collective = no" "longitudinal = no" "lateral = no" "study = physics" "modes = yes" "speed = $speed" "intervals = bdf 2 1 96" >> $d/setup.txt
  (cd $d && GFORTRAN_UNBUFFERED_PRECONNECTED=y /usr/bin/time -v /tmp/claude-1000/s/366783975560/scratchpad/rr/bin/rotorcraft_dynamics setup.txt > log.txt 2> time.txt; echo exit $? >> time.txt)
  echo "ratio $ratio $(grep -E 'exit|Elapsed' $d/time.txt | tr '\n' ' ')"
}
export -f one; export out strips R S
printf "%s\n" 1.0 0.1 0.2 0.3 0.4 0.5 0.6 0.7 0.8 0.9 1.1 1.2 | xargs -P $jobs -I{} bash -c 'one {}'
