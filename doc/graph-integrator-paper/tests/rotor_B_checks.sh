#!/bin/bash
# The rotor program against snapshot B: the blade-element evaluation, the capped design run and the
# 0.05 kg/W optimum, each in its own directory beside the earlier run it repeats.
S=/tmp/claude-1000/-home-komahan-git-Structural-Surrogate/20a15d70-2985-43d3-9d3d-3dfc78e1d110/scratchpad
BIN=$S/combined_B/physics/rotorcraft-dynamics/rotorcraft_dynamics; R=$S/tests/rotor
for c in bet_combined aero_cap3 aero_rate_0.05; do
  d=$R/B_$c; mkdir -p $d && cp $R/$c/setup.txt $R/$c/rotor_bodies.txt $d/
  (cd $d && /usr/bin/time -f "%e s" nice -n 5 $BIN setup.txt > run.log 2> time.log; echo "$c rc $? $(tail -1 time.log) iterates $(grep -c '^design iteration' run.log)")
done
