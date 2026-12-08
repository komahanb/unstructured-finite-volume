#!/bin/bash
# final_march.sh <dir> <thickness csv in m> <chord csv in m> : the three maneuvers under BEMT at a design, study = physics
R=/tmp/claude-1000/s/366783975560/scratchpad/runs
d=$1; mkdir -p $d; cp $R/bemt_pitch3/rotor_bodies.txt $d/
grep -v -E "^(thickness|chord|study|ks_bound)" $R/bemt_pitch3/setup.txt > $d/setup.txt
printf "%s\n" "thickness = $2" "chord = $3" "study = physics" "ks_bound = 0.5" >> $d/setup.txt
cd $d && GFORTRAN_UNBUFFERED_PRECONNECTED=y /usr/bin/time -v $R/rotorcraft_dynamics.fractional_intervals setup.txt > log.txt 2> time.txt; echo exit $? >> time.txt
