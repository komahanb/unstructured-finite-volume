#!/bin/bash
# march_setups.sh tag log.txt : rr2_<tag>_{36,114,360}/setup.txt, study physics at the design of log.txt, ks_bound 0.5
R=/tmp/claude-1000/s/366783975560/scratchpad/rr; tag=$1
read D C < <(python3 -I $R/design_of.py $2)
for n in 36 114 360; do
  d=$R/rr2_${tag}_$n; mkdir -p $d; cp $R/rotor_bodies.txt $d/
  grep -v -E "^(thickness|chord|intervals|study|ks_bound|ks_weight) *=" $R/rr2_cur_36/setup.txt > $d/setup.txt
  printf 'thickness = %s\nchord = %s\nintervals = dirk 2 0.3333333333333333 %s, bdf 2 0.3333333333333333 %s, dirk 2 0.3333333333333333 %s\nstudy = physics\nks_bound = 0.5\n' $D $C $n $n $n >> $d/setup.txt
done
echo "d = $D"; echo "c = $C"
