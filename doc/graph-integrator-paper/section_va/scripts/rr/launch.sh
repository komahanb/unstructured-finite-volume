#!/bin/bash
R=/tmp/claude-1000/s/366783975560/scratchpad/rr
run(){ cd $1 && /usr/bin/time -f "%e s %M kB" $R/bin/rotorcraft_dynamics setup.txt > log.txt 2> time.txt; echo "$(basename $1) exit $?" >> $R/done.txt; }
case $1 in
  rr1) run $R/rr1_d$2 ;;
  rr2) for n in $2; do run $R/rr2_${3}_$n; done ;;
esac
