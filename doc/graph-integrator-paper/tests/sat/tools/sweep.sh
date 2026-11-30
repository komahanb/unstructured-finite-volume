#!/bin/bash
# The program's work over the burn's start at a thrust and a length: one flight a start, three at a time.
# usage: sweep.sh BIN DIR THRUST LENGTH N   (the setup is DIR/base.txt; the starts span 0 to duration - length)
BIN=$1; D=$2; A=$3; L=$4; N=$5
S=/tmp/claude-1000/-home-komahan-git-Structural-Surrogate/20a15d70-2985-43d3-9d3d-3dfc78e1d110/scratchpad
T=$(grep "^duration" $D/base.txt | awk '{print $3}')
for k in $(seq 0 $((N - 1))); do
  st=$(python3 -I -c "print(f'{$k * ($T - $L) / ($N - 1):.6f}')")
  mkdir -p $D/s_$k
  python3 -I $S/sat/mk_setup.py $D/base.txt $D/s_$k/setup.txt burn=${A}_${st}_${L}
  (cd $D/s_$k && $BIN setup.txt > run.log 2>&1) &
  if (( (k + 1) % 3 == 0 )); then wait; fi
done
wait
for k in $(seq 0 $((N - 1))); do
  python3 -I -c "
import json, sys
recs = [json.loads(l) for l in open('$D/s_$k/satellite_dynamics.jsonl')]
s = [r for r in recs if r['record'] == 'setup'][0]['burn']; b = [r for r in recs if r['record'] == 'balance'][0]
print(f\"{s[0][1]:.6f} {b['supplied']:.10f} {b['work']:.10f}\")
" 2>/dev/null || echo "$k failed"
done
