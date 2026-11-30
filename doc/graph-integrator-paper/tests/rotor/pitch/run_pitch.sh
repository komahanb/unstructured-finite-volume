#!/bin/bash
# The step study of the blade-element rotor (uniform 2 cm blade, chord 12.1 cm), one chain of runs given as
# "name key=value ...": each run is the uniform blade's setup with its entries replaced.
S=/tmp/claude-1000/-home-komahan-git-Structural-Surrogate/20a15d70-2985-43d3-9d3d-3dfc78e1d110/scratchpad
R=$S/tests/rotor; BIN=${BIN:-$S/combined_B/physics/rotorcraft-dynamics/rotorcraft_dynamics}; BASE=$R/bet_uniform_0.02
for spec in "$@"; do
  set -- $spec; name=$1; shift; d=$R/pitch/$name; mkdir -p $d; cp $BASE/rotor_bodies.txt $d/
  python3 -I - $BASE/setup.txt $d/setup.txt "$@" <<'PYEOF'
import sys
src, dst, kv = sys.argv[1], sys.argv[2], {a.split('=', 1)[0]: a.split('=', 1)[1].replace('_', ' ') for a in sys.argv[3:]}
out, seen = [], set()
for l in open(src).read().splitlines():
    k = l.split('=')[0].strip()
    if k in kv: l = f'{k} = {kv[k]}'; seen.add(k)
    out.append(l)
out += [f'{k} = {v}' for k, v in kv.items() if k not in seen]
open(dst, 'w').write('\n'.join(out) + '\n')
PYEOF
  (cd $d && /usr/bin/time -f "%e" nice -n 5 $BIN setup.txt > run.log 2> time.log; echo "$name rc $? $(tail -1 time.log) s")
done
