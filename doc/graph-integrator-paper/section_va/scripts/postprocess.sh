#!/bin/bash
# postprocess.sh <tag> : the latest design iterate of opt_d -> march_<tag>, fan_<tag>, fields_<tag>.png, fan_<tag>.png, numbers
R=/tmp/claude-1000/s/366783975560/scratchpad/runs; tag=$1
read D C < <(python3 -I - $R/opt_d/log.txt <<'PY'
import sys
l=[x for x in open(sys.argv[1]) if x.startswith('design iteration ')][-1]
s=[float(x) for x in l.split('s =',1)[1].split('mu =')[0].split()]
print(','.join(repr(x) for x in s[:8]), ','.join(repr(x) for x in s[8:16]))
PY
)
echo "d = $D"; echo "c = $C"
$R/final_march.sh $R/march_$tag $D $C &
$R/fan_sweep_parallel.sh $R/fan_$tag "$(printf 'thickness = %s\nchord = %s' $D $C)" 2 > $R/fan_$tag.txt &
wait
cd $R
python3 -I draw_fields.py $R/fields_$tag.png longitudinal $R/march_initial/rotorcraft_dynamics.jsonl $R/march_$tag/rotorcraft_dynamics.jsonl 0.02 $D 0.121 $C
python3 -I draw_fan.py $R/fan_$tag.png $R/fan_initial $R/fan_$tag
python3 -I - "$D" "$C" "$tag" <<'PY'
import json, sys, importlib.util
R='/tmp/claude-1000/s/366783975560/scratchpad/runs'
D=[float(x) for x in sys.argv[1].split(',')]; C=[float(x) for x in sys.argv[2].split(',')]; tag=sys.argv[3]
for l in open(f'{R}/march_{tag}/rotorcraft_dynamics.jsonl'):
    r=json.loads(l)
    if r['record']=='functions':
        print(r['scenario'][:5], 'ks %.6f'%r['ks'], 'peak %.6f'%r['peak'], 'least thrust %.1f'%min(r['thrust']), 'thrust', ['%.1f'%t for t in r['thrust']], 'power kW %.1f'%(sum(r['power'])/1e3), 'J %.6f'%r['mass'])
spec=importlib.util.spec_from_file_location('f',R+'/draw_fields.py'); f=importlib.util.module_from_spec(spec); spec.loader.exec_module(f)
f0,s0=f.records(f'{R}/march_initial/rotorcraft_dynamics.jsonl','longitudinal'); f1,s1=f.records(f'{R}/march_{tag}/rotorcraft_dynamics.jsonl','longitudinal')
w=[];p=[]
for b in sorted(f0,key=float):
    e0=f.envelopes(f0[b],s0[b],[0.02],[0.121]); e1=f.envelopes(f1[b],s1[b],D,C)
    w.append((e0['flap'][1][-1],e1['flap'][1][-1])); p.append((e0['twist'][1][-1],e1['twist'][1][-1]))
print('tip w initial %.1f..%.1f optimized %.1f..%.1f mm'%(min(a for a,_ in w),max(a for a,_ in w),min(b for _,b in w),max(b for _,b in w)))
print('tip twist initial %.3f..%.3f optimized %.3f..%.3f deg'%(min(a for a,_ in p),max(a for a,_ in p),min(b for _,b in p),max(b for _,b in p)))
spec=importlib.util.spec_from_file_location('df',R+'/draw_fan.py'); df=importlib.util.module_from_spec(spec); spec.loader.exec_module(df)
b=df.branches(f'{R}/fan_{tag}'); at={k:dict(v).get(1.0) for k,v in b.items()}
print('fan', '  '.join(f'{k[0]}{k[1]} {v:.4f}' for k,v in sorted(at.items(), key=lambda kv: kv[1] or 99) if v and v<17))
PY
