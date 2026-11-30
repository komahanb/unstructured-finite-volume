"""Each step-study run's printed functions, by scenario: thrust, power, smooth maximum and peak of the failure index,
the shaft's mean torque if printed, and the time."""
import sys, os, re, glob
R = sys.argv[1]
def key(d):
    m = re.match(r'(\D+?)_?(\d+)$', os.path.basename(d)); return (m.group(1), int(m.group(2))) if m else (os.path.basename(d), 0)
for d in sorted(glob.glob(f'{R}/*/'), key=lambda p: key(p.rstrip('/'))):
    name = os.path.basename(d.rstrip('/')); log = f'{d}run.log'
    if not os.path.exists(log): continue
    t = open(f'{d}time.log').read().split()[-1] if os.path.exists(f'{d}time.log') else '?'
    vals = {}
    for l in open(log):
        for k, tag in (('thrust of', 'T'), ('power of', 'P'), ('smooth maximum of their failure', 'ks'), ('largest failure index', 'peak')):
            if k in l: vals.setdefault(tag, []).append(float(l.split()[-1]))
    err = [l.strip()[:120] for l in open(f'{d}time.log') if 'rror' in l][:1]
    s = '  '.join(f"{k} " + ' / '.join(f'{v:.6g}' for v in vs) for k, vs in vals.items())
    print(f'{name:16s} {t:>7s} s  {s}  {err[0] if err else ""}')
