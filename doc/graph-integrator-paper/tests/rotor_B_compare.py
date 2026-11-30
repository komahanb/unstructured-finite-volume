"""The rotor program against snapshot B beside the earlier binary: for each record kind the two runs share,
the largest relative difference over every numeric value of its last record, and the design iterates' lines."""
import sys, json, re
R = sys.argv[1]
def leaves(x, out):
    if isinstance(x, bool): return out
    if isinstance(x, (int, float)): out.append(float(x))
    elif isinstance(x, list):
        for y in x: leaves(y, out)
    elif isinstance(x, dict):
        for k in sorted(x): leaves(x[k], out)
    return out
def last_by_kind(p):
    d = {}
    for l in open(p):
        r = json.loads(l); d[r.get('record')] = r
    return d
for c in ('bet_combined', 'aero_cap3', 'aero_rate_0.05'):
    a, b = last_by_kind(f'{R}/{c}/rotorcraft_dynamics.jsonl'), last_by_kind(f'{R}/B_{c}/rotorcraft_dynamics.jsonl')
    print(f'== {c}')
    for k in sorted(set(a) & set(b), key=str):
        x, y = leaves(a[k], []), leaves(b[k], [])
        if len(x) != len(y): print(f'   {k}: {len(x)} against {len(y)} values'); continue
        rel = max((abs(u - v) / max(abs(u), 1e-300) for u, v in zip(x, y) if u != v), default=0.0)
        print(f'   {k}: {len(x)} values, largest relative difference {rel:.1e}')
    la = [re.sub(r'\s+', ' ', l.strip()) for l in open(f'{R}/{c}/run.log') if l.startswith('design iteration')]
    lb = [re.sub(r'\s+', ' ', l.strip()) for l in open(f'{R}/B_{c}/run.log') if l.startswith('design iteration')]
    same = sum(u == v for u, v in zip(la, lb))
    if la or lb: print(f'   design iterates: {len(la)} against {len(lb)}, identical lines {same}')
    for m in ('thrust of', 'power of', 'mass over', 'smooth maximum', 'largest failure'):
        va = [l.split()[-1] for l in open(f'{R}/{c}/run.log') if m in l]; vb = [l.split()[-1] for l in open(f'{R}/B_{c}/run.log') if m in l]
        if va and vb: print(f'   {m}: {va[-1]} against {vb[-1]}')
