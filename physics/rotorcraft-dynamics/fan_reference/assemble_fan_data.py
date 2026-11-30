"""The fan of the benchmark strip for the page: the program's modes at each speed (extract_natural_frequencies on each
run's rotorcraft_ringing.jsonl), DYMORE's ten frequencies at each speed named by the independent model of DYMORE's terms
(rank to rank, the ranks checked to agree and near crossings listed), and the independent model's branches with DYMORE's
terms and with the program's torsion terms (warping held, trapeze, no propeller moment).

    python3 -I assemble_fan_data.py <scratch fan dir> <runs.json> <out.json>

runs.json maps each ratio (as text) to the directory of its run."""
import json, os, sys
import numpy as np

FAN = sys.argv[1]
sys.path.insert(0, FAN)
from extract_natural_frequencies import ringing, modes, named, OMEGA_REF   # noqa: E402
from rotating_beam_model import frequencies                                 # noqa: E402
from dymore_torsion_model import torsion                                    # noqa: E402
import dymore_bending_model                                                 # noqa: E402
import program_beam_model                                                   # noqa: E402

DYMORE = '/home/komahan/_git/tacs/examples/rotating_beam/dymore_freq.dat'
runs = json.load(open(sys.argv[2]))
d = np.loadtxt(DYMORE)
# dymore_freq.dat: its first row the twelve ratios, then the ten frequencies of each speed by rank, a column a speed
ratios = [round(float(r), 6) for r in d[0]]
rows = d[1:]
rows = np.asarray(rows, dtype=float)                                  # 10 x speeds
assert rows.shape[0] == 10 and len(ratios) == rows.shape[1], rows.shape

def model_set(r):
    """DYMORE's terms: Timoshenko's bending (shear, rotary inertia), torsion with the propeller moment, no trapeze,
    no warping."""
    f = dymore_bending_model.frequencies(r)
    out = [('flap %d' % (k + 1), 'flap', f['flap'][k]) for k in range(6)]
    out += [('lag %d' % (k + 1), 'lag', f['inplane'][k]) for k in range(2)]
    t = torsion(r, alpha=0.0, beta=1.0, warping=False)
    out += [('torsion %d' % (k + 1), 'torsion', t[k]) for k in range(2)]
    return sorted(out, key=lambda m: m[2])

def model_program(r, stretched=True):
    """The program's terms: Euler-Bernoulli bending without rotary inertia, torsion with the warping held at the
    root and the trapeze term, the section's moments not turned by the twist (no propeller moment, and no -m22 term
    either), all about the stretched equilibrium of Green's strain; stretched=False is the linear model."""
    f = program_beam_model.frequencies(r, stretched, gamma=0.0)
    out = [('flap %d' % (k + 1), 'flap', f['flap'][k]) for k in range(6)]
    out += [('lag %d' % (k + 1), 'lag', f['inplane'][k]) for k in range(2)]
    out += [('torsion %d' % (k + 1), 'torsion', f['torsion'][k]) for k in range(2)]
    return out

names, near = [], []
model, model_prog, model_lin, model_fixed = {}, {}, {}, {}
for j, r in enumerate(ratios):
    ms = model_set(r)
    col = rows[:, j]
    assert np.all(np.diff(col) > 0)
    names.append([m[0] for m in ms])
    for (nm, kind, f), dv in zip(ms, col):
        model.setdefault(nm, {'name': nm, 'kind': kind, 'pts': []})['pts'].append([r, float(f)])
        if abs(f - dv) / dv > 0.01:
            raise SystemExit('rank %s at %.1f: model %.5f against DYMORE %.5f' % (nm, r, f, dv))
    gaps = np.diff(col) / col[:-1]
    for i in np.flatnonzero(gaps < 0.05):
        miss = max(abs(ms[i][2] - col[i]) / col[i], abs(ms[i + 1][2] - col[i + 1]) / col[i + 1])
        near.append({'ratio': r, 'rows': [int(i) + 1, int(i) + 2], 'names': [ms[i][0], ms[i + 1][0]], 'gap': float(gaps[i]),
                     'model_miss': float(miss), 'safe': bool(miss < 0.5 * gaps[i])})
    for nm, kind, f in model_program(r):
        model_prog.setdefault(nm, {'name': nm, 'kind': kind, 'pts': []})['pts'].append([r, float(f)])
    for nm, kind, f in model_program(r, stretched=False):
        model_lin.setdefault(nm, {'name': nm, 'kind': kind, 'pts': []})['pts'].append([r, float(f)])
    for k, f in enumerate(program_beam_model.torsion(r, alpha=1.0, beta=1.0)[:2]):
        model_fixed.setdefault('torsion %d' % (k + 1), {'name': 'torsion %d' % (k + 1), 'kind': 'torsion', 'pts': []})['pts'].append([r, float(f)])

# a pair closer than the model's own miss is settled by the trend: each mode's relative miss at the speeds where it is
# named safely, and the assignment of the pair whose misses lie nearer those trends
safe_miss = {}
for j, r in enumerate(ratios):
    unsafe = {nm for n in near if n['ratio'] == r and not n['safe'] for nm in n['names']}
    for i, nm in enumerate(names[j]):
        if nm not in unsafe:
            safe_miss.setdefault(nm, []).append((r, (model[nm]['pts'][j][1] - rows[i, j]) / rows[i, j]))
for n in near:
    if n['safe']:
        continue
    j = ratios.index(n['ratio'])
    a, b = n['names']
    ia, ib = n['rows'][0] - 1, n['rows'][1] - 1
    trend = {nm: np.interp(n['ratio'], [q[0] for q in safe_miss[nm]], [q[1] for q in safe_miss[nm]]) for nm in (a, b)}
    miss = lambda nm, i: (model[nm]['pts'][j][1] - rows[i, j]) / rows[i, j]
    keep = abs(miss(a, ia) - trend[a]) + abs(miss(b, ib) - trend[b])
    swap = abs(miss(a, ib) - trend[a]) + abs(miss(b, ia) - trend[b])
    n['trend'] = {a: float(trend[a]), b: float(trend[b])}
    n['deviation'] = {'as_named': float(keep), 'swapped': float(swap)}
    if swap < keep:
        names[j][ia], names[j][ib] = b, a
        n['names'] = [b, a]
    n['settled'] = 'by the trend: deviation %.4f%% as named against %.4f%% swapped' % (100 * min(keep, swap), 100 * max(keep, swap))
    print('settled at %.1f: rows %s are %s; %s' % (n['ratio'], n['rows'], ' / '.join(n['names']), n['settled']))

program = []
for key, path in sorted(runs.items(), key=lambda kv: float(kv[0])):
    rec = ringing(os.path.join(path, 'rotorcraft_ringing.jsonl'))[0]
    ms, info = modes(rec)
    ns = named(ms)
    left = [abs(m['damping']) for m in ms if m['f'] <= 16.0 and abs(m['damping']) > 1e-3]
    t = rec['instants']
    program.append({'ratio': round(rec['speed'] / OMEGA_REF, 6), 'run': os.path.basename(os.path.normpath(path)),
                    'instants': len(t), 'step': (t[-1] - t[0]) / (len(t) - 1), 'rank': info['rank'], 'states': info['states'],
                    'fit': info['fit'], 'left_out': len(left), 'least_left_out': min(left) if left else None,
                    'modes': [{'name': m['name'], 'kind': {'w': 'flap', 'v': 'lag', 'phi': 'torsion', 'u': 'axial'}[m['field']],
                               'f': m['f'], 're': -m['damping'], 'share': max(m['share'].values())} for m in ns]})

# the matches: DYMORE's row of each name against the program's mode of that name
matches = []
for p in program:
    j = next((k for k, r in enumerate(ratios) if abs(r - p['ratio']) < 1e-6), None)
    if j is None:
        continue
    by = {m['name']: m for m in p['modes']}
    for i in range(10):
        nm = names[j][i]
        m = by.get(nm)
        mp, ml = model_prog[nm]['pts'][j][1], model_lin[nm]['pts'][j][1]
        matches.append({'ratio': p['ratio'], 'rank': i + 1, 'name': nm, 'dymore': float(rows[i, j]),
                        'program': m['f'] if m else None, 'model': model[nm]['pts'][j][1], 'model_program': mp,
                        'model_program_linear': ml,
                        'diff': (m['f'] - rows[i, j]) / rows[i, j] if m else None,
                        'diff_model_program': (m['f'] - mp) / mp if m else None,
                        'diff_model_program_linear': (m['f'] - ml) / ml if m else None})

out = {'omega_ref': OMEGA_REF, 'source': DYMORE,
       'dymore': {'ratios': ratios, 'rows': rows.tolist(), 'names': names},
       'program': program, 'model': list(model.values()), 'model_program': list(model_prog.values()), 'model_program_linear': list(model_lin.values()),
       'model_program_fixed': list(model_fixed.values()),
       'matches': matches, 'near': near}
json.dump(out, open(sys.argv[3], 'w'), indent=1)
print('speeds', len(ratios), 'program speeds', len(program), 'matches', len(matches))
for n in near:
    print('near crossing at %.1f: rows %s (%s), gap %.2f%%, the model misses by %.3f%%: %s' % (n['ratio'], n['rows'], ' / '.join(n['names']), 100 * n['gap'], 100 * n['model_miss'], 'named safely' if n['safe'] else n.get('settled', 'AMBIGUOUS')))
extreme = {}
for m in matches:
    if m['diff'] is None:
        print('MISSING', m['ratio'], m['name'])
        continue
    w = extreme.setdefault(m['name'], [0, 0, 0])
    if abs(m['diff']) > abs(w[0]):
        w[0] = m['diff']
    if abs(m['diff_model_program']) > abs(w[1]):
        w[1] = m['diff_model_program']
for nm, (a, b, _) in sorted(extreme.items()):
    print('%-10s program vs DYMORE up to %+.3f%%; vs the model of its own terms up to %+.3f%%' % (nm, 100 * a, 100 * b))
for nm, e in sorted(model.items()):
    ds = [abs(p[1] - rows[names[j].index(nm), j]) / rows[names[j].index(nm), j] for j, p in enumerate(e['pts'])]
    print('%-10s the model of DYMORE\'s terms against DYMORE up to %.3f%%' % (nm, 100 * max(ds)))
