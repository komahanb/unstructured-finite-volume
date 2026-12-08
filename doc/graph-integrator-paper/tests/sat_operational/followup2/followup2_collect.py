"""The tables of the second follow-up, from the runs of followup2_runs.sh, every number read from a run.log.

followup2_collect.py: writes item1_table12.csv, item2_shift.csv, item2_shift_summary.csv and
item3_blend_on_reference.csv beside it, and prints them.
"""
import os, re, gzip, csv
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
os.chdir(HERE)
FLOAT = r'[-+]?\d\.\d+E[-+]\d+'
E_S = 7408.50725136897          # energy_scale of the burn records of the optimizations


def text(run):
    for p in (f'runs/{run}/run.log', f'runs/{run}/run.log.gz'):
        if os.path.exists(p):
            return (gzip.open(p, 'rt') if p.endswith('.gz') else open(p)).read()
    raise FileNotFoundError(run)


def setup(run):
    return dict(l.split(' = ', 1) for l in open(f'runs/{run}/setup.txt').read().splitlines() if ' = ' in l)


def read(run):
    log = text(run)
    W, I = [float(x) for x in re.search(r'sensitivity: the work of the load\s+(' + FLOAT + r') J, the impulse\s+('
                                        + FLOAT + ')', log).groups()]
    n, solves = [int(x) for x in re.search(r'march: (\d+) instants, (\d+) stage solves', log).groups()]
    assert setup(run)['newton_tolerance'] == '1e-14', run
    assert 'md5 7a1f7db4b1757b7c7b77420bc4dd6871' in open(f'runs/{run}/provenance.txt').read(), run
    return dict(W=W, I=I, instants=n, solves=solves)


def write(name, header, rows):
    with open(name, 'w', newline='') as f:
        w = csv.writer(f)
        w.writerow(header)
        w.writerows(rows)
    print('==', name)
    print(open(name).read())


MARCHES = {'U600': 'uniform DIRK(4), 600 steps', 'U1200': 'uniform DIRK(4), 1200 steps',
           'U2400': 'uniform DIRK(4), 2400 steps', 'U4800': 'uniform DIRK(4), 4800 steps',
           'U9600': 'uniform DIRK(4), 9600 steps', 'A': 'variable-step DIRK(4), 40 s / 5 s / 40 s',
           'B': 'DIRK(4) start, then the BDF(4)/BDF(5) blend, 5 s'}

# 1. Table 12 at the baseline burn
ref = read('shift_k0_U9600')
rows = []
for m in ['U600', 'U1200', 'U2400', 'U4800', 'U9600', 'A', 'B']:
    run = 'shift_k0_U9600' if m == 'U9600' else f'table12_{m}'
    r = read(run)
    rows.append([MARCHES[m], r['instants'], r['solves'], f"{r['W']:.9f}", f"{r['W'] - ref['W']:.4e}", run])
write('item1_table12.csv', ['march', 'instants', 'stage_solves', 'W_nc_J', 'W_nc_minus_W_U9600_J', 'run'], rows)

# 2. the shifts: t_s + k 5/8 s, dt fixed, each march against the reference at the same shift
rows, summary = [], []
for m in ['A', 'B', 'U1200', 'U2400']:
    d = []
    for k in range(9):
        r, q = read(f'shift_k{k}_{m}'), read(f'shift_k{k}_U9600')
        t_s = float(setup(f'shift_k{k}_{m}')['burn'].split()[1])
        d.append(r['W'] - q['W'])
        rows.append([MARCHES[m], k, f'{k * 5.0 / 8:.3f}', f'{t_s:.6f}', f"{r['W']:.9e}", f"{q['W']:.9e}",
                     f"{r['W'] - q['W']:.4e}"])
    d = np.abs(np.array(d))
    summary.append([MARCHES[m], f'{d.mean():.4e}', f'{d.max():.4e}', int(d.argmax())])
write('item2_shift.csv', ['march', 'k', 'shift_s', 't_s', 'W_nc_J', 'W_nc_U9600_same_shift_J', 'W_nc_minus_W_ref_J'],
      rows)
write('item2_shift_summary.csv', ['march', 'mean_abs_W_nc_minus_W_ref_J', 'largest_abs_W_nc_minus_W_ref_J',
                                  'k_of_largest'], summary)

# 3. the blended optima on the reference
rows = []
for label, run in [('blended optimum', 'blend_optimum_U9600'),
                   ('tightened blended optimum, energy_gain = 0.0600 J', 'blend_optimum_gain0.06_U9600')]:
    r = read(run)
    rows.append([label, setup(run)['burn'], f"{r['W']:.6e}", f"{r['I']:.10f}", f"{-r['W'] / E_S:.4e}",
                 'yes' if r['W'] >= 0 else 'NO', run])
write('item3_blend_on_reference.csv', ['design', 'burn (F_b N, t_s s, dt s)', 'W_nc_J', 'I_N_s',
                                       'g_E (energy_gain 0, as the problem states)', 'g_E<=0', 'run'], rows)
