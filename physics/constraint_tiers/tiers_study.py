"""The order of the pendulum's march under each set of tiers and each scheme (constraint_tiers.f90).

tiers_study.py PROGRAM [OUT]: runs PROGRAM for the tiers 2, 1, 0, 01, 02, 12, 012, the schemes dirk2..4, trbdf2,
esdirk3, esdirk4 and bdf2..6, on N = 30 2^k + 1 instants (k = 0..6); writes OUT/tiers_runs.csv (each run's state at
T, its errors against the angle's solution of reference.py, |c|, |Dc| and the largest stacked multipliers) and
OUT/tiers_orders.csv (the observed orders log2(e_k / e_(k+1)) of the position, velocity and tension errors), and
prints the orders of the position and of the tension at the three finest pairs.
"""
import csv, math, os, subprocess, sys
from concurrent.futures import ThreadPoolExecutor

program = os.path.abspath(sys.argv[1])
out = sys.argv[2] if len(sys.argv) > 2 else '.'
os.makedirs(out, exist_ok=True)
TIERS = ['2', '1', '0', '01', '02', '12', '012']
SCHEMES = ['dirk2', 'dirk3', 'dirk4', 'trbdf2', 'esdirk3', 'esdirk4', 'bdf2', 'bdf3', 'bdf4', 'bdf5', 'bdf6']
COUNTS = [30 * 2**k + 1 for k in range(7)]
here = os.path.dirname(os.path.abspath(__file__))
ref = [float(v.replace('np.float64(', '').rstrip(')'))
       for v in subprocess.run([sys.executable, os.path.join(here, 'reference.py')], capture_output=True,
                               text=True).stdout.split()]


def run(case):
    tiers, scheme, n = case
    p = subprocess.run([program, tiers, scheme, str(n)], capture_output=True, text=True, timeout=1200)
    line = [l for l in p.stdout.splitlines() if l.startswith(f'{tiers} {scheme} {n} ')]
    if not line:
        reason = [l for l in (p.stdout + p.stderr).splitlines() if 'STOP' in l]
        return case, None, (reason[0] if reason else f'exit {p.returncode}')[:120]
    v = [float(x) for x in line[0].split()[3:]]
    return case, v, ''


cases = [(t, s, n) for t in TIERS for s in SCHEMES for n in COUNTS]
with ThreadPoolExecutor(4) as pool:
    results = list(pool.map(run, cases))

rows, errors = [], {}
for (tiers, scheme, n), v, reason in results:
    if v is None:
        rows.append([tiers, scheme, n] + [''] * 7 + [reason])
        continue
    e_q = max(abs(v[0] - ref[0]), abs(v[1] - ref[1]))
    e_v = max(abs(v[2] - ref[2]), abs(v[3] - ref[3]))
    e_l = abs(v[4] - ref[4])
    errors[(tiers, scheme, n)] = (e_q, e_v, e_l)
    rows.append([tiers, scheme, n, f'{e_q:.6e}', f'{e_v:.6e}', f'{e_l:.6e}', f'{abs(v[5]):.3e}', f'{abs(v[6]):.3e}',
                 f'{v[7]:.3e}', f'{v[8]:.3e}', ''])
with open(os.path.join(out, 'tiers_runs.csv'), 'w', newline='') as f:
    w = csv.writer(f)
    w.writerow(['tiers', 'scheme', 'instants', 'error_position', 'error_velocity', 'error_tension', 'abs_c_at_T',
                'abs_Dc_at_T', 'largest_mu', 'largest_nu', 'failure'])
    w.writerows(rows)


def order(a, b):
    return math.log2(a / b) if a > 0 and b > 0 else float('nan')


orders = []
for tiers in TIERS:
    for scheme in SCHEMES:
        for n0, n1 in zip(COUNTS, COUNTS[1:]):
            if (tiers, scheme, n0) in errors and (tiers, scheme, n1) in errors:
                a, b = errors[(tiers, scheme, n0)], errors[(tiers, scheme, n1)]
                orders.append([tiers, scheme, n0, n1] + [f'{order(a[i], b[i]):.2f}' for i in range(3)])
with open(os.path.join(out, 'tiers_orders.csv'), 'w', newline='') as f:
    w = csv.writer(f)
    w.writerow(['tiers', 'scheme', 'instants_from', 'instants_to', 'order_position', 'order_velocity',
                'order_tension'])
    w.writerows(orders)

print(f'{"tiers":6s}' + ''.join(f'{s:>18s}' for s in SCHEMES))
for tiers in TIERS:
    cells = []
    for scheme in SCHEMES:
        o = [r for r in orders if r[0] == tiers and r[1] == scheme][-3:]
        cells.append(' '.join(r[4] for r in o) if o else 'fails')
    print(f'{tiers:6s}' + ''.join(f'{c:>18s}' for c in cells))
print('tension:')
for tiers in TIERS:
    cells = []
    for scheme in SCHEMES:
        o = [r for r in orders if r[0] == tiers and r[1] == scheme][-3:]
        cells.append(' '.join(r[6] for r in o) if o else 'fails')
    print(f'{tiers:6s}' + ''.join(f'{c:>18s}' for c in cells))
