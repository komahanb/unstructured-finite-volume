"""The BDF orders with a refined start (constraint_tiers' fourth argument M): graded_start.py PROGRAM OUT M writes
OUT/graded_start_M<M>.csv with the position and tension errors of bdf3..6 on the tiers 2, 0 and 012 for
N = 30 2^k + 1, k = 0..5, and prints the observed orders."""
import csv, math, os, subprocess, sys
from concurrent.futures import ThreadPoolExecutor
program, out, m = os.path.abspath(sys.argv[1]), sys.argv[2], sys.argv[3]
here = os.path.dirname(os.path.abspath(__file__))
ref = [float(v.replace('np.float64(', '').rstrip(')'))
       for v in subprocess.run([sys.executable, os.path.join(here, 'reference.py')], capture_output=True,
                               text=True).stdout.split()]
counts = [30 * 2**k + 1 for k in range(6)]
cases = [(t, s, n) for t in ('2', '0', '012') for s in ('bdf3', 'bdf4', 'bdf5', 'bdf6') for n in counts]
def run(c):
    p = subprocess.run([program, c[0], c[1], str(c[2]), m], capture_output=True, text=True)
    v = [float(x) for x in p.stdout.split()[3:]] if p.returncode == 0 else None
    return c, v
with ThreadPoolExecutor(4) as pool:
    res = dict(pool.map(run, cases))
rows = []
for (t, s, n), v in res.items():
    rows.append([t, s, n, max(abs(v[0] - ref[0]), abs(v[1] - ref[1])), abs(v[4] - ref[4])] if v else [t, s, n, '', ''])
with open(os.path.join(out, f'graded_start_M{m}.csv'), 'w', newline='') as f:
    w = csv.writer(f)
    w.writerow(['tiers', 'scheme', 'instants', 'error_position', 'error_tension'])
    w.writerows(rows)
for t in ('2', '0', '012'):
    for s in ('bdf3', 'bdf4', 'bdf5', 'bdf6'):
        e = [res[(t, s, n)] for n in counts]
        if None in e:
            print(t, s, 'fails'); continue
        q = [max(abs(v[0] - ref[0]), abs(v[1] - ref[1])) for v in e]
        print(f'{t:4s} {s}  position ' + ' '.join(f'{x:.1e}' for x in q) + '  orders ' +
              ' '.join(f'{math.log2(a / b):.2f}' for a, b in zip(q, q[1:])))
