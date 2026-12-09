"""history.py log.txt delta : per design iterate, J, the largest violation of the performance constraints (rows 61-75,
in the scaled stress of the run), the stationarity; then the final multipliers of every row, the stress multiplier of
KS <= 1 - delta as mu'/(1 - delta), the active set named."""
import sys
log, delta = sys.argv[1], float(sys.argv[2])
it = [l for l in open(log) if l.startswith('design iterate ')]
st = [l for l in open(log) if l.startswith('design iteration ')]
names = [f'd{i} >= 10 mm' for i in range(1, 9)] + [f'c{i} >= 60 mm' for i in range(1, 9)] + \
        [f'd{i} <= 20 mm' for i in range(1, 9)] + [f'c{i} <= 121 mm' for i in range(1, 9)] + \
        [f'd{i} - d{i+1} <= 1 mm' for i in range(1, 8)] + [f'c{i} - c{i+1} <= 10 mm' for i in range(1, 8)] + \
        [f'd{i+1} - d{i} <= 1 mm' for i in range(1, 8)] + [f'c{i+1} - c{i} <= 10 mm' for i in range(1, 8)]
for m in ('collective', 'longitudinal', 'lateral'):
    names += [f'KS {m}'] + [f'thrust {m} blade {b}' for b in (0, 90, 180, 270)]
for k, l in enumerate(it):
    J = float(l.split('J =')[1].split()[0]); c = [float(x) for x in l.split('c =')[1].split()]
    perf = c[60:75]; s = float(st[k].split('=')[1].split()[0]) if k < len(st) else float('nan')
    largest = max(range(15), key=lambda i: perf[i])
    print(f'{k+1:2d}  J {J:.6f}  largest performance c {perf[largest]:+.4e} ({names[60+largest]})  |dJ/ds + A^T mu| {s:.3e}')
mu = [float(x) for x in st[-1].split('mu =')[1].split()]
print(len(mu), 'rows')
for i, m in enumerate(mu):
    if m > 0:
        extra = f'   -> {m / (1 - delta):.4f} for KS <= {1 - delta:.2f}' if names[i].startswith('KS') else ''
        print(f'  row {i+1:2d}  {names[i]:28s} mu {m:.4f}{extra}')
