"""order.py dir36 dir114 dir360 : per maneuver, the aggregate, the largest failure index and the least mean
thrust at the three step counts, the observed order p from f(h) = f* + C h^p on the unequal ratios, and f*."""
import json, sys
import numpy as np
from scipy.optimize import brentq

def functions(d):
    out = {}
    for l in open(d + '/rotorcraft_dynamics.jsonl'):
        r = json.loads(l)
        if r['record'] == 'functions':
            out[r['scenario']] = {'ks': r['ks'], 'peak': r['peak'], 'thrust': min(r['thrust'])}
    return out

dirs = sys.argv[1:4]; n = np.array([36.0, 114.0, 360.0]); h = 1.0 / n
F = [functions(d) for d in dirs]
for s in F[0]:
    for k in ('ks', 'peak', 'thrust'):
        f = np.array([F[i][s][k] for i in range(3)])
        q = (f[0] - f[1]) / (f[1] - f[2]) if f[1] != f[2] else np.inf
        g = lambda p: (h[0]**p - h[1]**p) / (h[1]**p - h[2]**p) - q
        try:
            p = brentq(g, 0.05, 8.0); C = (f[0] - f[1]) / (h[0]**p - h[1]**p); fs = f[2] - C * h[2]**p
            tail = f'p {p:5.2f}  extrapolated {fs:.6f}'
        except ValueError:
            tail = f'no order (ratio of differences {q:.3f}, not monotone)'
        print(f'{s:12s} {k:6s} ' + '  '.join(f'{x:.6f}' for x in f) + '   ' + tail)
