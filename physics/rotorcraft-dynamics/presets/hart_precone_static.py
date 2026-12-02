"""The static droop of HART-II's blade under its precone by the terms of hart_beam_model.py, linear about the
straight coned blade: the flap and the lag, coupled by the pretwist, under the centrifugal tension of the radius
x cos(beta), the flap's softening m Omega^2 sin^2(beta) and the load -m Omega^2 x sin(beta) cos(beta) on the flap, on
the program's points of a beam of stations (station_points, 33 span points, 37 points). The program's equilibrium
(hart2_precone_setup.txt, the ringing record's first instant) droops 76.4667 mm at the tip.

    python3 -I hart_precone_static.py hart_reference.json [PRECONE_DEG]
"""
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import hart_beam_model as hbm  # noqa: E402

st = json.load(open(sys.argv[1]))['hart2']['structure']
beta = np.radians(float(sys.argv[2]) if len(sys.argv) > 2 else 2.5)
Omega, R = 109.0, 2.0
cb, sb = np.cos(beta), np.sin(beta)
nodes, width = hbm.station_points(st, 33)
sec = hbm.Section(st, 'linear', False, 0.075)
nn = len(nodes)
ndof = 2 * nn * 2
idx = lambda f, n: 2 * (nn * f + n)
K, F = np.zeros((ndof, ndof)), np.zeros(ndof)
rr = np.linspace(0.0, R, 20001)
mm = sec('mass', rr)
cum = np.concatenate([[0.0], np.cumsum(0.5 * (mm[1:] * rr[1:] + mm[:-1] * rr[:-1]) * np.diff(rr))])
tension = lambda r: Omega ** 2 * cb * cb * (cum[-1] - np.interp(r, rr, cum))
xg, wg = hbm.gauss(6)
for e in range(nn - 1):
    a, b = nodes[e], nodes[e + 1]
    h = b - a
    W = np.array([idx(0, e), idx(0, e) + 1, idx(0, e + 1), idx(0, e + 1) + 1])
    V = np.array([idx(1, e), idx(1, e) + 1, idx(1, e + 1), idx(1, e + 1) + 1])
    for xi, w in zip(xg, wg):
        r = a + xi * h
        N, dN, d2N = hbm.hermite(xi, h)
        cw = w * h
        m, EIf, EIl = (sec(k, r) for k in ('mass', 'EI_flap', 'EI_lag'))
        th = np.radians(sec('twist', r))
        c, s = np.cos(th), np.sin(th)
        T = tension(r)
        K[np.ix_(W, W)] += cw * ((EIf * c * c + EIl * s * s) * np.outer(d2N, d2N) + T * np.outer(dN, dN)
                                 - m * Omega ** 2 * sb * sb * np.outer(N, N))
        K[np.ix_(V, V)] += cw * ((EIf * s * s + EIl * c * c) * np.outer(d2N, d2N) + T * np.outer(dN, dN)
                                 - m * Omega ** 2 * np.outer(N, N))
        K[np.ix_(W, V)] += cw * (EIl - EIf) * s * c * np.outer(d2N, d2N)
        K[np.ix_(V, W)] += cw * (EIl - EIf) * s * c * np.outer(d2N, d2N)
        F[W] += cw * (-m * Omega ** 2 * r * sb * cb) * N
keep = np.setdiff1d(np.arange(ndof), [idx(0, 0), idx(0, 0) + 1, idx(1, 0), idx(1, 0) + 1])
q = np.zeros(ndof)
q[keep] = np.linalg.solve(K[np.ix_(keep, keep)], F[keep])
wt = q[idx(0, nn - 1)]
print('precone %.2f deg, %d points: the tip droops %.4f mm below the coned axis (the program: -76.4667 mm at 2.5 deg)'
      % (np.degrees(beta), nn, 1e3 * wt))
print('the drooped tip is %.4f mm above the hub plane, a cone of %.3f deg'
      % (1e3 * (R * sb + wt * cb), np.degrees(np.arcsin((R * sb + wt * cb) / R))))
