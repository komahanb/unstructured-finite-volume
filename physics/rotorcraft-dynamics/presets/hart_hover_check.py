"""HART-II in hover by blade-element momentum theory, independent of the program: the formulas of
aero_reference/bemt_chord.py with the angle of zero lift (lift a (alpha - alpha_0), theta - alpha_0 in the inflow)
and the airfoil from the cut-out, 0.44 m, to the tip, integrated by Gauss's rule. It prints the thrust and the power
per blade at the collective given (5 degrees at 0.75 R, the program's hart2_hover_setup.txt), then the collective at
which hover gives the test's thrust coefficient, C_T / sigma = 0.0571 (Lim et al. 2003).

    python3 -I hart_hover_check.py [COLLECTIVE_DEG]
"""
import sys
import numpy as np

R, r0, Omega, Nb, rho, c = 2.0, 0.44, 109.0, 4, 1.225, 0.121
# DLR's NACA 23012 table at Mach 0.48, fitted from -4 to 8 degrees (hart_reference.json, hart2 airfoil preset)
a, d0, d1, d2, ALPHA0 = 6.9146, 0.01017, -0.00252, 0.2509, np.radians(-1.10)
twist = -8.0


def loads(theta75, alpha0=ALPHA0, pieces=64):
    """The thrust and the power of one blade: Gauss-Legendre of 8 points on each of the pieces of the airfoil."""
    g, w = np.polynomial.legendre.leggauss(8)
    edges = np.linspace(r0, R, pieces + 1)
    r = np.concatenate([(edges[k] + edges[k + 1]) / 2 + (edges[k + 1] - edges[k]) / 2 * g for k in range(pieces)])
    wr = np.concatenate([(edges[k + 1] - edges[k]) / 2 * w for k in range(pieces)])
    rb = r / R
    theta = np.radians(theta75 + twist * (rb - 0.75))
    sigma = Nb * c / (np.pi * R)
    lam = (sigma * a / 16) * (np.sqrt(1 + 32 * (theta - alpha0) * rb / (sigma * a)) - 1)
    alpha = theta - lam / rb
    q = 0.5 * rho * (Omega * r) ** 2
    lift = q * c * a * (alpha - alpha0)
    drag = q * c * (d0 + d1 * alpha + d2 * alpha ** 2)
    return np.sum(wr * lift), Omega * np.sum(wr * r * (lift * lam / rb + drag))


theta75 = float(sys.argv[1]) if len(sys.argv) > 1 else 5.0
for n in (16, 64, 256):
    T, P = loads(theta75, pieces=n)
    print('collective %.4g deg, %3d pieces: thrust %.6f N, power %.6f W per blade' % (theta75, n, T, P))
T, P = loads(theta75, alpha0=0.0)
print('without the angle of zero lift: thrust %.6f N, power %.6f W per blade' % (T, P))
sigma = Nb * c / (np.pi * R)
target = 0.0571 * sigma * rho * np.pi * R ** 2 * (Omega * R) ** 2 / Nb
lo, hi = 0.0, 15.0
for _ in range(60):
    mid = (lo + hi) / 2
    lo, hi = (mid, hi) if loads(mid)[0] < target else (lo, mid)
T, P = loads(lo)
print('C_T / sigma = 0.0571, %.2f N per blade (%.1f N the rotor): collective %.4f deg, power %.1f W per blade'
      % (target, Nb * target, lo, P))
