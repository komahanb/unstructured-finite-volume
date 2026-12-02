"""HART-II in hover by blade-element momentum theory, independent of the program: the formulas of
aero_reference/bemt_chord.py with the angle of zero lift (lift a (alpha - alpha_0), theta - alpha_0 in the inflow)
and the airfoil from the cut-out, 0.44 m, to the tip, integrated by Gauss's rule. It prints the thrust and the power
per blade at the collective given (5 degrees at 0.75 R, the program's hart2_hover_setup.txt), then the collective at
which hover gives the test's thrust coefficient, C_T / sigma = 0.0571 (Lim et al. 2003).

The hover element of the program before 2026-12-02 is these formulas in their small angles: the inflow angle lambda /
rbar, the lift up the flap and the load on the lag L' lambda / rbar + D', the section at Omega r along the span. The
kinematic element, which replaced it, takes the velocity of the air relative to the section: on a rigid blade coned
by the precone b, U_T = Omega r cos b toward the leading edge and U_P = lambda Omega R cos b down through it, the
inflow angle the arctangent of U_P / U_T, the lift across that velocity and the drag along it, the thrust the force
along the shaft and the power Omega times the moment of the load on the lag about it. The last lines give the kinematic
element on the rigid blade. The program's beam stretches and bends, which moves each section: at 5 degrees its force
along the shaft is 0.74 per cent above the rigid blade's, of which the stretch gives 0.41, the lag deflection 0.20 and
the flap deflection 0.13 per cent (hart_kinematic_prediction.py on a run of hart2_hover_setup.txt).

    python3 -I hart_hover_check.py [COLLECTIVE_DEG]
"""
import sys
import numpy as np

R, r0, Omega, Nb, rho, c = 2.0, 0.44, 109.0, 4, 1.225, 0.121
# DLR's NACA 23012 table at Mach 0.48, fitted from -4 to 8 degrees (hart_reference.json, hart2 airfoil preset)
a, d0, d1, d2, ALPHA0 = 6.9146, 0.01017, -0.00252, 0.2509, np.radians(-1.10)
twist = -8.0
precone = np.radians(2.5)


def loads(theta75, alpha0=ALPHA0, pieces=64, kinematic=False):
    """The thrust and the power of one blade: Gauss-Legendre of 8 points on each of the pieces of the airfoil."""
    g, w = np.polynomial.legendre.leggauss(8)
    edges = np.linspace(r0, R, pieces + 1)
    r = np.concatenate([(edges[k] + edges[k + 1]) / 2 + (edges[k + 1] - edges[k]) / 2 * g for k in range(pieces)])
    wr = np.concatenate([(edges[k + 1] - edges[k]) / 2 * w for k in range(pieces)])
    rb = r / R
    theta = np.radians(theta75 + twist * (rb - 0.75))
    sigma = Nb * c / (np.pi * R)
    lam = (sigma * a / 16) * (np.sqrt(1 + 32 * (theta - alpha0) * rb / (sigma * a)) - 1)
    if kinematic:
        ut, up = Omega * r * np.cos(precone), lam * Omega * R * np.cos(precone)
        alpha = theta - np.arctan(up / ut)
        q = 0.5 * rho * (ut ** 2 + up ** 2)
    else:
        alpha = theta - lam / rb
        q = 0.5 * rho * (Omega * r) ** 2
    lift = q * c * a * (alpha - alpha0)
    drag = q * c * (d0 + d1 * alpha + d2 * alpha ** 2)
    if kinematic:
        speed = np.sqrt(ut ** 2 + up ** 2)
        flap, lag = (lift * ut - drag * up) / speed, (lift * up + drag * ut) / speed
        return np.sum(wr * flap) * np.cos(precone), Omega * np.sum(wr * r * np.cos(precone) * lag)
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
T, P = loads(theta75, kinematic=True)
print('the kinematic element on the rigid blade coned by 2.5 deg, collective %.4g deg: thrust along the shaft %.6f N, '
      'power %.6f W per blade' % (theta75, T, P))
T, P = loads(5.7745, kinematic=True)
print('the kinematic element on the rigid blade coned by 2.5 deg, collective 5.7745 deg: thrust along the shaft %.6f N, '
      'power %.6f W per blade' % (T, P))
