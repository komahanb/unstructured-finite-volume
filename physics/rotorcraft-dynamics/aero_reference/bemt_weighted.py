"""The chord a power-aware design should choose, on the program's own quadrature: hover BEMT (bemt_chord.py's
laws) on 32 spans with two Gauss points each, one strip a span, minimizing over the strips' chords
    J / T_rev = m + r_P P,   m = rho_s sum_k c_k t_k (R - r0)/strips,
subject to thrust T >= T_req, least <= c_k <= most and |c_k - c_{k+1}| <= smoothness, the thickness t_k fixed.
With r_P large the mass is negligible and the chord is the least-power planform of the bounds and smoothness:
the aerodynamic limit an optimization of the program at a high power_rate should approach.
Usage: bemt_weighted.py power_rate [thickness_m | file.json with "thickness": [...]] [smoothness]"""
import sys, json, numpy as np
from scipy.optimize import minimize
sys.path.insert(0, __file__.rsplit('/', 1)[0])
from bemt_chord import R, r0, Omega, Nb, rho, a, d0, d1, d2, rho_s

strips, T_req, theta75, twist, cmin, cmax = 32, 886.0, 8.0, -8.0, 0.04, 0.20
g = np.array([-1.0, 1.0]) / np.sqrt(3.0); L = (R - r0) / strips
r = np.concatenate([r0 + L * (k + 0.5 + 0.5 * g) for k in range(strips)]); w = L / 2; owner = np.repeat(np.arange(strips), 2)

def aero(cs):
    c = cs[owner]; rb = r / R; th = np.radians(theta75 + twist * (rb - 0.75)); sig = Nb * c / (np.pi * R)
    lam = (sig * a / 16) * (np.sqrt(1 + 32 * th * rb / (sig * a)) - 1); al = th - lam / rb
    q = 0.5 * rho * (Omega * r) ** 2; Lp = q * c * a * al; Dp = q * c * (d0 + d1 * al + d2 * al ** 2)
    return np.sum(Lp) * w, Omega * np.sum(r * (Lp * lam / rb + Dp)) * w

if __name__ == '__main__':
    rate = float(sys.argv[1])
    t_arg = sys.argv[2] if len(sys.argv) > 2 else '0.01'
    t = np.array(json.load(open(t_arg))['thickness'][:strips]) if t_arg.endswith('.json') else np.full(strips, float(t_arg))
    smooth = float(sys.argv[3]) if len(sys.argv) > 3 else 0.01
    mass = lambda c: rho_s * np.sum(c * t) * L
    J = lambda c: mass(c) + rate * aero(c)[1]
    c0 = np.full(strips, 0.121); J0 = J(c0); T0, P0 = aero(c0)
    cons = [{'type': 'ineq', 'fun': lambda c: aero(c)[0] / T_req - 1.0}]
    if smooth > 0:
        cons.append({'type': 'ineq', 'fun': lambda c: smooth - np.diff(c)})
        cons.append({'type': 'ineq', 'fun': lambda c: smooth + np.diff(c)})
    res = minimize(lambda c: J(c) / J0, c0, method='SLSQP', bounds=[(cmin, cmax)] * strips, constraints=cons,
                   options={'ftol': 1e-14, 'maxiter': 1000})
    T1, P1 = aero(res.x)
    print(f"power_rate {rate} kg/W, smoothness {smooth} m, thickness {'from ' + t_arg if t_arg.endswith('.json') else t_arg + ' m'}")
    print(f"   uniform 0.121: thrust {T0:.3f} N, power {P0:.2f} W, mass {mass(c0):.4f} kg, J/T_rev {J0:.4f} kg")
    print(f"   optimum: success {res.success} ({res.message}), it {res.nit}; thrust {T1:.3f} N, power {P1:.2f} W "
          f"({100 * (P1 / P0 - 1):+.3f} %), mass {mass(res.x):.4f} kg, J/T_rev {J(res.x):.4f} kg ({100 * (J(res.x) / J0 - 1):+.3f} %)")
    print('   chord (cm), root to tip:', ' '.join(f"{100 * v:.2f}" for v in res.x))
