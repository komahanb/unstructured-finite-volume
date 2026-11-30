"""Hover blade-element momentum theory (BEMT) for the rotor's blade, as an independent reference for the
program's blade-element loads and for the chord a power-aware design should choose.

Inflow (momentum and blade element equated on each annulus, no tip loss, no climb):
    4 lambda^2 rbar = (sigma a / 2)(theta rbar^2 - lambda rbar)
    lambda(rbar) = (sigma a / 16) (sqrt(1 + 32 theta rbar / (sigma a)) - 1),  sigma = Nb c / (pi R)
Per unit span: L' = 1/2 rho (Omega r)^2 c a (theta - phi), phi = lambda / rbar,
               D' = 1/2 rho (Omega r)^2 c (d0 + d1 alpha + d2 alpha^2),
thrust T = int L' dr, power P = Omega int r (L' phi + D') dr (induced plus profile).
Leishman, Principles of Helicopter Aerodynamics, 2nd ed., Ch. 3 (BEMT); NACA 0012 polar d0, d1, d2 = 0.0081,
-0.0216, 0.400 (Leishman, Ch. 3). Strips equal in span, as the program's; the integrals by the midpoint of
each strip refined M times."""
import sys, numpy as np
from scipy.optimize import minimize

R, r0, Omega, Nb, rho = 2.0, 0.44, 109.12, 4, 1.225
a, d0, d1, d2 = 5.73, 0.0081, -0.0216, 0.400
rho_s = 2500.0

def stations(strips, M=8):
    edges = np.linspace(r0, R, strips + 1)
    dr = (R - r0) / strips / M
    r = np.concatenate([edges[k] + dr * (np.arange(M) + 0.5) for k in range(strips)])
    owner = np.repeat(np.arange(strips), M)
    return r, owner, dr

def aero(c_strip, theta75, twist, strips, M=8):
    r, owner, dr = stations(strips, M)
    c = c_strip[owner]; rb = r / R
    theta = np.radians(theta75 + twist * (rb - 0.75))
    sigma = Nb * c / (np.pi * R)
    lam = (sigma * a / 16) * (np.sqrt(1 + 32 * theta * rb / (sigma * a)) - 1)
    phi = lam / rb; alpha = theta - phi
    q = 0.5 * rho * (Omega * r) ** 2
    L = q * c * a * alpha
    D = q * c * (d0 + d1 * alpha + d2 * alpha ** 2)
    T = np.sum(L) * dr
    P = Omega * np.sum(r * (L * phi + D)) * dr
    Pi = Omega * np.sum(r * L * phi) * dr
    return T, P, Pi, dict(r=r, L=L, D=D, alpha=alpha, lam=lam)

if __name__ == '__main__':
    strips = int(sys.argv[1]) if len(sys.argv) > 1 else 32
    theta75, twist = float(sys.argv[2]) if len(sys.argv) > 2 else 8.0, float(sys.argv[3]) if len(sys.argv) > 3 else -8.0
    cmin, cmax = 0.04, 0.20
    c0 = np.full(strips, 0.121)
    T0, P0, Pi0, f0 = aero(c0, theta75, twist, strips)
    print(f"uniform 0.121 m: thrust {T0:.2f} N/blade ({4*T0:.1f} N rotor), power {P0/1e3:.3f} kW/blade, "
          f"induced {Pi0/1e3:.3f}, profile {(P0-Pi0)/1e3:.3f}; alpha root/tip {np.degrees(f0['alpha'][0]):.2f}/"
          f"{np.degrees(f0['alpha'][-1]):.2f} deg; peak L' {f0['L'].max():.0f} N/m")
    Treq = T0
    cons = [{'type': 'ineq', 'fun': lambda c: aero(c, theta75, twist, strips)[0] / Treq - 1.0}]
    res = minimize(lambda c: aero(c, theta75, twist, strips)[1] / P0, c0, method='SLSQP',
                   bounds=[(cmin, cmax)] * strips, constraints=cons, options={'ftol': 1e-12, 'maxiter': 500})
    T1, P1, Pi1, f1 = aero(res.x, theta75, twist, strips)
    print(f"least power at thrust >= {Treq:.2f} N: success {res.success} ({res.message}), iterations {res.nit}")
    print(f"   thrust {T1:.2f} N, power {P1/1e3:.3f} kW ({100*(P1/P0-1):+.2f} %), induced {Pi1/1e3:.3f}, profile {(P1-Pi1)/1e3:.3f}")
    print('   chord (cm), root to tip:', ' '.join(f"{100*v:.2f}" for v in res.x))
    print(f"   mean chord {100*res.x.mean():.2f} cm vs 12.10 (mass of a uniform-thickness blade scales with it)")
