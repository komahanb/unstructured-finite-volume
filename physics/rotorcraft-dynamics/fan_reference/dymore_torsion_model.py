"""The torsion of the benchmark strip with each speed term scaled: (GJ + alpha T k^2) phi_x^2
+ (beta m33 - m22) Omega^2 phi^2 + E Gamma phi_xx^2, Gamma = c^3 h^3 / 144 the warping constant of the
program's hypothesis (warping -y z phi_x, held at the root). Fits alpha and beta to two frequencies."""
import sys
import numpy as np
from scipy.linalg import eigh
from scipy.optimize import fsolve
sys.path.insert(0, sys.argv[1])
from rotating_beam_model import assemble, assemble_free_slope, BEAM, OMEGA_REF

c, h, E = 0.1, 0.01, 7e10
GAMMA = c ** 3 * h ** 3 / 144.0

def torsion(ratio, alpha=0.0, beta=1.0, warping=True, b=BEAM, ne=64):
    Om = ratio * OMEGA_REF
    L, m = b['L'], b['m']
    T = lambda x: m * Om ** 2 * (L ** 2 - x ** 2) / 2.0
    Ip = b['m22'] + b['m33']
    k2 = Ip / m
    forms = [lambda x, N, dN, d2N: (b['GJ'] + alpha * T(x) * k2) * np.outer(dN, dN)
             + (beta * b['m33'] - b['m22']) * Om ** 2 * np.outer(N, N)
             + (E * GAMMA * np.outer(d2N, d2N) if warping else 0.0),
             lambda x, N, dN, d2N: Ip * np.outer(N, N)]
    K, M = (assemble if warping else assemble_free_slope)(ne, L, forms)
    return np.sqrt(np.abs(eigh(K, M, eigvals_only=True)))[:3] / OMEGA_REF

if __name__ == '__main__':
    print('base (0.001, warping)   ', torsion(0.001))
    print('base (0.001, no warping)', torsion(0.001, warping=False))
    print('1.0 no trapeze, beta 1  ', torsion(1.0))
    print('1.0 trapeze, beta 1     ', torsion(1.0, alpha=1.0))
    print('1.0 trapeze, beta 0     ', torsion(1.0, alpha=1.0, beta=0.0))
    target = np.array([4.4794438, 13.3784128])
    sol = fsolve(lambda p: torsion(1.0, p[0], p[1])[:2] - target, [1.0, 0.5], xtol=1e-12)
    print('fit at 1.0: alpha %.5f beta %.5f ->' % tuple(sol), torsion(1.0, *sol)[:2])
