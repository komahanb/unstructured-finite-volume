"""An independent model of the benchmark's rotating beam, for checking the program's fan and DYMORE's.

Euler-Bernoulli bending in flap and lag, the axial stretch, and Saint-Venant torsion of a straight
beam clamped at the radius e on a hub turning at Omega, with no precone, no pitch and no gravity.
The linear laws about the stretched equilibrium (the tension T(x) = m Omega^2 ((e+L)^2 - (e+x)^2)/2):

    flap     m w_tt + (EI_f w'')'' - (T w')'                          = 0
    lag      m v_tt + (EI_l v'')'' - (T v')' - m Omega^2 v + 2 m Omega u_t = 0
    axial    m u_tt - (EA u')' - m Omega^2 u - 2 m Omega v_t            = 0
    torsion  I_p phi_tt - ((GJ + trapeze T k^2) phi')' + (m33 - m22) Omega^2 phi = 0

with k^2 = I_p/m the polar radius of gyration of the section, the trapeze term on or off. Hermite
cubics carry w, v and u, phi on 64 elements of four Gauss points; the gyroscopic pair is solved as a
first-order system. Optionally the lag is Timoshenko's, of shear stiffness kG (the benchmark's
21.67e6 N), by its shear angle as one more field. Frequencies over Omega_ref = 109.12 rad/s.

    python3 -I rotating_beam_model.py [--json out.json]
"""
import argparse
import json

import numpy as np
from scipy.linalg import eig, eigh

OMEGA_REF = 109.12
BEAM = dict(L=2.0, e=0.0, m=2.7, EA=70e6, EIf=583.33, EIl=58333.3, GJ=811.2, kG=21.67e6,
            m22=2.25e-5, m33=2.25e-3)
RATIOS = [0.1 * k for k in range(1, 13)]


def gauss(n=4):
    x, w = np.polynomial.legendre.leggauss(n)
    return 0.5 * (x + 1.0), 0.5 * w


def hermite(xi, h):
    """Hermite cubic shape functions on an element of length h, their first and second derivatives in x."""
    N = np.array([1 - 3 * xi ** 2 + 2 * xi ** 3, h * (xi - 2 * xi ** 2 + xi ** 3), 3 * xi ** 2 - 2 * xi ** 3,
                  h * (xi ** 3 - xi ** 2)])
    dN = np.array([-6 * xi + 6 * xi ** 2, h * (1 - 4 * xi + 3 * xi ** 2), 6 * xi - 6 * xi ** 2,
                   h * (3 * xi ** 2 - 2 * xi)]) / h
    d2N = np.array([-6 + 12 * xi, h * (-4 + 6 * xi), 6 - 12 * xi, h * (6 * xi - 2)]) / h ** 2
    return N, dN, d2N


def assemble(ne, L, forms):
    """Matrices of Hermite fields on ne elements: each form maps (x, N, dN, d2N) to an element matrix
    density; the clamp at x = 0 removes the root's value and slope."""
    n = 2 * (ne + 1)
    h = L / ne
    xi, w = gauss()
    mats = [np.zeros((n, n)) for _ in forms]
    for e in range(ne):
        idx = np.arange(2 * e, 2 * e + 4)
        for g in range(len(xi)):
            x = (e + xi[g]) * h
            N, dN, d2N = hermite(xi[g], h)
            for k, f in enumerate(forms):
                mats[k][np.ix_(idx, idx)] += w[g] * h * f(x, N, dN, d2N)
    keep = np.arange(2, n)
    return [M[np.ix_(keep, keep)] for M in mats]


def frequencies(ratio, beam=BEAM, ne=64, trapeze=False, shear=False):
    b = beam
    Om = ratio * OMEGA_REF
    L, e, m = b['L'], b['e'], b['m']
    T = lambda x: m * Om ** 2 * ((e + L) ** 2 - (e + x) ** 2) / 2.0
    Ip = b['m22'] + b['m33']
    k2 = Ip / m
    out = {}
    # flap
    K, M = assemble(ne, L, [lambda x, N, dN, d2N: b['EIf'] * np.outer(d2N, d2N) + T(x) * np.outer(dN, dN),
                            lambda x, N, dN, d2N: m * np.outer(N, N)])
    out['flap'] = np.sqrt(np.abs(eigh(K, M, eigvals_only=True))) / OMEGA_REF
    # torsion (Hermite carries phi too; the slope at the root is free, so only the value is clamped)
    Kt, Mt = assemble_free_slope(ne, L, [
        lambda x, N, dN, d2N: (b['GJ'] + (T(x) * k2 if trapeze else 0.0)) * np.outer(dN, dN)
        + (b['m33'] - b['m22']) * Om ** 2 * np.outer(N, N),
        lambda x, N, dN, d2N: Ip * np.outer(N, N)])
    out['torsion'] = np.sqrt(np.abs(eigh(Kt, Mt, eigvals_only=True))) / OMEGA_REF
    # lag with the axial stretch, coupled by Coriolis: a first-order system
    Kl, Ml = assemble(ne, L, [lambda x, N, dN, d2N: b['EIl'] * np.outer(d2N, d2N) + T(x) * np.outer(dN, dN)
                              - m * Om ** 2 * np.outer(N, N),
                              lambda x, N, dN, d2N: m * np.outer(N, N)])
    Ka, Ma = assemble_free_slope(ne, L, [lambda x, N, dN, d2N: b['EA'] * np.outer(dN, dN) - m * Om ** 2 * np.outer(N, N),
                                         lambda x, N, dN, d2N: m * np.outer(N, N)])
    # the coupling 2 m Omega integral of N_v N_u: lag rows read u_t, axial rows read -v_t
    Cvu = coupling(ne, L, m * 2.0 * Om)
    nl, na = Kl.shape[0], Ka.shape[0]
    Mg = np.block([[Ml, np.zeros((nl, na))], [np.zeros((na, nl)), Ma]])
    Kg = np.block([[Kl, np.zeros((nl, na))], [np.zeros((na, nl)), Ka]])
    G = np.block([[np.zeros((nl, nl)), Cvu], [-Cvu.T, np.zeros((na, na))]])
    n = nl + na
    A = np.block([[np.zeros((n, n)), np.eye(n)], [-np.linalg.solve(Mg, Kg), -np.linalg.solve(Mg, G)]])
    lam = np.linalg.eigvals(A)
    lam = lam[lam.imag > 1e-9]
    # name each by its kind: the lag modes are far below the axial ones for this beam
    om = np.sort(lam.imag) / OMEGA_REF
    out['inplane'] = om
    return out


def assemble_free_slope(ne, L, forms):
    """As assemble, the root's value alone clamped (a field of first derivatives, carried by Hermite)."""
    n = 2 * (ne + 1)
    h = L / ne
    xi, w = gauss()
    mats = [np.zeros((n, n)) for _ in forms]
    for e in range(ne):
        idx = np.arange(2 * e, 2 * e + 4)
        for g in range(len(xi)):
            x = (e + xi[g]) * h
            N, dN, d2N = hermite(xi[g], h)
            for k, f in enumerate(forms):
                mats[k][np.ix_(idx, idx)] += w[g] * h * f(x, N, dN, d2N)
    keep = np.arange(1, n)
    return [M[np.ix_(keep, keep)] for M in mats]


def coupling(ne, L, c):
    """c times the integral of N_v N_u, rows of v (value and slope clamped), columns of u (value)."""
    n = 2 * (ne + 1)
    h = L / ne
    xi, w = gauss()
    C = np.zeros((n, n))
    for e in range(ne):
        idx = np.arange(2 * e, 2 * e + 4)
        for g in range(len(xi)):
            N, _, _ = hermite(xi[g], h)
            C[np.ix_(idx, idx)] += w[g] * h * c * np.outer(N, N)
    return C[np.ix_(np.arange(2, n), np.arange(1, n))]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--json')
    ap.add_argument('--ne', type=int, default=64)
    a = ap.parse_args()
    rows = []
    for r in RATIOS:
        f0 = frequencies(r, ne=a.ne)
        f1 = frequencies(r, ne=a.ne, trapeze=True)
        row = {'ratio': r, 'flap': f0['flap'][:8].tolist(), 'inplane': f0['inplane'][:6].tolist(),
               'torsion': f0['torsion'][:3].tolist(), 'torsion_trapeze': f1['torsion'][:3].tolist()}
        rows.append(row)
        print('%.1f  flap %s\n     in-plane %s\n     torsion %s   with trapeze %s' % (
            r, ' '.join('%.5f' % v for v in row['flap'][:7]), ' '.join('%.5f' % v for v in row['inplane'][:4]),
            ' '.join('%.5f' % v for v in row['torsion'][:2]), ' '.join('%.5f' % v for v in row['torsion_trapeze'][:2])))
    if a.json:
        json.dump(rows, open(a.json, 'w'), indent=1)


if __name__ == '__main__':
    main()
