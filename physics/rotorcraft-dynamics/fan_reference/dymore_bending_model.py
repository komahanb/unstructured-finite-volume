"""DYMORE's terms for the benchmark strip's bending: Timoshenko's beam, shear stiffness kG and the rotary inertia of the
section, in flap and in lag (the lag coupled to the axial stretch by Coriolis), on the hub turning at Omega.

    flap   w, theta:  EI_f theta'^2 + kG (w' - theta)^2 + T w'^2 - m22 Omega^2 theta^2;  m w_t^2 + m22 theta_t^2
    lag    v, psi:    EI_l psi'^2 + kG (v' - psi)^2 + T v'^2 - m Omega^2 v^2;           m v_t^2 + m33 psi_t^2
    axial  u:         EA u'^2 - m Omega^2 u^2;  m u_t^2;  Coriolis 2 m Omega (u_t v - v_t u)

Hermite cubics carry every field, the root's values clamped and its slopes free. Frequencies over Omega_ref."""
import sys
import numpy as np
from scipy.linalg import eigh
sys.path.insert(0, sys.argv[1] if len(sys.argv) > 1 and not sys.argv[1].startswith('-') else '.')
from rotating_beam_model import hermite, gauss, BEAM, OMEGA_REF, coupling, assemble_free_slope

def two_field(ne, L, k):
    """The stiffness and mass of a displacement a and a rotation b, each Hermite with its root value clamped; k holds
    the coefficients as functions of x: EI, kG, T, ca (on a^2), cb (on b^2), ma, mb."""
    n = 2 * (ne + 1)
    h = L / ne
    xi, w = gauss()
    K = np.zeros((2 * n, 2 * n))
    M = np.zeros((2 * n, 2 * n))
    for e in range(ne):
        ia = np.arange(2 * e, 2 * e + 4)
        ib = ia + n
        for g in range(len(xi)):
            x = (e + xi[g]) * h
            N, dN, _ = hermite(xi[g], h)
            c = w[g] * h
            K[np.ix_(ia, ia)] += c * ((k['kG'] + k['T'](x)) * np.outer(dN, dN) + k['ca'] * np.outer(N, N))
            K[np.ix_(ia, ib)] += c * (-k['kG'] * np.outer(dN, N))
            K[np.ix_(ib, ia)] += c * (-k['kG'] * np.outer(N, dN))
            K[np.ix_(ib, ib)] += c * (k['EI'] * np.outer(dN, dN) + (k['kG'] + k['cb']) * np.outer(N, N))
            M[np.ix_(ia, ia)] += c * k['ma'] * np.outer(N, N)
            M[np.ix_(ib, ib)] += c * k['mb'] * np.outer(N, N)
    keep = np.setdiff1d(np.arange(2 * n), [0, n])
    return K[np.ix_(keep, keep)], M[np.ix_(keep, keep)], keep, n

def frequencies(ratio, b=BEAM, ne=64):
    Om = ratio * OMEGA_REF
    L, m = b['L'], b['m']
    T = lambda x: m * Om ** 2 * (L ** 2 - x ** 2) / 2.0
    # flap
    K, M, _, _ = two_field(ne, L, dict(EI=b['EIf'], kG=b['kG'], T=T, ca=0.0, cb=-b['m22'] * Om ** 2, ma=m, mb=b['m22']))
    flap = np.sqrt(np.abs(eigh(K, M, eigvals_only=True))) / OMEGA_REF
    # lag with the axial stretch
    Kl, Ml, keep, n = two_field(ne, L, dict(EI=b['EIl'], kG=b['kG'], T=T, ca=-m * Om ** 2, cb=0.0, ma=m, mb=b['m33']))
    Ka, Ma = assemble_free_slope(ne, L, [lambda x, N, dN, d2N: b['EA'] * np.outer(dN, dN) - m * Om ** 2 * np.outer(N, N),
                                         lambda x, N, dN, d2N: m * np.outer(N, N)])
    # Coriolis: the rows of v read u_t; the rotation psi takes no part
    C = np.zeros((2 * n, Ka.shape[0]))
    Cvu = coupling(ne, L, m * 2.0 * Om)              # rows of v with value and slope clamped, columns of u by value
    C[2:n, :] = Cvu                                  # v rows from the slope of the root on (index 1 is v'(0), kept free)
    # coupling() drops v's value and slope at the root; restore v'(0)'s row
    full = np.zeros((n, n))
    h = L / ne
    xi, w = gauss()
    for e in range(ne):
        idx = np.arange(2 * e, 2 * e + 4)
        for g in range(len(xi)):
            N, _, _ = hermite(xi[g], h)
            full[np.ix_(idx, idx)] += w[g] * h * m * 2.0 * Om * np.outer(N, N)
    C[:n, :] = full[:, 1:]
    C = C[keep]
    nl, na = Kl.shape[0], Ka.shape[0]
    Mg = np.block([[Ml, np.zeros((nl, na))], [np.zeros((na, nl)), Ma]])
    Kg = np.block([[Kl, np.zeros((nl, na))], [np.zeros((na, nl)), Ka]])
    G = np.block([[np.zeros((nl, nl)), C], [-C.T, np.zeros((na, na))]])
    nn = nl + na
    A = np.block([[np.zeros((nn, nn)), np.eye(nn)], [-np.linalg.solve(Mg, Kg), -np.linalg.solve(Mg, G)]])
    lam = np.linalg.eigvals(A)
    inplane = np.sort(lam[lam.imag > 1e-9].imag) / OMEGA_REF
    return {'flap': flap, 'inplane': inplane}

if __name__ == '__main__':
    import json
    d = np.loadtxt('/home/komahan/_git/tacs/examples/rotating_beam/dymore_freq.dat')
    for j, r in enumerate(d[0]):
        f = frequencies(r)
        print('%.1f flap %s | lag %s' % (r, ' '.join('%.5f' % v for v in f['flap'][:6]), ' '.join('%.5f' % v for v in f['inplane'][:2])))
