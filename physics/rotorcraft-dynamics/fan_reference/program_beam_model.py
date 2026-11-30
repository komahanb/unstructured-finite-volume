"""The program's terms about the stretched equilibrium. The program's strain is Green's, E11 = u' + (u'^2 + v'^2 + w'^2)/2
with the beam's displacement field inside it, and its material is linear in that strain (Saint-Venant-Kirchhoff). About
an equilibrium of axial strain e0(x) the quadratic energy of a section is, to first order in e0,

    flap     [EI_f (1 + e0)^2 + N0 I_y/A] w''^2 + N0 w'^2
    lag      [EI_l (1 + e0)^2 + N0 I_z/A] v''^2 + N0 v'^2 - m Omega^2 v^2
    axial    [EA (1 + e0)^2 + N0] u'^2 - m Omega^2 u^2,    Coriolis 2 m Omega (u_t v - v_t u)
    torsion  [GJ (1 + e0) + N0 I_p/A] phi'^2 + E Gamma (1 + e0)^2 phi''^2 + (beta m33 - gamma m22) Omega^2 phi^2

with N0 = EA (e0 + e0^2/2) the second Piola-Kirchhoff force, and the equilibrium d/dx[(1 + e0) N0] = -m Omega^2 (x + u0).
The linear models of the page take e0 = 0 and N0 = T = m Omega^2 (L^2 - x^2)/2.

    python3 -I program_beam_model.py <fan dir> <fan.json>
"""
import sys, json
import numpy as np
from scipy.linalg import eigh
FAN = sys.argv[1]
sys.path.insert(0, FAN)
from rotating_beam_model import assemble, assemble_free_slope, coupling, BEAM, OMEGA_REF

c, h, E = 0.1, 0.01, 7e10
A = c * h
Iy, Iz = c * h ** 3 / 12, c ** 3 * h / 12          # flap (about the chord) and lag (about the thickness)
Ip = Iy + Iz
GAMMA = c ** 3 * h ** 3 / 144.0


def equilibrium(Om, b=BEAM, n=4001):
    """The stretched equilibrium on a fine grid: e0, u0 and N0, by fixed point on the radius x + u0."""
    L, m, EA = b['L'], b['m'], b['EA']
    x = np.linspace(0, L, n)
    u0 = np.zeros(n)
    for _ in range(30):
        q = m * Om ** 2 * (x + u0)                          # the centrifugal load per unit length
        P = np.concatenate([np.cumsum(((q[1:] + q[:-1]) / 2 * np.diff(x))[::-1])[::-1], [0.0]])   # integral from x to L
        e0 = P / EA                                         # (1 + e)(e + e^2/2) EA = P, by Newton at every point
        for _ in range(20):
            e0 = e0 - ((1 + e0) * (e0 + e0 * e0 / 2) * EA - P) / ((1 + 2 * e0 + 1.5 * e0 * e0) * EA)
        u0 = np.concatenate([[0.0], np.cumsum((e0[1:] + e0[:-1]) / 2 * np.diff(x))])
    N0 = EA * (e0 + e0 ** 2 / 2)
    return (lambda s: np.interp(s, x, e0)), (lambda s: np.interp(s, x, N0))


_EQ = {}


def torsion(ratio, alpha=1.0, beta=0.0, stretched=True, b=BEAM, ne=256, warping=True):
    """The program's torsion about the stretched equilibrium, the trapeze term scaled by alpha and the propeller moment
    (m33 - m22) Omega^2 phi^2 by beta: the program's own terms before the closure of aa7592a are alpha 1, beta 0; the
    complete law, the program's since that closure, alpha 1, beta 1. warping=False removes the warping restraint with
    its root condition: no E Gamma term, and the slope at the root free."""
    Om = ratio * OMEGA_REF
    L, m = b['L'], b['m']
    if stretched:
        e0, N0 = _EQ.get(Om) or _EQ.setdefault(Om, equilibrium(Om, b))
    else:
        e0, N0 = (lambda s: 0.0), (lambda s: m * Om ** 2 * (L ** 2 - s ** 2) / 2.0)
    restraint = GAMMA if warping else 0.0
    Kt, Mt = (assemble if warping else assemble_free_slope)(
        ne, L, [lambda x, N, dN, d2N: (b['GJ'] * (1 + e0(x)) + alpha * N0(x) * Ip / A) * np.outer(dN, dN)
                + E * restraint * (1 + e0(x)) ** 2 * np.outer(d2N, d2N)
                + beta * (b['m33'] - b['m22']) * Om ** 2 * np.outer(N, N),
                lambda x, N, dN, d2N: (b['m22'] + b['m33']) * np.outer(N, N)])
    return np.sqrt(np.abs(eigh(Kt, Mt, eigvals_only=True))) / OMEGA_REF


def frequencies(ratio, stretched=True, b=BEAM, ne=64, beta=0.0, gamma=1.0):
    Om = ratio * OMEGA_REF
    L, m = b['L'], b['m']
    if stretched:
        e0, N0 = _EQ.get(Om) or _EQ.setdefault(Om, equilibrium(Om, b))
    else:
        e0, N0 = (lambda s: 0.0), (lambda s: m * Om ** 2 * (L ** 2 - s ** 2) / 2.0)
    g = 1.0 if stretched else 0.0                           # the linear model keeps T in the tension terms alone
    out = {}
    K, M = assemble(ne, L, [lambda x, N, dN, d2N: (b['EIf'] * (1 + e0(x)) ** 2 + g * N0(x) * Iy / A) * np.outer(d2N, d2N)
                            + N0(x) * np.outer(dN, dN),
                            lambda x, N, dN, d2N: m * np.outer(N, N)])
    out['flap'] = np.sqrt(np.abs(eigh(K, M, eigvals_only=True))) / OMEGA_REF
    Kl, Ml = assemble(ne, L, [lambda x, N, dN, d2N: (b['EIl'] * (1 + e0(x)) ** 2 + g * N0(x) * Iz / A) * np.outer(d2N, d2N)
                              + N0(x) * np.outer(dN, dN) - m * Om ** 2 * np.outer(N, N),
                              lambda x, N, dN, d2N: m * np.outer(N, N)])
    Ka, Ma = assemble_free_slope(ne, L, [lambda x, N, dN, d2N: (b['EA'] * (1 + e0(x)) ** 2 + g * N0(x)) * np.outer(dN, dN)
                                         - m * Om ** 2 * np.outer(N, N),
                                         lambda x, N, dN, d2N: m * np.outer(N, N)])
    Cvu = coupling(ne, L, m * 2.0 * Om)
    nl, na = Kl.shape[0], Ka.shape[0]
    Mg = np.block([[Ml, np.zeros((nl, na))], [np.zeros((na, nl)), Ma]])
    Kg = np.block([[Kl, np.zeros((nl, na))], [np.zeros((na, nl)), Ka]])
    G = np.block([[np.zeros((nl, nl)), Cvu], [-Cvu.T, np.zeros((na, na))]])
    nn = nl + na
    Asys = np.block([[np.zeros((nn, nn)), np.eye(nn)], [-np.linalg.solve(Mg, Kg), -np.linalg.solve(Mg, G)]])
    lam = np.linalg.eigvals(Asys)
    out['inplane'] = np.sort(lam[lam.imag > 1e-9].imag) / OMEGA_REF
    # torsion with the warping restrained at the root (Hermite carries phi; value and slope clamped)
    Kt, Mt = assemble(4 * ne, L, [lambda x, N, dN, d2N: (b['GJ'] * (1 + e0(x)) + N0(x) * Ip / A) * np.outer(dN, dN)
                                  + E * GAMMA * (1 + e0(x)) ** 2 * np.outer(d2N, d2N)
                                  + (beta * b['m33'] - gamma * b['m22']) * Om ** 2 * np.outer(N, N),
                                  lambda x, N, dN, d2N: (b['m22'] + b['m33']) * np.outer(N, N)])
    out['torsion'] = np.sqrt(np.abs(eigh(Kt, Mt, eigvals_only=True))) / OMEGA_REF
    return out


if __name__ == '__main__':
    F = json.load(open(sys.argv[2]))
    pick = lambda f, nm: {'flap': lambda k: f['flap'][k - 1], 'lag': lambda k: f['inplane'][k - 1],
                          'torsion': lambda k: f['torsion'][k - 1]}[nm.split()[0]](int(nm.split()[1]))
    extreme = {}
    for p in F['program']:
        r = p['ratio']
        lin, st = frequencies(r, False), frequencies(r, True)
        st0 = frequencies(r, True, gamma=0.0)
        row = []
        for mo in p['modes']:
            nm = mo['name']
            if nm.split()[0] not in ('flap', 'lag', 'torsion') or int(nm.split()[1]) > 6:
                continue
            P, ML, MS = mo['f'], pick(lin, nm), pick(st, nm)
            MS0 = pick(st0, nm)
            row.append('%s %+.3f/%+.4f%s' % (nm, 100 * (P - ML) / ML, 100 * (P - MS) / MS,
                                              (' (no m22 %+.4f)' % (100 * (P - MS0) / MS0)) if nm.startswith('torsion') else ''))
            fam = nm.split()[0]
            extreme[fam] = max(extreme.get(fam, 0), abs(P - MS) / MS)
        print('%.1f  ' % r + '  '.join(row))
    print('greatest |program - stretched model|:', {k: '%.4f%%' % (100 * v) for k, v in extreme.items()})
