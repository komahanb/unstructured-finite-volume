"""The size of each term the calculus generates (derive_energy_terms.py) that the program does not have, in the model of
the program's complete terms (program_beam_model, about the stretched equilibrium): the model with the term against the
model without it, over the twelve speeds of the sweep.

    rotary inertia of bending   (m33 v_xt^2 + m22 w_xt^2)/2 in T, with the flap's centrifugal term m22 Omega^2 w_x^2/2
    warping inertia             rho Gamma (phi_xt^2 + Omega^2 phi_x^2)/2 in T
    gyroscopic flap and twist   m22 Omega (w_x phi_t - phi w_xt) in T, flap and torsion solved together, at the twelve
                                speeds and where flap 3 and torsion 1 cross
    Coriolis, for scale         m Omega (u v_t - v u_t) in T, which the program has: the lag with it against without it
    the linear placement        m22 Omega^2 phi^2/2 in T in place of the propeller moment, the kinetic energy of the
                                placement the program states, linear in the twist

    python3 -I frequency_shift_of_missing_terms.py <fan dir> <out.json>

Imported, it gives the model with each term on or off (equilibrium, flap, lag, torsion_forms, torsion, flap_torsion);
the importer's sys.argv[1] is then the fan directory, as for the models it reads.
"""
import json, sys
import numpy as np
from scipy.linalg import eigh

FAN = sys.argv[1]                                                     # the directory of the models
sys.path.insert(0, FAN)
import program_beam_model as sm                                       # noqa: E402
from rotating_beam_model import assemble, assemble_free_slope, coupling, hermite, gauss, BEAM, OMEGA_REF   # noqa: E402

b = BEAM
L, m, m22, m33 = b['L'], b['m'], b['m22'], b['m33']
RHO = m / sm.A
RATIOS = [0.1 * k for k in range(1, 13)]


def equilibrium(Om):
    return sm._EQ.get(Om) or sm._EQ.setdefault(Om, sm.equilibrium(Om, b))


def flap(r, rotary, ne=64):
    Om = r * OMEGA_REF
    e0, N0 = equilibrium(Om)
    ri = 1.0 if rotary else 0.0
    K, M = assemble(ne, L, [lambda x, N, dN, d2N: (b['EIf'] * (1 + e0(x)) ** 2 + N0(x) * sm.Iy / sm.A) * np.outer(d2N, d2N)
                            + (N0(x) - ri * m22 * Om ** 2) * np.outer(dN, dN),
                            lambda x, N, dN, d2N: m * np.outer(N, N) + ri * m22 * np.outer(dN, dN)])
    return np.sqrt(np.abs(eigh(K, M, eigvals_only=True)))[:6] / OMEGA_REF


def lag(r, rotary, ne=64, coriolis=True):
    Om = r * OMEGA_REF
    e0, N0 = equilibrium(Om)
    ri = 1.0 if rotary else 0.0
    Kl, Ml = assemble(ne, L, [lambda x, N, dN, d2N: (b['EIl'] * (1 + e0(x)) ** 2 + N0(x) * sm.Iz / sm.A) * np.outer(d2N, d2N)
                              + N0(x) * np.outer(dN, dN) - m * Om ** 2 * np.outer(N, N),
                              lambda x, N, dN, d2N: m * np.outer(N, N) + ri * m33 * np.outer(dN, dN)])
    Ka, Ma = assemble_free_slope(ne, L, [lambda x, N, dN, d2N: (b['EA'] * (1 + e0(x)) ** 2 + N0(x)) * np.outer(dN, dN)
                                         - m * Om ** 2 * np.outer(N, N),
                                         lambda x, N, dN, d2N: m * np.outer(N, N)])
    Cvu = coupling(ne, L, m * 2.0 * Om * (1.0 if coriolis else 0.0))
    nl, na = Kl.shape[0], Ka.shape[0]
    Mg = np.block([[Ml, np.zeros((nl, na))], [np.zeros((na, nl)), Ma]])
    Kg = np.block([[Kl, np.zeros((nl, na))], [np.zeros((na, nl)), Ka]])
    Gg = np.block([[np.zeros((nl, nl)), Cvu], [-Cvu.T, np.zeros((na, na))]])
    nn = nl + na
    lam = np.linalg.eigvals(np.block([[np.zeros((nn, nn)), np.eye(nn)], [-np.linalg.solve(Mg, Kg), -np.linalg.solve(Mg, Gg)]]))
    return np.sort(lam[lam.imag > 1e-9].imag)[:2] / OMEGA_REF


def torsion_forms(Om, warping_inertia=False, moment=None):
    """The program's complete torsion (alpha 1, beta 1, the warping restrained), the warping inertia and its centrifugal
    term on or off, and the coefficient of Omega^2 phi^2 in the potential replaced when moment is given."""
    e0, N0 = equilibrium(Om)
    wi = 1.0 if warping_inertia else 0.0
    k0 = (m33 - m22) if moment is None else moment
    return [lambda x, N, dN, d2N: (b['GJ'] * (1 + e0(x)) + N0(x) * sm.Ip / sm.A - wi * RHO * sm.GAMMA * Om ** 2) * np.outer(dN, dN)
            + sm.E * sm.GAMMA * (1 + e0(x)) ** 2 * np.outer(d2N, d2N) + k0 * Om ** 2 * np.outer(N, N),
            lambda x, N, dN, d2N: (m22 + m33) * np.outer(N, N) + wi * RHO * sm.GAMMA * np.outer(dN, dN)]


def torsion(r, ne=256, **kw):
    Kt, Mt = assemble(ne, L, torsion_forms(r * OMEGA_REF, **kw))
    return np.sqrt(np.abs(eigh(Kt, Mt, eigvals_only=True)))[:2] / OMEGA_REF


def flap_torsion(r, gyroscopic, ne=128):
    """Flap and torsion on one mesh, solved together, the gyroscopic pair m22 Omega (w_x phi_t - phi w_xt) on or off:
    M q_tt + G q_t + K q = 0 with G = [[0, -2C], [2C^T, 0]], C = m22 Omega times the integral of N_w' N_phi."""
    Om = r * OMEGA_REF
    e0, N0 = equilibrium(Om)
    Kf, Mf = assemble(ne, L, [lambda x, N, dN, d2N: (b['EIf'] * (1 + e0(x)) ** 2 + N0(x) * sm.Iy / sm.A) * np.outer(d2N, d2N)
                              + N0(x) * np.outer(dN, dN), lambda x, N, dN, d2N: m * np.outer(N, N)])
    Kt, Mt = assemble(ne, L, torsion_forms(Om))
    n = 2 * (ne + 1)
    hh = L / ne
    xi, w = gauss()
    C = np.zeros((n, n))
    for e in range(ne):
        idx = np.arange(2 * e, 2 * e + 4)
        for g in range(len(xi)):
            N, dN, _ = hermite(xi[g], hh)
            C[np.ix_(idx, idx)] += w[g] * hh * m22 * Om * np.outer(dN, N)
    keep = np.arange(2, n)
    C = (C if gyroscopic else 0.0 * C)[np.ix_(keep, keep)]
    nf, nt = Kf.shape[0], Kt.shape[0]
    M = np.block([[Mf, np.zeros((nf, nt))], [np.zeros((nt, nf)), Mt]])
    K = np.block([[Kf, np.zeros((nf, nt))], [np.zeros((nt, nf)), Kt]])
    Gm = np.block([[np.zeros((nf, nf)), -2.0 * C], [2.0 * C.T, np.zeros((nt, nt))]])
    nn = nf + nt
    lam = np.linalg.eigvals(np.block([[np.zeros((nn, nn)), np.eye(nn)], [-np.linalg.solve(M, K), -np.linalg.solve(M, Gm)]]))
    return np.sort(lam[lam.imag > 1e-9].imag)[:10] / OMEGA_REF


rel = lambda a, b: np.abs(np.asarray(a) - np.asarray(b)) / np.asarray(b)

if __name__ == '__main__':
    OUT = sys.argv[2]
    out = {}
    rows = []
    for r in RATIOS:
        fl0, fl1 = flap(r, False), flap(r, True)
        lg0, lg1, lgc = lag(r, False), lag(r, True), lag(r, False, coriolis=False)
        t0, tw = torsion(r), torsion(r, warping_inertia=True)
        tl = torsion(r, moment=-m22)                     # the linear placement's kinetic energy: -m22 in place of m33 - m22
        g0, g1 = flap_torsion(r, False), flap_torsion(r, True)
        rows.append({'ratio': r, 'rotary_flap': rel(fl1, fl0).max(), 'rotary_flap6': rel(fl1, fl0)[5],
                     'rotary_lag1': rel(lg1, lg0)[0], 'rotary_lag2': rel(lg1, lg0)[1],
                     'coriolis_lag1': rel(lg0, lgc)[0], 'coriolis_lag2': rel(lg0, lgc)[1],
                     'warping_inertia': rel(tw, t0).max(), 'gyroscopic': rel(g1, g0).max(),
                     'linear_placement_t1': (tl[0] - t0[0]) / t0[0], 'linear_placement_t2': (tl[1] - t0[1]) / t0[1]})
        print('%.1f rotary: flap %.2e lag %.2e %.2e; warping inertia %.1e; gyroscopic %.1e; linear placement %+.3f%% %+.3f%%'
              % (r, rows[-1]['rotary_flap'], rows[-1]['rotary_lag1'], rows[-1]['rotary_lag2'], rows[-1]['warping_inertia'],
                 rows[-1]['gyroscopic'], 100 * rows[-1]['linear_placement_t1'], 100 * rows[-1]['linear_placement_t2']))
    for k in rows[0]:
        if k != 'ratio':
            out[k] = {'greatest': max(abs(q[k]) for q in rows), 'at_ref': next(q[k] for q in rows if abs(q['ratio'] - 1.0) < 1e-9)}
    out['rows'] = rows
    # the gyroscopic pair acts most where flap 3 and torsion 1 cross, near Omega_ref: the speed of the crossing on the coupled
    # model's own mesh, and the split the pair makes there
    from scipy.optimize import brentq                                    # noqa: E402
    cross = brentq(lambda r: flap(r, False, ne=128)[2] - torsion(r, ne=128)[0], 0.8, 1.2, xtol=1e-10)
    split = rel(flap_torsion(cross, True), flap_torsion(cross, False)).max()
    out['gyroscopic_crossing'] = {'ratio': cross, 'greatest': split}
    print('flap 3 and torsion 1 cross at %.6f Omega_ref, where the gyroscopic pair moves a frequency by %.2e' % (cross, split))
    json.dump(out, open(OUT, 'w'), indent=1)
    print('wrote', OUT)
