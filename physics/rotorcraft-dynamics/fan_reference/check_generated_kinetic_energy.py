"""Checks the kinetic energy generated from the beam's placement on the rotating strip at Omega_ref, mode by mode.

The program's beam of the generated laws forms both of its energies from one placement x(X) of the blade's material
points: the strain energy from Green's strain of the placement and, since commit 968c601, the kinetic energy from the
rate of the placement, each integrated over the section. Its section is twisted by phi, then turned by the slopes w_x
and v_x, to the second order. The kinetic energy then contains terms the hand-written one lacked: the rotary inertia of
bending with the flap's centrifugal term, the warping inertia and the gyroscopic pair of flap and twist.

This script compares two shifts for each mode:
- the program's, the frequency of the build with the generated kinetic energy against the installed program's (the
  hand-written kinetic energy), both read from their ringing records by extract_natural_frequencies.py;
- the reference model's, the model of the program's terms (program_beam_model) with those terms against the same model
  without them; flap and torsion are solved together and the lag with its stretch, as in
  frequency_shift_of_missing_terms.py.

If the program generates and solves the terms, the two shifts agree. Writes the table as text and json.

    python3 -I check_generated_kinetic_energy.py <this directory> <installed modes.json> <generated modes.json> <out.json>

Imported, it gives named(path), the modes of a run by name, and flap_and_torsion(generated, ratio), the reference model's
flap and torsion at any speed; the importer's sys.argv[1] is then this directory.
"""
import json, os, sys
import numpy as np

FAN = sys.argv[1]                                     # the directory of the models
sys.path.insert(0, FAN)
import frequency_shift_of_missing_terms as fs        # noqa: E402
from rotating_beam_model import assemble, hermite, gauss, OMEGA_REF   # noqa: E402

FIELDS = {'u': 'axial', 'v': 'lag', 'w': 'flap', 'phi': 'torsion'}
NE = 128                                              # elements of the coupled flap and torsion


def named(path):
    """The modes of a run (extract_natural_frequencies.py's json), named by the field of most kinetic energy and
    numbered within it: name -> (frequency per revolution, largest share)."""
    run = json.load(open(path))[0]
    out, count = {}, {}
    for m in run['modes']:
        k = FIELDS[m['field']]
        count[k] = count.get(k, 0) + 1
        out['%s %d' % (k, count[k])] = (m['omega'] / OMEGA_REF, max(m['share'].values()))
    return out


def flap_and_torsion(generated, ratio=1.0):
    """Flap and torsion of the reference model on one mesh at ratio times Omega_ref, solved together: with generated, the
    rotary inertia of flap and its centrifugal term, the warping inertia and the gyroscopic pair
    m22 Omega (w_x phi_t - phi w_xt) added. Each mode is named by the family that bears most of its kinetic energy, and
    its frequency is given over Omega_ref."""
    b, m, m22, L = fs.b, fs.m, fs.m22, fs.L
    sm = fs.sm
    Om = ratio * OMEGA_REF
    e0, N0 = fs.equilibrium(Om)
    g = 1.0 if generated else 0.0
    Kf, Mf = assemble(NE, L, [lambda x, N, dN, d2N: (b['EIf'] * (1 + e0(x)) ** 2 + N0(x) * sm.Iy / sm.A) * np.outer(d2N, d2N)
                              + (N0(x) - g * m22 * Om ** 2) * np.outer(dN, dN),
                              lambda x, N, dN, d2N: m * np.outer(N, N) + g * m22 * np.outer(dN, dN)])
    Kt, Mt = assemble(NE, L, fs.torsion_forms(Om, warping_inertia=generated))
    n = 2 * (NE + 1)
    hh = L / NE
    xi, w = gauss()
    C = np.zeros((n, n))
    for e in range(NE):
        idx = np.arange(2 * e, 2 * e + 4)
        for q in range(len(xi)):
            N, dN, _ = hermite(xi[q], hh)
            C[np.ix_(idx, idx)] += w[q] * hh * m22 * Om * np.outer(dN, N)
    keep = np.arange(2, n)
    C = g * C[np.ix_(keep, keep)]
    nf, nt = Kf.shape[0], Kt.shape[0]
    M = np.block([[Mf, np.zeros((nf, nt))], [np.zeros((nt, nf)), Mt]])
    K = np.block([[Kf, np.zeros((nf, nt))], [np.zeros((nt, nf)), Kt]])
    G = np.block([[np.zeros((nf, nf)), -2.0 * C], [2.0 * C.T, np.zeros((nt, nt))]])
    nn = nf + nt
    lam, vec = np.linalg.eig(np.block([[np.zeros((nn, nn)), np.eye(nn)], [-np.linalg.solve(M, K), -np.linalg.solve(M, G)]]))
    up = lam.imag > 1e-9
    lam, vec = lam[up], vec[:, up]
    order = np.argsort(lam.imag)
    lam, vec = lam[order], vec[:, order]
    out, count = {}, {'flap': 0, 'torsion': 0}
    for j in range(10):
        rate = lam[j] * vec[:nn, j]
        ef = np.real(np.conj(rate[:nf]) @ Mf @ rate[:nf])
        et = np.real(np.conj(rate[nf:]) @ Mt @ rate[nf:])
        k = 'flap' if ef > et else 'torsion'
        count[k] += 1
        out['%s %d' % (k, count[k])] = (lam[j].imag / OMEGA_REF, max(ef, et) / (ef + et))
    return out


if __name__ == '__main__':
    INSTALLED, GENERATED, OUT = sys.argv[2:5]
    installed, generated = named(INSTALLED), named(GENERATED)
    base, full = flap_and_torsion(False), flap_and_torsion(True)
    lag0, lag1 = fs.lag(1.0, False), fs.lag(1.0, True)
    for j, k in enumerate(['lag 1', 'lag 2']):
        base[k], full[k] = (lag0[j], 1.0), (lag1[j], 1.0)
    rows = []
    for k in installed:
        if k not in generated or k not in base or k not in full:
            continue
        rows.append({'mode': k, 'installed': installed[k][0], 'generated': generated[k][0],
                     'program_shift': (generated[k][0] - installed[k][0]) / installed[k][0],
                     'model_shift': (full[k][0] - base[k][0]) / base[k][0], 'share': generated[k][1]})
    lines = ['%-10s %12s %12s %14s %14s %12s' % ('mode', 'installed', 'generated', 'program shift', 'model shift', 'difference')]
    for r in rows:
        lines.append('%-10s %12.7f %12.7f %+14.3e %+14.3e %+12.1e' % (r['mode'], r['installed'], r['generated'], r['program_shift'],
                                                                        r['model_shift'], r['program_shift'] - r['model_shift']))
    print('\n'.join(lines))
    json.dump({'ratio': 1.0, 'omega_ref': OMEGA_REF, 'installed': os.path.relpath(INSTALLED, FAN),
               'generated': os.path.relpath(GENERATED, FAN), 'rows': rows}, open(OUT, 'w'), indent=1)
    print('wrote', OUT)
