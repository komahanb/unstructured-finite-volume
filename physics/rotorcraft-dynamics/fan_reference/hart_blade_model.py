"""The model of the program's terms for the blade of the recorded fan plot (fan_real_life.json): a uniform solid beam
with HART-II's radius, root cut-out and chord, clamped at its cap's outer face, r = 0.44 m, to its tip at 2.0 m, of a
solid rectangle 0.121 m by 0.02 m, density 2500 kg/m^3, modulus 70 GPa and Poisson's ratio 0.3, under the generated
laws. It is not HART-II's blade, whose section, mass and stiffness differ.

The terms are those of program_beam_model.py, which modelled the benchmark's strip clamped at the axis, with the
root moved out to r0: the centrifugal load m Omega^2 (r0 + x + u0) and its stretched equilibrium,

    flap     [EI_f (1 + e0)^2 + N0 I_y/A] w''^2 + N0 w'^2
    lag      [EI_l (1 + e0)^2 + N0 I_z/A] v''^2 + N0 v'^2 - m Omega^2 v^2,   Coriolis with the axial stretch
    torsion  [GJ (1 + e0) + N0 I_p/A] phi'^2 + E Gamma (1 + e0)^2 phi''^2 + (m33 - m22) Omega^2 phi^2

with the torsion constant J and the warping constant Gamma of the generated laws, the warping restrained at the root,
and the propeller moment complete (the closure aa7592a). The recorded sweep's program warped the section as a thin
strip, -y z phi_x, so that J = c t^3/3 and Gamma = c^3 t^3/144; since the fix of 2026-12-01 the program finds the
warping by the section's stationarity (elastic_hypotheses.f90, twist_constants), J and Gamma within 1e-4 of
Saint-Venant's series, which found=True models with the same Ritz system (twist_gap_model.py). With rotary=True it adds the kinetic energy of the section turned by its slopes, rho I_y w_x_t^2 / 2 and
rho I_z v_x_t^2 / 2 (the rotary inertia of bending) and rho I_y Omega^2 w_x^2 / 2 (the flap slope turning the section's
thickness out of the plane of rotation), which the placement turned to second order gives (968c601).

    python3 -I hart_blade_model.py [fan_real_life.json]

prints each recorded frequency against the model of the thin strip's constants, without and with the rotary terms,
then the torsion of the warping found against it.
"""
import json
import os
import sys

import numpy as np
from scipy.linalg import eigh

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from rotating_beam_model import assemble, assemble_free_slope, coupling, OMEGA_REF  # noqa: E402
from twist_gap_model import found_constants  # noqa: E402

R0, TIP = 0.44, 2.0
L = TIP - R0
c, t, E, NU, RHO = 0.121, 0.02, 7e10, 0.3, 2500.0
G = E / (2.0 * (1.0 + NU))
A = c * t
Iy, Iz = c * t ** 3 / 12.0, t * c ** 3 / 12.0       # flap (about the chord) and lag (about the thickness)
Ip = Iy + Iz
J = c * t ** 3 / 3.0                                 # the thin strip's, the section warped by -y z phi_x
GAMMA = c ** 3 * t ** 3 / 144.0
J_FOUND, GAMMA_FOUND = (k * s for k, s in zip(found_constants(c / t), (c * t ** 3, c ** 3 * t ** 3)))
B = dict(m=RHO * A, EA=E * A, EIf=E * Iy, EIl=E * Iz, GJ=G * J, m22=RHO * Iy, m33=RHO * Iz)


def equilibrium(Om, n=4001):
    """The stretched equilibrium: e0 and N0 along the span, by fixed point on the radius r0 + x + u0."""
    m, EA = B['m'], B['EA']
    x = np.linspace(0.0, L, n)
    u0 = np.zeros(n)
    for _ in range(30):
        q = m * Om ** 2 * (R0 + x + u0)
        P = np.concatenate([np.cumsum(((q[1:] + q[:-1]) / 2 * np.diff(x))[::-1])[::-1], [0.0]])
        e0 = P / EA
        for _ in range(20):
            e0 = e0 - ((1 + e0) * (e0 + e0 * e0 / 2) * EA - P) / ((1 + 2 * e0 + 1.5 * e0 * e0) * EA)
        u0 = np.concatenate([[0.0], np.cumsum((e0[1:] + e0[:-1]) / 2 * np.diff(x))])
    N0 = EA * (e0 + e0 ** 2 / 2)
    return (lambda s: np.interp(s, x, e0)), (lambda s: np.interp(s, x, N0))


def frequencies(ratio, ne=64, rotary=True, found=False):
    """The natural frequencies over Omega_ref: flap, in-plane (lag below the axial modes) and torsion; with found, the
    torsion of the warping found by the section's stationarity instead of the thin strip's."""
    Om = ratio * OMEGA_REF
    GJ, gamma = (G * J_FOUND, GAMMA_FOUND) if found else (B['GJ'], GAMMA)
    m = B['m']
    ry = 1.0 if rotary else 0.0
    e0, N0 = equilibrium(Om)
    out = {}
    K, M = assemble(ne, L, [lambda x, N, dN, d2N: (B['EIf'] * (1 + e0(x)) ** 2 + N0(x) * Iy / A) * np.outer(d2N, d2N)
                            + (N0(x) - ry * B['m22'] * Om ** 2) * np.outer(dN, dN),
                            lambda x, N, dN, d2N: m * np.outer(N, N) + ry * B['m22'] * np.outer(dN, dN)])
    out['flap'] = np.sqrt(np.abs(eigh(K, M, eigvals_only=True))) / OMEGA_REF
    Kl, Ml = assemble(ne, L, [lambda x, N, dN, d2N: (B['EIl'] * (1 + e0(x)) ** 2 + N0(x) * Iz / A) * np.outer(d2N, d2N)
                              + N0(x) * np.outer(dN, dN) - m * Om ** 2 * np.outer(N, N),
                              lambda x, N, dN, d2N: m * np.outer(N, N) + ry * B['m33'] * np.outer(dN, dN)])
    Ka, Ma = assemble_free_slope(ne, L, [lambda x, N, dN, d2N: (B['EA'] * (1 + e0(x)) ** 2 + N0(x)) * np.outer(dN, dN)
                                         - m * Om ** 2 * np.outer(N, N),
                                         lambda x, N, dN, d2N: m * np.outer(N, N)])
    Cvu = coupling(ne, L, m * 2.0 * Om)
    nl, na = Kl.shape[0], Ka.shape[0]
    Mg = np.block([[Ml, np.zeros((nl, na))], [np.zeros((na, nl)), Ma]])
    Kg = np.block([[Kl, np.zeros((nl, na))], [np.zeros((na, nl)), Ka]])
    Gy = np.block([[np.zeros((nl, nl)), Cvu], [-Cvu.T, np.zeros((na, na))]])
    nn = nl + na
    S = np.block([[np.zeros((nn, nn)), np.eye(nn)], [-np.linalg.solve(Mg, Kg), -np.linalg.solve(Mg, Gy)]])
    lam = np.linalg.eigvals(S)
    out['inplane'] = np.sort(lam[lam.imag > 1e-9].imag) / OMEGA_REF
    Kt, Mt = assemble(4 * ne, L, [lambda x, N, dN, d2N: (GJ * (1 + e0(x)) + N0(x) * Ip / A) * np.outer(dN, dN)
                                  + E * gamma * (1 + e0(x)) ** 2 * np.outer(d2N, d2N)
                                  + (B['m33'] - B['m22']) * Om ** 2 * np.outer(N, N),
                                  lambda x, N, dN, d2N: (B['m22'] + B['m33']) * np.outer(N, N)])
    out['torsion'] = np.sqrt(np.abs(eigh(Kt, Mt, eigvals_only=True))) / OMEGA_REF
    return out


def pick(f, name):
    kind, k = name.split()
    return {'flap': f['flap'], 'lag': f['inplane'], 'torsion': f['torsion']}[kind][int(k) - 1]


if __name__ == '__main__':
    fan = json.load(open(sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, 'fan_real_life.json')))
    for rotary in (False, True):
        print('the model %s the kinetic energy of the section turned by its slopes' % ('with' if rotary else 'without'))
        largest = {}
        for row in fan['speeds']:
            if not row['modes']:
                continue
            f = frequencies(row['ratio'], rotary=rotary)
            cells = []
            for md in row['modes']:
                if md['name'].split()[0] not in ('flap', 'lag', 'torsion'):
                    continue
                ref = pick(f, md['name'])
                d = 100.0 * (md['f'] / ref - 1.0)
                cells.append('%s %.5f/%.5f %+.3f%%' % (md['name'], md['f'], ref, d))
                if abs(d) > abs(largest.get(md['name'], 0.0)):
                    largest[md['name']] = d
            print('%.1f  ' % row['ratio'] + ' | '.join(cells))
        print('largest differences, per cent:', ', '.join('%s %+.3f' % kv for kv in sorted(largest.items())))
    print('the torsion of the warping found against the thin strip\'s, per cent, with the rotary terms: J %.5f and Gamma '
          '%.5f of the strip\'s' % (J_FOUND / J, GAMMA_FOUND / GAMMA))
    for ratio in (0.0, 0.3, 0.6, 0.9, 1.2):
        strip, found = frequencies(ratio)['torsion'], frequencies(ratio, found=True)['torsion']
        print('%.1f  torsion 1 %+.3f  torsion 2 %+.3f' % (ratio, 100 * (found[0] / strip[0] - 1), 100 * (found[1] / strip[1] - 1)))
