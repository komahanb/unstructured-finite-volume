"""The gap in the static twist between the written and the generated beams, term by term, and after the fix.

The closure's smoke tests (closure_smoke_tests.txt) found the written beam (finite_element, run 20645e) twisting 19 per
cent more than the generated one (isogeometric, run 091a97) under the same propeller moment. This model gives both
beams' twist at the runs' conditions, each with its own terms and on its own discretization: the cap-clamped strip,
r0 = 0.44 m to the tip at 2 m, section 0.121 m by 0.02 m, density 2500 kg/m^3, modulus 70 GPa, Poisson's ratio 0.3,
Omega = 109.12 rad/s, the cap at 18.11 degrees, the moment q = dI Omega^2 sin(2 theta) / 2 and its own stiffness
dI Omega^2 cos(2 theta), dI = rho (I_lag - I_flap).

    written    G J phi'^2 on Hermite cubics, 8 elements, phi clamped
    generated  (G J + N0 I_p / A) phi'^2 + E Gamma phi''^2 on cubic splines, 8 spans, phi and phi' clamped

Before the fix the written J is Saint-Venant's, (1 - 0.63 t/c) c t^3 / 3, without the trapeze term or the warping's
restraint, and the generated J and Gamma are the thin strip's, c t^3 / 3 and c^3 t^3 / 144. After it both beams have
the trapeze term, the restraint and Saint-Venant's constants: the written ones from the first terms of his series,
the generated ones of the warping found by the section's stationarity (the same Ritz system as
elastic_hypotheses.f90, twist_constants).

    python3 -I twist_gap_model.py
"""
from math import cos, pi, radians, sin, tanh

import numpy as np
from scipy.interpolate import BSpline

R0, L = 0.44, 1.56
c, t, E, NU, RHO, OMEGA = 0.121, 0.02, 7e10, 0.3, 2500.0, 109.12
G = E / (2 * (1 + NU))
A = c * t
I_FLAP, I_LAG = c * t ** 3 / 12, t * c ** 3 / 12
I_P = I_FLAP + I_LAG
THETA = radians(18.11)
D_I = RHO * (I_LAG - I_FLAP)
Q = -D_I * OMEGA ** 2 * sin(2 * THETA) / 2
K_MOMENT = D_I * OMEGA ** 2 * cos(2 * THETA)

J_STRIP, GAMMA_STRIP = c * t ** 3 / 3, c ** 3 * t ** 3 / 144
J_SERIES_FIRST = (1 - 0.63 * t / c) * J_STRIP
GAMMA_SERIES_FIRST = (1 - 4.8 * (t / c) ** 2 + 4.579 * (t / c) ** 3) * GAMMA_STRIP


def tension(x):
    """The centrifugal force at x, from the station to the tip, of the unstretched span."""
    return RHO * A * OMEGA ** 2 * ((R0 + L) ** 2 - (R0 + x) ** 2) / 2


def found_constants(ratio, across=(1, 3, 7, 15, 31), through=(1, 3)):
    """J / (c t^3) and Gamma / (c^3 t^3) of the warping found by the section's stationarity at aspect c / t."""
    def m(a, b):
        return 0.0 if a % 2 or b % 2 else 0.5 ** (a + b) / ((a + 1) * (b + 1))
    basis = [(i, j) for i in across for j in through]
    n = len(basis)
    a_form, b_form, overlap = np.zeros((n, n)), np.zeros((n, n)), np.zeros((n, n))
    shears, strips = np.zeros(n), np.zeros(n)
    for k, (i, j) in enumerate(basis):
        shears[k], strips[k] = -2 * i * m(i - 1, j + 1), m(i + 1, j + 1)
        for l, (p, q) in enumerate(basis):
            a_form[k, l] = i * p * m(i + p - 2, j + q)
            b_form[k, l] = j * q * m(i + p, j + q - 2)
            overlap[k, l] = m(i + p, j + q)
    amplitude = -np.linalg.solve(a_form + ratio ** 2 * b_form, shears)
    return 1 / 3 + shears @ amplitude, 1 / 144 - 2 * strips @ amplitude + amplitude @ overlap @ amplitude


def series_constants(ratio):
    """Saint-Venant's series for J / (c t^3) and Gamma / (c^3 t^3) of the rectangle, t = 1, c = ratio."""
    j = (1 - 192 / pi ** 5 / ratio * sum(tanh(n * pi * ratio / 2) / n ** 5 for n in range(1, 400, 2))) / 3
    gamma = ratio ** 3 / 144
    for n in range(300):
        k = (2 * n + 1) * pi
        half = min(k * ratio / 2, 300.0)
        gamma += 32 / k ** 6 * (-ratio + 3 * tanh(half) / k - ratio / (2 * np.cosh(half) ** 2))
    return j, gamma / ratio ** 3


def hermite_twist(stiffness, trapeze, gamma, clamp_rate, elements=8):
    """The tip twist on Hermite cubics: (stiffness + trapeze N0 I_p / A) phi'^2 + E gamma phi''^2 + k phi^2 - 2 q phi."""
    h = L / elements
    n = 2 * (elements + 1)
    K, f = np.zeros((n, n)), np.zeros(n)
    g, w = np.polynomial.legendre.leggauss(6)
    for e in range(elements):
        rows = [2 * e, 2 * e + 1, 2 * e + 2, 2 * e + 3]
        for gp, wp in zip(g, w):
            s = (gp + 1) / 2
            x, jw = (e + s) * h, wp * h / 2
            N = np.array([1 - 3 * s * s + 2 * s ** 3, h * (s - 2 * s * s + s ** 3), 3 * s * s - 2 * s ** 3,
                          h * (-s * s + s ** 3)])
            dN = np.array([-6 * s + 6 * s * s, h * (1 - 4 * s + 3 * s * s), 6 * s - 6 * s * s, h * (-2 * s + 3 * s * s)]) / h
            d2N = np.array([-6 + 12 * s, h * (-4 + 6 * s), 6 - 12 * s, h * (-2 + 6 * s)]) / h ** 2
            local = ((stiffness + (tension(x) * I_P / A if trapeze else 0.0)) * np.outer(dN, dN)
                     + E * gamma * np.outer(d2N, d2N) + K_MOMENT * np.outer(N, N))
            K[np.ix_(rows, rows)] += jw * local
            f[rows] += jw * Q * N
    free = [i for i in range(n) if i not in ([0, 1] if clamp_rate else [0])]
    u = np.zeros(n)
    u[free] = np.linalg.solve(K[np.ix_(free, free)], f[free])
    return u[-2]


def spline_twist(stiffness, trapeze, gamma, clamp_rate, spans=8, degree=3):
    """The tip twist on cubic B-splines of the same terms."""
    knots = np.concatenate([[0.0] * degree, np.linspace(0, L, spans + 1), [L] * degree])
    n = len(knots) - degree - 1
    basis = [BSpline(knots, np.eye(n)[i], degree) for i in range(n)]
    K, f = np.zeros((n, n)), np.zeros(n)
    g, w = np.polynomial.legendre.leggauss(8)
    for e in range(spans):
        a, b = L * e / spans, L * (e + 1) / spans
        for gp, wp in zip(g, w):
            x, jw = (a + b) / 2 + (b - a) / 2 * gp, wp * (b - a) / 2
            N = np.array([B(x) for B in basis])
            dN = np.array([B(x, 1) for B in basis])
            d2N = np.array([B(x, 2) for B in basis])
            K += jw * ((stiffness + (tension(x) * I_P / A if trapeze else 0.0)) * np.outer(dN, dN)
                       + E * gamma * np.outer(d2N, d2N) + K_MOMENT * np.outer(N, N))
            f += jw * Q * N
    free = [i for i in range(n) if i not in ([0, 1] if clamp_rate else [0])]
    u = np.zeros(n)
    u[free] = np.linalg.solve(K[np.ix_(free, free)], f[free])
    return u[-1]


def main():
    j_found, gamma_found = found_constants(c / t)
    j_series, gamma_series = series_constants(c / t)
    print('the section at c/t = %.3f: found J %.6f and Gamma %.6f of the series; first terms J %.6f and Gamma %.6f;'
          ' the strip J %.4f and Gamma %.4f' % (c / t, j_found / j_series, gamma_found / gamma_series,
                                               J_SERIES_FIRST / (j_series * c * t ** 3),
                                               GAMMA_SERIES_FIRST / (gamma_series * c ** 3 * t ** 3),
                                               J_STRIP / (j_series * c * t ** 3),
                                               GAMMA_STRIP / (gamma_series * c ** 3 * t ** 3)))
    written = hermite_twist(G * J_SERIES_FIRST, False, 0.0, False)
    steps = [('the strip J', spline_twist(G * J_STRIP, False, 0.0, False)),
             ('+ the trapeze term', spline_twist(G * J_STRIP, True, 0.0, False)),
             ('+ the restraint, 8 spans', spline_twist(G * J_STRIP, True, GAMMA_STRIP, True)),
             ('+ the restraint, 128 spans', spline_twist(G * J_STRIP, True, GAMMA_STRIP, True, spans=128))]
    print('before the fix: written %.4e rad; generated, its terms added one by one:' % written)
    for name, twist in steps:
        print('   %-28s %.4e rad, written over it %.4f' % (name, twist, written / twist))
    fixed_written = hermite_twist(G * J_SERIES_FIRST, True, GAMMA_SERIES_FIRST, True)
    fixed_generated = spline_twist(G * j_found * c * t ** 3, True, gamma_found * c ** 3 * t ** 3, True)
    print('after the fix: written %.4e rad, generated %.4e rad, written over generated %.4f on the programs\' meshes; '
          '%.4f on 64 elements and 128 spans'
          % (fixed_written, fixed_generated, fixed_written / fixed_generated,
             hermite_twist(G * J_SERIES_FIRST, True, GAMMA_SERIES_FIRST, True, elements=64)
             / spline_twist(G * j_found * c * t ** 3, True, gamma_found * c ** 3 * t ** 3, True, spans=128)))


if __name__ == '__main__':
    main()
