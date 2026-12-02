"""An independent model of the program's rotating beam of stations (rotorcraft_dynamics, section = stations, laws =
written), linearized about its deformed static equilibrium in the frame turning with the cap.

The beam lies along x from 0 to 2.0 m in the blade's axes e1 = (cos b, 0, sin b), e2 = (0, 1, 0), e3 = (-sin b, 0,
cos b) (blade_axes, precone b, azimuth 0); its unknowns u, v, w, phi are Hermite cubics on the program's 37 points
(station_points of hart_beam_model) with 4 Gauss-Legendre points per segment (operation_finite_element: degree + 1).
Every term is the program's (operation_elasticity sectioned_beam and position; multibody_dynamics elastic, written):

    W   = (EA eps^2 + (EI_f + EI_l) eps phi'^2 + EI_f kf^2 + EI_l kl^2 + GJ phi'^2) / 2 + k phi^2 / (2 width) on the
          control's element, eps = u' + (v'^2 + w'^2)/2, kf = w'' cos th - v'' sin th, kl = v'' cos th + w'' sin th
    p   = [x + u - e (v' c + w' s), v + e c, w + e s],  c, s = cos, sin(th + phi),  P = r0 + A p
    T   = m |dP/dt + Omega e_z x P|^2 / 2 + w.J w / 2,  w = Omega e_z + phi_t e1,  J = A R1(th + phi) diag(J1, J2, J3)
          R1^T A^T,  J1 = polar - m e^2, J2 = flapwise, J3 = edgewise - m e^2

so that T = T2 + T1 + T0 with T2 = m |p_t|^2 / 2 + J1 phi_t^2 / 2, T1 = m Omega P_t.(e_z x P) + Omega J1 sin(b) phi_t
and T0 = m Omega^2 (P_X^2 + P_Y^2) / 2 + Omega^2 e_z.J e_z / 2. r0 is the root (0, 0, height) less the point the hub
turns about: revolute_driver fixes the hub's centre of mass, (-3.55e-6, 2.24e-5, 0.77) in rotor_bodies.txt, and turns
the hub about z through it, so the root lies 22.7 micrometres off the axis.

The equilibrium makes Pi = int (W - T0) stationary (Newton, exact Hessian); about it M q_tt + G q_t + K q = 0 with K
the Hessian of Pi, M that of T2 and G = dg/dq - (dg/dq)^T for T1 = q_t.g(q), all at the equilibrium. The derivatives
of the densities in the jet (u, u', v, v', v'', w, w', w'', phi, phi') are sympy's, exact. The program's first
instant moves at the kick's rates (q_t = 1e-4 (x/2)^2, phi_t that over the chord) and is not accelerated, so it solves
grad Pi + G q_t = 0; that state is compared with the program's, and the frequencies are those about the equilibrium.

    python3 -I -B hart_equilibrium_model.py RUNS > hart_equilibrium_model.txt

RUNS is the directory of the program's runs, each a directory of its ringing record (rotorcraft_ringing.jsonl.gz),
the modes that fan_reference/extract_natural_frequencies.py fits to it (modes.json) and its rotor_bodies.txt:
hart_100_v2 of hart2_in_vacuo_setup.txt, hart_precone of hart2_precone_setup.txt, hart_100_nooffset of the in-vacuo
setup with the stations' offset column 0, and hart_100_rigid of it with control_stiffness = 0. The records are not
committed, for their size (2.7 MB each, gzipped); the output is (hart_equilibrium_model.txt).
"""
import gzip
import importlib.util
import json
import os
import sys

sys.dont_write_bytecode = True          # import the preset by path without writing into the repository

import numpy as np
import sympy as sp
from scipy.linalg import eig, solve

PRESETS = os.path.dirname(os.path.abspath(__file__))
RUNS = sys.argv[1] if len(sys.argv) > 1 else os.path.join(PRESETS, 'runs')
OMEGA = 109.0
NAMES7 = ['lag 1', 'flap 1', 'flap 2', 'torsion 1', 'lag 2', 'flap 3', 'flap 4']
FIELDS = ['u', 'v', 'w', 'phi']


def preset():
    spec = importlib.util.spec_from_file_location('hart_beam_model', PRESETS + '/hart_beam_model.py')
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


hbm = preset()
JET = ['u', 'u1', 'v', 'v1', 'v2', 'w', 'w1', 'w2', 'f', 'f1']
PRM = ['x', 'm', 'EA', 'EIf', 'EIl', 'GJ', 'Jf', 'Je', 'e', 'th', 'cb', 'sb', 'Om', 'ks', 'x0', 'y0']


def densities():
    """The densities' derivatives in the jet, as numpy functions of (jet, parameters): the gradient and the Hessian of
    pi = W - T0, the Hessian of T2 in the rates (M), and the derivative of T1's coefficient g in the jet."""
    z = sp.symbols(JET, real=True)
    u, u1, v, v1, v2, w, w1, w2, f, f1 = z
    x, m, EA, EIf, EIl, GJ, Jf, Je, e, th, cb, sb, Om, ks, x0, y0 = prm = sp.symbols(PRM, real=True)
    eps = u1 + (v1 ** 2 + w1 ** 2) / 2
    kf = w2 * sp.cos(th) - v2 * sp.sin(th)
    kl = v2 * sp.cos(th) + w2 * sp.sin(th)
    W = (EA * eps ** 2 + (EIf + EIl) * eps * f1 ** 2 + EIf * kf ** 2 + EIl * kl ** 2 + GJ * f1 ** 2) / 2 + ks * f ** 2
    c, s = sp.cos(th + f), sp.sin(th + f)
    p = sp.Matrix([x + u - e * (v1 * c + w1 * s), v + e * c, w + e * s])
    PX = x0 + cb * p[0] - sb * p[2]
    PY = y0 + p[1]
    J1, J2, J3 = Jf + Je - m * e ** 2, Jf, Je - m * e ** 2
    T0 = m * Om ** 2 * (PX ** 2 + PY ** 2) / 2 + Om ** 2 * (J1 * sb ** 2 + cb ** 2 * (J2 * s ** 2 + J3 * c ** 2)) / 2
    pi = W - T0
    zv = sp.Matrix(z)
    grad = sp.Matrix([pi]).jacobian(zv).T
    hess = grad.jacobian(zv)
    Jp = p.jacobian(zv)
    Mloc = m * Jp.T * Jp
    Mloc[8, 8] += J1
    g = m * Om * (sp.Matrix([PY]).jacobian(zv).T * PX - sp.Matrix([PX]).jacobian(zv).T * PY)
    g[8] += Om * J1 * sb
    Hg = g.jacobian(zv)
    out = {}
    for name, expr in (('pi', sp.Matrix([pi])), ('grad', grad), ('hess', hess), ('M', Mloc), ('Hg', Hg), ('p', p)):
        out[name] = (sp.lambdify(list(z) + list(prm), list(expr), 'numpy'), expr.shape)
    return out


DENS = densities()


def evaluate(name, Z, P):
    """The density name at the points: Z (points x 10), P (points x parameters); points x shape."""
    fn, shape = DENS[name]
    vals = fn(*([Z[:, k] for k in range(Z.shape[1])] + [P[:, k] for k in range(P.shape[1])]))
    n = Z.shape[0]
    return np.array([np.broadcast_to(np.asarray(v, float), (n,)) for v in vals]).T.reshape((n,) + shape)


def hub_centre(run):
    """The hub's centre of mass in the run's rotor_bodies.txt, the point revolute_driver turns it about."""
    for line in open(os.path.join(RUNS, run, 'rotor_bodies.txt')):
        if line.split()[:1] == ['hub']:
            return np.array([float(t) for t in line.split()[3:6]])
    raise ValueError('no hub in rotor_bodies.txt')


class Beam:
    """The program's beam of stations on its points, its densities at the Gauss points of each segment."""

    def __init__(self, st, precone_deg=0.0, k=400.0, bearing=0.075, span_points=33, nq=4, Omega=OMEGA,
                 offsets=True, axis=(0.0, 0.0)):
        self.nodes, width = hbm.station_points(st, span_points, bearing=bearing, control=k > 0)
        nn = self.nn = len(self.nodes)
        self.ndof = 8 * nn
        sec = hbm.Section(st, 'linear', False, bearing)
        xi_g, w_g = hbm.gauss(nq)
        rows, weights, prms = [], [], []
        for el in range(nn - 1):
            a, bb = self.nodes[el], self.nodes[el + 1]
            h = bb - a
            for xi, wg in zip(xi_g, w_g):
                r = a + xi * h
                N, dN, d2N = hbm.hermite(xi, h)
                B = np.zeros((10, self.ndof))
                for fi, (jv, j1, j2) in enumerate(((0, 1, None), (2, 3, 4), (5, 6, 7), (8, 9, None))):
                    dofs = [self.idx(fi, el), self.idx(fi, el) + 1, self.idx(fi, el + 1), self.idx(fi, el + 1) + 1]
                    B[jv, dofs] = N
                    B[j1, dofs] = dN
                    if j2 is not None:
                        B[j2, dofs] = d2N
                rows.append(B)
                weights.append(wg * h)
                ks = k / (2.0 * width) if (k > 0 and bearing - width < r < bearing) else 0.0
                e = float(sec('x_cg', r)) if offsets else 0.0
                prms.append([r, sec('mass', r), sec('EA', r), sec('EI_flap', r), sec('EI_lag', r), sec('GJ', r),
                             sec('flapwise', r), sec('edgewise', r), e, np.radians(sec('twist', r)), 1.0, 0.0, Omega,
                             ks, axis[0], axis[1]])
        self.B = np.array(rows)                       # points x 10 x ndof
        self.w = np.array(weights)
        self.P = np.array(prms, dtype=float)
        self.set_precone(precone_deg)
        # the clamp at the root: u, v, w and the slopes of v and w; phi too with a rigid control
        fixed = [self.idx(0, 0), self.idx(1, 0), self.idx(1, 0) + 1, self.idx(2, 0), self.idx(2, 0) + 1]
        if k == 0:
            fixed.append(self.idx(3, 0))
        self.free = np.setdiff1d(np.arange(self.ndof), fixed)

    def idx(self, field, node):
        return 2 * (self.nn * field + node)

    def set_precone(self, deg):
        self.P[:, 10], self.P[:, 11] = np.cos(np.radians(deg)), np.sin(np.radians(deg))

    def jet(self, q):
        return np.einsum('pkn,n->pk', self.B, q)

    def assemble_vector(self, dens):                 # points x 10
        return np.einsum('p,pkn,pk->n', self.w, self.B, dens)

    def assemble_matrix(self, dens):                 # points x 10 x 10
        left = (self.w[:, None, None] * self.B).reshape(-1, self.ndof)
        right = np.einsum('pkl,pln->pkn', dens, self.B).reshape(-1, self.ndof)
        return left.T @ right

    def potential(self, q):
        return float(self.w @ evaluate('pi', self.jet(q), self.P)[:, 0])

    def gradient(self, q):
        return self.assemble_vector(evaluate('grad', self.jet(q), self.P)[:, :, 0])

    def hessian(self, q):
        return self.assemble_matrix(evaluate('hess', self.jet(q), self.P))

    def mass(self, q):
        return self.assemble_matrix(evaluate('M', self.jet(q), self.P))

    def gyroscopic(self, q):
        dg = self.assemble_matrix(evaluate('Hg', self.jet(q), self.P))
        return dg - dg.T

    def initial_rates(self, rate=1e-4, tip=2.0, chord=0.121):
        """The first instant's rates as Hermite coefficients, k x^2 with k = rate / tip^2, the twist's over the chord."""
        qd = np.zeros(self.ndof)
        for fi in range(4):
            k = rate / tip ** 2 / (chord if fi == 3 else 1.0)
            for n, x in enumerate(self.nodes):
                qd[self.idx(fi, n)], qd[self.idx(fi, n) + 1] = k * x * x, 2.0 * k * x
        return qd

    def equilibrium(self, q0=None, rates=None, tol=1e-15, maxit=40):
        """Newton on grad Pi (+ G q_t with rates, the first instant), the Hessian scaled by its diagonal."""
        q = np.zeros(self.ndof) if q0 is None else q0.copy()
        f = self.free
        for it in range(maxit):
            g = self.gradient(q)
            if rates is not None:
                g = g + self.gyroscopic(q) @ rates
            Hf = self.hessian(q)[np.ix_(f, f)]
            d = 1.0 / np.sqrt(np.abs(np.diag(Hf)))
            dq = -d * solve(d[:, None] * Hf * d[None, :], d * g[f])
            q[f] += dq
            if np.linalg.norm(dq) <= tol * max(1.0, np.linalg.norm(q)):
                break
        self.newton = (it + 1, np.linalg.norm(g[f]))
        return q

    def stretched(self, tol=1e-15, maxit=40):
        """The straight blade stretched: u alone in equilibrium, v, w and phi fixed at zero."""
        q = np.zeros(self.ndof)
        f = np.array([i for i in self.free if i < self.idx(1, 0)])
        for it in range(maxit):
            dq = -solve(self.hessian(q)[np.ix_(f, f)], self.gradient(q)[f])
            q[f] += dq
            if np.linalg.norm(dq) <= tol * max(1.0, np.linalg.norm(q)):
                break
        return q

    def continued(self, precone_deg, steps=10):
        """The equilibrium at the precone by continuation from the flat blade, Newton at each step."""
        q = None
        for deg in (np.linspace(0.0, precone_deg, steps + 1) if precone_deg else [0.0]):
            self.set_precone(deg)
            q = self.equilibrium(q)
        return q

    def tip(self, q):
        return {fld: q[self.idx(fi, self.nn - 1)] for fi, fld in enumerate(FIELDS)}

    def values(self, q, fi):
        return np.array([q[self.idx(fi, n)] for n in range(self.nn)])

    def frequencies(self, q, count=12):
        """The modes about q: the gyroscopic first-order pencil of hart_beam_model.model, each named by the field
        that bears most of its kinetic energy."""
        f = self.free
        Mfull = self.mass(q)
        K, M, G = self.hessian(q)[np.ix_(f, f)], Mfull[np.ix_(f, f)], self.gyroscopic(q)[np.ix_(f, f)]
        n = len(f)
        A = np.block([[np.zeros((n, n)), np.eye(n)], [-K, -G]])
        Bm = np.block([[np.eye(n), np.zeros((n, n))], [np.zeros((n, n)), M]])
        lam, vec = eig(A, Bm)
        pos = np.isfinite(lam) & (lam.imag > 1e-6)
        lam, vec = lam[pos], vec[:n, pos]
        out, counts = {}, {}
        names = ['axial', 'lag', 'flap', 'torsion']
        for j in np.argsort(lam.imag)[:count]:
            qq = np.zeros(self.ndof, complex)
            qq[f] = vec[:, j]
            energy = []
            for fi in range(4):
                mask = np.zeros(self.ndof, bool)
                mask[[self.idx(fi, k) + d for k in range(self.nn) for d in (0, 1)]] = True
                y = np.where(mask, qq, 0)
                energy.append(abs(np.conj(y) @ Mfull @ y))
            fi = int(np.argmax(energy))
            counts[fi] = counts.get(fi, 0) + 1
            out['%s %d' % (names[fi], counts[fi])] = lam[j].imag / OMEGA
        return out


def program_run(name):
    """The program's modes, omega / 109.0 and the halves (/rev of its Omega_ref), and its first instant at the points."""
    d = os.path.join(RUNS, name)
    rec = json.load(open(os.path.join(d, 'modes.json')))[0]
    modes = {m['name']: (m['omega'] / OMEGA, m['halves']) for m in rec['modes']}
    with gzip.open(os.path.join(d, 'rotorcraft_ringing.jsonl.gz'), 'rt') as fh:
        for line in fh:
            r = json.loads(line)
            if r.get('record') == 'ringing':
                break
    return modes, {fld: np.array(r[fld][0]) for fld in FIELDS}, np.array(r['points'])[:, 0]


def checks(beam, q):
    """The gradient, the Hessian, M and G against central differences, off the equilibrium."""
    rng = np.random.default_rng(1)
    f = beam.free
    d = np.zeros(beam.ndof)
    d[f] = rng.standard_normal(len(f)) * 1e-3
    q = q + 0.3 * d
    h = 1e-4
    g = beam.gradient(q)
    e_grad = abs((beam.potential(q + h * d) - beam.potential(q - h * d)) / (2 * h) - g @ d) / abs(g @ d)
    Hd = beam.hessian(q) @ d
    e_hess = np.linalg.norm(((beam.gradient(q + h * d) - beam.gradient(q - h * d)) / (2 * h) - Hd)[f]) / np.linalg.norm(Hd[f])
    qd = np.zeros(beam.ndof)
    qd[f] = rng.standard_normal(len(f))
    js = 1e-6
    J1 = beam.P[:, 6] + beam.P[:, 7] - beam.P[:, 1] * beam.P[:, 8] ** 2

    def rate_of_p(qq, qqd):
        Zq, Zqd = beam.jet(qq), beam.jet(qqd)
        return (evaluate('p', Zq + js * Zqd, beam.P) - evaluate('p', Zq - js * Zqd, beam.P))[:, :, 0] / (2 * js), Zqd

    pt, Zd = rate_of_p(q, qd)
    T2 = 0.5 * beam.w @ (beam.P[:, 1] * np.sum(pt ** 2, axis=1) + J1 * Zd[:, 8] ** 2)
    e_mass = abs(T2 - 0.5 * qd @ beam.mass(q) @ qd) / T2

    def T1(qq, qqd):                                 # m Omega P_t.(e_z x P) + Omega J1 sin b phi_t
        pp = evaluate('p', beam.jet(qq), beam.P)[:, :, 0]
        ppt, Zqd = rate_of_p(qq, qqd)
        cb, sb, Om, m, x0, y0 = (beam.P[:, k] for k in (10, 11, 12, 1, 14, 15))
        PX, PY = x0 + cb * pp[:, 0] - sb * pp[:, 2], y0 + pp[:, 1]
        PXt, PYt = cb * ppt[:, 0] - sb * ppt[:, 2], ppt[:, 1]
        return beam.w @ (m * Om * (PYt * PX - PXt * PY) + Om * J1 * sb * Zqd[:, 8])

    s = 1e-4                                         # d.G qd = d/ds T1(q + s qd, d) - d/ds T1(q + s d, qd)
    dGqd = (T1(q + s * qd, d) - T1(q - s * qd, d)) / (2 * s) - (T1(q + s * d, qd) - T1(q - s * d, qd)) / (2 * s)
    e_gyro = abs(dGqd - d @ beam.gyroscopic(q) @ qd) / abs(dGqd)
    return dict(grad=e_grad, hess=e_hess, mass=e_mass, gyro=e_gyro)


def pct(a, b):
    return 100.0 * (a / b - 1.0)


def solve_case(st, run, precone=0.0, **kw):
    centre = hub_centre(run)
    beam = Beam(st, precone, axis=(-centre[0], -centre[1]), **kw)
    q = beam.continued(precone)
    first = beam.equilibrium(q, rates=beam.initial_rates())
    return beam, q, first


def main():
    st = json.load(open(PRESETS + '/hart_reference.json'))['hart2']['structure']
    runs = {0.0: 'hart_100_v2', 2.5: 'hart_precone'}
    prog, res = {}, {}
    for b, run in runs.items():
        prog[b] = program_run(run)
        beam, q, first = solve_case(st, run, b)
        assert np.allclose(beam.nodes, prog[b][2], atol=1e-12), 'the points differ from the program\'s'
        res[b] = dict(q=q, first=first, modes=beam.frequencies(q))
        print('precone %.1f deg: Newton |grad| %.1e; derivative checks %s' % (
            b, beam.newton[1], ', '.join('%s %.0e' % kv for kv in checks(beam, q).items())))
        print('   first instant at the 37 points, max |model - program| / max |program|: ' + ', '.join(
            '%s %.1e' % (fld, np.max(np.abs(beam.values(first, fi) - prog[b][1][fld])) / np.max(np.abs(prog[b][1][fld])))
            for fi, fld in enumerate(FIELDS)))
        res[b]['tip_eq'], res[b]['tip_first'] = beam.tip(q), beam.tip(first)
        res[b]['modes_axis0'] = Beam(st, b).frequencies(Beam(st, b).continued(b))
    lin = hbm.program(st)

    print('\nstatic tip (r = 2.0 m): model equilibrium; model first instant (the kick\'s rates); program first instant')
    for b in runs:
        for fld in FIELDS:
            e, fi, p = res[b]['tip_eq'][fld], res[b]['tip_first'][fld], prog[b][1][fld][-1]
            print('  precone %.1f %-4s %+.7e  %+.7e  %+.7e   first vs program %+.4f%%   equilibrium vs program %+.4f%%'
                  % (b, fld, e, fi, p, pct(fi, p), pct(e, p)))

    print('\nfrequencies per rev (omega / 109.0); halves: the program fit\'s spread in /rev; shift = 2.5 deg over 0 deg')
    print('%-10s %9s %9s %8s %15s | %9s %9s %8s %15s | %8s %8s' % ('mode', 'model 0', 'prog 0', 'diff %', 'halves',
          'model 2.5', 'prog 2.5', 'diff %', 'halves', 'shift m%', 'shift p%'))
    for n in NAMES7:
        m0, m2 = res[0.0]['modes'][n], res[2.5]['modes'][n]
        (p0, h0), (p2, h2) = prog[0.0][0][n], prog[2.5][0][n]
        print('%-10s %9.6f %9.6f %+8.4f %7.1e %7.1e | %9.6f %9.6f %+8.4f %7.1e %7.1e | %+8.4f %+8.4f' % (
            n, m0, p0, pct(m0, p0), h0[0], h0[1], m2, p2, pct(m2, p2), h2[0], h2[1], pct(m2, m0), pct(p2, p0)))
    print('\nprecone 0, the linear model about the straight blade against this model (%): ' + ', '.join(
        '%s %+.3f' % (n, pct(res[0.0]['modes'][n], lin[n])) for n in NAMES7))
    print('the root on the axis (no hub offset), frequency change (%%): 0 deg %s; 2.5 deg %s' % tuple(
        ', '.join('%+.5f' % pct(res[b]['modes_axis0'][n], res[b]['modes'][n]) for n in NAMES7) for b in runs))
    print('\nclaim 1 at precone 0: this model linearized about (a) the straight blade with the tension of the undeformed '
          'radius,\nthe linear model\'s (EA u\'\' + m Omega^2 x = 0, v = w = phi = 0), (b) the straight blade stretched (u '
          'alone in\nequilibrium), (c) the equilibrium; each step\'s frequency change in %')
    for label, offsets in (('offset', True), ('offset zero', False)):
        beam = Beam(st, 0.0, offsets=offsets, axis=tuple(-hub_centre(runs[0.0])[:2]))
        fu = np.array([i for i in beam.free if i < beam.idx(1, 0)])
        D = np.zeros((len(beam.w), 10, 10))
        D[:, 1, 1] = beam.P[:, 2]
        L = np.zeros((len(beam.w), 10))
        L[:, 0] = beam.P[:, 1] * beam.P[:, 12] ** 2 * (beam.P[:, 0] + beam.P[:, 14])
        qa = np.zeros(beam.ndof)
        qa[fu] = solve(beam.assemble_matrix(D)[np.ix_(fu, fu)], beam.assemble_vector(L)[fu])
        fa, fb, fc = (beam.frequencies(q) for q in (qa, beam.stretched(), beam.continued(0.0)))
        f_lin = hbm.program(st, offsets=offsets)
        for step, (num, den) in (('(a) over the linear model', (fa, f_lin)), ('(b) over (a), the stretch', (fb, fa)),
                                 ('(c) over (b), the deflections', (fc, fb))):
            print('  %-12s %-30s %s' % (label, step, ', '.join('%s %+.4f' % (n, pct(num[n], den[n])) for n in NAMES7)))
            label = ''

    print('\nfurther runs of the program at precone 0: frequencies (%), first-instant tip (%), model over program')
    for label, run, kw in (('no offset of the centre of mass', 'hart_100_nooffset', dict(offsets=False)),
                           ('rigid control, twist clamped', 'hart_100_rigid', dict(k=0.0))):
        pm, pf, pts = program_run(run)
        beam, q, first = solve_case(st, run, 0.0, **kw)
        assert np.allclose(beam.nodes, pts, atol=1e-12)
        fm = beam.frequencies(q)
        print('  %-32s %s' % (label, ', '.join('%s %+.4f' % (n, pct(fm[n], pm[n][0])) for n in NAMES7)))
        print('  %-32s %s' % ('', ', '.join('%s %.4e/%.4e' % (fld, beam.tip(first)[fld], pf[fld][-1]) for fld in FIELDS)))
    beam6, q6, _ = solve_case(st, runs[0.0], 0.0, nq=6)
    f6 = beam6.frequencies(q6)
    print('  6 Gauss points per segment, frequency change (%%): %s' % ', '.join(
        '%s %+.5f' % (n, pct(f6[n], res[0.0]['modes'][n])) for n in NAMES7))


if __name__ == '__main__':
    main()
