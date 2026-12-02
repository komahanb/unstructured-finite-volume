"""An independent model of the HART-II blade's frequencies, to learn what the program needs to match DLR's.

A straight, pretwisted beam along r from the clamp r0 to R = 2.0 m on a hub turning at Omega about z, with DLR's
section constants (structprop-hart2) interpolated along r, linearized about the stretched equilibrium of the
rotating blade (no precone, no aerodynamics, no gravity). Its unknowns are the flap w, the lag v, the stretch u and
the twist phi, each a Hermite cubic. With theta(r) the pretwist (and the collective, if any), the principal stiffnesses
EI_flap and EI_lag act about axes turned by theta:

    V = 1/2 int [ EA u'^2 + (EI_f c^2 + EI_l s^2) w''^2 + 2 (EI_l - EI_f) s c v'' w'' + (EI_f s^2 + EI_l c^2) v''^2
                  + (GJ + T k_A^2) phi'^2 + T (v'^2 + w'^2) - m Omega^2 (u^2 + v^2)
                  + Omega^2 (I_e - I_f) cos(2 theta) phi^2 - 2 m Omega^2 r e_g (s w' ... ) ]  + k_c phi(r_c)^2 / 2
    T = 1/2 int [ m (u_t^2 + v_t^2 + w_t^2) + 2 m e_g c w_t phi_t + I_p phi_t^2 ],  Coriolis 2 m Omega (u v_t - u_t v)

with c = cos theta, s = sin theta, T(r) the tension, k_A^2 the tension-torsion radius (EA k_A^2 = EI_f + EI_l), e_g the
centre of gravity's offset toward the leading edge, I_e and I_f the edgewise and flapwise mass moments, I_p their sum,
and k_c a control stiffness at the pitch bearing r_c. Frequencies over Omega, by the quadratic eigenproblem of the
gyroscopic system as a first-order one.

The program's beam of stations (rotorcraft_dynamics, section = stations) is this model with the configuration the
main function prints first: the beam from the shaft's axis, r0 = 0; the arm inside the pitch bearing at 0.075 m without
moments of inertia about the span, since it is the hub's and does not pitch; the control's 400 N m/rad as the energy
k phi^2 / 2 spread over the element that ends at the bearing (foundation), the twist free at the root; and a point at
every station (station_points, the program's rule). Its output is hart_beam_model.txt.

    python3 -I hart_beam_model.py <hart_reference.json>
"""
import json
import sys

import numpy as np
from scipy.linalg import eig

# the frequencies per revolution at 109.0 rad/s: DLR's finite elements and UMARC/I (Kumar, Viswamurthy and Ganguli,
# Table 4), and CAMRAD II with the control's 400 N m/rad (AFDD, the HART-II structural data)
DLR = {'lag 1': 0.782, 'flap 1': 1.125, 'flap 2': 2.835, 'torsion 1': 3.845, 'lag 2': 4.592, 'flap 3': 5.168}
UMARC = {'lag 1': 0.783, 'flap 1': 1.112, 'flap 2': 2.843, 'torsion 1': 3.844, 'lag 2': 4.584, 'flap 3': 5.189}
CAMRAD = {'lag 1': 0.78, 'flap 1': 1.11, 'torsion 1': 3.65}


def gauss(n=5):
    x, w = np.polynomial.legendre.leggauss(n)
    return (x + 1.0) / 2.0, w / 2.0


def hermite(xi, h):
    """The cubic Hermite shapes on an element of length h, their first and second derivatives in r."""
    N = np.array([1 - 3 * xi ** 2 + 2 * xi ** 3, h * (xi - 2 * xi ** 2 + xi ** 3), 3 * xi ** 2 - 2 * xi ** 3, h * (-xi ** 2 + xi ** 3)])
    dN = np.array([-6 * xi + 6 * xi ** 2, h * (1 - 4 * xi + 3 * xi ** 2), 6 * xi - 6 * xi ** 2, h * (-2 * xi + 3 * xi ** 2)]) / h
    d2N = np.array([-6 + 12 * xi, h * (-4 + 6 * xi), 6 - 12 * xi, h * (-2 + 6 * xi)]) / h ** 2
    return N, dN, d2N


class Section:
    """DLR's table as functions of r: linear between stations, or each station's value to the next (step). radii: the
    flapwise and edgewise moments m km_e^2 and m km_z^2 from DLR's radii of gyration rather than its mass moments.
    bearing: the arm inside it without moments of inertia about the span and with its centre of mass on the axis."""

    def __init__(self, st, interpolation='linear', radii=False, bearing=None):
        self.r = np.array(st['station'])
        self.st = {k: np.array(v) for k, v in st.items() if k != 'station'}
        if radii:
            self.st['edgewise'] = self.st['mass'] * self.st['km_z'] ** 2
            self.st['flapwise'] = self.st['mass'] * self.st['km_e'] ** 2
        self.kind = interpolation
        self.bearing = bearing

    def __call__(self, key, r):
        v = self.st[key]
        if self.kind == 'linear':
            v = np.interp(r, self.r, v)
        else:
            v = v[np.clip(np.searchsorted(self.r, r, side='right') - 1, 0, len(v) - 1)]
        if self.bearing is not None and key in ('edgewise', 'flapwise', 'x_cg'):
            v = np.where(r < self.bearing, 0.0, v)
        return v


def station_points(st, span_points, root=0.0, tip=2.0, bearing=0.075, control=True):
    """The program's points of a beam of stations (station_points of rotorcraft_dynamics): the stations within the span,
    the bearing and, with the control's spring, the start of the element that bears it, a quarter of the greatest
    spacing (tip - root) / (span_points - 1) before the bearing; between these, evenly at most that spacing apart."""
    spacing = (tip - root) / (span_points - 1)
    width = min((tip - root) / (4 * (span_points - 1)), (bearing - root) / 2)
    r = np.array(st['station']) - root
    marks = [0.0] + [x for x in r if 0.0 < x < tip - root] + [tip - root]
    if root < bearing < tip:
        marks.append(bearing - root)
        if control:
            marks.append(bearing - root - width)
    marks = sorted(set(marks))
    at = [marks[0]]
    for a, b in zip(marks[:-1], marks[1:]):
        cuts = max(1, int(np.ceil((b - a) / spacing - 1e-9)))
        at += [a + (b - a) * m / cuts for m in range(1, cuts)] + [b]
    return root + np.array(at), width


def model(sec, Omega, r0=0.075, R=2.0, ne=96, collective_deg=0.0, pretwist=True, offsets=True, tension_torsion=True,
          propeller=True, control=None, coriolis=True, nodes=None, foundation=None):
    """The frequencies over Omega and the modes' names, by the dominant energy of each mode. foundation = (k, a, b)
    adds the control spring as an energy of the twist, k phi^2 / (2 (b - a)) along [a, b], and frees the twist at the
    root."""
    if nodes is None:
        nodes = np.linspace(r0, R, ne + 1)
    nodes = np.asarray(nodes)
    nn = len(nodes)
    fields = ['w', 'v', 'u', 'phi']
    ndof = 2 * nn * 4
    idx = lambda f, n: 2 * (nn * fields.index(f) + n)
    K = np.zeros((ndof, ndof))
    M = np.zeros((ndof, ndof))
    G = np.zeros((ndof, ndof))
    xi_g, w_g = gauss(6)
    # the tension: int_r^R m Omega^2 s ds, by a fine quadrature of the table
    rr = np.linspace(r0, R, 20001)
    mm = sec('mass', rr)
    cum = np.concatenate([[0.0], np.cumsum(0.5 * (mm[1:] * rr[1:] + mm[:-1] * rr[:-1]) * np.diff(rr))])
    tension = lambda r: Omega ** 2 * (cum[-1] - np.interp(r, rr, cum))
    for e in range(nn - 1):
        a, b = nodes[e], nodes[e + 1]
        h = b - a
        dofs = {f: np.array([idx(f, e), idx(f, e) + 1, idx(f, e + 1), idx(f, e + 1) + 1]) for f in fields}
        for xi, wg in zip(xi_g, w_g):
            r = a + xi * h
            N, dN, d2N = hermite(xi, h)
            cw = wg * h
            m, EA, EIf, EIl, GJ = (sec(k, r) for k in ('mass', 'EA', 'EI_flap', 'EI_lag', 'GJ'))
            Ie, If = sec('edgewise', r), sec('flapwise', r)
            Ip = Ie + If
            eg = sec('x_cg', r) if offsets else 0.0
            th = np.radians(collective_deg + (sec('twist', r) if pretwist else 0.0))
            c, s = np.cos(th), np.sin(th)
            T = tension(r)
            W, V, U, P = dofs['w'], dofs['v'], dofs['u'], dofs['phi']
            K[np.ix_(W, W)] += cw * ((EIf * c * c + EIl * s * s) * np.outer(d2N, d2N) + T * np.outer(dN, dN))
            K[np.ix_(V, V)] += cw * ((EIf * s * s + EIl * c * c) * np.outer(d2N, d2N) + T * np.outer(dN, dN) - m * Omega ** 2 * np.outer(N, N))
            K[np.ix_(W, V)] += cw * (EIl - EIf) * s * c * np.outer(d2N, d2N)
            K[np.ix_(V, W)] += cw * (EIl - EIf) * s * c * np.outer(d2N, d2N)
            K[np.ix_(U, U)] += cw * (EA * np.outer(dN, dN) - m * Omega ** 2 * np.outer(N, N))
            kA = (EIf + EIl) if tension_torsion else 0.0
            K[np.ix_(P, P)] += cw * ((GJ + T * kA / EA) * np.outer(dN, dN)
                                     + (Omega ** 2 * (Ie - If) * np.cos(2 * th) if propeller else 0.0) * np.outer(N, N))
            # the offset centre of gravity, at e_g (cos(theta + phi), sin(theta + phi)) across the deformed section, its
            # chordwise axis (-v' cos - w' sin, cos, sin): the centrifugal potential -m Omega^2 (X^2 + Y^2)/2 gives
            # m Omega^2 r e_g phi (w' c - v' s) + m Omega^2 e_g s v phi, and its velocity m e_g (c w_t - s v_t) phi_t
            if offsets:
                kwp = m * Omega ** 2 * r * eg * c
                kvp = -m * Omega ** 2 * r * eg * s
                K[np.ix_(W, P)] += cw * kwp * np.outer(dN, N)
                K[np.ix_(P, W)] += cw * kwp * np.outer(N, dN)
                K[np.ix_(V, P)] += cw * (kvp * np.outer(dN, N) + m * Omega ** 2 * eg * s * np.outer(N, N))
                K[np.ix_(P, V)] += cw * (kvp * np.outer(N, dN) + m * Omega ** 2 * eg * s * np.outer(N, N))
                M[np.ix_(W, P)] += cw * m * eg * c * np.outer(N, N)
                M[np.ix_(P, W)] += cw * m * eg * c * np.outer(N, N)
                M[np.ix_(V, P)] -= cw * m * eg * s * np.outer(N, N)
                M[np.ix_(P, V)] -= cw * m * eg * s * np.outer(N, N)
            M[np.ix_(W, W)] += cw * m * np.outer(N, N)
            M[np.ix_(V, V)] += cw * m * np.outer(N, N)
            M[np.ix_(U, U)] += cw * m * np.outer(N, N)
            M[np.ix_(P, P)] += cw * Ip * np.outer(N, N)
            if foundation is not None and foundation[1] <= r <= foundation[2]:
                K[np.ix_(P, P)] += cw * foundation[0] / (foundation[2] - foundation[1]) * np.outer(N, N)
            if coriolis:
                G[np.ix_(V, U)] += cw * 2.0 * m * Omega * np.outer(N, N)
                G[np.ix_(U, V)] -= cw * 2.0 * m * Omega * np.outer(N, N)
    fixed = [idx('w', 0), idx('w', 0) + 1, idx('v', 0), idx('v', 0) + 1, idx('u', 0)]
    if control is None and foundation is None:
        fixed.append(idx('phi', 0))
    elif control is None:
        pass
    else:
        K[idx('phi', 0), idx('phi', 0)] += control
    # the twist's slope is free at the root: the torsion is of the second order (no warping stiffness)
    keep = np.setdiff1d(np.arange(ndof), fixed)
    K, M, G = K[np.ix_(keep, keep)], M[np.ix_(keep, keep)], G[np.ix_(keep, keep)]
    n = len(keep)
    # the first-order pencil, so that a field of no inertia (a massless spring) leaves infinite eigenvalues
    A = np.block([[np.zeros((n, n)), np.eye(n)], [-K, -G]])
    B = np.block([[np.eye(n), np.zeros((n, n))], [np.zeros((n, n)), M]])
    lam, vec = eig(A, B)
    pos = np.isfinite(lam) & (lam.imag > 1e-6)
    lam, vec = lam[pos], vec[:n, pos]
    order = np.argsort(lam.imag)
    out = []
    names = {'w': 'flap', 'v': 'lag', 'u': 'axial', 'phi': 'torsion'}
    count = {}
    for j in order[:12]:
        q = np.zeros(ndof, complex)
        q[keep] = vec[:, j]
        energy = {}
        for f in fields:
            sl = [idx(f, k) + d for k in range(nn) for d in (0, 1)]
            mask = np.zeros(ndof, bool)
            mask[sl] = True
            qq = np.where(mask, q, 0)[keep]
            energy[f] = abs(np.conj(qq) @ M @ qq)
        f = max(energy, key=energy.get)
        count[f] = count.get(f, 0) + 1
        out.append(('%s %d' % (names[f], count[f]), lam[j].imag / Omega))
    return out


def program(st, span_points=33, radii=False, k=400.0, offsets=True, bearing=0.075, Omega=109.0):
    """The program's beam of stations: from the shaft's axis, the arm inside the bearing without moments of inertia,
    the control's spring over the element that ends at the bearing, or with k = 0 the twist clamped at the root."""
    nodes, width = station_points(st, span_points, bearing=bearing, control=k > 0)
    spring = (k, bearing - width, bearing) if k > 0 else None
    return dict(model(Section(st, 'linear', radii, bearing), Omega, r0=0.0, nodes=nodes, offsets=offsets,
                      foundation=spring))


def line(label, res, target, width=58):
    return '%-*s ' % (width, label) + ', '.join('%s %.4f (%+.2f%%)' % (n, res[n], 100 * (res[n] / v - 1))
                                                 for n, v in target.items() if n in res)


def main():
    from scipy.optimize import brentq
    ref = json.load(open(sys.argv[1]))
    st = ref['hart2']['structure']
    Omega = 109.0
    print('the frequencies per revolution at %.1f rad/s; in brackets the difference from the reference' % Omega)
    print('DLR, finite elements:   ' + ', '.join('%s %.3f' % kv for kv in DLR.items()))
    print('UMARC/I:                ' + ', '.join('%s %.3f' % kv for kv in UMARC.items()))
    print('CAMRAD II, 400 N m/rad: ' + ', '.join('%s %.3f' % kv for kv in CAMRAD.items()))
    print()
    print('1. The program\'s configuration at span_points 33: from the shaft\'s axis, the bearing at 0.075 m, the control\'s')
    print('   400 N m/rad at the bearing, a point at every station', flush=True)
    for label, radii in (('mass moments', False), ('radii of gyration', True)):
        res = program(st, radii=radii)
        print(line('   %s, vs DLR' % label, res, DLR))
        print(line('   %s, vs UMARC/I' % label, res, UMARC))
        print(line('   %s, vs CAMRAD II' % label, res, CAMRAD), flush=True)
    print(line('   mass moments, no offset of the centre of mass, vs DLR', program(st, offsets=False), DLR))
    print(line('   mass moments, a rigid control, vs DLR', program(st, k=0.0), DLR))
    print(line('   radii of gyration, a rigid control, vs DLR', program(st, radii=True, k=0.0), DLR), flush=True)
    print()
    print('2. The points: span_points 33, 65 and 129, the spring\'s element a quarter of the spacing', flush=True)
    for n in (33, 65, 129):
        print(line('   mass moments, span_points %d, vs DLR' % n, program(st, span_points=n), DLR), flush=True)
    print()
    print('3. The control\'s stiffness that gives each reference\'s torsion, span_points 33', flush=True)
    for label, radii in (('mass moments', False), ('radii of gyration', True)):
        for name, target in (('DLR', DLR['torsion 1']), ('CAMRAD II', CAMRAD['torsion 1'])):
            k = brentq(lambda k: program(st, radii=radii, k=k)['torsion 1'] - target, 100.0, 1e5, xtol=1.0)
            print('   %s, %s\'s torsion %.3f: %.0f N m/rad' % (label, name, target, k), flush=True)
    print()
    print('4. The blade clamped at the bearing, 96 elements from 0.075 m, a rigid control, and its variations')
    cases = [
        ('linear, pretwist, offsets', dict()),
        ('step table', dict(interp='step')),
        ('clamp at 0.0', dict(r0=0.0)),
        ('clamp at 0.15', dict(r0=0.15)),
        ('no pretwist', dict(pretwist=False)),
        ('no offset of the centre of mass', dict(offsets=False)),
        ('no tension-torsion', dict(tension_torsion=False)),
        ('no Coriolis', dict(coriolis=False)),
        ('collective 5 deg', dict(collective_deg=5.0)),
        ('48 elements', dict(ne=48)),
    ]
    for label, opts in cases:
        interp = opts.pop('interp', 'linear')
        args = dict(r0=0.075, ne=96)
        args.update(opts)
        print(line('   ' + label, dict(model(Section(st, interp), Omega, **args)), DLR), flush=True)


if __name__ == '__main__':
    main()
