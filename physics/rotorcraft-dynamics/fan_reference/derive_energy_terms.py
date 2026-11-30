"""The terms the structural calculus generates for the strip, carried out symbolically. A placement of the strip's beam
is x = X + u(X) in the axes of the root, y across the chord c and z across the thickness h; until commit 968c601 the
program's beam (physics/body/elastic_hypotheses.f90) was

    u = (u - y v_x - z w_x - y z phi_x,  v - z phi,  w + y phi).

The strain is Green's of the whole placement, the strain energy the uniaxial W = E E11^2/2 + 2 G (E12^2 + E13^2)
integrated over the section, and the kinetic energy rho |x_t + Omega e3 x x|^2/2 of the same placement on the hub
turning at Omega about z, each to second order about the spinning equilibrium, which is stretched by the axial strain
eps under the tension N0 = EA (eps + eps^2/2), at the radius R. Four placements:

    program      the program's beam until commit 968c601, above, linear in the twist and the slopes;
    turned       the same section turned by its rotation (phi, -w_x, v_x) to second order, C = I + Theta + Theta^2/2;
    timoshenko   the section turned by free rotations (phi, psi2, psi3) to second order (Timoshenko's hypothesis);
    twist_first  the section twisted by phi first and then turned by its slopes, C = R_z(v_x) R_y(-w_x) R_x(phi) to
                 second order (the order of Hodges and Dowell, 1974): the program's beam since commit 968c601.

Every term generated is matched to one named term, its coefficient exactly; a term left unmatched, or a named term not
generated, stops the script. The named terms, the placements that generate each and their densities go to the json.
About the straight strip twist_first generates the terms of turned, its total derivative in time twice as large, which
leaves the equations unchanged; the two differ in a bent beam, at third order (turned tilts the section off the bent
axis by phi (-w_x, v_x)/2). twist_first goes to the json under its own key, beside the three placements of page v43.

    python3 -I derive_energy_terms.py <out.json>
"""
import json, sys
import sympy as sp

y, z = sp.symbols('y z', real=True)
c, h, rho, E, G, Om, eps, R = sp.symbols('c h rho E G Omega epsilon R', positive=True)
s = sp.Symbol('s')
FIELDS = ('u', 'v', 'w', 'phi', 'psi2', 'psi3')
D = {f: {k: sp.Symbol(f + k, real=True) for k in ('', '_x', '_xx', '_xxx', '_t', '_xt', '_xxt')} for f in FIELDS}
DX, DT = {}, {}
for f in FIELDS:
    d = D[f]
    DX.update({d['']: d['_x'], d['_x']: d['_xx'], d['_xx']: d['_xxx']})
    DT.update({d['']: d['_t'], d['_x']: d['_xt'], d['_xx']: d['_xxt']})


def along(e):
    """The derivative along the span: each field by its next derivative, the radius of the equilibrium by its stretch."""
    return sum(sp.diff(e, k) * v for k, v in DX.items()) + sp.diff(e, R) * (1 + eps)


def rate(e):
    return sum(sp.diff(e, k) * v for k, v in DT.items())


def order(e, k):
    return sp.expand(e).coeff(s, k)


def upto2(e):
    e = sp.expand(e)
    return sum(e.coeff(s, k) * s ** k for k in range(3))


def section(e):
    """The integral over the section, the restriction of the calculus to the coordinates the beam does not resolve."""
    return sp.expand(sp.integrate(sp.integrate(sp.expand(e), (z, -h / 2, h / 2)), (y, -c / 2, c / 2)))


def skew(t):
    return sp.Matrix([[0, -t[2], t[1]], [t[2], 0, -t[0]], [-t[1], t[0], 0]])


u, v, w, p, q2, q3 = (D[f][''] for f in FIELDS)
ux, vx, wx, px, q2x, q3x = (D[f]['_x'] for f in FIELDS)
vxx, wxx, pxx = D['v']['_xx'], D['w']['_xx'], D['phi']['_xx']
ut, vt, wt, pt, q2t, q3t = (D[f]['_t'] for f in FIELDS)
vxt, wxt, pxt = D['v']['_xt'], D['w']['_xt'], D['phi']['_xt']


def turn(axis, angle):
    """The rotation by angle about the axis-th coordinate axis, exp(angle e_axis^x), to second order."""
    k = skew(sp.eye(3)[:, axis])
    return sp.eye(3) + angle * k + angle ** 2 * k * k / 2


def placement(kind):
    if kind == 'program':
        return sp.Matrix([R + s * (u - y * vx - z * wx - y * z * px), y + s * (v - z * p), z + s * (w + y * p)])
    if kind == 'twist_first':
        C = (turn(2, s * vx) * turn(1, -s * wx) * turn(0, s * p)).applyfunc(upto2)
    else:
        theta = s * (sp.Matrix([p, -wx, vx]) if kind == 'turned' else sp.Matrix([p, q2, q3]))
        Th = skew(theta)
        C = sp.eye(3) + Th + Th * Th / 2
    r = sp.Matrix([R, 0, 0]) + s * sp.Matrix([u, v, w]) + C * sp.Matrix([0, y, z]) + C * sp.Matrix([-s * y * z * px, 0, 0])
    return r.applyfunc(upto2)


def energies(r):
    g = [r.applyfunc(along), sp.diff(r, y), sp.diff(r, z)]              # the columns of the placement's gradient
    strain = lambda i, j: upto2((g[i].dot(g[j]) - (1 if i == j else 0)) / 2)
    E11, E12, E13 = strain(0, 0), strain(0, 1), strain(0, 2)
    assert sp.expand(order(E11, 0) - (eps + eps ** 2 / 2)) == 0 and order(E12, 0) == 0 and order(E13, 0) == 0
    rt = r.applyfunc(rate)
    return {'material': section(E / 2 * order(E11, 1) ** 2 + 2 * G * (order(E12, 1) ** 2 + order(E13, 1) ** 2)),
            'tension': section(E * order(E11, 0) * order(E11, 2)),
            'inertia': section(order(rho / 2 * rt.dot(rt), 2)),
            'coriolis': section(order(rho * Om * (r[0] * rt[1] - r[1] * rt[0]), 2)),
            'centrifugal': section(order(rho * Om ** 2 / 2 * (r[0] ** 2 + r[1] ** 2), 2))}


A, If, Il, Gam, J = c * h, c * h ** 3 / 12, c ** 3 * h / 12, c ** 3 * h ** 3 / 144, c * h ** 3 / 3
N0, m, m22, m33 = E * A * (eps + eps ** 2 / 2), rho * A, rho * If, rho * Il

# the named terms: key -> (origin, density on the Euler-Bernoulli placements, density on Timoshenko's); None where the
# placement does not generate it
TERMS = {
    'stretch':           ('material', E * A * (1 + eps) ** 2 / 2 * ux ** 2, E * A * (1 + eps) ** 2 / 2 * ux ** 2),
    'bending':           ('material', E * (1 + eps) ** 2 / 2 * (If * wxx ** 2 + Il * vxx ** 2),
                          E * (1 + eps) ** 2 / 2 * (If * q2x ** 2 + Il * q3x ** 2)),
    'twist':             ('material', G * J * (1 + eps / 2) ** 2 / 2 * px ** 2, G * J * (1 + eps / 2) ** 2 / 2 * px ** 2),
    'warping':           ('material', E * Gam * (1 + eps) ** 2 / 2 * pxx ** 2, E * Gam * (1 + eps) ** 2 / 2 * pxx ** 2),
    'shear':             ('material', None, G * A / 2 * ((vx - (1 + eps) * q3) ** 2 + (wx + (1 + eps) * q2) ** 2)),
    'shear_of_stretch':  ('material', G * eps ** 2 / 2 * (A * (vx ** 2 + wx ** 2) + Il * px ** 2), G * eps ** 2 / 2 * Il * px ** 2),
    'tension_slope':     ('tension', N0 / 2 * (ux ** 2 + vx ** 2 + wx ** 2), N0 / 2 * (ux ** 2 + vx ** 2 + wx ** 2)),
    'trapeze':           ('tension', N0 / A * (If + Il) / 2 * px ** 2, N0 / A * (If + Il) / 2 * px ** 2),
    'tension_curvature': ('tension', N0 / A / 2 * (If * wxx ** 2 + Il * vxx ** 2 + Gam * pxx ** 2),
                          N0 / A / 2 * (If * q2x ** 2 + Il * q3x ** 2 + Gam * pxx ** 2)),
    'translation':       ('inertia', m / 2 * (ut ** 2 + vt ** 2 + wt ** 2), m / 2 * (ut ** 2 + vt ** 2 + wt ** 2)),
    'rotary':            ('inertia', (m33 * vxt ** 2 + m22 * wxt ** 2) / 2, (m33 * q3t ** 2 + m22 * q2t ** 2) / 2),
    'polar':             ('inertia', (m22 + m33) / 2 * pt ** 2, (m22 + m33) / 2 * pt ** 2),
    'warping_inertia':   ('inertia', rho * Gam / 2 * pxt ** 2, rho * Gam / 2 * pxt ** 2),
    'coriolis':          ('coriolis', m * Om * (u * vt - v * ut), m * Om * (u * vt - v * ut)),
    'gyroscopic':        ('coriolis', m22 * Om * (wx * pt - p * wxt), -m22 * Om * (q2 * pt - p * q2t)),
    'total_derivative':  ('coriolis', m33 * Om / 2 * (wx * pt + p * wxt), -m33 * Om / 2 * (q2 * pt + p * q2t)),
    'centrifugal_axis':  ('centrifugal', m * Om ** 2 / 2 * (u ** 2 + v ** 2), m * Om ** 2 / 2 * (u ** 2 + v ** 2)),
    'propeller':         ('centrifugal', -(m33 - m22) * Om ** 2 / 2 * p ** 2, -(m33 - m22) * Om ** 2 / 2 * p ** 2),
    'softening_m22':     ('centrifugal', m22 * Om ** 2 / 2 * p ** 2, None),
    'rotary_centrifugal_flap': ('centrifugal', m22 * Om ** 2 / 2 * wx ** 2, m22 * Om ** 2 / 2 * q2 ** 2),
    'rotary_centrifugal_lag':  ('centrifugal', m33 * Om ** 2 / 2 * vx ** 2, None),
    'warping_centrifugal':     ('centrifugal', rho * Gam * Om ** 2 / 2 * px ** 2, rho * Gam * Om ** 2 / 2 * px ** 2),
}
# which named terms each placement generates (the rest it does not)
GENERATES = {
    'program':    [k for k in TERMS if k not in ('shear', 'total_derivative', 'propeller')],
    'turned':     [k for k in TERMS if k not in ('shear', 'softening_m22', 'rotary_centrifugal_lag')],
    'timoshenko': [k for k in TERMS if k not in ('softening_m22', 'rotary_centrifugal_lag')],
}

out = {'placements': {}, 'terms': {}}
for kind, keys in GENERATES.items():
    e = energies(placement(kind))
    col = 2 if kind == 'timoshenko' else 1
    for origin, total in e.items():
        named = sum((TERMS[k][col] for k in keys if TERMS[k][0] == origin and TERMS[k][col] is not None), sp.Integer(0))
        left = sp.simplify(sp.expand(total - named))
        assert left == 0, (kind, origin, left)
    for k in keys:
        assert TERMS[k][col] is not None and sp.expand(TERMS[k][col]) != 0, (kind, k)
    out['placements'][kind] = keys
    print('%-10s every term of the strain and the kinetic energy matched: %s' % (kind, ', '.join(keys)))
for k, (origin, eb, ti) in TERMS.items():
    out['terms'][k] = {'origin': origin, 'euler_bernoulli': None if eb is None else str(sp.factor(eb)),
                       'timoshenko': None if ti is None else str(sp.factor(ti)),
                       'generated_by': [kind for kind, keys in GENERATES.items() if k in keys]}
# the difference the turning makes: the kinetic energy of the turned section less that of the program's placement
diff = {o: sp.factor(sp.simplify(energies(placement('turned'))[o] - energies(placement('program'))[o]))
        for o in ('material', 'tension', 'inertia', 'coriolis', 'centrifugal')}
print('turned less program:', diff)
assert diff['material'] == 0 and diff['tension'] == 0 and diff['inertia'] == 0
assert sp.simplify(diff['centrifugal'] + m33 * Om ** 2 / 2 * (p ** 2 + vx ** 2)) == 0
out['turned_less_program'] = {k: str(v) for k, v in diff.items()}
# the section twisted first, then turned by its slopes: every term of the turned section, the total derivative in time
# twice as large; under its own key, so that 'placements' and 'terms' remain those of page v43
total_twist_first = m33 * Om * (wx * pt + p * wxt)
e_first, e_turned = energies(placement('twist_first')), energies(placement('turned'))
for origin, total in e_first.items():
    named = sum(((total_twist_first if k == 'total_derivative' else TERMS[k][1]) for k in GENERATES['turned']
                 if TERMS[k][0] == origin and TERMS[k][1] is not None), sp.Integer(0))
    left = sp.simplify(sp.expand(total - named))
    assert left == 0, ('twist_first', origin, left)
first_less = {o: sp.factor(sp.simplify(e_first[o] - e_turned[o])) for o in e_first}
assert all(first_less[o] == 0 for o in ('material', 'tension', 'inertia', 'centrifugal'))
assert sp.simplify(first_less['coriolis'] - m33 * Om / 2 * (wx * pt + p * wxt)) == 0
out['twist_first'] = {'generates': GENERATES['turned'], 'total_derivative': str(sp.factor(total_twist_first)),
                      'less_turned': {k: str(v) for k, v in first_less.items()}}
print('twist_first every term matched, the terms of turned with the total derivative', out['twist_first']['total_derivative'])
print('twist_first less turned:', first_less)
json.dump(out, open(sys.argv[1], 'w'), indent=1)
print('wrote', sys.argv[1])
