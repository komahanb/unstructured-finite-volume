"""The pairing of two designs' modes by name (term_shares.py), checked: the sign changes of each mode's dominant
field along the span, the n-th flap mode's n - 1, and the modal assurance criterion between the modes of the same
name, |z_a^H W z_b|^2 / (z_a^H W z_a z_b^H W z_b), z a mode's dominant field at the nodes of the second variation and
W their weights. The runs need shares = yes, and the two designs the same nodes.

    python3 -I check_mode_pairing.py <this directory> <initial ringing.jsonl> <optimized ringing.jsonl>
"""
import json
import sys

import numpy as np

sys.path.insert(0, sys.argv[1])
import extract_natural_frequencies as enf  # noqa: E402

FIELD = {'flap': 'w', 'lag': 'v', 'torsion': 'phi', 'axial': 'u'}


def shapes(path):
    captured = {}
    original = enf.stiffness

    def spy(var, lam, c, sl):
        captured['args'] = (var, lam, c, sl)
        return original(var, lam, c, sl)
    enf.stiffness = spy
    try:
        r = enf.results(path, top=20.0)[0]
    finally:
        enf.stiffness = original
    var, lam, c, sl = captured['args']
    rec = enf.ringing(path)[0]
    places = np.array(rec['variation_places'], dtype=float)
    x = places[:, 0] if places.ndim == 2 else places
    order = np.argsort(x, kind='stable')
    out = {}
    for m in r['modes']:
        k = int(np.argmin(np.abs(lam - complex(*m['lambda']))))
        field = FIELD[m['name'].split()[0]]
        J = np.array(var['jets'][field], dtype=float)
        z = ((J[sl] - J[sl].mean(0)).T @ c[:, k])[order]
        z = z * np.exp(-1j * np.angle(z[np.argmax(np.abs(z))]))
        real = np.real(z)
        big = np.abs(real) > 1e-6 * np.max(np.abs(real))
        signs = np.sign(real[big])
        out[m['name']] = {'f': m['f'], 'field': field, 'z': z, 'w': np.array(var['weights'], dtype=float)[order],
                          'changes': int(np.sum(signs[1:] != signs[:-1])),
                          'imag': float(np.max(np.abs(np.imag(z))) / np.max(np.abs(z)))}
    return out, x[order]


a, xa = shapes(sys.argv[2])
b, xb = shapes(sys.argv[3])
assert np.allclose(xa, xb), 'the nodes differ'
print('nodes along the span: %d, from %.4f to %.4f m' % (len(xa), xa[0], xa[-1]))
for name in a:
    line = '%-10s initial %8.4f /rev, %d sign changes of %s (imaginary part %.1e)' % (
        name, a[name]['f'], a[name]['changes'], a[name]['field'], a[name]['imag'])
    if name in b:
        za, zb, w = a[name]['z'], b[name]['z'], a[name]['w']
        mac = abs(np.sum(w * np.conj(za) * zb)) ** 2 / (np.sum(w * abs(za) ** 2) * np.sum(w * abs(zb) ** 2))
        line += ';  optimized %8.4f /rev, %d sign changes;  MAC %.4f' % (b[name]['f'], b[name]['changes'], mac)
    print(line)
for name in b:
    if name not in a:
        print('%-10s optimized only %8.4f /rev, %d sign changes of %s' % (name, b[name]['f'], b[name]['changes'],
                                                                        b[name]['field']))
