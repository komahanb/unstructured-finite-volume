"""The natural frequencies of a flexible blade from its ringing record (rotorcraft_dynamics, kick > 0).

At every instant after the first the blade's law of motion holds among its stored values q, their
rates q_t and their accelerations q_tt, whatever scheme formed the rates. About the equilibrium the law
is linear, x_t = A x + b with x = [q; q_t], so A is read from the instants by least squares on the
subspace the ringing explores (the SVD of the centred states, cut at a relative singular value), and
its eigenvalues are those of the blade's semi-discrete law about its equilibrium, independent of the
step of the march. Each mode is named by the field that bears most of its kinetic energy: u axial,
v lag, w flap, phi torsion.

    python3 -I extract_natural_frequencies.py rotorcraft_ringing.jsonl [--cut 1e-10] [--json out.json]
"""
import argparse
import gzip
import json
import os
import sys

import numpy as np

OMEGA_REF = 109.12
FIELDS = ['u', 'v', 'w', 'phi']
NAMES = {'u': 'axial', 'v': 'lag', 'w': 'flap', 'phi': 'torsion'}


def ringing(path):
    """The ringing records of a run, read from path or, when it is absent, from path + '.gz'."""
    out = []
    with (open(path) if os.path.exists(path) else gzip.open(path + '.gz', 'rt')) as f:
        for line in f:
            r = json.loads(line)
            if r.get('record') == 'ringing':
                out.append(r)
    return out


def modes(rec, cut=1e-10, first=1, last=None):
    """The eigenvalues of the law about the equilibrium, read from the instants first..last-1, each with
    its field's share of the kinetic energy; and the fit's measures."""
    fields = [f for f in FIELDS if f in rec]
    q = np.hstack([np.array(rec[f], dtype=float) for f in fields])          # instants x (fields*points)
    qt = np.hstack([np.array(rec[f + '_t'], dtype=float) for f in fields])
    qtt = np.hstack([np.array(rec[f + '_tt'], dtype=float) for f in fields])
    npnt = np.array(rec[fields[0]]).shape[1]
    sl = slice(first, last)
    q, qt, qtt = q[sl], qt[sl], qtt[sl]
    # the coefficients the clamp holds at zero are left out
    live = np.flatnonzero(np.max(np.abs(q), axis=0) + np.max(np.abs(qt), axis=0) > 0.0)
    owner = np.repeat(np.arange(len(fields)), npnt)[live]
    q, qt, qtt = q[:, live], qt[:, live], qtt[:, live]
    x = np.hstack([q, qt])
    xt = np.hstack([qt, qtt])
    # each field's displacements and rates scaled to one, a similarity that keeps the eigenvalues
    scale = np.ones(x.shape[1])
    n = q.shape[1]
    for k in range(len(fields)):
        cols = np.flatnonzero(owner == k)
        sq = np.sqrt(np.mean((q[:, cols] - q[:, cols].mean(0)) ** 2)) or 1.0
        st = np.sqrt(np.mean((qt[:, cols] - qt[:, cols].mean(0)) ** 2)) or 1.0
        scale[cols] = 1.0 / sq
        scale[n + cols] = 1.0 / st
    X = (x - x.mean(0)) * scale
    Xt = (xt - xt.mean(0)) * scale
    U, s, Wt = np.linalg.svd(X.T, full_matrices=False)
    r = int(np.sum(s > cut * s[0]))
    Ur, sr, Wr = U[:, :r], s[:r], Wt[:r].T
    At = Ur.T @ Xt.T @ Wr / sr
    lam, y = np.linalg.eig(At)
    phi = (Ur @ y) / scale[:, None]                                          # modes in the stored values
    # the fit: the derivatives the projected law gives against those recorded, on the subspace
    fit = np.linalg.norm(Ur @ (At @ (Ur.T @ X.T)) - Xt.T) / np.linalg.norm(Xt.T)
    mass = {'u': rec['density'] * rec['chord'] * rec['thickness'], 'v': rec['density'] * rec['chord'] * rec['thickness'],
            'w': rec['density'] * rec['chord'] * rec['thickness'],
            'phi': rec['density'] * rec['chord'] * rec['thickness'] * (rec['chord'] ** 2 + rec['thickness'] ** 2) / 12.0}
    out = []
    for k in range(len(lam)):
        if lam[k].imag <= 0.0:
            continue
        rates = phi[n:, k]
        share = np.array([mass[fields[j]] * np.sum(np.abs(rates[owner == j]) ** 2) for j in range(len(fields))])
        share = share / share.sum()
        out.append({'lambda': [lam[k].real, lam[k].imag], 'omega': lam[k].imag, 'f': lam[k].imag / OMEGA_REF,
                    'damping': -lam[k].real / abs(lam[k]), 'field': fields[int(np.argmax(share))],
                    'share': {fields[j]: float(share[j]) for j in range(len(fields))}})
    out.sort(key=lambda m: m['omega'])
    return out, {'rank': r, 'states': X.shape[1], 'instants': X.shape[0], 'fit': float(fit),
                 'singular': [float(v) for v in s[:r][[0, -1]]] if r else []}


def named(ms, top=16.0, tol=1e-3):
    """The modes up to top/rev of Omega_ref, numbered within each field. The blade about its equilibrium
    is conservative and gyroscopic, so its eigenvalues are imaginary; an eigenvalue whose real part
    exceeds tol of its modulus belongs to a direction the ringing explores only at the level of rounding,
    and is left out."""
    count = {}
    out = []
    for m in ms:
        if m['f'] > top:
            break
        if abs(m['damping']) > tol:
            continue
        count[m['field']] = count.get(m['field'], 0) + 1
        out.append({**m, 'name': '%s %d' % (NAMES[m['field']], count[m['field']])})
    return out


def results(path, cut=1e-10, top=16.0, tol=1e-3):
    """The modes of each ringing record of a run, as main prints them and as the service gives them with a
    run's results: for each flexible blade its speed, its kick, the fit's measures and its modes up to top/rev
    named (named), each with halves, its distance in /rev from the nearest mode read from the first half of
    the instants and from the second half alone."""
    out = []
    for rec in ringing(path):
        ms, info = modes(rec, cut)
        half = len(rec['instants']) // 2
        ms1, _ = modes(rec, cut, 1, half)
        ms2, _ = modes(rec, cut, half, None)
        ns = named(ms, top, tol)
        for m in ns:
            m['halves'] = [min((abs(o['f'] - m['f']) for o in ms1), default=float('nan')),
                           min((abs(o['f'] - m['f']) for o in ms2), default=float('nan'))]
        left = [abs(m['damping']) for m in ms if m['f'] <= top and abs(m['damping']) > tol]
        out.append({'blade': rec['blade'], 'scenario': rec.get('scenario'), 'speed': rec['speed'],
                    'ratio': rec['speed'] / OMEGA_REF, 'kick': rec['kick'], 'info': info, 'modes': ns,
                    'left_out': len(left), 'least_left_out': min(left) if left else None,
                    'instants_t': [rec['instants'][0], rec['instants'][-1], len(rec['instants'])]})
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('path')
    ap.add_argument('--cut', type=float, default=1e-10)
    ap.add_argument('--top', type=float, default=16.0)
    ap.add_argument('--tol', type=float, default=1e-3)
    ap.add_argument('--json')
    a = ap.parse_args()
    out = results(a.path, a.cut, a.top, a.tol)
    for r in out:
        info, ns = r['info'], r['modes']
        print('blade %s, speed %.6g rad/s = %.4g Omega_ref, kick %.3g: rank %d of %d states, %d instants, fit %.2e'
              % (r['blade'], r['speed'], r['ratio'], r['kick'], info['rank'], info['states'], info['instants'],
                 info['fit']))
        print('  left out %d below %g/rev, the least |Re|/|lam| among them %.2e; the greatest kept %.2e'
              % (r['left_out'], a.top, r['least_left_out'] if r['left_out'] else float('nan'),
                 max(abs(m['damping']) for m in ns) if ns else float('nan')))
        for m in ns:
            print('  %-10s %12.7f /rev   Re/|lam| %9.2e   halves %8.1e %8.1e   shares %s' % (
                m['name'], m['f'], -m['damping'], m['halves'][0], m['halves'][1],
                ' '.join('%s %.3f' % (k, v) for k, v in m['share'].items())))
    if a.json:
        json.dump(out, open(a.json, 'w'), indent=1)


if __name__ == '__main__':
    main()
