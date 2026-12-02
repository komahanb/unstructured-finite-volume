"""The natural frequencies of a flexible blade from its ringing record (rotorcraft_dynamics, kick > 0).

At every instant after the first the blade's law of motion holds among its stored values q, their
rates q_t and their accelerations q_tt, whatever scheme formed the rates. About the equilibrium the law
is linear, x_t = A x + b with x = [q; q_t], so A is read from the instants by least squares on the
subspace the ringing explores (the SVD of the centred states, cut at a relative singular value), and
its eigenvalues are those of the blade's semi-discrete law about its equilibrium, independent of the
step of the march. Each mode is named by the field that bears most of its kinetic energy: u axial,
v lag, w flap, phi torsion.

A run with shares = yes also records the second variation of each term of the blade's Lagrangian,
L = T - V - V_g, at the nodes of the first instant (multibody_dynamics, second_variation), and the
blade's jet at those nodes at every instant. A mode is a sum of the centred instants, so its jet at
the nodes is the same sum of theirs, exactly; its stiffness k = q^H K q, K the block of the places in
-L, then divides among the terms, the state (at rest, and the change by the deformation, the
prestress) and the pairs of rows of the jet (stiffness). Each share is signed: the kinetic energy's
block of the places is the softening of the spin and the moment of the propeller. By Hellmann and
Feynman the shares are also the ratios of the frequency's derivatives in a factor on each term. The
residual of the mode's law, |q^H (lam^2 M + lam G + K) q| / |k| from the second variation alone,
checks the record against the fit.

    python3 -I extract_natural_frequencies.py rotorcraft_ringing.jsonl [--cut 1e-10] [--json out.json]
        [--shares 6]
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


def position_of(label):
    """The row of the places a row of the second variation is the rate of, and whether it is a rate:
    w_xt the rate of w_x, w_t of w."""
    field, _, orders = label.partition('_')
    if 't' not in orders:
        return label, False
    orders = orders.replace('t', '', 1)
    return (field + '_' + orders if orders else field), True


def variation(rec):
    """The second variation of the terms of the blade's Lagrangian at the nodes of the first instant, as
    the ringing record writes it with shares (rotorcraft_dynamics, ringing_record): the rows of the jet,
    the terms, the nodes' weights, the pairs of rows (numbered from zero here), each term's Hessian in
    them at the equilibrium and at rest, pairs x nodes, the blade's jet at the nodes in each row of the
    places at every instant, instants x nodes, and the defect of the split; None without shares."""
    if 'variation_rows' not in rec:
        return None
    terms = rec['variation_terms']
    return {'rows': rec['variation_rows'], 'terms': terms,
            'weights': np.array(rec['variation_weights'], dtype=float),
            'pairs': np.array([rec['variation_first'], rec['variation_second']], dtype=int).T - 1,
            'equilibrium': {t: np.array(rec['equilibrium_' + t], dtype=float) for t in terms},
            'rest': {t: np.array(rec['rest_' + t], dtype=float) for t in terms},
            'jets': {r: np.array(rec['node_jets_' + r], dtype=float) for r in rec['variation_rows']
                     if not position_of(r)[1]},
            'defect': rec.get('variation_defect')}


# the sign of each term in the stiffness, the block of the places in -L, L = T - V - V_g
SIGN = {'kinetic': -1.0, 'potential': 1.0, 'gravitational': 1.0}


def stiffness(var, lam, c, sl):
    """Each mode's stiffness k = q^H K q divided among the terms, the state and the pairs of rows, and
    the residual of its law, |q^H (lam^2 M + lam G + K) q| / |k|, from the second variation alone: the
    modes q = (x - mean)^T c of the centred instants sl, so that their jets at the nodes are the same
    sums of the nodes' jets, a rate's row reading lam times its place's. M is the kinetic energy's block
    of the rates, N its block of the rates by the places, G = N - N^T. A share is keyed term|state|a|b,
    the state rest or deformation, the pair of rows a, b counted in both orders."""
    w = var['weights']
    jets = {r: (J[sl] - J[sl].mean(0)).T @ c for r, J in var['jets'].items()}      # nodes x modes
    rows = [position_of(r) for r in var['rows']]
    out = []
    for n in range(c.shape[1]):
        z = [jets[place][:, n] for place, _ in rows]
        k, m, nq, nqt = 0.0, 0.0, 0.0j, 0.0j
        parts = {}
        for j, (a, b) in enumerate(var['pairs']):
            rate_a, rate_b = rows[a][1], rows[b][1]
            form = w * np.abs(z[a]) ** 2 if a == b else w * 2.0 * np.real(np.conj(z[a]) * z[b])
            for t in var['terms']:
                he, hr = var['equilibrium'][t][j], var['rest'][t][j]
                if not (rate_a or rate_b):
                    for state, h in (('rest', hr), ('deformation', he - hr)):
                        value = SIGN[t] * float(form @ h)
                        if value != 0.0:
                            key = '%s|%s|%s|%s' % (t, state, var['rows'][a], var['rows'][b])
                            parts[key] = parts.get(key, 0.0) + value
                    k += SIGN[t] * float(form @ he)
                elif rate_a and rate_b:
                    m += float(form @ he)
                else:
                    v, p = (a, b) if rate_a else (b, a)
                    nq += np.sum(w * he * np.conj(z[v]) * z[p])
                    nqt += np.sum(w * he * np.conj(z[p]) * z[v])
        residual = lam[n] ** 2 * m + lam[n] * (nq - nqt) + k
        out.append({'k': k, 'm': m, 'residual': float(abs(residual) / abs(k)) if k else float('nan'),
                    'shares': {key: value / k for key, value in sorted(parts.items(), key=lambda e: -abs(e[1]))}})
    return out


def modes(rec, cut=1e-10, first=1, last=None, shares=False):
    """The eigenvalues of the law about the equilibrium, read from the instants first..last-1, each with
    its field's share of the kinetic energy and, with shares where the record has the second variation,
    the division of its stiffness among the terms (stiffness); and the fit's measures."""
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
    var = variation(rec) if shares else None
    stiff = stiffness(var, lam, Wr @ (y / sr[:, None]), sl) if var else None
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
        if stiff:
            out[-1]['stiffness'] = stiff[k]
    out.sort(key=lambda m: m['omega'])
    info = {'rank': r, 'states': X.shape[1], 'instants': X.shape[0], 'fit': float(fit),
            'singular': [float(v) for v in s[:r][[0, -1]]] if r else []}
    if var:
        info['split_defect'] = var['defect']
    return out, info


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
        ms, info = modes(rec, cut, shares=True)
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
    ap.add_argument('--shares', type=int, default=0, help='print the largest shares of each mode\'s stiffness')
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
        if 'split_defect' in info:
            print('  the second variation: the defect of the split L = T - V - V_g %.2e' % info['split_defect'])
        for m in ns:
            print('  %-10s %12.7f /rev   Re/|lam| %9.2e   halves %8.1e %8.1e   shares %s' % (
                m['name'], m['f'], -m['damping'], m['halves'][0], m['halves'][1],
                ' '.join('%s %.3f' % (k, v) for k, v in m['share'].items())))
            if a.shares and 'stiffness' in m:
                st = m['stiffness']
                print('     its law\'s residual from the second variation %.2e; the stiffness by term, state and rows:'
                      % st['residual'])
                for key, value in list(st['shares'].items())[:a.shares]:
                    print('       %+8.4f  %s' % (value, key))
    if a.json:
        json.dump(out, open(a.json, 'w'), indent=1)


if __name__ == '__main__':
    main()
