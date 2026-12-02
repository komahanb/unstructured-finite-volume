"""Each fan-plot mode's stiffness divided among the terms of a beam's Lagrangian, compared between designs.

A run with shares = yes and a kick records the second variation of each term of the blade's Lagrangian,
L = T - V - V_g, at the nodes of its first instant (multibody_dynamics, second_variation), and the ringing
fit divides each mode's stiffness k = q^H K q, K the block of the places in -L, among the terms, the state
(at rest, or the change by the deformation) and the pairs of rows of the jet (extract_natural_frequencies,
stiffness). This script names the pairs of a beam by the physics they state,

    flap bending        V at rest, w_xx w_xx          E I of the flap
    lag bending         V at rest, v_xx v_xx          E I of the lag
    torsion             V at rest, phi_x phi_x        G J
    warping restraint   V at rest, phi_xx phi_xx      E Gamma
    extension           V at rest, u_x u_x            E A
    tension on ...      V by the deformation, the slope or the twist rate squared, the axial force's work
                        (on the twist rate, the trapeze effect)
    spin softening      T, the displacements' block, the centrifugal force's loss on the turning plane
    propeller moment    T, the twist's block
    couplings           every pair of two fields
    other               the rest, gravity among them

and compares the designs mode by mode, at one speed, each mode with the mode of the same name in the other designs.
A share is signed and the shares of a mode sum to one. The modes are those up to --top per revolution of the
reference speed (16, as the fit names them, by default).

    python3 -I term_shares.py <ringing.jsonl> [<ringing.jsonl> ...] --names initial optimized [--top 20] [--json out]
"""
import argparse
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from extract_natural_frequencies import results  # noqa: E402

GROUPS = ['flap bending', 'lag bending', 'torsion', 'warping restraint', 'extension', 'tension on the flap slope',
          'tension on the lag slope', 'tension on the twist rate', 'spin softening', 'propeller moment', 'couplings',
          'other']
AT_REST = {('w', 'xx'): 'flap bending', ('v', 'xx'): 'lag bending', ('phi', 'x'): 'torsion',
           ('phi', 'xx'): 'warping restraint', ('u', 'x'): 'extension'}
BY_DEFORMATION = {('w', 'x'): 'tension on the flap slope', ('v', 'x'): 'tension on the lag slope',
                  ('phi', 'x'): 'tension on the twist rate'}


def group(key):
    """The physical term a share of a beam's stiffness belongs to, from its key term|state|a|b."""
    term, state, a, b = key.split('|')
    field_a, _, orders_a = a.partition('_')
    field_b, _, orders_b = b.partition('_')
    if field_a != field_b:
        return 'couplings'
    if orders_a != orders_b:
        return 'other'
    if term == 'potential':
        return (AT_REST if state == 'rest' else BY_DEFORMATION).get((field_a, orders_a), 'other')
    if term == 'kinetic' and orders_a == '':
        return 'propeller moment' if field_a == 'phi' else 'spin softening'
    return 'other'


def grouped(path, top=16.0):
    """The modes of the first ringing record of a run, each with its stiffness's shares by physical term."""
    r = results(path, top=top)[0]
    out = []
    for m in r['modes']:
        if 'stiffness' not in m:
            raise SystemExit('term_shares: %s has no second variation; run it with shares = yes' % path)
        shares = dict.fromkeys(GROUPS, 0.0)
        for key, value in m['stiffness']['shares'].items():
            shares[group(key)] += value
        out.append({'name': m['name'], 'f': m['f'], 'omega': m['omega'], 'residual': m['stiffness']['residual'],
                    'halves': m['halves'], 'shares': shares})
    return {'speed': r['speed'], 'ratio': r['ratio'], 'info': r['info'], 'modes': out}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('paths', nargs='+')
    ap.add_argument('--names', nargs='+')
    ap.add_argument('--top', type=float, default=16.0)
    ap.add_argument('--json')
    a = ap.parse_args()
    names = a.names or [os.path.basename(os.path.dirname(os.path.abspath(p))) for p in a.paths]
    designs = [{'name': n, **grouped(p, a.top)} for n, p in zip(names, a.paths)]
    for d in designs:
        print('%s: %.6g rad/s = %.4g Omega_ref; fit %.2e, rank %d; the split L = T - V - V_g to %.1e'
              % (d['name'], d['speed'], d['ratio'], d['info']['fit'], d['info']['rank'],
                 d['info'].get('split_defect', float('nan'))))
    modes = list(dict.fromkeys(m['name'] for d in designs for m in d['modes']))
    for name in modes:
        found = [next((m for m in d['modes'] if m['name'] == name), None) for d in designs]
        print('\n%-10s ' % name + '  '.join('%s %8.4f /rev (residual %.1e)' % (d['name'], m['f'], m['residual'])
                                            if m else '%s above %g/rev' % (d['name'], a.top)
                                            for d, m in zip(designs, found)))
        for g in GROUPS:
            values = [m['shares'][g] if m else None for m in found]
            if max(abs(v) for v in values if v is not None) < 5e-4:
                continue
            print('   %-28s ' % g + '  '.join('%+8.2f%%' % (100 * v) if v is not None else '%9s' % '-'
                                             for v in values))
    if a.json:
        json.dump({'groups': GROUPS, 'designs': designs}, open(a.json, 'w'), indent=1)


if __name__ == '__main__':
    main()
