"""The plate's twisting energy that the second variation at the nodes cannot see, mode by mode.

A plate's strain energy reads w_xy, its derivative along the span and the chord, through the shear strain
E_12 = (u_y + v_x) / 2 - z w_xy + ... of its Kirchhoff normal, so that its bending energy has the twisting
term D (1 - nu) w_xy^2, D = E h^3 / (12 (1 - nu^2)). The solution stores no derivative along two coordinates
at the nodes, and jet_slots gives such a component no slot, so that the second variation of a plate run with
shares lost that term: each mode's law from the second variation alone then has the residual
2 D (1 - nu) sum_nodes w |w_xy|^2 / k. This script rebuilds each mode's w_xy from its w_x at the four nodes
across each of two chord cells, the halves of the chord, a cubic in y there for the cubic splines of the
isogeometric plate, and prints that ratio beside the residual (extract_natural_frequencies, stiffness). The run is a plate's ringing with
shares = yes by a build before the refusal of plates (multibody_dynamics, second_variation); its setup record,
rotorcraft_dynamics.jsonl beside the ringing record, gives E, nu and h.

    python3 -I check_plate_twisting.py <this directory> <plate ringing.jsonl>
"""
import json
import os
import sys

import numpy as np

sys.path.insert(0, sys.argv[1])
import extract_natural_frequencies as enf  # noqa: E402


def material(path):
    """The modulus, Poisson's ratio and thickness of the run's setup record."""
    with open(os.path.join(os.path.dirname(os.path.abspath(path)), 'rotorcraft_dynamics.jsonl')) as f:
        setup = json.loads(f.readline())
    if setup.get('blade_0') != 'plate':
        raise SystemExit('check_plate_twisting: the run is of a plate')
    thickness = np.ravel(setup['thickness'])
    if thickness.size != 1:
        raise SystemExit('check_plate_twisting: the plate is of one thickness')
    return float(setup['modulus']), float(setup['poisson']), float(thickness[0])


def main():
    path = sys.argv[2]
    modulus, nu, h = material(path)
    D = modulus * h ** 3 / (12.0 * (1.0 - nu ** 2))
    captured = {}
    original = enf.stiffness

    def spy(var, lam, c, sl):
        captured['args'] = (var, lam, c, sl)
        return original(var, lam, c, sl)
    enf.stiffness = spy
    try:
        r = enf.results(path, top=16.0)[0]
    finally:
        enf.stiffness = original
    var, lam, c, sl = captured['args']
    places = np.array(enf.ringing(path)[0]['variation_places'], dtype=float)
    w = np.array(var['weights'], dtype=float)
    J = np.array(var['jets']['w_x'], dtype=float)
    slope = (J[sl] - J[sl].mean(0)).T @ c                                      # nodes x modes
    x, y = places[:, 0], places[:, 1]
    cells = {}
    for i in range(len(x)):
        cells.setdefault((round(x[i], 12), y[i] > 0.0), []).append(i)
    if {len(v) for v in cells.values()} != {4}:
        raise SystemExit('check_plate_twisting: a plate of two chord cells, four nodes across each')
    twist = np.zeros_like(slope)
    for idx in cells.values():
        idx = np.array(idx)
        powers = np.vander(y[idx], 4, increasing=True)
        rates = np.column_stack([np.zeros(4), np.ones(4), 2.0 * y[idx], 3.0 * y[idx] ** 2])
        twist[idx] = rates @ np.linalg.solve(powers, slope[idx])
    print('E %.6g Pa, nu %.3g, h %.4g m, D %.6g N m; %d nodes, in %d fours across a chord cell'
          % (modulus, nu, h, D, len(x), len(cells)))
    for m in r['modes']:
        n = int(np.argmin(np.abs(lam - complex(*m['lambda']))))
        st = m['stiffness']
        lost = float(np.sum(w * 2.0 * D * (1.0 - nu) * np.abs(twist[:, n]) ** 2))
        print('  %-10s %9.4f /rev   the twisting term over k %.3e   the law\'s residual %.3e'
              % (m['name'], m['f'], lost / st['k'], st['residual']))


if __name__ == '__main__':
    main()
