"""The recorded sweep of the page's Fan plot tab: a uniform solid blade of HART-II's planform (its radius, root cut-out
and chord) clamped at its cap's outer face, one run of the rotor service a speed (runs_real_life.json, written by the sweep's driver from each run's status and its
results' modes), each speed's march from setups_real_life.json.

    python3 -I assemble_real_fan.py [runs_real_life.json] [fan_real_life.json]
"""
import json
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
RUNS = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, 'runs_real_life.json')
OUT = sys.argv[2] if len(sys.argv) > 2 else os.path.join(HERE, 'fan_real_life.json')
SETUPS = os.path.join(HERE, 'setups_real_life.json')
OMEGA_REF = 109.12


def started(run_id):
    """The local time a run started, from its id (YYYYmmdd-HHMMSS-xxxxxx)."""
    return time.mktime(time.strptime(run_id[:15], '%Y%m%d-%H%M%S'))


def torsion(s, speeds):
    """The torsion constant the laws of the recorded program gave the rectangle: the generated laws warped the section
    as a thin strip, the written laws took Saint-Venant's series to first order; and how much the warping found by the
    section's stationarity since commit 1bdfaf0 lowers the model's torsion at the recorded speeds."""
    if s['laws'] != 'generated':
        return ''
    sys.path.insert(0, HERE)
    import hart_blade_model as hb
    r = s['thickness'][0][0] / s['chord'][0][0]
    shifts = []
    for x in speeds:
        strip, found = hb.frequencies(x['ratio'], rotary=True)['torsion'], hb.frequencies(x['ratio'], rotary=True, found=True)['torsion']
        shifts += [100 * (1 - found[k] / strip[k]) for k in (0, 1)]
    return ('Under the generated laws of that program the section warped as a thin strip, so that its torsion constant was '
            'c t³/3, %.0f per cent above Saint-Venant\'s series for this rectangle, (1 − 0.63 t/c) c t³/3, which the written '
            'laws take. Since commit 1bdfaf0 the generated laws find the warping by the section\'s stationarity, which in the '
            'model lowers both torsion frequencies at these speeds by %.1f to %.1f per cent. ') % (
                100 * (1 / (1 - 0.63 * r) - 1), min(shifts), max(shifts))


def model(speeds):
    """The model of the program's terms (hart_blade_model.py, the section's rotary terms included) for the modes
    recorded, on speeds 0 to 1.35 of Omega_ref by 0.05, and the largest difference of a recorded frequency from it."""
    sys.path.insert(0, HERE)
    import hart_blade_model as hb
    names = sorted({m['name'] for s in speeds if s['modes'] for m in s['modes'] if m['name'].split()[0] in ('flap', 'lag', 'torsion')})
    cache = {}

    def at(r):
        if r not in cache:
            cache[r] = hb.frequencies(r, rotary=True)
        return cache[r]
    grid = [round(0.05 * k, 2) for k in range(28)]
    curves = [{'name': nm, 'pts': [[r, round(float(hb.pick(at(r), nm)), 6)] for r in grid]} for nm in names]
    largest = max((abs(m['f'] / float(hb.pick(at(round(s['ratio'], 2)), m['name'])) - 1.0)
                   for s in speeds if s['modes'] for m in s['modes'] if m['name'] in names), default=0.0)
    return {'curves': curves, 'largest': largest}


def main():
    runs, setups = json.load(open(RUNS)), json.load(open(SETUPS))
    speeds = []
    for key in sorted(runs, key=float):
        r, s = runs[key], setups[key]
        blade = (r.get('modes') or [{}])[0]
        speeds.append({
            'ratio': float(key), 'speed': s['speed'], 'id': r['id'], 'state': r.get('state', 'running'),
            'intervals': s['intervals'], 'instants': r.get('instants'), 'elapsed_s': r.get('elapsed_s'),
            'installed': r.get('installed'), 'fit': blade.get('info', {}).get('fit'), 'rank': blade.get('info', {}).get('rank'),
            'modes': [{k: m[k] for k in ('name', 'f', 'omega', 'field', 'damping', 'halves')} for m in blade.get('modes', [])]
                     if r.get('state') == 'finished' else None,
            'refused': r.get('modes_refused')})
    done = [x for x in speeds if x['modes']]
    first = min(started(x['id']) for x in speeds)
    last = max(started(x['id']) + (x['elapsed_s'] or 0) for x in speeds)
    span = (time.strftime('%Y-%m-%d %H:%M', time.localtime(first)) + ' to ' +
            time.strftime('%Y-%m-%d %H:%M %Z', time.localtime(last)))
    installed = sorted({x['installed'] for x in speeds if x['installed']})
    s0 = setups[sorted(setups, key=float)[0]]
    mo = model(speeds)
    out = {
        'title': 'Figure 1. The natural frequencies of a uniform solid blade of HART-II\'s planform, clamped at its cap, against the rotor speed',
        'caption': ('The recorded sweep: %d runs of the program installed at %s (commit 998632f), one a speed, %s, through the '
                    'Rotorcraft connector; %d of them with natural frequencies. The blade at 0° is a beam of the %s laws, %s on %d '
                    'span points, clamped at its cap\'s outer face, %.2f m, to its tip at %.1f m. Its section is a solid rectangle '
                    'of %.3f m by %.2f m with density %g kg/m³, modulus %g GPa and Poisson\'s ratio %g, the program\'s defaults. '
                    'The blade has HART-II\'s radius, root cut-out and chord (DLR\'s rotor definition data), but it is not '
                    'HART-II\'s blade, which is bolted to its hub at 0.15 m and whose section, mass and stiffness differ. '
                    '%sGravity is %g and the kick %g m/s. The dashed curves are the model of the program\'s terms '
                    '(hart_blade_model.py): the same beam about its stretched equilibrium, on Hermite elements, every '
                    'recorded frequency within %.3f per cent of it. The agreement tests that the program, its march and the '
                    'service\'s reading of the ringing solve the program\'s laws, not the laws themselves, which leave out '
                    'shear. Both axes are over Ω_ref = 109.12 rad/s.')
                   % (len(speeds), ', '.join(installed) or 'unknown', span, len(done), s0['laws'], s0['method_0'],
                      s0['span_points'], s0['root'], s0['tip'], s0['chord'][0][0], s0['thickness'][0][0], s0['density'],
                      s0['modulus'] / 1e9, s0['poisson'], torsion(s0, done), s0['gravity'], s0['kick'], 100 * mo['largest']),
        'installed': installed, 'commit': '998632f', 'omega_ref': OMEGA_REF, 'speeds': speeds, 'model': mo}
    json.dump(out, open(OUT, 'w', encoding='utf-8'), ensure_ascii=False, indent=1)
    print('wrote', OUT, len(speeds), 'speeds,', len(done), 'with modes;', span)


if __name__ == '__main__':
    main()
