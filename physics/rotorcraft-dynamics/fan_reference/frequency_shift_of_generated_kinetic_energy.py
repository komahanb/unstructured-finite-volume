"""The shift of each natural frequency of the rotating strip that the terms of the generated kinetic energy cause, in the
reference model of the program's terms, at each of the benchmark's twelve speeds.

Since commit 968c601 (installed 2026-11-30 17:40:51 EST) the program derives the kinetic energy of a beam of the generated
laws from its kinematic description, as it derives the strain energy. Compared with the kinetic energy that the program
formed by hand before, this adds the rotary inertia of bending with its centrifugal term, the gyroscopic coupling of flap
and twist and the warping inertia. This script solves the reference model of the program's terms with and without those
terms at each speed: flap and torsion together (check_generated_kinetic_energy.flap_and_torsion) and the lag with its
extension and Coriolis coupling (frequency_shift_of_missing_terms.lag). Page v44 multiplies the model of the program's
terms in fan_fix.json by these shifts to obtain the model of the installed program's terms.

    python3 -I frequency_shift_of_generated_kinetic_energy.py <this directory> <out.json>
"""
import json, sys

FAN, OUT = sys.argv[1:3]
sys.argv = [sys.argv[0], FAN]                         # the models read their directory from argv
sys.path.insert(0, FAN)
import check_generated_kinetic_energy as gk          # noqa: E402

fs = gk.fs
out = {'ratios': [round(r, 6) for r in fs.RATIOS], 'modes': {}}
for r in fs.RATIOS:
    base, full = gk.flap_and_torsion(False, ratio=r), gk.flap_and_torsion(True, ratio=r)
    for j, (b, f) in enumerate(zip(fs.lag(r, False), fs.lag(r, True))):
        base['lag %d' % (j + 1)], full['lag %d' % (j + 1)] = (b, 1.0), (f, 1.0)
    for name in sorted(set(base) & set(full)):
        e = out['modes'].setdefault(name, {'base': [], 'full': [], 'shift': [], 'share': []})
        e['base'].append(base[name][0])
        e['full'].append(full[name][0])
        e['shift'].append(full[name][0] / base[name][0] - 1)
        e['share'].append(min(base[name][1], full[name][1]))
    print('%.1f  %s' % (r, '  '.join('%s %+.2e' % (k, full[k][0] / base[k][0] - 1) for k in sorted(set(base) & set(full)))))
complete = {k: v for k, v in out['modes'].items() if len(v['shift']) == len(fs.RATIOS)}
out['modes'] = complete
json.dump(out, open(OUT, 'w'), indent=1)
print('modes at every speed:', sorted(complete), '; least share %.4f' % min(min(v['share']) for v in complete.values()))
print('wrote', OUT)
