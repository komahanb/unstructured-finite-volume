"""The checks of page v44 at Omega_ref on the installed program (commit 968c601, installed 2026-11-30 17:40:51 EST),
from the modes extract_natural_frequencies.py wrote for each run of run_reference_speed_checks_v43.sh with that binary
(modes.json in each run's directory):
- the run of the listed settings against the sweep's r10 in fan_generated.json;
- twice the step and ten times the initial rates against that run;
- the torsion of 33 and 65 span points against the model of the installed program's terms, namely
  program_beam_model.torsion with alpha 1 and beta 1 multiplied by the shift of the derived kinetic energy's terms
  (frequency_shift_of_generated_kinetic_energy.json);
- the bending of 65 span points against 33.

    python3 -I check_reference_speed_v44.py <fan dir> <runs dir> <out.json>"""
import json, os, sys

FAN, RUNS, OUT = sys.argv[1:4]
sys.argv = [sys.argv[0], FAN]
sys.path.insert(0, FAN)
import program_beam_model                                             # noqa: E402


def modes(name):
    return {m['name']: m for m in json.load(open(os.path.join(RUNS, name, 'modes.json')))[0]['modes']}


def change(a, b):
    """The greatest relative change of the frequencies of a from those of b, over the modes both name: the change, the
    number of modes and the mode that changes most."""
    common = [k for k in b if k in a]
    most = max(common, key=lambda k: abs(a[k]['f'] - b[k]['f']) / b[k]['f'])
    return abs(a[most]['f'] - b[most]['f']) / b[most]['f'], len(common), most


generated = json.load(open(os.path.join(FAN, 'fan_generated.json')))
sweep = next(p for p in generated['program'] if abs(p['ratio'] - 1.0) < 1e-9)
sweep = {m['name']: m for m in sweep['modes']}
shift = json.load(open(os.path.join(FAN, 'frequency_shift_of_generated_kinetic_energy.json')))
at = [abs(r - 1.0) < 1e-9 for r in shift['ratios']].index(True)
base, step, rates, fine = modes('r10'), modes('r10h'), modes('r10k'), modes('r10_fine')
model = [f * (1 + shift['modes']['torsion %d' % (k + 1)]['shift'][at])
         for k, f in enumerate(program_beam_model.torsion(1.0, alpha=1.0, beta=1.0)[:2])]
out = {'listed_against_sweep': change(base, sweep),
       'twice_the_step': change(step, base),
       'ten_times_the_rates': change(rates, base),
       'torsion_33': [base['torsion %d' % k]['f'] / model[k - 1] - 1 for k in (1, 2)],
       'torsion_65': [fine['torsion %d' % k]['f'] / model[k - 1] - 1 for k in (1, 2)],
       'bending_65_against_33': change({k: v for k, v in fine.items() if not k.startswith('torsion')},
                                       {k: v for k, v in base.items() if not k.startswith('torsion')})}
json.dump(out, open(OUT, 'w'), indent=1)
print('the listed settings against the sweep r10: greatest change %.1e over %d modes (%s)' % out['listed_against_sweep'])
print('twice the step: greatest change %.2e over %d modes (%s)' % out['twice_the_step'])
print('ten times the initial rates: greatest change %.2e over %d modes (%s)' % out['ten_times_the_rates'])
print('torsion 1 and 2 against the model of the installed terms, 33 span points: %+.4f%% %+.4f%%' % tuple(100 * v for v in out['torsion_33']))
print('torsion 1 and 2 against the model of the installed terms, 65 span points: %+.4f%% %+.4f%%' % tuple(100 * v for v in out['torsion_65']))
print('bending, 65 span points against 33: greatest change %.2e over %d modes (%s)' % out['bending_65_against_33'])
