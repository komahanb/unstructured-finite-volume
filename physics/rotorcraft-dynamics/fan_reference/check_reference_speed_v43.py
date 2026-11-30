"""The checks of page v43 at Omega_ref on the installed program, from the modes extract_natural_frequencies.py wrote for
each run of run_reference_speed_checks_v43.sh (modes.json in each run's directory): the run of the listed settings
against the sweep's r10 in fan_fix.json, twice the step and ten times the initial rates against that run, and the
torsion of 33 and 65 span points against the model of the program's complete terms (program_beam_model.torsion with
alpha 1, beta 1).

    python3 -I check_reference_speed_v43.py <fan dir> <runs dir> <out.json>"""
import json, os, sys

FAN, RUNS, OUT = sys.argv[1:4]
sys.argv = [sys.argv[0], FAN]
sys.path.insert(0, FAN)
import program_beam_model                                             # noqa: E402

def modes(name):
    return {m['name']: m for m in json.load(open(os.path.join(RUNS, name, 'modes.json')))[0]['modes']}

def change(a, b):
    """The greatest relative change of the frequencies of a from those of b, over the modes both name."""
    common = [k for k in b if k in a]
    return max(abs(a[k]['f'] - b[k]['f']) / b[k]['f'] for k in common), len(common)

fix = json.load(open(os.path.join(FAN, 'fan_fix.json')))
sweep = next(p for p in fix['program'] if abs(p['ratio'] - 1.0) < 1e-9)
sweep = {m['name']: m for m in sweep['modes']}
base, step, rates, fine = modes('r10'), modes('r10h'), modes('r10k'), modes('r10_fine')
complete = program_beam_model.torsion(1.0, alpha=1.0, beta=1.0)[:2]
out = {'listed_against_sweep': change(base, sweep),
       'twice_the_step': change(step, base),
       'ten_times_the_rates': change(rates, base),
       'torsion_33': [base['torsion %d' % k]['f'] / complete[k - 1] - 1 for k in (1, 2)],
       'torsion_65': [fine['torsion %d' % k]['f'] / complete[k - 1] - 1 for k in (1, 2)],
       'bending_65_against_33': change({k: v for k, v in fine.items() if not k.startswith('torsion')},
                                       {k: v for k, v in base.items() if not k.startswith('torsion')})}
json.dump(out, open(OUT, 'w'), indent=1)
print('the listed settings against the sweep r10: greatest change %.1e over %d modes' % out['listed_against_sweep'])
print('twice the step: greatest change %.2e over %d modes' % out['twice_the_step'])
print('ten times the initial rates: greatest change %.2e over %d modes' % out['ten_times_the_rates'])
print('torsion 1 and 2 against the complete-term model, 33 span points: %+.4f%% %+.4f%%' % tuple(100 * v for v in out['torsion_33']))
print('torsion 1 and 2 against the complete-term model, 65 span points: %+.4f%% %+.4f%%' % tuple(100 * v for v in out['torsion_65']))
print('bending, 65 span points against 33: greatest change %.2e over %d modes' % out['bending_65_against_33'])
