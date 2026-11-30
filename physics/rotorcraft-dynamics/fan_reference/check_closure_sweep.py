"""The patched program (the section's moments turned by its twist) against the model of its complete terms and against
the installed program, one run directory at a time.
    python3 -I check_closure_sweep.py <fan dir> <run dir> [<run dir> ...]"""
import json, os, sys
FAN = sys.argv[1]
sys.path.insert(0, FAN)
from extract_natural_frequencies import ringing, modes, named, OMEGA_REF   # noqa: E402
import program_beam_model                                  # noqa: E402

F = json.load(open(os.path.join(FAN, 'fan.json')))
installed = {round(p['ratio'], 6): {m['name']: m['f'] for m in p['modes']} for p in F['program']}
dym = {}
for m in F['matches']:
    dym.setdefault(round(m['ratio'], 6), {})[m['name']] = m['dymore']
for path in sys.argv[2:]:
    rec = ringing(os.path.join(path, 'rotorcraft_ringing.jsonl'))[0]
    ms, info = modes(rec)
    ns = {m['name']: m for m in named(ms)}
    r = round(rec['speed'] / OMEGA_REF, 6)
    fixed = program_beam_model.torsion(r, alpha=1.0, beta=1.0)[:2]
    model = program_beam_model.frequencies(r, True, gamma=0.0)['torsion'][:2]
    largest_re = max(abs(m['damping']) for m in ns.values() if m['f'] <= 16.0)
    line = ['%.1f' % r]
    for k in (1, 2):
        nm = 'torsion %d' % k
        f = ns[nm]['f']
        line.append('%s %.6f: complete-term model %+.4f%%, installed %+.3f%%, DYMORE %+.3f%%' % (
            nm, f, 100 * (f - fixed[k - 1]) / fixed[k - 1], 100 * (f - installed[r][nm]) / installed[r][nm],
            100 * (f - dym[r][nm]) / dym[r][nm]))
    bend = [abs(ns[nm]['f'] - installed[r][nm]) / installed[r][nm] for nm in installed[r] if not nm.startswith('torsion') and nm in ns]
    line.append('bending against installed, greatest %.1e over %d modes; largest Re/|lambda| kept %.1e' % (max(bend), len(bend), largest_re))
    print('\n  '.join(line))
