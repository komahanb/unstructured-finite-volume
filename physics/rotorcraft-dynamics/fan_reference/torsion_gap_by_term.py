"""The gap of the program's torsion to DYMORE before and after the closure, and the share of each torsion term in the
model of the program's complete terms (program_beam_model.torsion, alpha 1 and beta 1, 256 elements): each share is the
complete model against the same model without that term, the warping restraint removed with its root condition (the
slope at the root free). Writes torsion_gap_by_term.txt.

    python3 -I torsion_gap_by_term.py <fan dir> <out.txt>

The first version of this output (gap_terms.txt, 2026-11-30, 03:40 EST) removed the warping term with the root's
slope still clamped, which gave the restraint 1.210, 1.103 and 1.062 per cent at 0.1, 1.0 and 1.2 Omega_ref; with
the slope free it is the figure below."""
import json, os, sys

FAN, OUT = sys.argv[1:3]
sys.argv = [sys.argv[0], FAN]
sys.path.insert(0, FAN)
import program_beam_model as sm                                           # noqa: E402

lines = []
for name, who in (('fan.json', 'installed'), ('fan_fix.json', 'closure')):
    F = json.load(open(os.path.join(FAN, name)))
    for nm in ('torsion 1', 'torsion 2'):
        d = {round(m['ratio'], 6): m['diff'] for m in F['matches'] if m['name'] == nm}
        lines.append('%-9s %s against DYMORE: 0.1 %+.3f%%, 1.0 %+.3f%%, 1.2 %+.3f%%' % (who, nm, 100 * d[0.1], 100 * d[1.0], 100 * d[1.2]))
lines[0:2] = [l.replace('installed', 'before   ', 1) for l in lines[0:2]]
for r in (0.1, 1.0, 1.2):
    full = sm.torsion(r, 1.0, 1.0)[0]
    free = sm.torsion(r, 1.0, 1.0, warping=False)[0]
    no_trapeze = sm.torsion(r, 0.0, 1.0)[0]
    neither = sm.torsion(r, 0.0, 1.0, warping=False)[0]
    no_moment = sm.torsion(r, 1.0, 0.0)[0]
    lines.append('complete-term model, torsion 1 at %.1f: warping restraint %+.3f%%, trapeze %+.3f%%, both %+.3f%%, '
                 'propeller moment %+.3f%% (each the complete model against it without that term)'
                 % (r, 100 * (full / free - 1), 100 * (full / no_trapeze - 1), 100 * (full / neither - 1), 100 * (full / no_moment - 1)))
open(OUT, 'w').write('\n'.join(lines) + '\n')
print('\n'.join(lines))
