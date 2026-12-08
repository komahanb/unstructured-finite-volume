"""The chosen march and the refinement study of the scheme.

plot_scheme.py OUT.svg CHOSEN_DIR REFERENCE_DIR RUN_DIR ...: (a) the step h_n of each step of the
chosen march along the orbit, coloured by its family, from CHOSEN_DIR/setup.txt (march_placement =
windows) as the program builds it, with the burn arc shaded; (b) the error |W_nc - W_nc,ref| against
the stage solves for each RUN_DIR, windows and uniform DIRK(4) apart, W_nc,ref that of REFERENCE_DIR.
Writes scheme_table.csv beside OUT.svg: run, march, instants, stage solves, W_nc, error.
"""
import sys, os, re
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from parse_run import parse

plt.rcParams.update({'font.family': 'serif', 'font.serif': ['cmr10'], 'mathtext.fontset': 'cm',
                     'axes.formatter.use_mathtext': True, 'font.size': 9, 'axes.unicode_minus': False,
                     'svg.fonttype': 'path'})


def setup_of(run):
    return dict(line.split(' = ', 1) for line in open(f'{run}/setup.txt').read().splitlines() if ' = ' in line)


def windows_march(setup):
    """The steps of the windows as march_of_the_study builds them: (start, step, family) of each."""
    duration = float(setup['duration'])
    rows = [r.split() for r in setup['windows'].split(',')]
    steps, depth_needed, start, count = [], {'dirk': 1, 'bdf': None}, 0.0, 1
    for k, (scheme, order, h, end) in enumerate(rows):
        end = duration if k == len(rows) - 1 else float(end)
        m = max(1, round((end - start) / float(h)))
        for j in range(m):
            name = f'{scheme.upper()}({order})'
            if scheme == 'bdf' and int(order) > count:
                name = 'DIRK(4)'
            steps.append((start + j * (end - start) / m, (end - start) / m, name))
            count += 1
        start = end
    return steps


out, chosen, reference = sys.argv[1], sys.argv[2], sys.argv[3]
setup = setup_of(chosen)
burn = [float(x) for x in setup['burn'].split()]
W_ref = parse(reference)['W']
fig, axes = plt.subplots(1, 2, figsize=(7.6, 2.8), gridspec_kw={'width_ratios': [1.25, 1]})

ax = axes[0]
steps = windows_march(setup)
families = sorted(set(s[2] for s in steps))
colours = dict(zip(families, ['#1f4e79', '#c0504d', '#4f8a3c']))
for name in families:
    sel = [s for s in steps if s[2] == name]
    ax.step([s[0] for s in sel], [s[1] for s in sel], where='post', color=colours[name], lw=0, marker='.',
            ms=2.5, label=name)
ax.axvspan(burn[1], burn[1] + burn[2], color='#1f4e79', alpha=0.12, lw=0)
ax.set_xlabel(r'$t$ (s)')
ax.set_ylabel(r'$h_n$ (s)')
ax.set_ylim(0, 1.15 * max(s[1] for s in steps))
ax.set_xlim(0, float(setup['duration']))
ax.legend(fontsize=7, frameon=False, loc='lower left')
ax.set_title('(a) the chosen march', fontsize=9, loc='left')

ax = axes[1]
rows = []
for run in sys.argv[4:]:
    r = parse(run)
    s = setup_of(run)
    kind = 'windows' if s.get('march_placement', 'uniform') == 'windows' else 'uniform'
    if kind == 'windows' and 'bdf' in s['windows']:
        kind = 'composite'
    with open(f'{run}/run.log') as f:
        found = re.search(r'march: \d+ instants, (\d+) stage solves', f.read())
    # runs before the count was printed: uniform DIRK(4), five stages a step (08_check_one_window_600)
    solves = int(found.group(1)) if found else 5 * int(s['steps'])
    rows.append((os.path.basename(run), kind, r['instants'], solves, r['W'], abs(r['W'] - W_ref)))
labels = {'uniform': 'uniform DIRK(4)', 'windows': 'DIRK(4) windows', 'composite': 'BDF(4) coast, DIRK(4) window'}
for kind, marker, colour in [('uniform', 's', '0.35'), ('windows', 'o', '#c0504d'), ('composite', '^', '#4f8a3c')]:
    sel = sorted([x for x in rows if x[1] == kind], key=lambda x: x[3])
    ax.loglog([x[3] for x in sel], [x[5] for x in sel], marker=marker, color=colour, lw=1.0 if kind == 'uniform'
              else 0, ms=4, label=labels[kind])
ax.set_xlabel('stage solves')
ax.set_ylabel(r'$|W_{nc} - W_{nc,\mathrm{ref}}|$ (J)')
ax.legend(fontsize=7, frameon=False)
ax.set_title('(b) refinement', fontsize=9, loc='left')
fig.tight_layout()
fig.savefig(out)
with open(os.path.join(os.path.dirname(out) or '.', 'scheme_table.csv'), 'w') as f:
    f.write('run,march,instants,stage_solves,W_nc,error\n')
    for x in rows:
        f.write(','.join(str(v) for v in x) + '\n')
print('wrote', out, 'W_ref', W_ref)
