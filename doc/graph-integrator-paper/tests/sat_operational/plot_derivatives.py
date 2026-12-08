"""The three-way verification of dW_nc/dz along F_b, t_s and dt.

plot_derivatives.py OUT.png SENSITIVITY_DIR PREFIX: T (the expansion) and A (the reverse sweep)
from SENSITIVITY_DIR/run.log, and the central differences C(h) = (W(+h) - W(-h)) / 2h from the runs
PREFIX_<variable>_<h>_{plus,minus} of central_differences.sh. (a) bars |A - T|/|T| solid and
|A - C|/|C| hatched, C at each variable's step h of the least |C(h) - C(10 h)|, chosen without A, (b) |C(h) - A|/|A| against the step. Writes
derivatives_table.csv beside OUT.png.
"""
import sys, os, glob
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from parse_run import parse

plt.rcParams.update({'font.family': 'serif', 'font.serif': ['cmr10'], 'mathtext.fontset': 'cm',
                     'axes.formatter.use_mathtext': True, 'font.size': 9, 'axes.unicode_minus': False,
                     'hatch.linewidth': 0.6})
NAMES = ['thrust', 'start', 'duration']
LABELS = [r'$F_b$', r'$t_s$', r'$\Delta t$']
COLOURS = ['#1f4e79', '#c0504d', '#4f8a3c']

out, sens, prefix = sys.argv[1], sys.argv[2], sys.argv[3]
base = parse(sens)
T, A = [float(x) for x in base['dW_T']], [float(x) for x in base['dW_A']]
F_b = float(dict(l.split(' = ', 1) for l in open(f'{sens}/setup.txt') if ' = ' in l)['burn'].split()[0])
C = {}
for k, name in enumerate(NAMES):
    for plus in glob.glob(f'{prefix}_{name}_*_plus'):
        h = plus.split('_')[-2]
        minus = plus[:-4] + 'minus'
        if not os.path.exists(f'{minus}/run.log'):
            continue
        step = float(h) * (F_b if name == 'thrust' else 100.0)
        C[(name, h)] = (parse(plus)['W'] - parse(minus)['W']) / (2 * step), step
fig, axes = plt.subplots(1, 2, figsize=(7.6, 2.8))
ax = axes[0]
x = np.arange(3)
at = [abs(A[k] - T[k]) / abs(T[k]) for k in range(3)]
def plateau_step(n):
    # the step h of the least |C(h) - C(10 h)|, where the sweep is flattest, chosen without A
    steps = sorted([h for (m, h) in C if m == n], key=float)
    pairs = [(a, b) for a, b in zip(steps, steps[1:])]
    return min(pairs, key=lambda p: abs(C[(n, p[0])][0] - C[(n, p[1])][0]))[0]


plateau_steps = [plateau_step(n) for n in NAMES]
ac = [abs(A[k] - C[(n, plateau_steps[k])][0]) / abs(C[(n, plateau_steps[k])][0]) for k, n in enumerate(NAMES)]
ax.bar(x - 0.18, at, 0.34, color=COLOURS, label=r'$|A-T|/|T|$')
ax.bar(x + 0.18, ac, 0.34, color='white', edgecolor=COLOURS, hatch='////', label=r'$|A-C|/|C|$')
ax.set_yscale('log')
ax.set_xticks(x, LABELS)
ax.set_ylabel('relative difference')
ax.legend(fontsize=7, frameon=False)
ax.set_title('(a) A against T and against C', fontsize=9, loc='left')
ax = axes[1]
rows = []
for k, name in enumerate(NAMES):
    pts = sorted([(float(h), c, s) for (n, h), (c, s) in C.items() if n == name])
    ax.loglog([p[0] for p in pts], [abs(p[1] - A[k]) / abs(A[k]) for p in pts], marker='o', ms=3.5,
              color=COLOURS[k], lw=1.0, label=LABELS[k])
    rows += [(name, p[0], p[2], p[1], A[k], T[k]) for p in pts]
ax.set_xlabel(r'relative step ($F_b$: of $F_b$; $t_s$, $\Delta t$: of 100 s)')
ax.set_ylabel(r'$|C - A|/|A|$')
ax.legend(fontsize=7, frameon=False)
ax.set_title('(b) central-difference step sweep', fontsize=9, loc='left')
fig.tight_layout()
fig.savefig(out, dpi=240)
with open(os.path.join(os.path.dirname(out) or '.', 'derivatives_table.csv'), 'w') as f:
    f.write('variable,relative_step,step,C,A,T\n')
    for r in rows:
        f.write(','.join(repr(v) for v in r) + '\n')
print('wrote', out)
print('T', T, '\nA', A, '\n|A-T|/|T|', at, '\n|A-C|/|C|', ac, '\nsteps', plateau_steps)
