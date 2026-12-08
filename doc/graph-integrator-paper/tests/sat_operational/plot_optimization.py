"""The history of the design iteration of the burn, from the run logs of study = burn.

plot_optimization.py OUT.svg I_0 LABEL=RUN_DIR ...: for each run, against the iterate, the impulse over
the baseline's I/I_0, the energy constraint g_E (the shortfall -W_nc(T) over the energy scale E_s, so
that g_E <= 0 is feasible) and the stationarity residual |dJ/ds + A^T mu| on a log axis.

The program's objective is J = I / I_s, I_s = F_b dt / 2 of the run's starting burn, so I / I_0 is
J I_s / I_0. It writes design_history_LABEL.csv beside OUT.svg: iterate, I/I_0, g_E, residual.
"""
import sys, re, os
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

plt.rcParams.update({'font.family': 'serif', 'font.serif': ['cmr10'], 'mathtext.fontset': 'cm',
                     'axes.formatter.use_mathtext': True, 'font.size': 9, 'axes.unicode_minus': False,
                     'svg.fonttype': 'path'})
FLOAT = r'[-+]?\d+\.\d+(?:[eE][-+]?\d+)?'
COLOURS = ['#1f4e79', '#c0504d', '#4f8a3c', '#7f6084']


def history(run):
    setup = dict(line.split(' = ', 1) for line in open(f'{run}/setup.txt').read().splitlines() if ' = ' in line)
    F_b, t_s, dt = [float(x) for x in setup['burn'].split()]
    I_s = 0.5 * F_b * dt
    J, g, r = {}, {}, {}
    burn_started = False
    for line in open(f'{run}/run.log'):
        m = re.match(r'design iterate (\d+)\s+J =\s*(\S+)\s+c =(.*)', line)
        if m:
            c = [float(x) for x in re.findall(FLOAT, m.group(3))]
            if len(c) == 7:
                burn_started = True
                J[int(m.group(1))], g[int(m.group(1))] = float(m.group(2)), c[0]
            continue
        m = re.match(r'design iteration (\d+)\s+\|dJ/ds \+ A\^T mu\| =\s*(\S+)', line)
        if m and burn_started:
            r[int(m.group(1))] = float(m.group(2))
    k = sorted(J)
    return np.array(k), I_s * np.array([J[i] for i in k]), np.array([g[i] for i in k]), \
        np.array([r.get(i, np.nan) for i in k])


out, I_0 = sys.argv[1], float(sys.argv[2])
fig, axes = plt.subplots(1, 3, figsize=(7.6, 2.5))
for n, item in enumerate(sys.argv[3:]):
    label, run = item.split('=', 1)
    k, I, g, r = history(run)
    np.savetxt(os.path.join(os.path.dirname(out) or '.', f'design_history_{label}.csv'),
               np.column_stack([k, I / I_0, g, r]), delimiter=',', header='iterate,I/I_0,g_E,residual',
               comments='')
    c = COLOURS[n]
    axes[0].plot(k, I / I_0, color=c, lw=1.2, label=label.replace('_', ' '))
    axes[1].plot(k, g, color=c, lw=1.2)
    axes[2].semilogy(k, r, color=c, lw=1.2)
axes[0].set_ylabel(r'$I/I_0$')
axes[0].set_ylim(0.9995, 1.0035)
axes[0].annotate('4 mN start at 0.80,\noff the scale', (2, 0.9995), (20, 0.99985), fontsize=7, color=COLOURS[1],
                 arrowprops=dict(arrowstyle='->', color=COLOURS[1], lw=0.6))
axes[1].set_ylabel(r'$g_E = -W_{nc}(T)/E_s$')
axes[1].set_yscale('symlog', linthresh=1e-6)
axes[1].axhline(0.0, color='0.5', lw=0.6)
axes[2].set_ylabel(r'$\|\partial J/\partial s + A^{T}\mu\|$')
for ax in axes:
    ax.set_xlabel('iterate')
axes[0].legend(fontsize=7, frameon=False)
fig.tight_layout()
fig.savefig(out)
print('wrote', out)
