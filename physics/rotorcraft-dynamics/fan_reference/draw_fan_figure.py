"""The fan of the rotating strip for the morning: the program with the section's moments turned by its twist (a scratch
build, not installed) against DYMORE, and the two torsion modes term by term.
    python3 -I draw_fan_figure.py <fan dir> <out.png> [<fan_fix json>]"""
import json, os, sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

FAN, OUT = sys.argv[1], sys.argv[2]
FIX = sys.argv[3] if len(sys.argv) > 3 else os.path.join(FAN, 'fan_fix.json')
inst = json.load(open(os.path.join(FAN, 'fan.json')))
fix = json.load(open(FIX))
C = {'flap': '#2457a5', 'lag': '#8e3b66', 'torsion': '#9a6a00'}
MK = {'flap': 'o', 'lag': 's', 'torsion': '^'}
INK, INK2, MUTED, GRID = '#18202a', '#4a5562', '#7b8592', '#e2e6e1'
plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 10, 'axes.edgecolor': INK2, 'axes.labelcolor': INK,
                     'xtick.color': INK2, 'ytick.color': INK2, 'axes.spines.top': False, 'axes.spines.right': False})


def branches(F, top=16.0):
    br = {}
    for p in sorted(F['program'], key=lambda p: p['ratio']):
        for m in p['modes']:
            if m['kind'] in C and m['f'] <= top and m['share'] >= 0.9:   # a mixed mode is not drawn
                br.setdefault(m['name'], {'kind': m['kind'], 'pts': []})['pts'].append((p['ratio'], m['f']))
    return br


def series(F, key, name):
    return next(np.array(b['pts']) for b in F[key] if b['name'] == name)


def spread(ys, gap):
    """The heights of end labels, moved up in order so that no two are closer than gap."""
    ys = np.asarray(ys, dtype=float)
    out = ys.copy()
    order = np.argsort(ys)
    for a, b in zip(order[:-1], order[1:]):
        out[b] = max(out[b], out[a] + gap)
    return out


fig = plt.figure(figsize=(10, 12.4), dpi=160)
gs = fig.add_gridspec(2, 2, height_ratios=[1.55, 1], hspace=0.36, wspace=0.22, left=0.075, right=0.9, top=0.895,
                      bottom=0.115)
fig.text(0.075, 0.984, 'The rotating strip against DYMORE: the program with the section\'s moments turned by its twist '
         '(a scratch build, not installed)', fontsize=9.5, color=INK2, va='top')
fig.text(0.075, 0.962, 'Figure 1. The natural frequencies of the strip against the speed of the hub', fontsize=11.5,
         color=INK, va='top')
ax = fig.add_subplot(gs[0, :])
X1, Y1 = 1.35, 16.0
ratios = np.array(inst['dymore']['ratios'])
rows = np.array(inst['dymore']['rows'])
for n in range(1, 16):                                    # the harmonics of the hub's speed
    xe = min(X1, Y1 / n)
    ax.plot([0, xe], [0, n * xe], color=MUTED, lw=0.6, alpha=0.45, zorder=1)
    if n * X1 <= Y1:
        ax.text(X1 + 0.012, n * X1, '%d/rev' % n, color=MUTED, fontsize=7.5, va='center')
    elif n in (12, 15):
        ax.text(xe, Y1 + 0.15, '%d/rev' % n, color=MUTED, fontsize=7.5, ha='center', va='bottom')
for j, r in enumerate(ratios):                            # DYMORE's ten frequencies at each speed
    ax.scatter(np.full(rows.shape[0], r), rows[:, j], s=46, facecolors='none', edgecolors=INK2, linewidths=1.0, zorder=3)
br = branches(fix)
ends = []
for nm, b in br.items():
    pts = np.array(b['pts'])
    ax.plot(pts[:, 0], pts[:, 1], color=C[b['kind']], lw=1.6, marker=MK[b['kind']], ms=3.6, zorder=4)
    xl, yl = pts[-1]
    if xl > 1.15:
        ends.append((nm, xl, yl))
    else:                                                 # a branch that leaves the window: its name above its end
        ax.text(xl + 0.015, yl + 0.35, nm, color=INK, fontsize=8, va='center', ha='left',
                bbox=dict(boxstyle='round,pad=0.12', fc='white', ec='none', alpha=0.85), zorder=5)
for (nm, xl, yl), yt in zip(ends, spread([e[2] for e in ends], 0.42)):
    ax.text(xl + 0.02, yt, nm, color=INK, fontsize=8, va='center', ha='left',
            bbox=dict(boxstyle='round,pad=0.12', fc='white', ec='none', alpha=0.85), zorder=5)
ax.set_xlim(0, X1)
ax.set_ylim(0, Y1)
ax.grid(axis='y', color=GRID, lw=0.8)
ax.set_xlabel('Ω/Ω_ref, the speed of the hub (Ω_ref = 109.12 rad/s)')
ax.set_ylabel('ω/Ω_ref')
ax.text(0.0, -0.135, 'Each mode is named by the field that bears most of its kinetic energy; a mode whose largest share '
        'is under 0.9 is mixed and is not drawn.', transform=ax.transAxes, fontsize=7.6, color=MUTED, va='top')
hand = [Line2D([], [], color=C['flap'], marker='o', ms=4, lw=1.6, label='the program, flap'),
        Line2D([], [], color=C['lag'], marker='s', ms=4, lw=1.6, label='the program, lag'),
        Line2D([], [], color=C['torsion'], marker='^', ms=4, lw=1.6, label='the program, torsion'),
        Line2D([], [], color=INK2, marker='o', mfc='none', lw=0, ms=6, label="DYMORE's ten at each speed"),
        Line2D([], [], color=MUTED, lw=0.8, label='n per revolution')]
fig.legend(handles=hand, loc='upper left', bbox_to_anchor=(0.068, 0.942), ncol=5, fontsize=8.0, frameon=False,
           handlelength=2.0, columnspacing=1.2)

for k in (1, 2):                                          # the torsion modes, term by term
    a = fig.add_subplot(gs[1, k - 1])
    nm = 'torsion %d' % k
    d = np.array([(m['ratio'], m['dymore']) for m in inst['matches'] if m['name'] == nm])
    pi = np.array([(m['ratio'], m['program']) for m in inst['matches'] if m['name'] == nm])
    pf = np.array([(m['ratio'], m['program']) for m in fix['matches'] if m['name'] == nm])
    md, mp, mf = series(inst, 'model', nm), series(inst, 'model_program', nm), series(inst, 'model_program_fixed', nm)
    a.plot(md[:, 0], md[:, 1], color=INK2, lw=1.0, ls=(0, (5, 4)), zorder=2)
    a.plot(mp[:, 0], mp[:, 1], color=C['torsion'], lw=1.0, zorder=2)
    a.plot(mf[:, 0], mf[:, 1], color=C['torsion'], lw=1.3, ls=(0, (1.2, 2.4)), zorder=2)
    a.scatter(d[:, 0], d[:, 1], s=40, facecolors='none', edgecolors=INK2, linewidths=1.0, zorder=3)
    a.scatter(pi[:, 0], pi[:, 1], s=20, marker='^', color=C['torsion'], zorder=4)
    a.scatter(pf[:, 0], pf[:, 1], s=40, marker='^', facecolors='none', edgecolors=C['torsion'], linewidths=1.2, zorder=5)
    a.set_xlim(0, 1.25)
    a.grid(axis='y', color=GRID, lw=0.8)
    a.set_xlabel('Ω/Ω_ref')
    a.set_title('torsion %d, ω/Ω_ref' % k, loc='left', fontsize=10, color=INK)
fig.text(0.075, 0.405, 'Figure 3. The two torsion modes: the codes and the models', fontsize=11.5, color=INK, va='bottom')
hand = [Line2D([], [], color=INK2, marker='o', mfc='none', lw=0, ms=6, label='DYMORE'),
        Line2D([], [], color=C['torsion'], marker='^', lw=0, ms=5, label='the program as installed'),
        Line2D([], [], color=C['torsion'], marker='^', mfc='none', mew=1.2, lw=0, ms=6.5,
               label='the program, moments turned by the twist'),
        Line2D([], [], color=INK2, lw=1.0, ls=(0, (5, 4)), label="model, DYMORE's terms"),
        Line2D([], [], color=C['torsion'], lw=1.0, label="model, the program's terms as installed"),
        Line2D([], [], color=C['torsion'], lw=1.3, ls=(0, (1.2, 2.4)), label="model, with the propeller moment")]
fig.legend(handles=hand, loc='lower center', ncol=3, fontsize=8.2, frameon=False, bbox_to_anchor=(0.4875, 0.008))
fig.savefig(OUT, dpi=160)
print('wrote', OUT)
