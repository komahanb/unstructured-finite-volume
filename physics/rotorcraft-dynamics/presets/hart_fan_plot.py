"""The fan plot of HART-II's blade in vacuo: the program's modes (dots), the reference model's (lines), the per-rev lines
and the published frequencies at 109.0 rad/s.

    python3 -I hart_fan_plot.py hart_fan.json hart_fan.png
"""
import json, sys
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

data = json.load(open(sys.argv[1]))
W0 = data['nominal']
SURFACE, INK, INK2, GRID, REF = '#ffffff', '#191919', '#666666', '#e6e6e6', '#cfcfcf'
FAMILY = {'lag': '#257de0', 'flap': '#f47230', 'torsion': '#00b894'}
DLR = {'lag 1': 0.782, 'flap 1': 1.125, 'flap 2': 2.835, 'torsion 1': 3.845, 'lag 2': 4.592, 'flap 3': 5.168}
UMARC = {'lag 1': 0.783, 'flap 1': 1.112, 'flap 2': 2.843, 'torsion 1': 3.844, 'lag 2': 4.584, 'flap 3': 5.189}
CAMRAD = {'lag 1': 0.78, 'flap 1': 1.11, 'torsion 1': 3.65}

plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 10})
fig, ax = plt.subplots(figsize=(8.6, 6.2), dpi=200)
fig.patch.set_facecolor(SURFACE)
ax.set_facecolor(SURFACE)
xmax, ymax = 1.16, 6.0
for n in range(1, 7):
    ax.plot([0, xmax], [0, n * xmax], color=REF, lw=1.0, zorder=1, solid_capstyle='round')
    xe = min(xmax, ymax / n)
    ax.text(xe - 0.01, n * xe - 0.06, '%dP' % n, color=INK2, fontsize=8, ha='right', va='top', zorder=2)
for name, pts in sorted(data['model'].items()):
    fam = name.split()[0]
    xs = [p[0] / W0 for p in pts]
    ys = [p[1] / W0 for p in pts]
    ax.plot(xs, ys, color=FAMILY[fam], lw=2.0, zorder=3, solid_capstyle='round', solid_joinstyle='round')
for name, pts in sorted(data['program'].items()):
    fam = name.split()[0]
    ax.scatter([p[0] / W0 for p in pts], [p[1] / W0 for p in pts], s=42, color=FAMILY[fam], edgecolors=SURFACE,
               linewidths=1.6, zorder=5)
x1 = 1.0
ax.scatter([x1] * len(DLR), list(DLR.values()), s=70, marker='D', facecolors='none', edgecolors=INK, linewidths=1.2,
           zorder=6)
ax.scatter([x1 + 0.025] * len(UMARC), list(UMARC.values()), s=60, marker='s', facecolors='none', edgecolors=INK2,
           linewidths=1.2, zorder=6)
ax.scatter([x1 - 0.025] * len(CAMRAD), list(CAMRAD.values()), s=70, marker='^', facecolors='none', edgecolors=INK,
           linewidths=1.2, zorder=6)
# direct labels at the right end of each published mode, in text ink
last = {name: pts[-1] for name, pts in data['model'].items()}
for name in list(DLR) + ['flap 4']:
    x, y = last[name][0] / W0, last[name][1] / W0
    ax.text(x + 0.012, y, name, color=INK, fontsize=8.5, va='center', ha='left', zorder=7)
ax.axvline(1.0, color=GRID, lw=1.0, zorder=0)
ax.set_xlim(0, xmax + 0.12)
ax.set_ylim(0, ymax)
ax.set_xlabel('rotor speed  Ω / Ω₀,   Ω₀ = 109.0 rad/s', color=INK)
ax.set_ylabel('frequency  ω / Ω₀', color=INK)
ax.grid(True, color=GRID, lw=0.8)
ax.set_axisbelow(True)
for s in ('top', 'right'):
    ax.spines[s].set_visible(False)
for s in ('left', 'bottom'):
    ax.spines[s].set_color(GRID)
ax.tick_params(colors=INK2)
handles = [Line2D([], [], color=FAMILY['lag'], lw=2, marker='o', mec=SURFACE, ms=7, label='lag'),
           Line2D([], [], color=FAMILY['flap'], lw=2, marker='o', mec=SURFACE, ms=7, label='flap'),
           Line2D([], [], color=FAMILY['torsion'], lw=2, marker='o', mec=SURFACE, ms=7, label='torsion'),
           Line2D([], [], color=INK2, lw=0, marker='o', ms=6, label='program (dots)'),
           Line2D([], [], color=INK2, lw=2, label='reference model (lines)'),
           Line2D([], [], color=INK, lw=0, marker='D', mfc='none', ms=7, label='DLR, finite elements'),
           Line2D([], [], color=INK2, lw=0, marker='s', mfc='none', ms=7, label='UMARC/I'),
           Line2D([], [], color=INK, lw=0, marker='^', mfc='none', ms=7, label='CAMRAD II, 400 N m/rad')]
leg = ax.legend(handles=handles, loc='upper left', frameon=False, fontsize=8.5, labelcolor=INK, ncol=2)
fig.suptitle('HART-II blade in vacuo: the fan', x=0.07, ha='left', fontsize=13, color=INK)
ax.set_title('section = stations, DLR\'s mass moments, control 400 N m/rad at the bearing, 33 span points',
             loc='left', fontsize=9, color=INK2)
fig.tight_layout()
fig.savefig(sys.argv[2], facecolor=SURFACE)
