"""HART-II's baseline case (BL): the tip's elastic torsion, the tip's flap and M^2 c_n at r/R = 0.87 over the last
revolution of several runs, beside DLR's measurements.

    python3 -I -B hart_baseline_plot.py OUT.png LABEL=SERIES_JSON [LABEL=SERIES_JSON ...]

Each SERIES_JSON is the file hart_forward_flight_check.py writes from a run, as hart_baseline_comparison.py reads it,
and each curve the mean of the four beams at each step of the last revolution, with that script's quantities: the
tip's twist phi (nose up, the bearing's twist included), the tip's flap w (up) and N' / ((1/2) rho a^2 c). The
measured points are hart_baseline_comparison.py's literals TIP_TORSION, TIP_FLAP_MM and NORMAL_87, read by ast
without running it: read from the published figures by eye, and approximate (about 0.1 deg, 2 mm and 0.003); the
tip's twist and flap are blade 1's. The torsion's panel adds TIP_TORSION_BIEDRON, the four blades' mean as Biedron
and Lee-Rausch plot it, digitized.
"""
import ast
import json
import math
import sys
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

SURFACE, INK, INK2, GRID = '#ffffff', '#191919', '#666666', '#e6e6e6'
SERIES_COLOURS = ['#9a9a9a', '#257de0', '#f47230', '#00b894']

out = sys.argv[1]
runs = [a.split('=', 1) for a in sys.argv[2:]]
tree = ast.parse((Path(__file__).resolve().parent / 'hart_baseline_comparison.py').read_text())
literal = {}
for node in tree.body:
    if isinstance(node, ast.Assign) and len(node.targets) == 1 and isinstance(node.targets[0], ast.Name):
        name = node.targets[0].id
        if name in ('TIP_TORSION', 'TIP_FLAP_MM', 'NORMAL_87', 'TIP_TORSION_BIEDRON'):
            literal[name] = ast.literal_eval(node.value)


def curves(path):
    data = json.load(open(path))
    steps = int(data['steps'])
    sound, chord, density = float(data['sound_speed']), float(data['chord']), float(data['air_density'])
    twist, flap, normal, psi0 = [], [], [], None
    for blade, s in data['blades'].items():
        psi = np.array(s['psi'][-steps:]) % (2 * math.pi)
        order = np.argsort(psi)
        alpha, u2, lift, drag = np.array(s['station'][-steps:]).T[:4]
        twist.append(np.degrees(np.array(s['tip_phi'][-steps:]))[order])
        flap.append(1000 * np.array(s['tip_w'][-steps:])[order])
        normal.append(((lift * np.cos(alpha) + drag * np.sin(alpha)) / (0.5 * density * sound**2 * chord))[order])
        if psi0 is None:
            psi0 = np.degrees(psi[order])
    return psi0, np.mean(twist, 0), np.mean(flap, 0), np.mean(normal, 0)


plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 9.5})
fig, axes = plt.subplots(3, 1, figsize=(8.0, 9.6), dpi=200, sharex=True)
fig.patch.set_facecolor(SURFACE)
panels = (('tip elastic torsion, deg (nose up)', 'TIP_TORSION', 1),
          ('tip flap, mm (up)', 'TIP_FLAP_MM', 2),
          ('M²c_n at r/R = 0.87', 'NORMAL_87', 3))
data = [(label, curves(path)) for label, path in runs]
for ax, (ylabel, key, k) in zip(axes, panels):
    ax.set_facecolor(SURFACE)
    ax.grid(True, color=GRID, lw=0.8, zorder=0)
    for side in ('top', 'right'):
        ax.spines[side].set_visible(False)
    for side in ('left', 'bottom'):
        ax.spines[side].set_color(INK2)
    for i, (label, c) in enumerate(data):
        psi = np.append(c[0], c[0][0] + 360)
        values = np.append(c[k], c[k][0])
        ax.plot(psi, values, color=SERIES_COLOURS[i % len(SERIES_COLOURS)], lw=1.6, zorder=3, label=label,
                solid_capstyle='round', solid_joinstyle='round')
    points = literal[key]
    ax.scatter([p for p, _ in points], [v for _, v in points], s=30, color=INK, edgecolors=SURFACE, linewidths=1.0,
               zorder=5, label='DLR, measured, blade 1 (read from figures)' if key in ('TIP_TORSION', 'TIP_FLAP_MM')
               else 'DLR, measured (read from figures)')
    if key == 'TIP_TORSION' and 'TIP_TORSION_BIEDRON' in literal:
        points = literal['TIP_TORSION_BIEDRON']
        ax.scatter([p for p, _ in points], [v for _, v in points], s=30, facecolors=SURFACE, edgecolors=INK,
                   linewidths=1.2, zorder=5, label="DLR, measured, the four blades' mean (Biedron and Lee-Rausch)")
    ax.set_ylabel(ylabel, color=INK)
    ax.tick_params(colors=INK2)
axes[-1].set_xlabel('blade azimuth ψ, deg (0 aft, 90 advancing)', color=INK)
axes[-1].set_xlim(0, 360)
axes[-1].set_xticks(range(0, 361, 45))
handles, labels = axes[0].get_legend_handles_labels()
fig.legend(handles, labels, loc='upper center', bbox_to_anchor=(0.5, 0.995), ncol=2, fontsize=8.5, frameon=False)
fig.align_ylabels(axes)
fig.tight_layout(rect=(0, 0, 1, 0.94))
fig.savefig(out, facecolor=SURFACE)
print('wrote', out)
