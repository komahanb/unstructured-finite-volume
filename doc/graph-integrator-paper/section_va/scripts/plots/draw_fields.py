"""Three fields along the span of each of the four blades, initial against
optimized design, each the largest magnitude over the revolution:
the von Mises stress over the yield, the elastic twist and the flap
displacement.

usage: python3 draw_fields.py out.png scenario initial.jsonl optimized.jsonl [t_initial] [t_optimized] [c_initial] [c_optimized]
thickness_*: comma-separated strip thicknesses in m (equal strips over the span).
"""
import json
import os
import sys

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import paperstyle

TEXT, MUTED = '#111111', '#555555'
INITIAL, OPTIMIZED = '#2c5d8c', '#b06a10'
CHORD = 0.121
# the allowable fraction of the yield stress, s of the failure index
ALLOWABLE, LIMIT = 0.5, '#c0392b'


def records(path, scenario):
    fields, stresses = {}, {}
    for line in open(path):
        r = json.loads(line)
        if r.get('scenario') != scenario:
            continue
        if r['record'] == 'field':
            fields[r['blade']] = r
        elif r['record'] == 'stress':
            stresses[r['blade']] = r
    return fields, stresses


def thickness_at(x, strips, span):
    k = np.minimum((x / span * len(strips)).astype(int), len(strips) - 1)
    return np.asarray(strips)[k]


def envelopes(field, stress, strips, chords):
    x = np.array(field['points'])[:, 0]
    u = np.array(field['points_u'])
    v = np.array(field['points_v'])
    w = np.array(field['points_w'])
    phi = np.array(field['points_phi'])
    span = x[-1]
    t = thickness_at(x, strips, span)
    # the axial Green strain at the extreme fibre of the section at each
    # instant: the membrane strain u' + (v'^2 + w'^2)/2, whose quadratic part
    # cancels the foreshortening of u under a large flap, with the curvatures
    # of flap and lag at the half depths
    du = np.gradient(u, x, axis=1)
    dv = np.gradient(v, x, axis=1)
    dw = np.gradient(w, x, axis=1)
    wxx = np.gradient(dw, x, axis=1)
    vxx = np.gradient(dv, x, axis=1)
    c = thickness_at(x, chords, span)
    membrane = du + 0.5 * (dv ** 2 + dw ** 2)
    strain = np.abs(membrane) + 0.5 * t * np.abs(wxx) + 0.5 * c * np.abs(vxx)
    xs = np.array(stress['nodes'])[:, 0]
    ratio = np.array(stress['greatest']).max(axis=1) / stress['yield']
    return {
        'stress': (xs, ratio),
        'strain': (x, strain.max(axis=0) * 1.0e6),
        'flap': (x, np.abs(w).max(axis=0) * 1.0e3),
        'twist': (x, np.degrees(np.abs(phi).max(axis=0))),
    }


ROWS = [('stress', r'$\sigma_\mathrm{vm}/\sigma_y$'),
        ('twist', r'$|\phi|$ (deg)'),
        ('flap', r'$|w|$ (mm)')]


def main():
    target, scenario, first, second = sys.argv[1:5]
    t0 = [float(s) for s in sys.argv[5].split(',')] if len(sys.argv) > 5 else [0.02]
    t1 = [float(s) for s in sys.argv[6].split(',')] if len(sys.argv) > 6 else [0.02]
    c0 = [float(s) for s in sys.argv[7].split(',')] if len(sys.argv) > 7 else [CHORD]
    c1 = [float(s) for s in sys.argv[8].split(',')] if len(sys.argv) > 8 else [CHORD]
    f0, s0 = records(first, scenario)
    f1, s1 = records(second, scenario)
    blades = sorted(f0, key=float)
    fig, axes = plt.subplots(len(ROWS), len(blades), figsize=(7.6, 5.6), sharex=True, sharey='row')
    for j, b in enumerate(blades):
        e0 = envelopes(f0[b], s0[b], t0, c0)
        e1 = envelopes(f1[b], s1[b], t1, c1)
        for i, (key, label) in enumerate(ROWS):
            ax = axes[i, j]
            ax.plot(e0[key][0] + 0.44, e0[key][1], '--', color=INITIAL, lw=1.4, label='initial')
            ax.plot(e1[key][0] + 0.44, e1[key][1], '-', color=OPTIMIZED, lw=1.4, label='optimized')
            for side in ('top', 'right'):
                pass
            if key == 'stress':
                ax.axhline(ALLOWABLE, color=LIMIT, lw=1.1, ls=(0, (5, 2.5)), zorder=1, label='allowable')
            ax.grid(axis='y', color='#ececec', lw=0.6)
            if j == 0:
                ax.set_ylabel(label)
            if i == 0:
                ax.set_title(f'blade at {b}°', color=TEXT, fontsize=11.5)
            if i == len(ROWS) - 1:
                ax.set_xlabel('radius (m)')
    for ax in axes[:, 0]:
        ax.set_ylim(bottom=0)
    axes[0, 0].set_ylim(top=max(axes[0, 0].get_ylim()[1], 1.12 * ALLOWABLE))
    fig.legend(*axes[0, 0].get_legend_handles_labels(), loc='upper center', ncol=3, frameon=False, fontsize=10.5, bbox_to_anchor=(0.5, 1.0))
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    fig.savefig(target, dpi=220, bbox_inches='tight', facecolor='white')


if __name__ == '__main__':
    main()
