"""Fan plot of the rotating blades: the frequencies of the blade modes of the
assembly against the rotor speed, both over the reference speed, for the
initial and the optimized design.

usage: python3 draw_fan.py out.png initial_dir [optimized_dir]
Each dir holds r<ratio>/rotorcraft_dynamics.jsonl with a modes record.
"""
import glob
import json
import os
import sys

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import paperstyle, paperstyle_sans

OMEGA_REF = 109.12
FAMILY = {'_w': 'flap', '_v': 'lag', '_phi': 'torsion'}
COLOR = {'flap': '#2c5d8c', 'lag': '#b06a10', 'torsion': '#2e8b57'}
TEXT, MUTED = '#111111', '#555555'
# the blades of the rotor: the loads of all four add at the hub at the fourth multiple of the speed
BLADES = 4


def family_of(dominant):
    for suffix, name in FAMILY.items():
        if dominant.startswith('blade_') and dominant.endswith(suffix):
            return name
    return None


def branches(directory):
    """{(family, k): [(ratio, frequency / OMEGA_REF), ...]}: the k-th mode of a
    family at each speed, the four blades' copies merged into one."""
    out = {}
    for path in sorted(glob.glob(os.path.join(directory, 'r*', 'rotorcraft_dynamics.jsonl'))):
        ratio = float(os.path.basename(os.path.dirname(path))[1:])
        record = None
        for line in open(path):
            r = json.loads(line)
            if r['record'] == 'modes':
                record = r
        if record is None:
            continue
        per_family = {}
        for omega, dominant in zip(record['omega'], record['dominant']):
            name = family_of(dominant)
            if name is None or omega <= 0.0:
                continue
            per_family.setdefault(name, []).append(omega / OMEGA_REF)
        for name, values in per_family.items():
            values.sort()
            clusters = []
            for v in values:
                if clusters and abs(v - clusters[-1][-1]) <= 1.0e-3 * v:
                    clusters[-1].append(v)
                else:
                    clusters.append([v])
            for k, c in enumerate(clusters, start=1):
                out.setdefault((name, k), []).append((ratio, sum(c) / len(c)))
    for key in out:
        out[key].sort()
    return out


def main():
    target, initial = sys.argv[1], sys.argv[2]
    optimized = sys.argv[3] if len(sys.argv) > 3 else None
    fig, ax = plt.subplots(figsize=(7.2, 5.2))
    xmax, ymax, xplot = 1.36, 17.0, 1.2
    for n in range(1, 17):
        fourth = n == BLADES
        ax.plot([0, xmax], [0, n * xmax], color=MUTED if fourth else '#d0d0d0', lw=1.5 if fourth else 0.7,
                ls=(0, (6, 2.5)) if fourth else '-', zorder=1 if fourth else 0)
        if n * xmax < ymax:
            ax.text(xmax, n * xmax, f' {n}', color=TEXT if fourth else MUTED, fontsize=9,
                    fontweight='semibold' if fourth else 'normal', va='center')
        else:
            ax.text(ymax / n, ymax, f'{n}', color=MUTED, fontsize=9, ha='center', va='bottom')
    designs = [(initial, 'initial', '--', 'o', 'none')]
    if optimized:
        designs.append((optimized, 'optimized', '-', 'o', None))
    ends = []
    for directory, label, style, marker, face in designs:
        for (name, k), points in sorted(branches(directory).items()):
            x = [p[0] for p in points]
            y = [p[1] for p in points]
            if max(y) > ymax:
                continue
            ax.plot(x, y, style, color=COLOR[name], lw=1.4, marker=marker, ms=4,
                    mfc=face if face else COLOR[name], mec=COLOR[name], mew=1.0, zorder=3)
            if label == designs[-1][1]:
                ends.append([y[-1], x[-1], f'{name} {k}'])
    # the end labels, pushed apart to at least a gap along the frequency
    ends.sort()
    gap = 0.55
    for i in range(1, len(ends)):
        ends[i][0] = max(ends[i][0], ends[i - 1][0] + gap)
    for y, x, text in ends:
        ax.text(x + 0.015, y, text, color=TEXT, fontsize=10, va='center')
    # the reference speed of the rotor
    ax.axvline(1.0, color=TEXT, lw=1.0, ls=(0, (1.5, 2)), zorder=1)
    ax.text(1.0, 0.25, r' $\Omega = \Omega_\mathrm{ref}$', color=TEXT, fontsize=9.5, ha='left', va='bottom',
            bbox=dict(boxstyle='square,pad=0.15', fc='white', ec='none'), zorder=2)
    # legend: the families by colour, the designs by line style
    for name, color in COLOR.items():
        ax.plot([], [], '-', color=color, lw=1.4, label=name)
    for _, label, style, marker, face in designs:
        ax.plot([], [], style, color=MUTED, lw=1.4, marker=marker, ms=4,
                mfc=face if face else MUTED, mec=MUTED, label=f'{label} design')
    ax.plot([], [], color=MUTED, lw=1.5, ls=(0, (6, 2.5)), label='fourth multiple')
    ax.legend(loc='lower center', bbox_to_anchor=(0.5, 1.06), ncol=3, frameon=False, fontsize=10, columnspacing=1.2, handlelength=2.2)
    ax.set_xlim(0, xmax)
    ax.set_ylim(0, ymax)
    ax.set_xlabel(r'rotor speed $\Omega/\Omega_\mathrm{ref}$')
    ax.set_ylabel(r'natural frequency $\omega/\Omega_\mathrm{ref}$')
    for side in ('top', 'right'):
        pass
    fig.tight_layout()
    fig.savefig(target, dpi=220, bbox_inches='tight', facecolor='white')


if __name__ == '__main__':
    main()
