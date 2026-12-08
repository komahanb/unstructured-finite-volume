"""R5 Fig. 11 against Table 4: every relative difference and every maximum from one CSV.

The runs (van_der_pol_schemes, binary of r5/provenance.txt):
  r5/rates_derivatives.csv            'rates': v and a stated as unknowns, the form of Table 4 and Fig. 10
  r5/frozen/rates_derivatives.csv     'rates frozen': the instants and families the adaptive march placed at z = 1
                                      (r5/frozen.txt), held fixed, so that the central differences of the adaptive
                                      scheme differentiate one discrete problem
  r5/eliminated/schemes_derivatives.csv, r5/eliminated/frozen/   the same with v and a eliminated
The program's sixth scheme, frozen, reads frozen.txt: the first run 'rates' had none and stopped there with exit 2,
after the five other schemes were written (r5/run.log line 610); r5/frozen/ is that scheme alone.

r5_collect.py: writes beside it
  r5_relative_differences.csv   each form, scheme and degree r = 0..4: A, T, C, |A-T|/|T| and |A-C|/|C| recomputed from
                                the columns, against the program's own two columns
  r5_maxima.csv                 each form and scheme: max over r = 1..4 of |A-T|/|T|, and with r = 0, against Table 4
  r5_fig11.png, r5_fig11.svg    Fig. 11 drawn from the rates form, the adaptive column from its frozen run (its A, T and
                                C all on the instants placed at z = 1), a zero difference drawn as a marker at the floor
At r = 0 the program prints G as both A and T and no difference: there is no adjoint route of degree 0, so that r = 0
does not enter a maximum; were it entered as the zero A - T it would not change one.
"""
import os, csv, math

HERE = os.path.dirname(os.path.abspath(__file__))
os.chdir(HERE)
LABEL = {'chained': 'Chained', 'blended': 'Blended', 'windowed': 'Chained, variable step', 'adaptive': 'Adaptive'}
TABLE4 = {'chained': 6.3e-15, 'blended': 1.3e-13, 'windowed': 1.1e-13, 'adaptive': 3.5e-16}
SOURCES = {'rates': ['r5/rates_derivatives.csv', 'r5/frozen/rates_derivatives.csv'],
           'eliminated': ['r5/eliminated/schemes_derivatives.csv', 'r5/eliminated/frozen/schemes_derivatives.csv']}

data = {}
rows = []
for form, files in SOURCES.items():
    for f in files:
        for r in csv.DictReader(open(f)):
            k = int(r['k'])
            A, T = float(r['adjoint']), float(r['tangent'])
            C = float(r['difference']) if r['difference'] else None
            at = abs(A - T) / abs(T) if k > 0 else None
            ac = abs(A - C) / abs(C) if C is not None else None
            if k > 0:
                assert at == float(r['adjoint_tangent']) and ac == float(r['adjoint_difference']), (f, r['scheme'], k)
            data[form, r['scheme'], k] = (A, T, C, at, ac)
            rows.append([form, r['scheme'], r['instants'], k, repr(A), repr(T), '' if C is None else repr(C),
                         '' if at is None else repr(at), '' if ac is None else repr(ac), f])
with open('r5_relative_differences.csv', 'w', newline='') as f:
    w = csv.writer(f)
    w.writerow(['form', 'scheme', 'instants', 'r', 'A_adjoint', 'T_tangent', 'C_central_difference', 'A_minus_T_over_T',
                'A_minus_C_over_C', 'source'])
    w.writerows(rows)

rows = []
for form in SOURCES:
    for s in ['chained', 'blended', 'windowed', 'adaptive', 'frozen', 'blocks']:
        at = [data[form, s, k][3] for k in range(1, 5)]
        r_max = 1 + at.index(max(at))
        zeros = [k for k in range(1, 5) if data[form, s, k][3] == 0.0]
        rows.append([form, s, f'{max(at):.3e}', r_max, f'{max(at + [0.0]):.3e}', ' '.join(map(str, zeros)),
                     TABLE4.get(s, TABLE4['adaptive'] if s == 'frozen' else '')])
with open('r5_maxima.csv', 'w', newline='') as f:
    w = csv.writer(f)
    w.writerow(['form', 'scheme', 'max_r1_to_4_A_minus_T_over_T', 'at_r', 'max_r0_to_4_(r0_as_zero)', 'r_with_zero_A_minus_T',
                'table4'])
    w.writerows(rows)
print(open('r5_maxima.csv').read())

# Fig. 11 from the rates form; the adaptive column is its frozen run
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
FLOOR = 1e-17
colours = {'chained': '#2c5d8f', 'blended': '#b06a12', 'windowed': '#2e8b50', 'adaptive': '#6a3d9a'}
fig, ax = plt.subplots(figsize=(9, 3.6))
width = 0.1
for i, s in enumerate(['chained', 'blended', 'windowed', 'adaptive']):
    src = 'frozen' if s == 'adaptive' else s
    for k in range(1, 5):
        _, _, _, at, ac = data['rates', src, k]
        x0 = k + (2 * i - 3.5) * width
        for x, v, hatch in ((x0, at, None), (x0 + width, ac, '///')):
            if v == 0.0:
                ax.plot(x + width / 2, FLOOR, marker='o', ms=5, mfc='white', mec=colours[s], clip_on=False, zorder=4)
                continue
            ax.bar(x, v - FLOOR, bottom=FLOOR, width=width, color=colours[s] if hatch is None else 'white',
                   edgecolor=colours[s], hatch=hatch, align='edge')
ax.set_yscale('log')
ax.set_ylim(FLOOR, 1e-3)
ax.set_xticks([1.0, 2.0, 3.0, 4.0], [f'$r={k}$' for k in range(1, 5)])
ax.set_ylabel('relative difference')
ax.grid(axis='y', color='0.9')
ax.set_axisbelow(True)
handles = [Patch(color=colours[s], label=LABEL[s]) for s in colours]
handles += [Patch(facecolor='0.4', label='$|A-T|/|T|$'), Patch(facecolor='white', edgecolor='0.4', hatch='///',
                                                               label='$|A-C|/|C|$')]
handles += [plt.Line2D([], [], ls='', marker='o', mfc='white', mec='0.4', label='zero difference')]
ax.legend(handles=handles, ncol=4, loc='lower center', bbox_to_anchor=(0.5, 1.0), frameon=False, fontsize=8)
fig.tight_layout()
fig.savefig('r5_fig11.png', dpi=200)
fig.savefig('r5_fig11.svg')
