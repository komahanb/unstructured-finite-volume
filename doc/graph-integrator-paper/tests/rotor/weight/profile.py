"""The failure index and the parts of the axial stress near the root, at the critical section point and instant.
    python3 -I profile.py <figs/rotor dir> <run dir or rotor_post.json name> ..."""
import json, sys
import numpy as np
sys.path.insert(0, sys.argv[1])
from rotor_extract import records, design_of, stress, SPAN, CELLS   # noqa: E402

h_cell = SPAN / CELLS
xs = np.array([0.0, 0.5, 1.0, 2.0, 3.385, 5.0, 10.0, 20.0, 30.0, 48.75, 60.0, 97.5]) * 1e-3
names = ['tension', 'flap', 'lag', 'warping', 'axial', 'shear']
for run in sys.argv[2:]:
    rec = records(run)
    h, c = design_of(rec)
    x0, _, fi0, _, _ = stress(rec, h, c, at=np.array([0.0]))
    i, j = np.unravel_index(int(fi0[:, :, 0].argmax()), fi0[:, :, 0].shape)
    x, _, fi, parts, _ = stress(rec, h, c, at=xs)
    print(f'\n{run}\n  root chord {c[0]*1e3:.2f} mm, thickness {h[0]*1e3:.2f} mm, instant {i}, section point {j}; '
          f'decay length of restrained warping c/sqrt(48 G/E) = {c[0]/np.sqrt(48/(2*1.3))*1e3:.1f} mm (nu=0.3 assumed)')
    print('  x[mm]   index    ' + '  '.join(f'{n:>8s}' for n in names) + '   [MPa]')
    for k, xx in enumerate(x):
        p = parts[i, j, :, k] / 1e6
        print(f'  {xx*1e3:6.3f}  {fi[i, j, k]:.5f}  ' + '  '.join(f'{v:8.2f}' for v in p))
