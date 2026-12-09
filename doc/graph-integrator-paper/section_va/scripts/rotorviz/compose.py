"""Compose the rotor contour figure: initial and optimized designs side by side, the von Mises stress
over the revolution on the assembly, at the root, and the flap displacement at the instant drawn."""
import numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.image import imread
from matplotlib.cm import ScalarMappable
from matplotlib.colors import Normalize
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'plots'))
import paperstyle

# usage: python3 compose.py work_dir out.png
WORK, TARGET = sys.argv[1:3]


def bbox(imgs):
    m = np.zeros(imgs[0].shape[:2], bool)
    for im in imgs:
        m |= (im[..., :3] < 0.985).any(axis=2)
    r, c = np.where(m)
    pad = 12
    return max(r.min() - pad, 0), r.max() + pad, max(c.min() - pad, 0), c.max() + pad


rows = [('sig', 'viridis', (0, 0.55), r'peak $\sigma_{\mathrm{vm}}/\sigma_y$ over the revolution'),
        ('root', 'viridis', (0, 0.55), r'$\sigma_{\mathrm{vm}}/\sigma_y$ at the root'),
        ('w', 'cividis', (0, 0.11), r'flap displacement $w$ (m)')]
fig = plt.figure(figsize=(7.6, 8.4))
gs = fig.add_gridspec(3, 3, width_ratios=[1, 1, 0.045], hspace=0.08, wspace=0.04)
for i, (key, cmap, (lo, hi), label) in enumerate(rows):
    ims = [imread(f'{WORK}/rv_{d}_{key}.png') for d in ('initial', 'optimized')]
    r0, r1, c0, c1 = bbox(ims)
    for j, (im, title) in enumerate(zip(ims, ('initial design', 'optimized design'))):
        ax = fig.add_subplot(gs[i, j]); ax.imshow(im[r0:r1, c0:c1]); ax.set_axis_off()
        if i == 0:
            ax.set_title(title, fontsize=12)
    cax = fig.add_subplot(gs[i, 2])
    cb = fig.colorbar(ScalarMappable(Normalize(lo, hi), cmap), cax=cax)
    cb.set_label(label, fontsize=10.5, labelpad=6)
    if key in ('sig', 'root'):
        cb.ax.axhline(0.5, color='#c0392b', lw=1.4)
fig.savefig(TARGET, dpi=200, bbox_inches='tight', facecolor='white')
