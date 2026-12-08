"""The orbit and the optimal burn, in the orbital plane, from the flight records.

plot_orbit.py OUT.png FLIGHT_DIR F_b t_s dt: the centre's path of FLIGHT_DIR/satellite_dynamics.jsonl in
the plane normal to its angular momentum at the start, the Earth at its equatorial radius, the start
(the apogee), the perigee (the least altitude) and the arc of the burn of peak thrust F_b from t_s for
dt, to scale.
"""
import sys, json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

plt.rcParams.update({'font.family': 'serif', 'font.serif': ['cmr10'], 'mathtext.fontset': 'cm',
                     'axes.formatter.use_mathtext': True, 'font.size': 9, 'axes.unicode_minus': False})
out, run = sys.argv[1], sys.argv[2]
F_b, t_s, dt = (float(x) for x in sys.argv[3:6])
records = [json.loads(line) for line in open(f'{run}/satellite_dynamics.jsonl')]
inst = [r for r in records if r['record'] == 'instant']
R_E = [r for r in records if r['record'] == 'planet'][0]['equatorial_radius'] / 1e3
t = np.array([r['t'] for r in inst])
P = np.array([r['place'] for r in inst]) / 1e3
V = np.array([r['velocity'] for r in inst])
h = np.array([r['altitude'] for r in inst]) / 1e3
n = np.cross(P[0], V[0]); n /= np.linalg.norm(n)
e1 = P[0] / np.linalg.norm(P[0]); e2 = np.cross(n, e1)
x, y = P @ e1, P @ e2
k_p = int(np.argmin(h))
burn = (t >= t_s) & (t <= t_s + dt)
fig, ax = plt.subplots(figsize=(4.6, 3.6))
ax.add_patch(plt.Circle((0, 0), R_E, color='0.93', ec='0.7', lw=0.8))
ax.text(0, -400, f'Earth\nequatorial radius {R_E:.0f} km', ha='center', va='top', fontsize=8, color='0.3')
ax.plot(x, y, color='#1f4e79', lw=1.0)
ax.plot(x[burn], y[burn], color='#c0504d', lw=4.0, solid_capstyle='butt')
ax.plot(x[0], y[0], 'o', color='0.4', ms=4)
ax.plot(x[k_p], y[k_p], 'o', color='0.4', ms=4)
ax.text(x[0] + 250, y[0], f'start, apogee,\n{h[0]:.0f} km', va='center', ha='left', fontsize=8)
ax.text(x[k_p] - 250, y[k_p], f'perigee, {h[k_p]:.0f} km', va='center', ha='right', fontsize=8)
k_b = int(np.flatnonzero(burn)[len(np.flatnonzero(burn)) // 2])
ax.annotate(f'burn, {dt:.0f} s at {1e3 * F_b:.0f} mN', (x[k_b], y[k_b]), (x[k_b] - 900, y[k_b] - 2300),
            fontsize=8, color='#c0504d', ha='right', arrowprops=dict(arrowstyle='-', color='#c0504d', lw=0.6))
k_a = int(0.25 * len(t))
ax.annotate('', (x[k_a + 3], y[k_a + 3]), (x[k_a], y[k_a]),
            arrowprops=dict(arrowstyle='-|>', color='#1f4e79', lw=1.0))
ax.text(x[k_a] * 1.08, y[k_a] * 1.08, 'direction of flight', fontsize=8, ha='center', color='#1f4e79')
ax.set_aspect('equal')
ax.axis('off')
lim = 1.08 * np.max(np.hypot(x, y))
ax.set_xlim(x.min() - 3200, x.max() + 2600); ax.set_ylim(y.min() - 300, y.max() + 900)
fig.tight_layout()
fig.savefig(out, dpi=240)
print('wrote', out)
