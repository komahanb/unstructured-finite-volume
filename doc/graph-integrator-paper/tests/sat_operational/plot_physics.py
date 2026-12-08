"""The response of the spacecraft over one orbit, from the flight records.

plot_physics.py OUT.svg BASELINE_DIR [OPTIMUM_DIR]: three rows from BASELINE_DIR/satellite_dynamics.jsonl,
(a) altitude and speed, (b) the drag power P_D, the thrust power P_T and the accumulated W_nc(t),
(c) the pitch of the body x axis from the local horizontal and the alignment of the thrust axis with
the inertial velocity v, cos(e_x, v), dashed, and with the velocity relative to the air v_r, dotted. With OPTIMUM_DIR the optimal flight is drawn over
the baseline and a fourth row shows the thrust pulse f(t) of both. The perigee is a vertical line and
each burn arc is shaded.

P_T = f(t) (e_x . v), f = F_b sin^2(psi) along the body x axis e_x, v the inertial velocity, is the
thrust's part of the supply's power P = F . v + M . omega that the program records, and
P_D = P - P_T the remainder: the air's drag and moment, with the torquers' and motors' power, which
is small beside them.
"""
import sys, json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

plt.rcParams.update({'font.family': 'serif', 'font.serif': ['cmr10'], 'mathtext.fontset': 'cm',
                     'axes.formatter.use_mathtext': True, 'font.size': 9, 'axes.unicode_minus': False,
                     'svg.fonttype': 'path'})
EARTH_RATE = 7.2921159e-5
BASE, OPT = '#1f4e79', '#c0504d'


def body_x(q):
    q0, q1, q2, q3 = q
    return np.array([q0*q0 + q1*q1 - q2*q2 - q3*q3, 2*(q1*q2 + q0*q3), 2*(q1*q3 - q0*q2)])


def flight(run):
    records = [json.loads(line) for line in open(f'{run}/satellite_dynamics.jsonl')]
    setup = records[0]
    inst = [r for r in records if r['record'] == 'instant']
    F_b, t_s, dt = setup['burn'][0]
    for r in records:
        if r['record'] == 'burn' and 'mu_energy' in r:
            F_b, t_s, dt = r['burn']
    t = np.array([r['t'] for r in inst])
    P = np.array([r['place'] for r in inst])
    V = np.array([r['velocity'] for r in inst])
    ex = np.array([body_x(r['euler']) for r in inst])
    rhat = P / np.linalg.norm(P, axis=1)[:, None]
    vr = V - EARTH_RATE * np.stack([-P[:, 1], P[:, 0], np.zeros(len(t))], axis=1)
    psi = np.clip((t - t_s) / dt, 0.0, 1.0)
    f = F_b * np.sin(np.pi * psi) ** 2
    P_T = f * np.einsum('ij,ij->i', ex, V)
    power = np.array([r['power'] for r in inst])
    return dict(t=t, h=np.array([r['altitude'] for r in inst]) / 1e3, v=np.array([r['speed'] for r in inst]),
                W=np.array([r['supplied'] for r in inst]), P_T=P_T, P_D=power - P_T, f=f * 1e3,
                pitch=np.degrees(np.arcsin(np.einsum('ij,ij->i', ex, rhat))),
                align=np.einsum('ij,ij->i', ex, V) / np.linalg.norm(V, axis=1),
                align_air=np.einsum('ij,ij->i', ex, vr) / np.linalg.norm(vr, axis=1),
                burn=(t_s, t_s + dt), F_b=F_b)


out, runs = sys.argv[1], [flight(r) for r in sys.argv[2:]]
base = runs[0]
k_p = int(np.argmin(base['h']))
a2, a1, _ = np.polyfit(base['t'][k_p-1:k_p+2] - base['t'][k_p], base['h'][k_p-1:k_p+2], 2)
t_p = base['t'][k_p] - a1 / (2 * a2)
rows = 4 if len(runs) > 1 else 3
fig, axes = plt.subplots(rows, 1, figsize=(7.6, 1.9 * rows + 0.4), sharex=True)
colours = [BASE, OPT]
names = ['baseline', 'optimum']


def marks(ax):
    ax.axvline(t_p, color='0.35', lw=0.8, ls='--')
    for k, r in enumerate(runs):
        ax.axvspan(*r['burn'], color=colours[k], alpha=0.12, lw=0)


ax = axes[0]
marks(ax)
ax.plot(base['t'], base['h'], color='k', lw=1.2)
ax.set_ylabel('altitude (km)')
ax2 = ax.twinx()
ax2.plot(base['t'], base['v'], color='0.5', lw=1.2, ls='-.')
ax2.set_ylabel('speed (m/s)', color='0.4')
ax.text(t_p, ax.get_ylim()[1], ' perigee', va='top', ha='left', fontsize=8, color='0.3')
ax.set_title('(a) altitude (solid) and speed (dash-dot)', fontsize=9, loc='left')

ax = axes[1]
marks(ax)
for k, r in enumerate(runs):
    ax.plot(r['t'], r['P_D'], color=colours[k], lw=1.0, ls=':', label=f'$P_D$, {names[k]}')
    ax.plot(r['t'], r['P_T'], color=colours[k], lw=1.2, label=f'$P_T$, {names[k]}')
ax.set_ylabel('power (W)')
ax2 = ax.twinx()
for k, r in enumerate(runs):
    ax2.plot(r['t'], r['W'], color=colours[k], lw=1.0, ls='--')
ax2.set_ylabel(r'$W_{nc}(t)$ (J), dashed')
ax.legend(loc='upper left', fontsize=7, frameon=False, ncol=len(runs))
ax.set_title(r'(b) energy ledger: drag power $P_D$, thrust power $P_T$, accumulated $W_{nc}$', fontsize=9, loc='left')

ax = axes[2]
marks(ax)
for k, r in enumerate(runs):
    ax.plot(r['t'], r['pitch'], color=colours[k], lw=1.2)
ax.set_ylabel('pitch (deg)')
ax2 = ax.twinx()
for k, r in enumerate(runs):
    ax2.plot(r['t'], r['align'], color=colours[k], lw=1.0, ls='--')
    ax2.plot(r['t'], r['align_air'], color=colours[k], lw=0.9, ls=':')
ax2.set_ylabel(r'$\cos\angle(e_x, v)$ dashed, $\cos\angle(e_x, v_r)$ dotted', fontsize=8)
ax.set_title(r'(c) attitude: pitch of the thrust axis $e_x$ from the local horizontal, and its alignment with $v$ and $v_r$',
             fontsize=9, loc='left')

if rows == 4:
    ax = axes[3]
    marks(ax)
    for k, r in enumerate(runs):
        ax.plot(r['t'], r['f'], color=colours[k], lw=1.2, label=names[k])
    ax.set_ylabel(r'$f$ (mN)')
    ax.legend(loc='upper left', fontsize=7, frameon=False)
    ax.set_title(r'(d) thrust pulse $f = F_b \sin^2\psi$', fontsize=9, loc='left')

axes[-1].set_xlabel(r'$t$ (s)')
axes[-1].set_xlim(base['t'][0], base['t'][-1])
fig.tight_layout()
fig.savefig(out)
print('wrote', out, 'perigee', t_p)
