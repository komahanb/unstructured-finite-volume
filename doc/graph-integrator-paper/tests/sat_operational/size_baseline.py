"""Size the operational baseline burn from the no-burn flight (brief, Section 4).

size_baseline.py RUN_DIR: reads RUN_DIR/satellite_dynamics.jsonl of the flight without the burn and
prints the drag work W_D over the orbit (the energy balance record), the perigee time t_p and speed
v_p (the instant of least altitude, refined by a parabola through its neighbours), the pitch of the
body x axis from the local horizontal at the perigee, and the impulsive sizing
I_b = |W_D| / v_p, dt_b = 2 I_b / F_max, t_s = t_p - dt_b / 2. Writes RUN_DIR/baseline.json.
"""
import sys, json
import numpy as np

F_MAX = 5.0e-3


def body_x(q):
    q0, q1, q2, q3 = q
    return np.array([q0*q0 + q1*q1 - q2*q2 - q3*q3, 2*(q1*q2 + q0*q3), 2*(q1*q3 - q0*q2)])


def vertex(t, y, k):
    """The abscissa and ordinate of the parabola through (t, y) at k - 1, k, k + 1."""
    a, b, c = np.polyfit(t[k-1:k+2] - t[k], y[k-1:k+2], 2)
    s = -b / (2 * a)
    return t[k] + s, a * s * s + b * s + c


run = sys.argv[1]
records = [json.loads(line) for line in open(f'{run}/satellite_dynamics.jsonl')]
inst = [r for r in records if r['record'] == 'instant']
balance = [r for r in records if r['record'] == 'balance'][-1]
t = np.array([r['t'] for r in inst])
h = np.array([r['altitude'] for r in inst])
v = np.array([r['speed'] for r in inst])
P = np.array([r['place'] for r in inst])
V = np.array([r['velocity'] for r in inst])
k_h, k_v = int(np.argmin(h)), int(np.argmax(v))
t_p, h_p = vertex(t, h, k_h)
t_v, v_p = vertex(t, v, k_v)
ex = body_x(inst[k_h]['euler'])
rhat = P[k_h] / np.linalg.norm(P[k_h])
pitch = np.degrees(np.arcsin(ex @ rhat))
alignment = ex @ V[k_h] / np.linalg.norm(V[k_h])
W_D = balance['work']
I_b = abs(W_D) / v_p
dt_b = 2 * I_b / F_MAX
t_s = t_p - dt_b / 2
out = dict(W_D=W_D, t_p=t_p, h_p=h_p, t_speed_peak=t_v, v_p=v_p, pitch_at_perigee_deg=pitch,
           alignment_at_perigee=alignment, I_b=I_b, dt_b=dt_b, t_s=t_s, F_max=F_MAX,
           record_spacing=float(t[1] - t[0]))
json.dump(out, open(f'{run}/baseline.json', 'w'), indent=1)
for key, value in out.items():
    print(f'{key:24s} {value:.10g}')
