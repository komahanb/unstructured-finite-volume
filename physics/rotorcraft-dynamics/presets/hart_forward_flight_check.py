"""The blade element of forward flight reproduced from a run's records, independently of the program's field algebra.

    python3 -I -B hart_forward_flight_check.py RUN_DIR

At every instant the run records each beam's deformation at the quadrature's nodes (record field) and the hub's
angle (record pitch); the record must hold every instant, a run of at most 720 steps. The rates of the deformation
are the march's own differences of those values, bdf(1) for the first step and bdf(2) after it at the step of the
setup's intervals (start = lower_orders), and zero at the first instant, where the march begins with the beams at
rest on their caps. In the cap's axes, turned by the hub's angle psi plus the blade's azimuth, the point of the elastic
axis is p = (root, 0, h) + (x + u) e_s + v e_c + w e_f, e_s = (cos b, 0, sin b), e_c = (0, 1, 0) and e_f = (-sin b,
0, cos b), b the precone, and its velocity Omega e_z x p + u_t e_s + v_t e_c + w_t e_f. The air's velocity at the
section is the free stream V (cos a_s, 0, sin a_s), turned into the cap's axes, less the induced inflow lambda_i
Omega R along z and less that velocity; the induced inflow is the mean of Glauert's momentum theory, solved here
again, times Drees's 1 + k_x x/R + k_y y/R at the point's coordinates in the hub's plane. U_T = -air . e_c and U_P =
-air . e_f; the inflow angle is atan2 (exact), the angle of attack the section's pitch less it, the lift slope by
Prandtl and Glauert, and the loads up the flap and on the lag (L U_T - D U_P)/U and (L U_P + D U_T)/U. The script
prints the largest difference of each quantity's least, mean and greatest over the instants from the program's
record, relative to the quantity's largest value, the mean taken over all the instants, the first included, as the
program takes it. The cap's own pitch, 1e-6 degrees in still push rods, is left out, so that the script applies to
blade_pitch = setting.
"""
import json
import math
import sys
from pathlib import Path

import numpy as np

AIR_DENSITY, CAP_FACE = 1.225, 0.44
run = Path(sys.argv[1])
records = [json.loads(line) for line in open(run / 'rotorcraft_dynamics.jsonl')]
setup = next(r for r in records if r['record'] == 'setup')
num = lambda k: float(setup[k][0] if isinstance(setup[k], list) else setup[k])
b = math.radians(num('precone'))
omega, root, tip = num('speed'), num('root'), num('tip')
pitch, twist = num('pitch'), num('twist')
a, alpha0 = num('lift_slope'), math.radians(num('zero_lift'))
d0, d1, d2 = (float(v[0]) if isinstance(v, list) else float(v) for v in setup['drag_polar'])
chord = float(setup['chord'][0][0] if isinstance(setup['chord'][0], list) else setup['chord'][0])
mu, a_s = num('advance_ratio'), math.radians(num('shaft_angle'))
sound, slope_mach = num('sound_speed'), num('slope_mach')
thrust = num('inflow_thrust')
steps = int(str(setup['intervals']).split()[3]) if isinstance(setup['intervals'], str) else int(float(setup['intervals'][0][3]))
h_step = 2 * math.pi / omega / steps

# Glauert's momentum theory and Drees's gradients
ct = thrust / (AIR_DENSITY * math.pi * tip**2 * (omega * tip)**2)
mx, mz = mu * math.cos(a_s), mu * math.sin(a_s)
lam = math.sqrt(ct / 2)
for _ in range(200):
    lam_new = ct / (2 * math.sqrt(mx**2 + lam**2)) - mz
    lam = 0.5 * lam + 0.5 * lam_new
lam_i = ct / (2 * math.sqrt(mx**2 + lam**2))
chi = math.atan2(mx, lam)
kx = (4 / 3) * (1 - math.cos(chi) - 1.8 * mx**2) / math.sin(chi) if mx > 0 else 0.0
ky = -2 * mx
if setup['inflow'] == 'uniform':
    kx = ky = 0.0
print(f'C_T {ct:.6e}, lambda {lam:.6e}, induced {lam_i:.6e}, skew {math.degrees(chi):.3f} deg, k_x {kx:.5f}, k_y {ky:.5f}')

angle = np.radians(np.array(next(r for r in records if r['record'] == 'pitch')['angle'], dtype=float))
es, ec, ef = np.array([math.cos(b), 0, math.sin(b)]), np.array([0.0, 1, 0]), np.array([-math.sin(b), 0, math.cos(b)])
largest_difference = {}
for blade in ('0', '90', '180', '270'):
    field = next(r for r in records if r['record'] == 'field' and r['blade'] == blade)
    loads = next(r for r in records if r['record'] == 'loads' and r['blade'] == blade)
    x = np.array(loads['nodes'], dtype=float).ravel()
    hgt = float(field['root'][2])
    q = {k: np.array(field['nodes_' + k], dtype=float) for k in ('u', 'v', 'w')}
    n = q['u'].shape[0]
    rates = {}
    for k, val in q.items():
        r_ = np.zeros_like(val)
        r_[1] = (val[1] - val[0]) / h_step
        r_[2:] = (3 * val[2:] - 4 * val[1:-1] + val[:-2]) / (2 * h_step)
        rates[k] = r_
    airfoil = (x + root >= CAP_FACE).astype(float)
    radius = np.where(airfoil > 0, x + root, CAP_FACE)
    theta = np.radians(pitch + twist * (radius / tip - 0.75))
    out = {k: [] for k in ('alpha', 'lift', 'drag', 'lag', 'flap')}
    for i in range(n):
        psi = angle[i] + math.radians(float(blade))
        p = np.outer(np.ones_like(x), [root, 0.0, hgt]) + np.outer(x + q['u'][i], es) + np.outer(q['v'][i], ec) + np.outer(q['w'][i], ef)
        vel = omega * np.stack([-p[:, 1], p[:, 0], np.zeros_like(x)], 1) + np.outer(rates['u'][i], es) + np.outer(rates['v'][i], ec) + np.outer(rates['w'][i], ef)
        free = mu * omega * tip * np.array([math.cos(a_s) * math.cos(psi), -math.cos(a_s) * math.sin(psi), math.sin(a_s)])
        xg = p[:, 0] * math.cos(psi) - p[:, 1] * math.sin(psi)
        yg = p[:, 0] * math.sin(psi) + p[:, 1] * math.cos(psi)
        induced = lam_i * (1 + kx * xg / tip + ky * yg / tip)
        air = free[None, :] - vel
        air[:, 2] -= omega * tip * induced
        ut, up = -(air @ ec), -(air @ ef)
        u2 = ut**2 + up**2
        phi_i = np.arctan2(up, ut)
        alpha = theta - phi_i
        slope = a * math.sqrt(1 - slope_mach**2) / np.sqrt(1 - u2 / sound**2) if sound > 0 else a
        qd = 0.5 * AIR_DENSITY * u2
        lift = airfoil * qd * chord * slope * (alpha - alpha0)
        drag = airfoil * qd * chord * (d0 + d1 * alpha + d2 * alpha**2)
        U = np.sqrt(u2)
        out['alpha'].append(alpha); out['lift'].append(lift); out['drag'].append(drag)
        out['flap'].append((lift * ut - drag * up) / U); out['lag'].append((lift * up + drag * ut) / U)
    for k, series in out.items():
        arr = np.array(series)
        scale = 180 / math.pi if k == 'alpha' else 1.0
        for stat, value in (('least', arr.min(0)), ('greatest', arr.max(0)), ('mean', arr.mean(0))):
            rec = np.array(loads[k + '_' + stat], dtype=float)
            if k == 'alpha' and np.max(np.abs(rec)) < 1.0:
                scale = 1.0
            mask = airfoil > 0
            diff = np.max(np.abs(value[mask] * scale - rec[mask])) / np.max(np.abs(rec[mask]))
            largest_difference[(k, stat)] = max(largest_difference.get((k, stat), 0.0), diff)
print(f'run {run.name}: advance ratio {mu:g}, shaft angle {math.degrees(a_s):g} deg, inflow {setup["inflow"]}, '
      f'{n} instants of {h_step:.6e} s')
for (k, stat), d in sorted(largest_difference.items()):
    print(f'{k:6s} {stat:9s} largest difference relative {d:.2e}')
