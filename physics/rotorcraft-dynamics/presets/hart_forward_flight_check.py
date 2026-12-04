"""The blade element of forward flight reproduced from a run's records, independently of the program's field algebra.

    python3 -I -B hart_forward_flight_check.py RUN_DIR [SERIES_JSON]

At every instant the run records each beam's deformation at the quadrature's nodes (record field) and the hub's
angle (record pitch); the record must hold every instant, a run of at most 720 steps. The rates of the deformation
are the march's own differences of those values, bdf(1) for the first step and bdf(2) after it at the step of the
setup's intervals (start = lower_orders), and zero at the first instant, where the march begins with the beams at
rest on their caps. In the cap's axes, turned by the hub's angle psi plus the blade's azimuth, the point of the elastic
axis is p = (root, 0, h) + (x + u) e_s + v e_c + w e_f, e_s = (cos b, 0, sin b), e_c = (0, 1, 0) and e_f = (-sin b,
0, cos b), b the precone, and its velocity Omega e_z x p + u_t e_s + v_t e_c + w_t e_f. The air's velocity at the
section is the free stream V (cos a_s, 0, sin a_s), turned into the cap's axes, less the induced inflow lambda_i
Omega R along z and less that velocity; the induced inflow is the mean of Glauert's momentum theory, solved here
again, times Drees's 1 + k_x x/R + k_y y/R at the point's coordinates in the hub's plane; with inflow = wake it is
wake_inflow's mean and harmonics of the blade's azimuth at the section's radius, each linear in the radius between the
table's rows and constant beyond them; with inflow = vortices it is the inflow the program's wake induces at the panels'
middles at that instant, recorded with each blade's field (wake_middles, wake_inflow), linear in the radius between the
middles and constant beyond them, and it rises from hover's as the others do. U_T = -air . e_c and U_P =
-air . e_f; the inflow angle is atan2 (exact), the angle of attack the section's pitch less it, the lift slope by
Prandtl and Glauert, and the loads up the flap and on the lag (L U_T - D U_P)/U and (L U_P + D U_T)/U. The section's
pitch is the setting's with the cyclic pitch cyclic_cosine cos psi + cyclic_sine sin psi. With onset > 0 the free
stream and the induced inflow, from hover's sqrt(C_T / 2), rise together by the smoothstep of degree 7 over onset
revolutions, s = 35 tau^4 - 84 tau^5 + 70 tau^6 - 20 tau^7, tau = t / T, and 1 after it, and the cyclic pitch, which
turns the beam too, by 1 - exp(-(2.2 tau)^4). With
elastic_twist = yes the beam's recorded twist phi joins the angle of attack, and the air's moment about the elastic
axis, (1/2) rho U^2 c^2 C_m - e L', joins the loads compared with the record: C_m the setup's pitching_moment or,
with moment_coefficient = table, moment_table's at the section's angle of attack and Mach number U / a, bilinear
within the table's cell that holds the point and clipped to its edges. The script integrates that moment over each
beam, whose mean over the last revolution it
sets beside the control spring's moment at the bearing, k phi there, the spring that bears it; that moment, a couple
along the cap's span axis e_s, joins the air's moment about the hub's centre. The script
prints the largest difference of each quantity's least, mean and greatest over the instants from the program's
record, relative to the quantity's largest value, the mean taken over all the instants, the first included, as the
program takes it. Where the run monitors the airframe's moment, it also integrates the air's moment about the hub's
centre (0, 0, 0.9 m) over the beams, by the quadrature of the nodes, at every instant of the last revolution; over a
period of a periodic motion the bodies' angular momentum returns, so that the mean of the airframe's moment is minus
the mean of the air's, and the march's departure from a period is the difference. For a twisted run it states
apart the beams' couples m e_s within the air's moment, whose part in the hub's plane the hover's symmetric beams
cancel. The sums over the two revolutions before the last show whether the march has reached a period. The cap's own pitch, 1e-6 degrees in still push rods, is left out, so that the script applies to
blade_pitch = setting.

With a second argument the script also writes to that JSON file, at every instant and for each beam, the blade's
azimuth, the tip's deformation u, v, w and phi, from the last piece's four nodes by the cubic through them (exact for
the beam's cubic pieces), the twist at the pitch bearing where the setup states one, and the angle of attack, U^2, the
lift, the drag and C_m at r/R = 0.87, interpolated between the nodes: the quantities HART-II measured, which
hart_baseline_comparison.py sets beside the published values. Over the last revolution it writes too the lift and
the speed U at every node, from which hart_wake.py forms the blades' bound circulation L' / (rho U).
"""
import json
import math
import sys
from pathlib import Path

import numpy as np

CAP_FACE = 0.44
run = Path(sys.argv[1])
series_path = Path(sys.argv[2]) if len(sys.argv) > 2 else None
STATION = 0.87
records = [json.loads(line) for line in open(run / 'rotorcraft_dynamics.jsonl')]
setup = next(r for r in records if r['record'] == 'setup')
num = lambda k: float(setup[k][0] if isinstance(setup[k], list) else setup[k])
# the air's density, the setup's air_density, or the program's 1.225 before it was an entry
AIR_DENSITY = num('air_density') if 'air_density' in setup else 1.225
b = math.radians(num('precone'))
omega, root, tip = num('speed'), num('root'), num('tip')
pitch, twist = num('pitch'), num('twist')
a, alpha0 = num('lift_slope'), math.radians(num('zero_lift'))
d0, d1, d2 = (float(v[0]) if isinstance(v, list) else float(v) for v in setup['drag_polar'])
chord = float(setup['chord'][0][0] if isinstance(setup['chord'][0], list) else setup['chord'][0])
mu, a_s = num('advance_ratio'), math.radians(num('shaft_angle'))
sound, slope_mach = num('sound_speed'), num('slope_mach')
thrust = num('inflow_thrust')
twisted = setup.get('elastic_twist') == 'yes'
moment_coefficient = num('pitching_moment') if twisted else 0.0
tabulated = twisted and setup.get('moment_coefficient') == 'table'
moment_table = np.array(setup['moment_table'], dtype=float) if tabulated else None
MOMENT_MACHS = np.array([0.0, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8])
lead = num('axis_lead') if twisted else 0.0
quasi_steady = twisted and setup.get('unsteady') == 'quasi_steady'


def section_moment(alpha, mach):
    """C_m about the quarter chord at the angle of attack alpha in radians and the Mach number: the setup's constant,
    or moment_table's, bilinear within the cell of the table that holds the point, the angle in degrees and the Mach
    number each clipped to the table's edges."""
    if not tabulated:
        return np.full_like(alpha, moment_coefficient)
    angles, values = moment_table[:, 0], moment_table[:, 1:]
    a = np.clip(np.degrees(alpha), angles[0], angles[-1])
    m = np.clip(mach, MOMENT_MACHS[0], MOMENT_MACHS[-1])
    i = np.clip(np.searchsorted(angles, a, side='right') - 1, 0, len(angles) - 2)
    j = np.clip(np.searchsorted(MOMENT_MACHS, m, side='right') - 1, 0, len(MOMENT_MACHS) - 2)
    ta = (a - angles[i]) / (angles[i + 1] - angles[i])
    tm = (m - MOMENT_MACHS[j]) / (MOMENT_MACHS[j + 1] - MOMENT_MACHS[j])
    return ((1 - ta) * (1 - tm) * values[i, j] + ta * (1 - tm) * values[i + 1, j]
            + (1 - ta) * tm * values[i, j + 1] + ta * tm * values[i + 1, j + 1])
onset = num('onset') if 'onset' in setup else 0.0
cyclic = [math.radians(num(k)) if k in setup else 0.0 for k in ('cyclic_cosine', 'cyclic_sine')]
rising = onset > 0 and (mu > 0 or any(c != 0 for c in cyclic))
rise_time = onset * 2 * math.pi / omega


def rise(t):
    """The smoothstep of degree 7 over the rise and one after it."""
    if not rising:
        return 1.0
    tau = min(t / rise_time, 1.0)
    return tau**4 * (35 - 84 * tau + 70 * tau**2 - 20 * tau**3)


def cyclic_rise(t):
    """The cyclic pitch's rise, 1 - exp(-(2.2 t / T)^4), which the beam's laws can differentiate in time."""
    return 1.0 - math.exp(-(2.2 * t / rise_time)**4) if onset > 0 else 1.0


def cyclic_rise_rate(t):
    """The rate of the cyclic pitch's rise, 4 (2.2 / T) z^3 exp(-z^4), z = 2.2 t / T."""
    if onset <= 0:
        return 0.0
    z = 2.2 * t / rise_time
    return 4 * (2.2 / rise_time) * z**3 * math.exp(-z**4)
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
waked = setup['inflow'] == 'wake'
vortical = setup['inflow'] == 'vortices'
wake_table = np.atleast_2d(np.array(setup['wake_inflow'], dtype=float)) if waked else None


def wake_at(r, psi):
    """wake_inflow's induced inflow at the radii r and the blade's azimuth psi: the mean, then the coefficients of
    cos n psi and sin n psi, each linear in the radius between the rows and constant beyond them."""
    rows = wake_table[:, 0]
    total = np.interp(r, rows, wake_table[:, 1])
    for n_ in range(1, (wake_table.shape[1] - 2) // 2 + 1):
        total = total + (np.interp(r, rows, wake_table[:, 2 * n_]) * math.cos(n_ * psi)
                         + np.interp(r, rows, wake_table[:, 2 * n_ + 1]) * math.sin(n_ * psi))
    return total


lam_hover = math.sqrt(ct / 2)
print(f'C_T {ct:.6e}, lambda {lam:.6e}, induced {lam_i:.6e}, skew {math.degrees(chi):.3f} deg, k_x {kx:.5f}, k_y {ky:.5f}'
      + (f', hover {lam_hover:.6e}, rise over {onset:g} revolutions' if rising else ''))

angle = np.radians(np.array(next(r for r in records if r['record'] == 'pitch')['angle'], dtype=float))
es, ec, ef = np.array([math.cos(b), 0, math.sin(b)]), np.array([0.0, 1, 0]), np.array([-math.sin(b), 0, math.cos(b)])
HUB_CENTRE = np.array([0.0, 0.0, 0.9])
abscissae, unit_weights = np.polynomial.legendre.leggauss(4)
air_moment = None
torque = {b: [] for b in ('0', '90', '180', '270')}
bearing_phi = {}
largest_difference = {}
measured = {}
for blade in ('0', '90', '180', '270'):
    field = next(r for r in records if r['record'] == 'field' and r['blade'] == blade)
    loads = next(r for r in records if r['record'] == 'loads' and r['blade'] == blade)
    x = np.array(loads['nodes'], dtype=float).ravel()
    hgt = float(field['root'][2])
    q = {k: np.array(field['nodes_' + k], dtype=float) for k in ('u', 'v', 'w', 'phi')}
    n = q['u'].shape[0]
    rates = {}
    for k, val in q.items():
        r_ = np.zeros_like(val)
        r_[1] = (val[1] - val[0]) / h_step
        r_[2:] = (3 * val[2:] - 4 * val[1:-1] + val[:-2]) / (2 * h_step)
        rates[k] = r_
    airfoil = (x + root >= CAP_FACE).astype(float)
    if vortical:
        if 'wake_inflow' not in field:
            sys.exit('hart_forward_flight_check: the run of inflow = vortices records no wake_inflow with its fields; '
                     'it predates that record')
        wake_middles = np.array(field['wake_middles'], dtype=float)
        wake_inflow = np.array(field['wake_inflow'], dtype=float)
    if twisted:
        bearing_phi[blade] = np.array([np.interp(float(setup['bearing']) - root, x, q['phi'][i]) for i in range(n)])
    radius = np.where(airfoil > 0, x + root, CAP_FACE)
    theta = np.radians(pitch + twist * (radius / tip - 0.75))
    groups = x.reshape(-1, 4)
    lengths = (groups[:, 3] - groups[:, 0]) / ((abscissae[3] - abscissae[0]) / 2)
    weights = np.concatenate([h / 2 * unit_weights for h in lengths])
    if air_moment is None:
        air_moment, couple_moment = np.zeros((n, 3)), np.zeros((n, 3))
    out = {k: [] for k in ('theta', 'alpha', 'lift', 'drag', 'lag', 'flap') + (('moment',) if twisted else ())}
    for i in range(n):
        psi = angle[i] + math.radians(float(blade))
        risen = rise(i * h_step)
        pitch_here = theta + cyclic_rise(i * h_step) * (cyclic[0] * math.cos(psi) + cyclic[1] * math.sin(psi))
        p = np.outer(np.ones_like(x), [root, 0.0, hgt]) + np.outer(x + q['u'][i], es) + np.outer(q['v'][i], ec) + np.outer(q['w'][i], ef)
        vel = omega * np.stack([-p[:, 1], p[:, 0], np.zeros_like(x)], 1) + np.outer(rates['u'][i], es) + np.outer(rates['v'][i], ec) + np.outer(rates['w'][i], ef)
        free = risen * mu * omega * tip * np.array([math.cos(a_s) * math.cos(psi), -math.cos(a_s) * math.sin(psi), math.sin(a_s)])
        xg = p[:, 0] * math.cos(psi) - p[:, 1] * math.sin(psi)
        yg = p[:, 0] * math.sin(psi) + p[:, 1] * math.cos(psi)
        if waked:
            induced = (1 - risen) * lam_hover + risen * wake_at(x + root, psi)
        elif vortical:
            induced = (1 - risen) * lam_hover + risen * np.interp(radius, wake_middles, wake_inflow[i])
        else:
            induced = (1 - risen) * lam_hover + risen * lam_i * (1 + kx * xg / tip + ky * yg / tip)
        air = free[None, :] - vel
        air[:, 2] -= omega * tip * induced
        ut, up = -(air @ ec), -(air @ ef)
        u2 = ut**2 + up**2
        U = np.sqrt(u2)
        phi_i = np.arctan2(up, ut)
        alpha = pitch_here - phi_i + (q['phi'][i] if twisted else 0.0)
        apparent = np.zeros_like(x)
        if quasi_steady:
            # Theodorsen's terms of the pitch rate, C(k) = 1: the angle at three quarters of the chord and the
            # apparent mass's lift there, the pitch's rate the cyclic pitch's and the beam's twist's
            c_psi, s_psi = math.cos(psi), math.sin(psi)
            pitch_rate = (cyclic_rise_rate(i * h_step) * (cyclic[0] * c_psi + cyclic[1] * s_psi)
                          + cyclic_rise(i * h_step) * omega * (-cyclic[0] * s_psi + cyclic[1] * c_psi)
                          + rates['phi'][i])
            alpha = alpha + (0.5 * chord + lead) * pitch_rate / U
            apparent = airfoil * (0.25 * math.pi * AIR_DENSITY * chord**2) * U * pitch_rate
        slope = a * math.sqrt(1 - slope_mach**2) / np.sqrt(1 - u2 / sound**2) if sound > 0 else a
        qd = 0.5 * AIR_DENSITY * u2
        lift = airfoil * qd * chord * slope * (alpha - alpha0)
        drag = airfoil * qd * chord * (d0 + d1 * alpha + d2 * alpha**2)
        out['theta'].append(pitch_here * np.ones_like(x)); out['alpha'].append(alpha); out['lift'].append(lift); out['drag'].append(drag)
        out['flap'].append(((lift + apparent) * ut - drag * up) / U); out['lag'].append(((lift + apparent) * up + drag * ut) / U)
        cm = section_moment(alpha, U / sound) if tabulated else np.full_like(x, moment_coefficient)
        if twisted:
            out['moment'].append(airfoil * (qd * chord**2 * cm - lead * lift) - (0.5 * chord + lead) * apparent)
        if series_path:
            samples = measured.setdefault(blade, {'psi': [], 'tip_u': [], 'tip_v': [], 'tip_w': [], 'tip_phi': [],
                                                  'bearing_phi': [], 'station': [], 'bound_psi': [],
                                                  'bound_lift': [], 'bound_speed': []})
            samples['psi'].append(psi)
            if i >= n - steps:
                samples['bound_psi'].append(psi)
                samples['bound_lift'].append([round(float(v), 6) for v in lift])
                samples['bound_speed'].append([round(float(v), 4) for v in U])
            if 'bearing' in setup:
                samples['bearing_phi'].append(float(np.interp(num('bearing') - root, x, q['phi'][i])))
            for k in ('u', 'v', 'w', 'phi'):
                samples['tip_' + k].append(float(np.polyval(np.polyfit(x[-4:], q[k][i][-4:], 3), tip - root)))
            samples['station'].append([float(np.interp(STATION * tip - root, x, f)) for f in (alpha, u2, lift, drag, cm)])
        # the air's force on the cap's axes and its moment about the hub's centre, turned to the ground's axes
        if twisted:
            torque[blade].append(np.sum(weights * out['moment'][-1]))
        force = np.outer(out['flap'][-1], ef) - np.outer(out['lag'][-1], ec)
        moment = (weights[:, None] * np.cross(p - HUB_CENTRE, force)).sum(0)
        c, s_ = math.cos(psi), math.sin(psi)
        if twisted:
            couple = torque[blade][-1] * es
            moment = moment + couple
            couple_moment[i] += [c * couple[0] - s_ * couple[1], s_ * couple[0] + c * couple[1], couple[2]]
        air_moment[i] += [c * moment[0] - s_ * moment[1], s_ * moment[0] + c * moment[1], moment[2]]
    for k, series in out.items():
        if k + '_mean' not in loads:
            continue
        arr = np.array(series)
        scale = 180 / math.pi if k in ('alpha', 'theta') else 1.0
        for stat, value in (('least', arr.min(0)), ('greatest', arr.max(0)), ('mean', arr.mean(0))):
            rec = np.array(loads[k + '_' + stat], dtype=float)
            if k in ('alpha', 'theta') and np.max(np.abs(rec)) < 1.0:
                scale = 1.0
            mask = airfoil > 0
            diff = np.max(np.abs(value[mask] * scale - rec[mask])) / np.max(np.abs(rec[mask]))
            largest_difference[(k, stat)] = max(largest_difference.get((k, stat), 0.0), diff)
print(f'run {run.name}: advance ratio {mu:g}, shaft angle {math.degrees(a_s):g} deg, inflow {setup["inflow"]}, '
      f'{n} instants of {h_step:.6e} s')
for (k, stat), d in sorted(largest_difference.items()):
    print(f'{k:6s} {stat:9s} largest difference relative {d:.2e}')
if twisted:
    spring = num('control_stiffness')
    for blade in ('0', '90', '180', '270'):
        m_air = np.array(torque[blade])[n - steps:].mean()
        print(f'beam {blade:>3s}: the air\'s moment about the elastic axis, mean over the last revolution {m_air:+.5f} N m; '
              f'the spring\'s k phi at the bearing {spring * bearing_phi[blade][n - steps:].mean():+.5f} N m')
if series_path:
    series_path.write_text(json.dumps({'steps': steps, 'h_step': h_step, 'station': STATION, 'tip': tip,
                                       'sound_speed': sound, 'chord': chord, 'air_density': AIR_DENSITY,
                                       'pitching_moment': moment_coefficient, 'twisted': twisted,
                                       'moment_coefficient': 'table' if tabulated else 'constant',
                                       'inflow': setup['inflow'], 'advance_ratio': mu,
                                       'shaft_angle': math.degrees(a_s), 'speed': omega, 'root': root,
                                       'precone': math.degrees(b), 'inflow_thrust': thrust,
                                       'nodes': [float(v) for v in x + root], 'blades': measured}))
watched = {r['name']: np.array(r['values'], dtype=float) for r in records if r['record'] == 'monitor'}
if 'airframe moment x' in watched:
    last = slice(n - steps, n)
    for d, axis in enumerate('xyz'):
        frame_mean = watched['airframe moment ' + axis][last].mean()
        print(f'last revolution: the air\'s moment about {axis} {air_moment[last, d].mean():+.4f} N m, the airframe\'s '
              f'{frame_mean:+.4f} N m, their sum {air_moment[last, d].mean() + frame_mean:+.4f} N m')
    if twisted:
        print('last revolution: the couples m e_s of the beams within the air\'s moment, about x '
              + ', y '.join(f'{couple_moment[last, d].mean():+.4f}' for d in range(2))
              + f', z {couple_moment[last, 2].mean():+.4f} N m')
    earlier = []
    for back in range(min(3, n // steps), 1, -1):
        span = slice(n - back * steps, n - (back - 1) * steps)
        earlier.append('(' + ', '.join(f'{air_moment[span, d].mean() + watched["airframe moment " + axis][span].mean():+.4f}'
                                       for d, axis in enumerate('xyz')) + ')')
    if earlier:
        print(f'the sums over the {"two revolutions" if len(earlier) == 2 else "revolution"} before it, about x, y and z: '
              + ' and '.join(earlier) + ' N m')
