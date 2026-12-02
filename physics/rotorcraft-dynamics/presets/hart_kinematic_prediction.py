"""The kinematic blade element predicted from a run's records: from a run of the hover element, before the program
was changed on 2026-12-02, the change the kinematic element makes; from a run of the kinematic element, its own loads
reproduced, and the share of each deformation component in them.

    python3 -I -B hart_kinematic_prediction.py RUN_DIR

The run's records give each beam's deformation at the quadrature's nodes (record field, the last instant) and the
loads of the hover element there (record loads). The script first reproduces those loads from the formulas of the
hover element, which checks how it reads them. It then states the kinematic element at the same deformation: the
velocity of the air relative to the point of the elastic axis, the turning's Omega e_z x p less the inflow lambda
Omega R down the shaft, resolved on the cap's axes into U_T toward the leading edge and U_P down through the section;
the inflow angle phi_i = arctan(U_P / U_T); the section's pitch, the setting's and the twist's, without the beam's
own twist phi, which enters the angle of attack only with the air's moment about the elastic axis, a later step; the
lift across the relative velocity and the drag along it. The last line states what phi in the angle of attack alone
would add, the reason it waits. It prints, for the hover element and
for the kinematic element at the same deformation, the force along the shaft, the drivers' torque about the shaft and
their power, so that the change the kinematic element makes is stated before it runs; the deformation's own change
under the new loads is of the second order and is left out. Its last lines give the kinematic element at the recorded
deformation with the stretch u, the lag deflection v and the flap deflection w set to zero in turn, and on the rigid
blade, all three zero, which hart_hover_check.py integrates independently.

A run with elastic_twist = yes is read with the beam's twist phi in the angle of attack and the air's moment about the
elastic axis, m = (1/2) rho U^2 c^2 C_m - e L' per unit span, nose up. That moment is a couple along the cap's span
axis e_s, so that its part about the shaft, m sin b, joins the drivers' torque with its sign changed; the comparison
with the monitored shaft torque then tests the couple's work on the cap's turning.

The script states the section's rate as the steady turning's alone; a run's records give the deformation at the last
instant, so the loads it reproduces from a run of the kinematic element differ from the recorded means by the rates
that remain of the march's start, a few parts in a hundred thousand.

For the beam at azimuth 0 the cap's axes are e_s = (cos b, 0, sin b), e_c = (0, 1, 0) and e_f = (-sin b, 0, cos b),
b the precone, and the point is p = (root, 0, h) + (x + u) e_s + v e_c + w e_f. In a steady hover the beam is at rest
on its cap, so p_t = Omega e_z x p = Omega (-p_y, p_x, 0), U_T = Omega p_x and U_P = lambda Omega R cos b +
Omega v sin b. Each beam is stated on its own axes, which the azimuth turns, so the same formulas give each.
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
b = math.radians(float(setup['precone']))
omega, root, tip = float(setup['speed']), float(setup['root']), float(setup['tip'])
pitch, twist = float(setup['pitch']), float(setup['twist'])
a, alpha0 = float(setup['lift_slope']), math.radians(float(setup['zero_lift']))
d0, d1, d2 = (float(v[0]) for v in setup['drag_polar'])
strip_chords = np.array([float(c[0]) for c in setup['chord']])
twisted_run = setup.get('elastic_twist') == 'yes'
moment_coefficient = float(setup['pitching_moment']) if twisted_run else 0.0
if twisted_run and setup.get('moment_coefficient') == 'table':
    sys.exit('hart_kinematic_prediction.py: the run reads C_m from moment_table, which this script does not state; '
             'hart_forward_flight_check.py reproduces it')
lead = float(setup['axis_lead']) if twisted_run else 0.0


def chord_at(x):
    """The chord of the strip each point lies in, the setup's chords strip by strip along the span."""
    if len(strip_chords) == 1:
        return np.full_like(x, strip_chords[0])
    strip = np.clip(np.floor(x / ((tip - root) / len(strip_chords))).astype(int), 0, len(strip_chords) - 1)
    return strip_chords[strip]
monitors = {r['name']: float(r['mean']) for r in records if r['record'] == 'monitor'}
abscissae, unit_weights = np.polynomial.legendre.leggauss(4)


def element(x, u, v, w, phi, kinematic, twisted=False):
    """The loads per unit span at the nodes: the load up the flap, the load on the lag against the rotation, the
    force along the shaft, and the drivers' torque about the shaft, for one beam."""
    airfoil = np.where(x >= CAP_FACE - root, 1.0, 0.0) if root < CAP_FACE else np.ones_like(x)
    radius = airfoil * (x + root) + (1 - airfoil) * CAP_FACE
    rbar = radius / tip
    theta = np.radians(pitch + twist * (rbar - 0.75)) + (phi if twisted else 0.0)
    chord = chord_at(x)
    sigma = 4 * chord / (math.pi * tip)
    lam = (a / 16) * sigma * (np.sqrt(1 + (32 / a) * (theta - alpha0) * rbar / sigma) - 1)
    px = root + (x + u) * math.cos(b) - w * math.sin(b)
    if kinematic:
        ut = omega * px
        up = lam * omega * tip * math.cos(b) + omega * v * math.sin(b)
        angle = np.arctan(up / ut)
        q = 0.5 * AIR_DENSITY * (ut ** 2 + up ** 2)
    else:
        angle = lam / rbar
        q = 0.5 * AIR_DENSITY * (omega * radius) ** 2
    alpha = theta - angle
    lift = airfoil * q * chord * a * (alpha - alpha0)
    drag = airfoil * q * chord * (d0 + d1 * alpha + d2 * alpha ** 2)
    if kinematic:
        speed = np.sqrt(ut ** 2 + up ** 2)
        flap, lag = (lift * ut - drag * up) / speed, (lift * up + drag * ut) / speed
    else:
        flap, lag = lift, lift * angle + drag
    moment = airfoil * (q * chord ** 2 * moment_coefficient - lead * lift) if twisted else np.zeros_like(x)
    along_shaft = flap * math.cos(b)
    torque = px * lag - v * flap * math.sin(b) - moment * math.sin(b)
    return flap, lag, along_shaft, torque


totals = {False: np.zeros(2), True: np.zeros(2), 'twisted': np.zeros(2)}
tip_twist = 0.0
largest = 0.0
for blade in ('0', '90', '180', '270'):
    field = next((r for r in records if r['record'] == 'field' and r['blade'] == blade), None)
    loads = next((r for r in records if r['record'] == 'loads' and r['blade'] == blade), None)
    if field is None or loads is None:
        continue
    nodes = np.array(loads['nodes'], dtype=float)
    # the quadrature's pieces from its nodes, four Gauss points a piece (the points of an isogeometric field are
    # its coefficients' places, not the pieces' ends)
    groups = nodes.reshape(-1, 4)
    lengths = (groups[:, 3] - groups[:, 0]) / ((abscissae[3] - abscissae[0]) / 2)
    starts = groups[:, 0] - lengths * (1 + abscissae[0]) / 2
    weights = np.concatenate([h / 2 * unit_weights for h in lengths])
    gauss = np.concatenate([a + h * (1 + abscissae) / 2 for a, h in zip(starts, lengths)])
    assert np.allclose(gauss, nodes, atol=1e-12)
    u, v, w, phi = (np.array(field['nodes_' + k][-1], dtype=float) for k in ('u', 'v', 'w', 'phi'))
    recorded_kinematic = 'flap_mean' in loads
    flap, lag, along, torque = element(nodes, u, v, w, phi, kinematic=recorded_kinematic, twisted=twisted_run)
    recorded_flap = np.array(loads['flap_mean' if recorded_kinematic else 'lift_mean'], dtype=float)
    largest = max(largest, np.abs(flap - recorded_flap).max() / max(np.abs(recorded_flap).max(), 1e-300),
                  np.abs(lag - loads['lag_mean']).max() / max(np.abs(loads['lag_mean']).max(), 1e-300))
    for kinematic in (False, True):
        flap, lag, along, torque = element(nodes, u, v, w, phi, kinematic, twisted=twisted_run)
        totals[kinematic] += [np.sum(weights * along), np.sum(weights * torque)]
    flap, lag, along, torque = element(nodes, u, v, w, phi, True, twisted=True)
    totals['twisted'] += [np.sum(weights * along), np.sum(weights * torque)]
    tip_twist = max(tip_twist, abs(phi[-1]))

print(f'run {run.name}: precone {setup["precone"]} deg, speed {omega:g} rad/s, root {root:g} m, pitch {pitch:g} deg'
      + (f'; the twist in the element, C_m {moment_coefficient:g}, the axis\'s lead {lead:g} m' if twisted_run else ''))
print(f'the {"kinematic" if recorded_kinematic else "hover"} element of the run reproduced from the formulas: largest '
      f'difference from the recorded loads up the flap and on the lag {largest:.2e} of their largest values')
drivers = monitors.get("drivers' power", float('nan'))
print(f'the monitors of the run: airframe force z {monitors.get("airframe force z", float("nan")):.6f} N, '
      f'shaft torque {monitors.get("shaft torque", float("nan")):.6f} N m, the drivers\' power {drivers:.4f} W')
for kinematic, name in ((False, 'the hover element'), (True, 'the kinematic element')):
    along, torque = totals[kinematic]
    print(f'{name} at the recorded deformation: force along the shaft {along:.6f} N (the airframe -{along:.6f} N), '
          f'the drivers\' torque {torque:.6f} N m, their power {omega * torque:.4f} W')
(old_along, old_torque), (new_along, new_torque) = totals[False], totals[True]
print(f'the kinematic element changes the force along the shaft by {100 * (new_along / old_along - 1):+.4f} per cent '
      f'and the torque by {100 * (new_torque / old_torque - 1):+.4f} per cent; cos^2 b - 1 = '
      f'{100 * (math.cos(b) ** 2 - 1):+.4f} per cent')
along, torque = totals['twisted']
if not twisted_run:
    print(f'with the beam\'s own twist in the angle of attack as well, the recorded twist reaching {math.degrees(tip_twist):.3f} '
          f'deg at the tip, the force along the shaft would be {along:.6f} N ({100 * (along / old_along - 1):+.4f} per cent) '
          f'and the torque {torque:.6f} N m ({100 * (torque / old_torque - 1):+.4f} per cent)')
shares = {}
for blade in ('0', '90', '180', '270'):
    field = next((r for r in records if r['record'] == 'field' and r['blade'] == blade), None)
    loads = next((r for r in records if r['record'] == 'loads' and r['blade'] == blade), None)
    if field is None or loads is None:
        continue
    nodes = np.array(loads['nodes'], dtype=float)
    groups = nodes.reshape(-1, 4)
    lengths = (groups[:, 3] - groups[:, 0]) / ((abscissae[3] - abscissae[0]) / 2)
    weights = np.concatenate([h / 2 * unit_weights for h in lengths])
    u, v, w, phi = (np.array(field['nodes_' + k][-1], dtype=float) for k in ('u', 'v', 'w', 'phi'))
    zero = np.zeros_like(u)
    for name, (p, q, r) in {'recorded': (u, v, w), 'u = 0': (zero, v, w), 'v = 0': (u, zero, w), 'w = 0': (u, v, zero),
                            'rigid': (zero, zero, zero)}.items():
        flap, lag, along, torque = element(nodes, p, q, r, phi, True, twisted=twisted_run)
        shares.setdefault(name, np.zeros(2))
        shares[name] += [np.sum(weights * along), np.sum(weights * torque)]
base = shares['recorded']
for name, (along, torque) in shares.items():
    print(f'the kinematic element, {name}: force along the shaft {along:.6f} N ({100 * (along / base[0] - 1):+.4f} per cent '
          f'of the recorded deformation\'s), the drivers\' torque {torque:.6f} N m ({100 * (torque / base[1] - 1):+.4f} per cent)')
