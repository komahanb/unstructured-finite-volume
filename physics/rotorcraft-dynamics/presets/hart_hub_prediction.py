"""The loads the air gives the hub, predicted from a run's own records, to test the closure of the hub's loads: the
load up the flap and the load on the lag of each blade at the quadrature nodes (record loads) and its deformation there
(record field), the load fixed in the cap's axes risen by the precone and acting on the elastic axis, as the program
states it (multibody_dynamics, elastic, load). The hover element of the program before 2026-12-02 records no load up
the flap: its lift is that load.

    python3 -I -B hart_hub_prediction.py RUN_DIR

For the blade at azimuth 0 the span axis is (cos b, 0, sin b), the lag axis (0, 1, 0) and the flap axis
(-sin b, 0, cos b), b the precone. The load is -lag along the lag axis and lift along the flap axis, at the point
root + (x + u) e_s + v e_c + w e_f. Its moment about the shaft's axis, (p x F)_z, is -lag r_h + lift v sin b with
r_h = root + (x + u) cos b - w sin b, so that the drivers' torque is the sum over the blades of the integral of
lag r_h - lift v sin b, and the frame's vertical force is minus the sum of the integrals of lift cos b. A run of the
program before the closure gives the same deformation and loads, so its records predict what the closure monitors.

For a run of the hover element the last line measures its defect: the load turns with the cap's pitch, whereas that
element states it in axes that do not pitch. Were the caps pitched by the setup's collective theta, sin theta of the
lift would act in the plane of rotation, against it, with a torque of sin theta times the lift's moment about the
shaft's axis. The kinematic element states the load on the cap's axes from the velocity of the air relative to the
section, and for its runs the last line compares the beams' thrust and power, now the force along the shaft and the
drivers' power against the air's moment, with the prediction.
"""
import json
import math
import sys
from pathlib import Path

import numpy as np

run = Path(sys.argv[1])
records = [json.loads(line) for line in open(run / 'rotorcraft_dynamics.jsonl')]
setup = next(r for r in records if r['record'] == 'setup')
precone = math.radians(float(setup['precone']))
speed = float(setup['speed'])
root = float(setup['root'])
collective = float(setup['pitch'])
functions = next(r for r in records if r['record'] == 'functions')
thrust = [float(t) for t in functions['thrust']]
power = [float(p) for p in functions['power']]

abscissae, unit_weights = np.polynomial.legendre.leggauss(4)
cosine, sine = math.cos(precone), math.sin(precone)
lift_integral = 0.0
lift_moment = 0.0
terms = np.zeros(4)
for blade in ('0', '90', '180', '270'):
    field = next(r for r in records if r['record'] == 'field' and r['blade'] == blade)
    loads = next(r for r in records if r['record'] == 'loads' and r['blade'] == blade)
    points = np.array(field['points'], dtype=float).ravel()
    nodes = np.array(loads['nodes'], dtype=float)
    # the quadrature of the program: 4 Gauss points a segment between the points
    gauss = np.concatenate([a + (b - a) * (1 + abscissae) / 2 for a, b in zip(points[:-1], points[1:])])
    weights = np.concatenate([(b - a) / 2 * unit_weights for a, b in zip(points[:-1], points[1:])])
    assert np.allclose(gauss, nodes, atol=1e-12), 'the nodes of the loads are not 4 Gauss points a segment'
    kinematic = 'flap_mean' in loads
    lift = np.array(loads['flap_mean' if kinematic else 'lift_mean'], dtype=float)
    lag = np.array(loads['lag_mean'], dtype=float)
    # the deformation at the nodes at the last instant; the march is steady to its printed digits
    u = np.array(field['nodes_u'][-1], dtype=float)
    v = np.array(field['nodes_v'][-1], dtype=float)
    w = np.array(field['nodes_w'][-1], dtype=float)
    lift_integral += np.sum(weights * lift)
    lift_moment += np.sum(weights * lift * (root + nodes * cosine))
    terms += [np.sum(weights * lag * (root + nodes * cosine)), np.sum(weights * lag * u * cosine),
              -np.sum(weights * lag * w * sine), -np.sum(weights * lift * v * sine)]

shaft_torque = terms.sum()
print(f'run {run.name}: precone {math.degrees(precone):g} deg, speed {speed:g} rad/s, root {root:g} m')
print(f'the beams\' thrust {sum(thrust):.10f} N, the quadrature of their lift {lift_integral:.10f} N')
print(f'the beams\' power {sum(power):.10f} W, over the speed {sum(power) / speed:.10f} N m')
print(f'the frame\'s vertical force predicted {-cosine * lift_integral:.6f} N, cos b times the beams\' thrust')
print(f'the shaft\'s torque predicted {shaft_torque:.6f} N m: lag (root + x cos b) {terms[0]:.6f}, '
      f'lag u cos b {terms[1]:.6f}, -lag w sin b {terms[2]:.6f}, -lift v sin b {terms[3]:.6f}')
print(f'the drivers\' power predicted {speed * shaft_torque:.4f} W')
if kinematic:
    print(f'the beams\' thrust against the force along the shaft predicted: {sum(thrust):.6f} N against '
          f'{cosine * lift_integral:.6f} N; their power against the drivers\' power predicted: {sum(power):.4f} W '
          f'against {speed * shaft_torque:.4f} W')
else:
    tilt = math.sin(math.radians(collective))
    print(f'the lift\'s moment about the shaft\'s axis {lift_moment:.4f} N m; were the caps pitched by the collective, '
          f'{collective:g} deg, {100 * tilt:.2f} per cent of the lift, {tilt * lift_integral:.1f} N, would act in the '
          f'plane, a torque of {tilt * lift_moment:.1f} N m')
