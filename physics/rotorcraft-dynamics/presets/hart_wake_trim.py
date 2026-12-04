"""HART-II's baseline case trimmed with the blades' own wake: the march, its lift, the prescribed wake's inflow
(hart_wake.py) and the controls, in turn, until the trim, the inflow and the tip's twist settle.

    python3 -I -B hart_wake_trim.py OUT_DIR BINARY PRESET theta75 theta1c theta1s TRIM_LOG [key=value ...]

TRIM_LOG is the log of a trim of hart_trim.py (trim_log.jsonl), whose last jacobian of the thrust and the moments
about x and y in the controls the steps here use, fixed: the wake changes with the controls between the marches, so
that Broyden's rule would charge the controls with the wake's change. Each key=value after it is a further setup
entry of every march, except start_table=FILE and start_march=K, which resume an iteration: march K, by default 1,
is the first, with the controls given and the table of FILE, a line wake_inflow = ... as hart_wake.py writes it;
most=M, after whose march M - 1 the iteration stops, by default MOST; and moments=MX,MY, the target of the airframe's
monitors about x and y in N m, by default 0,0. HART-II's published rolling moment of 20 N m, advancing side down, and
pitching moment of -20 N m, nose up positive, are moments=20,20 (the README's item on the moment targets). With
scale_table=yes the table the wake computes from each march is scaled by 3300 N over the march's thrust before its
relaxation, since the induced inflow at mu 0.15 is about proportional to the thrust: the next march's table then
belongs to the thrust the controls' step aims at rather than to the march's, and at the trim the factor is 1. The
scaled table is wake/wake_inflow_scaled.txt, beside the wake's own.

With inflow=vortices the wake is the program's own, laws of the rotor's Lagrangian on a sheet (rotor_wake), so that
each march's inflow belongs to its own lift and no table is computed or relaxed: every march, march 0 too, has
inflow = vortices, the steps update the jacobian by Broyden's rule, since the wake no longer changes between the
marches, and the iteration stops when the trim and the tip's twist settle.

Each march is of `onset` revolutions of rise and `hold` after it, STEPS steps a revolution, so that its record has
every instant (at most 720 steps), as hart_forward_flight_check.py needs; its series, written by that script, gives
the lift and the speed at every node over the last revolution. March 0 has Drees's linear inflow, the baseline from
which the wake starts; every march after it has inflow = wake with the table hart_wake.py computed from the march
before it, relaxed by RELAXATION after the first. The controls of each march are the last's plus Newton's step of the
fixed jacobian toward 3300 N and the target moments, at most 1.5 degrees in a control. The iteration stops when the
thrust is within 3 N and each moment within 3 N m of the target, the table's largest change is below 2e-4 and the
tip's twist, the four beams' mean, its first and its second harmonics, changes by less than 0.02 degree; or after
march most - 1. Each march's directory under OUT_DIR keeps its setup, its log, the check's printout, its series and
the wake's table; the latest march's record is gzipped and the earlier ones' removed. The log wake_trim_log.jsonl in
OUT_DIR has a line a march.
"""
import gzip
import json
import math
import shutil
import subprocess
import sys
import time
from pathlib import Path

import numpy as np

ONSET, HOLD, STEPS, MOST = 8, 3, 64, 9
TARGET = np.array([3300.0, 0.0, 0.0])
TOLERANCE, TABLE_TOLERANCE, TWIST_TOLERANCE, RELAXATION = 3.0, 2e-4, 0.02, 0.5
HERE = Path(__file__).resolve().parent
BODIES = HERE.parent / 'rotor_bodies.txt'

out, binary, preset = Path(sys.argv[1]), Path(sys.argv[2]).resolve(), Path(sys.argv[3])
controls = np.array([float(v) for v in sys.argv[4:7]])
jacobian = None
for line in open(sys.argv[7]):
    r = json.loads(line)
    if 'jacobian' in r:
        jacobian = np.array(r['jacobian'])
if jacobian is None:
    raise SystemExit('hart_wake_trim: the trim log has no jacobian')
fixed = {'blade_pitch': 'setting', 'advance_ratio': '0.15', 'shaft_angle': '4.5', 'inflow': 'linear',
         'inflow_thrust': '3300.0', 'sound_speed': '340.1', 'slope_mach': '0.4808', 'onset': f'{ONSET:.1f}',
         'intervals': f'bdf 2 {ONSET + HOLD} {STEPS}', 'monitors': 'yes'}
fixed.update(dict((a.split('=', 1)[0].strip(), a.split('=', 1)[1].strip()) for a in sys.argv[8:]))
start_table = fixed.pop('start_table', None)
start_march = int(fixed.pop('start_march', '1' if start_table else '0'))
most = int(fixed.pop('most', str(MOST)))
target = np.array([TARGET[0], *(float(v) for v in fixed.pop('moments', '0,0').split(','))])
scale_table = fixed.pop('scale_table', 'no') == 'yes'
laws = fixed.get('inflow') == 'vortices'
out.mkdir(parents=True, exist_ok=True)
log = open(out / 'wake_trim_log.jsonl', 'a')


def setup_text(c, table_line):
    """The preset with the fixed entries, the controls and, after march 0, the wake's table."""
    entries = dict(fixed, pitch=f'{c[0]:.6f}', cyclic_cosine=f'{c[1]:.6f}', cyclic_sine=f'{c[2]:.6f}')
    if table_line:
        entries['inflow'] = 'wake'
        entries['wake_inflow'] = table_line.split('=', 1)[1].strip()
    lines, replaced = [], set()
    for line in preset.read_text().splitlines():
        key = line.split('=')[0].strip() if '=' in line else None
        if key in entries:
            lines.append(f'{key} = {entries[key]}')
            replaced.add(key)
        else:
            lines.append(line)
    lines += [f'{k} = {v}' for k, v in entries.items() if k not in replaced]
    return '\n'.join(lines) + '\n'


def table_text(rows):
    """The table's line as hart_wake.py writes it: the radius to 4 decimals and the values to 7 digits."""
    return 'wake_inflow = ' + ', '.join(' '.join(f'{v:.4f}' if j == 0 else f'{v:.6e}' for j, v in enumerate(row))
                                        for row in rows)


def march(d):
    """The program on d/setup.txt in d; status.txt receives its exit status, its seconds and the binary."""
    command = ('start=$(date +%s.%N); "$1" setup.txt > rotorcraft_dynamics.log 2>&1 < /dev/null; code=$?; '
               'end=$(date +%s.%N); echo "exit $code seconds $(python3 -I -c "print(round($end - $start, 1))") '
               'binary $1" > status.txt')
    subprocess.run(['bash', '-c', command, 'march', str(binary)], cwd=d, check=False)
    return (d / 'status.txt').read_text().strip()


def trimmed(d):
    """The thrust and the airframe's moments about x and y over the last revolution and over the one before it, and
    the others watched over the last."""
    watched = {}
    for line in open(d / 'rotorcraft_dynamics.jsonl'):
        r = json.loads(line)
        if r.get('record') == 'monitor':
            watched[r['name']] = np.array(r['values'], dtype=float)
    last, before = slice(-STEPS, None), slice(-2 * STEPS, -STEPS)
    q = lambda s: np.array([-watched['airframe force z'][s].mean(), watched['airframe moment x'][s].mean(),
                            watched['airframe moment y'][s].mean()])
    others = {k: float(watched[k][last].mean()) for k in ('airframe force x', 'airframe force y', 'shaft torque',
                                                          "drivers' power") if k in watched}
    return q(last), q(before), others


def twist_harmonics(series):
    """The tip's twist of the four beams over the last revolution, in degrees: its mean and its first and second
    harmonics as amplitude and phase, A cos(n psi - phase)."""
    psi, phi = [], []
    for s in series['blades'].values():
        psi += list(np.mod(s['psi'][-STEPS:], 2 * math.pi))
        phi += list(np.degrees(s['tip_phi'][-STEPS:]))
    psi, phi = np.array(psi), np.array(phi)
    result = {'mean': float(phi.mean())}
    for n in (1, 2):
        c, s_ = 2 * np.mean(phi * np.cos(n * psi)), 2 * np.mean(phi * np.sin(n * psi))
        result[f'{n}/rev'] = [float(math.hypot(c, s_)), float(math.degrees(math.atan2(s_, c)) % 360)]
    return result


table_line = Path(start_table).read_text().strip() if start_table else None
previous_twist, previous_quantity, step = None, None, None
for k in range(start_march, most):
    d = out / f'march_{k}'
    d.mkdir(parents=True, exist_ok=True)
    (d / 'setup.txt').write_text(setup_text(controls, table_line))
    shutil.copy(BODIES, d / 'rotor_bodies.txt')
    status = march(d)
    if not status.startswith('exit 0'):
        log.write(json.dumps({'march': k, 'controls': controls.tolist(), 'status': status}) + '\n')
        raise SystemExit(f'hart_wake_trim: march {k} failed: {status}')
    quantity, before, others = trimmed(d)
    check = subprocess.run([sys.executable, '-I', '-B', str(HERE / 'hart_forward_flight_check.py'), str(d),
                            str(d / 'series.json')], capture_output=True, text=True)
    (d / 'check.txt').write_text(check.stdout + check.stderr)
    if check.returncode != 0:
        raise SystemExit(f'hart_wake_trim: the check of march {k} failed:\n{check.stderr}')
    series = json.loads((d / 'series.json').read_text())
    twist = twist_harmonics(series)
    residual = quantity - target
    twist_change = None
    if previous_twist is not None:
        twist_change = max(abs(twist['mean'] - previous_twist['mean']),
                           *(abs(twist[h][0] - previous_twist[h][0]) for h in ('1/rev', '2/rev')))
    if laws:
        # the program's wake: no table; Broyden's update of the jacobian along the last step
        if previous_quantity is not None:
            jacobian += np.outer((quantity - previous_quantity) - jacobian @ step, step) / (step @ step)
        entry = {'march': k, 'inflow': 'vortices', 'controls': controls.tolist(), 'status': status,
                 'quantity': quantity.tolist(), 'before': before.tolist(), 'others': others, 'tip_twist': twist,
                 'target': target.tolist(), 'twist_change': twist_change, 'jacobian': jacobian.tolist(),
                 'time': time.strftime('%H:%M:%S')}
        log.write(json.dumps(entry) + '\n')
        log.flush()
        with open(d / 'rotorcraft_dynamics.jsonl', 'rb') as src, gzip.open(d / 'rotorcraft_dynamics.jsonl.gz',
                                                                             'wb') as dst:
            shutil.copyfileobj(src, dst)
        (d / 'rotorcraft_dynamics.jsonl').unlink()
        if k > 0:
            (out / f'march_{k - 1}' / 'rotorcraft_dynamics.jsonl.gz').unlink(missing_ok=True)
        if np.all(np.abs(residual) <= TOLERANCE) and twist_change is not None and twist_change < TWIST_TOLERANCE:
            log.write(json.dumps({'settled': k, 'controls': controls.tolist(), 'quantity': quantity.tolist()}) + '\n')
            break
        step = -np.linalg.solve(jacobian, residual)
        step *= min(1.0, 1.5 / max(np.max(np.abs(step)), 1e-12))
        controls = controls + step
        previous_quantity = quantity
        previous_twist = twist
        continue
    wake_args = [sys.executable, '-I', '-B', str(HERE / 'hart_wake.py'), str(d / 'series.json'), str(d / 'wake')]
    if table_line:
        wake_args += [str(d / 'setup.txt'), str(RELAXATION)]
    wake = subprocess.run(wake_args, capture_output=True, text=True)
    (d / 'wake.txt').write_text(wake.stdout + wake.stderr)
    if wake.returncode != 0:
        raise SystemExit(f'hart_wake_trim: the wake of march {k} failed:\n{wake.stderr}')
    new_line = (d / 'wake' / 'wake_inflow.txt').read_text().strip()
    new_rows = np.array([[float(v) for v in r.split()] for r in new_line.split('=', 1)[1].split(',')])
    change, factor = None, None
    if table_line:
        old_rows = np.array([[float(v) for v in r.split()] for r in table_line.split('=', 1)[1].split(',')])
        if scale_table:
            # the wake's table is old + RELAXATION (raw - old); the raw table scaled by the factor and relaxed again
            factor = float(TARGET[0] / quantity[0])
            new_rows[:, 1:] = factor * new_rows[:, 1:] + (1.0 - factor) * (1.0 - RELAXATION) * old_rows[:, 1:]
            new_line = table_text(new_rows)
            (d / 'wake' / 'wake_inflow_scaled.txt').write_text(new_line + '\n')
        change = float(np.max(np.abs(new_rows[:, 1:] - old_rows[:, 1:])))
    entry = {'march': k, 'inflow': 'wake' if table_line else 'linear', 'controls': controls.tolist(),
             'status': status, 'quantity': quantity.tolist(), 'before': before.tolist(), 'others': others,
             'tip_twist': twist, 'target': target.tolist(),
             'table_change': change, 'table_factor': factor, 'twist_change': twist_change,
             'time': time.strftime('%H:%M:%S')}
    log.write(json.dumps(entry) + '\n')
    log.flush()
    with open(d / 'rotorcraft_dynamics.jsonl', 'rb') as src, gzip.open(d / 'rotorcraft_dynamics.jsonl.gz',
                                                                         'wb') as dst:
        shutil.copyfileobj(src, dst)
    (d / 'rotorcraft_dynamics.jsonl').unlink()
    if k > 0:
        # the disk keeps the latest march's record alone; the earlier marches keep their series and printouts
        (out / f'march_{k - 1}' / 'rotorcraft_dynamics.jsonl.gz').unlink(missing_ok=True)
    settled = (table_line is not None and np.all(np.abs(residual) <= TOLERANCE) and change is not None
               and change < TABLE_TOLERANCE and twist_change is not None and twist_change < TWIST_TOLERANCE)
    if settled:
        log.write(json.dumps({'settled': k, 'controls': controls.tolist(), 'quantity': quantity.tolist()}) + '\n')
        break
    step = -np.linalg.solve(jacobian, residual)
    step *= min(1.0, 1.5 / max(np.max(np.abs(step)), 1e-12))
    controls = controls + step
    table_line = new_line
    previous_twist = twist
log.close()
