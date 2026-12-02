"""The trim of HART-II's baseline case by the program's march: the collective at 0.75R and the cyclic pitch of the
setting, chosen so that the thrust over the last revolution is 3300 N and the rolling and pitching moments about the
hub's centre are zero.

    python3 -I -B hart_trim.py OUT_DIR BINARY PRESET theta75 theta1c theta1s [key=value ...]

Each key=value after the controls is a further setup entry of every march, such as elastic_twist=yes. The trims of
the presets' README ran

    python3 -I -B hart_trim.py OUT BINARY hart2_rotor_setup.txt 2.29 1.92 -1.34
    python3 -I -B hart_trim.py OUT BINARY hart2_rotor_setup.txt 3.77 1.06 -0.60 elastic_twist=yes \
        pitching_moment=-0.0078 axis_lead=0.00535

each march in its own directory under OUT, beside the program's rotor_bodies.txt, with the log trim_log.jsonl there.

Each evaluation is a march of `onset` revolutions of rise and `hold` revolutions after it, 80 steps a revolution; the
trimmed quantities are the means over the last revolution's 80 instants of minus the airframe's force along z and of
the airframe's moments about x and y. The first step's jacobian is by differences of 0.5 degree in each control, the
four marches side by side; later steps update it by Broyden's rule. A difference's record keeps only its setup and
monitors, to spare the disk; the base's and each step's are written whole, gzipped.
"""
import gzip
import json
import shutil
import subprocess
import sys
import time
from pathlib import Path

import numpy as np

out, binary, preset = Path(sys.argv[1]), sys.argv[2], Path(sys.argv[3])
controls = np.array([float(v) for v in sys.argv[4:7]])
BODIES = Path(__file__).resolve().parent.parent / 'rotor_bodies.txt'
ONSET, HOLD, STEPS = 8, 3, 80
TARGET = np.array([3300.0, 0.0, 0.0])
TOLERANCE = np.array([3.0, 3.0, 3.0])
DIFFERENCE = 0.5
log = open(out / 'trim_log.jsonl', 'a')
fixed = {'blade_pitch': 'setting', 'advance_ratio': '0.15', 'shaft_angle': '4.5', 'inflow': 'linear',
         'inflow_thrust': '3300.0', 'sound_speed': '340.1', 'slope_mach': '0.4808', 'onset': f'{ONSET:.1f}',
         'intervals': f'bdf 2 {ONSET + HOLD} {STEPS}', 'monitors': 'yes'}
fixed.update(dict((a.split('=', 1)[0].strip(), a.split('=', 1)[1].strip()) for a in sys.argv[7:]))


def setup_text(c):
    entries = dict(fixed, pitch=f'{c[0]:.6f}', cyclic_cosine=f'{c[1]:.6f}', cyclic_sine=f'{c[2]:.6f}')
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


def march(d):
    """Start the program on d/setup.txt in d, its output to rotorcraft_dynamics.log; status.txt receives its exit
    status, its seconds and the binary when it ends."""
    command = ('start=$(date +%s.%N); "$1" setup.txt > rotorcraft_dynamics.log 2>&1 < /dev/null; code=$?; '
               'end=$(date +%s.%N); echo "exit $code seconds $(python3 -I -c "print(round($end - $start, 1))") '
               'binary $1" > status.txt')
    return subprocess.Popen(['bash', '-c', command, 'march', binary], cwd=d)


def evaluate(batch):
    """March each set of controls in its own directory, side by side, and read the trimmed quantities."""
    dirs, procs = [], []
    for name, c in batch:
        d = out / name
        d.mkdir(parents=True, exist_ok=True)
        (d / 'setup.txt').write_text(setup_text(c))
        shutil.copy(BODIES, d / 'rotor_bodies.txt')
        procs.append(march(d))
        dirs.append(d)
    for p in procs:
        p.wait()
    results = []
    for (name, c), d in zip(batch, dirs):
        status = (d / 'status.txt').read_text().strip()
        watched = {}
        for line in open(d / 'rotorcraft_dynamics.jsonl'):
            r = json.loads(line)
            if r.get('record') == 'monitor':
                watched[r['name']] = np.array(r['values'], dtype=float)
        last, before = slice(-STEPS, None), slice(-2 * STEPS, -STEPS)
        q = lambda s: np.array([-watched['airframe force z'][s].mean(), watched['airframe moment x'][s].mean(),
                                watched['airframe moment y'][s].mean()])
        entry = {'name': name, 'controls': c.tolist(), 'status': status, 'last': q(last).tolist(),
                 'before': q(before).tolist(),
                 'others': {k: float(watched[k][last].mean()) for k in ('airframe force x', 'airframe force y',
                                                                         'shaft torque', "drivers' power")},
                 'time': time.strftime('%H:%M:%S')}
        log.write(json.dumps(entry) + '\n')
        log.flush()
        with open(d / 'rotorcraft_dynamics.jsonl', 'rb') as src, gzip.open(d / 'rotorcraft_dynamics.jsonl.gz', 'wb') as dst:
            if name.startswith('difference'):
                for line in src:
                    if json.loads(line).get('record') in ('setup', 'monitor'):
                        dst.write(line)
            else:
                shutil.copyfileobj(src, dst)
        (d / 'rotorcraft_dynamics.jsonl').unlink()
        results.append(np.array(entry['last']))
    return results


batch = [('base_0', controls)] + [(f'difference_{k}', controls + DIFFERENCE * np.eye(3)[k]) for k in range(3)]
values = evaluate(batch)
quantity = values[0]
jacobian = np.column_stack([(values[k + 1] - quantity) / DIFFERENCE for k in range(3)])
log.write(json.dumps({'jacobian': jacobian.tolist()}) + '\n')
log.flush()
for step in range(1, 7):
    residual = quantity - TARGET
    if np.all(np.abs(residual) <= TOLERANCE):
        log.write(json.dumps({'trimmed': controls.tolist(), 'quantity': quantity.tolist(), 'steps': step - 1}) + '\n')
        break
    change = -np.linalg.solve(jacobian, residual)
    change *= min(1.0, 1.5 / np.max(np.abs(change)))
    controls = controls + change
    new = evaluate([(f'step_{step}', controls)])[0]
    # Broyden's update of the jacobian along the change
    jacobian += np.outer((new - quantity) - jacobian @ change, change) / (change @ change)
    quantity = new
    log.write(json.dumps({'step': step, 'jacobian': jacobian.tolist()}) + '\n')
    log.flush()
log.close()
