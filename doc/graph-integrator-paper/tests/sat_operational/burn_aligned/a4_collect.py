"""A.4 the baseline's shortfall by its parts, every number read from a run's log (burn_aligned_runs.sh a4).

a4_collect.py: writes beside it
  a4_shortfall.csv    on U9600 and on D at the baseline burn: the shortfall S = -W_nc, the thrust's work, the drag's
                      work with and without the burn, the speed and the angle at the perigee, and the parts of S
  a4_same_march.csv   each run's W_nc against the run of the same march on the binary of the other items
and prints them. Every run is asserted to be at Newton's tolerance 1e-14 on the binary of MD5.

The parts. With f the thrust, e the engine's axis in the ground's axes, v the centre's velocity, I = int f dt, v_p
the speed at the perigee and W_D the rest of the supply (the drag; the torquers' trim torques are below 1.2e-6 N m):
  W_nc = W_T + W_D,burn,   W_T = int f e.v dt + W_M,   W_M the work of the thrust's moment about the centre,
  int f e.v dt = v_p I - int f |v| (1 - cos theta) dt - int f (v_p - |v|) dt          (|e| = 1),
so that
  S = misalignment + speed - (W_D,burn - W_D,0) + sizing - W_M,
  misalignment = int f |v| (1 - cos theta) dt = int f (|v| - e.v) dt,   speed = int f (v_p - |v|) dt,
  sizing = |W_D,0| - v_p I, the shortfall of the impulse at the perigee's speed against the drag's work without a
  burn. The residual S - (the sum of the parts) is reported; it is rounding and the difference between
  int f dt and the impulse I the program integrates.
The perigee is the least r over the instants printed, refined by the parabola through the least and its two
neighbours; |v|, e.v and |e| there by the same three instants' parabolas; theta = acos(e.v / (|e| |v|)).
"""
import os, re, gzip, csv, math

HERE = os.path.dirname(os.path.abspath(__file__))
os.chdir(HERE)
MD5 = 'b47b888595eb47c9f968c592adcc12b4'          # satellite_dynamics_a4: library d46712f, program 8f4d96a
MD5_ITEMS = '95c290b99b4fe89c2e5c587b2e3b9714'    # satellite_dynamics_burn_aligned_24ec0d9, items A.4 to D.11
R = 'runs_a4'
MARCHES = {'U9600': 'uniform DIRK(4), 9600 steps', 'D': 'burn-aligned DIRK(4), windows 60/80/79/80/60 steps'}
SAME = {'base_U9600': 'runs/ref_base_U9600', 'base_D': 'runs/work_base_D', 'coast_D': 'runs/coast_j0_D'}


def text(run):
    for p in (f'{run}/run.log', f'{run}/run.log.gz'):
        if os.path.exists(p):
            return (gzip.open(p, 'rt') if p.endswith('.gz') else open(p)).read()
    raise FileNotFoundError(run)


def setup(run):
    return dict(l.split(' = ', 1) for l in open(f'{run}/setup.txt').read().splitlines() if ' = ' in l)


def checked(run, md5):
    assert setup(run)['newton_tolerance'] == '1e-14', run
    assert f'md5 {md5}' in open(f'{run}/provenance.txt').read(), run
    assert open(f'{run}/time.log').read().startswith('exit 0'), run
    return run


def read(run, md5=MD5):
    log = text(checked(run, md5))
    W, I = [float(x) for x in re.search(r'sensitivity: the work of the load\s+(\S+) J, the impulse\s+(\S+)', log).groups()]
    out = dict(W=W, I=I)
    m = re.search(r'march: the work of the thrust\s+(\S+) J, of the rest of the supply \(drag, torquers, motors\)\s+(\S+) J',
                  log)
    out['W_T'], out['W_D'] = float(m.group(1)), float(m.group(2))
    if md5 == MD5:
        out['W_F'] = float(re.search(r"march: the work of the thrust's force, int f e.v dt\s+(\S+) J", log).group(1))
        out['fv'] = float(re.search(r'march: the thrust times the speed, int f \|v\| dt\s+(\S+) J', log).group(1))
        out['rows'] = [[float(x) for x in l.split()[2:]] for l in log.splitlines()
                       if l.startswith('burn instant: ') and not l.startswith('burn instant: t ')]
    return out


def parabola(ts, ys, t):
    (t0, t1, t2), (y0, y1, y2) = ts, ys
    return (y0 * (t - t1) * (t - t2) / ((t0 - t1) * (t0 - t2)) + y1 * (t - t0) * (t - t2) / ((t1 - t0) * (t1 - t2))
            + y2 * (t - t0) * (t - t1) / ((t2 - t0) * (t2 - t1)))


def perigee(rows):
    k = min(range(1, len(rows) - 1), key=lambda i: rows[i][2])
    ts = [rows[i][0] for i in (k - 1, k, k + 1)]
    rs = [rows[i][2] for i in (k - 1, k, k + 1)]
    # the vertex of the parabola through the three (t, r)
    d1, d2 = (rs[1] - rs[0]) / (ts[1] - ts[0]), (rs[2] - rs[1]) / (ts[2] - ts[1])
    a = (d2 - d1) / (ts[2] - ts[0])
    tp = 0.5 * (ts[0] + ts[1]) - d1 / (2.0 * a)
    at = {name: parabola(ts, [rows[i][c] for i in (k - 1, k, k + 1)], tp)
          for name, c in [('r', 2), ('speed', 3), ('along', 4), ('axis', 5)]}
    theta = math.degrees(math.acos(at['along'] / (at['axis'] * at['speed'])))
    return dict(t=tp, step=ts[2] - ts[0], theta=theta, **at)


def write(name, header, rows):
    with open(name, 'w', newline='') as f:
        w = csv.writer(f)
        w.writerow(header)
        w.writerows(rows)
    print('==', name)
    print(open(name).read())


rows = []
for m in ['U9600', 'D']:
    b, c = read(f'{R}/base_{m}'), read(f'{R}/coast_{m}')
    p = perigee(b['rows'])
    S = -b['W']
    misalignment = b['fv'] - b['W_F']
    speed = p['speed'] * b['I'] - b['fv']
    drag_change = b['W_D'] - c['W_D']
    sizing = -c['W_D'] - p['speed'] * b['I']
    moment = b['W_T'] - b['W_F']
    parts = misalignment + speed - drag_change + sizing - moment
    axis_off = max(abs(r[5] - 1.0) for r in b['rows'])
    for quantity, value, unit, run in [
            ('S = -W_nc', S, 'J', f'{R}/base_{m}'),
            ('W_nc', b['W'], 'J', f'{R}/base_{m}'),
            ('W_T, the thrust work (force and moment)', b['W_T'], 'J', f'{R}/base_{m}'),
            ('int f e.v dt, the work of the thrust force', b['W_F'], 'J', f'{R}/base_{m}'),
            ('W_M, the work of the thrust moment about the centre', moment, 'J', f'{R}/base_{m}'),
            ('W_D,burn, the drag work with the burn', b['W_D'], 'J', f'{R}/base_{m}'),
            ('W_D,0, the drag work without the burn (thrust 1e-15 N)', c['W_D'], 'J', f'{R}/coast_{m}'),
            ('I = int f dt', b['I'], 'N s', f'{R}/base_{m}'),
            ('int f |v| dt', b['fv'], 'J', f'{R}/base_{m}'),
            ('t at the perigee', p['t'], 's', f'{R}/base_{m}'),
            ('span of the three instants about the perigee', p['step'], 's', f'{R}/base_{m}'),
            ('r at the perigee', p['r'], 'm', f'{R}/base_{m}'),
            ('v_p, the speed at the perigee', p['speed'], 'm/s', f'{R}/base_{m}'),
            ('theta at the perigee', p['theta'], 'deg', f'{R}/base_{m}'),
            ('largest ||e| - 1| over the burn instants', axis_off, '', f'{R}/base_{m}'),
            ('part: misalignment, int f |v| (1 - cos theta) dt', misalignment, 'J', f'{R}/base_{m}'),
            ('part: speed, int f (v_p - |v|) dt', speed, 'J', f'{R}/base_{m}'),
            ('part: -(W_D,burn - W_D,0), the change of the drag work by the burn', -drag_change, 'J',
             f'{R}/base_{m} and {R}/coast_{m}'),
            ('part: sizing, |W_D,0| - v_p I', sizing, 'J', f'{R}/base_{m} and {R}/coast_{m}'),
            ('part: -W_M', -moment, 'J', f'{R}/base_{m}'),
            ('sum of the parts', parts, 'J', ''),
            ('residual, S - sum of the parts', S - parts, 'J', '')]:
        rows.append([MARCHES[m], quantity, repr(value), unit, run])
write('a4_shortfall.csv', ['march', 'quantity', 'value', 'unit', 'run'], rows)

rows = []
for run, other in SAME.items():
    a, o = read(f'{R}/{run}'), read(other, MD5_ITEMS)
    rows.append([f'{R}/{run}', other, repr(a['W']), repr(o['W']), f"{a['W'] - o['W']:.3e}", repr(a['W_T']), repr(o['W_T']),
                 f"{a['W_T'] - o['W_T']:.3e}"])
write('a4_same_march.csv', ['run', 'run of the other items (binary 95c290b9)', 'W_nc_J', 'W_nc_other_J', 'difference_J',
                            'W_T_J', 'W_T_other_J', 'difference_J'], rows)
