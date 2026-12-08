"""The tables of the follow-up on flag 2 of the audit, from the runs of followup_runs.sh.

followup_collect.py: run from anywhere. Writes followup/item1_scale.csv, item2_noise.csv, item3_clamp.csv and
item4_convergence.csv, and prints them. Every number is read from a run's run.log (or run.log.gz).
"""
import os, re, gzip, csv
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
os.chdir(HERE)
FLOAT = r'[-+]?\d\.\d+E[-+]\d+'


def text(run):
    for p in (f'{run}/run.log', f'{run}/run.log.gz'):
        if os.path.exists(p):
            return (gzip.open(p, 'rt') if p.endswith('.gz') else open(p)).read()
    raise FileNotFoundError(run)


def setup(run):
    return dict(l.split(' = ', 1) for l in open(f'{run}/setup.txt').read().splitlines() if ' = ' in l)


def works(run):
    log = text(run)
    W = float(re.search(r'sensitivity: the work of the load\s+(' + FLOAT + ')', log).group(1))
    T, R = [float(x) for x in re.search(r'march: the work of the thrust\s+(' + FLOAT + r') J, of the rest[^-+\d]*('
                                        + FLOAT + ')', log).groups()]
    n = int(re.search(r'march: (\d+) instants', log).group(1))
    return dict(W=W, thrust=T, rest=R, instants=n)


def write(name, header, rows):
    with open(name, 'w', newline='') as f:
        w = csv.writer(f)
        w.writerow(header)
        w.writerows(rows)
    print('==', name)
    print(open(name).read())


# 1. the scale
rows = []
for label, run in [('dirk4 optimum, DIRK(4) windows 40/5/40', 'runs/scale_zA_on_A'),
                   ('bdfblend4 optimum, blend 5 s', 'runs/scale_zB_on_B'),
                   ('dirk4 optimum, uniform DIRK(4) 9600 steps', 'runs/kink_k0_U9600'),
                   ('dirk4 optimum, uniform DIRK(4) 9600 steps, Newton 1e-14', 'runs/tight_zA_U9600')]:
    w = works(run)
    rows.append([label, f"{w['thrust']:.9e}", f"{w['rest']:.9e}", f"{w['W']:.9e}", run])
write('item1_scale.csv', ['design and march', 'work_of_thrust_J', 'work_of_rest_drag_torquers_motors_J', 'W_nc_J',
                          'run'], rows)

# 2. the noise floor
rows = []
for tol, runs in [('1e-12', {2400: '../audit/comparison/runs/zA_on_U2400', 4800: '../audit/comparison/runs/zA_on_U4800',
                             9600: '../audit/comparison/runs/zA_on_U9600'}),
                  ('1e-14', {n: f'runs/tight_zA_U{n}' for n in (2400, 4800, 9600)})]:
    Ws = {n: float(re.search(r'sensitivity: the work of the load\s+(' + FLOAT + ')', text(r)).group(1))
          for n, r in runs.items()}
    spread = max(Ws.values()) - min(Ws.values())
    for n, r in runs.items():
        rows.append([tol, n, f'{Ws[n]:.9e}', f'{Ws[n] - Ws[9600]:.4e}', f'{spread:.4e}', setup(r)['newton_tolerance']
                     if 'newton_tolerance' in setup(r) else '1e-12 (program default)', r])
write('item2_noise.csv', ['newton_tolerance', 'steps', 'W_nc_J', 'minus_W_9600_J', 'spread_of_three_J',
                          'tolerance_in_setup', 'run'], rows)

def clamp_and_convergence(suf):
    """Items 3 and 4 from the runs named with suf, '' at Newton's tolerance 1e-12, '_tight' at 1e-14."""
    tol = '1e-14' if suf else '1e-12'
    # 3. the clamp: t_s shifted by k h/8 on the run grid, against the reference at the same design
    rows = []
    for k in range(9):
        a, r = works(f'runs/kink_k{k}_A{suf}'), works(f'runs/kink_k{k}_U9600{suf}')
        t_s = float(setup(f'runs/kink_k{k}_A{suf}')['burn'].split()[1])
        rows.append([k, f'{k * 5.0 / 8:.3f}', f'{t_s:.6f}', f"{a['W']:.9e}", f"{r['W']:.9e}", f"{a['W'] - r['W']:.4e}",
                     f"{a['thrust'] - r['thrust']:.4e}", f"{a['rest'] - r['rest']:.4e}"])
    write(f'item3_clamp_newton_{tol}.csv', ['k', 'shift_s', 't_s', 'W_nc_run_grid_J', 'W_nc_U9600_J',
                                            'W_nc_minus_W_ref_J', 'thrust_work_minus_ref_J', 'rest_work_minus_ref_J'],
          rows)

    # 4. convergence of the windowed march at the DIRK(4) optimum, the reference uniform 9600 at the same design
    ref = works(f'runs/kink_k0_U9600{suf}')['W']
    rows, h, e, W = [], [], [], []
    for j in range(6):
        run = f'runs/converge_j{j}{suf}'
        w = works(run)
        windows = [x.split() for x in setup(run)['windows'].split(',')]
        span = 3595.6 - 2395.6
        h_burn = span / max(1, round(span / float(windows[1][2])))
        h.append(h_burn)
        e.append(w['W'] - ref)
        W.append(w['W'])
        rows.append([j, f'{8 ** (-j / 5):.6f}', w['instants'], f'{h_burn:.6f}', f"{w['W']:.9e}", f"{w['W'] - ref:.4e}",
                     setup(run)['windows']])
    h, e, W = np.array(h), np.array(e), np.array(W)
    slope = np.polyfit(np.log(h), np.log(np.abs(e)), 1)[0]
    successive = [np.log(abs(W[j] - W[j + 1]) / abs(W[j + 1] - W[j + 2])) / np.log(h[j] / h[j + 1]) for j in range(4)]
    for r, o in zip(rows, successive + ['', '']):
        r.append(f'{o:.3f}' if o != '' else '')
    write(f'item4_convergence_newton_{tol}.csv', ['j', 'step_factor', 'instants', 'h_about_perigee_s', 'W_nc_J',
                                                   'W_nc_minus_W_U9600_J', 'windows', 'order_from_three_successive'],
          rows)
    with open(f'item4_order_newton_{tol}.txt', 'w') as f:
        f.write(f'order of |W - W_U9600| against h, least squares in log-log over the six steps: {slope:.3f}\n')
        f.write('orders from three successive steps: ' + ', '.join(f'{o:.3f}' for o in successive) + '\n')
    print(open(f'item4_order_newton_{tol}.txt').read())


for suf in ['', '_tight']:
    if all(os.path.exists(f'runs/{n}{suf}/time.log') for n in
           [f'kink_k{k}_A' for k in range(9)] + [f'kink_k{k}_U9600' for k in range(9)] + [f'converge_j{j}' for j in range(6)]):
        clamp_and_convergence(suf)
