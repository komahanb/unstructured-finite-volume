"""Collect the audit of the two optimizations of the burn into audit/dirk4/, audit/bdfblend4/ and
audit/comparison/ (README of each). Every number is read from a log, a record or a CSV in these folders
or in the run directories they name, which are copied in.

audit_collect.py: run from sat_operational/ after audit_runs.sh and the two timing runs.
"""
import os, re, json, gzip, shutil, glob, csv
import numpy as np

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
os.chdir(HERE)
T_ORBIT = 5997.788
F_MAX = 0.005
E_S = 7408.50725136897          # energy_scale of the burn record of both optimizations
I_0 = 0.9911860727021756        # I_b, 02_flight_no_burn/baseline.json
FLOAT = r'[-+]?\d+\.\d+(?:[eE][-+]?\d+)?'
BOUNDS = ['F_b >= 0', 'F_b <= F_max', 't_s >= 0', 't_s + dt <= T', 'dt >= 100 s', 'dt <= 2000 s']
VARS = ['F_b', 't_s', 'dt']
CD_NAMES = ['thrust', 'start', 'duration']

RUNS = {
    'dirk4': dict(
        opt='10_opt_windows_dirk40_dirk5', full_log=None,
        march='A', halved='A2', label='DIRK(4) windows, 40 s coast, 5 s about the perigee',
        work_start='07_windows_dirk40_dirk5', work_opt='audit/comparison/runs/zA_on_A',
        imp_start='audit/dirk4/runs/impulse_at_start', imp_opt='audit/dirk4/runs/impulse_at_optimum',
        cd_start='12_cd', cd_opt='audit/dirk4/runs/cd_optimum', timing='audit/dirk4/runs/timing',
        z='zA'),
    'bdfblend4': dict(
        opt='10_opt_windows_bdfblend4_5', full_log=None,
        march='B', halved='B2', label='DIRK(4) start, then the blend of BDF(4) and BDF(5), 5 s',
        work_start='audit/bdfblend4/runs/work_at_start', work_opt='audit/comparison/runs/zB_on_B',
        imp_start='audit/bdfblend4/runs/impulse_at_start', imp_opt='audit/bdfblend4/runs/impulse_at_optimum',
        cd_start='audit/bdfblend4/runs/cd_start', cd_opt='audit/bdfblend4/runs/cd_optimum',
        timing='audit/bdfblend4/runs/timing', z='zB'),
}


def text(path):
    for p in (path, path + '.gz'):
        if os.path.exists(p):
            return (gzip.open(p, 'rt') if p.endswith('.gz') else open(p)).read()
    raise FileNotFoundError(path)


def records(run):
    return [json.loads(l) for l in text(f'{run}/satellite_dynamics.jsonl').splitlines()]


def setup(run):
    return dict(l.split(' = ', 1) for l in open(f'{run}/setup.txt').read().splitlines() if ' = ' in l)


def sensitivity(run):
    """W, I, and the derivatives (T, A) of the functional the run differentiates."""
    log = text(f'{run}/run.log')
    W, I = [float(x) for x in re.search(r'sensitivity: the work of the load\s+(\S+) J, the impulse\s+(\S+)', log).groups()]
    T = [float(x) for x in re.findall(FLOAT, re.search(r'^\s+expansion (.*)$', log, re.M).group(1))]
    A = [float(x) for x in re.findall(FLOAT, re.search(r'^\s+reverse (.*)$', log, re.M).group(1))]
    of = 'impulse' if "the impulse's derivatives" in log else 'work'
    instants, solves = [int(x) for x in re.search(r'march: (\d+) instants, (\d+) stage solves', log).groups()]
    return dict(W=W, I=I, T=T, A=A, of=of, instants=instants, stage_solves=solves)


def march_steps(s):
    """The steps of the windows, as march_of_the_study builds them: (n, t_n, h_n, family)."""
    rows = [r.split() for r in s['windows'].split(',')]
    depth = {'dirk': 1, 'bdf': None, 'bdf_blend': None}
    steps, start, blocks = [], 0.0, 1
    for k, (scheme, order, h, end) in enumerate(rows):
        end = float(s['duration']) if k == len(rows) - 1 else float(end)
        m = max(1, round((end - start) / float(h)))
        need = 1 if scheme == 'dirk' else int(order) + (1 if scheme == 'bdf_blend' else 0)
        for j in range(m):
            name = {'dirk': f'DIRK({order})', 'bdf': f'BDF({order})',
                    'bdf_blend': f'BDF({order})/BDF({int(order) + 1}) blend'}[scheme]
            if need > blocks:
                name = 'DIRK(4)'
            steps.append((len(steps) + 1, start + j * (end - start) / m, (end - start) / m, name))
            blocks += 1
        start = end
    return steps


def history(log):
    """Per burn iterate: J, c (7), s (3), residual, mu (7), from the design lines of the burn."""
    out, burn = {}, False
    for line in log.splitlines():
        m = re.match(r'design iterate (\d+)\s+J =\s*(\S+)\s+c =(.*)', line)
        if m:
            c = [float(x) for x in re.findall(FLOAT, m.group(3))]
            burn = len(c) == 7
            if burn:
                out[int(m.group(1))] = dict(J=float(m.group(2)), c=c)
            continue
        m = re.match(r'design iteration (\d+)\s+\|dJ/ds \+ A\^T mu\| =\s*(\S+).*?s =(.*?)mu =(.*)', line)
        if m and burn:
            k = int(m.group(1))
            out[k].update(residual=float(m.group(2)), s=[float(x) for x in re.findall(FLOAT, m.group(3))],
                          mu=[float(x) for x in re.findall(r'[-+]?\d\.\d+(?:E[-+]?\d+|[-+]\d+)', m.group(4))])
    return out


def evaluations(log):
    """The marches (each a forward and an adjoint solve) of the burn's design iteration: the 'took' lines
    after the trim's design iteration ended."""
    lines = log.splitlines()
    trim_end = next(i for i, l in enumerate(lines) if 'met the conditions of Karush' in l)
    return sum(1 for l in lines[trim_end + 1:] if 'the march with its expansions and its adjoint took' in l)


def plateau(C, name):
    steps = sorted([h for (n, h) in C if n == name], key=float)
    pairs = list(zip(steps, steps[1:]))
    return min(pairs, key=lambda p: abs(C[(name, p[0])] - C[(name, p[1])]))[0]


def central(prefix, z, key):
    """C of W ('W') or I ('I') along each variable at each step, from the runs prefix_<var>_<h>_{plus,minus}."""
    C, step = {}, {}
    for plus in glob.glob(f'{prefix}_*_plus'):
        name, h = plus[len(prefix) + 1:-5].rsplit('_', 1)
        minus = plus[:-4] + 'minus'
        if not os.path.exists(f'{minus}/time.log'):
            continue
        d = float(h) * (z[0] if name == 'thrust' else 100.0)
        C[(name, h)] = (sensitivity(plus)[key] - sensitivity(minus)[key]) / (2 * d)
        step[(name, h)] = d
    return C, step


def feasible(W):
    # g_E <= 0, or on its bound to within 1e-8 J, below the design iteration's tolerance on the law
    return 'yes' if W >= 0 else ('yes, on the bound' if W > -1e-8 else 'NO')


def rel_or_abs(a, b):
    # relative difference, or the absolute one marked 'abs' where the reference is zero
    return f'{abs(a - b) / abs(b):.3e}' if b != 0 else f'abs {abs(a - b):.3e}'


def write_csv(path, header, rows):
    with open(path, 'w', newline='') as f:
        w = csv.writer(f)
        w.writerow(header)
        w.writerows(rows)


def burn_of(run):
    return next(r for r in records(run) if r['record'] == 'burn')


summary = {}
for key, R in RUNS.items():
    out = f'audit/{key}'
    os.makedirs(f'{out}/config', exist_ok=True)
    for f in ['setup.txt', 'provenance.txt', 'time.log', 'run.log.gz', 'satellite_dynamics.jsonl.gz']:
        shutil.copy(f"{R['opt']}/{f}", f'{out}/config/{f}')
    if R['full_log']:
        shutil.copy(R['full_log'], f'{out}/config/run_full.log.gz')
    s = setup(R['opt'])
    log = text(R['full_log'][:-3]) if R['full_log'] else text(f"{R['opt']}/run.log")

    # item 1
    steps = march_steps(s)
    write_csv(f'{out}/item1_march.csv', ['step', 't_n_s', 'h_n_s', 'family'],
              [(n, f'{t:.6f}', f'{h:.6f}', name) for n, t, h, name in steps])
    families = {}
    for _, _, h, name in steps:
        families.setdefault(name, []).append(h)
    item1 = dict(instants=len(steps) + 1, steps=len(steps),
                 families={k: dict(steps=len(v), h_min=min(v), h_max=max(v)) for k, v in families.items()},
                 first_non_dirk_step=next((n for n, _, _, nm in steps if not nm.startswith('DIRK')), None),
                 last_start_step_ends_at=next((t + h for n, t, h, nm in reversed(steps[:20]) if nm == 'DIRK(4)'
                                               and not s['windows'].startswith('dirk')), None))

    # item 2
    hist = history(log)
    rows = []
    for k in sorted(hist):
        h = hist[k]
        active = [BOUNDS[i] for i in range(6) if h['mu'][1 + i] > 0 or abs(h['c'][1 + i]) < 1e-10]
        rows.append([k, *[f'{x:.12e}' for x in h['s']], f"{h['J']:.12e}", f"{h['c'][0]:.6e}",
                     f"{h['residual']:.4e}", ' + '.join(active) or 'none', f"{h['mu'][0]:.10e}",
                     *[f'{x:.4e}' for x in h['mu'][1:]]])
    write_csv(f'{out}/item2_history.csv',
              ['iterate', 'F_b/F_max', 't_s/T', 'dt/T', 'I/I_0', 'g_E', 'stationarity_residual',
               'active_bounds', 'mu_E', *[f'mu[{b}]' for b in BOUNDS]], rows)
    b = burn_of(R['opt'])
    final = hist[max(hist)]
    end_line = [l for l in log.splitlines() if 'met the conditions of Karush' in l or 'most iterates, ' in l][-1]
    item2 = dict(iterations=max(hist), function_evaluations=evaluations(log), gradient_evaluations=evaluations(log),
                 termination=end_line.strip(), mu_E=b['mu_energy'], mu_bounds=dict(zip(BOUNDS, b['mu_bounds'])),
                 stationarity_residual=final['residual'], final_design=b['burn'], impulse=b['impulse'],
                 W_nc=b['work'], g_E=-b['work'] / E_S)
    json.dump(item2, open(f'{out}/item2_totals.json', 'w'), indent=1)

    # item 3
    rows = []
    z_start = [float(x) for x in setup(R['work_start'])['burn'].split()]
    z_opt = b['burn']
    for where, z, wrun, irun, cd in [('start', z_start, R['work_start'], R['imp_start'], R['cd_start']),
                                     ('optimum', z_opt, R['work_opt'], R['imp_opt'], R['cd_opt'])]:
        for functional, run, ckey in [('W_nc', wrun, 'W'), ('I', irun, 'I')]:
            sens = sensitivity(run)
            assert sens['of'] == ('work' if functional == 'W_nc' else 'impulse'), run
            C, step = central(cd, z, ckey)
            for k, name in enumerate(CD_NAMES):
                h = plateau(C, name)
                exact = [z[2] / 2, 0.0, z[0] / 2][k] if functional == 'I' else ''
                for hh in sorted([x for (n, x) in C if n == name], key=float):
                    rows.append([where, functional, VARS[k], f'{sens["T"][k]:.12e}', f'{sens["A"][k]:.12e}',
                                 f'{C[(name, hh)]:.12e}', hh, f'{step[(name, hh)]:.3e}',
                                 rel_or_abs(sens["A"][k], sens["T"][k]), rel_or_abs(sens["A"][k], C[(name, hh)]),
                                 'yes' if hh == h else '', exact, run, f'{cd}_{name}_{hh}_plus|minus'])
    write_csv(f'{out}/item3_gradients.csv',
              ['design', 'functional', 'variable', 'T', 'A', 'C', 'relative_step', 'step', '|A-T|/|T|',
               '|A-C|/|C|', 'plateau_step', 'exact_pulse_dI', 'run_of_T_and_A', 'runs_of_C'], rows)

    # item 4
    rows = []
    for m in [R['march'], R['halved']]:
        run = f"audit/comparison/runs/{R['z']}_on_{m}"
        sens = sensitivity(run)
        rows.append([m, setup(run)['windows'], sens['instants'], f"{sens['W']:.9e}", f"{sens['I']:.12e}",
                     f"{-sens['W'] / E_S:.6e}", feasible(sens['W']), run])
    write_csv(f'{out}/item4_halved.csv', ['march', 'windows', 'instants', 'W_nc_J', 'I_N_s', 'g_E', 'g_E<=0', 'run'],
              rows)

    # item 5
    base = [r for r in records('04_flight_baseline') if r['record'] == 'instant']
    opt = [r for r in records(R['opt']) if r['record'] == 'instant']
    zb = [float(x) for x in setup('04_flight_baseline')['burn'].split()]

    def f_of(t, z):
        return z[0] * np.sin(np.pi * np.clip((t - z[1]) / z[2], 0, 1)) ** 2
    rows = []
    for rb, ro in zip(base, opt):
        assert abs(rb['t'] - ro['t']) < 1e-9
        rows.append([f"{rb['t']:.6f}", f"{rb['energy'] - base[0]['energy']:.6f}", f"{rb['power']:.6f}",
                     f"{1e3 * f_of(rb['t'], zb):.9f}", f"{rb['altitude'] / 1e3:.6f}",
                     f"{ro['energy'] - opt[0]['energy']:.6f}", f"{ro['power']:.6f}",
                     f"{1e3 * f_of(ro['t'], z_opt):.9f}", f"{ro['altitude'] / 1e3:.6f}"])
    write_csv(f'{out}/item5_physics.csv',
              ['t_s', 'baseline_E_minus_E0_J', 'baseline_P_W', 'baseline_f_mN', 'baseline_altitude_km',
               'optimum_E_minus_E0_J', 'optimum_P_W', 'optimum_f_mN', 'optimum_altitude_km'], rows)
    tp = json.load(open('02_flight_no_burn/baseline.json'))['t_p']
    write_csv(f'{out}/item5_events.csv', ['event', 't_s', 'source'],
              [['perigee (least altitude, no-burn flight)', f'{tp:.6f}', '02_flight_no_burn/baseline.json'],
               ['baseline burn start', f'{zb[1]:.6f}', '04_flight_baseline/setup.txt'],
               ['baseline burn end', f'{zb[1] + zb[2]:.6f}', '04_flight_baseline/setup.txt'],
               ['optimal burn start', f'{z_opt[1]:.6f}', f"{R['opt']} burn record"],
               ['optimal burn end', f'{z_opt[1] + z_opt[2]:.6f}', f"{R['opt']} burn record"]])

    # item 6
    timing = json.load(open(f"{R['timing']}/timing.json"))
    shutil.copy(f"{R['timing']}/timing.json", f'{out}/item6_cost.json')
    summary[key] = dict(item1=item1, item2=item2, timing=timing, z=z_opt, label=R['label'],
                        instants=item1['instants'], stage_solves=sensitivity(R['work_opt'])['stage_solves'],
                        opt_seconds=float(re.search(r'([\d.]+) s', open(f"{R['opt']}/time.log").read()).group(1)))
    json.dump(dict(item1=item1), open(f'{out}/item1_summary.json', 'w'), indent=1)

# item 7
os.makedirs('audit/comparison', exist_ok=True)
a, b = summary['dirk4'], summary['bdfblend4']


def rel(x, y):
    return abs(x - y) / max(abs(x), abs(y)) if max(abs(x), abs(y)) > 0 else 0.0


rows = []
za, zb = a['z'], b['z']
for name, x, y in [('F_b/F_max', za[0] / F_MAX, zb[0] / F_MAX), ('t_s/T', za[1] / T_ORBIT, zb[1] / T_ORBIT),
                   ('dt/T', za[2] / T_ORBIT, zb[2] / T_ORBIT), ('t_s (s)', za[1], zb[1]), ('dt (s)', za[2], zb[2]),
                   ('I/I_0', a['item2']['impulse'] / I_0, b['item2']['impulse'] / I_0),
                   ('g_E', a['item2']['g_E'], b['item2']['g_E']), ('mu_E', a['item2']['mu_E'], b['item2']['mu_E'])] + \
        [(f'mu[{k}]', a['item2']['mu_bounds'][k], b['item2']['mu_bounds'][k]) for k in BOUNDS]:
    rows.append([name, f'{x:.12e}', f'{y:.12e}', f'{x - y:.3e}', f'{rel(x, y):.3e}'])
write_csv('audit/comparison/item7_designs.csv', ['quantity', 'dirk4', 'bdfblend4', 'difference', 'relative_difference'],
          rows)
rows = []
for k, v in [('dirk4', a), ('bdfblend4', b)]:
    t = v['timing']
    per_iteration = v['opt_seconds'] / v['item2']['iterations']
    rows.append([k, v['instants'], v['stage_solves'], t['forward_linear_solves'], t['forward_factorisations'],
                 t['adjoint_linear_solves'], f"{t['forward_seconds']:.3f}", f"{t['adjoint_seconds']:.3f}",
                 v['item2']['iterations'], v['item2']['function_evaluations'], f"{v['opt_seconds']:.1f}",
                 f'{per_iteration:.2f}',
                 f"{(t['forward_seconds'] + t['adjoint_seconds']) * v['item2']['function_evaluations'] / v['item2']['iterations']:.2f}"])
write_csv('audit/comparison/item7_cost.csv',
          ['run', 'instants', 'stage_solves', 'linear_solves_per_forward', 'factorisations_per_forward',
           'linear_solves_per_adjoint', 'forward_s_alone', 'adjoint_s_alone', 'iterations', 'evaluations',
           'optimization_wall_s_cores_shared', 'wall_s_per_iteration_cores_shared',
           'forward_plus_adjoint_s_per_iteration_alone'], rows)
rows = []
for z in ['zA', 'zB']:
    for m in ['A', 'A2', 'B', 'B2', 'U2400', 'U4800', 'U9600']:
        sens = sensitivity(f'audit/comparison/runs/{z}_on_{m}')
        st = setup(f'audit/comparison/runs/{z}_on_{m}')
        march = st['windows'] if st['march_placement'] == 'windows' else f"uniform {st['scheme']}({st['order']}), {st['steps']} steps"
        rows.append([{'zA': 'dirk4 optimum', 'zB': 'bdfblend4 optimum'}[z], m, march,
                     f"{sens['W']:.9e}", f"{sens['I']:.12e}", f"{-sens['W'] / E_S:.6e}",
                     feasible(sens['W']), f'audit/comparison/runs/{z}_on_{m}'])
write_csv('audit/comparison/item7_cross.csv', ['design', 'march', 'windows', 'W_nc_J', 'I_N_s', 'g_E', 'g_E<=0', 'run'],
          rows)
# item 8: the energy constraint under refinement; E_gain = 0 (energy_gain of both optimizations)
W_D = json.load(open('02_flight_no_burn/baseline.json'))['W_D']
rows = []
for z, key in [('zA', 'dirk4'), ('zB', 'bdfblend4')]:
    reference = sensitivity(f'audit/comparison/runs/{z}_on_U9600')['W']
    run_m, half_m = RUNS[key]['march'], RUNS[key]['halved']
    W_run = sensitivity(f'audit/comparison/runs/{z}_on_{run_m}')['W']
    W_half = sensitivity(f'audit/comparison/runs/{z}_on_{half_m}')['W']
    estimate = W_run - reference
    uniform = [sensitivity(f'audit/comparison/runs/{z}_on_U{n}')['W'] for n in (2400, 4800, 9600)]
    spread = max(uniform) - min(uniform)
    for m in [run_m, half_m, 'U2400', 'U4800', 'U9600']:
        W = sensitivity(f'audit/comparison/runs/{z}_on_{m}')['W']
        rows.append([key, m, f'{W:.6e}', f'{W / E_S:.3e}', f'{W / abs(W_D):.3e}', f'{-W / E_S:.3e}',
                     feasible(W), f'{W - reference:.4e}',
                     f'{estimate:.4e}', f'{spread:.2e}', f'audit/comparison/runs/{z}_on_{m}'])
write_csv('audit/comparison/item8_energy_constraint.csv',
          ['optimum', 'march', 'W_nc_minus_E_gain_J', 'relative_to_E_s', 'relative_to_drag_loss_W_D', 'g_E',
           'feasible', 'difference_from_U9600_J', 'estimate_of_run_grid_error_J_run_grid_minus_U9600',
           'spread_of_uniform_2400_4800_9600_J', 'run'], rows)
json.dump(summary, open('audit/comparison/summary.json', 'w'), indent=1, default=float)
print(json.dumps({k: dict(item1=v['item1'], item2={x: v['item2'][x] for x in ['iterations', 'function_evaluations',
                                                                              'mu_E', 'stationarity_residual']},
                          timing=v['timing']) for k, v in summary.items()}, indent=1, default=float))
for f in ['audit/comparison/item7_designs.csv', 'audit/comparison/item7_cost.csv', 'audit/comparison/item7_cross.csv',
          'audit/dirk4/item4_halved.csv', 'audit/bdfblend4/item4_halved.csv', 'audit/comparison/item8_energy_constraint.csv']:
    print('==', f)
    print(open(f).read())
