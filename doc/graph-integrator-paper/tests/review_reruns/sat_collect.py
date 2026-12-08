"""R2, R3, R4, R6 and the times of Table 12, every number read from a run's log or records (sat_runs.sh).

sat_collect.py: writes beside it
  r0_reconcile.csv      the baseline on D against runs_a4/base_D of binary b47b8885
  r2_timing_derivative.csv   dW_nc/dt_s on D at the baseline: central differences at steps 1e-6 to 1e1 s against the
                        adjoint, and the decomposition of the adjoint's derivative
  r3_feasible_baseline.csv   the thrust at the baseline timing at which W_nc = 0 on U9600, its impulse, and the saving
                        of the optimum of R6 against it
  r4_energy_closure.csv the torquers' work and E(T) - E(0) - W with and without it, at the baseline and the optimum
  r6_optimum.csv        the column of Table 14 for variable-step DIRK(4) on fixed instants at Newton's tolerance 1e-14
  fig24_baseline_instants.csv, fig24_optimum_instants.csv   every instant: place, thrust, energy less its initial value
  table12_times.csv     each march of Table 12 at the baseline, run one at a time: W_nc, its error, the wall and the
                        processor time of the whole run (setup, trim, march, expansions, adjoint), the energy's closure
and prints them. Every run is asserted to be at Newton's tolerance 1e-14 on the binary of MD5.
"""
import os, re, gzip, csv, json, math, shutil

HERE = os.path.dirname(os.path.abspath(__file__))
os.chdir(HERE)
MD5 = 'f0f783d9238274216dd075ee99a027c3'          # sat_operational_full_logs/bin/review/satellite_dynamics
T_ORBIT = 5997.788
T_CURRENT = 2927.578                              # the start of Table 14's variable-step DIRK(4) column
T_PERIGEE = 2995.56                               # the perigee without a burn, the reference of Table 14's centre


def text(run):
    for p in (f'{run}/run.log', f'{run}/run.log.gz'):
        if os.path.exists(p):
            return (gzip.open(p, 'rt') if p.endswith('.gz') else open(p)).read()
    raise FileNotFoundError(run)


def records(run, kind):
    p = f'{run}/satellite_dynamics.jsonl'
    f = gzip.open(p + '.gz', 'rt') if os.path.exists(p + '.gz') else open(p)
    return [r for r in map(json.loads, f) if r.get('record') == kind]


def setup(run):
    return dict(l.split(' = ', 1) for l in open(f'{run}/setup.txt').read().splitlines() if ' = ' in l)


def checked(run, md5=MD5):
    assert setup(run)['newton_tolerance'] == '1e-14', run
    assert f'md5 {md5}' in open(f'{run}/provenance.txt').read(), run
    assert open(f'{run}/time.log').read().startswith('exit 0'), run
    return run


def last(pattern, log):
    """the last match: a log holds a trim march's block before the study's"""
    m = list(re.finditer(pattern, log))
    assert m, pattern
    return m[-1]


def number(log, pattern, k=1):
    return float(last(pattern, log).group(k))


def read(run, md5=MD5):
    log = text(checked(run, md5))
    out = dict(log=log, seconds=float(re.search(r'([\d.]+) s', open(f'{run}/time.log').read()).group(1)))
    out['W_T'], out['W_D'] = [float(x) for x in last(
        r'march: the work of the thrust\s+(\S+) J, of the rest of the supply \(drag, torquers, motors\)\s+(\S+) J', log).groups()]
    out['instants'] = int(last(r'march: (\d+) instants', log).group(1))
    if md5 == MD5:
        out['fea'] = number(log, r'march: int f e\.a dt\s+(\S+)')
        out['fdev'] = number(log, r'march: int f \(de/dt\)\.v dt\s+(\S+)')
        out['W_C'] = number(log, r"march: the torquers' work, int M_C \. omega dt\s+(\S+)")
        out['E0'], out['ET'] = [float(x) for x in last(r'march: the energy at the first and the last instant\s+(\S+)\s+(\S+)',
                                                       log).groups()]
        out['closure'], out['closure_less_C'] = [float(x) for x in last(
            r"march: E\(T\) - E\(0\) - W\s+(\S+) J, with W less the torquers' work\s+(\S+)", log).groups()]
        block = log[last(r'burn instant: t ', log).start():]
        out['rows'] = [[float(x) for x in l.split()[2:]] for l in block.splitlines()
                       if l.startswith('burn instant: ') and not l.startswith('burn instant: t ')]
    s = records(run, 'sensitivity')
    if s:
        out.update(W=s[-1]['work'], I=s[-1]['impulse'], burn=s[-1]['burn'], reverse=s[-1]['work_reverse'],
                   expansion=s[-1]['work_expansion'])
    b = records(run, 'burn')
    if b:
        out['study'] = b[-1]
    return out


def write(name, header, rows):
    with open(name, 'w', newline='') as f:
        w = csv.writer(f)
        w.writerow(header)
        w.writerows(rows)
    print('==', name)
    print(open(name).read())


def perigee(rows):
    """the least r over the burn instants, refined by the parabola through it and its two neighbours"""
    k = min(range(1, len(rows) - 1), key=lambda i: rows[i][2])
    ts, rs = [rows[i][0] for i in (k - 1, k, k + 1)], [rows[i][2] for i in (k - 1, k, k + 1)]
    d1, d2 = (rs[1] - rs[0]) / (ts[1] - ts[0]), (rs[2] - rs[1]) / (ts[2] - ts[1])
    return 0.5 * (ts[0] + ts[1]) - d1 / (2.0 * (d2 - d1) / (ts[2] - ts[0]))


# the reconciliation
a, o = read('r0/base_D'), read('../sat_operational/burn_aligned/runs_a4/base_D', 'b47b888595eb47c9f968c592adcc12b4')
write('r0_reconcile.csv', ['quantity', 'this binary', 'binary b47b8885 (runs_a4/base_D)', 'difference'],
      [[q, repr(a[q]), repr(o[q]), f'{a[q] - o[q]:.3e}'] for q in ('W', 'W_T', 'W_D', 'I')])

# R2: central differences in t_s on D, and the decomposition of the adjoint's derivative
base = a
adjoint, expansion = base['reverse'][1], base['expansion'][1]
rows = []
for h in ['1e-6', '1e-5', '1e-4', '1e-3', '1e-2', '1e-1', '1e0', '1e1']:
    p, m = read(f'r2/cd_start_{h}_plus'), read(f'r2/cd_start_{h}_minus')
    cd = (p['W'] - m['W']) / (p['burn'][1] - m['burn'][1])
    rows.append([h, repr(p['burn'][1] - m['burn'][1]), repr(p['W']), repr(m['W']), repr(cd), repr(adjoint),
                 f'{cd - adjoint:.4e}', f'{abs(cd - adjoint) / abs(adjoint):.4e}', f'r2/cd_start_{h}_plus, _minus'])
direct_a, direct_e = base['fea'], base['fdev']
rows.append([])
rows.append(['decomposition of dW_nc/dt_s by the adjoint', '', '', '', repr(adjoint), '', '', '', 'r0/base_D'])
rows.append(['  by the expansion (tangent)', '', '', '', repr(expansion), '', '', '', 'r0/base_D'])
rows.append(['  int f e.a dt (the pulse moved along the fixed trajectory: the acceleration)', '', '', '', repr(direct_a),
             '', '', '', 'r0/base_D'])
rows.append(['  int f (de/dt).v dt (the pulse moved along the fixed trajectory: the turning axis)', '', '', '',
             repr(direct_e), '', '', '', 'r0/base_D'])
rows.append(['  response: the change of the trajectory and the attitude, the adjoint less the two', '', '', '',
             repr(adjoint - direct_a - direct_e), '', '', '', 'r0/base_D'])
write('r2_timing_derivative.csv', ['step_s', '2h_s', 'W_plus_J', 'W_minus_J', 'central_difference_J_per_s',
                                   'adjoint_J_per_s', 'difference', 'relative_difference', 'runs'], rows)

# R6: the optimum of variable-step DIRK(4) on fixed instants
opt = read('r6/opt')
st = opt['study']
lines = opt['log'].splitlines()
term = [l for l in lines if 'met the conditions of Karush' in l or 'most iterates, ' in l][-1]
iterations = int(re.search(r'iterate (\d+)', term).group(1)) if 'iterate' in term else ''
stationarity = float(re.search(r'\|dJ/ds \+ A\^T mu\| is\s+(\S+)', term).group(1))
tp = perigee(opt['rows'])
ou = read('r6/opt_U9600')
old = [r for r in map(json.loads, gzip.open('../sat_operational/10_opt_windows_dirk40_dirk5/satellite_dynamics.jsonl.gz', 'rt'))
       if r.get('record') == 'burn'][-1]
old_iter = re.search(r'iterate (\d+)', [l for l in gzip.open('../sat_operational/10_opt_windows_dirk40_dirk5/run.log.gz', 'rt')
                                        if 'met the conditions of Karush' in l][-1]).group(1)
rows = [['F_b (N)', repr(st['burn'][0]), repr(old['burn'][0])],
        ['t_s (s)', repr(st['burn'][1]), repr(old['burn'][1])],
        ['dt (s)', repr(st['burn'][2]), repr(old['burn'][2])],
        ['t_s against the current 2927.578 s (s)', f"{st['burn'][1] - T_CURRENT:+.4e}", f"{old['burn'][1] - T_CURRENT:+.4e}"],
        ['the burn centre t_s + dt/2 (s)', repr(st['middle']), repr(old['middle'])],
        ['the burn centre after the perigee without a burn, t_p = 2995.56 s (Table 14) (s)',
         f"{st['middle'] - T_PERIGEE:+.4f}", f"{old['middle'] - T_PERIGEE:+.4f}"],
        ['the perigee on the march of the optimum (s)', repr(tp), ''],
        ['the burn centre after that perigee (s)', f"{st['middle'] - tp:+.4f}", f"{old['middle'] - tp:+.4f}"],
        ['impulse I (N s)', repr(st['impulse']), repr(old['impulse'])],
        ['mu_E', repr(st['mu_energy']), repr(old['mu_energy'])],
        ['multiplier of F_b <= F_max', repr(st['mu_bounds'][1]), repr(old['mu_bounds'][1])],
        ['W_nc on this march (J)', repr(st['work']), repr(old['work'])],
        ['W_nc on U9600 (J)', repr(ou['W']), '+8.6e-3 (Table 14)'],
        ['iterations', iterations, old_iter],
        ['stationarity residual |grad_s J + A^T mu|_2', f'{stationarity:.3e}', '3.003e-10'],
        ['ended', st['ended'], old['ended']]]
write('r6_optimum.csv', ['quantity', 'Newton tolerance 1e-14 (r6/opt)', 'the paper (10_opt_windows_dirk40_dirk5, 1e-12)'],
      rows)
# study_instants.csv is written by the march of the study: its pulse must be the design returned
for run, burn in (('r6/opt', st['burn']), ('r6/base_windows', read('r6/base_windows')['burn'])):
    inst = list(csv.DictReader(open(f'{run}/study_instants.csv')))
    for x in inst:
        t, f = float(x['t_s']), float(x['thrust_N'])
        phase = min(max((t - burn[1]) / burn[2], 0.0), 1.0)
        assert abs(f - burn[0] * math.sin(math.pi * phase) ** 2) < 1e-12 * burn[0], (run, t, f)
shutil.copy('r6/opt/study_instants.csv', 'fig24_optimum_instants.csv')
shutil.copy('r6/base_windows/study_instants.csv', 'fig24_baseline_instants.csv')

# R3: the feasible baseline on U9600
b0, b1 = read('r3/base_U9600'), read('r3/F1_U9600')
F_max = float(setup('r3/base_U9600')['thrust_limit'])
rows = [['baseline: F_b (N)', repr(b0['burn'][0]), 'r3/base_U9600'],
        ['baseline: W_nc on U9600 (J)', repr(b0['W']), 'r3/base_U9600'],
        ['baseline: dW_nc/dF_b by the adjoint (J/N)', repr(b0['reverse'][0]), 'r3/base_U9600'],
        ['baseline: impulse I_b (N s)', repr(b0['I']), 'r3/base_U9600'],
        ['F_b at W_nc = E_gain = 0, one Newton step (N)', repr(b1['burn'][0]), 'r3/F1_U9600'],
        ['  W_nc there (J)', repr(b1['W']), 'r3/F1_U9600'],
        ['  F_b / F_max', repr(b1['burn'][0] / F_max), 'r3/F1_U9600'],
        ['  its impulse (N s)', repr(b1['I']), 'r3/F1_U9600'],
        ['optimum of R6: impulse (N s)', repr(st['impulse']), 'r6/opt'],
        ['optimum of R6: W_nc on U9600 (J)', repr(ou['W']), 'r6/opt_U9600'],
        ['impulse saving of the optimum against the feasible baseline (N s)', repr(b1['I'] - st['impulse']), ''],
        ['  relative to the feasible baseline', f"{(b1['I'] - st['impulse']) / b1['I']:.4e}", '']]
write('r3_feasible_baseline.csv', ['quantity', 'value', 'run'], rows)

# R4: the torquers' work and the closure of the energy
rows = []
for name, r in (('baseline', b0), ('optimum of R6', ou)):
    rows.append([name, repr(r['W']), repr(r['W_C']), repr(r['ET'] - r['E0']), repr(r['closure']), repr(r['closure_less_C']),
                 'r3/base_U9600' if name == 'baseline' else 'r6/opt_U9600'])
write('r4_energy_closure.csv', ['design (U9600)', 'W_nc_J', 'int_M_C_omega_dt_J', 'E_T_minus_E_0_J', 'E_T_minus_E_0_minus_W_J',
                                'E_T_minus_E_0_minus_(W_less_torquers)_J', 'run'], rows)

# Table 12: one at a time
if os.path.isdir('t12'):
    rows, ref = [], read('t12/uniform_9600')['W']
    for name in ['uniform_600', 'uniform_1200', 'uniform_2400', 'uniform_4800', 'uniform_9600', 'windows_dirk40_dirk5',
                 'windows_bdfblend4_5', 'burn_aligned_D', 'burn_aligned_B']:
        r = read(f't12/{name}')
        cpu = re.search(r'user ([\d.]+) s, system ([\d.]+) s', open(f't12/{name}/cpu.log').read())
        rows.append([name, r['instants'], repr(r['W']), f"{r['W'] - ref:.4e}" if name != 'uniform_9600' else 'reference',
                     f"{r['seconds']:.2f}", f'{float(cpu.group(1)) + float(cpu.group(2)):.2f}', repr(r['closure']),
                     f't12/{name}'])
    write('table12_times.csv', ['march', 'instants', 'W_nc_J', 'error_W_minus_W_U9600_J', 'wall_s_whole_run',
                                'cpu_s_whole_run', 'E_T_minus_E_0_minus_W_J', 'run'], rows)
