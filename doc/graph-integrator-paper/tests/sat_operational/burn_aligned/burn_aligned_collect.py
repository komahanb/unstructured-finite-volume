"""The tables of the burn-aligned march (README.md), every number read from a run's log or records.

burn_aligned_collect.py: run after the stages baseline, optima and timing of burn_aligned_runs.sh. Writes beside it
  c7_shift.csv, c7_shift_summary.csv     the shift test, t_s + k h/8, dt fixed, against U9600 at the same shift
  c8_convergence.csv                      the counts of D times 2^j, W_nc and the observed order
  c9_derivatives.csv                      dW_nc/dz and dI/dz: tangent (T), adjoint (A), central differences (C)
  c10_references.csv                      each design on its own march, on D x 16 and on U9600
  d11_history_{D,B}.csv, d11_totals.json  the design iterations, their KKT conditions and multipliers, the cost
and prints them. Every run read is asserted to be at Newton's tolerance 1e-14 on the binary of MD5.
"""
import os, re, gzip, csv, json, math

HERE = os.path.dirname(os.path.abspath(__file__))
os.chdir(HERE)
MD5 = '95c290b99b4fe89c2e5c587b2e3b9714'          # satellite_dynamics_burn_aligned_24ec0d9
MD5_FOLLOWUP2 = '7a1f7db4b1757b7c7b77420bc4dd6871'
MD5_INDEX_ONE = 'a3383f54568eec90487269a73d5f19a8'  # satellite_dynamics_norm_law: library d46712f, efa9ea6
FLOAT = r'[-+]?\d+\.\d+(?:[eE][-+]?\d+)?'
T_ORBIT = 5997.788
F_MAX = 0.005
BOUNDS = ['F_b >= 0', 'F_b <= F_max', 't_s >= t_a', 't_s + dt <= t_b', 'dt >= 100 s', 'dt <= 2000 s']
VARS = ['F_b', 't_s', 'dt']
CD_NAMES = ['thrust', 'start', 'duration']
MARCHES = {'D': 'burn-aligned DIRK(4), windows 60/80/79/80/60 steps',
           'B': 'burn-aligned DIRK(4) start, then the BDF(4)/BDF(5) blend, windows 479/80/79/80/480 steps',
           'D16': 'burn-aligned DIRK(4), windows 960/1280/1264/1280/960 steps',
           'U9600': 'uniform DIRK(4), 9600 steps'}


def text(run):
    for p in (f'{run}/run.log', f'{run}/run.log.gz'):
        if os.path.exists(p):
            return (gzip.open(p, 'rt') if p.endswith('.gz') else open(p)).read()
    raise FileNotFoundError(run)


def setup(run):
    return dict(l.split(' = ', 1) for l in open(f'{run}/setup.txt').read().splitlines() if ' = ' in l)


def checked(run, md5=MD5):
    assert setup(run)['newton_tolerance'] == '1e-14', run
    assert f'md5 {md5}' in open(f'{run}/provenance.txt').read(), run
    assert open(f'{run}/time.log').read().startswith('exit 0'), run
    return run


def sensitivity(run, md5=MD5):
    log = text(checked(run, md5))
    W, I = [float(x) for x in re.search(r'sensitivity: the work of the load\s+(\S+) J, the impulse\s+(\S+)', log).groups()]
    T = [float(x) for x in re.findall(FLOAT, re.search(r'^\s+expansion (.*)$', log, re.M).group(1))]
    A = [float(x) for x in re.findall(FLOAT, re.search(r'^\s+reverse (.*)$', log, re.M).group(1))]
    of = 'impulse' if "the impulse's derivatives" in log else 'work'
    instants, solves = [int(x) for x in re.search(r'march: (\d+) instants, (\d+) stage solves', log).groups()]
    return dict(W=W, I=I, T=T, A=A, of=of, instants=instants, stage_solves=solves,
                seconds=float(re.search(r'([\d.]+) s', open(f'{run}/time.log').read()).group(1)))


def burn_of(run):
    lines = (gzip.open(f'{run}/satellite_dynamics.jsonl.gz', 'rt') if os.path.exists(f'{run}/satellite_dynamics.jsonl.gz')
             else open(f'{run}/satellite_dynamics.jsonl')).read().splitlines()
    return [r for r in map(json.loads, lines) if r.get('record') == 'burn'][-1]


def burn_in(run):
    return [float(x) for x in setup(run)['burn'].split()]


def write(name, header, rows):
    with open(name, 'w', newline='') as f:
        w = csv.writer(f)
        w.writerow(header)
        w.writerows(rows)
    print('==', name)
    print(open(name).read())


def rel_or_abs(a, b):
    return f'{abs(a - b) / abs(b):.3e}' if b != 0 else f'abs {abs(a - b):.3e}'


def feasible(W):
    return 'yes' if W >= 0 else ('yes, on the bound' if W > -1e-8 else 'NO')


# C.7 the shift test: the burns of the second follow-up, t_s + k 0.625 s, dt fixed; the reference U9600 is the
# second follow-up's at the same shift, and at k = 0 the same reference on this binary as well
ref_new = sensitivity('runs/ref_base_U9600')
ref_old = sensitivity('../followup2/runs/shift_k0_U9600', MD5_FOLLOWUP2)
rows, d = [], []
for k in range(9):
    run = 'runs/work_base_D' if k == 0 else f'runs/shift_k{k}_D'
    ref = f'../followup2/runs/shift_k{k}_U9600'
    r, q = sensitivity(run), sensitivity(ref, MD5_FOLLOWUP2)
    assert abs(burn_in(run)[1] - burn_in(ref)[1]) < 1e-9 and burn_in(run)[2] == burn_in(ref)[2], run
    d.append(r['W'] - q['W'])
    rows.append([k, f'{k * 5.0 / 8:.3f}', f'{burn_in(run)[1]:.6f}', f"{r['W']:.12e}", f"{q['W']:.12e}",
                 f"{r['W'] - q['W']:.4e}", run, ref])
write('c7_shift.csv', ['k', 'shift_s', 't_s', 'W_nc_D_J', 'W_nc_U9600_J', 'W_nc_D_minus_U9600_J', 'run', 'reference'],
      rows)
a = [abs(x) for x in d]
followup2 = {r[0]: r for r in csv.reader(open('../followup2/item2_shift_summary.csv'))}
summary = [[MARCHES['D'], f'{sum(a) / 9:.4e}', f'{max(a):.4e}', a.index(max(a)), 'this binary']]
for m in ['variable-step DIRK(4), 40 s / 5 s / 40 s', 'uniform DIRK(4), 1200 steps', 'uniform DIRK(4), 2400 steps']:
    summary.append([m, *followup2[m][1:4], '../followup2/item2_shift_summary.csv'])
summary.append(['U9600 at the baseline on this binary minus on the second follow-up\'s', '',
                f"{ref_new['W'] - ref_old['W']:.4e}", '', 'runs/ref_base_U9600, ../followup2/runs/shift_k0_U9600'])
write('c7_shift_summary.csv', ['march', 'mean_abs_W_nc_minus_W_ref_J', 'largest_abs_W_nc_minus_W_ref_J',
                               'k_of_largest', 'source'], summary)

# C.8 convergence: the counts of D times 2^j; successive differences and the observed order
runs = ['runs/work_base_D'] + [f'runs/converge_j{j}_D' for j in range(1, 5)]
S = [sensitivity(r) for r in runs]
W = [s['W'] for s in S]
diff = [W[j] - W[j + 1] for j in range(4)]
rows = []
for j in range(5):
    order = (f'{math.log2(abs(diff[j - 1] / diff[j])):.3f}' if 1 <= j <= 3 else '')
    rows.append([j, 2 ** j, S[j]['instants'], S[j]['stage_solves'], f'{W[j]:.12e}',
                 f'{diff[j]:.4e}' if j < 4 else '', order, f"{W[j] - ref_new['W']:.4e}", f"{S[j]['seconds']:.1f}",
                 runs[j]])
write('c8_convergence.csv', ['j', 'count_factor', 'instants', 'stage_solves', 'W_nc_J', 'W_j_minus_W_j+1_J',
                             'observed_order_log2(d_j-1/d_j)', 'W_nc_minus_W_U9600_J', 'seconds', 'run'], rows)

# C.8 by term: the thrust's work and the rest of the supply (the drag; the torquers' trim torques are below
# 1.2e-6 N m), on D, on the coast-only flight (a thrust of 1e-15 N) and on the coast-only flight without the
# reaction wheels, one rigid body
rows = []
flights = [('D, the baseline burn', None, 'converge'), ('coast only', 'coast', 'coast'),
           ('coast only, no reaction wheels', 'coast_rigid', 'coast_rigid')]
cases = [(law, flight, runs if prefix is None else [f'runs/{prefix}_j{j}_D' for j in range(5)], MD5)
         for law in ['levels'] for flight, prefix, _ in flights]
if os.path.isdir('runs_index_one'):
    cases += [('acceleration', flight, [f'runs_index_one/{name}_j{j}_D' for j in range(5)], MD5_INDEX_ONE)
              for flight, _, name in flights]
for law, flight, rs, md5 in cases:
    terms = []
    for r in rs:
        checked(r, md5)
        assert setup(r).get('norm_law', 'levels') == law, r
        log = text(r)
        th, rest = [float(x) for x in re.search(r'march: the work of the thrust\s+(\S+) J, of the rest of the supply '
                                                r'\(drag, torquers, motors\)\s+(\S+) J', log).groups()]
        terms.append((th, rest))
    for k, term in enumerate(['thrust work', 'drag work']):
        v = [t[k] for t in terms]
        d8 = [v[j] - v[j + 1] for j in range(4)]
        for j in range(5):
            rows.append([law, flight, term, j, f'{v[j]:.12e}', f'{d8[j]:.4e}' if j < 4 else '',
                         f'{math.log2(abs(d8[j - 1] / d8[j])):.3f}' if 1 <= j <= 3 else '', rs[j]])
write('c8_convergence_by_term.csv', ['norm_law', 'flight', 'term', 'j', 'value_J', 'W_j_minus_W_j+1_J',
                                     'observed_order_log2(d_j-1/d_j)', 'run'], rows)


# C.9 the derivatives: tangent (expansion), adjoint (reverse) and central differences of W_nc and I, read from the
# same central-difference runs (each prints both); the plateau step is the one whose C changes least to the next
def central(prefix, z, key):
    C, step = {}, {}
    for name in CD_NAMES:
        for h in ['1e-3', '1e-4', '1e-5']:
            p, m = f'{prefix}_{name}_{h}_plus', f'{prefix}_{name}_{h}_minus'
            dz = float(h) * (z[0] if name == 'thrust' else 100.0)
            C[(name, h)] = (sensitivity(p)[key] - sensitivity(m)[key]) / (2 * dz)
            step[(name, h)] = dz
    return C, step


def plateau(C, name):
    hs = ['1e-3', '1e-4', '1e-5']
    return min(zip(hs, hs[1:]), key=lambda p: abs(C[(name, p[0])] - C[(name, p[1])]))[0]


rows, at_optimum = [], {}
designs = [('baseline', m, f'runs/work_base_{m}', f'runs/impulse_base_{m}', f'runs/cd_base_{m}') for m in 'DB'] + \
          [('optimum', m, f'runs/work_opt_{m}', f'runs/impulse_opt_{m}', f'runs/cd_opt_{m}') for m in 'DB']
for where, m, wrun, irun, cd in designs:
    z = burn_in(wrun)
    for functional, run, key in [('W_nc', wrun, 'W'), ('I', irun, 'I')]:
        s = sensitivity(run)
        assert s['of'] == ('work' if key == 'W' else 'impulse'), run
        C, step = central(cd, z, key)
        for k, name in enumerate(CD_NAMES):
            h0 = plateau(C, name)
            exact = [z[2] / 2, 0.0, z[0] / 2][k] if key == 'I' else ''
            if where == 'optimum':
                at_optimum[f'{m} d{functional}/d{VARS[k]}'] = dict(T=s['T'][k], A=s['A'][k], C=C[(name, h0)])
            for h in ['1e-3', '1e-4', '1e-5']:
                rows.append([where, MARCHES[m], functional, VARS[k], f"{s['T'][k]:.12e}", f"{s['A'][k]:.12e}",
                             f'{C[(name, h)]:.12e}', h, f'{step[(name, h)]:.3e}', rel_or_abs(s['A'][k], s['T'][k]),
                             rel_or_abs(s['A'][k], C[(name, h)]), 'yes' if h == h0 else '', exact, run,
                             f'{cd}_{name}_{h}_plus|minus'])
write('c9_derivatives.csv', ['design', 'march', 'functional', 'variable', 'T', 'A', 'C', 'relative_step', 'step',
                             '|A-T|/|T|', '|A-C|/|C|', 'plateau_step', 'exact_dI', 'run_of_T_and_A', 'runs_of_C'], rows)

# C.10 the references: each design on its own march, on D x 16 and on U9600
E_S = burn_of('runs/opt_D')['energy_scale']
rows = []
for design, z_run, own in [('baseline', 'runs/work_base_D', None), ('optimum of D', 'runs/opt_D', 'D'),
                           ('optimum of B', 'runs/opt_B', 'B')]:
    tag = 'base' if own is None else f'opt_{own}'
    cases = ([('D', 'runs/work_base_D'), ('B', 'runs/work_base_B'), ('D16', 'runs/ref_base_D16'),
              ('U9600', 'runs/ref_base_U9600')] if own is None else
             [(own, f'runs/work_opt_{own}'), ('D16', f'runs/ref_opt_{own}_D16'), ('U9600', f'runs/ref_opt_{own}_U9600')])
    z = burn_in(cases[0][1])
    for march, run in cases:
        s = sensitivity(run)
        rows.append([design, f'{z[0]} {z[1]!r} {z[2]!r}', MARCHES[march], s['instants'], f"{s['W']:.9e}",
                     f"{s['I']:.12e}", f"{-s['W'] / E_S:.4e}", feasible(s['W']), run])
write('c10_references.csv', ['design', 'burn (F_b N, t_s s, dt s)', 'march', 'instants', 'W_nc_J', 'I_N_s',
                             'g_E', 'g_E<=0', 'run'], rows)


# D.11 the optimizations: history, KKT conditions, multipliers, cost
def history(log):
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
            out[int(m.group(1))].update(residual=float(m.group(2)), s=[float(x) for x in re.findall(FLOAT, m.group(3))],
                                        mu=[float(x) for x in re.findall(r'[-+]?\d\.\d+(?:E[-+]?\d+|[-+]\d+)',
                                                                         m.group(4))])
    return out


totals = {}
for m in 'DB':
    run = checked(f'runs/opt_{m}')
    log = text(run)
    hist = history(log)
    rows = []
    for k in sorted(hist):
        h = hist[k]
        active = [BOUNDS[i] for i in range(6) if h['mu'][1 + i] > 0 or abs(h['c'][1 + i]) < 1e-10]
        rows.append([k, *[f'{x:.12e}' for x in h['s']], f"{h['J']:.12e}", f"{h['c'][0]:.6e}", f"{h['residual']:.4e}",
                     ' + '.join(active) or 'none', f"{h['mu'][0]:.10e}", *[f'{x:.4e}' for x in h['mu'][1:]]])
    write(f'd11_history_{m}.csv', ['iterate', 'F_b/F_max', 't_s/T', 'dt/T', 'J=I/I_0', 'g_E', 'stationarity_residual',
                                   'active_bounds', 'mu_E', *[f'mu[{b}]' for b in BOUNDS]], rows)
    b = burn_of(run)
    lines = log.splitlines()
    trim_end = next(i for i, l in enumerate(lines) if 'met the conditions of Karush' in l)
    marches = sum(1 for l in lines[trim_end + 1:] if 'the march with its expansions and its adjoint took' in l)
    end = [l for l in lines if 'met the conditions of Karush' in l or 'most iterates, ' in l][-1].strip()
    timing = json.load(open(f'runs/timing_{m}/timing.json'))
    assert f'md5 {MD5}' in open(f'runs/timing_{m}/provenance.txt').read()
    totals[m] = dict(march=MARCHES[m], iterations=max(hist), marches_each_a_forward_and_an_adjoint_solve=marches,
                     termination=end, final_design=b['burn'], impulse=b['impulse'], W_nc=b['work'],
                     g_E=-b['work'] / E_S, mu_E=b['mu_energy'], mu_bounds=dict(zip(BOUNDS, b['mu_bounds'])),
                     stationarity_residual=hist[max(hist)]['residual'],
                     seconds=float(re.search(r'([\d.]+) s', open(f'{run}/time.log').read()).group(1)),
                     cost_of_one_solve=timing,
                     on_U9600=dict(zip(['W_nc', 'I'], [sensitivity(f'runs/ref_opt_{m}_U9600')[k] for k in 'WI'])),
                     on_D16=dict(zip(['W_nc', 'I'], [sensitivity(f'runs/ref_opt_{m}_D16')[k] for k in 'WI'])))
totals['derivatives_at_the_optima'] = at_optimum
json.dump(totals, open('d11_totals.json', 'w'), indent=1)
print('== d11_totals.json')
print(open('d11_totals.json').read())
