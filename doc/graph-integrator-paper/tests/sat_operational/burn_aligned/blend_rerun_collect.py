"""D.11(b) and C.10 for the blend again, on the binary of library e0c153d (blend_rerun.sh), every number read from a
run's log or records.

blend_rerun_collect.py: writes beside it
  d11b_agreement.csv     each optimum: the march inside the optimization against a march begun at the optimum
  d11b_history_B.csv     the design iterations on B, their KKT conditions and multipliers
  d11b_totals.json       the optimum on B, its multipliers, its cost; the stationarity along t_s term by term
  c10b_references.csv    the baseline and B's optimum on B, on D16 and on U9600
and prints them. Every run read is asserted to be at Newton's tolerance 1e-14 on the binary of MD5.
"""
import os, re, gzip, csv, json

HERE = os.path.dirname(os.path.abspath(__file__))
os.chdir(HERE)
MD5 = '01636998bccc4b8467145fe5344d5cba'          # satellite_dynamics_burn_aligned_f9dd5f1
R = 'runs_f9dd5f1'
FLOAT = r'[-+]?\d+\.\d+(?:[eE][-+]?\d+)?'
T_ORBIT = 5997.788
BOUNDS = ['F_b >= 0', 'F_b <= F_max', 't_s >= t_a', 't_s + dt <= t_b', 'dt >= 100 s', 'dt <= 2000 s']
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


def checked(run):
    assert setup(run)['newton_tolerance'] == '1e-14', run
    assert f'md5 {MD5}' in open(f'{run}/provenance.txt').read(), run
    if os.path.exists(f'{run}/time.log'):
        assert open(f'{run}/time.log').read().startswith('exit 0'), run
    return run


def sensitivity(run):
    log = text(checked(run))
    W, I = [float(x) for x in re.search(r'sensitivity: the work of the load\s+(\S+) J, the impulse\s+(\S+)', log).groups()]
    T = [float(x) for x in re.findall(FLOAT, re.search(r'^\s+expansion (.*)$', log, re.M).group(1))]
    A = [float(x) for x in re.findall(FLOAT, re.search(r'^\s+reverse (.*)$', log, re.M).group(1))]
    instants = int(re.search(r'march: (\d+) instants', log).group(1))
    return dict(W=W, I=I, T=T, A=A, instants=instants)


def burn_of(run):
    p = f'{run}/satellite_dynamics.jsonl'
    lines = (gzip.open(p + '.gz', 'rt') if os.path.exists(p + '.gz') else open(p)).read().splitlines()
    return [r for r in map(json.loads, lines) if r.get('record') == 'burn'][-1]


def write(name, header, rows):
    with open(name, 'w', newline='') as f:
        w = csv.writer(f)
        w.writerow(header)
        w.writerows(rows)
    print('==', name)
    print(open(name).read())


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


# the march inside the optimization, at its last design, against a march begun at that design
rows = []
for m in 'DB':
    b = burn_of(checked(f'{R}/opt_{m}'))
    s = sensitivity(f'{R}/work_opt_{m}')
    rows.append([MARCHES[m], f"{b['burn'][1]!r}", f"{b['burn'][2]!r}", f"{b['work']!r}", f"{s['W']!r}",
                 f"{b['work'] - s['W']:.3e}", f"{b['impulse']!r}", f"{s['I']!r}", f"{b['impulse'] - s['I']:.3e}"])
write('d11b_agreement.csv', ['march', 't_s', 'dt', 'W_nc_in_the_optimization_J', 'W_nc_march_begun_at_the_optimum_J',
                             'difference_J', 'I_in_the_optimization', 'I_march_begun_at_the_optimum', 'difference'],
      rows)

# the design iterations on B
log = text(f'{R}/opt_B')
hist = history(log)
rows = []
for k in sorted(hist):
    h = hist[k]
    active = [BOUNDS[i] for i in range(6) if h['mu'][1 + i] > 0 or abs(h['c'][1 + i]) < 1e-10]
    rows.append([k, *[f'{x:.12e}' for x in h['s']], f"{h['J']:.12e}", f"{h['c'][0]:.6e}", f"{h['residual']:.4e}",
                 ' + '.join(active) or 'none', f"{h['mu'][0]:.10e}", *[f'{x:.4e}' for x in h['mu'][1:]]])
write('d11b_history_B.csv', ['iterate', 'F_b/F_max', 't_s/T', 'dt/T', 'J=I/I_0', 'g_E', 'stationarity_residual',
                             'active_bounds', 'mu_E', *[f'mu[{b}]' for b in BOUNDS]], rows)

# the totals, and the stationarity along t_s term by term at B's optimum: dJ/ds_2 = (dI/dt_s) T / I_0 against
# mu_E dg_E/ds_2 = -mu_E T (dW/dt_s) / E_S, from the march begun at the optimum
b = burn_of(f'{R}/opt_B')
w, i = sensitivity(f'{R}/work_opt_B'), sensitivity(f'{R}/impulse_opt_B')
lines = log.splitlines()
trim_end = next(k for k, l in enumerate(lines) if 'met the conditions of Karush' in l)
dJ = i['A'][1] * T_ORBIT / b['impulse_scale']
dg = -b['mu_energy'] * T_ORBIT * w['A'][1] / b['energy_scale']
totals = dict(march=MARCHES['B'], iterations=max(hist),
              marches_each_a_forward_and_an_adjoint_solve=sum(1 for l in lines[trim_end + 1:]
                                                              if 'the march with its expansions and its adjoint took' in l),
              termination=[l for l in lines if 'met the conditions of Karush' in l or 'most iterates, ' in l][-1].strip(),
              final_design=b['burn'], impulse=b['impulse'], W_nc=b['work'], g_E=-b['work'] / b['energy_scale'],
              mu_E=b['mu_energy'], mu_bounds=dict(zip(BOUNDS, b['mu_bounds'])),
              stationarity_residual=hist[max(hist)]['residual'],
              seconds=float(re.search(r'([\d.]+) s', open(f'{R}/opt_B/time.log').read()).group(1)),
              cost_of_one_solve=json.load(open(f'{R}/timing_B/timing.json')),
              along_t_s=dict(dW_dt_s_J_per_s=w['A'][1], dI_dt_s_N=i['A'][1], dJ_ds2=dJ, mu_E_dgE_ds2=dg, sum=dJ + dg),
              optimum_of_D_on_this_binary=burn_of(f'{R}/opt_D')['burn'])
assert f'md5 {MD5}' in open(f'{R}/timing_B/provenance.txt').read()
json.dump(totals, open('d11b_totals.json', 'w'), indent=1)
print('== d11b_totals.json')
print(open('d11b_totals.json').read())

# C.10 for the blend
rows = []
for design, cases in [('baseline', [('B', f'{R}/work_base_B'), ('D', f'{R}/work_base_D')]),
                      ('optimum of B', [('B', f'{R}/work_opt_B'), ('D16', f'{R}/ref_opt_B_D16'),
                                        ('U9600', f'{R}/ref_opt_B_U9600')])]:
    for march, run in cases:
        s = sensitivity(run)
        z = [float(x) for x in setup(run)['burn'].split()]
        g = -s['W'] / b['energy_scale']
        rows.append([design, f'{z[0]} {z[1]!r} {z[2]!r}', MARCHES[march], s['instants'], f"{s['W']:.9e}", f"{s['I']:.12e}",
                     f'{g:.4e}', 'yes' if s['W'] >= 0 else ('yes, on the bound' if s['W'] > -1e-8 else 'NO'),
                     f"{s['A'][1]:.4e}", run])
write('c10b_references.csv', ['design', 'burn (F_b N, t_s s, dt s)', 'march', 'instants', 'W_nc_J', 'I_N_s', 'g_E',
                              'g_E<=0', 'dW_nc/dt_s_J_per_s', 'run'], rows)
