"""R1 the pool's ranking: the Van der Pol oscillator at z = 10 (Figs. 13, 14, Table 7) and at z = 1 (Fig. 12, the
57-solution design), each under the ranking accuracy, (1 + 1/p) w n, and lagrangian, w n + lambda a n^(-p), every
number read from a run's log and CSV (r1_runs.sh).

r1_collect.py: writes beside it
  r1_designs.csv   each case, ranking and Newton tolerance: instants, solutions, the steps of each family, the error of
                   G against the reference and its estimate, and the steps beyond their interval of absolute stability
  r1_steps_<run>.csv  each step of each run: its ends, h, its family, h omega with omega = max(z (q^2 - 1), 0) the
                   larger at its two ends, and the length zeta of the family's interval
and prints them. A step is beyond its interval where h omega > zeta: zeta = 6 for Adams-Moulton of order three, 3 of
order four, unbounded for the DIRK tableaus, Adams-Moulton of orders one and two and BDF (operation_family,
family_stability_bound). The family of each step is read from the pool's line of runs, whose counts must sum to the
instants less one.
"""
import os, re, csv, gzip

HERE = os.path.dirname(os.path.abspath(__file__))
os.chdir(HERE)
ZETA = {('adams-moulton', 3): 6.0, ('adams-moulton', 4): 3.0}
REFERENCE = {'z10': 52.055143619, 'z1': 3.0969362409}   # the paper's references: DIRK(4) at 12801, a chain at 2561
PAPER = {('z10', 'no'): dict(instants=521, solutions=582, error=4.45e-5, estimate=4.42e-5, beyond=28),
         ('z10', 'yes'): dict(instants=523, solutions=599, error=3.56e-5, estimate=3.51e-5, beyond=3),
         ('z1', 'no'): dict(instants=50, solutions=57, error=1.31e-6, estimate=1.35e-6, beyond='')}


def text(run):
    for p in (f'{run}/run.log', f'{run}/run.log.gz'):
        if os.path.exists(p):
            return (gzip.open(p, 'rt') if p.endswith('.gz') else open(p)).read()
    raise FileNotFoundError(run)


def pool_lines(log, which):
    """the pool's line of runs and its estimate: the last of the stiff program, the (g) design of van_der_pol"""
    runs = [l for l in log.splitlines() if l.startswith('pool: instants ')]
    estimates = [l for l in log.splitlines() if l.startswith('pool: the error of J estimated ')]
    if which == 'z1':
        # (g), the tolerance's design, is the pool's first final march; (h), at a work, its second
        k = [i for i, l in enumerate(estimates) if ' tolerance ' in l][-1]
        return runs[k], estimates[k]
    return runs[-1], estimates[-1]


def families(line):
    m = re.match(r'pool: instants (\d+)\s+solves (\d+)\s+steps(.*)', line)
    n, solves = int(m.group(1)), int(m.group(2))
    steps = []
    for name, order, count in re.findall(r'(\S+)\((\d+)\) x(\d+)', m.group(3)):
        steps += [(name, int(order))] * int(count)
    assert len(steps) == n - 1, (len(steps), n)
    return n, solves, steps


def instants(run, case):
    name = 'pool_instants.csv' if case == 'z1' else [f for f in os.listdir(run) if f.startswith('stiff_adaptive')][0]
    rows = list(csv.DictReader(open(f'{run}/{name}')))
    return [float(r['t']) for r in rows], [float(r['u']) for r in rows]


rows = []
for run in sorted(d for d in os.listdir('r1') if os.path.isdir(f'r1/{d}')):
    case, stable, ranking, tol = run.split('_')
    path = f'r1/{run}'
    log = text(path)
    runs_line, estimate_line = pool_lines(log, case)
    n, solves, steps = families(runs_line)
    estimate = float(re.search(r'estimated\s+(\S+)', estimate_line).group(1))
    if case == 'z1':
        J = float(re.search(r"\(g\) J to a tolerance[^\n]*\ninstants\s+=\s+\d+\nJ\s+=\s+(\S+)", log).group(1))
    else:
        J = float(re.search(r'^J\s+=\s+(\S+)', log, re.M).group(1))
    z = 10.0 if case == 'z10' else 1.0
    t, u = instants(path, case)
    assert len(t) == n, (run, len(t), n)
    omega = [max(z * (q * q - 1.0), 0.0) for q in u]
    counts, beyond, largest = {}, {}, {}
    with open(f'r1_steps_{run}.csv', 'w', newline='') as f:
        w = csv.writer(f)
        w.writerow(['step', 't_start', 't_end', 'h', 'family', 'h_omega', 'zeta', 'beyond'])
        for k, fam in enumerate(steps):
            h = t[k + 1] - t[k]
            ho = h * max(omega[k], omega[k + 1])
            zeta = ZETA.get(fam, float('inf'))
            name = f'{fam[0]}({fam[1]})'
            counts[name] = counts.get(name, 0) + 1
            if ho > zeta:
                beyond[name] = beyond.get(name, 0) + 1
            if fam in ZETA:
                largest[name] = max(largest.get(name, 0.0), ho)
            w.writerow([k + 1, repr(t[k]), repr(t[k + 1]), repr(h), name, repr(ho), zeta if zeta < 1e300 else 'inf',
                        'yes' if ho > zeta else ''])
    paper = PAPER.get((case, stable), {})
    rows.append([case, stable, ranking, tol, n, solves, ' '.join(f'{k}:{v}' for k, v in sorted(counts.items())),
                 repr(J), f'{REFERENCE[case] - J:.4e}', f'{estimate:.4e}', sum(beyond.values()),
                 ' '.join(f'{k}:{v}' for k, v in sorted(beyond.items())),
                 ' '.join(f'{k}:{v:.3f}' for k, v in sorted(largest.items())),
                 paper.get('instants', ''), paper.get('solutions', ''), paper.get('error', ''), paper.get('estimate', ''),
                 paper.get('beyond', ''), path])
with open('r1_designs.csv', 'w', newline='') as f:
    w = csv.writer(f)
    w.writerow(['case', 'stability_term', 'ranking', 'newton_tolerance', 'instants', 'solutions', 'steps_per_family',
                'G', 'error_G_ref_minus_G', 'estimate', 'steps_beyond_interval', 'beyond_per_family',
                'largest_h_omega_ABM3_ABM4', 'paper_instants', 'paper_solutions', 'paper_error', 'paper_estimate',
                'paper_beyond', 'run'])
    w.writerows(rows)
print(open('r1_designs.csv').read())
