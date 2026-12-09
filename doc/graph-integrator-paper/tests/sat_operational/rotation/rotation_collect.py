"""The observed order of the spacecraft's march under each law of a body's norm (rotation_runs.sh).

rotation_collect.py SERIES...: for each series, a prefix of runs/<prefix>_j<j>[_tol<T>] for j = 0..4, prints and
writes orders_<series>.csv: each count's work of the rest of the supply (drag, torquers, motors), W_nc and the thrust work, the change
from the count before, the observed order log2(|d_(j-1)| / |d_j|), the largest |q|^2 - 1 of the bus and the largest
reaction of its norm, and the run's time. A series is named as law[:tol], e.g. homogeneous:1e-20.
"""
import os, re, sys, csv, gzip, math

HERE = os.path.dirname(os.path.abspath(__file__))
os.chdir(HERE)


def text(run):
    for p in (f'{run}/run.log', f'{run}/run.log.gz'):
        if os.path.exists(p):
            return (gzip.open(p, 'rt') if p.endswith('.gz') else open(p)).read()
    raise FileNotFoundError(run)


def last(pattern, log):
    return list(re.finditer(pattern, log))[-1]


for series in sys.argv[1:]:
    kind, law, tol = (series.split(':') + [''])[:3]
    rows, prev, prev_d = [], None, None
    for j in range(5):
        run = f'runs/{kind}_{law}_j{j}' + (f'_tol{tol}' if tol else '')
        if not os.path.exists(f'{run}/time.log') or not open(f'{run}/time.log').read().startswith('exit 0'):
            continue
        log = text(run)
        W_T, W_D = map(float, last(r'march: the work of the thrust\s+(\S+) J, of the rest of the supply[^)]*\)\s+(\S+) J',
                                   log).groups())
        W = float(last(r'sensitivity: the work of the load\s+(\S+) J', log).group(1))
        norm = last(r"march: the bus's \|q\|\^2 - 1, largest\s+([-+0-9.E]+)", log)
        reaction = last(r"march: the reaction of the bus's norm, largest magnitude\s+([-+0-9.E]+)", log)
        seconds = float(re.search(r'([\d.]+) s', open(f'{run}/time.log').read()).group(1))
        d = W_D - prev if prev is not None else None
        order = math.log2(abs(prev_d) / abs(d)) if d and prev_d else None
        rows.append([j, repr(W_D), repr(W), repr(W_T), '' if d is None else f'{d:.4e}',
                     '' if order is None else f'{order:.2f}', norm.group(1) if norm else '',
                     reaction.group(1) if reaction else '', f'{seconds:.1f}', run])
        prev, prev_d = W_D, d
    name = f'orders_{kind}_{law}' + (f'_tol{tol}' if tol else '') + '.csv'
    with open(name, 'w', newline='') as f:
        w = csv.writer(f)
        w.writerow(['j', 'rest_of_supply_work_J', 'W_nc_J', 'thrust_work_J', 'change_from_j_minus_1_J', 'observed_order',
                    'largest_q2_minus_1', 'largest_norm_reaction', 'seconds', 'run'])
        w.writerows(rows)
    print('==', name)
    print(open(name).read())
