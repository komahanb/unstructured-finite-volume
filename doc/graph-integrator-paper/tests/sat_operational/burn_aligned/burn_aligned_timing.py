"""The cost of one forward solve and one adjoint solve of the burn's study on the burn-aligned march (D.11).

audit_timing.py RUN_DIR: runs satellite_dynamics on RUN_DIR/setup.txt (study = burn, design_iterations = 1,
written by run.sh) on the binary PROGRAM names, with GFORTRAN_UNBUFFERED_ALL=1, one process, and stamps every line of its output with
the seconds since the start (RUN_DIR/run_timed.log). The first evaluation of the burn's design is the
march whose lines precede the first 'design iterate' line of the burn (seven constraint values: the energy and the six bounds, the start and the stop bounded by the windows about the burn): its
forward solve runs from its first 'block' line to its first 'adjoint block' line, and its adjoint solve
from there to the program's 'the march ... took' line. Linear solves: one per Newton step (the rows of
step >= 1 under each forward block) and one per adjoint block. Writes RUN_DIR/timing.json.
"""
import sys, os, subprocess, time, json, re

run = sys.argv[1]
program = os.environ['PROGRAM']
env = dict(os.environ, GFORTRAN_UNBUFFERED_ALL='1')
start = time.monotonic()
timed_lines = []
with subprocess.Popen([program, 'setup.txt'], cwd=run, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                      text=True, env=env) as p:
    for line in p.stdout:
        timed_lines.append((time.monotonic() - start, line.rstrip('\n')))
total = time.monotonic() - start
with open(f'{run}/run_timed.log', 'w') as f:
    for t, line in timed_lines:
        f.write(f'{t:12.6f}  {line}\n')

# the burn's first design iterate, and the march before it
first = next(i for i, (t, l) in enumerate(timed_lines)
             if l.startswith('design iterate') and len(re.findall(r'[-+]?\d\.\d+E[-+]\d+', l.split('c =')[1])) == 7)
took = max(i for i in range(first) if 'the march with its expansions and its adjoint took' in timed_lines[i][1])
previous = max([i for i in range(took) if 'took' in timed_lines[i][1] or timed_lines[i][1].startswith('design')] + [0])
forward0 = next(i for i in range(previous + 1, took) if timed_lines[i][1].startswith('block '))
adjoint0 = next(i for i in range(forward0, took) if timed_lines[i][1].startswith('adjoint '))
newton = sum(1 for i in range(forward0, adjoint0) if re.match(r'^\s+[1-9]\d*\s+\d', timed_lines[i][1]))
forward_blocks = sum(1 for i in range(forward0, adjoint0) if timed_lines[i][1].startswith('block '))
adjoint_blocks = sum(1 for i in range(adjoint0, took) if timed_lines[i][1].startswith('adjoint '))
factorised = sum(1 for i in range(forward0, adjoint0) if re.match(r'^\s+[1-9]\d*\s+\d', timed_lines[i][1])
                 and ' yes ' in timed_lines[i][1])
out = dict(processes=1, forward_seconds=timed_lines[adjoint0][0] - timed_lines[forward0][0],
           adjoint_seconds=timed_lines[took][0] - timed_lines[adjoint0][0],
           program_reported_seconds=float(re.search(r'took\s+([\d.]+)', timed_lines[took][1]).group(1)),
           forward_blocks=forward_blocks, forward_linear_solves=newton, forward_factorisations=factorised,
           adjoint_blocks=adjoint_blocks, adjoint_linear_solves=adjoint_blocks, run_total_seconds=total,
           lines=[forward0 + 1, adjoint0 + 1, took + 1])
json.dump(out, open(f'{run}/timing.json', 'w'), indent=1)
print(json.dumps(out, indent=1))
