"""Read the lines of a satellite_dynamics run log that the paper reports.

parse_run.py RUN_DIR [--families]: prints a JSON object of the run's study results, the work W and
the impulse, the derivatives of W by the expansion (T) and by the reverse sweep (A), the burn found,
the multipliers, the count of the instants of the march and its stage solves.
"""
import sys, json, re

FLOAT = r'[-+]?\d+\.\d+(?:[eE][-+]?\d+)?'


def numbers(line):
    return [float(x) for x in re.findall(FLOAT, line)]


def parse(run):
    out = dict(run=run)
    lines = open(f'{run}/run.log').read().splitlines()
    for i, line in enumerate(lines):
        if line.startswith('sensitivity: the work of the load'):
            out['W'], out['impulse'] = numbers(line)[:2]
        elif line.strip().startswith('expansion '):
            out['dW_T'] = numbers(line)
        elif line.strip().startswith('reverse '):
            out['dW_A'] = numbers(line)
        elif line.startswith('burn: the thrust (N), the start and the length (s) found'):
            out['burn'] = numbers(line)
        elif line.startswith('burn: the impulse'):
            out['impulse'], out['W'] = numbers(line)[:2]
        elif line.startswith('burn: the middle of the arc'):
            out['middle'] = numbers(line)[0]
        elif line.startswith("burn: the multiplier of the energy's law"):
            out['mu_energy'] = numbers(line)[0]
        elif line.startswith('burn: the multipliers of the bounds'):
            out['mu_bounds'] = numbers(line)
        elif line.startswith('burn: the design iteration ended at its most iterates'):
            out['design_capped'] = True
        elif line.startswith('march: '):
            out['instants'] = int(line.split()[1])
            if 'stage solves' in line:
                out['stage_solves'] = int(line.split()[3])
    return out


if __name__ == '__main__':
    print(json.dumps(parse(sys.argv[1]), indent=1))
