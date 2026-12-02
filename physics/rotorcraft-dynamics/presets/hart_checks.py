"""HART-II's checks in one record, hart_checks.txt: the output of the independent checks, verbatim, and the lines of
the service's runs that the presets and the page quote, copied from each run's log by this script.

- hart_hover_check.py: the blade element by an independent quadrature, at 5 degrees and at the test's thrust.
- hart_precone_static.py: the precone's droop by a linear static solve of the reference model's terms.
- hart_hub_prediction.py: the loads the air gives the hub, predicted from the records of the run before the closure.
- The service's runs (~/rotor-service/runs/<id>): the program in hover with one beam (hart2_hover_setup.txt); the two
  presets with four beams and the monitors on, whose setup.txt must equal the committed preset, run by the program of
  the closure of the hub's loads; and, before the closure, the preset with the monitors on, with and without the
  blade element, whose monitors showed that the shaft, the airframe and the drivers received neither.

    python3 -I -B hart_checks.py [RUNS_DIR] > hart_checks.txt
"""
import json
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
RUNS = sys.argv[1] if len(sys.argv) > 1 else os.path.expanduser('~/rotor-service/runs')

HOVER_ONE = '20261202-100642-e4a49b'
PRESETS = [('hart2_rotor_setup.txt', '20261202-115011-69b139'), ('hart2_rotor_radii_setup.txt', '20261202-115147-348ce6')]
MONITORED = [('20261202-102335-a534f2', 'the blade element'), ('20261202-104032-573def', 'no air: aerodynamics = lift_coefficient, under the written laws none')]
MONITORS = ('shaft torque', 'shaft power', 'shaft force x', 'shaft force y', 'shaft force z', 'airframe force x',
            'airframe force y', 'airframe force z', "drivers' power")


def run(args):
    out = subprocess.run([sys.executable, '-I', '-B'] + args, cwd=HERE, capture_output=True, text=True, check=True)
    return out.stdout.rstrip('\n')


def record(run_id):
    d = os.path.join(RUNS, run_id)
    r = json.load(open(os.path.join(d, 'run.json')))
    assert r['state'] == 'finished' and r['exit_code'] == 0, (run_id, r['state'], r['exit_code'])
    log = open(os.path.join(d, 'rotorcraft_dynamics.log')).read().splitlines()
    return d, r, log


def lines(log, starts):
    out = [s for s in log if s.strip().startswith(starts)]
    assert out, starts
    return out


def entries(text):
    return dict((k.strip(), v.strip()) for k, v in (s.split('=', 1) for s in text.splitlines() if '=' in s))


def differ(setup, committed):
    a, b = entries(setup), entries(committed)
    assert a.keys() == b.keys()
    return ', '.join('%s = %s' % (k, a[k]) for k in a if a[k] != b[k]) or 'none'


def main():
    print("HART-II's checks, written by hart_checks.py from the output of the check scripts and the logs of the service's runs")
    print()
    print('== the blade element against an independent quadrature: python3 -I -B hart_hover_check.py')
    print(run(['hart_hover_check.py']))
    print()
    print("== the precone's droop against a linear static solve: python3 -I -B hart_precone_static.py hart_reference.json")
    print(run(['hart_precone_static.py', 'hart_reference.json']))
    print()
    d, r, log = record(HOVER_ONE)
    print('== the program in hover, one beam (the values of hart2_hover_setup.txt), service run %s, %.1f s' % (HOVER_ONE, r['ended'] - r['started']))
    print('\n'.join(lines(log, ('the mean thrust of each flexible beam', 'the mean power of each flexible beam'))))
    print()
    print('== the presets, four beams, each run by the service from the values the page sends; the monitors: least, its')
    print('   azimuth, mean, greatest, its azimuth')
    for name, run_id in PRESETS:
        d, r, log = record(run_id)
        setup = open(os.path.join(d, 'setup.txt')).read()
        same = setup == open(os.path.join(HERE, name)).read()
        assert same, name
        print('%s, service run %s, %.1f s, the program installed %s: its setup.txt is the committed file, byte for byte' % (
            name, run_id, r['ended'] - r['started'], r['installed']))
        print('\n'.join(lines(log, ('the mean thrust of each flexible beam', 'the mean power of each flexible beam'))))
        print('\n'.join(s for s in log if s.strip().startswith(MONITORS)))
        print()
    print("== the loads the air gives the hub, predicted from the records of run %s, before the closure:" % MONITORED[0][0])
    print('   python3 -I -B hart_hub_prediction.py RUNS/%s' % MONITORED[0][0])
    print(run(['hart_hub_prediction.py', os.path.join(RUNS, MONITORED[0][0])]))
    print()
    print("== before the closure, hart2_rotor_setup.txt with the monitors on; least, its azimuth, mean, greatest, its azimuth")
    for run_id, what in MONITORED:
        d, r, log = record(run_id)
        setup = open(os.path.join(d, 'setup.txt')).read()
        print('service run %s, %s, %.1f s, the program installed %s; its setup differs from hart2_rotor_setup.txt in: %s' % (
            run_id, what, r['ended'] - r['started'], r['installed'],
            differ(setup, open(os.path.join(HERE, 'hart2_rotor_setup.txt')).read())))
        found = lines(log, ('the mean thrust of each flexible beam',)) if what == 'the blade element' else []
        print('\n'.join(found + [s for s in log if s.strip().startswith(MONITORS)]))
        print()


if __name__ == '__main__':
    main()
