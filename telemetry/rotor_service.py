"""The rotorcraft, airfoil, cantilever and stem programs as a claude.ai connector.

The service runs fixed executables, one run at a time: programs that declare their own setup
(telemetry_link), rotorcraft_dynamics, pitching_plunging_airfoil, cantilever_topology, flower_stem,
van_der_pol_studies, flight_dynamics and satellite_dynamics. The last two also serve the four simulators,
flight simulator A and B and satellite simulator A and B, each a program at one tier of its fidelity: the
service fixes the program's entry bodies, one (A, one rigid body) or parts (B, rigid parts on joints).
A program's setup is read from its --describe, again whenever its executable changes; the service
checks the page's values against its entries, and writes setup.txt from the checked values alone. The
page's text never reaches a program: an entry of text takes its default or the service's own text.
The runs of the rotorcraft by its namelist, which the service started before the rotor declared its
setup, are read as before; the service starts no such run.
It takes no shell command and never builds a program. The declaring programs are installed in the
directory programs beside this script, with the files a run of one reads beside its setup.

Each run has a directory of its own under the runs directory.
The directory holds the setup written, the program's log, its records, its drawings and run.json.
One run goes at a time, and a run is stopped at the time limit.

The tools:
    program_setup(program)            a declaring program's entries: name, group, kind, default, bounds
                                      or choices, meaning; program is rotor, flight, satellite,
                                      flight_a, flight_b, satellite_a, satellite_b, airfoil,
                                      cantilever, stem or van_der_pol
    start_program_run(program, setup) check a declaring program's setup and start a run; its id
    airfoil_setup()                   program_setup('airfoil')
    start_airfoil_run(setup)          start_program_run('airfoil', setup)
    run_status(id)                    running or ended, the blocks marched and the design's iterates
    run_results(id)                   a declaring program's records and the design's iterates, or the
                                      monitored quantities of a run of the rotorcraft by its namelist
    airfoil_frames(id)                the airfoil's drawing: the cells about the section and a field at
                                      each instant
    stop_run(id)                      stop a run

The service answers on one path only, /<secret>/mcp.
The secret is in the file secret beside this script, made at the first start.
"""
import argparse
import json
import math
import glob as _glob
import os
import re
import secrets
import shutil
import signal
import subprocess
import sys
import tempfile
import threading
import time
from typing import Any

import uvicorn
from mcp.server.fastmcp import FastMCP
from mcp.server.fastmcp.exceptions import ToolError
from mcp.server.transport_security import TransportSecuritySettings
from mcp.types import ToolAnnotations

HERE = os.path.dirname(os.path.abspath(__file__))
# the declaring programs, installed beside the service
INSTALLED = os.path.join(HERE, 'programs')
# the coarray builds, each named as its program's build of one image, and their launcher
INSTALLED_IMAGES = os.path.join(INSTALLED, 'images')
MPIEXEC = shutil.which('mpiexec.mpich') or ''

# ---------------------------------------------------------------------------
# The service's limits on the size of a run.
# ---------------------------------------------------------------------------


class Limits:
    """The largest problem the service runs. Set from the command line."""
    instants = 7201        # revolutions * steps of each interval, + 1, of one scenario
    span_points = 33
    hours = 4.0            # the time limit of a run
    meshes = ''            # the directory of the bodies' meshes; none, no drawing
    frame_values = 400000  # the most field values one answer of airfoil_frames returns
    series = 721           # the most values of a series over the instants one answer of run_results returns
    digits = 7             # the significant digits of each value of such a series; the page draws six
    images = len(os.sched_getaffinity(0))  # the most coarray images of a run: the processors the service may use


# ---------------------------------------------------------------------------
# The log: the blocks marched, and each scenario's report.
# ---------------------------------------------------------------------------

MARCH = re.compile(r'^\(march\) over (\d+) blocks')
NUMBER = re.compile(r'^[\s+-]*(\d|\.\d|nan|inf)', re.I)


class Progress:
    """The blocks marched, read from the log as it grows.

    phase is starting before the first block, forward during a forward march, adjoint during a sweep in
    reverse, and between after a march's line of its time. A forward block after another phase begins a
    sweep. The adjoint blocks are counted from the last forward sweep; a design's march may take several
    sweeps in reverse.
    """

    def __init__(self):
        self.offset, self.partial = 0, b''
        self.blocks, self.marches, self.per_march, self.last = 0, 0, None, ''
        self.phase, self.sweeps, self.sweep_blocks, self.adjoint, self.expansions = 'starting', 0, 0, 0, 0
        self.iterates = 0

    def read(self, path):
        try:
            with open(path, 'rb') as f:
                f.seek(self.offset)
                data = f.read()
        except FileNotFoundError:
            return
        self.offset += len(data)
        lines = (self.partial + data).split(b'\n')
        self.partial = lines.pop()
        for raw in lines:
            line = raw.decode('utf-8', 'replace')
            if line.startswith('block '):
                if self.phase != 'forward':
                    self.sweeps, self.sweep_blocks, self.adjoint = self.sweeps + 1, 0, 0
                self.phase, self.blocks, self.sweep_blocks = 'forward', self.blocks + 1, self.sweep_blocks + 1
            elif line.startswith('adjoint  block') or line.startswith('adjoint block'):
                self.phase, self.adjoint = 'adjoint', self.adjoint + 1
            elif line.startswith('expansion ') or line.startswith('adjoint expansion '):
                self.expansions += 1
            elif line.startswith('the march with'):
                self.phase = 'between'
            elif line.startswith('the march of the rotor') or line.startswith('the design of the rotor'):
                self.marches += 1
            elif line.startswith('design iterate '):
                self.iterates += 1
            else:
                m = MARCH.match(line)
                if m:
                    self.per_march = int(m.group(1))
            if line.strip():
                self.last = line.rstrip()


def number(text):
    """A number printed by the program, or None where its field overflowed or is not finite."""
    try:
        v = float(text)
    except ValueError:
        return None
    return v if v == v and abs(v) != float('inf') else None


# the lines that begin something other than a report; a report's own lines may begin anywhere,
# its derivative rows at the first column under each_blade
OTHER = ('the march of the rotor', 'the design of the rotor', 'the march with', 'block ', 'adjoint ',
         'expansion ', '(march)')


def reports(path):
    """Each scenario's report in the log of a run of the rotorcraft by its namelist: its title, its
    monitored quantities, and its other lines."""
    out, current, in_monitors = [], None, False
    with open(path, encoding='utf-8', errors='replace') as f:
        for line in f:
            line = line.rstrip('\n')
            if line.startswith('the rotor, '):
                current = {'title': line.rstrip(':'), 'monitors': [], 'lines': []}
                out.append(current)
                in_monitors = False
                continue
            if current is None:
                continue
            if line.startswith(OTHER):
                current, in_monitors = None, False
                continue
            if line.startswith('   the monitored quantities over the instants'):
                in_monitors = True
                continue
            # the format (3x, a30, a5, es15.6, f8.1, es15.6, es15.6, f8.1), rotorcraft_dynamics.f90:1022
            if in_monitors and len(line) >= 99 and NUMBER.match(line[38:53]):
                current['monitors'].append({
                    'name': line[3:33].strip(), 'unit': line[33:38].strip(),
                    'least': number(line[38:53]), 'least_at': number(line[53:61]),
                    'mean': number(line[61:76]),
                    'greatest': number(line[76:91]), 'greatest_at': number(line[91:99]),
                })
            else:
                in_monitors = False
                current['lines'].append(line)
    return out


# ---------------------------------------------------------------------------
# The declaring programs: the setup of each is the program's own, declared
# once in Fortran (telemetry_link) and read here from its --describe. The
# service checks the page's values against it, with its own limits on the
# size of a run, and writes setup.txt, one name = value a line. The program
# writes its results as records, <name>.jsonl, one JSON object a line.
# ---------------------------------------------------------------------------

def described(program):
    """The entries of a program's setup: its --describe, run once in an empty directory."""
    with tempfile.TemporaryDirectory() as directory:
        out = subprocess.run([program, '--describe'], cwd=directory, stdin=subprocess.DEVNULL,
                             capture_output=True, timeout=60, check=True)
    schema = json.loads(out.stdout)
    assert all(e['kind'] in ('real', 'integer', 'choice', 'points', 'text') for e in schema['entries'])
    return schema


class Declared:
    """A program that declares its own setup. key is the service's name of it, which a run records; name
    the name it declares, which names its executable, its log and its records in a run's directory; most
    the service's limit on the size of a run, entry by entry; designs(values, entries) whether a setup runs
    a design iteration; reader(records, log) its results. instants(values) the instants of a run where no
    entry states them, at most the service's most instants; scenarios(values) the marches a setup makes,
    by name; staged the files a run reads beside its setup, copied into its directory; texts the service's
    own text of an entry of text, by its name, which replaces a page's value other than the default. fixed
    the choices the service makes itself, by the entry's name: such an entry is declared with that choice
    alone, so that one program serves several simulators, a tier of the fidelity each."""

    def __init__(self, key, name, most, designs, reader, instants=None, scenarios=None, staged=(), texts=None,
                 images=False, fixed=None):
        self.key, self.name, self.most, self.designs, self.reader = key, name, most, designs, reader
        self.fixed = dict(fixed or {})
        self.instants, self.staged, self.texts = instants, tuple(staged), dict(texts or {})
        self.scenarios = scenarios or (lambda values: [key])
        self.executable = os.path.join(INSTALLED, name)
        # the coarray build, which mpiexec runs on several images; None where the program has none
        self.parallel = os.path.join(INSTALLED_IMAGES, name) if images else None
        self.schema, self.version = None, None

    def most_images(self):
        """The most coarray images of a run: the processors the service may use where the program's coarray
        build and the launcher are installed, else 1."""
        if self.parallel and MPIEXEC and os.access(self.parallel, os.X_OK):
            return Limits.images
        return 1

    def entries(self):
        """The program's entries, read again from its --describe whenever its executable changes, so that a
        program installed while the service runs is described as it is. Where the new executable does not
        describe itself, the entries read last are kept."""
        st = os.stat(self.executable)
        version = (st.st_mtime_ns, st.st_size)
        if version != self.version:
            try:
                schema = described(self.executable)
                assert schema.get('program') == self.name, 'the program declares the name %s' % self.name
                self.schema, self.version = schema, version
            except (subprocess.SubprocessError, OSError, ValueError, AssertionError):
                if self.schema is None:
                    raise
        if not self.fixed:
            return self.schema
        # the entries the service fixes, declared with the service's choice alone
        schema = {**self.schema, 'entries': [dict(e) for e in self.schema['entries']]}
        for e in schema['entries']:
            if e['name'] in self.fixed:
                assert self.fixed[e['name']] in e['choices'], 'the service fixes %s to a choice the program declares' \
                    % e['name']
                e['choices'], e['default'] = [self.fixed[e['name']]], self.fixed[e['name']]
                e['meaning'] = e.get('meaning', '') + ' Fixed by the service at %s.' % self.fixed[e['name']]
        missing = set(self.fixed) - {e['name'] for e in schema['entries']}
        assert not missing, 'the service fixes entries the program does not declare: %s' % ', '.join(missing)
        return schema

    def results(self, directory, log):
        return self.reader(os.path.join(directory, self.name + '.jsonl'), log)


def checked_arguments(program, given):
    """The page's values checked against a declaring program's entries, every entry given its value, and
    the size of the run. A name the program does not declare is refused."""
    entries = {e['name']: e for e in program.entries()['entries']}
    unknown = sorted(set(given) - set(entries))
    if unknown:
        raise ToolError('%s declares no entry %s; its entries are %s.'
                        % (program.name, ', '.join(n[:40] for n in unknown[:5]), ', '.join(entries)))
    highest = program.most
    values = {}
    for name, e in entries.items():
        v = given.get(name)
        v = e['default'] if v is None else v
        if e['kind'] == 'text':
            # a text never comes from the page: its default, or where the page's value differs from it the
            # service's own text, for the rotor's meshes the directory of the meshes the service serves
            if v != e['default']:
                v = program.texts[name]() if name in program.texts else ''
                if not v:
                    raise ToolError('%s is a text the service writes itself, and it has none for it; the page '
                                    'leaves %s at its default.' % (name, name))
            values[name] = v
            continue
        if e['kind'] == 'choice':
            if not isinstance(v, str) or v not in e['choices']:
                raise ToolError('%s is one of %s; the page gives %s.' % (name, ', '.join(e['choices']), str(v)[:40]))
            values[name] = v
            continue
        if e['kind'] == 'points':
            values[name] = checked_points(name, e, v)
            continue
        if isinstance(v, bool) or not isinstance(v, (int, float)):
            raise ToolError('%s takes a number; the page gives %s.' % (name, str(v)[:40]))
        v = float(v)
        if v != v or abs(v) == float('inf'):
            raise ToolError('%s takes a finite number; the page gives %s.' % (name, v))
        if e['kind'] == 'integer':
            if not v.is_integer():
                raise ToolError('%s takes a whole number; the page gives %s.' % (name, v))
            v = int(v)
            if 'low' in e and (v - e['low']) % e['step']:
                raise ToolError('%s is %g plus a multiple of %d; the page gives %d.' % (name, e['low'], e['step'], v))
        if 'low' in e and (v < e['low'] or (e['open_low'] and v == e['low'])):
            raise ToolError('%s is %s %g; the page gives %s.'
                            % (name, 'above' if e['open_low'] else 'at least', e['low'], v))
        if 'high' in e and (v > e['high'] or (e['open_high'] and v == e['high'])):
            raise ToolError('%s is %s %g; the page gives %s.'
                            % (name, 'below' if e['open_high'] else 'at most', e['high'], v))
        if name in highest and v > highest[name]:
            raise ToolError('%s is %s; the service runs %d at most.' % (name, v, highest[name]))
        values[name] = v
    instants = program.instants(values) if program.instants else values.get('instants')
    if program.instants and instants > Limits.instants:
        raise ToolError('The run has %d instants; the service runs %d at most.' % (instants, Limits.instants))
    size = {'instants': instants, 'scenarios': program.scenarios(values),
            'optimizing': program.designs(values, entries), 'arguments': values}
    return values, size


def airfoil_designs(values, entries):
    """A design of the airfoil: the wall's camber or thickness, or a parameter of the section released from
    its value (an entry <parameter>_design whose choices include given)."""
    return (values.get('camber_bound', 0) > 0 or values.get('thickness_bound', 0) > 0
            or any(name.endswith('_design') and 'given' in entries[name].get('choices', ()) and v != 'given'
                   for name, v in values.items()))


def checked_points(name, e, v):
    """The points of an entry of points, checked as the program checks them: a list of points, each a
    list of dimension finite numbers within the bounds of its coordinate, from least to most points. In a
    table (the entry declares columns) a point is a row: a choice column takes one of its words, an integer
    column a whole number."""
    columns = e.get('columns')
    if not isinstance(v, list) or not all(isinstance(p, list) for p in v):
        raise ToolError('%s takes a list of points, each a list of %d numbers; the page gives %s.'
                        % (name, e['dimension'], str(v)[:60]))
    if not e['least'] <= len(v) <= e['most']:
        raise ToolError('%s takes from %d to %d points; the page gives %d.' % (name, e['least'], e['most'], len(v)))
    points = []
    for k, p in enumerate(v, start=1):
        if len(p) != e['dimension']:
            raise ToolError('%s takes %d numbers a point; the page gives %d at point %d.'
                            % (name, e['dimension'], len(p), k))
        point = []
        for c, x in enumerate(p):
            if columns and columns[c]['kind'] == 'choice':
                if x not in columns[c]['choices']:
                    raise ToolError('the %s of each row of %s is one of %s; the page gives %s at row %d.'
                                    % (columns[c]['name'], name, ', '.join(columns[c]['choices']), str(x)[:20], k))
                point.append(x)
                continue
            if isinstance(x, bool) or not isinstance(x, (int, float)) or x != x or abs(x) == float('inf'):
                raise ToolError('%s takes finite numbers; the page gives %s at point %d.' % (name, str(x)[:20], k))
            if not e['low'][c] <= x <= e['high'][c]:
                raise ToolError('coordinate %d of each point of %s is from %g to %g; the page gives %g at point %d.'
                                % (c + 1, name, e['low'][c], e['high'][c], x, k))
            if columns and columns[c]['kind'] == 'integer':
                if not float(x).is_integer():
                    raise ToolError('the %s of each row of %s is a whole number; the page gives %s at row %d.'
                                    % (columns[c]['name'], name, x, k))
                point.append(int(x))
                continue
            point.append(float(x))
        points.append(point)
    return points


def setup_text(values):
    """The setup file of the program, from the checked values alone: name = value a line; the points of an
    entry of points as their coordinates, a comma after each point."""
    def text(v):
        if isinstance(v, str):
            return v
        if isinstance(v, list):
            return ', '.join(' '.join(x if isinstance(x, str) else repr(x) for x in p) for p in v)
        return repr(v)
    return ''.join('%s = %s\n' % (name, text(v)) for name, v in values.items())


ITERATE = re.compile(r'^design iterate (\d+)\s+J =\s*(\S+)')
ITERATION = re.compile(r'^design iteration (\d+)\s+\|dJ/ds \+ A\^T mu\| =\s*(\S+)\s+shift =\s*(\S+)\s+s =(.*?)\s+mu =(.*)$')
KAPPA = re.compile(r'^kappa, the integral of w by the rule =\s*(\S+)')
NET_RATE = re.compile(r'^the rate of J along net_fraction.*?:\s*(\S+)\s*$')


def numbers(text):
    return [number(x) for x in text.split()]


def records_of(path, kinds=64):
    """The records a program has written, by kind in the order written, each without its key record. A
    line the program is still writing ends the reading; at most kinds kinds are read."""
    out = {}
    if os.path.exists(path):
        with open(path, encoding='utf-8', errors='replace') as f:
            for line in f:
                try:
                    r = json.loads(line)
                except json.JSONDecodeError:
                    break  # a line the program is writing
                kind = r.pop('record', None) if isinstance(r, dict) else None
                if isinstance(kind, str) and (kind[:40] in out or len(out) < kinds):
                    out.setdefault(kind[:40], []).append(r)
    return out


def design_log(log):
    """From a program's log, the lines the library prints: the design's iterates and iterations, each with
    the minimization it belongs to, counted from 1 (a program may find one design and then another from
    it, the count of iterates starting again at 1); kappa; the rate of J along net_fraction; the notes of
    the solver and of the design iteration (an iteration that ended at its most iterates short of its
    tolerance) and a refusal."""
    out = {'iterates': [], 'iterations': [], 'kappa': None, 'net_rate': None, 'notes': [], 'refused': []}
    if not os.path.exists(log):
        return out
    minimization = {'iterate': 0, 'iteration': 0}

    def count(kind, k):
        if k == 1 or minimization[kind] == 0:
            minimization[kind] += 1
        return minimization[kind]

    with open(log, encoding='utf-8', errors='replace') as f:
        for line in f:
            line = line.rstrip('\n')
            m = ITERATE.match(line)
            if m:
                k = int(m.group(1))
                out['iterates'].append({'iterate': k, 'J': number(m.group(2)),
                                        'minimization': count('iterate', k)})
                continue
            m = ITERATION.match(line)
            if m:
                k = int(m.group(1))
                out['iterations'].append({'iteration': k, 'stationarity': number(m.group(2)),
                                          'shift': number(m.group(3)), 's': numbers(m.group(4)),
                                          'mu': numbers(m.group(5)), 'minimization': count('iteration', k)})
                continue
            m = KAPPA.match(line)
            if m:
                out['kappa'] = number(m.group(1))
                continue
            m = NET_RATE.match(line)
            if m:
                out['net_rate'] = number(m.group(1))
                continue
            if line.startswith(('newton: ', 'operation_lagrangian: ')) and len(out['notes']) < 8:
                out['notes'].append(line[:600])
                continue
            if line.startswith(('refused: ', 'ERROR STOP')):
                out['refused'].append(line[:400])
    return out


def airfoil_results(records, log):
    """The airfoil's results: from its records, the setup, the wall used, the wall's control points with their
    coordinates and rates, the motion at each instant, J, its quantity and sense, how the design iteration
    ended (stationary or most_iterates) and the design found, and each quantity with its law, its bounds
    and their multipliers; each released parameter of the section (section_design), the elastic section
    (structure) and the laws of its net (net); every record of a kind the service does not name, by its
    kind (other). From its log, design_log's lines."""
    found = records_of(records)
    out = {'setup': None, 'summary': None, 'section': None, 'structure': None}
    for kind in out:
        if kind in found:
            out[kind] = found.pop(kind)[-1]
    response = found.pop('response', [{}])[-1]
    out.update({'response': response.get('J'), 'objective': response.get('objective'),
                'sense': response.get('sense'), 'ended': response.get('ended'),
                'quantities': found.pop('quantity', []), 'motion': found.pop('instant', [])})
    for kind in ('wall', 'design', 'section_design', 'net'):
        out[kind] = found.pop(kind, [])
    out['other'] = found  # the records of a kind the program writes and the service does not name
    out.update(design_log(log))
    return out


def declared_results(records, log):
    """A declaring program's results: every record by its kind, in the order written (records), and
    design_log's lines but kappa and the rate along net_fraction, which are the airfoil's. Each iteration
    has its stationarity and shift; the design s and the multipliers mu are given at the last iteration
    of each minimization alone, since a design of hundreds of coordinates at every iteration would make
    the answer too long to read, and the records hold the design found."""
    out = {'records': records_of(records)}
    out.update((k, v) for k, v in design_log(log).items() if k not in ('kappa', 'net_rate'))
    last = {it['minimization']: it for it in out['iterations']}
    for it in out['iterations']:
        if last[it['minimization']] is not it:
            del it['s'], it['mu']
    return out


def stem_designs(values, entries):
    """A design of the stem: analysis = design; with margin every coordinate is pinned."""
    return values['analysis'] == 'design'


AZIMUTHS = (0, 90, 180, 270)
SCENARIOS = ('collective', 'longitudinal', 'lateral', 'custom')


def rotor_instants(values):
    """The instants of a run of the rotor, of each scenario: one, and revolutions * steps of each interval of
    the march, a row of intervals each (a program before the table declares the first, and each of
    scheme_<k> other than none after it; one before 6d26928 the first alone)."""
    if 'intervals' in values:
        return 1 + sum(int(row[2]) * int(row[3]) for row in values['intervals'])
    n = 1 + int(values['revolutions']) * int(values['steps'])
    for k in (2, 3, 4):
        if values.get('scheme_%d' % k, 'none') != 'none':
            n += int(values['revolutions_%d' % k]) * int(values['steps_%d' % k])
    return n


def van_der_pol_instants(values):
    """The most instants of a solve of a run of the van der Pol studies: of the finest step of its study, or
    the steps of its windows, one more than the steps."""
    final = values['final_time']
    study = values['study']
    if study in ('verification', 'optimization'):
        return 1 + round(final / values['step'])
    if study == 'primal_order':
        return 1 + round(final / min(p[0] for p in values['primal_steps']))
    if study == 'derivative_order':
        return 1 + round(final / min([values['reference_step']] + [p[0] for p in values['derivative_steps']]))
    n, start = 1, 0.0
    if 'windows' in values:
        for row in values['windows']:
            n += round((row[3] - start) / row[2])
            start = row[3]
        return n
    for k in (1, 2, 3, 4):
        if values['scheme_%d' % k] == 'none':
            break
        n += round((values['end_%d' % k] - start) / values['step_%d' % k])
        start = values['end_%d' % k]
    return n


def flight_instants(values):
    """The instants of a flight, of an aircraft or of a spacecraft: one more than its steps."""
    return 1 + values['steps']


def rotor_scenarios(values):
    """The scenarios a run of the rotor marches, in the program's order."""
    return [name for name in SCENARIOS if values.get(name) == 'yes']


def rotor_designs(values, entries):
    """A design iteration of the rotor: strips, study = optimization (optimize = yes before the program
    declared study), and a beam or a plate among the blades, whose strips the design moves."""
    return (values['strips'] > 0 and (values.get('study') == 'optimization' or values.get('optimize') == 'yes')
            and any(values['blade_%d' % a] in ('beam', 'plate') for a in AZIMUTHS))


def packed(values, digits):
    """A series as the page unpacks it: [e, s], each value 10^e times an integer, e such that the series'
    largest value has digits significant digits, and s the integers' second differences, each a zigzag
    integer (2n, or -2n - 1 below zero) in groups of five bits from the lowest, each group plus 32 where
    another follows, plus 63. A series with a value that is not a finite number is given as it is."""
    if not all(isinstance(v, (int, float)) and math.isfinite(v) for v in values):
        return values
    top = max((abs(v) for v in values), default=0.0)
    e = math.floor(math.log10(top)) - (digits - 1) if top > 0 else 0
    out, q0, d0 = [], 0, 0
    for v in values:
        q = int(round(v * 10.0 ** -e)) if e < 0 else int(round(v / 10.0 ** e))
        d = q - q0
        z = 2 * (d - d0) if d >= d0 else -2 * (d - d0) - 1
        q0, d0 = q, d
        while z >= 32:
            out.append(chr(z % 32 + 95))
            z //= 32
        out.append(chr(z + 63))
    return [e, ''.join(out)]



# THE STRUCTURE of a rotor run as the library wrote it: tree(M_h) at the head of the log, each block's
# Newton solve, and with lagrangian each manifold's statement from rotor_lagrangian*.txt

STATEMENT_NAME = re.compile(r'[A-Za-z_][A-Za-z0-9_]*')
LOG_TREE = re.compile(r'^\s*[\(\[]')
LOG_BLOCK = re.compile(r'^block\s+(\S+)\s+instants\s+(\d+)\.\.(\d+)\s+t =\s*(\S+)\s+\.\.\s+(\S+)\s+history\s+(\d+)')
LOG_STEP = re.compile(r'^\s+(\d+)\s+\S+\s+\S+\s+\S+\s+\S+\s+(\d+)\s+(\d+)\s')


def minimizer_tree(lines):
    """The tree of the minimizer: the lines at the head of the log that open by ( or [, each with its depth."""
    tree = []
    for line in lines:
        if not LOG_TREE.match(line):
            break
        text = line.strip()
        depth = (len(line) - len(line.lstrip(' '))) // 3
        tree.append({'depth': depth, 'kind': 'minimizer' if text.startswith('(') else 'rows', 'text': text})
    return tree


def blocks_of(lines):
    """Each block of the march: its family, its instants and its history, and of its Newton solve the
    steps taken and the rows and nonzeros of its jacobian."""
    out = {'family': [], 'first': [], 'last': [], 'history': [], 'steps': [], 'rows': [], 'nonzeros': []}
    current = None
    for line in lines:
        m = LOG_BLOCK.match(line)
        if m:
            current = len(out['family'])
            out['family'].append(m.group(1))
            out['first'].append(int(m.group(2)))
            out['last'].append(int(m.group(3)))
            out['history'].append(int(m.group(6)))
            out['steps'].append(0)
            out['rows'].append(0)
            out['nonzeros'].append(0)
            continue
        s = LOG_STEP.match(line) if current is not None else None
        if s:
            out['steps'][current] = int(s.group(1))
            out['rows'][current] = int(s.group(2))
            out['nonzeros'][current] = int(s.group(3))
    return out


def statement_of(text):
    """A manifold's statement: whether a Lagrangian or a residual, its unknowns as the state line lists
    them, and the rows, each the indices of the unknowns it reads (a dt(x) reads x), in order."""
    head, _, state = text.partition('\nthe state: ')
    unknowns = [u.strip() for u in state.split('\n')[0].split(',') if u.strip()]
    index = {u: k for k, u in enumerate(unknowns)}
    kind = 'lagrangian' if head.startswith('L =') else 'residual'
    body = head.split('=', 1)[1] if '=' in head else head
    if kind == 'residual':
        body = body.strip()
        body = body[1:] if body.startswith('[') else body
        body = body[:-1] if body.endswith(']') else body
        entries = re.split(r'\n\s*, ', '\n' + body.strip())
        entries = [e for e in entries if e.strip()]
    else:
        entries = re.split(r'\n\s*\+ ', body)
    rows = []
    for e in entries:
        unknowns_read = sorted({index[n] for n in STATEMENT_NAME.findall(e) if n in index})
        rows.append(unknowns_read)
    return {'kind': kind, 'unknowns': unknowns, 'rows': rows}


def rotor_structure(directory, log):
    """The structure of the run in directory, its log at log."""
    out = {}
    try:
        with open(log, encoding='utf-8', errors='replace') as f:
            lines = f.read().splitlines()
    except OSError:
        return out
    out['tree'] = minimizer_tree(lines)
    out['blocks'] = blocks_of(lines)
    statements = []
    for path in sorted(_glob.glob(os.path.join(directory, 'rotor_lagrangian*.txt'))):
        try:
            with open(path, encoding='utf-8', errors='replace') as f:
                whole = f.read()
        except OSError:
            continue
        name = os.path.basename(path)[len('rotor_lagrangian'):-len('.txt')].lstrip('_')
        # each manifold's statement in turn: L = ... or R = ..., ending at its state line
        parts = re.split(r'(?m)^(?=[LR] = )', whole)
        for k, part in enumerate(p for p in parts if p.strip()):
            st = statement_of(part)
            st['scenario'] = name
            st['manifold'] = k
            statements.append(st)
    if statements:
        out['statements'] = statements
    return out


def rotor_results(records, log):
    """The rotor's results as declared_results gives them, each series over the instants of a record march
    or monitor taken at a stride where it is longer than Limits.series values, the stride recorded, and
    each value of a series given to Limits.digits significant digits; the records hold every digit. The
    records of the scene, of the bodies' motion, of the joints' loads and of the blades' fields, written
    at every instant, are thinned over the instants by the stride of the march and packed: each series
    of a body or a joint over the instants, and each list of a blade's values at its points or its nodes
    at one instant, is given as packed gives it, Limits.digits significant digits of its largest value;
    the other numbers to Limits.digits significant digits."""
    out = declared_results(records, log)
    try:
        out['structure'] = rotor_structure(os.path.dirname(log), log)
    except (OSError, ValueError, IndexError):
        pass
    rounded = lambda x: float('%.*g' % (Limits.digits, x)) if isinstance(x, float) else x
    deep = lambda v: [deep(x) for x in v] if isinstance(v, list) else rounded(v)
    n = 0
    for kind in ('march', 'monitor'):
        for r in out['records'].get(kind, []):
            n = len(r.get('angle', r.get('values', [])))
            stride = math.ceil((n - 1) / (Limits.series - 1)) if n > Limits.series else 1
            for k, v in r.items():
                if isinstance(v, list) and len(v) == n:
                    r[k] = [rounded(x) for x in v[::stride]]
            if stride > 1:
                r['stride'] = stride
    for r in out['records'].get('scene', []):
        for k, v in r.items():
            r[k] = deep(v)
    for kind in ('body', 'joint', 'field'):
        for r in out['records'].get(kind, []):
            stride = 1
            for k, v in r.items():
                if not isinstance(v, list) or not v:
                    continue
                if kind == 'field' and (k.startswith('points_') or k.startswith('nodes_')):
                    stride = math.ceil((len(v) - 1) / (Limits.series - 1)) if len(v) > Limits.series else 1
                    r[k] = [packed(x, Limits.digits) for x in v[::stride]]
                elif kind != 'field' and isinstance(v[0], list):
                    stride = math.ceil((len(v[0]) - 1) / (Limits.series - 1)) if len(v[0]) > Limits.series else 1
                    r[k] = [packed(x[::stride], Limits.digits) for x in v]
                elif kind != 'field' and isinstance(v[0], (int, float)) and len(v) > 1:
                    stride = math.ceil((len(v) - 1) / (Limits.series - 1)) if len(v) > Limits.series else 1
                    r[k] = packed(v[::stride], Limits.digits)
                else:
                    r[k] = deep(v)
            if stride > 1:
                r['stride'] = stride
    return out


# the declaring programs, by the service's name of each
PROGRAMS = {
    'airfoil': Declared('airfoil', 'pitching_plunging_airfoil', {'instants': 201, 'spans_around': 12,
                                                                 'spans_out': 12},
                        airfoil_designs, airfoil_results),
    'cantilever': Declared('cantilever', 'cantilever_topology', {'spans': 32, 'material': 16},
                           lambda values, entries: True, declared_results, images=True),
    'stem': Declared('stem', 'flower_stem', {'spans': 48, 'elements': 32}, stem_designs, declared_results),
    'van_der_pol': Declared('van_der_pol', 'van_der_pol_studies', {}, lambda values, entries: False,
                            declared_results, instants=van_der_pol_instants,
                            scenarios=lambda values: [values['study']]),
    'flight': Declared('flight', 'flight_dynamics', {}, lambda values, entries: False, declared_results,
                       instants=flight_instants),
    'satellite': Declared('satellite', 'satellite_dynamics', {}, lambda values, entries: False, declared_results,
                          instants=flight_instants),
    # the four simulators: each program at a tier of its fidelity, A one rigid body (bodies=one), B rigid
    # parts on joints (bodies=parts)
    'flight_a': Declared('flight_a', 'flight_dynamics', {}, lambda values, entries: False, declared_results,
                         instants=flight_instants, fixed={'bodies': 'one'}),
    'flight_b': Declared('flight_b', 'flight_dynamics', {}, lambda values, entries: False, declared_results,
                         instants=flight_instants, fixed={'bodies': 'parts'}),
    'satellite_a': Declared('satellite_a', 'satellite_dynamics', {}, lambda values, entries: False,
                            declared_results, instants=flight_instants, fixed={'bodies': 'one'}),
    'satellite_b': Declared('satellite_b', 'satellite_dynamics', {}, lambda values, entries: False,
                            declared_results, instants=flight_instants, fixed={'bodies': 'parts'}),
    'rotor': Declared('rotor', 'rotorcraft_dynamics', {'span_points': Limits.span_points}, rotor_designs,
                      rotor_results, instants=rotor_instants, scenarios=rotor_scenarios,
                      staged=(os.path.join(INSTALLED, 'rotor_bodies.txt'),),
                      texts={'meshes': lambda: Limits.meshes}),
}


def declared(key):
    """The declaring program the page names."""
    if key not in PROGRAMS:
        raise ToolError('program is one of %s; the page gives %s.' % (', '.join(PROGRAMS), str(key)[:40]))
    return PROGRAMS[key]


def installed(p):
    """The time at which the executable a declaring program runs was installed, as its file states it: a
    program rebuilt elsewhere reaches the service only once its executable is copied here."""
    return time.strftime('%Y-%m-%d %H:%M:%S %Z', time.localtime(os.stat(p.executable).st_mtime))


def setup_of(key):
    """A declaring program's entries, the time its executable was installed and the service's limits on
    the size of its runs; for a program with entries of text, the names of those the service serves
    (texts), each of which a page may set to a value other than its default for the service's own text."""
    p = declared(key)
    limits = {**p.most, 'hours': Limits.hours, 'images': p.most_images()}
    if p.instants:
        limits['instants'] = Limits.instants
    if p.texts:
        limits['texts'] = [name for name, served in p.texts.items() if served()]
    return {**p.entries(), 'installed': installed(p), 'limits': limits}


def images_of(p, given):
    """The coarray images of a run, the service's entry images of a setup: a whole number from 1 to the most
    the program and the machine permit; absent, 1."""
    images = given.pop('images', 1)
    most = p.most_images()
    if isinstance(images, float) and images.is_integer():
        images = int(images)
    if isinstance(images, bool) or not isinstance(images, int) or not 1 <= images <= most:
        raise ToolError('images is a whole number from 1 to %d for the %s on this machine; the page gives %s.'
                        % (most, p.key, str(images)[:40]))
    return images


def start_declared(runs, key, setup):
    """Check a declaring program's setup, write it and start the program on it: its build of one image,
    or with images above 1 its coarray build on that many images by mpiexec."""
    p = declared(key)
    given = dict(setup or {})
    images = images_of(p, given)
    values, size = checked_arguments(p, given)
    text = setup_text(values)
    argv = [p.executable, 'setup.txt'] if images == 1 else [MPIEXEC, '-np', str(images), p.parallel, 'setup.txt']
    run = runs.start({**size, 'installed': installed(p), 'images': images}, text, program=key, argv=argv,
                     staged=p.staged)
    return {**status_of(run), 'setup': text}


DATA_ARRAY = re.compile(r'<DataArray([^>]*)>(.*?)</DataArray>', re.S)
NAME = re.compile(r'\bName="(\w+)"')


def drawing(path):
    """The points, the cells and the point fields of one of the airfoil's ascii .vtu files."""
    with open(path, encoding='utf-8', errors='replace') as f:
        text = f.read()
    points = re.search(r'<Points>\s*<DataArray[^>]*>(.*?)</DataArray>', text, re.S)
    arrays = {}
    for m in DATA_ARRAY.finditer(text):
        name = NAME.search(m.group(1))
        if name:
            arrays[name.group(1)] = m.group(2)
    xyz = [float(v) for v in points.group(1).split()]
    connectivity = [int(v) for v in arrays['connectivity'].split()]
    offsets = [int(v) for v in arrays['offsets'].split()]
    cells, first = [], 0
    for last in offsets:
        cells.append(connectivity[first:last])
        first = last
    fields = {name: [float(v) for v in arrays[name].split()] for name in ('rho', 'u', 'v', 'p', 'cp')
              if name in arrays}
    return {'x': xyz[0::3], 'y': xyz[1::3], 'cells': cells, 'fields': fields}


def significant(v, digits=5):
    return float('%.*g' % (digits, v))


def quick_records(executable, arguments, setup=None, timeout=30):
    """The records of a short run of an installed program in a directory of its own, removed after: its
    arguments name=value on the command line, or setup the text of setup.txt; the program's refusal, its
    ERROR STOP line, a ToolError. The records file is the one the program writes, *.jsonl."""
    with tempfile.TemporaryDirectory() as directory:
        argv = [executable] + list(arguments)
        if setup is not None:
            with open(os.path.join(directory, 'setup.txt'), 'w') as f:
                f.write(setup)
            argv.append('setup.txt')
        out = subprocess.run(argv, cwd=directory, stdin=subprocess.DEVNULL, capture_output=True, timeout=timeout)
        if out.returncode != 0:
            lines = (out.stderr + out.stdout).decode(errors='replace').splitlines()
            reason = [l.replace('ERROR STOP', '').strip() for l in lines if 'ERROR STOP' in l]
            raise ToolError('The program refused: %s' % (reason[0][:300] if reason else 'exit %d' % out.returncode))
        files = [f for f in os.listdir(directory) if f.endswith('.jsonl')]
        if not files:
            raise ToolError('The program wrote no records.')
        with open(os.path.join(directory, files[0])) as f:
            return [json.loads(line) for line in f if line.strip()]


# ---------------------------------------------------------------------------
# The runs.
# ---------------------------------------------------------------------------

RUN_ID = re.compile(r'^\d{8}-\d{6}-[0-9a-f]{6}$')


class Run:
    def __init__(self, directory, record):
        self.directory, self.record = directory, record
        self.process, self.progress, self.results = None, Progress(), None

    @property
    def id(self):
        return self.record['id']

    @property
    def program(self):
        return self.record.get('program', 'rotorcraft')

    @property
    def log(self):
        name = 'rotorcraft_dynamics' if self.program == 'rotorcraft' else PROGRAMS[self.program].name
        return os.path.join(self.directory, name + '.log')

    def save(self):
        path = os.path.join(self.directory, 'run.json')
        with open(path + '.part', 'w') as f:
            json.dump(self.record, f, indent=1)
        os.replace(path + '.part', path)


class Runs:
    """The runs directory: one run at a time, each in a directory of its own."""

    def __init__(self, root):
        self.root, self.lock, self.runs = root, threading.Lock(), {}
        os.makedirs(root, exist_ok=True)
        for name in sorted(os.listdir(root)):
            path = os.path.join(root, name, 'run.json')
            if RUN_ID.match(name) and os.path.isfile(path):
                with open(path) as f:
                    record = json.load(f)
                run = Run(os.path.join(root, name), record)
                # a run the service left behind is ended: it has no watcher
                if record['state'] == 'running':
                    if ours(record.get('pid'), launcher=record.get('images', 1) > 1):
                        try:
                            os.killpg(record['pid'], signal.SIGTERM)
                        except ProcessLookupError:
                            pass
                    record['state'], record['ended'] = 'interrupted', time.time()
                    run.save()
                self.runs[name] = run

    def active(self):
        return next((r for r in self.runs.values() if r.record['state'] == 'running'), None)

    def find(self, run_id):
        if not run_id:
            run = self.active() or (self.runs[max(self.runs)] if self.runs else None)
            if run is None:
                raise ToolError('No run has been started.')
            return run
        if not RUN_ID.match(run_id) or run_id not in self.runs:
            raise ToolError('No run has the id %s.' % run_id[:40])
        return self.runs[run_id]

    def start(self, size, setup, program, argv, staged=()):
        """Start a declaring program in a directory of its own with the command line argv, its setup
        written there as setup.txt and the files staged copied beside it."""
        with self.lock:
            busy = self.active()
            if busy:
                raise ToolError('The run %s is still running; one run goes at a time.' % busy.id)
            run_id = time.strftime('%Y%m%d-%H%M%S') + '-' + secrets.token_hex(3)
            directory = os.path.join(self.root, run_id)
            os.makedirs(directory)
            with open(os.path.join(directory, 'setup.txt'), 'w') as f:
                f.write(setup)
            for path in staged:
                shutil.copyfile(path, os.path.join(directory, os.path.basename(path)))
            record = {'id': run_id, 'program': program, 'state': 'running', 'started': time.time(),
                      'ended': None, 'exit_code': None, 'limit_s': Limits.hours * 3600.0, **size}
            run = Run(directory, record)
            log = open(run.log, 'wb')
            run.process = subprocess.Popen(argv, cwd=directory, stdin=subprocess.DEVNULL, stdout=log,
                                           stderr=subprocess.STDOUT, start_new_session=True, close_fds=True)
            log.close()
            record['pid'] = run.process.pid
            run.save()
            self.runs[run_id] = run
            threading.Thread(target=self.watch, args=(run,), daemon=True).start()
            return run

    def watch(self, run):
        """Wait for the program; stop it at the time limit."""
        try:
            code = run.process.wait(timeout=run.record['limit_s'])
            state = 'finished' if code == 0 else 'failed'
        except subprocess.TimeoutExpired:
            self.kill(run)
            code, state = run.process.wait(), 'timed out'
        with self.lock:
            if run.record['state'] == 'running':
                run.record['state'] = state
            run.record['exit_code'], run.record['ended'] = code, time.time()
            run.save()

    def kill(self, run):
        try:
            os.killpg(run.process.pid, signal.SIGTERM)
            run.process.wait(timeout=10)
        except subprocess.TimeoutExpired:
            os.killpg(run.process.pid, signal.SIGKILL)
        except ProcessLookupError:
            pass

    def stop(self, run):
        with self.lock:
            if run.record['state'] != 'running' or run.process is None:
                raise ToolError('The run %s is not running; it is %s.' % (run.id, run.record['state']))
            run.record['state'] = 'stopped'
        self.kill(run)
        with self.lock:
            run.record['exit_code'], run.record['ended'] = run.process.poll(), time.time()
            run.save()


def ours(pid, launcher=False):
    """Whether the process pid runs one of the programs, or with launcher the launcher of their coarray
    builds."""
    programs = tuple(p.executable for p in PROGRAMS.values())
    if launcher and MPIEXEC:
        programs += (os.path.realpath(MPIEXEC),)
    try:
        return bool(pid) and os.readlink('/proc/%d/exe' % pid).startswith(programs)
    except OSError:
        return False


def status_of(run):
    r = run.record
    run.progress.read(run.log)
    p = run.progress
    # the airfoil marches one block per instant, its first instant one block; the other declaring
    # programs state their blocks in the line (march) over n blocks
    if run.program == 'airfoil' and p.per_march is None:
        p.per_march = r['instants']
    marches = None if r.get('optimizing') else len(r['scenarios'])
    ended = r['ended'] or time.time()
    return {
        'id': r['id'], 'program': run.program, 'state': r['state'], 'exit_code': r['exit_code'],
        'elapsed_s': round(ended - r['started'], 1), 'limit_s': r['limit_s'],
        'instants': r['instants'], 'scenarios': r['scenarios'], 'optimizing': r.get('optimizing', False),
        'arguments': r.get('arguments'), 'installed': r.get('installed'), 'images': r.get('images', 1),
        'design_iterates': p.iterates,
        'marches_begun': p.marches, 'marches_expected': marches,
        'blocks_done': p.blocks, 'blocks_per_march': p.per_march,
        'phase': p.phase, 'sweeps': p.sweeps, 'sweep_blocks': p.sweep_blocks, 'expansions': p.expansions,
        'adjoint_sweep': (p.adjoint - 1) // p.per_march + 1 if p.adjoint and p.per_march else 0,
        'adjoint_blocks': (p.adjoint - 1) % p.per_march + 1 if p.adjoint and p.per_march else 0,
        'blocks_expected': p.per_march * marches if (p.per_march and marches) else None,
        'last_line': p.last[-200:],
    }


# ---------------------------------------------------------------------------
# The server.
# ---------------------------------------------------------------------------

def server(args, runs, secret):
    hosts = ['127.0.0.1:*', 'localhost:*', '[::1]:*'] + [h for h in args.host_name]
    security = TransportSecuritySettings(enable_dns_rebinding_protection=True, allowed_hosts=hosts,
                                         allowed_origins=['https://claude.ai', 'https://claude.com'])
    # the shape functions of a blade, by their arguments, while the program installed is the same
    shape_cache = {}
    # the motion of a van der Pol setup, by its setup text, while the program installed is the same
    preview_cache = {}
    mcp = FastMCP('rotorcraft', host=args.listen, port=args.port, stateless_http=True, json_response=True,
                  streamable_http_path='/%s/mcp' % secret, transport_security=security)

    @mcp.tool(annotations=ToolAnnotations(title='The setup of a program', readOnlyHint=True,
                                          openWorldHint=False))
    def program_setup(program: str) -> dict[str, Any]:
        """The entries of a program's setup, as the program declares them. program is rotor (the rotor of
        a rotorcraft), flight (the flight of a rigid aircraft), satellite (the flight of a rigid spacecraft
        in orbit), the four simulators, each of those two at a tier of its fidelity with the entry bodies
        fixed by the service (flight_a and satellite_a: one rigid body, the parts its mass properties;
        flight_b: each control surface a rigid body on its hinge; satellite_b: each reaction wheel a rigid
        body on its axle), airfoil (the pitching and plunging airfoil), cantilever (the material of a cantilever),
        stem (the stem of a flower) or van_der_pol (the studies of the van der Pol oscillator in the paper
        on graph time integrators). For each entry, its name, its group, its kind (real,
        integer, choice, points, text), its default, its bounds (low, high, open_low, open_high, step) or
        its choices, the choice of another entry under which alone it applies, and its meaning. An entry
        of points also has its dimension, the bounds low and high of each coordinate, and the least and
        the most number of points. An entry of text is the service's: a value other than its default is
        replaced by the service's own text, and refused where the service has none (the rotor's meshes,
        the directory of the bodies' meshes, which the service serves when it is started with one). The
        entries are read again whenever the program is installed anew. Also the service's limits on the
        size of a run: the most value of an entry, by its name, the most instants of a scenario where no
        entry states them (the rotor's revolutions * steps of each interval, + 1), the hours of a run, the most coarray
        images of a run (images: the processors the service may use where the program's coarray build is
        installed, else 1), and for a program
        with entries of text the names of those the service serves (texts); and installed, the time at
        which the executable the service runs was installed (a program rebuilt elsewhere reaches the
        service only once its executable is copied into the directory programs beside the service)."""
        return setup_of(program)

    @mcp.tool(annotations=ToolAnnotations(title='Start a run of a program', readOnlyHint=False,
                                          destructiveHint=False, idempotentHint=False, openWorldHint=False))
    def start_program_run(program: str, setup: dict[str, Any] | None = None) -> dict[str, Any]:
        """Start a program that declares its setup. setup maps the names of program_setup's entries to
        values; an entry not named takes its default. setup may also give images, the service's own entry:
        the coarray images of the run, a whole number from 1 to program_setup's limit images (1 by default).
        With images above 1 the service runs the program's coarray build by mpiexec.mpich -np images; the
        program writes its log and its records from image 1 alone. Each design is found by the design iteration of the
        library: at each iterate a march at the design, the gradient from one reverse sweep and the BFGS
        update, under the design's inequalities. It takes at most design_iterations iterates (50); where
        it ends there short of its tolerance the program reports the last design it accepted, its
        multipliers those of that iterate and not the rates of J, and the record response has ended =
        most_iterates, else stationary.

        airfoil: as start_airfoil_run.

        rotor: the rotor of komahanb/rotorcraft-optimization, 26 bodies and 35 joints, the hub turning at
        speed (109.12 rad/s) and the push rods at rod_rate of it. The march is the intervals in turn, a
        row each of intervals, as many as the march has: its scheme (bdf, adams or dirk), order,
        revolutions and steps a revolution, for example [["bdf", 2, 1, 12], ["dirk", 3, 1, 24]]; start
        chooses the steps near t = 0 (lower_orders or dirk), and blocks a step or a revolution a block. The
        solver entries (newton_*, continued, equilibrated, singular_tolerance, block_triangular, gmres_*)
        and the blades' material (density, modulus, poisson) are entries too. The
        blade at each azimuth (blade_0, blade_90, blade_180, blade_270) is rigid, a beam, a plate or a
        solid, each flexible blade on a manifold of its own discretized by its method (finite_element or
        isogeometric) and degree, the manifolds joined. Each scenario of yes (collective, longitudinal,
        lateral, custom, the last by the three amplitudes of rod_amplitude) moves the swashplate by the push
        rods and is marched in turn. With strips above 0 the
        thickness of each strip of the beams and the plates is a design coordinate, shared by them or each
        blade's own (each_blade). study states what is attached to the laws: physics, the laws alone, each
        strip's thickness pinned; sensitivity, the pins kept and the functions attached, giving the
        derivatives of the mass and of ks, the smooth maximum of the failure index over the flexible blades,
        by the expansion and by one reverse sweep; optimization, the pins removed, finding the least mass
        with ks at most one, each strip within least_thickness and greatest_thickness and adjacent strips
        within smoothness. sensitivity and optimization need strips and a beam or a plate. thickness is a list of points of one
        coordinate, the thickness of each strip, the first that of a rigid blade, a solid and a blade
        without strips. A refusal that reads several entries is the program's: the run ends at once and
        run_results states it (refused). The run's directory receives the rotor's bodies,
        rotor_bodies.txt, beside setup.txt.

        cantilever: the material of a cantilever, the rectangle [0, 2] x [0, 1] clamped at x = 0 and loaded
        downward on a band about the middle of x = 2, an elastic solid in plane stress whose stiffness is
        E_min + (1 - E_min) rho^3. The density rho is a spline field of degree 2 over the region, a density
        coefficient c_ij in [0, 1] weighting each function; material sets the design mesh, material spans
        along x and half as many along y; no filter, so one span sets the smallest feature. J, the work the
        load does, is least under the volume law: the integral of rho is at most fraction of the region,
        paired with Lambda >= 0, the rate at which J falls for each unit of material added. spans (a
        multiple of 8) sets the analysis mesh along x. hessian = newton takes the hessian by the expansion along each density coefficient in the place
        of the BFGS update. material_design = rate pins each c_ij at fraction, paired with pi_ij =
        -dJ/dc_ij, so that the design takes no step.

        stem: the stem of a flower, a column of spans each of its own radius r_k from the ground to its
        head, its weight and the head's borne along it, clamped at the foot and free at the head. The
        margin lambda_b is the multiple of the weight at which it buckles, the least eigenvalue of
        (EI theta')' + lambda_b N theta = 0 on linear elements (elements a span). With analysis = design
        the volume is least under the laws: margin at least safety, paired with mu_b, and the stress at the
        foot of each span from the head's weight and the moment of the wind's drag on the head (wind_speed,
        drag_coefficient, air_density, head_radius) at most stress_most, paired with mu_k; the uniform stem
        first, then a radius to each span from it, and the saving of volume. With analysis = margin the
        stem of one radius (radius in m; 0: r_s, at which the head alone buckles at safety times its
        weight) reports its margin and the rate of the margin along each span's radius.

        flight: the flight of a rigid aircraft whose skins are NURBS, trimmed level at the speed stated
        (its pitch, a constant deflection of the elevator and the thrust the design of a Lagrangian on the
        first two steps, its laws that nothing accelerates), then flown through the controls' pulses and
        its incidents, a stretch of a lifting surface or of a control lost, in phases.

        satellite: the flight of a rigid spacecraft in orbit whose skins are NURBS, the mirror of flight:
        a bus, two solar panels, point masses (a thruster, a payload, a gravity-gradient boom's tip) and
        three reaction wheels, bodies on revolute joints to the bus, each the equivalent wheel of a larger
        axial moment and a slower spin; in the Earth's gravity (point mass, J2, gravity gradient) and an
        exponential atmosphere turning with it, with a storm on its density. It starts from the orbital
        elements stated, trimmed at the torque-equilibrium attitude where it points at the Earth (yaw,
        pitch and roll the design, its laws that nothing accelerates, its objective the drag), and flies
        through the torquers' pulses, the burn, the wheels' motors' pulses and its incidents: a stretch of
        a solar panel lost, a control failed or stuck on, a wheel's motor failed, in phases.

        van_der_pol: the studies of Sections IV and V of Boopathy's paper on graph time integrators, of
        q_tt - nu (1 - q^2) q_t + q = 0, q(0) = q_0, q_t(0) = q_t_0, and F = integral over [0, T] of
        nu q^2 / 2, g_k its k-th derivative along nu at nu (1). study: verification (IV.A), g_k for k up to
        derivatives at step by the adjoint (the expansion of the pin's reaction), the tangent (the
        expansion of the state) and central differences of g_(k-1) at nu +- difference_steps(k);
        primal_order (IV.B), F at each of primal_steps and the order of three successive steps by
        differences of F; derivative_order (IV.C), g_k at each of derivative_steps and at reference_step and
        the order of successive steps; windows (V), the windows in turn, a row each of windows, as many as
        the march has: scheme, order, step and end, by default V.A's with SDIRK-4 in every window,
        [["dirk", 4, 0.025, 0.5], ["bdf", 4, 0.02, 1], ["adams", 4, 0.0125, 1.5]] giving V.B's, history whether a multistep window reads the instants before it (across) or its own
        (within); optimization, the pin of nu removed and the energy J = integral of (q^2 + q_t^2) / 2
        attached, whose stationarity chooses nu where dJ/dnu = 0 (record design: nu_0, nu, energy_0,
        energy, gradient_0, gradient; motion at nu_0 and at nu, each with its nu). Families: dirk of order 2 or 3 (Alexander) or 4 (SDIRK-4 of Hairer and Wanner), bdf and
        adams (Adams-Moulton) of order 1 to 6, start the steps near t = 0 of a multistep family. The
        library keeps stiffly accurate tableaux alone, so the paper's implicit midpoint and Crouzeix rows
        are not offered. A step that does not divide its span, a DIRK of an order other than 2, 3 and 4,
        and a window after one of none stop the program with the reason.

        One run goes at a time. Returns the run's id and the setup written."""
        return start_declared(runs, program, setup)

    @mcp.tool(annotations=ToolAnnotations(title='The setup of the pitching and plunging airfoil',
                                          readOnlyHint=True, openWorldHint=False))
    def airfoil_setup() -> dict[str, Any]:
        """The entries of the airfoil's setup, as the program declares them: program_setup('airfoil'). Its
        groups are physics, section, discretization, shape, design, objective and structure. Also the
        service's limits on the size of a run."""
        return setup_of('airfoil')

    @mcp.tool(annotations=ToolAnnotations(title='Start a run of the pitching and plunging airfoil',
                                          readOnlyHint=False, destructiveHint=False, idempotentHint=False,
                                          openWorldHint=False))
    def start_airfoil_run(setup: dict[str, Any] | None = None) -> dict[str, Any]:
        """Start pitching_plunging_airfoil: a section on two springs and two dampers in a stream, its plunge
        h and pitch alpha marched with the laws of the air (model: euler, or navier_stokes with reynolds and
        prandtl) by dirk(3) and splines of degree 2. setup maps the names of airfoil_setup's entries to
        values; an entry not named takes its default. Each motion is free, locked or prescribed
        (plunge_motion, pitch_motion; a sine of amplitude and frequency about its value at rest), a pinned
        motion reporting the reaction of its pin. With shape = drawn the wall is the spline of degree 2 of
        the points of wall, a list of [x, y] in chords. The design: with camber_bound or thickness_bound
        above 0 the wall's shape; with <parameter>_design = rate a parameter of the section (mass_ratio,
        frequency_ratio, reduced_speed, plunge_damping, pitch_damping) pinned at its value, reporting the
        rate of J along it; with = free that parameter within <parameter>_least and _most. The BFGS update
        finds the design at which the objective is least or most (objective, sense), under the limits the
        setup states on any quantity (<quantity>_law, _most, _least): pitch_response, plunge_response,
        mean_lift, mean_moment, section_area, harvested_power (the mean of the dampers' power) and
        drive_power (the mean of the pins' power), each over the window after average_from. With
        structure = elastic the section is then solved as an elastic solid clamped at a spar and loaded by
        the air's pressure. The design iteration takes at most design_iterations iterates (50); where it
        ends there short of its tolerance the run reports the last design it accepted, and the record
        response has ended = most_iterates. start_program_run('airfoil', setup). One run goes at a time.
        Returns the run's id and the setup written."""
        return start_declared(runs, 'airfoil', setup)

    @mcp.tool(annotations=ToolAnnotations(title='The state of a run', readOnlyHint=True, openWorldHint=False))
    def run_status(id: str = '') -> dict[str, Any]:
        """The state of a run: running, finished, failed, stopped, timed out or interrupted; the time it has
        taken; the blocks of instants marched. With no id, the run going now, else the last run, else
        the state none."""
        if not id and not runs.runs:
            return {'id': None, 'state': 'none'}
        return status_of(runs.find(id))

    @mcp.tool(annotations=ToolAnnotations(title='The results of a run', readOnlyHint=True, openWorldHint=False))
    def run_results(id: str = '', tail: int = 40) -> dict[str, Any]:
        """The results of a run. Of a run of the rotorcraft by its namelist, which the service started
        before the rotor declared its setup, under reports: for each scenario, the monitored quantities
        over the instants (the least and the hub's angle there, the mean, the greatest and its angle) and
        the report's other lines. Of the airfoil, from its records: the setup received, h, alpha, the lift, the
        moment and the reaction of each pinned motion at each instant; each quantity with its law, bounds
        and multipliers; with the shape the design, the wall's control points each with the coordinates
        that move it and its rate along each (y = y0 + sum of rate * s_k), J, and the design found with each
        coordinate's name, chord station and bound; each released parameter of the section, its value
        given and found and the multiplier of its pin (pi, the rate of J) or of its bounds; with an elastic
        section, its lift by the pressure, the displacement of the tail and the nose and the root mean
        square of the von Mises stress, and with a design the laws of its net; any other record by its
        kind; how the design iteration ended (ended). From its log, J and the design s at each iterate, the
        iterates so far while it runs, kappa and the notes of the solver and of the design iteration. Of
        the cantilever and the stem, under the program's name: every record by its kind in the order
        written (records), and from the log the iterates, the iterations and the notes as the airfoil's,
        each iterate with the minimization it belongs to (the stem finds the uniform stem, 1, then the
        stem of a radius to each span, 2). Of van_der_pol, under van_der_pol, its records the same way:
        setup; window (k, scheme, order, step, start, end, steps); with verification and windows,
        derivative, one a k (k, adjoint, tangent, difference, difference_step, adjoint_tangent = |A - B| /
        |B|, adjoint_difference = |A - C| / |C|; k = 0 the tangent F alone), and motion (t, q, q_t, lambda
        the multiplier of the motion law, q_nu = dq/dnu, at each instant); with primal_order, refinement
        (h, instants, F) and order (slopes); with derivative_order, reference (h, g), refinement (h,
        instants, g, error) and order (k, slopes). The cantilever's records: setup; response (J, the fraction of the
        region filled, Lambda, sum_pi where pinned, ended); control, a record for each density coefficient (i,
        j, c, Lambda_w, mu_void, mu_solid, rate where pinned or with newton); material (columns 40, rows 20,
        length, depth, rho at the centres of the cells, row by row from y = 0). The stem's records: setup;
        with analysis = design, uniform (radius, volume, lambda_b, mu_b, ended), response (volume, saving,
        lambda_b, mu_b, ended) and span, a record for each span (k, foot, radius, stress, mu); with margin,
        margin (radius, lambda_b) and span (k, foot, rate, the rate of the margin along the span's radius).
        Of the flight and the satellite, under the program's name, every record by its kind in the order
        written (records), and the log's lines. The satellite's: planet (gravitational_parameter,
        equatorial_radius, j2, rate, angle); spacecraft (mass, centre, inertia, panels, areas, spans); trim (yaw,
        pitch, roll in radians); instant, at most 601 at a stride (t, place, velocity in the axes of the
        Earth's centre, euler, rates, altitude, speed, energy, power, wheel_speeds in rpm, and with
        incidents work and departed); incident (part, time, from, to, the spacecraft after it, energy_before,
        energy_after, departed); balance (energy_change, work, largest_difference, and with incidents
        departed). Its setup's record first, as every declaring program's.
        Of the rotor, under rotor, every record by its kind in the order written (records), each but setup
        with its scenario and, where two designs are compared, design (initial or optimized): march, one a
        report, the models, the hub's angle at each instant in degrees (angle), energy and hub_defect, with
        rigid blades drivers_work, energy_less_work, frame (the largest force of the frame, N) and pairs and
        balance relative to it, with flexible blades tip_blade (the azimuth of the first flexible blade)
        and its tip_u, tip_v, tip_w and for a beam tip_phi at each instant; functions (mass, ks, peak, and
        with each_blade blades, blade_ks and blade_peak); sensitivity, one a design coordinate (coordinate,
        mass, ks_expansion, ks_reverse, and with each_blade blade_ks); design (coordinates, thickness,
        mu_ks); monitor, one a monitored quantity (name, unit, least, least_at, mean, greatest,
        greatest_at, and values at each instant); scene, once before the first report (bodies, centres,
        masses, meshes and mesh_turns, each mesh's turn to its body's reference, T by rows then the
        shift; blades, models and boxes, the eight corners of each blade's box; marks,
        mark_bodies and mark_points, the root and the tip of each blade on the body that bears it; parts,
        part_bodies, part_roots and part_axes; joints, joint_bodies, joint_others and joint_kinds, p for a
        condition on a point and d for one on a direction or a rotation); body, one a body (name; u, v and
        a of its centre in the ground's axes, e its Euler parameters, w and dw in its own axes, T and V, at
        each instant; motion_multiplier, its adjoint, where the solution has multipliers; u_along_<d> and
        e_along_<d> where the design is expanded); joint, one a joint (name; f its force on its first body,
        P its rate of work and l the reaction of each condition, at each instant); field, one a flexible
        blade (blade, model, method, degree, host, root, axes, coordinates, points, nodes, stored, fields
        and units; points_<f> and nodes_<f>, at each instant a list of the values at the points or at the
        nodes; points_<f>_along_<d> and nodes_<f>_along_<d>, with designs, where the design is expanded;
        points_deformation_<f>, with adjoint, the multiplier of the rows of each field). A series over the
        instants longer than the service's limit (721 values) is taken at a stride, recorded as stride, the
        same in every series of a run, and each value of a series is given to seven significant digits, the
        records holding every digit. Each series of a body or a joint over the instants, and each list of a
        field at one instant, is packed as [e, s]: each value 10^e times an integer, e such that the largest
        value has seven significant digits, and s the integers' second differences, each a zigzag integer
        (2n, or -2n - 1 below zero) in groups of five bits from the lowest, one character a group, its
        value plus 32 where another group follows, plus 63. From the log, the iterates, the iterations, the notes and a refusal as the cantilever's. All: the
        last lines of the log. With no id, the run going now, else the last run."""
        run = runs.find(id)
        status = status_of(run)
        tail = max(0, min(int(tail), 400))
        lines = []
        if tail and os.path.exists(run.log):
            with open(run.log, 'rb') as f:
                f.seek(max(0, os.path.getsize(run.log) - 200 * tail))
                lines = f.read().decode('utf-8', 'replace').splitlines()[-tail:]
        if run.program in PROGRAMS:
            # read again while it runs, so that the page follows the design's iterates
            if run.results is None and os.path.exists(run.log):
                found = PROGRAMS[run.program].results(run.directory, run.log)
                if run.record['state'] != 'running':
                    run.results = found
            else:
                found = run.results or {}
            return {**status, run.program: found, 'tail': lines}
        if run.record['state'] != 'running' and run.results is None:
            run.results = reports(run.log) if os.path.exists(run.log) else []
        found = run.results if run.results is not None else []
        return {**status, 'reports': found, 'tail': lines}

    @mcp.tool(annotations=ToolAnnotations(title='The drawing of an airfoil run', readOnlyHint=True,
                                          openWorldHint=False))
    def airfoil_frames(id: str = '', field: str = 'cp', every: int = 1) -> dict[str, Any]:
        """The air about the section of an ended airfoil run, for an animation: the points of the drawing
        in the frame of the section and its quadrangles, once; and at every instant (every k-th with
        every = k) its time, h, alpha in degrees and the field's value at each point, five significant
        digits. field is one of rho, u, v, p and cp, the pressure coefficient. A point X of the stream's
        axes is (0, -h) + R(alpha) (x, y), R = [cos a, sin a; -sin a, cos a]."""
        run = runs.find(id)
        if run.program != 'airfoil':
            raise ToolError('The run %s is of the %s; it draws no air.' % (run.id, run.program))
        if run.record['state'] == 'running':
            raise ToolError('The run %s is still running; it draws the air when it ends.' % run.id)
        if field not in ('rho', 'u', 'v', 'p', 'cp'):
            raise ToolError('field is one of rho, u, v, p and cp; the page gives %s.' % field[:20])
        every = max(1, min(int(every), 1000))
        files = sorted(f for f in os.listdir(run.directory) if re.fullmatch(r'pitching_plunging_airfoil_\d{4}\.vtu', f))
        if not files:
            raise ToolError('The run %s wrote no drawing.' % run.id)
        if run.results is None:
            run.results = PROGRAMS['airfoil'].results(run.directory, run.log)
        motion = run.results['motion']
        if len(motion) != len(files):
            raise ToolError('The run %s drew %d instants and printed %d.' % (run.id, len(files), len(motion)))
        # at most Limits.frame_values values in all: a larger stride where the page's is too fine
        first = drawing(os.path.join(run.directory, files[0]))
        every = max(every, math.ceil(len(files) * len(first['x']) / Limits.frame_values))
        frames, base = [], None
        for k in range(0, len(files), every):
            d = first if k == 0 else drawing(os.path.join(run.directory, files[k]))
            if base is None:
                # the points in the frame of the section: the first drawing turned back by alpha and
                # moved up by h at its instant
                a, h = math.radians(motion[k]['alpha_deg']), motion[k]['h']
                ca, sa = math.cos(a), math.sin(a)
                xs, ys = d['x'], [y + h for y in d['y']]
                base = {'x': [significant(ca * X - sa * Y, 7) for X, Y in zip(xs, ys)],
                        'y': [significant(sa * X + ca * Y, 7) for X, Y in zip(xs, ys)],
                        'cells': d['cells']}
            frames.append({'t': motion[k]['t'], 'h': motion[k]['h'], 'alpha_deg': motion[k]['alpha_deg'],
                           'values': [significant(v) for v in d['fields'][field]]})
        return {'id': run.id, 'field': field, 'every': every, **base, 'frames': frames}

    @mcp.tool(annotations=ToolAnnotations(title='The shape functions of a blade', readOnlyHint=True,
                                          openWorldHint=False))
    def blade_shape_functions(blade: str = 'beam', method: str = 'finite_element', degree: int = 0,
                              span_points: int = 9, samples: int = 32) -> dict[str, Any]:
        """The shape functions of a flexible blade of the rotor along its span, as the rotor's blades read
        them, for the page to draw while a blade's method and degree are chosen. blade is beam, plate or
        solid; method finite_element or isogeometric; degree 0 (the rotor's default: 3 for a beam and a
        plate, 2 for a solid) or the degree; span_points the points along the span (by isogeometric,
        span_points - 1 spans); samples the samples of each cell. The program blade_shape_functions
        evaluates them by the library, on the shelf's mesh of the blade along the unit span x / L: a
        plate's and a solid's functions are the tensor products of these with those across the chord
        and the thickness. Returns basis (method, blade, degree, functions, cells, continuity, the
        functions C^continuity across the cells) and functions, each its index, jet_order (the order of
        the jet its coefficient reads at its node: 0 the value, 1 the slope; 0 for a spline), and the
        samples x and value over its support. The program refuses what the rotor's library refuses, such
        as a beam's finite element of an even degree, with the reason."""
        key = (blade, method, int(degree), int(span_points), int(samples))
        if blade not in ('beam', 'plate', 'solid') or method not in ('finite_element', 'isogeometric'):
            raise ToolError('blade is beam, plate or solid, and method finite_element or isogeometric.')
        executable = os.path.join(INSTALLED, 'blade_shape_functions')
        st = os.stat(executable)
        version = (st.st_mtime_ns, st.st_size)
        if shape_cache.get(key, (None,))[0] == version:
            return shape_cache[key][1]
        records = quick_records(executable, ['blade=' + blade, 'method=' + method, 'degree=%d' % key[2],
                                             'span_points=%d' % key[3], 'samples=%d' % key[4]])
        basis = next(r for r in records if r.get('record') == 'basis')
        functions = [{'index': r['index'], 'jet_order': r['jet_order'],
                      'x': [significant(v, 6) for v in r['x']], 'value': [significant(v, 6) for v in r['value']]}
                     for r in records if r.get('record') == 'function']
        result = {'basis': {k: v for k, v in basis.items() if k != 'record'}, 'functions': functions}
        if len(shape_cache) > 256:
            shape_cache.clear()
        shape_cache[key] = (version, result)
        return result

    @mcp.tool(annotations=ToolAnnotations(title='The motion of a van der Pol setup', readOnlyHint=True,
                                          openWorldHint=False))
    def van_der_pol_preview(setup: dict[str, Any] | None = None) -> dict[str, Any]:
        """The motion of a setup of van_der_pol, for the page to draw while the setup is edited, without a
        run: the program solved once on the setup's oscillator and march, in a directory of its own. The
        setup is that of start_program_run with program van_der_pol, checked as it is. The windows study
        marches its windows; the others march their scheme, verification at its step and the order studies
        at their finest step. Returns study, the step marched where there is one, windows (start, end,
        scheme, order, step) and motion: t, q, q_t (the velocity), lambda (the adjoint) and q_nu (the
        tangent dq/dnu) at every instant, five significant digits. Refused as the program refuses, such as
        a step that does not divide its span, with the reason."""
        p = declared('van_der_pol')
        given = dict(setup or {})
        entries = {e['name']: e for e in p.entries()['entries']}
        study = given.get('study', entries['study']['default'])
        if study in ('primal_order', 'derivative_order'):
            name = 'primal_steps' if study == 'primal_order' else 'derivative_steps'
            steps = given.get(name, entries[name]['default'])
            if not isinstance(steps, list) or not steps:
                raise ToolError('%s is a list of steps; the page gives %s.' % (name, str(steps)[:40]))
            given['step'] = min(x[0] if isinstance(x, list) else x for x in steps)
        if study != 'windows':
            given['study'] = 'verification'
        given['derivatives'] = 1
        values, size = checked_arguments(p, given)
        text = setup_text(values)
        st = os.stat(p.executable)
        version = (st.st_mtime_ns, st.st_size)
        if preview_cache.get(text, (None,))[0] == version:
            return preview_cache[text][1]
        records = quick_records(p.executable, [], setup=text)
        motion = next((r for r in records if r.get('record') == 'motion'), None)
        if motion is None:
            raise ToolError('The program wrote no motion.')
        fields = [f for f in ('t', 'q', 'q_t', 'lambda', 'q_nu') if f in motion]
        result = {'study': study, 'step': values.get('step') if study != 'windows' else None,
                  'windows': [{k: r[k] for k in ('start', 'end', 'scheme', 'order', 'step') if k in r}
                              for r in records if r.get('record') == 'window'],
                  'motion': {f: [significant(v) for v in motion[f]] for f in fields}}
        if len(preview_cache) > 128:
            preview_cache.clear()
        preview_cache[text] = (version, result)
        return result

    @mcp.tool(annotations=ToolAnnotations(title='Stop a run', readOnlyHint=False, destructiveHint=True,
                                          openWorldHint=False))
    def stop_run(id: str) -> dict[str, Any]:
        """Stop a run that is going."""
        run = runs.find(id)
        runs.stop(run)
        return status_of(run)

    return mcp


def secret_of(path):
    if not os.path.exists(path):
        fd = os.open(path, os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o600)
        with os.fdopen(fd, 'w') as f:
            f.write(secrets.token_urlsafe(32) + '\n')
    with open(path) as f:
        secret = f.read().strip()
    assert re.fullmatch(r'[A-Za-z0-9_-]{32,}', secret), 'the secret file holds one token'
    return secret


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--listen', default='127.0.0.1', help='the address to listen on')
    parser.add_argument('--port', type=int, default=8765)
    parser.add_argument('--host-name', action='append', default=[],
                        help='a public host name the requests arrive with, e.g. machine.tailnet.ts.net')
    parser.add_argument('--runs', default=os.path.join(HERE, 'runs'), help='the directory of the runs')
    parser.add_argument('--hours', type=float, default=Limits.hours, help='the time limit of a run')
    parser.add_argument('--instants', type=int, default=Limits.instants, help='the most instants of a run')
    parser.add_argument('--meshes', default='', help='the directory of the bodies\' meshes; none, no drawing')
    for key, p in PROGRAMS.items():
        parser.add_argument('--' + key, default=p.executable, help='the executable of the %s' % p.name)
    airfoil = PROGRAMS['airfoil'].most
    parser.add_argument('--airfoil-spans', type=int, default=airfoil['spans_around'],
                        help='the most spans of an airfoil patch along the wall or out to the box')
    parser.add_argument('--airfoil-instants', type=int, default=airfoil['instants'],
                        help='the most instants of an airfoil run')
    parser.add_argument('--most', action='append', default=[], metavar='PROGRAM.ENTRY=N',
                        help='the most value of an entry of a declaring program, e.g. stem.spans=96')
    args = parser.parse_args()
    airfoil['spans_around'] = airfoil['spans_out'] = args.airfoil_spans
    airfoil['instants'] = args.airfoil_instants
    for key, p in PROGRAMS.items():
        p.executable = os.path.realpath(getattr(args, key))
        if not os.access(p.executable, os.X_OK):
            sys.exit('the program is not installed: %s' % p.executable)
        for path in p.staged:
            if not os.path.isfile(path):
                sys.exit('a file a run of %s reads is not installed: %s' % (p.name, path))
        p.entries()
    for most in args.most:
        m = re.fullmatch(r'(\w+)\.(\w+)=(\d+)', most)
        if not m or m[1] not in PROGRAMS or m[2] not in {e['name'] for e in PROGRAMS[m[1]].entries()['entries']}:
            sys.exit('--most names an entry of a declaring program, e.g. stem.spans=96: %s' % most)
        PROGRAMS[m[1]].most[m[2]] = int(m[3])
    Limits.hours, Limits.instants = args.hours, args.instants
    Limits.meshes = os.path.abspath(args.meshes) if args.meshes else ''
    if Limits.meshes and not os.path.isdir(Limits.meshes):
        sys.exit('no directory %s' % Limits.meshes)
    secret = secret_of(os.path.join(HERE, 'secret'))
    runs = Runs(os.path.abspath(args.runs))
    mcp = server(args, runs, secret)
    for host in ['%s:%d' % (args.listen, args.port)] + args.host_name:
        scheme = 'http' if host.startswith(('127.', 'localhost')) else 'https'
        print('the connector URL: %s://%s/%s/mcp' % (scheme, host, secret), flush=True)
    # the access log is off: each line would print the secret path
    uvicorn.run(mcp.streamable_http_app(), host=args.listen, port=args.port, log_level='info', access_log=False)
    # the service stopped: its run is stopped with it
    active = runs.active()
    if active is not None and active.process is not None:
        runs.stop(active)
        print('stopped the run %s' % active.id, flush=True)


if __name__ == '__main__':
    main()
