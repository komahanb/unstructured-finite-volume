"""The four simulator notes: flight simulator A and B, satellite simulator A and B.

Each note is a page in the voice of the study "Breeding Time Integrators": a kicker, a plain title, a
lede that asks one question, numbered sections from first principles, the expectation before each
result, findings, verdicts, benefits and demerits, what the study suggests, and the method collapsed
at the end. Each draws its recorded flights from the records of the programs (simulator_flights/,
written by record_flights below from runs of the installed programs) and flies new ones through the
service, under the service's own name of its simulator: flight_a, flight_b, satellite_a, satellite_b.

    python3 simulator_notes.py record <directories of the flight_dynamics and satellite_dynamics builds, separated by :>
    SIMULATOR_BUILDS=<directories of the builds, separated by :> python3 simulator_notes.py build

record flies the four recorded flights, A and B under the same inputs; build writes the four pages
beside this script from simulator_notes_frame.html.
"""
import json
import math
import os
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
FLIGHTS = os.path.join(HERE, 'simulator_flights')
sys.path.insert(0, os.path.dirname(HERE))

# the inputs of the recorded flights: the aircraft's elevator pulse at 5 s and its ailerons' at 20 s, and the
# spacecraft's wheel about z driven for 40 s from 20 s, turning among the stars with no air
AIRCRAFT_INPUTS = {'elevator': [[0.05, 5.0, 2.0]], 'aileron': [[0.05, 20.0, 2.0]]}
SPACECRAFT_INPUTS = {'pointing': 'inertial', 'air_density': 0.0, 'oblateness': 'no', 'trim': 'no',
                     'wheel_z': [[0.05, 20.0, 40.0]], 'duration': 300.0, 'steps': 300}


def record_flights(builds):
    """Fly the four recorded flights by the service's own checking, each in a directory of its own, and keep
    the records a page reads."""
    import rotor_service as r
    os.makedirs(FLIGHTS, exist_ok=True)
    for key, inputs in [('flight_a', AIRCRAFT_INPUTS), ('flight_b', AIRCRAFT_INPUTS),
                        ('satellite_a', SPACECRAFT_INPUTS), ('satellite_b', SPACECRAFT_INPUTS)]:
        p = r.PROGRAMS[key]
        p.executable = next(os.path.join(d, p.name) for d in builds.split(':')
                            if os.access(os.path.join(d, p.name), os.X_OK))
        names = {e['name'] for e in p.entries()['entries']}
        values, _ = r.checked_arguments(p, {k: v for k, v in inputs.items() if k in names})
        d = os.path.join(FLIGHTS, 'run_' + key)
        os.makedirs(d, exist_ok=True)
        with open(os.path.join(d, 'setup.txt'), 'w') as f:
            f.write(r.setup_text(values))
        began = time.time()
        with open(os.path.join(d, 'log.txt'), 'w') as log:
            subprocess.run([p.executable, 'setup.txt'], cwd=d, stdout=log, stderr=subprocess.STDOUT, check=True)
        out = r.declared_results(os.path.join(d, p.name + '.jsonl'), os.path.join(d, 'log.txt'))
        out['elapsed'] = time.time() - began
        records_rounded(out, os.path.join(FLIGHTS, key + '.json'), os.path.join(d, 'log.txt'))


def records_rounded(out, path, log=None):
    """The records a page reads, its instants as columns, at thirteen significant digits, so that a place in
    orbit is kept to the millimetre; and from the log, the scale of the equivalent wheels."""
    rec = out['records']
    inst = rec['instant']
    if isinstance(inst, list):
        inst = {k: [x[k] for x in inst] for k in inst[0]}
    short = {k: v[0] if isinstance(v, list) and v and isinstance(v[0], dict) else v
             for k, v in rec.items() if k != 'instant'}
    page_records = {'records': short, 'instant': rounded(inst, 13), 'elapsed': round(out['elapsed'], 1)}
    if log and os.path.exists(log):
        for line in open(log, errors='replace'):
            if 'equivalent wheel of the scale' in line:
                page_records['wheel_scale'] = float(line.split()[-1])
    with open(path, 'w') as f:
        json.dump(page_records, f, separators=(',', ':'))


def rounded(x, digits=6):
    if isinstance(x, float):
        return float('%.*g' % (digits, x))
    if isinstance(x, list):
        return [rounded(v, digits) for v in x]
    if isinstance(x, dict):
        return {k: rounded(v, digits) for k, v in x.items()}
    return x


def loaded(key):
    with open(os.path.join(FLIGHTS, key + '.json')) as f:
        return json.load(f)


def angles(q):
    """Roll, pitch and heading in degrees from the Euler parameters: the roll positive starboard wing
    down, the pitch nose up and the heading to port, in the ground's axes x forward, y to port, z up."""
    e, a, b, c = q
    bank = math.atan2(2 * (e * a + b * c), 1 - 2 * (a * a + b * b))
    pitch = math.asin(max(-1.0, min(1.0, 2 * (e * b - c * a))))
    yaw = math.atan2(2 * (e * c + a * b), 1 - 2 * (b * b + c * c))
    return [math.degrees(v) for v in (bank, pitch, yaw)]


def turned(p, q):
    """The angle in rad of the rotation between two attitudes."""
    d = abs(sum(x * y for x, y in zip(p, q))) / math.sqrt(sum(x * x for x in p) * sum(y * y for y in q))
    return 2 * math.acos(min(1.0, d))


def crossings(t, y, mean):
    """The times at which y crosses its mean downward, by linear interpolation."""
    out = []
    for k in range(1, len(t)):
        if y[k - 1] > mean >= y[k]:
            out.append(t[k - 1] + (mean - y[k - 1]) / (y[k] - y[k - 1]) * (t[k] - t[k - 1]))
    return out


def g(v, digits=3):
    """A number for the prose: digits significant, as a power of ten where it is small or large."""
    if v == 0:
        return '0'
    e = math.floor(math.log10(abs(v)))
    if -3 <= e < 5:
        return ('%.*f' % (max(0, digits - 1 - e), v))
    m = v / 10 ** e
    return '%.*f&times;10<sup>%d</sup>' % (digits - 1, m, e)


DERIVE_FLIGHT = r"""
window.SIM_DERIVED = function (c) {
  const deg = 180 / Math.PI, n = c.t.length;
  const ang = q => { const [e, a, b, d] = q; return [Math.atan2(2 * (e * a + b * d), 1 - 2 * (a * a + b * b)) * deg,
    Math.asin(Math.max(-1, Math.min(1, 2 * (e * b - d * a)))) * deg, Math.atan2(2 * (e * d + a * b), 1 - 2 * (b * b + d * d)) * deg]; };
  const A = c.euler.map(ang);
  return { t: c.t, height: c.place.map(p => p[2]), side: c.place.map(p => p[1]), speed: c.speed,
    alpha: c.alpha.map(v => v * deg), roll: A.map(a => a[0]), pitch: A.map(a => a[1]), heading: A.map(a => a[2]),
    defect: c.defect, energy: c.energy.map(v => v - c.energy[0]) };
};
"""

DERIVE_SPACECRAFT = r"""
window.SIM_DERIVED = function (c) {
  const deg = 180 / Math.PI;
  const out = { t: c.t, altitude: c.altitude.map(v => v / 1000), defect: c.defect,
    rate_x: c.rates.map(r => r[0] * deg), rate_y: c.rates.map(r => r[1] * deg), rate_z: c.rates.map(r => r[2] * deg) };
  if (c.wheel_speeds) out.wheel_z = c.wheel_speeds.map(w => w[2]);
  const q0 = c.euler[0];
  out.turn = c.euler.map(q => { const d = Math.abs(q[0] * q0[0] + q[1] * q0[1] + q[2] * q0[2] + q[3] * q0[3]); return 2 * Math.acos(Math.min(1, d)) * deg; });
  return out;
};
"""

AIRCRAFT_PANEL = [
    {'name': 'speed', 'label': 'Speed at the start', 'help': 'm/s, along x; the trim finds the pitch, the elevator and the thrust for it'},
    {'name': 'elevator', 'label': 'Elevator pulse', 'help': 'amplitude in rad, start and length in s', 'parts': ['amplitude', 'start', 'length']},
    {'name': 'aileron', 'label': 'Aileron pulse', 'help': 'amplitude in rad, start and length in s', 'parts': ['amplitude', 'start', 'length']},
    {'name': 'rudder', 'label': 'Rudder pulse', 'help': 'amplitude in rad, start and length in s', 'parts': ['amplitude', 'start', 'length']},
    {'name': 'duration', 'label': 'Time flown', 'help': 's'},
    {'name': 'steps', 'label': 'Steps', 'help': 'of the march; 20 a second by default'},
]
SPACECRAFT_PANEL = [
    {'name': 'altitude', 'label': 'Altitude of the perigee', 'help': 'km'},
    {'name': 'inclination', 'label': 'Inclination', 'help': 'degrees'},
    {'name': 'pointing', 'label': 'Pointing', 'help': 'nadir: turning with the local vertical; inertial: among the stars'},
    {'name': 'wheel_z', 'label': 'Wheel about z', 'help': "its motor's torque in N m, start and length in s", 'parts': ['torque', 'start', 'length']},
    {'name': 'torque_x', 'label': 'Torquer about x', 'help': 'torque in N m, start and length in s', 'parts': ['torque', 'start', 'length']},
    {'name': 'duration', 'label': 'Time flown', 'help': 's'},
    {'name': 'steps', 'label': 'Steps', 'help': 'of the march'},
]

AIRCRAFT_CHARTS = [
    {'key': 'height', 'title': 'Height of the centre of mass (m)', 'unit': 'm'},
    {'key': 'pitch', 'title': 'Pitch, nose up (degrees)', 'unit': '°'},
    {'key': 'roll', 'title': 'Roll, starboard wing down (degrees)', 'unit': '°'},
    {'key': 'heading', 'title': 'Heading, to port (degrees)', 'unit': '°'},
    {'key': 'speed', 'title': 'Speed (m/s)', 'unit': 'm/s'},
    {'key': 'defect', 'title': 'Work-energy defect, E − E(0) − W (J)', 'unit': 'J', 'zero': True},
]
SPACECRAFT_CHARTS = [
    {'key': 'rate_z', 'title': "The bus's rate about z (degrees per second)", 'unit': '°/s'},
    {'key': 'wheel_z', 'title': "The wheel's speed relative to the bus (rpm)", 'unit': 'rpm'},
    {'key': 'turn', 'title': 'The turn from the attitude at the start (degrees)', 'unit': '°'},
    {'key': 'defect', 'title': 'Work-energy defect, E − E(0) − W (J)', 'unit': 'J', 'zero': True},
]


def charts_html(group, n):
    cells = ''.join('<div><div class="chart-title" id="title-%s-%d"></div><div class="chart" id="chart-%s-%d"></div></div>'
                    % (group, k, group, k) for k in range(n))
    return '<div class="legend" id="legend-%s"></div><div class="charts">%s</div>' % (group, cells)


def titles_script(group, charts):
    return ''.join("document.getElementById('title-%s-%d').textContent = %s;" % (group, k, json.dumps(c['title']))
                   for k, c in enumerate(charts))


def fly_html(name, program, other_url, other_name):
    return f"""
  <div class="fly">
    <p class="note">The panel begins at the setup of the recorded flight. It sends a setup to the service under the name <code>{program}</code>, which fixes the tier; every entry not shown takes its default, and the aircraft's or the spacecraft's shape is the default one. The flight is drawn in green beside the recorded ones. The full control room, where the shape, the masses and every entry can be changed, is the page <a href="{other_url}" target="_blank" rel="noopener">{other_name}</a>.</p>
    <div class="grid" id="fly-grid"></div>
    <button id="fly-run" type="button">Fly this setup</button>
    <button id="fly-stop" type="button" class="quiet" disabled>Stop</button>
    <div class="status" id="fly-status" role="status"></div>
  </div>"""


def page(title, body, program, panel, charts, flights, declaration, derive, flown_section, extra_script=''):
    with open(os.path.join(HERE, 'simulator_notes_frame.html')) as f:
        frame = f.read()
    safe = lambda o: json.dumps(o, separators=(',', ':')).replace('<', '\\u003c')
    out = (frame.replace('{{TITLE}}', title).replace('{{BODY}}', body)
           .replace('{{FLIGHTS}}', safe(flights)).replace('{{DECLARATION}}', safe(declaration))
           .replace('{{PROGRAM}}', json.dumps(program)).replace('{{PANEL}}', safe(panel))
           .replace('{{CHARTS}}', safe(charts)).replace('{{DERIVE}}', derive)
           .replace('{{MINE_SECTION}}', str(flown_section)))
    if extra_script:
        out += '<script>\n' + extra_script + '\n</script>\n'
    return out


def declaration_of(key):
    import rotor_service as r
    p = r.PROGRAMS[key]
    # the builds the declaration is read from, directories separated by ':'; absent, the service's own
    for builds in filter(None, os.environ.get('SIMULATOR_BUILDS', '').split(':')):
        if os.access(os.path.join(builds, p.name), os.X_OK):
            p.executable = os.path.join(builds, p.name)
    return r.setup_of(key) | {'installed': None}


from simulator_notes_text import flight_a_body, flight_b_body, satellite_a_body, satellite_b_body  # noqa: E402

URLS = {
    'control_flight': 'https://claude.ai/artifact/TFwb3RCouBHupcufgPQzeE',
    'control_satellite': 'https://claude.ai/artifact/TofbEj7GhwZPic787Eaz7L',
    'flight_a': 'https://claude.ai/artifact/73yY6vUknN6wjRHSGJoE9U',
    'flight_b': 'https://claude.ai/artifact/35FaJaRDHnRhjw5cLFugnN',
    'satellite_a': 'https://claude.ai/artifact/K8xVpSeJ7X73tKscJ4gaK9',
    'satellite_b': 'https://claude.ai/artifact/Mx6H3YZwwkzpEsxwwRuG6V',
}


def build():
    fa, fb, sa, sb = loaded('flight_a'), loaded('flight_b'), loaded('satellite_a'), loaded('satellite_b')
    urls = json.load(open(os.path.join(HERE, 'simulator_notes_urls.json'))) if os.path.exists(
        os.path.join(HERE, 'simulator_notes_urls.json')) else {}
    urls = {**URLS, **urls}
    A = {'label': 'tier A, one rigid body', 'color': 'var(--tier-a)'}
    B = {'label': 'tier B, rigid parts on joints', 'color': 'var(--tier-b)', 'dash': '6 4'}
    for key, body_of, derive, panel, charts, pair, name in [
            ('flight_a', flight_a_body, DERIVE_FLIGHT, AIRCRAFT_PANEL, AIRCRAFT_CHARTS, (fa, fb), 'Flight Simulator A'),
            ('flight_b', flight_b_body, DERIVE_FLIGHT, AIRCRAFT_PANEL, AIRCRAFT_CHARTS, (fa, fb), 'Flight Simulator B'),
            ('satellite_a', satellite_a_body, DERIVE_SPACECRAFT, SPACECRAFT_PANEL, SPACECRAFT_CHARTS, (sa, sb), 'Satellite Simulator A'),
            ('satellite_b', satellite_b_body, DERIVE_SPACECRAFT, SPACECRAFT_PANEL, SPACECRAFT_CHARTS, (sa, sb), 'Satellite Simulator B')]:
        a, b = pair
        flights = {'recorded': [{**A, 'raw': a['instant']}, {**B, 'raw': b['instant']}]}
        # the panel begins at the recorded flight's setup
        recorded = a['records'].get('setup', {})
        panel = [{**q, 'value': recorded[q['name']]} if q['name'] in recorded else q for q in panel]
        chart_spec = {'recorded': {'mine': True, 'charts': charts}}
        body, flown_section = body_of(a, b, urls, charts_html('recorded', len(charts)), fly_html)
        html = page(name, body, key, panel, chart_spec, flights, declaration_of(key), derive, flown_section,
                    titles_script('recorded', charts))
        with open(os.path.join(HERE, key.replace('_', '_simulator_') + '.html'), 'w') as f:
            f.write(html)
        print(key, len(html))


if __name__ == '__main__':
    if sys.argv[1:2] == ['record']:
        record_flights(sys.argv[2])
    else:
        build()
