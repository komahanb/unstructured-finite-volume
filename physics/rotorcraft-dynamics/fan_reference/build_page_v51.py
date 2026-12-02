"""Page v51 of the rotorcraft page (artifact 66hxo7cbsbL6m3eXBFrhYY), from the live page of v50 (version 59): HART-II
as published, in the simulator.

- Set up records the declaration of the program installed on 2026-12-02 at 10:06:05 EST, the build of commit 0ba7b08.
  Beside Reset Setup are two presets, HART-II (DLR's table) and HART-II (CAMRAD II's inputs), each a setup of presets/
  that the service ran and wrote (hart2_rotor_setup.txt, hart2_rotor_radii_setup.txt), read here by the kinds the
  declaration states. The stations of a beam's section get a table, a row a station; splitting a row at its midpoint
  leaves the table, read linearly, unchanged, and a row may be removed. Set up checks the program's refusals of a beam
  of stations, of a root inside the caps' face and of the blade element on a plate or a solid as values are entered.
- The page's blade element (rotorAero) takes the angle of zero lift and begins the airfoil at the caps' outer face,
  0.44 m, as the program does; with the old defaults it computes the same numbers as before. Its caption notes that the
  monitors do not receive the air's loads.
- A tab, HART-II: the rotor and its sources, the program against two models of its own terms, against DLR, UMARC/I,
  CAMRAD II and the shake test, the hover at the test's thrust and what the hub receives, the precone, what the study
  suggests, and how the numbers were computed. Its numbers are read from the files of presets/ (hart_reference.json and
  .txt, hart_fan.json, hart_beam_model.py and .txt, hart_program_modes.txt, hart_equilibrium_model.py and .txt,
  hart_checks.txt and the two presets), and the commit of the blade element's loads from git.

    python3 -I build_page_v51.py <live page> <out page> <describe.json> <installed> <commit>
"""
import ast
import json
import math
import os
import re
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
PRESETS = os.path.join(HERE, '..', 'presets')
OMEGA0 = 109.0
ORDER = ['lag 1', 'flap 1', 'flap 2', 'torsion 1', 'lag 2', 'flap 3']


def once(s, old, new):
    assert s.count(old) == 1, 'expected once: %r (%d)' % (old[:90], s.count(old))
    return s.replace(old, new)


def read(name):
    return open(os.path.join(PRESETS, name), encoding='utf-8').read()


def esc(t):
    return str(t).replace('&', '&amp;').replace('<', '&lt;').replace('>', '&gt;')


def blob(d):
    t = json.dumps(d, ensure_ascii=False, separators=(',', ':'))
    assert '</' not in t
    return t


def pct(x, digits=2):
    """A signed per cent with the minus sign of print."""
    return ('%+.*f' % (digits, x)).replace('-', '−')


def signed(x, digits=2):
    return ('%.*f' % (digits, x)).replace('-', '−')


def sci(x, digits=1):
    """x as m × 10^e in HTML."""
    if x == 0:
        return '0'
    e = int(math.floor(math.log10(abs(x))))
    m = x / 10 ** e
    return ('%.*f × 10<sup>%d</sup>' % (digits, m, e)).replace('-', '−')


# ---- the data, each from its file ----

def setup_values(describe, name):
    """A setup the service wrote, as the values of the program's entries by the kinds its declaration states."""
    kinds = {e['name']: e for e in describe['entries']}
    out = {}
    for line in read(name).splitlines():
        if '=' not in line or line.lstrip().startswith('#'):
            continue
        k, v = (t.strip() for t in line.split('=', 1))
        e = kinds[k]
        if e['kind'] == 'real':
            out[k] = float(v)
        elif e['kind'] == 'integer':
            out[k] = int(v)
        elif e['kind'] in ('choice', 'text'):
            out[k] = v
        else:
            cols = e.get('columns') or [{'kind': 'real'}] * e['dimension']
            rows = [r.split() for r in v.split(',')]
            out[k] = [[x if c['kind'] == 'choice' else int(x) if c['kind'] == 'integer' else float(x)
                       for c, x in zip(cols, r)] for r in rows]
            assert all(len(r) == e['dimension'] for r in out[k]), k
    missing = [e['name'] for e in describe['entries'] if e['name'] not in out]
    assert not missing, (name, missing)
    return out


def applies(e, values):
    if 'applies' not in e:
        return True
    for c in e['applies'].split(','):
        k, v = c.split('=')
        if str(values.get(k.strip())) in v.split('|'):
            return True
    return False


def check_preset(describe, values, name):
    """The page sends the entries that apply and the service writes the rest at their defaults: the committed file
    is the page's run only where every entry that does not apply is at its default."""
    for e in describe['entries']:
        if not applies(e, values):
            assert values[e['name']] == e['default'], (name, e['name'], values[e['name']], e['default'])


def modes_with_precone():
    """The program's frequencies with the precone, per revolution of 109.0 rad/s (hart_program_modes.txt)."""
    text = read('hart_program_modes.txt')
    out = {}
    for label, key in (('== mass moments, precone 2.5 deg', 'dlr'), ('== radii of gyration, precone 2.5 deg', 'radii')):
        part = text.split(label, 1)[1].split('\n==', 1)[0]
        rows = {}
        for m in re.finditer(r'^  (\w+ \d) +([\d.]+) /rev +precone 0 +([\d.]+) +([-+][\d.]+)%', part, re.M):
            rows[m.group(1)] = {'f': float(m.group(2)), 'f0': float(m.group(3)), 'change': float(m.group(4))}
        assert len(rows) == 7, (key, rows.keys())
        out[key] = rows
    return out


def umarc():
    m = re.search(r'^UMARC = (\{.*\})$', read('hart_beam_model.py'), re.M)
    return ast.literal_eval(m.group(1))


def monitor_mean(line):
    """A monitor's line is its name and unit, then the least, its azimuth, the mean, the greatest and its azimuth."""
    return float(line.split()[-3])


def checks():
    """The hover check, the precone's static solve, the service's runs and the shaft's monitors (hart_checks.txt)."""
    t = read('hart_checks.txt')

    def section(head):
        return t.split('== ' + head, 1)[1].split('\n== ', 1)[0]

    c = {}
    q = section('the blade element against an independent quadrature')
    m = re.search(r'collective 5 deg, +64 pieces: thrust ([\d.]+) N, power ([\d.]+) W per blade', q)
    c['check_T'], c['check_P'] = float(m.group(1)), float(m.group(2))
    c['check_T_symmetric'] = float(re.search(r'without the angle of zero lift: thrust ([\d.]+) N', q).group(1))
    m = re.search(r'C_T / sigma = ([\d.]+), ([\d.]+) N per blade \(([\d.]+) N the rotor\): collective ([\d.]+) deg, '
                  r'power ([\d.]+) W', q)
    c['ct_sigma'], c['check_T_test'], c['check_T_rotor'], c['collective'], c['check_P_test'] = (
        m.group(1), float(m.group(2)), float(m.group(3)), m.group(4), float(m.group(5)))
    s = section("the precone's droop against a linear static solve")
    m = re.search(r'the tip droops (-?[\d.]+) mm below the coned axis \(the program: (-?[\d.]+) mm', s)
    c['droop_static'], c['droop_program'] = abs(float(m.group(1))), abs(float(m.group(2)))
    m = re.search(r'the drooped tip is ([\d.]+) mm above the hub plane, a cone of ([\d.]+) deg', s)
    c['tip_height'], c['cone'] = float(m.group(1)), float(m.group(2))
    h = section('the program in hover, one beam')
    c['run_hover'] = re.search(r'service run (\d{8}-\d{6}-\w+)', h).group(1)
    c['prog_T'] = float(re.search(r'mean thrust of each flexible beam, N +(\S+)', h).group(1))
    c['prog_P'] = float(re.search(r'mean power of each flexible beam, W +(\S+)', h).group(1))
    p = section('the presets, four beams')
    for key, file in (('dlr', 'hart2_rotor_setup.txt'), ('radii', 'hart2_rotor_radii_setup.txt')):
        part = p.split(file + ', service run ', 1)[1].split('\n\n', 1)[0]
        assert 'its setup.txt is the committed file, byte for byte' in part, file
        c['run_' + key] = re.match(r'(\d{8}-\d{6}-\w+)', part).group(1)
        c['seconds_' + key] = float(re.search(r', ([\d.]+) s:', part).group(1))
        c['T_' + key] = [float(x) for x in re.search(r'mean thrust of each flexible beam, N +(.*)', part).group(1).split()]
        c['P_' + key] = [float(x) for x in re.search(r'mean power of each flexible beam, W +(.*)', part).group(1).split()]
        assert len(c['T_' + key]) == 4 and len(set(c['T_' + key])) == 1 and len(set(c['P_' + key])) == 1, key
    mon = section("the shaft's monitors").split('service run ')[1:]
    assert len(mon) == 2 and ', the blade element, ' in mon[0] and ', no air: ' in mon[1]
    for key, part in zip(('air', 'none'), mon):
        c['run_mon_' + key] = re.match(r'(\d{8}-\d{6}-\w+)', part).group(1)
        for name, k in (('shaft torque', 'torque'), ('shaft power', 'power'), ('shaft force z', 'force_z'),
                        ('airframe force z', 'airframe_z'), ("drivers' power", 'drivers')):
            line = [s for s in part.splitlines() if s.strip().startswith(name)]
            assert len(line) == 1, (key, name)
            c['mon_%s_%s' % (key, k)] = monitor_mean(line[0])
    return c


def beam_model():
    """The control's stiffness for each reference's torsion, and the blade clamped at the bearing (hart_beam_model.txt)."""
    t = read('hart_beam_model.txt')
    k = {}
    for m in re.finditer(r"^ +(mass moments|radii of gyration), (DLR|CAMRAD II)'s torsion ([\d.]+): (\d+) N m/rad$", t, re.M):
        k[(m.group(1), m.group(2))] = int(m.group(4))
    assert len(k) == 4, k

    def row(label):
        line = re.search(r'^ +' + re.escape(label) + r' +(.*)$', t, re.M).group(1)
        return {mm.group(1): float(mm.group(3)) for mm in re.finditer(r'(\w+ \d) ([\d.]+) \(([-+][\d.]+)%\)', line)}

    return {'k': k, 'linear': row('linear, pretwist, offsets'), 'step': row('step table')}


def reference_text():
    t = read('hart_reference.txt')
    return {'nu': re.search(r'so nu = E/\(2G\) - 1 = ([\d.]+)', t).group(1),
            'radii_removed': re.search(r'change: \d\d/\d\d/(\d{4}) \S+ remove the radii of gyration', t).group(1)}


def equilibrium():
    """The model linearized about the deformed equilibrium against the program (hart_equilibrium_model.txt)."""
    t = read('hart_equilibrium_model.txt')
    f = {}
    for m in re.finditer(r'^(\w+ \d) +([\d.]+) +([\d.]+) +([-+][\d.]+) +(\S+) +(\S+) \| +([\d.]+) +([\d.]+) +([-+][\d.]+) '
                         r'+(\S+) +(\S+) \| +([-+][\d.]+) +([-+][\d.]+)$', t, re.M):
        g = m.groups()
        f[g[0]] = {'model0': float(g[1]), 'prog0': float(g[2]), 'diff0': float(g[3]), 'halves0': max(float(g[4]), float(g[5])),
                   'model25': float(g[6]), 'prog25': float(g[7]), 'diff25': float(g[8]), 'halves25': max(float(g[9]), float(g[10])),
                   'shift_m': float(g[11]), 'shift_p': float(g[12])}
    assert len(f) == 7, f.keys()
    first = [max(float(x) for x in re.findall(r'(?:u|v|w|phi) ([\d.]+e[-+]\d+)', m.group(1)))
             for m in re.finditer(r'first instant at the 37 points, max \|model - program\| / max \|program\|: (.*)$', t, re.M)]
    assert len(first) == 2

    def first_row(label):
        line = re.search(re.escape(label) + r' +(.*)$', t, re.M).group(1)
        return {mm.group(1): float(mm.group(2)) for mm in re.finditer(r'(\w+ \d) ([-+][\d.]+)', line)}

    axis = re.search(r'the root on the axis \(no hub offset\), frequency change \(%\): (.*)$', t, re.M).group(1)
    offset = re.search(r'the root lies ([\d.]+) micrometres off the axis', read('hart_equilibrium_model.py')).group(1)
    return {'modes': f, 'first0': first[0], 'first25': first[1], 'stretch': first_row('(b) over (a), the stretch'),
            'deflections': first_row('(c) over (b), the deflections'),
            'linear': first_row('precone 0, the linear model about the straight blade against this model (%):'),
            'axis': max(abs(float(x)) for x in re.findall(r'[-+][\d.]+', axis)), 'offset_um': offset}


def loads_commit():
    """The commit that wrote the blade element's lift as work on the blade's own flap, the oldest that changed the line."""
    out = subprocess.run(['git', 'log', '--format=%h %ad', '--date=short', '-S', 'lift_per * elastic_blades(k) % w', '--',
                          'rotorcraft_dynamics.f90'], cwd=os.path.join(HERE, '..'), capture_output=True, text=True,
                         check=True).stdout.split('\n')
    lines = [s for s in out if s.strip()]
    assert lines
    return lines[-1].split()


def data():
    ref = json.load(open(os.path.join(PRESETS, 'hart_reference.json')))
    fan = json.load(open(os.path.join(PRESETS, 'hart_fan.json')))
    papers = ref['papers']
    d = {
        'omega0': OMEGA0,
        'speeds': fan['speeds'],
        'program': {k: [[s / OMEGA0, w / OMEGA0] for s, w in v] for k, v in fan['program'].items()},
        'model': {k: [[s / OMEGA0, w / OMEGA0] for s, w in v] for k, v in fan['model'].items()},
        'published': {'DLR': papers['dlr_finite_elements']['modes'], 'UMARC/I': umarc(),
                      'CAMRAD II': papers['camrad_ii']['modes']},
        'shake': papers['shake_test_torsion']['rotating'],
    }
    return d, ref


def presets(describe, c, rt):
    dlr = setup_values(describe, 'hart2_rotor_setup.txt')
    radii = setup_values(describe, 'hart2_rotor_radii_setup.txt')
    check_preset(describe, dlr, 'hart2_rotor_setup.txt')
    check_preset(describe, radii, 'hart2_rotor_radii_setup.txt')
    differ = sorted(k for k in dlr if dlr[k] != radii[k])
    assert differ == ['stations'], differ
    assert dlr['monitors'] == 'no'
    common = ('four beams of stations from the shaft\'s axis, HART-II\'s blade as DLR tabulates it (structprop-hart2), '
              'the pitch bearing at %g m with AFDD\'s control stiffness of %g N m/rad, a precone of %g°, %g rad/s, '
              'and the blade element with DLR\'s fit of the NACA 23012 (a = %g per rad, α₀ = %s°) from the '
              'cut-out at 0.44 m. Hover at a collective of %s°, which gives the test\'s C_T/σ = %s, with gravity 0 '
              'as the published frequencies state the blade. The monitors are off: the shaft, the airframe and the '
              'drivers do not yet receive the air\'s loads (the HART-II tab, Section 5).' % (
                  dlr['bearing'], dlr['control_stiffness'], dlr['precone'], dlr['speed'], dlr['lift_slope'],
                  signed(dlr['zero_lift'], 1), c['collective'], c['ct_sigma']))
    return {
        'hart2_dlr': {
            'name': 'HART-II (DLR\'s table)', 'file': 'hart2_rotor_setup.txt', 'run': c['run_dlr'],
            'note': 'The rotor as DLR publishes it: ' + common + ' These are the values of presets/hart2_rotor_setup.txt, '
                    'which the service ran as run %s: %.2f N and %.0f W a blade.' % (c['run_dlr'], c['T_dlr'][0],
                                                                                    c['P_dlr'][0]),
            'values': dlr},
        'hart2_radii': {
            'name': 'HART-II (CAMRAD II\'s inputs)', 'file': 'hart2_rotor_radii_setup.txt', 'run': c['run_radii'],
            'note': 'The same rotor with DLR\'s radii of gyration in the stations\' flapwise and edgewise moments, the '
                    'inputs of CAMRAD II\'s published frequencies (Lim et al. 2003), which AFDD removed from its tables in '
                    '%s: ' % rt['radii_removed'] + common + ' These are the values of presets/hart2_rotor_radii_setup.txt, '
                    'which the service ran as run %s: %.2f N and %.0f W a blade.' % (c['run_radii'], c['T_radii'][0],
                                                                                    c['P_radii'][0]),
            'values': radii},
    }


# ---- the HART-II tab ----

def fan_differences(d):
    """The largest difference of the program from the model over the speeds, and the largest at the lowest speed."""
    large, x0 = 0.0, min(p[0] for v in d['program'].values() for p in v)
    small = 0.0
    for k, pts in d['program'].items():
        for (x, y), (x2, y2) in zip(pts, d['model'][k]):
            assert abs(x - x2) < 1e-12
            large = max(large, abs(y / y2 - 1) * 100)
            if x == x0:
                small = max(small, abs(y / y2 - 1) * 100)
    return large, small, x0 * OMEGA0


def validation_table(d, m):
    pub = d['published']
    rows = []
    for k in ORDER:
        a, b = m['dlr'][k]['f'], m['radii'][k]['f']
        cells = ['<td class="l">%s</td><td>%.4f</td><td>%.4f</td>' % (k, a, b)]
        for src in ('DLR', 'UMARC/I'):
            v = pub[src].get(k)
            if v is None:
                cells.append('<td class="na">not published</td>')
            elif k == 'torsion 1':
                cells.append('<td>%g <span class="d">(%s; radii %s)</span></td>' % (v, pct((a / v - 1) * 100), pct((b / v - 1) * 100)))
            else:
                cells.append('<td>%g <span class="d">(%s)</span></td>' % (v, pct((a / v - 1) * 100)))
        v = pub['CAMRAD II'].get(k)
        cells.append('<td class="na">not published</td>' if v is None else
                     '<td>%g <span class="d">(%s)</span></td>' % (v, pct((b / v - 1) * 100)))
        rows.append('<tr>' + ''.join(cells) + '</tr>')
    return ('<div class="scroll"><table class="vf-t hart-val"><thead><tr><th>Mode</th><th>DLR\'s table</th>'
            '<th>CAMRAD II\'s inputs</th><th>DLR</th><th>UMARC/I</th><th>CAMRAD II, 400 N m/rad</th></tr></thead><tbody>' +
            ''.join(rows) + '</tbody></table></div>')


def settings_table(ref, dlr):
    p = ref['hart2']['properties']
    fit = ref['hart2']['airfoil']['preset']
    afdd = ref['hart2']['afdd']['scalars']
    dp = fit['drag_polar']
    rows = [
        ('Blades', '%d' % p['blades'], 'DLR, properties', 'four beams'),
        ('Radius', '%g m' % p['radius'], 'properties', '<code>tip</code> = %g' % dlr['tip']),
        ('Chord', '%g m' % p['chord'], 'properties', '<code>chord</code> = %g' % dlr['chord'][0][0]),
        ('Root cut-out, where the airfoil begins', '%g m' % p['root_cutout'], 'properties', 'the airfoil from the caps\' outer face, 0.44 m'),
        ('Linear twist', '%s° over the radius, zero at %g m' % (signed(p['twist'], 0), p['zero_twist']), 'properties',
         '<code>twist</code> = %s, zero at 0.75 R' % signed(dlr['twist'], 0)),
        ('Precone', '%g°' % p['precone'], 'properties', '<code>precone</code> = %g' % dlr['precone']),
        ('Speed', '%g rad/s; AFDD %g, 1041 rpm' % (p['speed'], afdd['speed']), 'properties, AFDD',
         '<code>speed</code> = %g' % dlr['speed']),
        ('Airfoil, NACA 23012', 'lift slope %.4f per rad, α₀ = %s°, drag %.5f %s %.5fα + %.4fα²' % (
            fit['lift_slope'], signed(fit['alpha_0_deg']), dp[0], '−' if dp[1] < 0 else '+', abs(dp[1]), dp[2]),
         'DLR\'s C81 table at Mach %.2f, fitted from %s° to %g°' % (fit['mach'], signed(fit['range_deg'][0], 0), fit['range_deg'][1]),
         '<code>lift_slope</code>, <code>zero_lift</code>, <code>drag_polar</code>'),
        ('Section', '%d stations from the shaft\'s axis: mass, EA, EI<sub>flap</sub>, EI<sub>lag</sub>, GJ, two mass moments, '
         'the offset of the centre of mass, the pretwist' % len(dlr['stations']), 'structprop-hart2, equal to AFDD\'s tables',
         '<code>section</code> = stations, <code>stations</code>'),
        ('Pitch bearing', '%g m' % p['pitch_bearing'], 'properties, AFDD', '<code>bearing</code> = %g' % dlr['bearing']),
        ('Control stiffness', '%g N m/rad' % afdd['control_spring'], 'AFDD; Lim et al. 2003',
         '<code>control_stiffness</code> = %g' % dlr['control_stiffness']),
        ('Air density', 'not stated in the sources read', '', '1.225 kg/m³, the program\'s'),
    ]
    return ('<div class="scroll"><table class="vf-t hart-set"><thead><tr><th>Item</th><th>HART-II</th><th>Source</th>'
            '<th>The presets</th></tr></thead><tbody>' +
            ''.join('<tr><td class="l">%s</td><td class="l">%s</td><td class="l">%s</td><td class="l">%s</td></tr>' % r for r in rows) +
            '</tbody></table></div>')


def tab(d, ref, m, c, presets_, bm, rt, eq, defect, installed, commit):
    dlr = presets_['hart2_dlr']['values']
    radii = presets_['hart2_radii']['values']
    pub = d['published']
    a = {k: m['dlr'][k]['f'] for k in ORDER}
    b = {k: m['radii'][k]['f'] for k in ORDER}
    cam = pub['CAMRAD II']
    dif = lambda x, y: (x / y - 1) * 100
    camrad = [dif(b[k], cam[k]) for k in ('lag 1', 'flap 1', 'torsion 1')]
    largest_camrad = max(abs(x) for x in camrad)
    lag_all = max([abs(dif(a[k], pub[s][k])) for k in ('lag 1', 'lag 2') for s in ('DLR', 'UMARC/I')] + [abs(camrad[0])])
    flap1 = {s: dif(a['flap 1'], pub[s]['flap 1']) for s in ('DLR', 'UMARC/I')}
    high = [abs(dif(a[k], pub[s][k])) for k in ('flap 2', 'flap 3') for s in ('DLR', 'UMARC/I')]
    shake = d['shake']
    bracket = min(shake) <= b['torsion 1'] <= max(shake)
    fan_large, fan_small, fan_low = fan_differences(d)
    torsion_rise = dif(b['torsion 1'], a['torsion 1'])
    polar = [r[-1][6] + r[-1][7] for r in (dlr['stations'], radii['stations'])]
    k = bm['k']
    clamp_flap = max(abs(bm['step'][n]) for n in ('flap 1', 'flap 2', 'flap 3'))
    clamp_lag = sorted([bm['linear']['lag 1'], bm['step']['lag 1']])
    rotor_T, rotor_P = 4 * c['T_dlr'][0], 4 * c['P_dlr'][0]
    em = eq['modes']
    diff0 = max(abs(v['diff0']) for v in em.values())
    diff25 = max(abs(v['diff25']) for v in em.values())
    shift_difference = max(abs(v['shift_m'] - v['shift_p']) for n, v in em.items() if n != 'lag 1')
    lag1 = em['lag 1']
    flap_shift = sorted(-em[n]['shift_p'] for n in ('flap 1', 'flap 2', 'flap 3', 'flap 4'))
    h = []
    h.append('<section role="tabpanel" id="panel-hart" aria-labelledby="tab-hart" class="view" hidden>')
    h.append('<p class="vf-kicker">Validation · HART-II\'s blade as published · 109.0 rad/s · two presets</p>')
    h.append('<h2 class="section-title">HART-II in the program</h2>')
    h.append('<p class="vf-lede">HART-II is a Mach-scaled model of the Bo-105\'s hingeless main rotor, scaled by %g in radius: '
             'four blades of %g m radius and %g mm chord, turning at 1041 rpm (Lim et al. 2003). DLR publishes its blade, its '
             'airfoil and its geometry, and three groups have published the blade\'s natural frequencies. Given the published '
             'blade, with nothing tuned, does the program reproduce them? This tab sets out the rotor as the presets enter it, '
             'checks the program against two models of its own equations, compares it with each published source, and names '
             'the gaps that remain and their causes.</p>' % (ref['hart2']['properties']['radius_scaling'],
                                                             ref['hart2']['properties']['radius'],
                                                             ref['hart2']['properties']['chord'] * 1000))
    h.append('<div class="vf-find good"><b>With CAMRAD II\'s inputs the program reproduces CAMRAD II\'s three published '
             'frequencies within %.2f per cent.</b>' % largest_camrad)
    h.append('<p>Lag 1 differs by %s per cent, flap 1 by %s per cent and torsion 1 by %s per cent, with the precone of 2.5°. '
             % (pct(camrad[0]), pct(camrad[1]), pct(camrad[2])) +
             ('The torsion of the four blades measured in the shake test, %g to %g per revolution with rotation, brackets the '
              'program\'s %.3f.</p>' % (min(shake), max(shake), b['torsion 1']) if bracket else
              'The torsion of the four blades measured in the shake test, %g to %g per revolution with rotation, does not '
              'bracket the program\'s %.3f.</p>' % (min(shake), max(shake), b['torsion 1'])))
    h.append('<p>Against DLR\'s finite elements and UMARC/I, the two lag modes agree within %.2f per cent and flap 1 within '
             '%.1f per cent. Flap 2 and flap 3 lie %.1f to %.1f per cent below both, for a cause that Section 4 traces to '
             'DLR\'s hub.</p></div>' % (lag_all, max(abs(x) for x in flap1.values()), min(high), max(high)))
    h.append('<div class="vf-find bad"><b>The air\'s loads do not yet reach the hub.</b><p>Each blade bears its lift and drag, '
             'but the shaft, the airframe and the drivers receive neither (Section 5). The frequencies and the blades\' thrust '
             'and power do not depend on this.</p></div>')
    h.append('<p class="vf-meta">Program installed %s (commit <span class="vf-src">%s</span>) · presets '
             '<code>hart2_rotor_setup.txt</code> and <code>hart2_rotor_radii_setup.txt</code>, run by the service · the '
             'frequencies from runs in vacuo at 109.0 rad/s · the data of <code>physics/rotorcraft-dynamics/presets</code></p>'
             % (esc(installed), esc(commit)))
    h.append('<p class="hart-apply">Apply a preset in Set up: <button type="button" class="ghost-btn" data-preset="hart2_dlr">'
             'HART-II (DLR\'s table)</button> <button type="button" class="ghost-btn" data-preset="hart2_radii">HART-II '
             '(CAMRAD II\'s inputs)</button></p>')

    h.append('<h3 class="vf-h">1. The rotor and its sources</h3>')
    h.append('<p class="body">Table 1 gives each setting of HART-II, its source, and the entry of the program that the presets '
             'set to it. The sources are DLR\'s rotor definition files and AFDD\'s spreadsheet of the same data, which agree at '
             'every station of the blade (the README of <code>presets</code> lists both). The two presets differ in one entry, '
             'the mass moments of the section, as Section 4 explains.</p>')
    h.append('<figure class="wide"><p class="fig-title">Table 1. HART-II\'s settings, their sources, and the presets\' entries</p>' +
             settings_table(ref, dlr) +
             '<figcaption>Every setting is published except the air\'s density. The program\'s solidity is 4c/(πR) = '
             '%.4f, against the %.3f of DLR\'s file.</figcaption></figure>' % (4 * dlr['chord'][0][0] / (math.pi * dlr['tip']),
                                                                                 ref['hart2']['properties']['solidity']))

    h.append('<h3 class="vf-h">2. The blade from the shaft\'s axis</h3>')
    h.append('<p class="body">DLR tabulates the blade\'s section at %d stations, from the shaft\'s axis to the tip: the mass per '
             'unit length, the stiffness of the axis, of the flap, of the lag and of the twist, two mass moments, the offset of '
             'the centre of mass and the pretwist. The arm from the axis to the pitch bearing at %g m belongs to the hub; the '
             'blade\'s root region follows to the cut-out at %g m, and the airfoil beyond it. The program reads the table as a '
             'beam of stations: each constant is linear between stations, the curvatures turn with the pretwist, the mass is '
             'placed at its centre of mass, the arm inside the bearing does not pitch, and the control is a spring at the '
             'bearing. Set up shows the table under Blades, a row a station.</p>' % (
                 len(dlr['stations']), dlr['bearing'], ref['hart2']['properties']['root_cutout']))
    h.append('<p class="body">A solid rectangle cannot be HART-II\'s section. An isotropic rectangle with its axial and bending '
             'stiffnesses would need a Poisson\'s ratio of %s to match its torsion, beyond the limit of 0.5 '
             '(<code>hart_reference.txt</code>). The beam of stations reads the section\'s constants as fields of the span, '
             'whatever produced them.</p>' % rt['nu'])

    h.append('<h3 class="vf-h">3. The program against its own equations</h3>')
    h.append('<p class="body">I expected the program\'s frequencies, read from its free vibration, to agree with an independent '
             'linear model of the same terms (<code>hart_beam_model.py</code>) within a few tenths of a per cent. I also expected '
             'the difference to grow with the speed, since the program vibrates about its deformed equilibrium and the model '
             'about the straight blade under its tension. Figure 1 draws both at six speeds.</p>')
    h.append('<figure class="wide" id="hart-fan"><p class="fig-title">Figure 1. The natural frequencies of HART-II\'s blade '
             'against the rotor speed, the program\'s runs against the linear model of its terms</p><div class="frame"><div '
             'class="plot"></div></div><p class="vf-graph-read" id="hart-fan-read" aria-live="polite">Point at a speed to read '
             'its modes.</p><figcaption>Both axes are over Ω₀ = 109.0 rad/s. Filled marks joined by solid lines are '
             'the program, one run a speed (<code>hart2_in_vacuo_setup.txt</code> at each speed, precone 0, since the model has '
             'none); dashed lines are the model; the rings at 1.0 are the published frequencies of DLR, UMARC/I and CAMRAD II, '
             'which coincide where the sources agree, and the bar at 1.0 is the shake test\'s torsion of the four blades. A '
             'table gives every number.</figcaption><details class="tbl" id="hart-fan-table"><summary>The numbers of this '
             'figure</summary><div class="scroll"><table></table></div></details></figure>')
    h.append('<div class="vf-find good"><b>The program solves the equations it states.</b><p>Over the six speeds and the modes '
             'below 6 per revolution, the program differs from the linear model by at most %.3f per cent, at the highest speed, '
             'against at most %.3f per cent at %.1f rad/s. A second model of the same terms, '
             'linearized about the deformed equilibrium with the program\'s points and Gauss rule '
             '(<code>hart_equilibrium_model.py</code>), removes the difference: at 109.0 rad/s it agrees with the program within '
             '%.4f per cent in every frequency, and its static state agrees within %s of the largest value in every field. Of '
             'the linear model\'s difference, the stretch of the blade accounts for %.3f per cent in lag 1 and the deflections '
             'for %.3f per cent in torsion 1.</p></div>' % (
                 fan_large, fan_small, fan_low, diff0, sci(eq['first0']), eq['stretch']['lag 1'], eq['deflections']['torsion 1']))

    h.append('<h3 class="vf-h">4. The program against the published frequencies</h3>')
    h.append('<p class="body">Three sources publish the blade\'s frequencies at 109.0 rad/s: DLR\'s finite elements and UMARC/I, '
             'both in Table 4 of Kumar, Viswamurthy and Ganguli, and CAMRAD II (Lim et al. 2003), whose inputs AFDD\'s spreadsheet '
             'records. I expected lag and flap 1 to agree with every source, since the mass and the centrifugal stiffening govern '
             'them, and torsion to follow the inertia of the section that each source used.</p>')
    h.append('<figure class="wide"><p class="fig-title">Table 2. The program\'s frequencies with the precone, per revolution at '
             '109.0 rad/s, and its difference from each source</p>' + validation_table(d, m) +
             '<figcaption>The first two columns are the program with each preset\'s stations, in vacuo, from two revolutions of '
             '320 steps (<code>hart_program_modes.txt</code>). Each bracket is the program\'s difference from the source: from '
             'DLR and UMARC/I that of DLR\'s table, and for torsion also that of the radii; from CAMRAD II that of its own inputs, '
             'the radii.</figcaption></figure>')
    h.append('<div class="vf-find good"><b>DLR\'s radii of gyration are CAMRAD II\'s inputs, and they reproduce its frequencies.</b>'
             '<p>With the radii, the reference model finds that the control stiffness giving CAMRAD II\'s torsion of %g is %d N m/rad, '
             'against the published %g; with the mass moments it would be %d N m/rad (<code>hart_beam_model.txt</code>). The '
             'radii\'s polar moment outboard is %.0f per cent below the mass moments\' (%.6f against %.6f kg m), so the torsion of '
             'CAMRAD II\'s inputs lies %.1f per cent above that of DLR\'s table. AFDD removed the radii in %s, after CAMRAD II\'s '
             'runs of 2003.</p></div>' % (
                 cam['torsion 1'], k[('radii of gyration', 'CAMRAD II')], ref['hart2']['afdd']['scalars']['control_spring'],
                 k[('mass moments', 'CAMRAD II')], (1 - polar[1] / polar[0]) * 100, polar[1], polar[0], torsion_rise,
                 rt['radii_removed']))
    h.append('<div class="vf-find bad"><b>Flap 2 and flap 3 lie %.1f to %.1f per cent below DLR and UMARC/I.</b><p>They differ by '
             '%s and %s per cent from DLR, and by %s and %s per cent from UMARC/I; flap 1 differs by %s per cent from DLR. DLR\'s '
             'flap modes behave as if the blade were clamped in flap at the bearing. Clamped there, with each station\'s value up '
             'to the next station, the reference model gives DLR\'s flap 1, 2 and 3 within %.2f per cent. DLR\'s lag modes behave '
             'as if the arm flexed from the shaft\'s axis: clamped at the bearing, lag 1 is %.1f to %.1f per cent high '
             '(<code>hart_beam_model.txt</code>, part 4). The published data do not state a hub that is stiff in flap and soft in '
             'lag, so the program does not assume one.</p></div>' % (
                 min(high), max(high), pct(dif(a['flap 2'], pub['DLR']['flap 2'])), pct(dif(a['flap 3'], pub['DLR']['flap 3'])),
                 pct(dif(a['flap 2'], pub['UMARC/I']['flap 2'])), pct(dif(a['flap 3'], pub['UMARC/I']['flap 3'])),
                 pct(flap1['DLR']), clamp_flap, clamp_lag[0], clamp_lag[1]))
    h.append('<div class="vf-find note"><b>DLR\'s torsion follows from neither inertia with the published control stiffness.</b>'
             '<p>The reference model needs %d N m/rad for DLR\'s %g with the mass moments, or %d with the radii. The sources read '
             'do not state DLR\'s control stiffness. DLR\'s table as published, with its mass moments, gives %.3f, %.1f per cent '
             'below the least measured blade; its lag, flap 1 and lag 2 do not depend on the choice.</p></div>' % (
                 k[('mass moments', 'DLR')], pub['DLR']['torsion 1'], k[('radii of gyration', 'DLR')], a['torsion 1'],
                 (1 - a['torsion 1'] / min(shake)) * 100))

    h.append('<h3 class="vf-h">5. Hover at the test\'s thrust</h3>')
    h.append('<p class="body">The blade element of the program loads each beam with the lift a(α − α₀) and the '
             'drag of DLR\'s fit, from the cut-out to the tip, with the inflow of momentum theory on each annulus (Leishman, ch. 3). '
             'I expected it to match an independent quadrature of the same formulas (<code>hart_hover_check.py</code>) to its '
             'printed digits, and the hub to bear the rotor\'s thrust and torque.</p>')
    h.append('<div class="vf-find good"><b>The blade element matches an independent quadrature to every printed digit.</b><p>At a '
             'collective of 5° the program gives %.10g N and %.11g W a blade (service run %s), and the quadrature %.6f N and '
             '%.6f W. Without the angle of zero lift the thrust would be %.2f N. At the presets\' collective of %s°, which '
             'gives the test\'s C_T/σ = %s, each of the four beams bears %.2f N and needs %.0f W (service run %s, %.0f s): '
             '%.0f N and %.2f kW for the rotor, against the quadrature\'s %.2f N a blade. The preset of CAMRAD II\'s inputs gives '
             '%s digits, since the blade element reads the planform and not the section.</p></div>' % (
                 c['prog_T'], c['prog_P'], c['run_hover'], c['check_T'], c['check_P'], c['check_T_symmetric'],
                 c['collective'], c['ct_sigma'], c['T_dlr'][0], c['P_dlr'][0], c['run_dlr'], c['seconds_dlr'],
                 rotor_T, rotor_P / 1000, c['check_T_test'],
                 'the same' if (c['T_radii'], c['P_radii']) == (c['T_dlr'], c['P_dlr']) else 'different'))
    h.append('<div class="vf-find bad"><b>The air\'s loads reach neither the airframe nor the drivers.</b><p>The program writes '
             'each blade\'s lift and drag as work on the blade\'s own displacements, relative to its cap, so the cap\'s equations, '
             'and with them the hub, the shaft and the drivers, receive neither. With the monitors on, the airframe\'s vertical '
             'force averages %s N and the drivers\' power is %.3f W (service run %s), whereas the blades bear %.0f N and need '
             '%.2f kW; without the blade element the same rotor gives %s N and %.3f W (run %s). The shaft\'s vertical force '
             'changes from %s N to %.1f N while the airframe\'s does not, so that change stays inside the mechanism. The shaft\'s '
             'torque is %.4f N m against the %.0f N m that the blades\' power implies. The blade element\'s loads have been '
             'written this way since commit %s of %s, so the monitors of every run of the blade element share the defect, not '
             'only HART-II\'s. The presets leave the monitors off, and the caption of the blade element in Set up notes it. The '
             'frequencies in vacuo and the integrated thrust and power do not depend on it; how the blade deflects when its cap '
             'also bears the loads is not yet computed.</p></div>' % (
                 sci(c['mon_air_airframe_z']), c['mon_air_drivers'], c['run_mon_air'], rotor_T, rotor_P / 1000,
                 sci(c['mon_none_airframe_z']), c['mon_none_drivers'], c['run_mon_none'], signed(c['mon_none_force_z'], 1),
                 c['mon_air_force_z'], c['mon_air_torque'], rotor_P / OMEGA0, defect[0], defect[1]))
    h.append('<p class="body">The test flew at an advance ratio of 0.15 in descent, with the shaft tilted 5.3° back; the '
             'program models hover alone, so the test\'s loads are not compared here.</p>')

    h.append('<h3 class="vf-h">6. The precone</h3>')
    h.append('<p class="body">A precone of 2.5° raises every blade\'s span out of the hub\'s plane. The centrifugal load bends '
             'the blade back toward the plane: the tip droops %.4f mm below the coned axis, and the drooped tip is %.1f mm above '
             'the hub\'s plane, a cone of %.2f°. I expected the precone to lower the flap and lag frequencies by about a '
             'tenth of a per cent, since the centrifugal tension falls with cos²β, and a model about the coned '
             'equilibrium to reproduce both the droop and the shifts.</p>' % (c['droop_program'], c['tip_height'], c['cone']))
    h.append('<div class="vf-find good"><b>A model linearized about the coned equilibrium reproduces the program\'s droop and '
             'frequencies.</b><p>The model of Section 3 agrees with the program\'s static state within %s of the largest value in '
             'every field at 2.5°, and with its frequencies within %.3f per cent. The precone lowers the flap frequencies by '
             '%.3f to %.3f per cent, lag 1 by %.3f per cent, lag 2 by %.3f per cent and torsion 1 by %.3f per cent, and the model '
             'gives the same shifts within %.4f per cent except in lag 1. There the model\'s %s per cent against the program\'s %s '
             'is a difference of %s per revolution, inside the spread of the program\'s fit, %s per revolution between the halves '
             'of its record. A linear static solve about the straight coned blade (<code>hart_precone_static.py</code>) droops '
             '%.4f mm, %.2f per cent less.</p></div>' % (
                 sci(eq['first25']), diff25, flap_shift[0], flap_shift[-1], -lag1['shift_p'], -em['lag 2']['shift_p'],
                 -em['torsion 1']['shift_p'], shift_difference, signed(lag1['shift_m'], 3), signed(lag1['shift_p'], 3),
                 sci(abs(lag1['model25'] - lag1['prog25'])), sci(lag1['halves25']), c['droop_static'],
                 (1 - c['droop_static'] / c['droop_program']) * 100))

    h.append('<h3 class="vf-h">7. What this suggests</h3>')
    h.append('<p class="body">The program reproduces HART-II where the published inputs determine the result: CAMRAD II\'s three '
             'frequencies from CAMRAD II\'s inputs, the measured torsion, and every lag mode. Where the sources disagree with one '
             'another, the program follows the published data rather than a source\'s unstated choices. I am satisfied with the '
             'blade; I am uneasy that the hub does not yet feel the air.</p>')
    h.append('<ul class="vf-open"><li><b>The air\'s work on the hub.</b> The lift and the drag as the work of a force on the '
             'placement of each material point, cap and blade together, would give the cap, the hub, the shaft and the drivers '
             'their loads, and leave each blade\'s rows unchanged. The acceptance numbers are the airframe\'s %.0f N, the '
             'drivers\' %.2f kW and the shaft\'s %.0f N m, with the blades\' loads and frequencies unchanged.</li>'
             '<li><b>DLR\'s hub.</b> A hub stiff in flap at the bearing reproduces DLR\'s flap modes; a source that states it would '
             'make it a setting.</li>'
             '<li><b>The torsion target.</b> DLR\'s %g against CAMRAD II\'s %g and the shake test\'s %g to %g turns on the '
             'section\'s polar inertia and the control\'s stiffness, which the sources state differently.</li>'
             '<li><b>Forward flight.</b> The test\'s condition, an advance ratio of 0.15, needs the blade element of forward '
             'flight, and with it the hub\'s loads.</li><li><b>HART-I.</b> DLR\'s earlier rotor, of the same radius and chord, is '
             'the candidate for the next preset.</li></ul>' % (
                 rotor_T, rotor_P / 1000, rotor_P / OMEGA0, pub['DLR']['torsion 1'], cam['torsion 1'], min(shake), max(shake)))

    h.append('<details class="vf-method"><summary>How the numbers were computed</summary>')
    h.append('<h4>The runs</h4><p class="body">The frequencies come from the free vibration of a flexible blade at the azimuth of '
             '0°, the other three rigid with the stations\' mass: 33 span points (37 points, a point at every station, at the '
             'bearing and at the start of the spring\'s element), two revolutions of 320 steps of BDF(2), a kick of 10⁻⁴, '
             'gravity 0. <code>fan_reference/extract_natural_frequencies.py</code> fits the ringing record by a linear system and '
             'names each mode by the field that bears its kinetic energy; each mode\'s halves are the distances of the fits to the '
             'first and the second half of the record. The fan\'s six speeds are 0.2 to 1.1 of 109.0 rad/s. The hover runs are '
             'the presets themselves: four beams, one revolution of 80 steps from the equilibrium.</p>')
    h.append('<h4>The two models</h4><p class="body"><code>hart_beam_model.py</code> is linear about the straight blade under the '
             'tension of its radius. <code>hart_equilibrium_model.py</code> states every term of the program\'s beam of stations '
             'with exact derivatives, solves for the deformed equilibrium by Newton\'s method and linearizes about it, with the '
             'program\'s 37 points and 4 Gauss points a segment. It found one term of the program\'s that the first model omits: '
             'the hub turns about its centre of mass, %s micrometres off the shaft\'s axis, which moves the frequencies by at most '
             '%.5f per cent.</p>' % (eq['offset_um'], eq['axis']))
    h.append('<h4>The program and the service</h4><p class="body">The program is the one installed on %s, the build of commit '
             '%s. A short run through the service reproduced a local run of the same build record for record. The presets\' '
             'files are the setups the service wrote for runs %s and %s; <code>hart_checks.py</code> copies the runs\' lines into '
             '<code>hart_checks.txt</code>.</p>' % (esc(installed), esc(commit), c['run_dlr'], c['run_radii']))
    h.append('<h4>The sources</h4><p class="body">DLR\'s rotor definition data (<code>properties</code>, <code>structprop-hart2</code>, '
             '<code>NACA23012.C81</code>); AFDD\'s spreadsheet <code>hart2_blade_input_rel2.xls</code>; Lim et al., HART-II: '
             'Prediction of Blade-Vortex Interaction Loading, 29th European Rotorcraft Forum, 2003; Kumar, Viswamurthy and '
             'Ganguli, Correlation of helicopter rotor aeroelastic response with HART-II wind tunnel test data, Table 4. '
             '<code>presets/README.md</code> checks the data against itself.</p>')
    h.append('<p class="body">These numbers are measurements of the program against published values and against two models of '
             'its own terms. They are not a validation of the published values themselves, which disagree with one another by up '
             'to %.0f per cent in torsion.</p></details>' % (dif(pub['DLR']['torsion 1'], cam['torsion 1'])))
    h.append('</section>')
    return '\n'.join(h) + '\n'


STYLE = r'''
/* ---- version 51: the HART-II tab, in the Verification tab's voice; the presets beside Reset Setup; the stations' table ---- */
#panel-hart { --tw: 52rem; }
#panel-hart > *, #panel-hart details.vf-method > * { max-width: var(--tw); box-sizing: border-box; }
#panel-hart figure.wide { width: 100%; max-width: var(--tw); margin-inline: 0; }
#panel-hart .vf-kicker { font-family: var(--sans); font-size: 12px; font-weight: 600; letter-spacing: 0.08em; text-transform: uppercase; color: var(--muted); margin: 26px 0 4px; }
#panel-hart h2.section-title { padding-top: 6px; }
#panel-hart .vf-lede { font-size: 1.08rem; line-height: 1.6; color: var(--ink-2); border-left: 3px solid var(--accent); padding: 2px 0 2px 16px; margin: 18px 0 22px; }
#panel-hart .vf-meta { font-family: var(--sans); font-size: 13px; color: var(--muted); border-top: 1px solid var(--rule); border-bottom: 1px solid var(--rule); padding: 8px 0; margin: 0 0 8px; }
#panel-hart .vf-meta code, #panel-hart .vf-src { font-family: var(--mono); font-size: 12px; color: var(--ink-2); overflow-wrap: anywhere; }
#panel-hart h3.vf-h { font-family: var(--display, var(--sans)); font-size: 19px; font-weight: 600; margin: 34px 0 10px; padding-top: 12px; border-top: 1px solid var(--rule); }
#panel-hart .vf-find { border-left: 3px solid var(--ink-2); padding: 2px 0 2px 14px; margin: 18px 0; }
#panel-hart .vf-find > b:first-child { display: block; font-family: var(--sans); font-size: 15px; margin-bottom: 3px; color: var(--ink); }
#panel-hart .vf-find.good { border-left-color: var(--good); }
#panel-hart .vf-find.bad { border-left-color: var(--bad); }
#panel-hart .vf-find.note { border-left-color: var(--accent); }
#panel-hart .vf-find p { margin: 0.25rem 0; }
#panel-hart ul.vf-open { padding-left: 1.2rem; } #panel-hart ul.vf-open li { margin: 0.45rem 0; }
#panel-hart details.vf-method { margin: 34px 0 10px; border-top: 1px solid var(--rule); padding-top: 12px; }
#panel-hart details.vf-method > summary { font-family: var(--sans); font-weight: 600; font-size: 16px; cursor: pointer; color: var(--ink); }
#panel-hart details.vf-method h4 { font-family: var(--sans); font-size: 14px; font-weight: 600; margin: 18px 0 4px; }
#panel-hart table.vf-t { border-collapse: collapse; width: 100%; font-size: 13px; font-variant-numeric: tabular-nums; margin: 8px 0; }
#panel-hart table.vf-t th, #panel-hart table.vf-t td { text-align: right; padding: 4px 8px; border-bottom: 1px solid var(--rule); vertical-align: top; }
#panel-hart table.vf-t th { font-family: var(--sans); font-weight: 600; color: var(--ink-2); }
#panel-hart table.vf-t td:first-child, #panel-hart table.vf-t th:first-child, #panel-hart table.vf-t td.l { text-align: left; }
#panel-hart table.vf-t td.na { color: var(--muted); }
#panel-hart table.vf-t .d { color: var(--ink-2); white-space: nowrap; }
#panel-hart table.hart-set td { font-family: var(--sans); }
#panel-hart .hart-apply { font-family: var(--sans); font-size: 14px; color: var(--ink-2); display: flex; flex-wrap: wrap; align-items: center; gap: 8px; margin: 14px 0 4px; }
#panel-hart .vf-graph-read { font-size: 14px; color: var(--ink-2); margin: 8px 0 0; min-height: 1.4em; font-family: var(--sans); }
#panel-hart .fan-modelkey { stroke: var(--ink-2); stroke-width: 1.4; stroke-dasharray: 6 4; fill: none; }
#panel-hart table.hart-set th { text-align: left; }
/* the marks of a legend outside its chart take their series' colours, here and in the Fan plot, whose legend drew them black */
#panel-hart .legend .mk.s1, #panel-fan .legend .mk.s1 { fill: var(--c1); } #panel-hart .legend .mk.s2, #panel-fan .legend .mk.s2 { fill: var(--c2); }
#panel-hart .legend .mk.s3, #panel-fan .legend .mk.s3 { fill: var(--c3); } #panel-fan .legend .mk.s4 { fill: var(--c4); }
#panel-hart .legend .mk, #panel-fan .legend .mk { stroke: var(--surface); stroke-width: 1.2; }
#hart-fan svg { width: 100%; height: auto; display: block; }
#hart-fan .legend svg { width: 26px; height: auto; display: inline-block; }
#hart-fan .hart-ring { fill: none; stroke: var(--ink-2); stroke-width: 1.3; }
#hart-fan .hart-bar { stroke: var(--ink-2); stroke-width: 2.2; }
#hart-fan .hart-sel { stroke: var(--motion); stroke-width: 1; stroke-dasharray: 3 3; }
.setup-head .preset-row { display: inline-flex; flex-wrap: wrap; align-items: center; gap: 6px; }
.setup-head .preset-row .lbl { font-family: var(--sans); font-size: 12.5px; color: var(--muted); margin-right: 2px; }
p.preset-note { font-family: var(--sans); font-size: 13.5px; color: var(--ink-2); background: var(--surface); border: 1px solid var(--rule); border-left: 3px solid var(--accent); border-radius: 0 6px 6px 0; padding: 8px 12px; margin: 4px 0 10px; }
#decl-panel table.col-table input { width: 6.2rem; min-width: 0; }
table.col-table td.act { white-space: nowrap; }
table.col-table td.act button { font: inherit; font-size: 12.5px; color: var(--ink-2); background: var(--surface); border: 1px solid var(--rule); border-radius: 999px; padding: 1px 9px; cursor: pointer; }
table.col-table td.act button:hover { color: var(--ink); border-color: var(--accent); }
table.col-table td.act button:disabled { opacity: 0.4; cursor: not-allowed; }'''


FAN_SCRIPT = r'''
<script>
// The HART-II tab (page v51), Figure 1: the natural frequencies of HART-II's blade against the rotor speed, both over
// Omega_0 = 109.0 rad/s; the program's runs, one a speed, as filled marks by family joined by solid lines, the linear
// model of the program's terms (hart_beam_model.py) dashed, and the published frequencies at 109.0 rad/s as rings, with
// the shake test's torsion as a bar. The data are #hart-data, written by build_page_v51.py from presets/hart_fan.json,
// hart_reference.json and hart_beam_model.py.
(function () {
  'use strict';
  const byId = id => document.getElementById(id);
  const panel = byId('panel-hart');
  if (!panel) return;
  const D = JSON.parse(byId('hart-data').textContent);
  const NS = 'http://www.w3.org/2000/svg';
  const el = (tag, attrs, parent) => { const n = document.createElementNS(NS, tag); Object.keys(attrs || {}).forEach(k => n.setAttribute(k, attrs[k])); if (parent) parent.appendChild(n); return n; };
  const label = (parent, x, y, s, cls) => { const t = el('text', { x: x, y: y, class: cls }, parent); t.textContent = s; return t; };
  const FAMILY = { flap: 1, lag: 2, torsion: 3 };
  const kindOf = name => name.split(' ')[0];
  const fmt = v => (+v).toFixed(4);
  function mark(g, kind, x, y, r, cls) {
    if (kind === 'lag') return el('rect', { x: (x - r).toFixed(1), y: (y - r).toFixed(1), width: (2 * r).toFixed(1), height: (2 * r).toFixed(1), class: cls }, g);
    if (kind === 'torsion') return el('path', { d: 'M' + x.toFixed(1) + ',' + (y - 1.25 * r).toFixed(1) + 'L' + (x + 1.15 * r).toFixed(1) + ',' + (y + 0.85 * r).toFixed(1) + 'L' + (x - 1.15 * r).toFixed(1) + ',' + (y + 0.85 * r).toFixed(1) + 'Z', class: cls }, g);
    return el('circle', { cx: x.toFixed(1), cy: y.toFixed(1), r: r, class: cls }, g);
  }
  function keySvg(kind) {
    const c = FAMILY[kind];
    const shape = kind === 'lag' ? '<rect x="9.5" y="1.5" width="7" height="7" class="mk s' + c + '"/>' : kind === 'torsion' ? '<path d="M13,0.8L17,8.6L9,8.6Z" class="mk s' + c + '"/>' : '<circle cx="13" cy="5" r="3.6" class="mk s' + c + '"/>';
    return '<svg viewBox="0 0 26 10" width="26" height="10" aria-hidden="true"><line x1="1" y1="5" x2="25" y2="5" class="line s' + c + '" style="fill:none;stroke-width:2"/>' + shape + '</svg>';
  }
  const names = Object.keys(D.program).filter(k => FAMILY[kindOf(k)]);
  const speeds = [...new Set(names.flatMap(k => D.program[k].map(p => p[0])))].sort((a, b) => a - b);
  function table() {
    const t = byId('hart-fan-table').querySelector('table');
    let h = '<thead><tr><th>Ω/Ω₀</th><th>mode</th><th>program</th><th>model</th><th>difference</th></tr></thead><tbody>';
    speeds.forEach(x => names.forEach(k => {
      const p = D.program[k].find(q => Math.abs(q[0] - x) < 1e-9), m = D.model[k].find(q => Math.abs(q[0] - x) < 1e-9);
      if (!p || !m) return;
      h += '<tr><td>' + x.toFixed(2) + '</td><td>' + k + '</td><td>' + fmt(p[1]) + '</td><td>' + fmt(m[1]) + '</td><td>' + ((p[1] / m[1] - 1) * 100).toFixed(3) + ' %</td></tr>';
    }));
    Object.keys(D.published).forEach(src => Object.keys(D.published[src]).forEach(k => {
      h += '<tr><td>1.00</td><td>' + k + '</td><td colspan="3">' + src + ', published: ' + D.published[src][k] + '</td></tr>';
    }));
    h += '<tr><td>1.00</td><td>torsion 1</td><td colspan="3">the shake test with rotation, the four blades: ' + D.shake.join(', ') + '</td></tr>';
    t.innerHTML = h + '</tbody>';
  }
  function draw() {
    const fig = byId('hart-fan'), host = fig.querySelector('.plot');
    host.innerHTML = '';
    fig.querySelectorAll('.legend').forEach(e => e.remove());
    const W = 760, H = 520, M = { l: 58, r: 84, t: 24, b: 50 }, pw = W - M.l - M.r, ph = H - M.t - M.b;
    const X1 = 1.2, Y1 = Math.ceil(Math.max(...names.flatMap(k => D.program[k].map(p => p[1]))) + 0.5);
    const sx = v => M.l + (v / X1) * pw, sy = v => M.t + ph - (v / Y1) * ph;
    const svg = el('svg', { viewBox: '0 0 ' + W + ' ' + H, class: 'ch', role: 'img', 'aria-label': 'The natural frequencies of HART-II\'s blade against the rotor speed, both over 109.0 rad/s: the program\'s modes joined over six speeds, the linear model of its terms dashed, the published frequencies at 1.0 as rings and the shake test\'s torsion as a bar. A table gives every number.' }, host);
    const fit = () => { const w = svg.getBoundingClientRect().width; if (w > 0) svg.style.setProperty('--k', (w / W).toFixed(3)); };
    fit();
    if (window.ResizeObserver) new ResizeObserver(fit).observe(svg);
    const g = el('g', {}, svg);
    for (let y = 0; y <= Y1; y += 1) { el('line', { x1: M.l, x2: M.l + pw, y1: sy(y), y2: sy(y), class: 'grid' }, g); label(g, M.l - 8, sy(y) + 4, String(y), 'tick end'); }
    for (let i = 0; i <= 6; i++) { const x = i * 0.2, xx = sx(x); el('line', { x1: xx, x2: xx, y1: M.t + ph, y2: M.t + ph + 5, class: 'tickmark' }, g); label(g, xx, M.t + ph + 19, String(+x.toFixed(1)), 'tick mid'); }
    el('line', { x1: M.l, x2: M.l + pw, y1: M.t + ph, y2: M.t + ph, class: 'base' }, g);
    el('line', { x1: M.l, x2: M.l, y1: M.t, y2: M.t + ph, class: 'base' }, g);
    label(g, M.l + pw / 2, H - 8, 'Ω/Ω₀, the rotor speed', 'axlabel mid');
    const yl = label(g, 16, M.t + ph / 2, 'ω/Ω₀, the natural frequency', 'axlabel mid');
    yl.setAttribute('transform', 'rotate(-90 16 ' + (M.t + ph / 2) + ')');
    const rev = el('g', { class: 'fan-rev' }, svg), revLabels = [];
    for (let n = 1; n <= 8; n++) {
      const xe = Math.min(X1, Y1 / n);
      el('line', { x1: sx(0), y1: sy(0), x2: sx(xe), y2: sy(n * xe) }, rev);
      if (xe === X1) revLabels.push({ x: sx(X1) + 4, y: sy(n * X1) + 4, text: n + '/rev' });
      else label(rev, sx(xe), M.t - 6, n + '/rev', 'reflabel mid');
    }
    const clip = el('clipPath', { id: 'hart-clip' }, el('defs', {}, svg));
    el('rect', { x: M.l, y: M.t, width: pw, height: ph }, clip);
    const gm = el('g', { 'clip-path': 'url(#hart-clip)' }, svg);
    names.forEach(k => {
      const c = FAMILY[kindOf(k)];
      el('path', { d: D.model[k].map((p, i) => (i ? 'L' : 'M') + sx(p[0]).toFixed(1) + ',' + sy(p[1]).toFixed(1)).join(''), class: 'line dash thin s' + c }, gm);
    });
    const labels = [];
    names.forEach(k => {
      const kind = kindOf(k), c = FAMILY[kind], pts = D.program[k];
      el('path', { d: pts.map((p, i) => (i ? 'L' : 'M') + sx(p[0]).toFixed(1) + ',' + sy(p[1]).toFixed(1)).join(''), class: 'line s' + c }, svg);
      const gg = el('g', {}, svg);
      pts.forEach(p => mark(gg, kind, sx(p[0]), sy(p[1]), 3.4, 'mk s' + c));
      const last = pts[pts.length - 1];
      labels.push({ x: sx(last[0]) + 8, y: sy(last[1]) + 4, text: k });
    });
    const rings = el('g', {}, svg);
    Object.keys(D.published).forEach(src => Object.keys(D.published[src]).forEach(k => el('circle', { cx: sx(1).toFixed(1), cy: sy(D.published[src][k]).toFixed(1), r: 6.5, class: 'hart-ring' }, rings)));
    el('line', { x1: sx(1) + 11, x2: sx(1) + 11, y1: sy(Math.min(...D.shake)).toFixed(1), y2: sy(Math.max(...D.shake)).toFixed(1), class: 'hart-bar' }, rings);
    labels.sort((a, b) => a.y - b.y);
    for (let i = 1; i < labels.length; i++) if (Math.abs(labels[i].x - labels[i - 1].x) < 60 && labels[i].y - labels[i - 1].y < 13) labels[i].y = labels[i - 1].y + 13;
    labels.forEach(l => label(svg, l.x, l.y, l.text, 'dlabel vf-halo'));
    // a ray's label at the right edge steps clear of a mode's label beside it
    revLabels.forEach(r => {
      labels.forEach(l => { if (r.x < l.x + 7.5 * l.text.length && r.x + 38 > l.x && Math.abs(r.y - l.y) < 12) r.y = r.y <= l.y ? l.y - 12 : l.y + 12; });
      label(rev, r.x, r.y, r.text, 'reflabel');
    });
    const lg = document.createElement('div');
    lg.className = 'legend';
    lg.innerHTML = ['flap', 'lag', 'torsion'].map(k => '<span>' + keySvg(k) + ' ' + k + ', the program</span>').join('') +
      '<span><svg viewBox="0 0 26 10" width="26" height="10" aria-hidden="true"><line x1="1" y1="5" x2="25" y2="5" class="fan-modelkey"/></svg> the linear model of its terms</span>' +
      '<span><svg viewBox="0 0 26 12" width="26" height="12" aria-hidden="true"><circle cx="13" cy="6" r="5" class="fan-refpt"/></svg> published at 109.0 rad/s</span>' +
      '<span><svg viewBox="0 0 26 12" width="26" height="12" aria-hidden="true"><line x1="13" y1="1" x2="13" y2="11" style="stroke:var(--ink-2);stroke-width:2.2"/></svg> the shake test\'s torsion</span>' +
      '<span><svg viewBox="0 0 26 10" width="26" height="10" aria-hidden="true"><line x1="1" y1="9" x2="25" y2="1" class="fan-revkey"/></svg> n per revolution</span>';
    fig.querySelector('.frame').insertBefore(lg, host);
    // hover: the modes at the speed nearest the pointer, the program against the model, and at 1.0 the sources
    const read = byId('hart-fan-read');
    const sel = el('line', { class: 'hart-sel', x1: -99, x2: -99, y1: M.t, y2: M.t + ph }, svg);
    const ov = el('rect', { x: M.l, y: M.t, width: pw, height: ph, class: 'overlay' }, svg);
    function show(x) {
      sel.setAttribute('x1', sx(x)); sel.setAttribute('x2', sx(x));
      const parts = names.map(k => {
        const p = D.program[k].find(q => Math.abs(q[0] - x) < 1e-9), m = D.model[k].find(q => Math.abs(q[0] - x) < 1e-9);
        if (!p) return '';
        let s = k + ' ' + fmt(p[1]) + (m ? ' (model ' + fmt(m[1]) + ')' : '');
        if (Math.abs(x - 1) < 1e-9) Object.keys(D.published).forEach(src => { if (D.published[src][k] !== undefined) s += ', ' + src + ' ' + D.published[src][k]; });
        return s;
      }).filter(Boolean);
      read.textContent = 'Ω/Ω₀ = ' + x.toFixed(2) + ' (' + (x * D.omega0).toFixed(1) + ' rad/s): ' + parts.join('; ') + '.';
    }
    ov.addEventListener('pointermove', ev => {
      const p = svg.createSVGPoint(); p.x = ev.clientX; p.y = ev.clientY;
      const x = p.matrixTransform(svg.getScreenCTM().inverse()).x;
      show(speeds.reduce((a, b) => (Math.abs(sx(b) - x) < Math.abs(sx(a) - x) ? b : a)));
    });
    ov.addEventListener('pointerleave', () => { sel.setAttribute('x1', -99); sel.setAttribute('x2', -99); read.textContent = 'Point at a speed to read its modes.'; });
  }
  let done = false;
  function once() { if (done) return; done = true; table(); draw(); }
  if (!panel.hidden) once();
  document.addEventListener('hart-shown', once);
})();
</script>
'''


SETUP_JS = r'''
  // the presets of published rotors (page v51): every field at the program's default, then the preset's values, each
  // the committed setup that the service ran (physics/rotorcraft-dynamics/presets); an entry the declaration read here
  // lacks is named, not dropped silently
  const PRESETS_OF_ROTORS = JSON.parse(byId('rotor-presets').textContent);
  function applyPreset(id) {
    const p = PRESETS_OF_ROTORS[id];
    if (!p) return;
    setup = {};
    try { localStorage.removeItem(STORE); } catch (e) { /* storage unavailable */ }
    schema.entries.forEach(e => { setup[e.name] = clone(e.default); });
    const lacking = [];
    Object.keys(p.values).forEach(k => { if (entryOf(k)) setup[k] = clone(p.values[k]); else lacking.push(k); });
    oneMotion();
    syncControls();
    changed();
    const note = byId('preset-note');
    note.hidden = false;
    note.innerHTML = '<b>' + esc(p.name) + '.</b> ' + esc(p.note) + (lacking.length ? ' The declaration read here has no entry ' +
      lacking.map(k => '<code>' + esc(k) + '</code>').join(', ') + ', so ' + (lacking.length === 1 ? 'it is' : 'they are') + ' not set.' : '');
  }
  document.querySelectorAll('[data-preset]').forEach(b => b.addEventListener('click', () => {
    applyPreset(b.dataset.preset);
    if (b.closest('#panel-hart')) document.getElementById('tab-setup').click();
  }));
'''


COLUMNS_JS = r'''
  // a table of points whose columns the program names, other than the march's intervals (the stations of a beam's
  // section, page v51): a row a point and a column a named column, as the program writes them; a row is split at its
  // midpoint, the mean of it and the next, which changes nothing of a table read linearly between its rows, or removed
  const COLUMN_UNITS = { stations: { radius: 'm', mass: 'kg/m', axial: 'N', flap: 'N m²', lag: 'N m²', torsion: 'N m²', flapwise: 'kg m', edgewise: 'kg m', offset: 'm', pretwist: '°' } };
  const columnTable = e => '<div class="scroll"><table class="bladegrid col-table" id="ct-' + e.name + '"></table></div>';
  function renderColumns(e) {
    const t = byId('ct-' + e.name);
    if (!t) return;
    const v = Array.isArray(setup[e.name]) ? setup[e.name] : [], units = COLUMN_UNITS[e.name] || {};
    let h = '<thead><tr><th scope="col">row</th>' + e.columns.map(c => '<th scope="col">' + esc(c.name) + (units[c.name] ? '<span class="entry">' + esc(units[c.name]) + '</span>' : '') + '</th>').join('') +
      '<th scope="col"><span class="sr">split or remove the row</span></th></tr></thead><tbody>';
    v.forEach((r, k) => {
      h += '<tr><th scope="row">' + (k + 1) + '</th>' + e.columns.map((col, c) => '<td>' + (col.kind === 'choice'
        ? '<select data-k="' + k + '" data-c="' + c + '" aria-label="' + esc(col.name) + ' of row ' + (k + 1) + '">' + col.choices.map(x => '<option value="' + esc(x) + '"' + (x === r[c] ? ' selected' : '') + '>' + esc(x) + '</option>').join('') + '</select>'
        : '<input type="number" step="any" inputmode="decimal" data-k="' + k + '" data-c="' + c + '" aria-label="' + esc(col.name) + ' of row ' + (k + 1) + '" value="' + (finite(r[c]) ? r[c] : '') + '">') + '</td>').join('') +
        '<td class="act"><button type="button" data-split="' + k + '"' + (k >= v.length - 1 || v.length >= e.most ? ' disabled' : '') + ' title="a row midway to the next, the mean of the two">split</button> ' +
        '<button type="button" data-drop="' + k + '"' + (v.length <= e.least ? ' disabled' : '') + '>remove</button></td></tr>';
    });
    t.innerHTML = h + '</tbody>';
  }
'''


SPLIT_JS = r'''  // a row of a table of named columns split at its midpoint or removed (page v51)
  panel.addEventListener('click', ev => {
    const b = ev.target.closest('button[data-split], button[data-drop]');
    if (!b) return;
    const holder = b.closest('[data-name]'), e = holder && entryOf(holder.dataset.name);
    if (!e || !e.columns || !Array.isArray(setup[e.name])) return;
    const v = setup[e.name];
    if (b.dataset.split !== undefined) {
      const k = +b.dataset.split;
      if (k < v.length - 1 && v.length < e.most) v.splice(k + 1, 0, v[k].map((x, c) => e.columns[c].kind === 'real' && finite(x) && finite(v[k + 1][c]) ? (x + v[k + 1][c]) / 2 : clone(x)));
    } else if (v.length > e.least) v.splice(+b.dataset.drop, 1);
    renderColumns(e);
    changed();
  });
'''


DESIGNER_JS = r'''    // under a beam of stations a run takes each beam's mass and inertia from the stations, not from these strips
    // (page v51): the integral of the mass, linear between stations, and of the mass times r², exact by Simpson's rule
    const stationsNote = () => {
      const t = setup.stations;
      if (!entryOf('section') || setup.section !== 'stations' || !Array.isArray(t) || t.length < 2) return '';
      const lo = finite(setup.root) ? setup.root : 0.44, hi = finite(setup.tip) ? setup.tip : 2;
      let m = 0, I = 0;
      for (let k = 0; k + 1 < t.length; k++) {
        const r0 = t[k][0], r1 = t[k + 1][0], a = Math.max(lo, r0), b = Math.min(hi, r1);
        if (!(b > a) || !(r1 > r0)) continue;
        const at = r => t[k][1] + (t[k + 1][1] - t[k][1]) * (r - r0) / (r1 - r0), c = (a + b) / 2;
        m += (b - a) * (at(a) + at(b)) / 2;
        I += (b - a) / 6 * (at(a) * a * a + 4 * at(c) * c * c + at(b) * b * b);
      }
      return 'Under <code>section</code> = stations, however, a run takes each beam\'s mass from the stations, ' + sig(m, 4) + ' kg from ' + boundText(lo) + ' m to ' + boundText(hi) + ' m with a moment of inertia of ' + sig(I, 4) + ' kg m² about the shaft, so these two sums do not apply to it. ';
    };
'''


PROBLEMS_JS = r'''    // a beam of stations, the root and the blade element, as the program refuses them before it builds the rotor
    // (rotorcraft_dynamics, page v51)
    const models = AZIMUTHS().map(a => setup['blade_' + a]);
    const sectioned = !!entryOf('section') && setup.section === 'stations' && models.includes('beam');
    if (sectioned) {
      if (setup.laws !== 'written') out.push(['laws', 'A beam of stations is of the written laws: set the laws to written.']);
      if (models.some(k => k === 'plate' || k === 'solid')) out.push(['section', 'The stations state a beam\'s section: with a plate or a solid flexible, set the section to rectangle.']);
      if (AZIMUTHS().some(a => setup['blade_' + a] === 'beam' && setup['method_' + a] !== 'finite_element')) out.push(['section', 'A beam of stations has a point at every station, by Hermite\'s cubics: set the mesh of every beam to finite_element.']);
      if (finite(setup.strips) && setup.strips > 1) out.push(['strips', 'A beam of stations has no thickness to design: set the strips to 1.']);
      if (entryOf('study') && setup.study && setup.study !== 'physics') out.push(['study', 'The stations do not state the section\'s fibres, so the stress that a study bounds is not stated: set the study to physics.']);
      if (finite(setup.control_stiffness) && setup.control_stiffness > 0 && !(setup.bearing > setup.root && setup.bearing < setup.tip)) out.push(['bearing', 'The control\'s spring acts at the bearing, within the span: the root below the bearing and the bearing below the tip, or a control stiffness of 0 for a rigid control.']);
    }
    if (entryOf('section') && finite(setup.root) && setup.root < 0.44 && !sectioned) out.push(['root', 'A blade begins at the caps\' outer face, 0.44 m, unless a flexible beam of stations takes in the arm from the hub: set the root to 0.44, or the section to stations with a beam.']);
    const air = entryOf('aerodynamics');
    if (air && applies(air) && setup.aerodynamics === 'blade_element' && models.some(k => k === 'plate' || k === 'solid')) out.push(['aerodynamics', 'The blade element loads a beam, its lift on the flap and its drag on the lag: with a plate or a solid flexible, set the aerodynamics to lift_coefficient.']);
'''


def build(s, describe, installed, commit):
    d, ref = data()
    c = checks()
    m = modes_with_precone()
    rt = reference_text()
    pre = presets(describe, c, rt)
    bm = beam_model()
    eq = equilibrium()
    defect = loads_commit()
    when = installed.replace(' EST', '').replace(' ', ' at ', 1) + ' EST'

    # ---- the declaration recorded in the page: the installed program's, as the service returns it ----
    schema = dict(describe)
    schema['installed'] = installed
    schema['limits'] = {'span_points': 33, 'hours': 4, 'images': 1, 'instants': 7201, 'texts': []}
    s = re.sub(r'(<script type="application/json" id="rotor-schema">).*?(</script>)',
               lambda mm: mm.group(1) + blob(schema) + mm.group(2), s, count=1, flags=re.S)
    s = once(s, 'those recorded in this page, declared by the program installed on 2026-11-29 at 19:30:41 EST, built '
                'against the library of commit c388fc5',
             'those recorded in this page, declared by the program installed on %s, the build of commit %s' % (when, commit))
    s = once(s, 'the declaration recorded in this page, of the program installed on 2026-11-29 at 19:30:41 EST;',
             'the declaration recorded in this page, of the program installed on %s;' % when)

    # ---- the presets beside Reset Setup, their note, and their values ----
    s = once(s, '<button type="button" id="setup-reset" class="ghost-btn" title="Every field at the program\'s default">'
                'Reset Setup</button>\n</div>',
             '<span class="preset-row" role="group" aria-label="Presets of published rotors"><span class="lbl">Presets</span>'
             '<button type="button" class="ghost-btn" data-preset="hart2_dlr" title="HART-II\'s rotor as DLR tabulates its '
             'blade, in hover at the test\'s thrust">HART-II (DLR\'s table)</button><button type="button" class="ghost-btn" '
             'data-preset="hart2_radii" title="HART-II\'s rotor with the inputs of CAMRAD II\'s published frequencies">HART-II '
             '(CAMRAD II\'s inputs)</button><button type="button" id="setup-reset" class="ghost-btn" title="Every field at the '
             'program\'s default">Reset Setup</button></span>\n</div>\n<p class="preset-note" id="preset-note" aria-live="polite" '
             'hidden></p>')
    s = once(s, '\n<script type="application/json" id="rotor-schema">',
             '\n<script type="application/json" id="rotor-presets">' + blob(pre) + '</script>'
             '\n<script type="application/json" id="rotor-schema">')
    s = once(s, "    schema.entries.forEach(e => { setup[e.name] = clone(e.default); });\n    oneMotion();\n    syncControls();\n"
                "    changed();\n  });\n\n  // ---- setup.txt: saved or copied ----",
             "    schema.entries.forEach(e => { setup[e.name] = clone(e.default); });\n    oneMotion();\n    syncControls();\n"
             "    changed();\n    byId('preset-note').hidden = true;\n  });\n" + SETUP_JS + "\n  // ---- setup.txt: saved or copied ----")

    # ---- the stations' table ----
    s = once(s, "    if (e.kind === 'points') return '<div class=\"pts\" id=\"' + id + '\"></div>';",
             "    if (e.kind === 'points' && e.columns) return columnTable(e);\n"
             "    if (e.kind === 'points') return '<div class=\"pts\" id=\"' + id + '\"></div>';")
    s = once(s, "  function syncControls() {", COLUMNS_JS.lstrip('\n') + "  function syncControls() {")
    s = once(s, "    schema.entries.filter(e => e.kind === 'points' && !e.columns).forEach(renderPoints);\n    renderIntervals();",
             "    schema.entries.filter(e => e.kind === 'points' && !e.columns).forEach(renderPoints);\n"
             "    schema.entries.filter(e => e.kind === 'points' && e.columns && e.name !== 'intervals').forEach(renderColumns);\n"
             "    renderIntervals();")
    s = once(s, "      if (e.columns) renderIntervals(); else renderPoints(e);",
             "      if (e.name === 'intervals') renderIntervals(); else if (e.columns) renderColumns(e); else renderPoints(e);")
    s = once(s, "  // a motion chosen: its entry yes, the others no\n", SPLIT_JS + "  // a motion chosen: its entry yes, the others no\n")
    s = once(s, "        if (x < e.low[c] || x > e.high[c]) return 'numbers from ' + boundText(e.low[c]) + ' to ' + boundText(e.high[c]) + ' at point ' + (k + 1);\n      }\n      return '';",
             "        if (x < e.low[c] || x > e.high[c]) return 'numbers from ' + boundText(e.low[c]) + ' to ' + boundText(e.high[c]) + ' at point ' + (k + 1);\n      }\n"
             "      // the radii of a table of stations ascend, as the program refuses them otherwise (page v51)\n"
             "      const rc = e.columns ? e.columns.findIndex(col => col.name === 'radius') : -1;\n"
             "      if (rc >= 0) for (let k = 1; k < v.length; k++) if (!(v[k][rc] > v[k - 1][rc])) return 'rows whose radii ascend; row ' + (k + 1) + ' is not beyond row ' + k;\n"
             "      return '';")
    s = once(s, "    if (setup.newton_order > 1 && setup.newton_chord === 'yes') out.push",
             PROBLEMS_JS + "    if (setup.newton_order > 1 && setup.newton_chord === 'yes') out.push")

    # ---- the page's blade element: the angle of zero lift, the airfoil from the caps' outer face, the monitors ----
    s = once(s, "    const n = chordList.length, L = span / spans, rule = gauss(Math.max(1, Math.min(12, (degree > 0 ? degree : 3) + 1)));",
             "    // the airfoil from the caps' outer face, 0.44 m, as the program's (page v51); the angle of zero lift in radians\n"
             "    const cut = Math.max(root, G.root), z0 = fin(values.zero_lift) ? Math.PI / 180 * values.zero_lift : 0;\n"
             "    const n = chordList.length, L = (tip - cut) / spans, rule = gauss(Math.max(1, Math.min(12, (degree > 0 ? degree : 3) + 1)));")
    s = once(s, "      const lam = (sig * a / 16) * (Math.sqrt(1 + 32 * th * rb / (sig * a)) - 1), al = th - lam / rb, qd = 0.5 * G.rho * (Om * r) ** 2;\n"
                "      const Lp = qd * c * a * al, Dp = qd * c * (d[0] + d[1] * al + d[2] * al * al);",
             "      const lam = (sig * a / 16) * (Math.sqrt(1 + 32 * (th - z0) * rb / (sig * a)) - 1), al = th - lam / rb, qd = 0.5 * G.rho * (Om * r) ** 2;\n"
             "      const Lp = qd * c * a * (al - z0), Dp = qd * c * (d[0] + d[1] * al + d[2] * al * al);")
    s = once(s, "        balance: Math.abs(8 * lam * lam - sig * a * (th * rb - lam)) / Math.max(8 * lam * lam, Number.MIN_VALUE) };",
             "        balance: Math.abs(8 * lam * lam - sig * a * ((th - z0) * rb - lam)) / Math.max(8 * lam * lam, Number.MIN_VALUE) };")
    s = once(s, "      const p = at(root + L * (j + 0.5 + 0.5 * s)), w = rule.w[i] * L / 2;",
             "      const p = at(cut + L * (j + 0.5 + 0.5 * s)), w = rule.w[i] * L / 2;")
    s = once(s, "    const names = ['speed', 'pitch', 'twist', 'lift_slope', 'drag_polar', 'span_points', 'strips', 'chord', 'blade_pitch',",
             "    const names = ['speed', 'pitch', 'twist', 'lift_slope', 'zero_lift', 'root', 'tip', 'monitors', 'drag_polar', 'span_points', 'strips', 'chord', 'blade_pitch',")
    s = once(s, "'The residual of the momentum balance, 8λ² = σa(θr̄ − λ), verifies this page\\'s closed form for λ alone. ",
             "'The lift is a(α − α₀), α₀ the angle of zero lift, and the residual of the momentum balance, 8λ² = σa((θ − α₀)r̄ − λ), verifies this page\\'s closed form for λ alone. ' +\n"
             "      (finite(setup.root) && setup.root < 0.44 ? 'The airfoil begins at the caps\\' outer face, 0.44 m, as the program\\'s does; this page integrates over the airfoil alone, on span_points − 1 spans of it, whereas the program\\'s points there are those of the stations, so the two integrals agree to the quadrature\\'s accuracy rather than to rounding. ' : '') +\n      '")
    s = once(s, "      (az.length ? '' : ' No blade of this setup is a beam, so none bears these loads;",
             "      (setup.monitors === 'yes' ? ' With the monitors on, the shaft, the airframe and the drivers do not receive these loads, since the program writes them as work on each blade\\'s displacement relative to its cap (the HART-II tab, Section 5).' : '') +\n"
             "      (az.length ? '' : ' No blade of this setup is a beam, so none bears these loads;")

    # ---- the designer's ledger: under a beam of stations a run takes the mass from the stations ----
    s = once(s, "    const led = bdLedger(s), aero = hoverLoads(s), mean = led.A / BD.span;",
             DESIGNER_JS + "    const led = bdLedger(s), aero = hoverLoads(s), mean = led.A / BD.span;")
    s = once(s, "byId('bd-aero-note').innerHTML = 'The mass, the inertia and the solidity are sums over the strips at the Material group\\'s density. ",
             "byId('bd-aero-note').innerHTML = 'The mass, the inertia and the solidity are sums over the strips at the Material group\\'s density. ' + stationsNote() + '")

    # ---- the designer's HART-II: the exact blade is the preset ----
    s = once(s, "The section is the program\\'s solid rectangle of the Material group\\'s values, not the structure of the HART-II blade.' },",
             "The section is the program\\'s solid rectangle of the Material group\\'s values, not the structure of the HART-II blade. "
             "HART-II\\'s blade itself, its section tabulated along the span from the shaft\\'s axis, is the preset HART-II (DLR\\'s table) beside Reset Setup.' },")

    # ---- the HART-II tab: its button, its hash, its panel, its data, its figure and its style ----
    s = once(s, 'aria-selected="false" tabindex="-1">Verification</button>',
             'aria-selected="false" tabindex="-1">Verification</button><button type="button" role="tab" id="tab-hart" '
             'aria-controls="panel-hart" aria-selected="false" tabindex="-1">HART-II</button>')
    s = once(s, "'tab-verify': 'verification', ", "'tab-verify': 'verification', 'tab-hart': 'hart-ii', ")
    s = once(s, "  if (tab.id === 'tab-fan') document.dispatchEvent(new CustomEvent('fan-shown'));",
             "  if (tab.id === 'tab-fan') document.dispatchEvent(new CustomEvent('fan-shown'));\n"
             "  if (tab.id === 'tab-hart') document.dispatchEvent(new CustomEvent('hart-shown'));")
    s = once(s, '\n<section role="tabpanel" id="panel-guide"',
             '\n' + tab(d, ref, m, c, pre, bm, rt, eq, defect, installed, commit) +
             '<script type="application/json" id="hart-data">' + blob(d) + '</script>'
             '\n<section role="tabpanel" id="panel-guide"')
    s = once(s, '\n/* ---- the Verification tab: a note on one study, its findings in boxes, its method collapsed at the end ---- */',
             STYLE + '\n/* ---- the Verification tab: a note on one study, its findings in boxes, its method collapsed at the end ---- */')
    s = once(s, "  document.addEventListener('fan-shown', draw);\n})();\n</script>\n",
             "  document.addEventListener('fan-shown', draw);\n})();\n</script>\n" + FAN_SCRIPT)
    return s


if __name__ == '__main__':
    live, out, describe_path, installed, commit = sys.argv[1:6]
    s = open(live, encoding='utf-8').read()
    assert s.startswith('<!DOCTYPE html>')
    describe = json.load(open(describe_path))
    open(out, 'w', encoding='utf-8').write(build(s, describe, installed, commit))
    print('wrote', out)
