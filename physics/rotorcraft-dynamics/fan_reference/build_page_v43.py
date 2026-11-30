"""Builds version 43 of the rotorcraft page from version 42 (the live page's read-back, which
telemetry/pages/rotorcraft_dynamics.html was at commit 7d65427): the Verification tab of the program installed
2026-11-30 09:51:32 EST, with the closure of aa7592a, filled from fan_fix.json, the checks of
run_reference_speed_checks_v43.sh (the json of check_reference_speed_v43.py), the shares of the torsion terms
(program_beam_model, as torsion_gap_by_term.py) and the closure's smoke tests; the program before the closure (fan.json)
is drawn for reference in Figure 3. The tab's sources are verify_panel_v43.html, verify_v43.js and verify_v43.css;
version 42's (verify_panel.html, verify.js, verify.css) are left as they are, for build_page_v42.py.

    python3 -I build_page_v43.py <v42.html> <checks_v43.json> <out.html>

The page is read with or without the service's outer wrapper; the output is the inner page, the text to publish."""
import json, os, re, sys

FAN = os.path.dirname(os.path.abspath(__file__))
src, checks_path, out = sys.argv[1:4]
sys.argv = [sys.argv[0], FAN]                       # dymore_torsion_model reads its directory from argv
sys.path.insert(0, FAN)
import numpy as np                                  # noqa: E402
from dymore_torsion_model import torsion            # noqa: E402
from scipy.optimize import fsolve, brentq           # noqa: E402
import rotating_beam_model, dymore_bending_model    # noqa: E402
import program_beam_model                           # noqa: E402

INSTALLED = '2026-11-30 09:51:32 EST'
INSTALLED_BEFORE = '2026-11-30 00:45:06 EST'
SERVICE_REF = '20261130-095149-f7b881'
SHARE = 0.9                                         # a mode is named when one field bears this share of its kinetic energy

page = open(src, encoding='utf-8').read()
i0 = page.index('<!DOCTYPE html>')
if i0 > 0:                                          # the service's wrapper: its head before the page, its closing tags after
    assert page[:i0].startswith('<!doctype html><html><head><meta charset=utf8>'), page[:60]
    s = page[i0:page.rindex('</body></html>')]
else:
    s = page
assert s.rstrip().endswith('</body></html>'), s[-60:]
F = json.load(open(os.path.join(FAN, 'fan_fix.json')))
F_file = json.load(open(os.path.join(FAN, 'fan_fix.json')))
P = json.load(open(os.path.join(FAN, 'fan.json')))
C = json.load(open(checks_path))
SMOKE = open(os.path.join(FAN, 'closure_smoke_tests.txt')).read()

def sci(v, digits=2):
    if v == 0:
        return '0'
    e = int(np.floor(np.log10(abs(v))))
    m = v / 10 ** e
    if round(m, digits - 1) >= 10:
        m, e = m / 10, e + 1
    sup = str.maketrans('-0123456789', '⁻⁰¹²³⁴⁵⁶⁷⁸⁹')
    return ('%.*f' % (digits - 1, m)).replace('-', '−') + '×10' + str(e).translate(sup)

def ssci(v, digits=2):
    return ('+' if v > 0 else '−') + sci(abs(v), digits)

def pc(v):
    """A relative value as per cent, to two significant digits below one per cent and to one decimal above."""
    a = abs(100 * v)
    return ('%.2g' % a if a < 1 else '%.1f' % a) + ' %'

def pc2(v):
    """As pc, to two decimals above one per cent."""
    a = abs(100 * v)
    return ('%.2g' % a if a < 1 else '%.2f' % a) + ' %'

def spc(v):
    """A signed relative value as per cent, to two significant digits."""
    return ('+' if v >= 0 else '−') + '%.2g' % abs(100 * v) + ' %'

# ---- the installed program's data: the mixed mode left unnamed, the torsion of the program's terms the complete law
mixed = [(p['ratio'], m) for p in F['program'] for m in p['modes'] if m['share'] < SHARE]
assert len(mixed) == 1 and abs(mixed[0][0] - 0.6) < 1e-9 and mixed[0][1]['name'] == 'lag 3', mixed
mixed_mode = mixed[0][1]
for p in F['program']:
    p['modes'] = [m for m in p['modes'] if m['share'] >= SHARE]
assert all(m['share'] >= SHARE for p in P['program'] for m in p['modes'])      # no mode of the earlier program falls short
fixed = {e['name']: e for e in F['model_program_fixed']}
assert sorted(fixed) == ['torsion 1', 'torsion 2']
F['model_program'] = [fixed.get(e['name'], e) for e in F['model_program']]
mp = {e['name']: {round(q[0], 6): q[1] for q in e['pts']} for e in F['model_program']}
for m in F['matches']:
    if m['name'].startswith('torsion'):
        m['model_program'] = mp[m['name']][round(m['ratio'], 6)]
        m['diff_model_program'] = (m['program'] - m['model_program']) / m['model_program'] if m['program'] is not None else None
tors_greatest = max(abs(m['diff_model_program']) for m in F['matches'] if m['name'].startswith('torsion'))
assert tors_greatest < 3.5e-4, tors_greatest
# the earlier program and its terms, without the propeller moment, for Figure 3; that model is the same in both files
model_program_before = [e for e in P['model_program'] if e['name'].startswith('torsion')]
assert model_program_before == [e for e in F_file['model_program'] if e['name'].startswith('torsion')]
assert max(abs(m['diff_model_program']) for m in P['matches'] if m['name'].startswith('torsion')) < 3.7e-4
by = {}
for p in P['program']:
    for m in p['modes']:
        if m['name'].startswith('torsion'):
            by.setdefault(m['name'], []).append([p['ratio'], m['f']])
program_before = [{'name': k, 'kind': 'torsion', 'pts': sorted(v)} for k, v in sorted(by.items())]
assert [len(e['pts']) for e in program_before] == [12, 12]
assert F['near'] == P['near'] and F['dymore'] == P['dymore'] and F['model'] == P['model']

M = F['matches']
def most(key, pred, matches=M):
    vals = [abs(m[key]) for m in matches if m[key] is not None and pred(m['name'])]
    return max(vals) if vals else float('nan')
flap = lambda n: n.startswith('flap')
lag = lambda n: n.startswith('lag')
tors = lambda n: n.startswith('torsion')
model = {e['name']: e for e in F['model']}
rows, ratios, names = np.array(F['dymore']['rows']), F['dymore']['ratios'], F['dymore']['names']
def dym_vs_model(nm):
    return max(abs(model[nm]['pts'][j][1] - rows[names[j].index(nm), j]) / rows[names[j].index(nm), j] for j in range(len(ratios)))
def match(matches, nm, r):
    return next(m for m in matches if m['name'] == nm and abs(m['ratio'] - r) < 1e-6)

# ---- the checks at Omega_ref on the installed binary (check_reference_speed_v43.py)
assert C['listed_against_sweep'][0] == 0.0, C['listed_against_sweep']
step_check, rates_check = C['twice_the_step'][0], C['ten_times_the_rates'][0]
left_least = min(p['least_left_out'] for p in F['program'] if p['least_left_out'] is not None)
named = [(p['ratio'], m) for p in F['program'] for m in p['modes']]
named_greatest = max(abs(m['re']) for r, m in named)
f3 = next(m for r, m in named if abs(r - 0.4) < 1e-6 and m['name'] == 'flap 3')
assert abs(f3['re']) == named_greatest
others_re = max(abs(m['re']) for r, m in named if m is not f3)
least_share = min(m['share'] for r, m in named)

# ---- the shares of the torsion terms in the model of the program's complete terms (as torsion_gap_by_term.py)
shares = {}
for r in (0.1, 1.0, 1.2):
    full = program_beam_model.torsion(r, 1.0, 1.0)[0]
    shares[r] = {'warp': full / program_beam_model.torsion(r, 1.0, 1.0, warping=False)[0] - 1,
                 'trap': full / program_beam_model.torsion(r, 0.0, 1.0)[0] - 1,
                 'both': full / program_beam_model.torsion(r, 0.0, 1.0, warping=False)[0] - 1,
                 'prop': full / program_beam_model.torsion(r, 1.0, 0.0)[0] - 1, 'full': full,
                 'neither': program_beam_model.torsion(r, 0.0, 1.0, warping=False)[0]}
gap_file = open(os.path.join(FAN, 'torsion_gap_by_term.txt')).read()
for r in (0.1, 1.0, 1.2):
    w = shares[r]
    line = ('complete-term model, torsion 1 at %.1f: warping restraint %+.3f%%, trapeze %+.3f%%, both %+.3f%%, propeller moment %+.3f%%'
            % (r, 100 * w['warp'], 100 * w['trap'], 100 * w['both'], 100 * w['prop']))
    assert line in gap_file, line                    # the shares are those of torsion_gap_by_term.txt
# the accounting of torsion 1 at Omega_ref: program/complete, the two terms, the stretch, DYMORE's model/DYMORE
t1 = match(M, 'torsion 1', 1.0)
j10 = ratios.index(1.0)
dmod = model['torsion 1']['pts'][j10][1]
acc = {'prog': t1['program'] / shares[1.0]['full'] - 1, 'both': shares[1.0]['both'],
       'stretch': shares[1.0]['neither'] / dmod - 1, 'dym': dmod / t1['dymore'] - 1}
assert abs((1 + acc['prog']) * (1 + acc['both']) * (1 + acc['stretch']) * (1 + acc['dym']) - (1 + t1['diff'])) < 1e-12
assert abs(acc['prog'] + acc['stretch'] + acc['dym']) < 0.1 * acc['both']

# ---- the fit of the trapeze and propeller coefficients to the rise of the two torsion modes, 0.1 to 1.0
def fit_rise(program, guess):
    prog = {round(p['ratio'], 6): {m['name']: m['f'] for m in p['modes']} for p in program}
    rise = np.array([prog[1.0]['torsion %d' % k] / prog[0.1]['torsion %d' % k] for k in (1, 2)])
    res = lambda q: (program_beam_model.torsion(1.0, q[0], q[1])[:2] / program_beam_model.torsion(0.1, q[0], q[1])[:2]) / rise - 1.0
    q = fsolve(res, guess, xtol=1e-12)
    assert np.max(np.abs(res(q))) < 1e-9, res(q)
    return q
fit = fit_rise(F['program'], [1.0, 0.8])
fit_before = fit_rise(P['program'], [1.0, 0.2])
print('fit of alpha, beta: the closure %.5f %.5f, before %.5f %.5f' % (fit[0], fit[1], fit_before[0], fit_before[1]))
def rise_t1(matches, key):
    d = sorted([m for m in matches if m['name'] == 'torsion 1'], key=lambda m: m['ratio'])
    return d[-1][key] / d[0][key] - 1

# ---- the models' convergence: doubling the elements
conv = []
rel = lambda a, b, n: [abs(a[k] - b[k]) / b[k] for k in range(n)]
for r in (0.1, 1.2):
    a, b = dymore_bending_model.frequencies(r, ne=64), dymore_bending_model.frequencies(r, ne=128)
    conv += rel(a['flap'], b['flap'], 6) + rel(a['inplane'], b['inplane'], 2)
    conv += rel(torsion(r, 0.0, 1.0, False, ne=64), torsion(r, 0.0, 1.0, False, ne=128), 2)
    for stretched in (True, False):
        a, b = program_beam_model.frequencies(r, stretched, ne=64, gamma=0.0), program_beam_model.frequencies(r, stretched, ne=128, gamma=0.0)
        conv += rel(a['flap'], b['flap'], 6) + rel(a['inplane'], b['inplane'], 2) + rel(a['torsion'], b['torsion'], 2)
    for args in ((1.0, 1.0, True), (1.0, 0.0, True), (1.0, 1.0, False), (0.0, 1.0, False), (0.0, 1.0, True)):
        al, be, wa = args
        conv += rel(program_beam_model.torsion(r, al, be, ne=256, warping=wa), program_beam_model.torsion(r, al, be, ne=512, warping=wa), 2)
print('model convergence, greatest relative change on doubling the elements: %.2e' % max(conv))
near = [n for n in F['near'] if not n['safe']]
assert len(near) == 1 and abs(near[0]['ratio'] - 0.4) < 1e-9, near
nr = near[0]
dev = nr['deviation']

runs_table = ('<table class="vf-t"><thead><tr><th>Ω/Ω<sub>ref</sub></th><th>run</th><th>instants</th><th>step, μs</th>'
              '<th>rank of the states</th><th>misfit of the law</th><th>discarded</th></tr></thead><tbody>')
for p in F['program']:
    runs_table += ('<tr><td>%.1f</td><td class="l"><code>%s</code></td><td>%d</td><td>%.2f</td><td>%d of %d</td><td>%s</td><td>%d</td></tr>'
                   % (p['ratio'], p['run'], p['instants'], 1e6 * p['step'], p['rank'], p['states'], sci(p['fit']), p['left_out']))
runs_table += '</tbody></table>'

# ---- the stretch, the outlier and the shear (the models are those of version 42)
B = rotating_beam_model.BEAM
EPS_ROOT = B['m'] * (1.2 * rotating_beam_model.OMEGA_REF) ** 2 * B['L'] ** 2 / 2 / B['EA']
herm32 = torsion(0.001, 0.0, 0.0, True, ne=32)[0] / torsion(0.001, 0.0, 0.0, True, ne=256)[0] - 1
f3m = match(M, 'flap 3', 0.4)
lin = {e['name']: dict((round(q[0], 6), q[1]) for q in e['pts']) for e in F['model_program_linear'] if not tors(e['name'])}
mod = {e['name']: dict((round(q[0], 6), q[1]) for q in e['pts']) for e in F['model']}
shear = lambda pred: max((lin[n][r] - mod[n][r]) / mod[n][r] for n in lin if pred(n) for r in lin[n])
beta = np.array([brentq(lambda x: 1 + np.cos(x) * np.cosh(x), (k - 0.5) * np.pi - 1.2, (k - 0.5) * np.pi + 1.2) for k in range(1, 7)])
j01 = ratios.index(0.1)
short = np.array([(model['flap %d' % k]['pts'][j01][1] - rows[names[j01].index('flap %d' % k), j01]) / model['flap %d' % k]['pts'][j01][1] for k in range(1, 7)])
cfit = np.dot(short, beta ** 2) / np.dot(beta ** 2, beta ** 2)
flap_beta = np.max(np.abs(short / (cfit * beta ** 2) - 1))
lag1_end = match(M, 'lag 1', max(ratios))
bend = lambda m: (flap(m['name']) or lag(m['name']))
all_prog_model = most('diff_model_program', lambda n: True)
assert all_prog_model == abs(f3m['diff_model_program']), (all_prog_model, f3m['diff_model_program'])

# ---- the closure's smoke tests (closure_smoke_tests.txt)
def twist(run):
    g = re.search(run + r'[^\n]*collective tip_phi (\S+) against (\S+),', SMOKE)
    return float(g.group(1)), float(g.group(2))
written_after, written_before = twist('20261130-100005-20645e')
dry_after, dry_before = twist('20261130-100233-091a97')
air_after, air_before = twist('20261130-100102-45f2ba')
hand = re.search(r'= (\S+) rad \(J = c t\^3/3\) to (\S+) rad', SMOKE)
cap = re.search(r'The cap reaches (\S+) degrees', SMOKE).group(1)
pair_gap = re.search(r'differ by (\d+) per cent in the twist', SMOKE).group(1)
air_ratio = (dry_after - dry_before) / (air_after - air_before)
WORDS = {k: w for k, w in enumerate('zero one two three four five six seven eight nine ten eleven twelve thirteen fourteen fifteen'.split())}
assert 2 <= round(air_ratio) <= 15, air_ratio
print('the closure under the collective: written %+.3e against %+.3e; the change dry over with air %.2f' % (written_after, written_before, air_ratio))

fill = {
    'installed': INSTALLED, 'installed_before': INSTALLED_BEFORE, 'service_ref': SERVICE_REF,
    'poisson': '0.4382', 'kick': '10⁻⁴', 'step_check': sci(step_check), 'kick_check': sci(rates_check),
    'left_least': sci(left_least), 'named_greatest': sci(named_greatest), 'others_re': sci(others_re),
    'n_freq': str(sum(1 for m in M if m['program'] is not None)),
    'flap_prog_dym': pc(most('diff', flap)), 'lag1_prog_dym': pc(most('diff', lambda n: n == 'lag 1')),
    'lag2_prog_dym': pc(most('diff', lambda n: n == 'lag 2')), 'tor1_prog_dym': pc(most('diff', lambda n: n == 'torsion 1')),
    'tor2_prog_dym': pc(most('diff', lambda n: n == 'torsion 2')),
    'all_prog_model': pc(all_prog_model), 'bend_typ': pc(max(abs(m['diff_model_program']) for m in M if bend(m) and m is not f3m)),
    'bend_prog_model': pc(max(most('diff_model_program', flap), most('diff_model_program', lag))),
    'tor_prog_model': pc(tors_greatest), 'tor_dym_model': pc(max(dym_vs_model('torsion 1'), dym_vs_model('torsion 2'))),
    'flap3_miss': pc(f3m['diff_model_program']), 'flap3_re': sci(abs(f3['re'])),
    'eps_root': '%.2f %%' % (100 * EPS_ROOT), 'lin_lag1': pc(most('diff_model_program_linear', lambda n: n == 'lag 1')),
    'tor_rest': pc(max(abs(m['diff_model_program']) for m in M if abs(m['ratio'] - 0.1) < 1e-6 and tors(m['name']))),
    'tor33_1': pc2(C['torsion_33'][0]), 'tor33_2': pc2(C['torsion_33'][1]), 'tor65_1': pc2(C['torsion_65'][0]),
    'tor65_2': pc2(C['torsion_65'][1]), 'bend65': sci(C['bending_65_against_33'][0]),
    'flap_shear': pc(shear(flap)), 'lag2_shear': pc(shear(lambda n: n == 'lag 2')), 'lag1_shear': pc(shear(lambda n: n == 'lag 1')),
    'flap1_short': pc(dym_vs_model('flap 1')), 'flap6_short': pc(dym_vs_model('flap 6')),
    'flap_beta': '%.0f per cent' % (100 * flap_beta), 'lag2_tim_dym': pc(dym_vs_model('lag 2')),
    'lag2_prog_model': pc(most('diff_model_program', lambda n: n == 'lag 2')),
    'lag1_tim_dym': pc((lag1_end['dymore'] - lag1_end['model']) / lag1_end['model']),
    'warp_01': pc2(shares[0.1]['warp']), 'warp_ref': pc2(shares[1.0]['warp']), 'warp_12': pc2(shares[1.2]['warp']),
    'trap_01': pc2(shares[0.1]['trap']), 'trap_ref': pc2(shares[1.0]['trap']), 'trap_12': pc2(shares[1.2]['trap']),
    'prop_ref': pc2(shares[1.0]['prop']), 'both_ref': pc2(acc['both']),
    'stretch_ref': spc(acc['stretch']), 'prog_model_ref': spc(acc['prog']), 'dym_model_ref': spc(acc['dym']),
    'tor1_ref_dym': pc2(t1['diff']), 'tor1_12_dym': pc2(match(M, 'torsion 1', 1.2)['diff']),
    'tor1_ref_dym_before': pc2(match(P['matches'], 'torsion 1', 1.0)['diff']),
    'tor1_12_dym_before': pc2(match(P['matches'], 'torsion 1', 1.2)['diff']),
    'tor2_ref_dym': pc(match(M, 'torsion 2', 1.0)['diff']), 'tor2_ref_dym_before': pc(match(P['matches'], 'torsion 2', 1.0)['diff']),
    'fit_alpha': '%.4f' % fit[0], 'fit_beta': ('%.4f' % fit[1]).replace('-', '−'),
    'fit_alpha_before': '%.4f' % fit_before[0], 'fit_beta_before': ('%.5f' % fit_before[1]).replace('-', '−'),
    'prop_rise': pc(rise_t1(M, 'dymore')), 'prog_rise': pc(rise_t1(M, 'program')), 'prog_rise_before': pc(rise_t1(P['matches'], 'program')),
    'coll_cap': cap, 'coll_before': ssci(written_before), 'coll_after': ssci(written_after),
    'coll_gen_before': ssci(dry_before), 'coll_gen_after': ssci(dry_after),
    'hand_lo': sci(float(hand.group(1)), 3), 'hand_hi': sci(float(hand.group(2)), 3),
    'air_ratio': WORDS[round(air_ratio)], 'written_generated': pair_gap + ' %',
    'step_us': '%.0f' % (1e6 * np.median([p['step'] for p in F['program']])), 'runs_table': runs_table, 'model_conv': sci(max(conv)),
    'mixed_f': '%.2f' % mixed_mode['f'], 'mixed_re': sci(abs(mixed_mode['re'])), 'mixed_share': '%.2f' % mixed_mode['share'],
    'least_share': '%.3f' % least_share,
    'near_gap': pc(nr['gap']),
    'near_names': '%s and %s' % tuple(sorted(nr['names'], key=lambda n: (n.split()[0] != 'lag', n))),
    'near_settled': 'rows %d and %d are %s and %s, an assignment that departs from the two trends by %s in all, against %s for the other'
                    % (nr['rows'][0], nr['rows'][1], nr['names'][0], nr['names'][1], pc(min(dev.values())), pc(max(dev.values()))),
    'lag_offset': '21.7 μm',
}
# ---- Table 1: the terms the calculus generates (derive_energy_terms.py), what each means, which code has it (the program's
# column from its source, DYMORE's inferred from its table) and its size on the strip (torsion_gap_by_term.py, frequency_shift_of_missing_terms.py)
CT = json.load(open(os.path.join(FAN, 'energy_terms.json')))
TS = json.load(open(os.path.join(FAN, 'frequency_shift_of_missing_terms.json')))
gen = {k: set(v['generated_by']) for k, v in CT['terms'].items()}
BOTH, TURNED, TIMO = 'both placements', 'the turned section only; the linear placement gives +½<i>m</i><sub>22</sub>Ω²φ²', 'Timoshenko\'s placement only'
def assert_calculus(cell, keys):
    for k in keys:
        g = gen[k]
        if cell == BOTH:
            assert {'program', 'turned'} <= g, (k, g)
        elif cell == TURNED:
            assert 'turned' in g and 'program' not in g, (k, g)
        elif cell == TIMO:
            assert g == {'timoshenko'}, (k, g)
        else:
            assert {'program', 'turned'} <= g, (k, g)
NOTE_ONLY = {'softening_m22': {'program'}, 'rotary_centrifugal_lag': {'program'},
             'shear_of_stretch': {'program', 'turned', 'timoshenko'}, 'total_derivative': {'turned', 'timoshenko'}}
for k, g in NOTE_ONLY.items():
    assert gen[k] == g, (k, gen[k])
sb = lambda base, sub: '<i>%s</i><sub><i>%s</i></sub>' % (base, sub)
ph = lambda sub: 'φ<sub><i>%s</i></sub>' % sub
I = lambda k: '<i>I</i><sub>%s</sub>' % k
N0h, m22h, m33h, Ref = '<i>N</i><sub>0</sub>', '<i>m</i><sub>22</sub>', '<i>m</i><sub>33</sub>', 'Ω<sub>ref</sub>'
tor_dym = max(dym_vs_model('torsion 1'), dym_vs_model('torsion 2'))
lag2_dym, lag1_dym = dym_vs_model('lag 2'), (lag1_end['dymore'] - lag1_end['model']) / lag1_end['model']
flap_dym = max(dym_vs_model('flap %d' % k) for k in range(1, 7))
# a cell of DYMORE's column says yes or no only where the term moves a frequency by more than the model of DYMORE's
# terms misses DYMORE in that family
assert min(shares[1.0]['trap'], shares[1.0]['warp'], shares[1.0]['prop']) > 10 * tor_dym
assert TS['rotary_lag2']['at_ref'] > 5 * lag2_dym and shear(lambda n: n == 'lag 2') - TS['rotary_lag2']['greatest'] > 10 * lag2_dym
assert TS['rotary_flap']['greatest'] < flap_dym and TS['gyroscopic_crossing']['greatest'] < tor_dym and TS['warping_inertia']['greatest'] < tor_dym
cor = max(TS['rows'], key=lambda q: q['coriolis_lag1'])
assert abs(cor['ratio'] - 1.2) < 1e-9 and cor['coriolis_lag1'] > lag1_dym
assert all(abs(q['gyroscopic']) <= TS['gyroscopic']['greatest'] for q in TS['rows'])
ROWS = [
    ('Strain energy <i>W</i>, generated by the program from Green\'s strain of its placement',),
    ('Stretch', '½<i>EA</i>(1 + ε)² %s²' % sb('u', 'x'), 'the axis resists lengthening', BOTH, 'generated', 'yes',
     'sets the axial modes', ['stretch']),
    ('Bending', '½<i>E</i>(1 + ε)²(%s %s² + %s %s²)' % (I('f'), sb('w', 'xx'), I('l'), sb('v', 'xx')),
     'the section resists curving, in flap and in lag', BOTH, 'generated', 'yes', 'sets the flap and lag branches', ['bending']),
    ('Twist', '½<i>GJ</i>(1 + ε/2)² %s², <i>J</i> = <i>ch</i>³/3' % ph('x'), 'the section resists twisting, as Saint-Venant\'s thin strip',
     BOTH, 'generated', 'yes', 'sets the torsion branches', ['twist']),
    ('Tension on the slope', '½%s(%s² + %s² + %s²)' % (N0h, sb('u', 'x'), sb('v', 'x'), sb('w', 'x')),
     'the tension pulls a bent axis straight, as in a string', BOTH, 'generated', 'yes', 'raises the bending branches with the speed',
     ['tension_slope']),
    ('Trapeze effect', '½(%s/<i>A</i>) %s %s²' % (N0h, I('p'), ph('x')),
     'a twist turns the outer fibres into helices, which the tension pulls straight', BOTH, 'generated', 'no',
     '+%s in torsion 1' % pc2(shares[1.0]['trap']), ['trapeze']),
    ('Warping restraint', '½<i>E</i>Γ(1 + ε)² %s², Γ = <i>c</i>³<i>h</i>³/144' % ph('xx'),
     'the clamp stops the section warping, so a twist near the root strains its fibres along the span', BOTH, 'generated', 'no',
     '+%s in torsion 1' % pc2(shares[1.0]['warp']), ['warping']),
    ('The stretch', 'the factors 1 + ε above, and ½(%s/<i>A</i>)(%s %s² + %s %s² + Γ%s²)' % (N0h, I('f'), sb('w', 'xx'), I('l'), sb('v', 'xx'), ph('xx')),
     'the spinning strip is stretched, and each stiffness is measured from the unstretched strip', BOTH, 'generated', 'not determined',
     '%s in lag 1 at 1.2 %s, %s in torsion 1' % (fill['lin_lag1'], Ref, fill['stretch_ref']), ['tension_curvature']),
    ('Shear', '½<i>GA</i>[(%s − ψ<sub>3</sub>)² + (%s + ψ<sub>2</sub>)²]' % (sb('v', 'x'), sb('w', 'x')),
     'the section need not stay normal to the bent axis', TIMO, 'outside its hypothesis', 'yes, <i>kGA</i> = 21.67 MN',
     'with rotary inertia, up to %s in lag 2, %s in lag 1 and %s in flap' % (fill['lag2_shear'], fill['lag1_shear'], fill['flap_shear']), ['shear']),
    ('Kinetic energy <i>T</i>, formed by hand in the program from the mass, the moments and the twist',),
    ('Translation', '½<i>m</i>(%s² + %s² + %s²)' % (sb('u', 't'), sb('v', 't'), sb('w', 't')), 'the mass of the axis', BOTH, 'by hand', 'yes',
     'sets every branch', ['translation']),
    ('Centrifugal field', '½<i>m</i>Ω²(<i>u</i>² + <i>v</i>²)', 'a point moved outward or sideways in the plane of rotation is pulled harder, which softens lag and stretch',
     BOTH, 'by hand', 'yes', 'cancels most of the tension\'s gain in lag', ['centrifugal_axis']),
    ('Coriolis', '<i>m</i>Ω(<i>u</i> %s − <i>v</i> %s)' % (sb('v', 't'), sb('u', 't')), 'a point moving along the span is pushed sideways, which couples stretch and lag',
     BOTH, 'by hand', 'yes', '%.2f %% in lag 1 at 1.2 %s' % (100 * cor['coriolis_lag1'], Ref), ['coriolis']),
    ('Polar inertia', '½(%s + %s) %s²' % (m22h, m33h, ph('t')), 'the section resists the rate of twist', BOTH, 'by hand', 'yes',
     'sets the torsion branches', ['polar']),
    ('Propeller moment', '−½(%s − %s)Ω²φ²' % (m33h, m22h), 'the centrifugal field pulls the chord toward the plane of rotation', TURNED,
     'by hand, since <span class="vf-src">aa7592a</span>; absent before', 'yes', '+%s in torsion 1' % pc2(shares[1.0]['prop']), ['propeller']),
    ('Rotary inertia of bending', '½(%s %s² + %s %s²) + ½%sΩ² %s²' % (m33h, sb('v', 'xt'), m22h, sb('w', 'xt'), m22h, sb('w', 'x')),
     'the section turns as the axis bends, and resists turning', 'both placements; the linear one adds ½%sΩ²%s²' % (m33h, sb('v', 'x')), 'absent',
     'yes in lag; not discernible in flap', '%s in lag 2, %s in lag 1, %s in flap' % (pc(TS['rotary_lag2']['at_ref']), pc(TS['rotary_lag1']['at_ref']),
                                                                                   pc(TS['rotary_flap']['at_ref'])), ['rotary', 'rotary_centrifugal_flap']),
    ('Gyroscopic pair of flap and twist', '%sΩ(%s %s − φ %s)' % (m22h, sb('w', 'x'), ph('t'), sb('w', 'xt')),
     'a section tilting in flap while it spins is turned in twist, and the reverse', BOTH, 'absent', 'not discernible',
     '%s where flap 3 crosses torsion 1, near %s; at most %s at the twelve speeds' % (sci(TS['gyroscopic_crossing']['greatest']), Ref,
                                                                                    sci(TS['gyroscopic']['greatest'])), ['gyroscopic']),
    ('Warping inertia', '½ρΓ(%s² + Ω²%s²)' % (ph('xt'), ph('x')), 'the warping of the section carries mass', BOTH, 'absent', 'not discernible',
     'at most %s in torsion' % sci(TS['warping_inertia']['greatest']), ['warping_inertia', 'warping_centrifugal']),
]
covered = set(NOTE_ONLY)
terms_table = ('<table class="vf-t vf-terms"><thead><tr><th>Term, its density and what it means</th><th>Generated by the calculus</th>'
               '<th>The program</th><th>DYMORE, from its table</th><th>On the strip</th></tr></thead><tbody>')
for row in ROWS:
    if len(row) == 1:
        terms_table += '<tr class="grp"><td colspan="5">%s</td></tr>' % row[0]
        continue
    name, dens, mean, calc, prog, dym, size, keys = row
    assert_calculus(calc, keys)
    covered |= set(keys)
    terms_table += ('<tr><td><b>%s</b><span class="eq">%s</span><span class="mean">%s</span></td><td>%s</td><td>%s</td><td>%s</td><td>%s</td></tr>'
                    % (name, dens, mean, calc, prog, dym, size))
terms_table += '</tbody></table>'
assert covered == set(CT['terms']), set(CT['terms']) ^ covered
before_t1 = match(P['matches'], 'torsion 1', 1.0)['program'] / t1['program'] - 1
assert before_t1 < 0 and TS['linear_placement_t1']['at_ref'] < before_t1
fill.update({'terms_table': terms_table, 'rotary_lag2': pc(TS['rotary_lag2']['at_ref']),
             'linear_t1': pc2(-TS['linear_placement_t1']['at_ref']), 'before_t1': pc2(-before_t1),
             'gyro_cross_ratio': '%.3f' % TS['gyroscopic_crossing']['ratio']})
embed = {'omega_ref': F['omega_ref'], 'source': 'examples/rotating_beam/dymore_freq.dat of the TACS repository',
         'installed': INSTALLED, 'installed_before': INSTALLED_BEFORE,
         'dymore': F['dymore'], 'program': F['program'], 'model': F['model'], 'model_program': F['model_program'],
         'matches': [{k: v for k, v in m.items() if k not in ('model_program_linear', 'diff_model_program_linear')} for m in M],
         'near': F['near'], 'program_before': program_before, 'model_program_before': model_program_before}
fill['fan_json'] = json.dumps(embed, separators=(',', ':')).replace('</', '<\\/')
template = open(os.path.join(FAN, 'verify_panel_v43.html'), encoding='utf-8').read()
unused = [k for k in fill if '{{' + k + '}}' not in template]
assert not unused, unused
panel = template
for k, v in fill.items():
    panel = panel.replace('{{' + k + '}}', v)
left = re.findall(r'\{\{(\w+)\}\}', panel)
assert not left, left
print('\n'.join('%-20s %s' % (k, v) for k, v in fill.items() if k not in ('fan_json', 'runs_table')))

def once(old, new):
    global s
    assert s.count(old) == 1, (old[:80], s.count(old))
    s = s.replace(old, new)

# the panel, between its opening and the guide's
a = s.index('<section role="tabpanel" id="panel-verify"')
b = s.index('\n\n<section role="tabpanel" id="panel-guide"')
assert s.count('<section role="tabpanel" id="panel-verify"') == 1 and a < b and s[a:b].rstrip().endswith('</section>')
s = s[:a] + panel.rstrip('\n') + '\n' + s[b:]
# the script inside the page's main closure, and the two rules of version 43 after version 42's styles
once(open(os.path.join(FAN, 'verify.js'), encoding='utf-8').read(), open(os.path.join(FAN, 'verify_v43.js'), encoding='utf-8').read())
css42 = open(os.path.join(FAN, 'verify.css'), encoding='utf-8').read()
once(css42, css42 + open(os.path.join(FAN, 'verify_v43.css'), encoding='utf-8').read())
for stale in ('The program omits the propeller moment', 'the propeller moment is absent', 'The propeller moment is missing because',
              'Close the propeller moment', 'defect found', 'One service run for each speed'):
    assert stale not in s, stale
open(out, 'w', encoding='utf-8').write(s)
print('wrote', out, len(s))
