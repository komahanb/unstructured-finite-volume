"""Builds version 44 of the rotorcraft page from the live page as read at 18:13 EST on 2026-11-30 (version
1796077158-0586), which another session had edited from version 43; the read-back is telemetry/pages/rotorcraft_dynamics.html
at the commit before version 44. That session gave the Verification tab two graphs (Figure 1, the structural calculus,
and Figure 2, the expansion), new headings and the word "fix" for the change of aa7592a, and it placed its styles in
the service's wrapper and its scripts after the page. This build merges those edits and restates the tab for the
program installed at 17:40:51 EST (commit 968c601), which derives the kinetic
energy from the blade's kinematic description as it derives the strain energy:
- the installed program's sweep from fan_generated.json, against the model of its terms, which is the model of the
  previous program's terms (fan_fix.json, its torsion from model_program_fixed) multiplied at each speed by the shift
  of the derived kinetic energy's terms (frequency_shift_of_generated_kinetic_energy.json);
- the previous program, installed at 09:51:32 EST, from fan_fix.json: the third view of Figure 4, Table 2
  (check_generated_kinetic_energy.json) and its sweep against the installed program's, mode by mode and speed by speed;
- the checks at Omega_ref from checks_v44.json (check_reference_speed_v44.py) and the other checks from runs_v44/checks.txt;
- Table 1 with a column for each program, and shear computed alone, against DYMORE's models without shear;
- the two graphs restated for the installed program, the wrapper's styles moved to the start of the page's head and
  the scripts before its end, so that their order is unchanged; and the Guide's glossary.
The tab's sources are verify_panel_v44.html and verify_v44.js, with version 43's styles.

    python3 -I build_page_v44.py <live.html> <checks_v44.json> <check_generated_kinetic_energy.json> <out.html>

The page is read with or without the service's wrapper; the output is the inner page, the text to publish."""
import json, os, re, sys

FAN = os.path.dirname(os.path.abspath(__file__))
src, checks_path, generated_path, out = sys.argv[1:5]
sys.argv = [sys.argv[0], FAN]                       # the models read their directory from argv
sys.path.insert(0, FAN)
import numpy as np                                  # noqa: E402
from scipy.linalg import eigh                       # noqa: E402
from dymore_torsion_model import torsion            # noqa: E402
from scipy.optimize import fsolve, brentq           # noqa: E402
import rotating_beam_model, dymore_bending_model    # noqa: E402
import program_beam_model                           # noqa: E402
import check_generated_kinetic_energy               # noqa: E402

INSTALLED = '2026-11-30 17:40:51 EST'               # commit 968c601: both energies derived from the kinematic description
INSTALLED_PREVIOUS = '2026-11-30 09:51:32 EST'      # commit aa7592a: the fix of the propeller moment, the kinetic energy by hand
INSTALLED_BEFORE = '2026-11-30 00:45:06 EST'        # the earlier build, without the propeller moment
SERVICE_REF = '20261130-095149-f7b881'              # the service's run of the previous program at Omega_ref
SERVICE_CHECK = '20261130-174112-a93827'            # the service's short run of the installed program at Omega_ref
INSTALLED_COMMIT = '968c601'
SHARE = 0.9                                         # a mode is named when one field bears this share of its kinetic energy

# ---- the page: the inner page, the styles of the service's wrapper and the scripts after the inner page
page = open(src, encoding='utf-8').read()
WRAP_HEAD, WRAP_END = '<!doctype html><html><head><meta charset=utf8>', '</style></head><body>'
SERVICE_RULE = '[hidden]:not([hidden=until-found i]){display:none!important}'
i0 = page.index('<!DOCTYPE html>')
extra_css, tail = '', ''
if i0 > 0:
    head = page[:i0].rstrip('\n')
    assert head.startswith(WRAP_HEAD) and head.endswith(WRAP_END) and head.count(SERVICE_RULE) == 1, head[:80]
    extra_css = head[head.index(SERVICE_RULE) + len(SERVICE_RULE):-len(WRAP_END)].strip('\n')
    end = page.index('</body></html>', i0) + len('</body></html>')
    assert page.count('</body></html>') == 2 and page.rstrip().endswith('</body></html>'), page.count('</body></html>')
    s = page[i0:end]
    tail = page[end:page.rindex('</body></html>')].strip('\n')
else:
    s = page
assert s.rstrip().endswith('</body></html>'), s[-60:]
if extra_css:                                       # before the page's first style, where the wrapper had it
    first = s.index('<style')
    assert first < s.index('</head>')
    s = (s[:first] + '<style>\n/* ---- the styles of the justified prose, the one measure of the Verification tab and its Figures 1 '
         'and 2, moved from the service\'s wrapper by build_page_v44.py ---- */\n' + extra_css + '\n</style>\n' + s[first:])
if tail:                                            # after the page's last script, where they ran
    k = s.rindex('</body></html>')
    s = s[:k] + tail + '\n\n' + s[k:]

F = json.load(open(os.path.join(FAN, 'fan_generated.json')))     # the installed program's sweep (assemble_fan_data.py)
F_prev = json.load(open(os.path.join(FAN, 'fan_fix.json')))      # the previous program's sweep
P = json.load(open(os.path.join(FAN, 'fan.json')))               # the earlier build's sweep
GS = json.load(open(os.path.join(FAN, 'frequency_shift_of_generated_kinetic_energy.json')))
C = json.load(open(checks_path))
SMOKE = open(os.path.join(FAN, 'closure_smoke_tests.txt')).read()
GC = json.load(open(generated_path))                # check_generated_kinetic_energy.py at Omega_ref
CHECKS44 = open(os.path.join(FAN, 'runs_v44', 'checks.txt')).read()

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

# ---- the three programs' data: no mode of the installed program or the earlier build is mixed; the previous program's
# lag 3 at 0.6 is, and no match reads it
assert all(m['share'] >= SHARE for p in F['program'] for m in p['modes'])
assert all(m['share'] >= SHARE for p in P['program'] for m in p['modes'])
mixed_prev = [(round(p['ratio'], 6), m['name']) for p in F_prev['program'] for m in p['modes'] if m['share'] < SHARE]
assert mixed_prev == [(0.6, 'lag 3')], mixed_prev
assert not any(m['name'] == 'lag 3' for m in F_prev['matches'])
for key in ('model', 'model_program', 'model_program_linear', 'model_program_fixed', 'dymore', 'near'):
    assert F[key] == F_prev[key], key               # the two sweeps share DYMORE, its identification and the models
# the model of the installed program's terms: the previous program's terms (its torsion with the propeller moment, from
# model_program_fixed) times the shift of the derived kinetic energy's terms at each speed; the linear model likewise
RG = [round(r, 6) for r in GS['ratios']]
GSAT = {(r, n): e['shift'][j] for n, e in GS['modes'].items() for j, r in enumerate(RG)}
fixed = {e['name']: e for e in F['model_program_fixed']}
assert sorted(fixed) == ['torsion 1', 'torsion 2']
def shifted(entries):
    return [dict(e, pts=[[q[0], q[1] * (1 + GSAT[(round(q[0], 6), e['name'])])] for q in e['pts']]) for e in entries]
assert all(len(q) == 2 for e in F['model_program'] + F['model_program_linear'] for q in e['pts'])
F['model_program'] = shifted([fixed.get(e['name'], e) for e in F['model_program']])
F['model_program_linear'] = shifted([e for e in F['model_program_linear'] if not e['name'].startswith('torsion')])
mp = {e['name']: {round(q[0], 6): q[1] for q in e['pts']} for e in F['model_program']}
ml = {e['name']: {round(q[0], 6): q[1] for q in e['pts']} for e in F['model_program_linear']}
for m in F['matches']:
    k = round(m['ratio'], 6)
    m['model_program'] = mp[m['name']][k]
    m['diff_model_program'] = (m['program'] - m['model_program']) / m['model_program'] if m['program'] is not None else None
    if m['name'] in ml:
        m['model_program_linear'] = ml[m['name']][k]
        m['diff_model_program_linear'] = (m['program'] - m['model_program_linear']) / m['model_program_linear']
    else:
        m['model_program_linear'] = m['diff_model_program_linear'] = None
tors_greatest = max(abs(m['diff_model_program']) for m in F['matches'] if m['name'].startswith('torsion'))
assert tors_greatest < 3.5e-4, tors_greatest
# the earlier build and its terms, without the propeller moment, for Figure 5; that model is the same in both files
model_program_before = [e for e in P['model_program'] if e['name'].startswith('torsion')]
assert model_program_before == [e for e in F_prev['model_program'] if e['name'].startswith('torsion')]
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

# ---- the checks at Omega_ref on the installed binary (check_reference_speed_v44.py); the third flap mode, near the first
# torsion mode, changes most in both
assert C['listed_against_sweep'][0] == 0.0, C['listed_against_sweep']
step_check, rates_check = C['twice_the_step'][0], C['ten_times_the_rates'][0]
assert C['twice_the_step'][2] == C['ten_times_the_rates'][2] == 'flap 3', (C['twice_the_step'], C['ten_times_the_rates'])
left_least = min(p['least_left_out'] for p in F['program'] if p['least_left_out'] is not None)
named = [(p['ratio'], m) for p in F['program'] for m in p['modes']]
named_greatest = max(abs(m['re']) for r, m in named)
f3 = next(m for r, m in named if abs(r - 0.4) < 1e-6 and m['name'] == 'flap 3')
assert abs(f3['re']) == named_greatest
others_re = max(abs(m['re']) for r, m in named if m is not f3)
least_share = min(m['share'] for r, m in named)

# ---- the shares of the torsion terms in the model of the program's terms (as torsion_gap_by_term.py)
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
# the accounting of torsion 1 at Omega_ref: the program against the model of its terms, the derived kinetic energy's
# terms, the two terms only the program has, the axial extension, and DYMORE's model against DYMORE
t1 = match(M, 'torsion 1', 1.0)
j10 = ratios.index(1.0)
dmod = model['torsion 1']['pts'][j10][1]
acc = {'gen': GSAT[(1.0, 'torsion 1')]}
acc.update({'prog': t1['program'] / (shares[1.0]['full'] * (1 + acc['gen'])) - 1, 'both': shares[1.0]['both'],
            'stretch': shares[1.0]['neither'] / dmod - 1, 'dym': dmod / t1['dymore'] - 1})
assert abs(np.prod([1 + v for v in acc.values()]) - (1 + t1['diff'])) < 1e-12
assert abs(acc['prog'] + acc['gen'] + acc['stretch'] + acc['dym']) < 0.1 * acc['both']
assert abs(acc['prog'] - t1['diff_model_program']) < 1e-9, (acc['prog'], t1['diff_model_program'])

# ---- the fit of the trapeze and propeller coefficients to the rise of the two torsion modes, 0.1 to 1.0; the installed
# program's frequencies are first divided by the shift of its derived terms, which program_beam_model.torsion lacks
def fit_rise(program, guess, derived):
    prog = {round(p['ratio'], 6): {m['name']: m['f'] for m in p['modes']} for p in program}
    own = lambda r, k: prog[r]['torsion %d' % k] / ((1 + GSAT[(r, 'torsion %d' % k)]) if derived else 1.0)
    rise = np.array([own(1.0, k) / own(0.1, k) for k in (1, 2)])
    res = lambda q: (program_beam_model.torsion(1.0, q[0], q[1])[:2] / program_beam_model.torsion(0.1, q[0], q[1])[:2]) / rise - 1.0
    q = fsolve(res, guess, xtol=1e-12)
    assert np.max(np.abs(res(q))) < 1e-9, res(q)
    return q
fit = fit_rise(F['program'], [1.0, 1.0], True)
fit_before = fit_rise(P['program'], [1.0, 0.2], False)
print('fit of alpha, beta: installed %.5f %.5f, earlier build %.5f %.5f' % (fit[0], fit[1], fit_before[0], fit_before[1]))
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
              '<th>rank of the states</th><th>relative residual of the fit</th><th>eigenvalues discarded</th></tr></thead><tbody>')
for p in F['program']:
    runs_table += ('<tr><td>%.1f</td><td class="l"><code>%s_generated</code></td><td>%d</td><td>%.2f</td><td>%d of %d</td><td>%s</td><td>%d</td></tr>'
                   % (p['ratio'], p['run'], p['instants'], 1e6 * p['step'], p['rank'], p['states'], sci(p['fit']), p['left_out']))
runs_table += '</tbody></table>'

# ---- the stretch and the outlier (the models are those of version 42), and shear alone: the linear models of DYMORE's
# terms (Timoshenko's beam with rotary inertia) against the same models without shear (Rayleigh's beam); the flap of
# Rayleigh's beam is solved as one field, and the lag, coupled to the axial extension, as DYMORE's model with its shear
# stiffness a hundred times larger, extrapolated in the inverse of that stiffness
B = rotating_beam_model.BEAM
EPS_ROOT = B['m'] * (1.2 * rotating_beam_model.OMEGA_REF) ** 2 * B['L'] ** 2 / 2 / B['EA']
herm32 = torsion(0.001, 0.0, 0.0, True, ne=32)[0] / torsion(0.001, 0.0, 0.0, True, ne=256)[0] - 1
f3m = match(M, 'flap 3', 0.4)
mod = {e['name']: dict((round(q[0], 6), q[1]) for q in e['pts']) for e in F['model']}
def rayleigh_flap(r, ne=64):
    Om, L, m = r * rotating_beam_model.OMEGA_REF, B['L'], B['m']
    T = lambda x: m * Om ** 2 * (L ** 2 - x ** 2) / 2.0
    K, Mm = rotating_beam_model.assemble(ne, L, [lambda x, N, dN, d2N: B['EIf'] * np.outer(d2N, d2N) + (T(x) - B['m22'] * Om ** 2) * np.outer(dN, dN),
                                                 lambda x, N, dN, d2N: m * np.outer(N, N) + B['m22'] * np.outer(dN, dN)])
    return np.sqrt(np.abs(eigh(K, Mm, eigvals_only=True))) / rotating_beam_model.OMEGA_REF
SHEAR, STIFF = {}, 100.0
for r in ratios:
    t, ray, lag_stiff = dymore_bending_model.frequencies(r), rayleigh_flap(r), dymore_bending_model.frequencies(r, b=dict(B, kG=STIFF * B['kG']))
    for k in range(6):
        assert t['flap'][k] == mod['flap %d' % (k + 1)][round(r, 6)]
        SHEAR[('flap %d' % (k + 1), round(r, 6))] = ray[k] / t['flap'][k] - 1
    for k in range(2):
        assert t['inplane'][k] == mod['lag %d' % (k + 1)][round(r, 6)]
        SHEAR[('lag %d' % (k + 1), round(r, 6))] = (lag_stiff['inplane'][k] / t['inplane'][k] - 1) * STIFF / (STIFF - 1)
assert min(SHEAR.values()) > 0
shear = lambda pred: max(v for (n, r), v in SHEAR.items() if pred(n))
assert max((v, k) for k, v in SHEAR.items() if flap(k[0]))[1] == ('flap 6', 0.1)
beta = np.array([brentq(lambda x: 1 + np.cos(x) * np.cosh(x), (k - 0.5) * np.pi - 1.2, (k - 0.5) * np.pi + 1.2) for k in range(1, 7)])
j01 = ratios.index(0.1)
short = np.array([(model['flap %d' % k]['pts'][j01][1] - rows[names[j01].index('flap %d' % k), j01]) / model['flap %d' % k]['pts'][j01][1] for k in range(1, 7)])
cfit = np.dot(short, beta ** 2) / np.dot(beta ** 2, beta ** 2)
flap_beta = np.max(np.abs(short / (cfit * beta ** 2) - 1))
lag1_end = match(M, 'lag 1', max(ratios))
bend = lambda m: (flap(m['name']) or lag(m['name']))
all_prog_model = most('diff_model_program', lambda n: True)
# the largest difference from the model is in torsion (the warping's boundary layer at the root); in bending it is the
# weakly excited third flap mode at 0.4, which departs from its own trend
assert all_prog_model == tors_greatest, (all_prog_model, tors_greatest)
f3_trend = [abs(match(M, 'flap 3', r)['diff_model_program']) for r in (0.3, 0.5)]
assert abs(f3m['diff_model_program']) > 10 * max(f3_trend) and f3m['diff_model_program'] < 0, f3_trend

# ---- the fix's tests under the collective (closure_smoke_tests.txt)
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
print('the fix under the collective: written %+.3e against %+.3e; the change dry over with air %.2f' % (written_after, written_before, air_ratio))

# ---- the processor time of the two programs on the benchmark at Omega_ref, both run four at once by
# run_reference_speed_checks_v43.sh on the same setup
def user_time(run):
    return float(re.search(r'User time \(seconds\): (\S+)', open(os.path.join(FAN, run, 'time.txt')).read()).group(1))
for run in ('runs_v43/r10', 'runs_v44/checks/r10'):
    assert open(os.path.join(FAN, run, 'setup.txt')).read() == open(os.path.join(FAN, 'runs_v44/r10_generated/setup.txt')).read(), run
runtime_ratio = user_time('runs_v44/checks/r10') / user_time('runs_v43/r10')
assert 1.5 < runtime_ratio < 2.5, runtime_ratio

fill = {
    'installed': INSTALLED, 'installed_previous': INSTALLED_PREVIOUS, 'installed_before': INSTALLED_BEFORE,
    'service_ref': SERVICE_REF, 'service_check': SERVICE_CHECK,
    'installed_on': 'on %s at %s' % tuple(INSTALLED.split(' ', 1)),
    'installed_fix_on': 'on %s at %s' % tuple(INSTALLED_PREVIOUS.split(' ', 1)),
    'poisson': '0.4382', 'kick': '10⁻⁴', 'step_check': sci(step_check), 'kick_check': sci(rates_check),
    'left_least': sci(left_least), 'named_greatest': sci(named_greatest), 'others_re': sci(others_re),
    'n_freq': str(sum(1 for m in M if m['program'] is not None)),
    'flap_prog_dym': pc(most('diff', flap)), 'lag1_prog_dym': pc(most('diff', lambda n: n == 'lag 1')),
    'lag2_prog_dym': pc(most('diff', lambda n: n == 'lag 2')), 'tor1_prog_dym': pc(most('diff', lambda n: n == 'torsion 1')),
    'tor2_prog_dym': pc(most('diff', lambda n: n == 'torsion 2')),
    'all_prog_model': pc(all_prog_model), 'flap3_trend': sci(max(f3_trend)),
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
    'gen_t1_ref': spc(acc['gen']),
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
    'least_share': '%.3f' % least_share, 'runtime_ratio': '%.1f' % runtime_ratio,
    'near_gap': pc(nr['gap']),
    'near_names': '%s and %s' % tuple(sorted(nr['names'], key=lambda n: (n.split()[0] != 'lag', n))),
    'near_settled': 'rows %d and %d are %s and %s, an assignment that departs from the two trends by %s in all, against %s for the other'
                    % (nr['rows'][0], nr['rows'][1], nr['names'][0], nr['names'][1], pc(min(dev.values())), pc(max(dev.values()))),
    'lag_offset': '21.7 μm',
}
# ---- Table 1: the terms the calculus generates (derive_energy_terms.py), what each means, which code has it (the programs'
# columns from their sources, DYMORE's inferred from its table) and its size on the strip (torsion_gap_by_term.py,
# frequency_shift_of_missing_terms.py, and shear alone above)
CT = json.load(open(os.path.join(FAN, 'energy_terms.json')))
TS = json.load(open(os.path.join(FAN, 'frequency_shift_of_missing_terms.json')))
gen = {k: set(v['generated_by']) for k, v in CT['terms'].items()}
BOTH, TURNED, TIMO = ('both descriptions', 'the rotated cross-section only, the linear description giving +½<i>m</i><sub>22</sub>Ω²φ² instead',
                      'Timoshenko\'s description only')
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
assert TS['rotary_lag2']['at_ref'] > 5 * lag2_dym and shear(lambda n: n == 'lag 2') > 10 * lag2_dym
assert TS['rotary_flap']['greatest'] < flap_dym and TS['gyroscopic_crossing']['greatest'] < tor_dym and TS['warping_inertia']['greatest'] < tor_dym
cor = max(TS['rows'], key=lambda q: q['coriolis_lag1'])
assert abs(cor['ratio'] - 1.2) < 1e-9 and cor['coriolis_lag1'] > lag1_dym
assert all(abs(q['gyroscopic']) <= TS['gyroscopic']['greatest'] for q in TS['rows'])
EB = 'absent, Euler–Bernoulli theory'
ROWS = [
    ('Strain energy <i>W</i>, derived by both programs from the Green–Lagrange strain of the kinematic description',),
    ('Extension', '½<i>EA</i>(1 + ε)² %s²' % sb('u', 'x'), 'the axis resists lengthening', BOTH, 'derived', 'yes',
     'sets the axial modes', ['stretch']),
    ('Bending', '½<i>E</i>(1 + ε)²(%s %s² + %s %s²)' % (I('f'), sb('w', 'xx'), I('l'), sb('v', 'xx')),
     'the cross-section resists curving, in flap and in lag', BOTH, 'derived', 'yes', 'sets the flap and lag branches', ['bending']),
    ('Torsion', '½<i>GJ</i>(1 + ε/2)² %s², <i>J</i> = <i>ch</i>³/3' % ph('x'), 'the cross-section resists twisting, as in Saint-Venant\'s theory of a thin rectangle',
     BOTH, 'derived', 'yes', 'sets the torsion branches', ['twist']),
    ('Centrifugal stiffening', '½%s(%s² + %s² + %s²)' % (N0h, sb('u', 'x'), sb('v', 'x'), sb('w', 'x')),
     'the tension pulls a bent axis straight, as in a string', BOTH, 'derived', 'yes', 'raises the bending branches with the speed',
     ['tension_slope']),
    ('Trapeze effect', '½(%s/<i>A</i>) %s %s²' % (N0h, I('p'), ph('x')),
     'a twist turns the outer fibres into helices, which the tension pulls straight', BOTH, 'derived', 'no',
     '+%s in torsion 1' % pc2(shares[1.0]['trap']), ['trapeze']),
    ('Warping restraint', '½<i>E</i>Γ(1 + ε)² %s², Γ = <i>c</i>³<i>h</i>³/144' % ph('xx'),
     'the clamp prevents the cross-section from warping, so that a twist near the root strains its fibres along the span', BOTH, 'derived', 'no',
     '+%s in torsion 1' % pc2(shares[1.0]['warp']), ['warping']),
    ('Axial extension of the equilibrium', 'the factors 1 + ε above, and ½(%s/<i>A</i>)(%s %s² + %s %s² + Γ%s²)' % (N0h, I('f'), sb('w', 'xx'), I('l'), sb('v', 'xx'), ph('xx')),
     'the rotating strip is extended, and each stiffness is measured from the unextended strip', BOTH, 'derived', 'not determined',
     '%s in lag 1 at 1.2 %s, %s in torsion 1' % (fill['lin_lag1'], Ref, fill['stretch_ref']), ['tension_curvature']),
    ('Shear', '½<i>GA</i>[(%s − ψ<sub>3</sub>)² + (%s + ψ<sub>2</sub>)²]' % (sb('v', 'x'), sb('w', 'x')),
     'the cross-section need not remain normal to the bent axis', TIMO, EB, 'yes, <i>kGA</i> = 21.67 MN',
     'up to %s in lag 2, %s in lag 1 and %s in flap' % (fill['lag2_shear'], fill['lag1_shear'], fill['flap_shear']), ['shear']),
    ('Kinetic energy <i>T</i>, derived by the installed program from the velocity of its kinematic description, and formed by hand '
     'in the previous program from the mass, the moments of inertia and the twist',),
    ('Translation', '½<i>m</i>(%s² + %s² + %s²)' % (sb('u', 't'), sb('v', 't'), sb('w', 't')), 'the mass of the axis', BOTH, 'by hand', 'yes',
     'sets every branch', ['translation']),
    ('Centrifugal field', '½<i>m</i>Ω²(<i>u</i>² + <i>v</i>²)', 'a point moved outward or sideways in the plane of rotation is pulled harder, which softens lag and extension',
     BOTH, 'by hand', 'yes', 'cancels most of the tension\'s gain in lag', ['centrifugal_axis']),
    ('Coriolis', '<i>m</i>Ω(<i>u</i> %s − <i>v</i> %s)' % (sb('v', 't'), sb('u', 't')), 'a point moving along the span is pushed sideways, which couples extension and lag',
     BOTH, 'by hand', 'yes', '%.2f %% in lag 1 at 1.2 %s' % (100 * cor['coriolis_lag1'], Ref), ['coriolis']),
    ('Polar inertia', '½(%s + %s) %s²' % (m22h, m33h, ph('t')), 'the cross-section resists the rate of twist', BOTH, 'by hand', 'yes',
     'sets the torsion branches', ['polar']),
    ('Propeller moment', '−½(%s − %s)Ω²φ²' % (m33h, m22h), 'the centrifugal field pulls the chord toward the plane of rotation', TURNED,
     'by hand, absent in the earlier build', 'yes', '+%s in torsion 1' % pc2(shares[1.0]['prop']), ['propeller']),
    ('Rotary inertia of bending', '½(%s %s² + %s %s²) + ½%sΩ² %s²' % (m33h, sb('v', 'xt'), m22h, sb('w', 'xt'), m22h, sb('w', 'x')),
     'the cross-section turns as the axis bends, and resists turning', 'both descriptions, the linear one adding ½%sΩ²%s²' % (m33h, sb('v', 'x')), 'absent',
     'yes in lag, not discernible in flap', '%s in lag 2, %s in lag 1, %s in flap' % (pc(TS['rotary_lag2']['at_ref']), pc(TS['rotary_lag1']['at_ref']),
                                                                                   pc(TS['rotary_flap']['at_ref'])), ['rotary', 'rotary_centrifugal_flap']),
    ('Gyroscopic coupling of flap and twist', '%sΩ(%s %s − φ %s)' % (m22h, sb('w', 'x'), ph('t'), sb('w', 'xt')),
     'a cross-section tilting in flap while it rotates is turned in twist, and the reverse', BOTH, 'absent', 'not discernible',
     '%s where flap 3 crosses torsion 1, near %s, and at most %s at the twelve speeds' % (sci(TS['gyroscopic_crossing']['greatest']), Ref,
                                                                                    sci(TS['gyroscopic']['greatest'])), ['gyroscopic']),
    ('Warping inertia', '½ρΓ(%s² + Ω²%s²)' % (ph('xt'), ph('x')), 'the warping of the cross-section carries mass', BOTH, 'absent', 'not discernible',
     'at most %s in torsion' % sci(TS['warping_inertia']['greatest']), ['warping_inertia', 'warping_centrifugal']),
]
covered = set(NOTE_ONLY)
terms_table = ('<table class="vf-t vf-terms"><thead><tr><th>Term, energy density and physical meaning</th><th>Derived from</th>'
               '<th>Installed program</th><th>Previous program</th><th>DYMORE, inferred from its table</th><th>Effect on the benchmark</th></tr></thead><tbody>')
# the installed program derives both energies from the twist-first description, which produces every term of the rotated
# cross-section (its total time derivative twice as large); shear lies outside its Euler-Bernoulli theory
FIRST = set(CT['twist_first']['generates'])
assert FIRST == set(CT['placements']['turned']), FIRST ^ set(CT['placements']['turned'])
for row in ROWS:
    if len(row) == 1:
        terms_table += '<tr class="grp"><td colspan="6">%s</td></tr>' % row[0]
        continue
    name, dens, mean, calc, previous, dym, size, keys = row
    assert_calculus(calc, keys)
    assert all((k in FIRST) == (calc != TIMO) for k in keys), (name, keys)
    installed = EB if calc == TIMO else 'derived'
    assert (previous == EB) == (calc == TIMO), name
    covered |= set(keys)
    terms_table += ('<tr><td><b>%s</b><span class="eq">%s</span><span class="mean">%s</span></td><td>%s</td><td>%s</td><td>%s</td><td>%s</td><td>%s</td></tr>'
                    % (name, dens, mean, calc, installed, previous, dym, size))
terms_table += '</tbody></table>'
assert covered == set(CT['terms']), set(CT['terms']) ^ covered
before_t1 = match(P['matches'], 'torsion 1', 1.0)['program'] / t1['program'] - 1
assert before_t1 < 0 and TS['linear_placement_t1']['at_ref'] < before_t1
fill.update({'terms_table': terms_table, 'rotary_lag2': pc(TS['rotary_lag2']['at_ref']),
             'linear_t1': pc2(-TS['linear_placement_t1']['at_ref']), 'before_t1': pc2(-before_t1),
             'gyro_cross_ratio': '%.3f' % TS['gyroscopic_crossing']['ratio']})

# ---- section 7: the installed program against the previous one at Omega_ref (check_generated_kinetic_energy.py, whose
# "installed" is the previous program and whose "generated" is the installed one), the two controls and the checks of
# runs_v44/checks.txt
assert GC['installed'] == 'runs_v43/r10/modes.json' and GC['generated'] == 'runs_v44/r10_generated/modes.json', GC
gr = {r['mode']: r for r in GC['rows']}
assert len(gr) == 10, sorted(gr)
miss = {k: abs(r['program_shift'] - r['model_shift']) for k, r in gr.items()}
CROSS = ('flap 3', 'torsion 1')                     # the pair that crosses near Omega_ref
rest_agree, cross_agree = max(v for k, v in miss.items() if k not in CROSS), max(miss[k] for k in CROSS)
assert rest_agree < 2e-6 and cross_agree < 2e-5, (rest_agree, cross_agree)
cross_gap = abs(gr['flap 3']['generated'] - gr['torsion 1']['generated']) / gr['torsion 1']['generated']
assert gr['lag 2']['program_shift'] < -3e-3 and abs(gr['torsion 1']['program_shift']) < 2e-5
modes_of = lambda run: check_generated_kinetic_energy.named(os.path.join(FAN, run, 'modes.json'))
prev = modes_of(os.path.join('runs_v43', 'r10'))
linear = modes_of(os.path.join('runs_v44', 'r10_linear_placement'))
rows_before = modes_of(os.path.join('runs_v44', 'r10_rows_before'))
assert all(abs(prev[k][0] - gr[k]['installed']) < 1e-12 for k in gr)
assert all(abs(modes_of(os.path.join('runs_v44', 'checks', 'r10'))[k][0] - gr[k]['generated']) == 0 for k in gr)
linear_t1 = linear['torsion 1'][0] / prev['torsion 1'][0] - 1
rows_before_lag2 = rows_before['lag 2'][0] / prev['lag 2'][0] - 1
assert linear_t1 < -0.02 and abs(rows_before_lag2) < 1e-6, (linear_t1, rows_before_lag2)
# the written plate and the hover with the blade element; checks.txt gives the previous program's value first
plate = re.search(r'at 360 degrees (\S+) installed\s+against (\S+) \(', CHECKS44)
plate_vm = float(plate.group(2)) / float(plate.group(1)) - 1
hover = CHECKS44[CHECKS44.index('hover with the blade element'):CHECKS44.index('a generated solid')]
tip = re.search(r'phi (\S+)\s+against (\S+) rad', hover)
vm = re.search(r'von Mises (\S+)\s+against (\S+) \(\+0\.24 per cent\)', hover)
hover_vm = float(vm.group(2)) / float(vm.group(1)) - 1
assert abs(hover_vm - 0.0024) < 5e-5 and abs(plate_vm + 7.35e-5) < 1e-6, (hover_vm, plate_vm)
assert float(tip.group(1)) < 0 < float(tip.group(2)), tip.groups()
pc4 = lambda v: '%.4g %%' % abs(100 * v)
gen_table = ('<table class="vf-t"><thead><tr><th>mode</th><th>previous program, ω/Ω<sub>ref</sub></th><th>installed program, ω/Ω<sub>ref</sub></th>'
             '<th>shift, program</th><th>shift, model</th><th>difference</th><th>share</th></tr></thead><tbody>')
for r in sorted(gr.values(), key=lambda r: r['installed']):
    gen_table += ('<tr><td class="l">%s</td><td>%.5f</td><td>%.5f</td><td>%s</td><td>%s</td><td>%s</td><td>%.3f</td></tr>'
                  % (r['mode'], r['installed'], r['generated'], ssci(r['program_shift'], 3), ssci(r['model_shift'], 3),
                     ssci(r['program_shift'] - r['model_shift'], 2), r['share']))
gen_table += '</tbody></table>'
fill.update({'gen_commit': INSTALLED_COMMIT, 'gen_table': gen_table,
             'gen_lag2': pc4(gr['lag 2']['program_shift']), 'gen_lag2_model': pc4(gr['lag 2']['model_shift']),
             'gen_lag2_expect': pc(gr['lag 2']['model_shift']),
             'gen_lag1': pc4(gr['lag 1']['program_shift']), 'gen_lag1_model': pc4(gr['lag 1']['model_shift']),
             'gen_rest_agree': sci(rest_agree), 'gen_cross_agree': sci(cross_agree), 'cross_gap': pc(cross_gap),
             'gen_tor1': ssci(gr['torsion 1']['program_shift']),
             'linear_ctrl_t1': pc2(-linear_t1), 'rows_before_lag2': sci(abs(rows_before_lag2)) + ' of its frequency',
             'plate_vm': pc(plate_vm), 'hover_vm': pc(hover_vm),
             'hover_twist_before': ssci(float(tip.group(1)), 3), 'hover_twist_after': ssci(float(tip.group(2)), 3)})

# ---- the installed program's sweep against the previous program's, speed by speed: every shift against the model's
gm = {(round(m['ratio'], 6), m['name']): m for m in M}
fm = {(round(m['ratio'], 6), m['name']): m for m in F_prev['matches']}
assert set(gm) == set(fm) and all(m['program'] is not None for m in gm.values()), set(gm) ^ set(fm)
lag2_inst = [gm[k]['diff'] for k in sorted(gm) if k[1] == 'lag 2']
lag2_prev = [fm[k]['diff'] for k in sorted(fm) if k[1] == 'lag 2']
assert len(lag2_inst) == 12 and all(0 < g < i for g, i in zip(lag2_inst, lag2_prev)), (lag2_inst, lag2_prev)   # nearer DYMORE everywhere
sweep_shift = {k: gm[k]['program'] / fm[k]['program'] - 1 for k in gm}
agree = {k: abs(v - GSAT[k]) for k, v in sweep_shift.items()}
WEAK = (0.4, 'flap 3')                              # the weakly excited mode, identified with an error in both sweeps
sweep_rest = max(v for k, v in agree.items() if k != WEAK)
weak_prev, weak_inst = abs(fm[WEAK]['diff_model_program']), abs(f3m['diff_model_program'])
assert sweep_rest < 2e-5 and agree[WEAK] > 10 * sweep_rest and agree[WEAK] <= weak_prev + weak_inst, (sweep_rest, agree[WEAK])
other_move = max(abs(v) for k, v in sweep_shift.items() if not k[1].startswith('lag'))
assert other_move < 5e-4, other_move
print('sweep of the installed program: lag 2 %.4f..%.4f %% above DYMORE (previous %.4f..%.4f %%); every shift against the model '
      'within %.2e, apart from flap 3 at 0.4, %.2e (its misses of the model %.2e previous, %.2e installed); flap and torsion move at '
      'most %.4f %%' % (100 * min(lag2_inst), 100 * max(lag2_inst), 100 * min(lag2_prev), 100 * max(lag2_prev), sweep_rest, agree[WEAK],
                        weak_prev, weak_inst, 100 * other_move))
matches_previous = [{k: m[k] for k in ('ratio', 'rank', 'name', 'dymore', 'program', 'diff')} for m in F_prev['matches']]
fill['gen_sweep_sentence'] = (
    'The second lag frequency of the installed program lies %s to %s above DYMORE across the twelve speeds, compared with %s to %s '
    'for the previous program (Figure 4, third view). At every speed, the shift of every frequency agrees with the model within %s. '
    'The one exception is the weakly excited third flap mode at 0.4 Ω<sub>ref</sub>. Its shift departs from the model by %s, since '
    'its identified frequency misses the model by %s in the previous program and by %s in the installed program. No flap or torsion '
    'frequency moves by more than %s.'
    % (pc2(min(lag2_inst)), pc2(max(lag2_inst)), pc2(min(lag2_prev)), pc2(max(lag2_prev)), sci(sweep_rest), sci(agree[WEAK]),
       sci(weak_prev), sci(weak_inst), pc(other_move)))
embed = {'omega_ref': F['omega_ref'], 'source': 'examples/rotating_beam/dymore_freq.dat of the TACS repository',
         'installed': INSTALLED, 'installed_commit': INSTALLED_COMMIT, 'installed_previous': INSTALLED_PREVIOUS,
         'installed_before': INSTALLED_BEFORE,
         'dymore': F['dymore'], 'program': F['program'], 'model': F['model'], 'model_program': F['model_program'],
         'matches': [{k: v for k, v in m.items() if k not in ('model_program_linear', 'diff_model_program_linear')} for m in M],
         'near': F['near'], 'program_before': program_before, 'model_program_before': model_program_before,
         'matches_previous': matches_previous}
fill['fan_json'] = json.dumps(embed, separators=(',', ':')).replace('</', '<\\/')
template = open(os.path.join(FAN, 'verify_panel_v44.html'), encoding='utf-8').read()
unused = [k for k in fill if '{{' + k + '}}' not in template]
assert not unused, unused
panel = template
for k, v in fill.items():
    panel = panel.replace('{{' + k + '}}', v)
left = re.findall(r'\{\{(\w+)\}\}', panel)
assert not left, left
print('\n'.join('%-20s %s' % (k, v) for k, v in fill.items() if k not in ('fan_json', 'runs_table', 'terms_table', 'gen_table')))

def once(old, new):
    global s
    assert s.count(old) == 1, (old[:80], s.count(old))
    s = s.replace(old, new)

# the panel, between its opening and the guide's
a = s.index('<section role="tabpanel" id="panel-verify"')
b = s.index('\n\n<section role="tabpanel" id="panel-guide"')
assert s.count('<section role="tabpanel" id="panel-verify"') == 1 and a < b and s[a:b].rstrip().endswith('</section>')
s = s[:a] + panel.rstrip('\n') + '\n' + s[b:]
# the script inside the page's main function: version 43's with the other session's "fix" for "closure"; the styles are
# version 43's with the same word in their first comment
v43js = open(os.path.join(FAN, 'verify_v43.js'), encoding='utf-8').read()
live_js = (v43js.replace("the fan of DYMORE's rotating strip", "the fan (Campbell) diagram of DYMORE's rotating strip")
           .replace('before closure', 'before the fix').replace('closure', 'fix'))
once(live_js, open(os.path.join(FAN, 'verify_v44.js'), encoding='utf-8').read())
assert s.count(open(os.path.join(FAN, 'verify_v43.css'), encoding='utf-8').read().replace('before the closure', 'before the fix')) == 1

# ---- Figure 1, the structural calculus as a graph: the kinetic energy derived, as the strain energy is
for old, new in [
    ("// ===================== Figure 1: the structural calculus as a graph, from the hypothesis to the comparison =====================",
     "// ===================== Figure 1: the structural calculus as a graph, from the kinematic assumption to the comparison =====================\n"
     "// Since version 44 the installed program derives both energies from the kinematic description (blue); the class 'hand'\n"
     "// of the kinetic energy formed by hand is no longer drawn."),
    ("// the hypothesis of the section: the column \"Generated by the calculus\" of Table 1",
     "// the kinematic assumptions of the cross-section: the column \"Derived from\" of Table 1"),
    ("'Euler–Bernoulli, linear', 'section linear in twist and slopes', 'hyp', 'The program\\'s placement: the section follows the axis, linear in the twist and the slopes.'",
     "'Euler–Bernoulli, linear', 'section linear in twist and slopes', 'hyp', 'The previous program\\'s description. The cross-section follows the axis, linear in the twist and the slopes.'"),
    ("'Euler–Bernoulli, turned', 'section turned by R(θ) to 2nd order', 'hyp', 'The same section turned by its rotation to second order: the order at which the spinning frame\\'s centrifugal field acts.'",
     "'Euler–Bernoulli, rotated', 'section rotated by R(θ) to 2nd order', 'hyp', 'The same cross-section rotated to second order, the order at which the centrifugal field of the rotating hub acts. The installed program twists the cross-section first and then rotates it by the slopes (Section 7).'"),
    ("'Timoshenko', 'section free to turn: shear', 'hyp ext', 'DYMORE\\'s hypothesis: the section turns freely, so the beam has shear and rotary inertia.'",
     "'Timoshenko', 'free rotation, with shear', 'hyp ext', 'DYMORE\\'s beam theory. The cross-section rotates freely, so the beam has shear deformation and rotary inertia.'"),
    ("'Solid', 'the section resolved', 'hyp', 'The program\\'s solid hypothesis: no section hypothesis and no moments of a section to assemble. Not run on this strip.'",
     "'Solid', 'the section resolved', 'hyp', 'The program\\'s solid model. It requires no assumption on the cross-section and no moments of inertia. It was not run on this strip.'"),
    ("'Placement X(x, y, z, t)', 'r(x) + R(θ)(y e₂ + z e₃) + φₓ ω(y, z) R e₁', 'core', 'The axis r = (x + U + u, v, w), the section turned by R, and its warping ω along the turned axis.'",
     "'Kinematic description X(x, y, z, t)', 'r(x) + R(θ)(y e₂ + z e₃) + φₓ ω(y, z) R e₁', 'core', 'The axis r = (x + U + u, v, w), the cross-section rotated by R, and its warping ω along the rotated axis.'"),
    ("// strain energy: generated by the program", "// strain energy: derived by both programs"),
    ("'deformation gradient · strain energy, generated'", "'deformation gradient · strain energy, derived'"),
    ("'E = ½(FᵀF − I)', 'Green\\'s strain'", "'E = ½(FᵀF − I)', 'Green–Lagrange strain'"),
    ("'the program: generated', 'gen', 'Every strain term the program generated was right on this strip.'",
     "'derived by both programs', 'gen', 'Every strain term that the program derives is correct on this strip.'"),
    ("// kinetic energy: not listed as generated in the installed declaration", "// kinetic energy: derived by the installed program, formed by hand in the previous one"),
    ("'velocity in the spinning frame · kinetic energy, not declared generated', 'hand', ''", "'velocity on the rotating hub · kinetic energy, derived', 'gen', ''"),
    ("'kinetic energy density', 'hand', ''", "'kinetic energy density', 'gen', ''"),
    ("'the program: assembled from m, m₂₂, m₃₃ and the twist', 'hand', 'The defect sat here: before aa7592a the moments did not turn with the twist, so the propeller moment was missing.'",
     "'derived by the installed program', 'gen', 'The previous program formed this energy by hand from m, m₂₂, m₃₃ and the twist. In the earlier build, its moments of inertia did not rotate with the twist, so the propeller moment was missing.'"),
    ("'δℒ = 0: the laws of motion', 'the program marches them in time'", "'δℒ = 0, the equations of motion', 'the program integrates them in time'"),
    ("'frequencies from the ringing', 'least squares on the march (section 3)'", "'frequencies from the free vibration', 'least squares on the time march (Section 3)'"),
    ("'about the spinning, stretched equilibrium'", "'about the rotating, extended equilibrium'"),
    ("'Figure 2; models of each code\\'s terms (section 5)'", "'Figure 2 and the models of each code\\'s terms (Section 5)'"),
    ("'its own hypothesis and table'", "'its own beam theory and table'"),
    ("'each code against the model of its own terms (sections 4–6)'", "'each code against the model of its own terms (Sections 4–6)'"),
    ("link('pl', 'v', 'hand', '∂/∂t, Ω×'); link('v', 't', 'hand'); link('t', 'Tl', 'hand', '∫_A');",
     "link('pl', 'v', 'gen', '∂/∂t, Ω×'); link('v', 't', 'gen'); link('t', 'Tl', 'gen', '∫_A');"),
    ("link('Wl', 'L', 'gen'); link('Tl', 'L', 'hand');", "link('Wl', 'L', 'gen'); link('Tl', 'L', 'gen');"),
    ("class=\"ch\">hypothesis of the section — Table 1, \"Generated by the calculus\"</text>",
     "class=\"ch\">kinematic assumption of the cross-section, the column \"Derived from\" of Table 1</text>"),
    ("aria-label=\"The structural calculus as a graph, from the hypothesis of the section to the comparison of the two codes\"",
     "aria-label=\"The structural calculus as a graph, from the kinematic assumption of the cross-section to the comparison of the two codes\""),
]:
    once(old, new)
# ---- Figure 2, the expansion as a graph: Table 1's names and the installed program's column
for old, new in [
    ("// ===================== Figure 4: the expansion as a graph, products of the energy → rows of Table 1 =====================\n"
     "// The products and coefficients are those of an independent computer-algebra expansion (see the caption), for the turned\n"
     "// section and the linear placement; each product is joined to every row of Table 1 that contains it.",
     "// ===================== Figure 2: the expansion as a graph, products of the energy → rows of Table 1 =====================\n"
     "// The products and coefficients are those of an independent computer-algebra expansion (see the caption), for the rotated\n"
     "// cross-section and the linear description; each product is joined to every row of Table 1 that contains it. Each row\n"
     "// bears Table 1's name and its columns for the installed program and DYMORE."),
    ("""    ['stretch', 'Stretch', 'generated', 'yes'], ['bending', 'Bending', 'generated', 'yes'], ['twist', 'Twist', 'generated', 'yes'],
    ['tension', 'Tension on the slope', 'generated', 'yes'], ['trapeze', 'Trapeze effect', 'generated', 'no'], ['warping', 'Warping restraint', 'generated', 'no'],
    ['stretchf', 'The stretch (factors 1 + ε)', 'generated', 'not determined'], ['shear', 'Shear', 'outside its hypothesis', 'yes'],
    ['translation', 'Translation', 'assembled', 'yes'], ['centrifugal', 'Centrifugal field', 'assembled', 'yes'], ['coriolis', 'Coriolis', 'assembled', 'yes'],
    ['polar', 'Polar inertia', 'assembled', 'yes'], ['propeller', 'Propeller moment', 'assembled, since aa7592a', 'yes'],
    ['rotary', 'Rotary inertia of bending', 'absent', 'yes in lag'], ['gyro', 'Gyroscopic pair of flap and twist', 'absent', 'not discernible'],
    ['winertia', 'Warping inertia', 'absent', 'not discernible']];""",
     """    ['stretch', 'Extension', 'derived', 'yes'], ['bending', 'Bending', 'derived', 'yes'], ['twist', 'Torsion', 'derived', 'yes'],
    ['tension', 'Centrifugal stiffening', 'derived', 'yes'], ['trapeze', 'Trapeze effect', 'derived', 'no'], ['warping', 'Warping restraint', 'derived', 'no'],
    ['stretchf', 'Axial extension of the equilibrium', 'derived', 'not determined'], ['shear', 'Shear', 'absent, Euler–Bernoulli', 'yes'],
    ['translation', 'Translation', 'derived', 'yes'], ['centrifugal', 'Centrifugal field', 'derived', 'yes'], ['coriolis', 'Coriolis', 'derived', 'yes'],
    ['polar', 'Polar inertia', 'derived', 'yes'], ['propeller', 'Propeller moment', 'derived', 'yes'],
    ['rotary', 'Rotary inertia of bending', 'derived', 'yes in lag'], ['gyro', 'Gyroscopic coupling of flap and twist', 'derived', 'not discernible'],
    ['winertia', 'Warping inertia', 'derived', 'not discernible']];"""),
    (">rows of Table 1 · the program · DYMORE<", ">rows of Table 1 · the installed program · DYMORE<"),
]:
    once(old, new)
# the two notes of Figure 2, in full sentences
na = s.index("    turned: 'Turned section: 23 products")
nb = s.index("\n", s.index("    linear: 'Linear placement: 24 products", na))
assert s.count("    turned: 'Turned section: 23 products") == 1 and nb - na < 2000
notes_old = s[na:nb]
assert 'The propeller moment is −½(m₃₃ − m₂₂)Ω²φ²' in notes_old, notes_old
once(notes_old,
     "    turned: 'The rotated cross-section gives 23 products. Each product belongs to a row of Table 1, and every row is reached "
     "except shear, which an Euler–Bernoulli description cannot produce. The gyroscopic coupling splits into m₂₂Ω(φₜwₓ − φwₓₜ), "
     "the term of the table, and ½m₃₃Ω(φₜwₓ + φwₓₜ) = ½m₃₃Ω d(φwₓ)/dt. This total time derivative leaves the equations of motion "
     "unchanged. The propeller moment is −½(m₃₃ − m₂₂)Ω²φ², as in the table.',\n"
     "    linear: 'The linear description gives 24 products, each in a row of Table 1. Its coefficient of φ² is +½m₂₂Ω², a softening "
     "in place of the propeller moment. It also adds ½m₃₃Ω²vₓ² to the rotary inertia, as the column \"Derived from\" of Table 1 states.' };")

# the Guide's glossary gains the terms of the Verification tab
GLOSS = [
    ("Natural frequency", "The frequency at which a structure vibrates freely after a disturbance, one for each mode of vibration. "
     "The Verification tab gives natural frequencies per revolution of the rotor."),
    ("Flap, lag, torsion", "Bending of a blade out of the plane of rotation, bending within that plane, and twisting about the span."),
    ("Campbell diagram", "The natural frequencies of a rotating structure plotted against its rotational speed, also called a fan "
     "diagram. It is a standard first check of rotor dynamics."),
    ("DYMORE", "The multibody dynamics code of Bauchau. Its frequencies of a rotating beam, tabulated in the TACS repository, are the "
     "reference of the Verification tab."),
    ("Written and generated laws", "The two values of the setting laws. Written laws use the energy of a beam or plate coded by hand "
     "in the library. Generated laws derive both the strain energy and the kinetic energy from the kinematic description of the blade."),
    ("Structural calculus", "The program's derivation of the energies of a body from its kinematic description. The strain energy "
     "follows from the Green–Lagrange strain, and the kinetic energy from the velocity of each material point, each integrated over the body."),
    ("Kinematic description", "The position of every material point of a body in terms of the unknowns, such as the displacements "
     "and the twist of a beam's axis. Its gradient gives the strain, and its rate gives the velocity."),
    ("Green–Lagrange strain", "A measure of stretching and shearing that remains exact under large rotations. It is computed from "
     "the gradient of the kinematic description."),
    ("Euler–Bernoulli, Rayleigh and Timoshenko beams", "Three beam theories. In the first, the cross-section remains plane and normal "
     "to the axis. The Rayleigh beam adds the rotary inertia of the cross-section. The Timoshenko beam also admits shear deformation."),
    ("Euler–Lagrange equations", "The equations of motion that make the action, the time integral of the kinetic minus the "
     "potential energy, stationary. This requirement is Hamilton's principle."),
    ("Propeller moment", "The centrifugal moment that turns the chord of a rotating cross-section toward the plane of rotation."),
    ("Trapeze effect", "The stiffening of the twist by the centrifugal tension. A twist turns the outer fibres into helices, which "
     "the tension pulls straight."),
    ("Warping", "The out-of-plane deformation of a twisted cross-section. A clamp restrains it."),
    ("Rotary inertia", "The resistance of a cross-section to rotation as the beam bends."),
    ("Gyroscopic coupling", "The coupling by which a cross-section that tilts in flap while it rotates is turned in twist, and the "
     "reverse."),
]
anchor = '<dt>Tangent, adjoint</dt><dd>Derivatives of the results with respect to the design, computed alongside the motion.</dd>\n'
once(anchor, anchor + ''.join('<dt>%s</dt><dd>%s</dd>\n' % g for g in GLOSS))
once("the joint from cap to blade is replaced by the blade's root conditions, stated on the blade's own manifold.",
     "the joint from cap to blade is replaced by conditions at the blade's root, stated in terms of the blade's own unknowns.")
once("['f', 'fields of a flexible blade', 'the unknowns of a blade\\'s own manifold'],",
     "['f', 'fields of a flexible blade', 'the unknowns of a flexible blade\\'s deformation'],")
once("by which <code>multibody_dynamics</code> turns the reference axes into the body's.",
     "by which the program's multibody module turns the reference axes into the body's.")
once("but a declaration of points has no open bound, so the program declares [0, ∞).",
     "but an entry that lists several values can declare only closed bounds, so the program declares [0, ∞).")
once("An open bound for points in the telemetry declaration would settle it.",
     "A strict lower bound for such entries in the declaration format would settle it.")
# the page's own copy of the program's setup, which the Set up tab draws until the connector gives the live one: the
# installed program's (its --describe, with the service's installed time and limits); the copy it replaces was recorded at
# the install of 2026-11-29 19:30:41 EST and lacks the entries root, tip, gravity and kick
sa = s.index('<script type="application/json" id="rotor-schema">') + len('<script type="application/json" id="rotor-schema">')
sb = s.index('</script>', sa)
recorded = json.loads(s[sa:sb])
installed_setup = json.load(open(os.path.join(FAN, 'program_setup_2026-11-30_174051.json'), encoding='utf-8'))
assert recorded['installed'] == '2026-11-29 19:30:41 EST' and installed_setup['installed'] == INSTALLED, recorded['installed']
assert {e['name'] for e in installed_setup['entries']} - {e['name'] for e in recorded['entries']} == {'root', 'tip', 'gravity', 'kick'}
text = json.dumps(installed_setup, ensure_ascii=False, separators=(',', ':'))
assert '</' not in text
s = s[:sa] + text + s[sb:]
# the tab and its two graphs: no internal name or superseded term left in their text
pa, pb = s.index('<section role="tabpanel" id="panel-verify"'), s.index('<section role="tabpanel" id="panel-guide"')
ga, gb = s.index('// ===================== Figure 2: the expansion as a graph'), s.index('</script>', s.index('// ===================== Figure 1: the structural calculus'))
ALLOWED = ('<code>laws = generated</code>', 'a generated beam', 'hand-coded and generated equations')
for stale in ('closure', 'placement', 'build of section', 'Section 7\'s build', 'ringing', 'hypothesis', 'speed of the hub',
              'complete terms', 'stationarity', 'modified program', 'program of Section 7', 'before the correction', 'not installed',
              'spinning', 'Green\'s strain', 'generated', 'by hand, since', 'assembled', 'not declared'):
    for lo, hi in ((pa, pb), (ga, gb)):
        text = s[lo:hi]
        for phrase in ALLOWED:
            text = text.replace(phrase, '')
        found = re.search(r'\b' + re.escape(stale), text)
        assert not found, (stale, text[found.start() - 80:found.end() + 80])
for stale in ('calculus_terms', 'term_sizes', 'gap_terms', 'stretch_model', 'fan_extract', 'fan_torsion', 'timoshenko.py',
              'own manifold', 'declaration of points', '<code>multibody_dynamics</code>', 'The program omits the propeller moment',
              'One service run for each speed'):
    assert stale not in s, stale
open(out, 'w', encoding='utf-8').write(s)
print('wrote', out, len(s))
