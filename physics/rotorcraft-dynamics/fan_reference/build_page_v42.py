"""Builds version 42 of the rotorcraft page from version 41's source: the Verification tab (the fan of DYMORE's rotating
strip), its numbers filled from fan.json and the check runs, and the blade-element case of the Results tab updated to the
service run that adds the pitch, loads and stress records.

    python3 -I build_page_v42.py <v41.html> <fan.json> <out.html>"""
import html, json, os, re, sys

FAN = os.path.dirname(os.path.abspath(__file__))
sys.argv_saved = list(sys.argv)
src, fan_path, out = sys.argv[1:4]
sys.argv = [sys.argv[0], FAN]                       # dymore_torsion_model reads its directory from argv
sys.path.insert(0, FAN)
import numpy as np                                  # noqa: E402
from dymore_torsion_model import torsion            # noqa: E402
from scipy.optimize import fsolve                   # noqa: E402
import rotating_beam_model, dymore_bending_model    # noqa: E402
import program_beam_model                           # noqa: E402
from scipy.optimize import brentq                   # noqa: E402
import build_stress_views                           # noqa: E402

INSTALLED = '2026-11-30 00:45:06 EST'
REGRESSION = '/home/komahan/rotor-service/runs/20261130-004612-59553a'
EARLIER = '20261129-220407-1f6971'
s = open(src, encoding='utf-8').read()
F = json.load(open(fan_path))

def sci(v, digits=2):
    if v == 0:
        return '0'
    e = int(np.floor(np.log10(abs(v))))
    m = v / 10 ** e
    if round(m, digits - 1) >= 10:
        m, e = m / 10, e + 1
    sup = str.maketrans('-0123456789', '⁻⁰¹²³⁴⁵⁶⁷⁸⁹')
    return ('%.*f' % (digits - 1, m)) + '×10' + str(e).translate(sup)

def pc(v):
    """A relative value as per cent, to two significant digits below one per cent and to one decimal above."""
    a = abs(100 * v)
    return ('%.2g' % a if a < 1 else '%.1f' % a) + ' %'

M = F['matches']
def most(key, pred):
    vals = [abs(m[key]) for m in M if m[key] is not None and pred(m['name'])]
    return max(vals) if vals else float('nan')
flap = lambda n: n.startswith('flap')
lag = lambda n: n.startswith('lag')
tors = lambda n: n.startswith('torsion')
model = {e['name']: e for e in F['model']}
rows, ratios, names = np.array(F['dymore']['rows']), F['dymore']['ratios'], F['dymore']['names']
def dym_vs_model(nm):
    return max(abs(model[nm]['pts'][j][1] - rows[names[j].index(nm), j]) / rows[names[j].index(nm), j] for j in range(len(ratios)))

# the check runs at Omega_ref: twice the step and ten times the kick against the run itself
def modes_of(name):
    return {m['name']: m['f'] for m in json.load(open(os.path.join(FAN, name)))[0]['modes']}
b10, b10h, b10k = modes_of('b10_modes.json'), modes_of('b10h_modes.json'), modes_of('b10k_modes.json')
step_check = max(abs(b10h[k] - b10[k]) / b10[k] for k in b10 if k in b10h)
perturbation_check = max(abs(b10k[k] - b10[k]) / b10[k] for k in b10 if k in b10k)
left_least = min(p['least_left_out'] for p in F['program'] if p['least_left_out'] is not None)
retained_greatest = max(abs(m['re']) for p in F['program'] for m in p['modes'])
# the torsion terms from the model
t_low_w, t_low = torsion(0.1, 0.0, 1.0, True, ne=256)[0], torsion(0.1, 0.0, 1.0, False)[0]
t_ref_wt, t_ref_w = torsion(1.0, 1.0, 1.0, True, ne=256)[0], torsion(1.0, 0.0, 1.0, True, ne=256)[0]
B = rotating_beam_model.BEAM
t_ref_p, t_ref_np = torsion(1.0, 0.0, 1.0, False)[0], torsion(1.0, 0.0, B['m22'] / B['m33'], False)[0]   # (m33 - m22) against nothing
prog = {round(p['ratio'], 6): {m['name']: m['f'] for m in p['modes']} for p in F['program']}
pt, p1 = prog[1.0], prog[0.1]
# the coefficients of the trapeze and propeller terms from the program's rise of its two torsion modes, 0.1 to 1.0,
# the stretch included: the rise divides out the resolution of the root layer, present at rest
rise = np.array([pt['torsion 1'] / p1['torsion 1'], pt['torsion 2'] / p1['torsion 2']])
fit_res = lambda q: (program_beam_model.torsion(1.0, q[0], q[1])[:2] / program_beam_model.torsion(0.1, q[0], q[1])[:2]) / rise - 1.0
fit = fsolve(fit_res, [1.0, 0.2], xtol=1e-12)
print('fit of alpha, beta to the rise 0.1 to 1.0: %.5f %.5f, relative residuals %s' % (fit[0], fit[1], fit_res(fit)))
d1 = [m for m in M if m['name'] == 'torsion 1']
d1.sort(key=lambda m: m['ratio'])
prop_rise = d1[-1]['dymore'] / d1[0]['dymore'] - 1
prog_rise = d1[-1]['program'] / d1[0]['program'] - 1
# the models' convergence: doubling the elements
conv = []
rel = lambda a, b, n: [abs(a[k] - b[k]) / b[k] for k in range(n)]
for r in (0.1, 1.2):
    # DYMORE's terms: Timoshenko's bending and the torsion with the propeller moment, 64 elements against 128
    a, b = dymore_bending_model.frequencies(r, ne=64), dymore_bending_model.frequencies(r, ne=128)
    conv += rel(a['flap'], b['flap'], 6) + rel(a['inplane'], b['inplane'], 2)
    conv += rel(torsion(r, 0.0, 1.0, False, ne=64), torsion(r, 0.0, 1.0, False, ne=128), 2)
    # the program's terms, stretched and linear: 64 elements against 128 (torsion 256 against 512)
    for stretched in (True, False):
        a, b = program_beam_model.frequencies(r, stretched, ne=64, gamma=0.0), program_beam_model.frequencies(r, stretched, ne=128, gamma=0.0)
        conv += rel(a['flap'], b['flap'], 6) + rel(a['inplane'], b['inplane'], 2) + rel(a['torsion'], b['torsion'], 2)
    # the program's terms with the propeller moment, the dotted line of Figure 3
    conv += rel(program_beam_model.torsion(r, 1.0, 1.0, ne=256), program_beam_model.torsion(r, 1.0, 1.0, ne=512), 2)
print('model convergence, greatest relative change on doubling the elements: %.2e' % max(conv))
near = [n for n in F['near'] if not n['safe']]
assert len(near) == 1 and abs(near[0]['ratio'] - 0.4) < 1e-9, near
nr = near[0]
dev = nr['deviation']

runs_table = ('<table class="vf-t"><thead><tr><th>Ω/Ω<sub>ref</sub></th><th>service run</th><th>instants</th><th>step, μs</th>'
              '<th>rank of the states</th><th>misfit of the law</th><th>discarded</th></tr></thead><tbody>')
for p in F['program']:
    runs_table += ('<tr><td>%.1f</td><td class="l"><code>%s</code></td><td>%d</td><td>%.2f</td><td>%d of %d</td><td>%s</td><td>%d</td></tr>'
                   % (p['ratio'], p['run'], p['instants'], 1e6 * p['step'], p['rank'], p['states'], sci(p['fit']), p['left_out']))
runs_table += '</tbody></table>'

# the stretch and the outlier
EPS_ROOT = B['m'] * (1.2 * rotating_beam_model.OMEGA_REF) ** 2 * B['L'] ** 2 / 2 / B['EA']
herm32 = torsion(0.001, 0.0, 0.0, True, ne=32)[0] / torsion(0.001, 0.0, 0.0, True, ne=256)[0] - 1
f3 = next(m for p in F['program'] if abs(p['ratio'] - 0.4) < 1e-6 for m in p['modes'] if m['name'] == 'flap 3')
f3m = next(m for m in M if abs(m['ratio'] - 0.4) < 1e-6 and m['name'] == 'flap 3')
others_re = max(abs(m['re']) for p in F['program'] for m in p['modes'] if not (abs(p['ratio'] - 0.4) < 1e-6 and m['name'] == 'flap 3'))
lin = {e['name']: dict((round(q[0], 6), q[1]) for q in e['pts']) for e in F['model_program_linear']}
mod = {e['name']: dict((round(q[0], 6), q[1]) for q in e['pts']) for e in F['model']}
shear = lambda pred: max((lin[n][r] - mod[n][r]) / mod[n][r] for n in lin if pred(n) for r in lin[n])
# DYMORE's flap shortfall at 0.1 against the square of each clamped-free wavenumber
beta = np.array([brentq(lambda x: 1 + np.cos(x) * np.cosh(x), (k - 0.5) * np.pi - 1.2, (k - 0.5) * np.pi + 1.2) for k in range(1, 7)])
j01 = ratios.index(0.1)
short = np.array([(model['flap %d' % k]['pts'][j01][1] - rows[names[j01].index('flap %d' % k), j01]) / model['flap %d' % k]['pts'][j01][1] for k in range(1, 7)])
cfit = np.dot(short, beta ** 2) / np.dot(beta ** 2, beta ** 2)
flap_beta = np.max(np.abs(short / (cfit * beta ** 2) - 1))
lag1_end = next(m for m in M if abs(m['ratio'] - max(ratios)) < 1e-6 and m['name'] == 'lag 1')
print('stretch: eps root %.4f%%, herm32 %.4f%%, flap 3 at 0.4 re %.2e miss %+.4f%%, others re %.2e, flap beta spread %.3f'
      % (100 * EPS_ROOT, 100 * herm32, f3['re'], 100 * f3m['diff_model_program'], others_re, flap_beta))

fill = {
    'installed': INSTALLED, 'poisson': '0.4382', 'kick': '10⁻⁴', 'step_check': sci(step_check), 'kick_check': sci(perturbation_check),
    'left_least': sci(left_least), 'kept_greatest': sci(retained_greatest),
    'n_freq': str(sum(1 for m in M if m['program'] is not None)),
    'flap_prog_dym': pc(most('diff', flap)), 'lag1_prog_dym': pc(most('diff', lambda n: n == 'lag 1')),
    'lag2_prog_dym': pc(most('diff', lambda n: n == 'lag 2')), 'tor2_prog_dym': pc(most('diff', lambda n: n == 'torsion 2')),
    'all_prog_model': pc(most('diff_model_program', lambda n: True)), 'flap_prog_model': pc(most('diff_model_program', flap)),
    'flap1_short': pc(dym_vs_model('flap 1')), 'flap6_short': pc(dym_vs_model('flap 6')),
    'lag2_tim_dym': pc(dym_vs_model('lag 2')), 'lag2_prog_model': pc(most('diff_model_program', lambda n: n == 'lag 2')),
    'warp_t1': pc(t_low_w / t_low - 1), 'trap_t1_ref': pc(t_ref_wt / t_ref_w - 1), 'prop_t1_ref': pc(t_ref_p / t_ref_np - 1),
    'tor_prog_model': pc(most('diff_model_program', tors)), 'tor_dym_model': pc(max(dym_vs_model('torsion 1'), dym_vs_model('torsion 2'))),
    'fit_alpha': '%.4f' % fit[0], 'fit_beta': ('%.5f' % fit[1]).replace('-', '−'), 'prop_rise': pc(prop_rise), 'prog_rise': pc(prog_rise),
    'bend_prog_model': pc(max(most('diff_model_program', flap), most('diff_model_program', lag))),
    'step_us': '%.0f' % (1e6 * np.median([p['step'] for p in F['program']])), 'runs_table': runs_table, 'model_conv': sci(max(conv)),
    'near_gap': pc(nr['gap']),
    'near_names': '%s and %s' % tuple(sorted(nr['names'], key=lambda n: (n.split()[0] != 'lag', n))),
    'near_settled': 'rows %d and %d are %s and %s, an assignment that departs from the two trends by %s in all, against %s for the other'
                    % (nr['rows'][0], nr['rows'][1], nr['names'][0], nr['names'][1], pc(min(dev.values())), pc(max(dev.values()))),
    'lag_offset': '21.7 μm',
    'tor1_prog_dym': pc(most('diff', lambda n: n == 'torsion 1')),
    'bend_typ': pc(max(abs(m['diff_model_program']) for m in M if (flap(m['name']) or lag(m['name'])) and m is not f3m)),
    'eps_root': '%.2f %%' % (100 * EPS_ROOT), 'lin_lag1': pc(most('diff_model_program_linear', lambda n: n == 'lag 1')),
    'tor_rest': pc(max(abs(m['diff_model_program']) for m in M if abs(m['ratio'] - 0.1) < 1e-6 and tors(m['name']))),
    'herm32': pc(herm32), 'flap3_re': sci(abs(f3['re'])), 'flap3_miss': pc(f3m['diff_model_program']), 'others_re': sci(others_re),
    'flap_shear': pc(shear(flap)), 'lag2_shear': pc(shear(lambda n: n == 'lag 2')), 'lag1_shear': pc(shear(lambda n: n == 'lag 1')),
    'flap_beta': '%.0f per cent' % (100 * flap_beta), 'lag1_tim_dym': pc((lag1_end['dymore'] - lag1_end['model']) / lag1_end['model']),
    'fan_json': json.dumps(dict(F, source='examples/rotating_beam/dymore_freq.dat of the TACS repository'), separators=(',', ':')).replace('</', '<\\/'),
}
panel = open(os.path.join(FAN, 'verify_panel.html'), encoding='utf-8').read()
for k, v in fill.items():
    panel = panel.replace('{{' + k + '}}', v)
left = re.findall(r'\{\{(\w+)\}\}', panel)
assert not left, left
print('\n'.join('%-16s %s' % (k, v) for k, v in fill.items() if k not in ('fan_json', 'runs_table')))

def once(old, new, where=None):
    global s
    assert s.count(old) == 1, (old[:80], s.count(old))
    s = s.replace(old, new)

# the tab, its address and its event
once('<button type="button" role="tab" id="tab-guide"',
     '<button type="button" role="tab" id="tab-verify" aria-controls="panel-verify" aria-selected="false" tabindex="-1">Verification</button>\n<button type="button" role="tab" id="tab-guide"')
once("'tab-results': 'results', 'tab-guide': 'guide'", "'tab-results': 'results', 'tab-verify': 'verification', 'tab-guide': 'guide'")
once("  if (tab.id === 'tab-results') document.dispatchEvent(new CustomEvent('results-shown'));\n}",
     "  if (tab.id === 'tab-results') document.dispatchEvent(new CustomEvent('results-shown'));\n  if (tab.id === 'tab-verify') document.dispatchEvent(new CustomEvent('verify-shown'));\n}")
# the panel before the guide's
once('<section role="tabpanel" id="panel-guide"', panel + '\n\n<section role="tabpanel" id="panel-guide"')
# the styles and the script
css = open(os.path.join(FAN, 'verify.css'), encoding='utf-8').read()
once('</head>', '<style>\n' + css + '</style>\n</head>')
js = open(os.path.join(FAN, 'verify.js'), encoding='utf-8').read()
# inside the page's main closure, beside the chart helpers it reads (node, text, niceStep, esc)
once('})();\n})();\n</script>\n<script src="katex.min.js"></script>', '})();\n' + js + '})();\n</script>\n<script src="katex.min.js"></script>')

# the blade-element case: the regression run's records, its setup and the tail of its log
m = re.search(r'(<script type="application/json" id="rotor-recorded">)(.*?)(</script>)', s, re.S)
cases = json.loads(m.group(2))
be = next(c for c in cases if c['case'] == 'blade_element')
recs = {}
for line in open(os.path.join(REGRESSION, 'rotorcraft_dynamics.jsonl')):
    r = json.loads(line)
    recs.setdefault(r.pop('record'), []).append(r)          # embedded records go by their kind, as run_results gives them
old_setup = be['rotor']['records']['setup'][0]
new_setup = recs['setup'][0]
assert {k: v for k, v in new_setup.items() if k not in ('root', 'tip', 'gravity', 'kick')} == old_setup, set(new_setup) ^ set(old_setup)
be['rotor']['records']['setup'] = recs['setup']
for kind in ('pitch', 'loads', 'stress'):
    be['rotor']['records'][kind] = recs[kind]
be['provenance'] = ('Service run <code>20261130-004612-59553a</code> of the program installed ' + INSTALLED + ', built against the library of '
                    '<code>c388fc5</code>; its records of v41 equal those of run <code>' + EARLIER + '</code> digit for digit, and it adds '
                    'the pitch, loads and stress records.')
be['setup'] = open(os.path.join(REGRESSION, 'setup.txt')).read()
log = open(os.path.join(REGRESSION, 'rotorcraft_dynamics.log')).read().rstrip('\n').split('\n')
be['tail'] = log[-len(be['tail']) - 7:]
blob = json.dumps(cases, separators=(',', ':')).replace('</', '<\\/')
s = s[:m.start(2)] + blob + s[m.end(2):]

s = build_stress_views.apply(s)
once('The rotor is drawn as seen from the chosen frame: from a body\'s frame that body stands still', 'The rotor is drawn in the chosen frame: in a body\'s frame that body is still')
open(out, 'w', encoding='utf-8').write(s)
print('wrote', out, len(s))
