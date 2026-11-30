"""Insert Section 10 into the review page: figure styles, the section before the closing details, and a
paragraph of method inside them. Placeholders filled from fill.json. Idempotent on a fresh copy of v10."""
import sys, json
S = sys.argv[1]
page = open(f'{S}/gp/page/index.v10.html', encoding='utf-8').read()
sec = open(f'{S}/gp/section10.html', encoding='utf-8').read()
fill = json.load(open(f'{S}/gp/fill.json', encoding='utf-8'))
sec = sec.replace('%%FIG_VDP%%', open(f'{S}/gp/figs/vdp.svg', encoding='utf-8').read())
sec = sec.replace('%%FIG_PLANFORM%%', open(f'{S}/gp/figs/planform.svg', encoding='utf-8').read())
for k, v in fill.items(): sec = sec.replace(f'%%{k}%%', v)
assert '%%' not in sec, 'a placeholder is left'
css = """  .fig { margin: 1.4rem 0; }
  .fig figcaption { font-family: var(--display); font-size: 0.85rem; font-weight: 700; color: var(--ink-2); margin-bottom: 0.5rem; }
  .fig svg { display: block; width: 100%; height: auto; }
  .fig .fl { font-family: var(--display); font-size: 13px; font-weight: 700; fill: var(--ink); }
  .fig .ft { font-family: var(--display); font-size: 11px; fill: var(--ink-2); }
  .fig .fa { stroke: var(--ink-3); stroke-width: 1; }
  .fig .fg { stroke: var(--rule); stroke-width: 1; }
  .fig .ff { stroke: var(--ink-3); stroke-width: 1.2; stroke-dasharray: 5 4; }
  .fig .c1 { fill: none; stroke: var(--code); stroke-width: 2; }
  .fig .c2 { fill: none; stroke: var(--warn); stroke-width: 2; }
  .fig .pu { fill: var(--panel); stroke: var(--ink-3); stroke-width: 1; }
  .fig .pp { fill: var(--code); fill-opacity: 0.22; stroke: var(--code); stroke-width: 1.5; }
  .fig .pr { fill: none; stroke: var(--ink); stroke-width: 1.2; stroke-dasharray: 4 3; }
  .fig .hv { fill: transparent; stroke: none; }
  .fig circle.hv:hover { fill: var(--ink-2); fill-opacity: 0.45; }
  .fig rect.hv:hover { fill: var(--ink); fill-opacity: 0.08; }
"""
anchor_css = '  @media (max-width: 640px) {'
assert page.count(anchor_css) == 1; page = page.replace(anchor_css, css + anchor_css)
anchor_sec = '  <hr>\n  <details>\n    <summary>How the numbers were computed</summary>'
assert page.count(anchor_sec) == 1; page = page.replace(anchor_sec, sec + '\n' + anchor_sec)
method = fill['METHOD']
anchor_m = '    <p class="note">These are measurements and readings of code, not proofs.</p>'
assert page.count(anchor_m) == 1; page = page.replace(anchor_m, method + '\n' + anchor_m)
s8_old = "and no spacecraft optimization exists."
s8_new = "and no spacecraft optimization exists. Since then, Section 10 reports converged optima for the rotor's thickness and chord and for the control of the Van der Pol oscillator."
assert page.count(s8_old) == 1; page = page.replace(s8_old, s8_new)
s9_old = "with the control at its upper bound in the third.</li>"
s9_new = "with the control at its upper bound in the third. Section 10 realizes it: the program finds \\(J^* = 2.9330069482\\) from the service in 71 iterates.</li>"
assert page.count(s9_old) == 1; page = page.replace(s9_old, s9_new)
open(f'{S}/gp/page/index.html', 'w', encoding='utf-8').write(page)
print('assembled', len(page), 'characters')
