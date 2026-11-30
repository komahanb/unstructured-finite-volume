"""Insert Section 11 (the spacecraft's burn) into the review page v14: two figure styles, the section after
Section 10, a paragraph of method inside the closing details, and dated notes in Sections 5 to 8. Writes the working
copy gp/page/index.html. Idempotent on a fresh copy of v14.
    python3 -I assemble11.py <scratchpad> <applications_review>"""
import sys
S, A = sys.argv[1], sys.argv[2]
page = open(f'{A}/page/index.v14.html', encoding='utf-8').read()
sec = open(f'{A}/page/section11.html', encoding='utf-8').read()
sec = sec.replace('%%FIG_BURN%%', open(f'{S}/gp/figs/burn.svg', encoding='utf-8').read())
assert '%%' not in sec, 'a placeholder is left'
css_anchor = '  .fig circle.hv:hover { fill: var(--ink-2); fill-opacity: 0.45; }\n'
assert page.count(css_anchor) == 1
page = page.replace(css_anchor, css_anchor + '  .fig .d1 { fill: var(--code); stroke: none; }\n'
                    '  .fig .c3 { fill: none; stroke: var(--ink-3); stroke-width: 1.5; }\n')
anchor_sec = '  <hr>\n  <details>\n    <summary>How the numbers were computed</summary>'
assert page.count(anchor_sec) == 1
page = page.replace(anchor_sec, sec + '\n' + anchor_sec)
method = ('    <p class="note">The spacecraft\'s burn ran on 28 November on satellite_dynamics of the same worktree with '
          'its two studies added, built against the same frozen library as the rebuilt programs of Section 10. A rebuild '
          'from the final code reproduced its records exactly, 87 of 87 for the derivatives\' check and 606 of 606 for '
          'a flight. The orbit has its perigee at 400 km, an eccentricity of 0.05 and an inclination of 51.6°, and is '
          'flown from apogee over 5997.788 s in 600 steps of DIRK(4), the first by DIRK(2). The design iteration stops '
          'when its stationarity falls below 10<sup>−8</sup> of the first, or at 100 iterates. The derivatives\' check '
          'flew 800 s from a true anomaly of −28.6° in 80 steps, and its central differences use the balance\'s '
          '"supplied" of separate flights. The reference interpolates the recorded Euler parameters by cubic splines '
          'and fits the drag area to the program\'s drag work without a burn, 7408.156 J. With the program\'s attitude '
          'its Newton iteration stopped at its cap of 30 iterates with a last step of 3×10<sup>−6</sup> s, and SLSQP '
          'from the burn stated agrees with it to 8×10<sup>−5</sup> s in the start. The sweep flew 25 starts evenly over '
          '[0, T − l] at 5 mN for 376.655 s. These are one orbit at one step; the convergence in the step was not '
          'studied.</p>')
anchor_m = '    <p class="note">These are measurements and readings of code, not proofs.</p>'
assert page.count(anchor_m) == 1
page = page.replace(anchor_m, method + '\n' + anchor_m)
s8_old = ("Since then, Section 10 reports converged optima for the rotor's thickness and chord and for the control of "
          "the Van der Pol oscillator.")
s8_new = ("Since then, Section 10 reports converged optima for the rotor's thickness and chord and for the control of "
          "the Van der Pol oscillator, and Section 11 a converged burn for the spacecraft, which the design moves to "
          "the perigee.")
assert page.count(s8_old) == 1
page = page.replace(s8_old, s8_new)
s8b_old = "The spacecraft labels point to the most persuasive claim for this audience, which an optimization must still confirm."
s8b_new = ("The spacecraft labels point to the most persuasive claim for this audience, which an optimization must still "
           "confirm: Section 11 flies one scheme at one step, so that it does not yet show the integrator deciding the design.")
s5_old = "burn or torque design with \\(\\kappa\\) and a scheme per phase must be built</td></tr>"
s5_new = ("burn or torque design with \\(\\kappa\\) and a scheme per phase must be built. Since then, Section 11 builds "
          "the burn's design on one scheme; a scheme per phase is refused</td></tr>")
s6_old = "Each pulse has an amplitude, a start and a length, and only the amplitude is a smooth coordinate unless the pulse's edges are smoothed."
s6_new = (s6_old + " Since then, Section 11 makes the start and the length coordinates of the burn without smoothing it: the "
          "sin² pulse and its rate vanish at both edges, so that a phase clamped to the arc gives exact first derivatives.")
s7_old = "and a longer flight is to be run]</span>.</div>\n"
s7_new = (s7_old + '  <p class="note">Since then, the author has chosen the burn\'s timing of Section 11 as the spacecraft\'s '
          'application, so that the satellite\'s sentence would state a shape in time rather than the energy a scheme '
          'destroys.</p>\n')
for a, b in ((s8b_old, s8b_new), (s5_old, s5_new), (s6_old, s6_new), (s7_old, s7_new)):
    assert page.count(a) == 1, a[:60]
    page = page.replace(a, b)
open(f'{S}/gp/page/index.html', 'w', encoding='utf-8').write(page)
print('assembled', len(page), 'characters')
