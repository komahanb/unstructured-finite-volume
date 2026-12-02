"""Page v53 of the rotorcraft page (artifact 66hxo7cbsbL6m3eXBFrhYY), from the live page of v52 (version 61): the
blade element reads the velocity of the air relative to each section.

- Set up records the declaration of the program installed on 2026-12-02 at 13:03:34 EST, the build of commit c416ba4,
  whose entries are v52's with the meanings of aerodynamics, blade_pitch and pitch restated. The presets' values are
  unchanged and their notes give the new program's runs.
- The page's own evaluation of the blade element (rotorAero) is the program's new element on the undeformed beam coned
  by the precone: the velocity of the air relative to the section, the inflow angle by the program's series of the
  arctangent, the lift across that velocity and the drag along it, the thrust along the shaft and the power from the
  moment about it. Figure 5 of Set up, its caption and table, the blade designer's note, the comparison of the
  Functions view, the verification table and the Guide say that a run's beam adds its deformation, which the page does
  not reconstruct.
- Results draws the load up the flap and names the inflow angle phi for the records of the new element. Its loads
  check states why it does not check them point by point; it read window.rotorAero, which the top-level const never
  defines, so before v53 it printed nothing.
- The HART-II tab: its overview, Section 5 and what the study suggests state the kinematic element, its prediction
  from the run before, the run against its own loads, the load that no longer turns with the cap's pitch, the twist
  that waits and the presets' collective. Its numbers are read from presets/hart_checks.txt, and those of the local
  runs of a pitched cap from presets/README.md.
- The recorded run of the blade element (Results) is service run 20261202-130912-40d3c8, of the setup of the run it
  replaces by the program of c416ba4, its records as the service's run_results gives them (service_results.py).

    python3 -I -B build_page_v53.py <live page> <out page> <describe.json> <installed> <commit> <recorded run> \
        <recorded results.json>
"""
import json
import os
import re
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import build_page_v51 as v51  # noqa: E402  (its helpers: once, esc, blob, signed, sci, read, setup_values, check_preset)
import build_page_v52 as v52  # noqa: E402  (section, monitors)

once, blob, section = v51.once, v51.blob, v52.section
OLD_INSTALLED = '2026-12-02 11:49:28 EST'
OLD_COMMIT = '29dc3c1'
RECORDED_BEFORE = '20261202-120704-5eb684'
RESTATED = ['aerodynamics', 'blade_pitch', 'pitch']


def number(pattern, text, group=1):
    m = re.search(pattern, text)
    assert m, pattern
    return float(m.group(group))


def checks():
    """The presets' runs by the kinematic element and by the element before, the prediction, the runs against their own
    loads and the independent quadrature (hart_checks.txt)."""
    t = v51.read('hart_checks.txt')
    c = {}
    for key, head in (('', 'the presets by the kinematic element'), ('before_', 'the presets by the hover element')):
        p = section(t, head)
        for short, file in (('dlr', 'hart2_rotor_setup.txt'), ('radii', 'hart2_rotor_radii_setup.txt')):
            part = p.split(file + ', service run ', 1)[1].split('\n\n', 1)[0]
            assert 'its setup.txt is the committed file, byte for byte' in part, file
            m = re.match(r'(\d{8}-\d{6}-\w+), ([\d.]+) s, the program installed ([\d-]+ [\d:]+ EST):', part)
            c[key + 'run_' + short], c[key + 'seconds_' + short], c[key + 'installed_' + short] = (
                m.group(1), float(m.group(2)), m.group(3))
            c[key + 'T_' + short] = [float(x) for x in re.search(r'mean thrust of each flexible beam, N +(.*)', part).group(1).split()]
            c[key + 'P_' + short] = [float(x) for x in re.search(r'mean power of each flexible beam, W +(.*)', part).group(1).split()]
            c[key + 'mon_' + short] = v52.monitors(part)
    # the kinematic element predicted from the run of the element before
    q = section(t, 'the kinematic element predicted from the records of run')
    c['pred_run'] = re.search(r'run (\d{8}-\d{6}-\w+): precone', q).group(1)
    assert c['pred_run'] == c['before_run_dlr']
    c['old_along'] = number(r'the hover element at the recorded deformation: force along the shaft ([\d.]+) N', q)
    c['old_torque'] = number(r'the hover element at the recorded deformation: .* the drivers\' torque ([\d.]+) N m', q)
    c['new_along'] = number(r'the kinematic element at the recorded deformation: force along the shaft ([\d.]+) N', q)
    c['new_torque'] = number(r'the kinematic element at the recorded deformation: .* the drivers\' torque ([\d.]+) N m', q)
    m = re.search(r'changes the force along the shaft by ([+-][\d.]+) per cent and the torque by ([+-][\d.]+) per cent', q)
    c['pct_along'], c['pct_torque'] = m.group(1), m.group(2)
    m = re.search(r'the recorded twist reaching ([\d.]+) deg at the tip, the force along the shaft would be ([\d.]+) N '
                  r'\(([+-][\d.]+) per cent\)', q)
    c['tip_twist'], c['twisted_pct'] = float(m.group(1)), float(m.group(3))
    for name in ('u = 0', 'v = 0', 'w = 0', 'rigid'):
        m = re.search(r'the kinematic element, %s: force along the shaft ([\d.]+) N \(([+-][\d.]+) per cent' % name, q)
        c['share ' + name] = (float(m.group(1)), float(m.group(2)))
    # the run of the kinematic element against its own loads
    h = section(t, 'the run of the kinematic element against its own loads')
    assert re.search(r'run (\d{8}-\d{6}-\w+): precone', h).group(1) == c['run_dlr']
    c['own_thrust'] = number(r"the beams' thrust ([\d.]+) N, the quadrature", h)
    c['own_power'] = number(r"the beams' power ([\d.]+) W", h)
    c['own_torque'] = number(r"the shaft's torque predicted ([\d.]+) N m", h)
    m = re.search(r"the beams' thrust against the force along the shaft predicted: ([\d.]+) N against ([\d.]+) N; their "
                  r"power against the drivers' power predicted: ([\d.]+) W against ([\d.]+) W", h)
    c['own_T_text'], c['own_along_text'], c['own_P_text'], c['own_drivers_text'] = m.groups()
    # the deformation's share at 5 degrees, one beam, reproduced from its records
    a = section(t, "the deformation's share at 5 degrees")
    c['reproduce_run'] = re.search(r'run (\d{8}-\d{6}-\w+): precone', a).group(1)
    c['reproduce'] = number(r'largest difference from the recorded loads up the flap and on the lag ([\d.e+-]+) of', a)
    # the independent quadrature
    hc = section(t, 'the blade element against an independent quadrature')
    c['rigid_check'] = number(r'collective 5.7745 deg: thrust along the shaft ([\d.]+) N', hc)
    c['small_5'] = re.search(r'collective 5 deg,  64 pieces: thrust ([\d.]+) N', hc).group(1)
    m = re.search(r'C_T / sigma = ([\d.]+), ([\d.]+) N per blade \(([\d.]+) N the rotor\): collective ([\d.]+) deg', hc)
    c['ct_sigma'], c['target_rotor'], c['collective'] = m.group(1), float(m.group(3)), m.group(4)
    before_one = section(t, 'the program in hover, one beam (the values of hart2_hover_setup.txt), the hover element')
    c['one_before_run'] = re.search(r'service run (\d{8}-\d{6}-\w+)', before_one).group(1)
    c['one_before_T'] = number(r'mean thrust of each flexible beam, N +([\d.E+-]+)', before_one)
    return c


def readme_numbers():
    """The local runs of a pitched cap and of blade_pitch = cap, as presets/README.md states them."""
    r = v51.read('README.md')
    for text in ('the caps pitch from 0\n  to 1.784° in a revolution. The thrust rises from 3241 N to 5659 N and the shaft\'s torque from 461.7 N m to\n'
                 '  744.2 N m, both without overshoot. The element before overshot to 5749 N and fell to 5479 N, its flap undamped, and\n'
                 '  its torque reached 1101.8 N m with the load turned by the cap.',
                 'With `blade_pitch = cap` and the caps unpitched, the monitors equal those of the setting\'s pitch\n  within 6e-8 relative'):
        assert text in r, text[:60]


ROTOR_AERO = r'''// ===================== the blade element of the program, evaluated by this page =====================
// The blade element of the rotor program, aerodynamics = blade_element, on the undeformed beam coned by the precone b,
// from the values a run states (the program installed on 2026-12-02 at 13:03:34 EST, commit c416ba4). On each annulus
// the inflow ratio lambda = (sigma a / 16)(sqrt(1 + 32 (theta - alpha0) rbar / (sigma a)) - 1), the root of the
// annulus's momentum balance 8 lambda^2 = sigma a ((theta - alpha0) rbar - lambda) (Leishman, Principles of Helicopter
// Aerodynamics, ch. 3), with sigma = 4 c / (pi R) the solidity of four blades of the local chord and theta = pitch +
// twist (rbar - 0.75). The velocity of the air relative to the section, on the cap's axes, is U_T = Omega r_h along the
// rotation, r_h = root + (r - root) cos b the section's distance from the shaft, and U_P = lambda Omega R cos b down
// through it; the inflow angle phi = arctan(U_P / U_T), by the program's series to the fifth power, and the angle of
// attack alpha = theta - phi. The lift L' = (1/2) rho U^2 c a (alpha - alpha0) acts across the relative velocity and
// the drag D' = (1/2) rho U^2 c (d0 + d1 alpha + d2 alpha^2) along it, which give (L' U_T - D' U_P) / U up the flap and
// (L' U_P + D' U_T) / U on the lag. The thrust of a beam is the integral of the force along the shaft, cos b times the
// load up the flap, and its power Omega times the integral of r_h times the load on the lag. A run's beam adds its
// stretch, its flap and lag deflections and their rates to the velocity of each section, which this page does not
// reconstruct. Strip j of strips, cut evenly from the root, has the j-th chord point, a strip beyond them 0.121 m (the
// program's rule), or the chord a design found; degree + 1 Gauss points on each of span_points - 1 spans of the
// airfoil; the air at 1.225 kg/m^3. The pitch is the setting's alone: the pitch the swashplate gives a cap enters a
// run's angle of attack through the cap's axes, and this page does not reconstruct it.
const rotorAero = (function () {
  const G = { root: 0.44, tip: 2.0, chord: 0.121, rho: 1.225, blades: 4 };
  const fin = v => typeof v === 'number' && Number.isFinite(v);
  // the Gauss-Legendre points and weights of n points on [-1, 1], by Newton's iteration on the Legendre polynomial
  const rules = {};
  function gauss(n) {
    if (rules[n]) return rules[n];
    const x = [], w = [];
    for (let i = 1; i <= n; i++) {
      let z = Math.cos(Math.PI * (i - 0.25) / (n + 0.5)), dp = 1;
      for (let it = 0; it < 100; it++) {
        let p0 = 1, p1 = z;
        for (let k = 2; k <= n; k++) { const p2 = ((2 * k - 1) * z * p1 - (k - 1) * p0) / k; p0 = p1; p1 = p2; }
        dp = n * (z * p1 - p0) / (z * z - 1);
        const dz = p1 / dp;
        z -= dz;
        if (Math.abs(dz) < 1e-16) break;
      }
      x.push(z); w.push(2 / ((1 - z * z) * dp * dp));
    }
    return (rules[n] = { x, w });
  }
  // the chord of each strip of a beam, root to tip: a design's c1..c<strips> (with each_blade c<deg>_1..), else the
  // values' chord points, a strip beyond them 0.121 m; with strips = 1 the first point over the whole span
  function chords(values, design, az) {
    const n = Number.isInteger(values.strips) && values.strips > 0 ? Math.min(64, values.strips) : 1;
    if (design && Array.isArray(design.coordinates) && Array.isArray(design.thickness)) {
      const take = names => names.every(nm => design.coordinates.includes(nm)) ? names.map(nm => design.thickness[design.coordinates.indexOf(nm)]) : null;
      const own = az !== undefined && az !== null ? take(Array.from({ length: n }, (_, k) => 'c' + az + '_' + (k + 1))) : null;
      const shared = take(Array.from({ length: n }, (_, k) => 'c' + (k + 1)));
      if (own || shared) return own || shared;
    }
    const pts = Array.isArray(values.chord) ? values.chord : [];
    return Array.from({ length: n }, (_, k) => pts[k] && fin(pts[k][0]) ? pts[k][0] : G.chord);
  }
  // the loads of one beam: its thrust T along the shaft, its power P = Pi + P0 (of the lift and of the drag), the
  // largest relative residual of the momentum balance, the largest U_P/U_T and the largest error of the series of the
  // arctangent over the points of the quadrature, the annulus formula at any radius, and those points
  function evaluate(values, chordList, degree) {
    const root = fin(values.root) && values.root >= 0 ? values.root : G.root, tip = fin(values.tip) && values.tip > root ? values.tip : G.tip;
    const R = tip, span = tip - root;
    const Om = fin(values.speed) ? values.speed : 109.12;
    const a = fin(values.lift_slope) && values.lift_slope > 0 ? values.lift_slope : 5.73;
    const d = Array.isArray(values.drag_polar) && values.drag_polar.length === 3 && values.drag_polar.every(p => Array.isArray(p) && fin(p[0])) ? values.drag_polar.map(p => p[0]) : [0.0081, -0.0216, 0.4];
    const th75 = fin(values.pitch) ? values.pitch : 8, tw = fin(values.twist) ? values.twist : -8;
    const spans = Math.max(1, (Number.isInteger(values.span_points) && values.span_points >= 2 ? values.span_points : 9) - 1);
    // the airfoil from the caps' outer face, 0.44 m, as the program's (page v51); the angle of zero lift in radians;
    // the cosine of the precone, by which the span leans out of the hub's plane
    const cut = Math.max(root, G.root), z0 = fin(values.zero_lift) ? Math.PI / 180 * values.zero_lift : 0;
    const cb = Math.cos(fin(values.precone) ? Math.PI / 180 * values.precone : 0);
    const n = chordList.length, L = (tip - cut) / spans, rule = gauss(Math.max(1, Math.min(12, (degree > 0 ? degree : 3) + 1)));
    const at = r => {
      const c = chordList[Math.min(n - 1, Math.max(0, Math.floor((r - root) / span * n)))];
      const rb = r / R, th = Math.PI / 180 * (th75 + tw * (rb - 0.75)), sig = G.blades * c / (Math.PI * R);
      const lam = (sig * a / 16) * (Math.sqrt(1 + 32 * (th - z0) * rb / (sig * a)) - 1);
      const rh = root + (r - root) * cb, ut = Om * rh, up = lam * Om * R * cb, U2 = ut * ut + up * up, U = Math.sqrt(U2);
      const t = up / ut, ph = t * (1 - t * t * (1 / 3 - 0.2 * t * t)), al = th - ph, qd = 0.5 * G.rho * U2;
      const Lp = qd * c * a * (al - z0), Dp = qd * c * (d[0] + d[1] * al + d[2] * al * al);
      const Fp = (Lp * ut - Dp * up) / U, Qp = (Lp * up + Dp * ut) / U;
      return { r, rb, c, th, sig, lam, ratio: t, series: Math.abs(Math.atan(t) - ph), ph, al, Lp, Dp, Fp, Qp, rh,
        dT: Fp * cb, dPi: Om * rh * Lp * up / U, dP0: Om * rh * Dp * ut / U,
        balance: Math.abs(8 * lam * lam - sig * a * ((th - z0) * rb - lam)) / Math.max(8 * lam * lam, Number.MIN_VALUE) };
    };
    let T = 0, Pi = 0, P0 = 0, largest = 0, ratio = 0, series = 0;
    const points = [];
    for (let j = 0; j < spans; j++) rule.x.forEach((s, i) => {
      const p = at(cut + L * (j + 0.5 + 0.5 * s)), w = rule.w[i] * L / 2;
      T += p.dT * w; Pi += p.dPi * w; P0 += p.dP0 * w;
      largest = Math.max(largest, fin(p.balance) ? p.balance : Infinity);
      ratio = Math.max(ratio, fin(p.ratio) ? Math.abs(p.ratio) : Infinity);
      series = Math.max(series, fin(p.series) ? p.series : Infinity);
      points.push(p);
    });
    return { T, P: Pi + P0, Pi, P0, balance: largest, ratio, series, points, at, Om, R, root, cb, A: Math.PI * R * R, rule: rule.x.length };
  }
  return { G, gauss, chords, evaluate };
})();
'''


def replace_between(s, start, end, new):
    """The text from the one occurrence of start to the first end after it, ends included, replaced by new."""
    assert s.count(start) == 1, start[:80]
    a = s.index(start)
    b = s.index(end, a) + len(end)
    return s[:a] + new + s[b:]


def evaluator(s, share):
    """The page's evaluation of the blade element and the views that read it."""
    s = replace_between(s, '// ===================== the blade element of the program, evaluated by this page =====================',
                        '  return { G, gauss, chords, evaluate };\n})();\n', ROTOR_AERO)
    # ---- Results: the loads of the air along the span, and their check ----
    s = once(s, "        parts.push(fig('The loads on the beam at ' + x.blade + '°', { aria: 'The lift, the drag and the load on the lag per unit span, their means over the march, along the radius.', height: 260, x: X,\n"
             "          y: { label: 'N/m', fmt: v => num(v, 5) + ' N/m', tick: v => num(v, 3) }, series: [line('lift', 1, \"L′, the lift\"), line('drag', 2, \"D′, the drag\"), line('lag', 3, 'the load on the lag')] },",
             "        // the records of the program since 2026-12-02 13:03:34 EST give the load up the flap, and their inflow angle is\n"
             "        // the arctangent of U_P/U_T rather than the small-angle theory's lambda / rbar\n"
             "        const kin = x.quantities.includes('flap');\n"
             "        parts.push(fig('The loads on the beam at ' + x.blade + '°', { aria: kin ? 'The lift, the drag, the load on the lag and the load up the flap per unit span, their means over the march, along the radius.' : 'The lift, the drag and the load on the lag per unit span, their means over the march, along the radius.', height: 260, x: X,\n"
             "          y: { label: 'N/m', fmt: v => num(v, 5) + ' N/m', tick: v => num(v, 3) }, series: kin ? [line('lift', 1, 'L′, the lift, across the air'), line('drag', 2, 'D′, the drag, along it'), line('lag', 3, 'the load on the lag'), line('flap', 4, 'the load up the flap')] : [line('lift', 1, \"L′, the lift\"), line('drag', 2, \"D′, the drag\"), line('lag', 3, 'the load on the lag')] },")
    s = once(s, "series: [line('theta', 1, 'θ, the pitch'), line('alpha', 2, 'α, the angle of attack'), line('inflow', 3, 'λ/r̄, the inflow angle')] }, ''));",
             "series: [line('theta', 1, 'θ, the pitch'), line('alpha', 2, 'α, the angle of attack'), line('inflow', 3, kin ? 'φ, the inflow angle' : 'λ/r̄, the inflow angle')] }, ''));")
    s = replace_between(s, '  // the loads record against this page\'s evaluation of the program\'s formulas at the run\'s setup record, point by point\n',
                        "a check of code against code.';\n  }\n",
                        "  // the loads record of a run: those of the program since 2026-12-02 13:03:34 EST read the beam's deformation and its\n"
                        "  // rates, which this page does not reconstruct, and those of the programs before are of the small-angle element of hover\n"
                        "  function loadsCheck(x, v, r, d) {\n"
                        "    if (!v || v.aerodynamics !== 'blade_element') return '';\n"
                        "    if (!(x.quantities || []).includes('flap')) return 'These loads are of the small-angle element of hover, the program\\'s before 2 December 2026, which read neither the beam\\'s deformation nor its rates; this page evaluates the element that replaced it, so it does not check them point by point.';\n"
                        "    return 'These loads read the beam\\'s deformation: the velocity of the air relative to each section includes the stretch, the flap and lag deflections and their rates, which this page does not reconstruct, so it does not check them point by point. <code>hart_kinematic_prediction.py</code> reproduces such a record from the deformation the run records within {REPRODUCE} of the largest load (service run {REPRODUCE_RUN}).';\n"
                        "  }\n".replace('{REPRODUCE}', share['reproduce']).replace('{REPRODUCE_RUN}', share['reproduce_run']))
    # ---- Results, Functions and design: the recorded thrust and power beside this page's evaluation ----
    s = once(s, "    return { v, x, beams, cap: !!v && v.blade_pitch === 'cap', largest: rel.length ? Math.max(...rel) : null,\n",
             "    // the element of the run's program: the loads records of the program since 2026-12-02 13:03:34 EST give the load\n"
             "    // up the flap; and whether the run moves the swashplate, whose pitch of the caps this page does not reconstruct\n"
             "    const kinematic = (r.of('loads') || []).some(l => Array.isArray(l.quantities) && l.quantities.includes('flap'));\n"
             "    const moved = !!v && ['collective', 'longitudinal', 'lateral', 'custom'].some(k => v[k] === 'yes');\n"
             "    return { v, x, beams, kinematic, moved, cap: !!v && v.blade_pitch === 'cap', largest: rel.length ? Math.max(...rel) : null,\n")
    s = once(s, "      '<p class=\"body\">This page evaluates the program\\'s formulas, the hover blade element and momentum theory (Leishman, <i>Principles of Helicopter Aerodynamics</i>, ch. 3), at the run\\'s own setup record: its speed, pitch, twist, lift slope, drag polar, span points and strips, and the chord of each strip ' +\n",
             "      '<p class=\"body\">This page evaluates the program\\'s blade element, with the inflow of momentum theory on each annulus (Leishman, <i>Principles of Helicopter Aerodynamics</i>, ch. 3), on the undeformed beam coned by the precone, at the run\\'s own setup record: its speed, pitch, twist, precone, lift slope, drag polar, span points and strips, and the chord of each strip ' +\n")
    s = once(s, "      (be.cap ? 'This run takes <code>blade_pitch</code> = cap, so the program adds the pitch the swashplate gives each cap, which this page does not reconstruct: the evaluation is of the setting\\'s pitch alone, and its difference is not a check.'\n"
             "        : 'The comparison is of code against code: it shows that the program integrates the loads it states, to the digits of the relative difference, and it is not evidence of how well the blade element describes the air.') + '</p>';",
             "      (!be.kinematic ? 'This run\\'s program, installed before 2 December 2026, stated the small-angle element of hover, which did not read the beam\\'s deformation; this page evaluates the element that replaced it, so the difference is between the two elements and is not a check.'\n"
             "        : 'The program\\'s beam adds its stretch, its flap and lag deflections and their rates to the velocity of each section' + (be.moved ? ', and the pitch the swashplate gives each cap to its angle of attack' : '') + ', which this page does not reconstruct, so the difference is ' +\n"
             "          (be.moved ? 'not a check' : 'the deformation\\'s share, {SHARE} per cent of the rotor\\'s thrust at DLR\\'s preset, and not a check of code against code') + '. <code>hart_hub_prediction.py</code> checks a run\\'s thrust and power against the integrals of its own loads and deformation; neither is evidence of how well the blade element describes the air.') + '</p>';".replace('{SHARE}', share['rigid']))
    # ---- Results, Monitors: the verification table ----
    s = once(s, "      rows.push(['Code-to-code check', \"blade element: each beam's recorded thrust and power against this page's evaluation of the program's formulas, the largest relative difference\", finite(be.largest) ? num(be.largest, 2) : '—',\n"
             "        !be.v ? B('pend', 'no setup record') : be.cap ? B('part', \"the cap's pitch is not reconstructed\") : finite(be.largest) ? B('done', 'code to code') : B('pend', 'not evaluated')]);\n"
             "      rows.push(['Identity check', \"momentum balance of each annulus, 8λ² = σa(θr̄ − λ), at this page's points,",
             "      rows.push(['Code-to-code check', \"blade element: each beam's recorded thrust and power against this page's evaluation of the program's formulas on the undeformed beam, the largest relative difference\", finite(be.largest) ? num(be.largest, 2) : '—',\n"
             "        !be.v ? B('pend', 'no setup record') : !be.kinematic ? B('part', 'the element before 2 December 2026') : be.moved ? B('part', \"the cap's pitch is not reconstructed\") : finite(be.largest) ? B('part', \"the beam's deformation is not reconstructed\") : B('pend', 'not evaluated')]);\n"
             "      rows.push(['Identity check', \"momentum balance of each annulus, 8λ² = σa((θ − α₀)r̄ − λ), at this page's points,")
    s = once(s, "(be ? ' The blade element\\'s two checks compare code with code and a formula with its own equation; neither is a validation against measurement.' : '')",
             "(be ? ' The blade element\\'s two checks compare the program with this page\\'s evaluation on the undeformed beam, which differs from a run\\'s by the beam\\'s deformation, and a formula with its own equation; neither is a validation against measurement.' : '')")
    # ---- Set up: the blade designer ----
    s = once(s, "  // the hover blade element of the program on the undeformed beam (rotorAero) with the designer's chords, on the points\n",
             "  // the blade element of the program on the undeformed beam (rotorAero) with the designer's chords, on the points\n")
    s = once(s, "'The thrust and the power are the program\\'s hover blade element on the undeformed beam, at the pitch, the twist, the lift slope and the drag of the Aerodynamics group, on the points of the span\\'s quadrature, the program\\'s own rule: '",
             "'The thrust and the power are the program\\'s blade element on the undeformed beam coned by the precone, at the pitch, the twist, the lift slope and the drag of the Aerodynamics group, on the points of the span\\'s quadrature, the program\\'s own rule: '")
    s = once(s, "        : 'the run reports them for each flexible beam, and the Aerodynamics group draws them along the span.') +",
             "        : 'the run reports them for each flexible beam, with its deformation, which these omit, and the Aerodynamics group draws them along the span.') +")
    # ---- Set up: Figure 5, the blade element along the span ----
    s = once(s, "    const names = ['speed', 'pitch', 'twist', 'lift_slope', 'zero_lift', 'root', 'tip', 'monitors', 'drag_polar', 'span_points', 'strips', 'chord', 'blade_pitch', ...AZIMUTHS()",
             "    const names = ['speed', 'pitch', 'twist', 'lift_slope', 'zero_lift', 'precone', 'root', 'tip', 'monitors', 'drag_polar', 'span_points', 'strips', 'chord', 'blade_pitch', 'collective', 'longitudinal', 'lateral', 'custom', ...AZIMUTHS()")
    s = once(s, "{ name: 'λ/r̄, the inflow angle', c: 3, pts: pts(p => p.lam / p.rb * toDeg) }] });",
             "{ name: 'φ, the inflow angle', c: 3, pts: pts(p => p.ph * toDeg) }] });")
    s = once(s, "    redraw('aero-loads', { aria: 'The lift on the flap and the load on the lag along the span of a beam.',",
             "    redraw('aero-loads', { aria: 'The load up the flap and the load on the lag along the span of a beam.',")
    s = once(s, "      series: [{ name: 'L′, the lift on the flap', c: 4, pts: pts(p => p.Lp) }, { name: 'L′λ/r̄ + D′, the load on the lag', c: 5, pts: pts(p => p.Lp * p.lam / p.rb + p.Dp) }] });",
             "      series: [{ name: 'the load up the flap', c: 4, pts: pts(p => p.Fp) }, { name: 'the load on the lag', c: 5, pts: pts(p => p.Qp) }] });")
    s = once(s, "    const lines = [['the thrust T, N', o => num(o.ev.T, 6)], ['the induced power P<sub>i</sub>, W', o => num(o.ev.Pi, 6)], ['the profile power P<sub>0</sub>, W', o => num(o.ev.P0, 6)],",
             "    const lines = [['the thrust T along the shaft, N', o => num(o.ev.T, 6)], ['the induced power P<sub>i</sub>, Ω∫r<sub>h</sub>L′U<sub>P</sub>/U, W', o => num(o.ev.Pi, 6)], ['the profile power P<sub>0</sub>, Ω∫r<sub>h</sub>D′U<sub>T</sub>/U, W', o => num(o.ev.P0, 6)],")
    s = once(s, "['the largest relative residual of the momentum balance of an annulus', o => num(o.ev.balance, 2)],\n",
             "['the largest relative residual of the momentum balance of an annulus', o => num(o.ev.balance, 2)],\n"
             "      ['the largest U<sub>P</sub>/U<sub>T</sub>, and the largest error of the program\\'s series of the arctangent', o => num(o.ev.ratio, 4) + ', ' + num(o.ev.series * toDeg, 2) + '°'],\n")
    cap_start = "    byId('aero-cap').innerHTML = 'The hover blade element of the program on the undeformed beam"
    cap_end = "(setup.blade_pitch === 'cap' ? ' With <code>blade_pitch</code> = cap a run adds the pitch the swashplate gives each cap, which this figure omits; with setting the figure is the run\\'s.' : '');\n"
    s = replace_between(s, cap_start, cap_end, (
        "    byId('aero-cap').innerHTML = 'The blade element of the program on the undeformed beam coned by the precone, from the values of Setup, at the points of the span\\'s quadrature: p + 1 Gauss–Legendre points on each of the span_points − 1 spans of the airfoil, the library\\'s rule for splines of degree p. ' +\n"
        "      'Above, the pitch θ = pitch + twist (r̄ − 0.75), the angle of attack α and the inflow angle φ, the arctangent of U<sub>P</sub>/U<sub>T</sub>, so that θ = α + φ at each radius; below, the load up the flap and the load on the lag against the rotation, from the lift across the relative velocity and the drag along it. The small steps are those of the chord from strip to strip. The table gives each beam\\'s thrust along the shaft and its power, and the coefficients of four such blades, the assumption of the solidity σ = 4c/(πR). ' +\n"
        "      'The inflow ratio λ of each annulus is that of momentum theory (Leishman, <i>Principles of Helicopter Aerodynamics</i>, ch. 3); the residual of its balance, 8λ² = σa((θ − α₀)r̄ − λ), verifies this page\\'s closed form for λ alone, and the error of the program\\'s series of the arctangent is given at the largest U<sub>P</sub>/U<sub>T</sub>. The lift is a(α − α₀), α₀ the angle of zero lift. ' +\n"
        "      'A run\\'s beam adds its stretch, its flap and lag deflections and their rates to the velocity of each section, which this page does not reconstruct, so a run\\'s thrust and power differ from these by the deformation\\'s share: {SHARE} per cent of the rotor\\'s force along the shaft at DLR\\'s preset (the HART-II tab, Section 5). ' +\n"
        "      (finite(setup.root) && setup.root < 0.44 ? 'The airfoil begins at the caps\\' outer face, 0.44 m, as the program\\'s does. ' : '') +\n"
        "      'The program loads the flexible beams alone, so a rigid blade bears no load of the air.' +\n"
        "      (setup.monitors === 'yes' ? ' With the monitors on, the shaft, the airframe and the drivers receive these loads, a force on each blade\\'s placement.' : '') +\n"
        "      (['collective', 'longitudinal', 'lateral', 'custom'].some(k => setup[k] === 'yes') ? ' In a scenario that moves the swashplate the caps pitch, and the cap\\'s pitch enters the angle of attack through the cap\\'s axes, on which the velocity of the air is resolved; this figure omits it.' : '') +\n"
        "      (az.length ? '' : ' No blade of this setup is a beam, so none bears these loads; the figure is of a beam of the stated chord.') +\n"
        "      (setup.blade_pitch === 'cap' ? ' With <code>blade_pitch</code> = cap the cap\\'s pitch also enters the inflow of each annulus.' : '');\n"
    ).replace('{SHARE}', share['rigid']))
    # ---- the Guide ----
    s = once(s, '<dd>A section of a beam at one radius, loaded by the air as an airfoil: its lift and drag follow from its angle of '
             'attack, and momentum theory gives the inflow through each annulus.',
             '<dd>A section of a beam at one radius, loaded by the air as an airfoil: its lift and drag follow from its angle of '
             'attack, the section\'s pitch less the angle of the air\'s velocity relative to it, and momentum theory gives the '
             'inflow through each annulus.')
    s = once(s, "The blade element's thrust and power are compared with this page's evaluation of the same formulas, code against "
             "code, and not yet with a measurement.</li>",
             "The blade element's thrust and power are compared with the integrals of a run's own loads "
             "(<code>hart_hub_prediction.py</code>) and with this page's evaluation of the same formulas on the undeformed beam, "
             "and not yet with a measurement.</li>")
    return s


def recorded(s, run, results_path, installed, commit):
    """The recorded run of the blade element, again by the service with the installed program: its records as
    run_results gives them, its setup and the tail of its log."""
    m = re.search(r'(<script type="application/json" id="rotor-recorded">)(.*?)(</script>)', s, re.S)
    raw = m.group(2)
    cases = json.loads(raw)
    be = next(x for x in cases if x['case'] == 'blade_element')
    assert RECORDED_BEFORE in be['provenance']
    new = json.load(open(results_path))
    old = be['rotor']
    assert sorted(new) == sorted(old) and sorted(new['records']) == sorted(old['records'])
    assert new['records']['scene'] == old['records']['scene'] and new['records']['setup'] == old['records']['setup']
    lo, ln = old['records']['loads'][0], new['records']['loads'][0]
    assert 'flap' not in lo['quantities'] and ln['quantities'] == lo['quantities'] + ['flap']
    rid = os.path.basename(os.path.normpath(run))
    state = json.load(open(os.path.join(run, 'run.json')))
    assert state['state'] == 'finished' and state['exit_code'] == 0 and state['installed'] == installed
    setup = open(os.path.join(run, 'setup.txt')).read()
    assert setup == be['setup'], 'the recorded run is not of the setup of the run it replaces'
    fo, fn = old['records']['functions'][0], new['records']['functions'][0]
    To, Tn, Po, Pn = float(fo['thrust'][0]), float(fn['thrust'][0]), float(fo['power'][0]), float(fn['power'][0])
    mon = {r['name']: r for r in new['records']['monitor']}
    mon_old = {r['name']: r for r in old['records']['monitor']}
    frame_old, frame_new = float(mon_old['airframe force z']['mean']), float(mon['airframe force z']['mean'])
    assert abs((frame_new - frame_old) + (Tn - To)) < 1e-3, 'the airframe does not bear the change of the thrust'
    # the fields' largest change relative to each field's largest value, from the run's own records
    def field(rid_):
        recs = [json.loads(line) for line in open(os.path.join(os.path.dirname(os.path.normpath(run)), rid_, 'rotorcraft_dynamics.jsonl'))]
        return next(r for r in recs if r['record'] == 'field')
    f_old, f_new = field(RECORDED_BEFORE), field(rid)
    change = max(np.abs(np.array(f_new['nodes_' + k], float) - np.array(f_old['nodes_' + k], float)).max()
                 / np.abs(np.array(f_old['nodes_' + k], float)).max() for k in ('u', 'v', 'w', 'phi'))
    be['rotor'] = new
    be['label'] = once(be['label'], 'loaded by the hover blade element at the setting\'s pitch',
                       'loaded by the blade element in hover at the setting\'s pitch')
    log = open(os.path.join(run, 'rotorcraft_dynamics.log')).read().rstrip('\n').split('\n')
    be['tail'] = log[-len(be['tail']):]
    be['provenance'] = (
        'Service run <code>%s</code> of the program installed %s, the build of commit <code>%s</code>, from the setup of '
        'the run it replaces, service run <code>%s</code> of the program installed %s, byte for byte. Its blade element '
        'reads the velocity of the air relative to each section: the thrust is %.4f N against %.4f N, %s per cent, and the '
        'power %.2f W against %.2f W, %s per cent; the airframe bears %.3f N less upward, the thrust\'s rise, and the '
        'drivers need %.2f W against %.2f W. Its fields differ from that run\'s by %.2f per cent of their largest values '
        'at most, from the change of the loads. The Functions view compares its thrust and power with this page\'s '
        'evaluation on the undeformed beam.' % (
            rid, installed, commit, RECORDED_BEFORE, OLD_INSTALLED, Tn, To, ('%+.2f' % (100 * (Tn / To - 1))).replace('-', '−'),
            Pn, Po, ('%+.2f' % (100 * (Pn / Po - 1))).replace('-', '−'), frame_old - frame_new,
            float(mon["drivers' power"]['mean']), float(mon_old["drivers' power"]['mean']), 100 * change))
    ascii_only = all(ord(ch) < 128 for ch in raw)
    text = json.dumps(cases, ensure_ascii=ascii_only, separators=(',', ':')).replace('</', '<\\/')
    return s[:m.start(2)] + text + s[m.end(2):], rid


def presets(s, describe, c):
    """The presets' blob: the same values, and notes that give the runs of the kinematic element."""
    m = re.search(r'(<script type="application/json" id="rotor-presets">)(.*?)(</script>)', s, re.S)
    pre = json.loads(m.group(2))
    for key, file in (('hart2_dlr', 'hart2_rotor_setup.txt'), ('hart2_radii', 'hart2_rotor_radii_setup.txt')):
        values = v51.setup_values(describe, file)
        v51.check_preset(describe, values, file)
        assert values == pre[key]['values'], key
        short = 'dlr' if key == 'hart2_dlr' else 'radii'
        note = pre[key]['note']
        note = once(note, 'Hover at a collective of %s°, which gives the test\'s C_T/σ = %s, with gravity 0' % (c['collective'], c['ct_sigma']),
                    'Hover at a collective of %s°, which gave the test\'s C_T/σ = %s under the small-angle element of hover, '
                    'with gravity 0' % (c['collective'], c['ct_sigma']))
        note = once(note, 'The monitors are on: the airframe bears %s N, cos 2.5° times the blades\' thrust, and the drivers need '
                    '%.2f kW (the HART-II tab, Section 5).' % (v51.signed(c['before_mon_' + short]['airframe force z']['mean'], 3),
                                                               c['before_mon_' + short]["drivers' power"]['mean'] / 1000),
                    'The monitors are on: the airframe bears %s N, the blades\' thrust along the shaft, and the drivers need '
                    '%.2f kW (the HART-II tab, Section 5).' % (v51.signed(c['mon_' + short]['airframe force z']['mean'], 3),
                                                               c['mon_' + short]["drivers' power"]['mean'] / 1000))
        assert pre[key]['run'] == c['before_run_' + short]
        note = once(note, 'which the service ran as run %s: %.2f N and %.0f W a blade.' % (
            pre[key]['run'], c['before_T_' + short][0], c['before_P_' + short][0]),
            'which the service ran as run %s: %.2f N and %.0f W a blade on average.' % (
                c['run_' + short], sum(c['T_' + short]) / 4, sum(c['P_' + short]) / 4))
        pre[key].update(run=c['run_' + short], note=note)
    return s[:m.start(2)] + blob(pre) + s[m.end(2):]


def hart_tab(s, c, installed, commit):
    d, r = c['mon_dlr'], c['mon_radii']
    frame, torque, power = d['airframe force z'], d['shaft torque'], d["drivers' power"]
    # the run against its own loads: the airframe bears the beams' thrust, and the shaft the air's moment and the torque
    # the rotor needs without the air
    assert abs(frame['mean'] + c['own_thrust']) < 1e-3 and abs(sum(c['T_dlr']) - c['own_thrust']) < 1e-6
    for key in ('greatest', 'mean', 'least'):
        assert abs(d['airframe force z'][key] - r['airframe force z'][key]) < 2e-3 and abs(d["drivers' power"][key] - r["drivers' power"][key]) < 2e-2
    # the presets agree in the airframe's force and the drivers' power to every printed digit, and the shaft's torque
    # differs in its last printed digit
    assert ('%.3f' % d['airframe force z']['mean']) == ('%.3f' % r['airframe force z']['mean'])
    assert ('%.2f' % d["drivers' power"]['mean']) == ('%.2f' % r["drivers' power"]['mean'])
    torque_presets = d['shaft torque']['mean'] - r['shaft torque']['mean']
    assert 0 < abs(torque_presets) < 2e-4, torque_presets
    without_air = torque['mean'] - c['own_torque']
    assert 0.009 < without_air < 0.0105, without_air
    assert abs(4 * c['rigid_check'] - c['share rigid'][0]) < 1e-5, 'the independent quadrature against the rigid case'
    power_rel = abs(float(c['own_drivers_text']) - float(c['own_P_text'])) / float(c['own_P_text'])
    assert power_rel < 1e-7
    diff_along, diff_torque = c['own_thrust'] - c['new_along'], c['own_torque'] - c['new_torque']
    rise = 100 * (c['own_thrust'] / c['old_along'] - 1)
    spread = (max(c['T_dlr']) - min(c['T_dlr'])) / (sum(c['T_dlr']) / 4)
    presets_rel = abs(sum(c['T_radii']) - sum(c['T_dlr'])) / sum(c['T_dlr'])
    above = 100 * (c['own_thrust'] / c['target_rotor'] - 1)
    u0, v0, w0 = (-c['share ' + k][1] for k in ('u = 0', 'v = 0', 'w = 0'))
    # the overview
    s = replace_between(
        s, '<div class="vf-find good"><b>The hub receives the air\'s loads as the blades\' own loads predict.</b>',
        'forward flight, whose cyclic pitch comes from the swashplate, needs it closed first (Section 5).</p></div>',
        '<div class="vf-find good"><b>The blade element reads the velocity of the air relative to each section.</b><p>The '
        'lift acts across that velocity and the drag along it, on the cap\'s axes, so that a pitch of the cap enters the '
        'angle of attack rather than turning the load, a closure whose steady test waits for a steady swashplate. At the '
        'presets\' collective the thrust along the shaft rises by %.2f per cent, to %.3f N, as the '
        'deformation of the run before predicts within %.3f N; the airframe bears it, and the drivers need %.2f kW '
        '(Section 5).</p></div>\n'
        '<div class="vf-find note"><b>The beam\'s own twist does not yet enter the angle of attack.</b><p>It enters together '
        'with the air\'s moment about the elastic axis, which the blade element does not yet state; DLR\'s preset twists the '
        'tip by %.2f° without it (Section 5).</p></div>' % (rise, c['own_thrust'], diff_along, power['mean'] / 1000, c['tip_twist']))
    s = once(s, '<p class="vf-meta">Program installed %s (commit <span class="vf-src">%s</span>)' % (OLD_INSTALLED, OLD_COMMIT),
             '<p class="vf-meta">Program installed %s (commit <span class="vf-src">%s</span>)' % (installed, commit))
    # Section 5
    new5 = (
        '<p class="body">The blade element of the program loads each beam with the lift a(α − α₀) and the drag of DLR\'s fit, '
        'from the cut-out to the tip, with the inflow of momentum theory on each annulus (Leishman, ch. 3). It now reads the '
        'velocity of the air relative to each section: the inflow λΩR down the shaft less the rate of the section\'s point '
        'on the elastic axis, resolved on the cap\'s axes into U<sub>T</sub> toward the leading edge and U<sub>P</sub> down '
        'through the section. The angle of attack is the section\'s pitch less the inflow angle, the arctangent of '
        'U<sub>P</sub>/U<sub>T</sub>; the lift acts across the relative velocity and the drag along it, and the beams\' thrust '
        'and power are the force along the shaft and Ω times the moment about it. The element before, the small-angle theory '
        'of hover, matched an independent quadrature to every printed digit: at 5°, %.7f N a blade by the program (service '
        'run %s) against %s N. I expected the change to follow from the deformation that the run before records, to the '
        'second order, and the hub to bear the new loads as it bore the old.</p>\n'
        '<div class="vf-find good"><b>The thrust and the torque change as the run before predicts.</b><p>From the loads and '
        'the deformation of service run %s, by the element before, <code>hart_kinematic_prediction.py</code> predicts the '
        'force along the shaft at %.6f N against %.6f N, %s per cent, and the air\'s torque about the shaft at %.6f N m '
        'against %.6f N m, %s per cent. DLR\'s preset gives %.6f N along the shaft and %.6f N m about it, from its own loads '
        '(service run %s, %.0f s); the differences, %.3f N and %s N m, are the deformation\'s own change under the new '
        'loads, of the second order. On the undeformed blade the prediction gives %.6f N, %.2f per cent less, the four blades '
        'of the independent quadrature (<code>hart_hover_check.py</code>) to every printed digit; zeroing the stretch alone '
        'lowers the force by %.2f per cent, the lag deflection by %.2f per cent and the flap deflection by %.2f per '
        'cent.</p></div>\n'
        '<div class="vf-find good"><b>The beams\' thrust and power are the hub\'s loads.</b><p>In that run the beams\' thrust, '
        '%s N, equals the force along the shaft that <code>hart_hub_prediction.py</code> integrates from the run\'s own loads '
        'and deformation to every printed digit, and the airframe bears %s N. Their power, %s W, is the drivers\' power so '
        'predicted, %s W, within %s; the drivers need %.2f W, the %.2f W more being the rotor\'s need without the air, as '
        'before. The preset of CAMRAD II\'s inputs gives the same airframe force and drivers\' power to their printed digits '
        'and a shaft torque %s N m away in its last printed digit (service run %s); its beams\' thrust differs by %s, since '
        'the element now reads the deformation, which the section\'s inertia changes.</p></div>\n'
        '<div class="vf-find note"><b>With the caps pitching in motion, the thrust and the torque rise without overshoot.</b>'
        '<p>The velocity of the air is resolved on the cap\'s axes, so that a pitch of the cap enters the angle of attack, and '
        'the lift lies across the relative velocity rather than turning with the cap; the steady test of this closure waits '
        'for a steady swashplate. With <code>blade_pitch</code> = cap and the caps unpitched, the monitors equal those of the '
        'setting\'s pitch within 6 × 10<sup>−8</sup>. Under a collective that pitches the caps from 0 to 1.784° in a '
        'revolution, the thrust rises from 3241 N to 5659 N and the shaft\'s torque from 461.7 N m to 744.2 N m, without '
        'overshoot; the element before overshot to 5749 N, its flap undamped, and its torque reached 1101.8 N m with the load '
        'turned by the cap (local runs, <code>presets/README.md</code>). A steady pitch of the caps will separate the turning '
        'from the dynamics.</p></div>\n'
        '<div class="vf-find note"><b>The beam\'s own twist waits for the air\'s moment.</b><p>The twist of the beam enters '
        'neither the angle of attack nor the inflow. DLR\'s preset twists the tip by %.2f°, from the propeller moment and the '
        'trapeze effect of the stations\' pretwist, without the air\'s moment about the elastic axis; in the angle of attack '
        'alone it would raise the force along the shaft by %.0f per cent. It enters together with that moment.</p></div>\n'
        '<div class="vf-find note"><b>The presets\' collective now gives %.2f per cent more than the thrust of the test\'s '
        'C<sub>T</sub>/σ.</b><p>The collective of %s° gave C<sub>T</sub>/σ = %s under the small-angle theory, %.1f N for the '
        'rotor at 1.225 kg/m³; the element on the deformed beam gives %.2f N at it. The trim of forward flight will set its '
        'own collective against the test\'s trimmed loads.</p></div>' % (
            c['one_before_T'], c['one_before_run'], c['small_5'],
            c['pred_run'], c['new_along'], c['old_along'], c['pct_along'], c['new_torque'], c['old_torque'], c['pct_torque'],
            c['own_thrust'], c['own_torque'], c['run_dlr'], c['seconds_dlr'], diff_along, v51.signed(diff_torque, 4),
            c['share rigid'][0], -c['share rigid'][1], u0, v0, w0,
            c['own_T_text'], v51.signed(frame['mean'], 3), c['own_P_text'], c['own_drivers_text'], v51.sci(power_rel, 0),
            power['mean'], power['mean'] - float(c['own_P_text']), v51.sci(abs(torque_presets), 0), c['run_radii'],
            v51.sci(presets_rel, 0),
            c['tip_twist'], c['twisted_pct'],
            above, c['collective'], c['ct_sigma'], c['target_rotor'], c['own_thrust']))
    s = replace_between(s, '<p class="body">The blade element of the program loads each beam with the lift a(α − α₀) and the drag of DLR\'s fit',
                        'about the shaft against the rotor\'s 459.2 N m.</p></div>', new5)
    # what this suggests
    s = once(s, 'I am satisfied with the blade, and relieved that the hub now receives the air as the blades\' own loads predict; '
             'I am uneasy that the load turns with the cap\'s pitch, since forward flight needs the swashplate\'s pitch.</p>',
             'I am satisfied with the blade, and relieved that the cap\'s pitch now enters the angle of attack rather than '
             'turning the load, since forward flight needs the swashplate\'s pitch. I am uneasy that the steady test of that '
             'closure waits, and that the beam\'s own twist does not yet enter the angle of attack, since the test measured the '
             'blade\'s torsion and its lift depends on it.</p>')
    s = replace_between(s, '<ul class="vf-open"><li><b>The load and the cap\'s pitch.</b>', 'is 0.19 per cent high at 2.5°.</li>',
                        '<ul class="vf-open"><li><b>The twist and the air\'s moment.</b> The beam\'s own twist enters the angle '
                        'of attack together with the air\'s moment about the elastic axis, from the section\'s moment '
                        'coefficient and the offset of the quarter chord from the elastic axis.</li><li><b>A steady '
                        'swashplate.</b> Caps pitched by the push rods and not moving would compare the cap\'s pitch with the '
                        'setting\'s at the same total pitch, the test of the closure that a collective in motion cannot '
                        'give.</li><li><b>The spread between the blades.</b> The four beams\' thrust differs by %s of its '
                        'mean, since their deformations differ slightly, as they did before the change; the cause is not yet '
                        'traced.</li>' % v51.sci(spread, 1))
    s = once(s, '<li><b>Forward flight.</b> The test\'s condition, an advance ratio of 0.15, needs the blade element of '
             'forward flight, an inflow and a trim; the hub\'s loads it reads are now in place.</li>',
             '<li><b>Forward flight.</b> The test\'s condition, an advance ratio of 0.15, needs the free stream and the '
             'shaft\'s tilt in the velocity of the air, an inflow, the air\'s compressibility and a trim; the blade element '
             'now reads the velocity of each section, and the hub its loads.</li>')
    # how the numbers were computed
    s = replace_between(s, '<h4>The program and the service</h4><p class="body">The program is the one installed on %s' % OLD_INSTALLED,
                        'from the records of run 20261202-102335-a534f2.</p>',
                        '<h4>The program and the service</h4><p class="body">The program is the one installed on %s, the '
                        'build of commit %s. The service\'s runs of the two presets and of the hover of one beam reproduced '
                        'local runs of the same build and setups byte for byte in their records. The presets\' files are the '
                        'setups the service wrote for runs %s and %s, with the monitors on; <code>hart_checks.py</code> copies '
                        'the runs\' lines into <code>hart_checks.txt</code>, with the prediction of '
                        '<code>hart_kinematic_prediction.py</code> from the records of run %s and the check of '
                        '<code>hart_hub_prediction.py</code> from those of run %s. The runs of a pitched cap in motion are '
                        'local runs of the same build, recorded in <code>presets/README.md</code>.</p>' % (
                            installed, commit, c['run_dlr'], c['run_radii'], c['pred_run'], c['run_dlr']))
    return s


def build(s, describe, installed, commit, run, results_path):
    c = checks()
    readme_numbers()
    for key in ('dlr', 'radii'):
        assert c['installed_' + key] == installed, (key, c['installed_' + key])
        assert c['before_installed_' + key] == OLD_INSTALLED
    assert float(c['collective']) == float(v51.setup_values(describe, 'hart2_rotor_setup.txt')['pitch'])
    assert c['reproduce_run'] != c['run_dlr']
    share = {'rigid': '%.2f' % -c['share rigid'][1], 'reproduce': v51.sci(c['reproduce'], 1), 'reproduce_run': c['reproduce_run']}
    when = installed.replace(' EST', '').replace(' ', ' at ', 1) + ' EST'
    old_when = OLD_INSTALLED.replace(' EST', '').replace(' ', ' at ', 1) + ' EST'

    # ---- the declaration recorded in the page: the installed program's, three meanings restated ----
    m = re.search(r'(<script type="application/json" id="rotor-schema">)(.*?)(</script>)', s, re.S)
    schema = json.loads(m.group(2))
    assert schema['installed'] == OLD_INSTALLED
    old = {e['name']: e for e in schema['entries']}
    new = {e['name']: e for e in describe['entries']}
    assert list(old) == list(new)
    assert sorted(k for k in new if new[k] != old[k]) == RESTATED
    for k in RESTATED:
        assert {f for f in set(old[k]) | set(new[k]) if old[k].get(f) != new[k].get(f)} == {'meaning'}, k
    schema['entries'], schema['installed'] = describe['entries'], installed
    s = s[:m.start(2)] + blob(schema) + s[m.end(2):]
    s = once(s, 'those recorded in this page, declared by the program installed on %s, the build of commit %s' % (
        old_when, OLD_COMMIT), 'those recorded in this page, declared by the program installed on %s, the build of '
        'commit %s' % (when, commit))
    s = once(s, 'the declaration recorded in this page, of the program installed on %s;' % old_when,
             'the declaration recorded in this page, of the program installed on %s;' % when)

    # ---- the versions and the recorded runs ----
    s, rid = recorded(s, run, results_path, installed, commit)
    s = once(s, '<td>the program installed %s, the build of commit <code>%s</code></td>' % (OLD_INSTALLED, OLD_COMMIT),
             '<td>the program installed %s, the build of commit <code>%s</code></td>' % (installed, commit))
    s = once(s, 'the blade element in hover, service run <code>%s</code> of the program installed %s</td>' % (
        RECORDED_BEFORE, OLD_INSTALLED),
        'the blade element in hover, service run <code>%s</code> of the program installed %s</td>' % (rid, installed))
    s = once(s, 'three by the program of commit <code>3531cc9</code> and one by the program installed on %s;' % old_when,
             'three by the program of commit <code>3531cc9</code> and one by the program installed on %s;' % when)
    s = once(s, 'the fourth recorded run and the recorded declaration from the program installed on %s, the build of '
             'commit <code>%s</code>;' % (old_when, OLD_COMMIT),
             'the fourth recorded run and the recorded declaration from the program installed on %s, the build of '
             'commit <code>%s</code>;' % (when, commit))

    # ---- the presets, the page's evaluation of the blade element and the HART-II tab ----
    s = presets(s, describe, c)
    s = evaluator(s, share)
    s = hart_tab(s, c, installed, commit)
    for gone in (old_when, OLD_COMMIT, 'λ/r̄ + D′', 'p.lam / p.rb', 'window.rotorAero', 'hover blade element',
                 'The load turns with the cap', 'cos 2.5° times the blades\' thrust', c['before_run_dlr'] + ':'):
        assert gone not in s, gone
    assert s.count(OLD_INSTALLED) == 1 and OLD_INSTALLED in s.split('id="rotor-recorded">', 1)[1].split('</script>', 1)[0]
    return s


if __name__ == '__main__':
    live, out, describe_path, installed, commit, run, results_path = sys.argv[1:8]
    s = open(live, encoding='utf-8').read()
    assert s.startswith('<!DOCTYPE html>')
    describe = json.load(open(describe_path))
    open(out, 'w', encoding='utf-8').write(build(s, describe, installed, commit, run, results_path))
    print('wrote', out)
