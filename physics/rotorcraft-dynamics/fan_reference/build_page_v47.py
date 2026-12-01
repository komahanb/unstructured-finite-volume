"""Page v47 of the rotorcraft page (artifact 66hxo7cbsbL6m3eXBFrhYY), from the live page of v46: the blade designer
of Set up draws the chord and the thickness as NURBS curves.

- Each curve has m control points (3 to 12) of degree 1, 2 or 3 on clamped knots, each point a radius and a value
  with a weight. A point moves up and down (its value), along the span (its radius, the ends fixed at the root and
  the tip), and its weight pulls the curve toward it. The strips change by the change of the curve's mean over each
  strip, the rule of v46 for a point moved up or down, which a NURBS curve generalizes.
- The core (designer_nurbs_core.js beside this script) reproduces the B-spline of v46 when every weight is 1 and
  every point at its Greville abscissa, to 1e-14 (check_nurbs_core.js beside this script).
- The curves are stored in this browser with the signature of the strips they shaped, retained when the strips
  change elsewhere (their values fitted again, their places and weights unchanged), saved with a blade, and shown and read in
  their form in JSON, so that a NURBS planform from a CAD model can be pasted in.

    python3 -I build_page_v47.py <live page> <out page>
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))


def once(s, old, new):
    assert s.count(old) == 1, 'expected once: %r (%d)' % (old[:90], s.count(old))
    return s.replace(old, new)


def between(s, start, end, new):
    """The text from start up to end (not included) replaced by new."""
    assert s.count(start) == 1, 'start not once: %r (%d)' % (start[:90], s.count(start))
    a = s.index(start)
    b = s.index(end, a)
    assert s.count(end) >= 1 and b > a
    return s[:a] + new + s[b:]


CSS_AFTER = '.bd-fig .bd-handle.active { fill: var(--c3); }\n'
CSS = """.bd-fig .bd-hit.bd-free { cursor: move; }
.bd-fig .bd-w { font-family: var(--mono); font-size: 11px; fill: var(--ink-2); pointer-events: none; }
.bd-tools .bd-seg { display: inline-flex; }
.bd-tools .bd-seg button { border-radius: 0; margin-left: -1px; padding-left: 10px; padding-right: 10px; }
.bd-tools .bd-seg button:first-child { border-radius: 999px 0 0 999px; margin-left: 0; }
.bd-tools .bd-seg button:last-child { border-radius: 0 999px 999px 0; }
.bd-tools .bd-seg button[aria-pressed="true"] { color: var(--surface); background: var(--accent); border-color: var(--accent); }
.bd-tools input { font: inherit; font-size: 13px; width: 5.2rem; color: var(--ink); background: var(--surface); border: 1px solid var(--rule); border-radius: 6px; padding: 2px 6px; }
.bd-tools input:disabled { opacity: 0.5; }
.bd-tools input:focus-visible { outline: 2px solid var(--motion); outline-offset: 1px; }
.bd-nurbs textarea { display: block; width: 100%; box-sizing: border-box; font-family: var(--mono); font-size: 12px; line-height: 1.45; color: var(--ink); background: var(--surface); border: 1px solid var(--rule); border-radius: 6px; padding: 6px 8px; margin: 6px 0; resize: vertical; }
.bd-nurbs textarea[aria-invalid="true"] { border-color: var(--bad); }
.bd-nurbs .bd-save { margin-bottom: 4px; }
"""

HEADER = """  // alone. The designer writes those strips, 32 of them. Its control points are this page's handle on the strips:
  // each of the chord and the thickness is a NURBS curve of the span fraction (designer_nurbs_core.js), m points of
  // degree 1 to 3 on clamped knots, each point a place along the span, a value and a weight. The first point lies at
  // the root and the last at the tip, and the places increase, so that the curve is a function of the span. Moving a
  // point, or changing its weight, adds the change of the curve's mean over each strip to the strips, and the strips
  // are what is sent. When the strips change elsewhere, the values of the points are fitted to them by least
  // squares, their places and weights unchanged, so that the exact strips of a preset stay as they are until a
  // point is moved.
"""

STATE = """  let bdM = (() => { try { const v = +localStorage.getItem(KEY + '-blade-points'); return v >= 3 && v <= 12 ? v : 6; } catch (e) { return 6; } })();
  let bdP = (() => { try { const v = +localStorage.getItem(KEY + '-blade-degree'); return v >= 1 && v <= 3 ? v : 2; } catch (e) { return 2; } })();
  let bdCp = null, bdSig = '', bdScale = null, bdActive = null, bdMsg = '', bdShown = '', bdFocus = null, bdJsonDirty = false;
  const bdSignature = () => JSON.stringify([setup.strips, entryOf('chord') ? setup.chord : null, setup.thickness]);
  const BD_CURVES = KEY + '-blade-curves', BD_GAP = 0.01;
  // the degree of the curves: the chosen degree, at most one below the count of points
  const bdDeg = () => Math.min(bdP, bdM - 1);
  const bdFits = cv => !!cv && cv.p === bdDeg() && Array.isArray(cv.x) && Array.isArray(cv.y) && Array.isArray(cv.w) && Array.isArray(cv.K) &&
    cv.x.length === bdM && cv.y.length === bdM && cv.w.length === bdM && cv.K.length === bdM + cv.p + 1;
  // the curves stored with the signature of the strips they shaped, so that a reload finds them as they were
  function bdKeepCurves() { try { localStorage.setItem(BD_CURVES, JSON.stringify({ sig: bdSig, c: bdCp.c, h: bdCp.h })); } catch (e) { /* storage unavailable */ } }
  // new curves: each point at its Greville abscissa with weight 1, fitted to the strips
  function bdReset() {
    const s = setupStrips();
    bdCp = { c: nbUniform(bdM, bdDeg(), resample(s.c, BD.n)), h: nbUniform(bdM, bdDeg(), resample(s.h, BD.n)) };
    bdSig = bdSignature();
    bdKeepCurves();
    return bdCp;
  }
  // the curves: those of the last change while the strips are still theirs; when the strips changed elsewhere, the
  // same points at the same places with the same weights, their values fitted to the strips; otherwise new curves
  function bdPoints() {
    if (!bdCp) {
      try { const v = JSON.parse(localStorage.getItem(BD_CURVES) || 'null'); if (v && bdFits(v.c) && bdFits(v.h)) { bdCp = { c: v.c, h: v.h }; bdSig = v.sig; } } catch (e) { bdCp = null; }
    }
    if (!bdCp || !bdFits(bdCp.c) || !bdFits(bdCp.h)) return bdReset();
    const sig = bdSignature();
    if (bdSig !== sig) {
      const s = setupStrips();
      bdCp.c.y = nbFit(bdCp.c, resample(s.c, BD.n));
      bdCp.h.y = nbFit(bdCp.h, resample(s.h, BD.n));
      bdSig = sig;
      bdKeepCurves();
    }
    return bdCp;
  }
  // a blade's saved or pasted curves, when both are curves of the same 3 to 12 points and degree 1 to 3, else new
  // curves
  function bdUseCurves(cs) {
    const isCurve = cv => !!cv && Number.isInteger(cv.p) && cv.p >= 1 && cv.p <= 3 && Array.isArray(cv.x) && cv.x.length >= 3 && cv.x.length <= 12 &&
      cv.p <= cv.x.length - 1 && Array.isArray(cv.K) && cv.K.length === cv.x.length + cv.p + 1 && Array.isArray(cv.y) && cv.y.length === cv.x.length &&
      Array.isArray(cv.w) && cv.w.length === cv.x.length && cv.w.every(v => finite(v) && v > 0) && cv.x.every(finite) && cv.y.every(finite);
    if (cs && isCurve(cs.c) && isCurve(cs.h) && cs.c.x.length === cs.h.x.length && cs.c.p === cs.h.p) {
      bdM = cs.c.x.length; bdP = cs.c.p;
      try { localStorage.setItem(KEY + '-blade-points', String(bdM)); localStorage.setItem(KEY + '-blade-degree', String(bdP)); } catch (e) { /* storage unavailable */ }
      bdCp = clone({ c: cs.c, h: cs.h });
      bdSig = bdSignature();
      bdKeepCurves();
    } else bdReset();
    bdJsonDirty = false;
  }
"""

SHIFT = """  // a point of a curve moved, or its weight changed: the strips change by the change of the curve's mean over each
  // strip, so that a strip typed in the table keeps its difference from the curve. The ends stay at the root and the
  // tip, and an inner point stays a hundredth of the span from its neighbours
  function bdShift(which, i, to) {
    const cp = bdPoints(), cv = cp[which], m = cv.x.length, s = setupStrips(), lo = which === 'c' ? 0.02 : 0.002, hi = which === 'c' ? 0.5 : 0.08;
    const before = nbMeans(cv, BD.n);
    if (to.y !== undefined && finite(to.y)) cv.y[i] = Math.min(hi, Math.max(lo, to.y));
    if (to.x !== undefined && finite(to.x) && i > 0 && i < m - 1 && cv.x[i + 1] - cv.x[i - 1] > 2 * BD_GAP) cv.x[i] = Math.min(cv.x[i + 1] - BD_GAP, Math.max(cv.x[i - 1] + BD_GAP, to.x));
    if (to.w !== undefined && finite(to.w)) cv.w[i] = Math.min(10, Math.max(0.1, to.w));
    const after = nbMeans(cv, BD.n), c = resample(s.c, BD.n), h = resample(s.h, BD.n), target = which === 'c' ? c : h;
    for (let k = 0; k < BD.n; k++) target[k] = Math.max(lo / 4, target[k] + after[k] - before[k]);
    const moved = bdWrite(c, h);
    bdSig = bdSignature();
    bdKeepCurves();
    bdShown = 'drawn';
    if (moved.length) bdMsg = 'For the strips to reach a beam: ' + moved.join('; ') + '.' + bdWhy(moved);
    bdCommit();
  }
"""

IMPORT = """  // the curves in their form in JSON, a point a line
  function bdJsonText(cp) {
    const f = cv => { const o = nbForm(cv, BD.root, BD.span); return '{\\n  "knots": ' + JSON.stringify(o.knots) + ',\\n  "points": [' + o.points.map(q => JSON.stringify(q)).join(',\\n             ') + '],\\n  "weights": ' + JSON.stringify(o.weights) + '\\n }'; };
    return '{\\n "degree": ' + cp.c.p + ',\\n "chord": ' + f(cp.c) + ',\\n "thickness": ' + f(cp.h) + '\\n}';
  }
  // curves pasted in their form in JSON: the strips become their means, as a preset's strips replace the blade's
  function bdImport() {
    const ta = byId('bd-json'), note = byId('bd-json-note');
    let cs;
    try {
      if (!entryOf('chord')) throw new Error(BD_WAIT);
      const o = JSON.parse(ta.value), p = o && o.degree;
      if (!Number.isInteger(p) || p < 1 || p > 3) throw new Error('the degree is 1, 2 or 3');
      cs = { c: nbRead(o.chord, p, 'chord', BD.root, BD.tip, 0.02, 0.5), h: nbRead(o.thickness, p, 'thickness', BD.root, BD.tip, 0.002, 0.08) };
      if (cs.c.x.length !== cs.h.x.length) throw new Error('the two curves have the same count of points');
    } catch (e) {
      ta.setAttribute('aria-invalid', 'true');
      note.textContent = 'Not used: ' + (e instanceof SyntaxError ? 'the text is not JSON (' + e.message + ')' : e.message) + '.';
      return;
    }
    ta.removeAttribute('aria-invalid');
    const before = clone(setup), moved = bdWrite(nbMeans(cs.c, BD.n), nbMeans(cs.h, BD.n), before);
    bdFocus = null;
    bdUseCurves(cs);
    bdShown = 'drawn';
    note.textContent = 'Used: the strips are the means of these curves.';
    bdMsg = 'The NURBS curves of degree ' + cs.c.p + ' with ' + cs.c.x.length + ' points are applied: the strips are their means' + (moved.length ? '; ' + moved.join('; ') : '') + '.' + bdWhy(moved);
    bdCommit();
  }
"""

HANDLES = """  function bdHandles(holder, which, cv, xs, ys, label) {
    const m = cv.y.length;
    if (holder.children.length !== 3 * m) {
      holder.innerHTML = cv.y.map((v, i) => '<circle class="bd-hit" r="15" tabindex="0" role="slider" data-i="' + i + '"/><circle class="bd-handle" r="6"/><text class="bd-w"></text>').join('');
    }
    cv.y.forEach((v, i) => {
      const hit = holder.children[3 * i], dot = holder.children[3 * i + 1], wt = holder.children[3 * i + 2], x = xs[i].toFixed(1), y = ys[i].toFixed(1);
      const end = i === 0 || i === m - 1, w = cv.w[i], r = BD.root + cv.x[i] * BD.span;
      [hit, dot].forEach(el => { el.setAttribute('cx', x); el.setAttribute('cy', y); });
      dot.classList.toggle('active', !!bdActive && bdActive.which === which && bdActive.i === i);
      hit.classList.toggle('bd-free', !end);
      wt.setAttribute('x', (xs[i] + 9).toFixed(1));
      wt.setAttribute('y', (ys[i] - 9).toFixed(1));
      wt.textContent = Math.abs(w - 1) > 1e-9 ? 'w ' + sig(w, 3) : '';
      hit.setAttribute('aria-label', label + ', control point ' + (i + 1) + ' of ' + m + (i === 0 ? ', at the root' : i === m - 1 ? ', at the tip' : ''));
      hit.setAttribute('aria-valuenow', mm(v));
      hit.setAttribute('aria-valuetext', mm(v) + ' mm at r = ' + r.toFixed(3) + ' m, weight ' + sig(w, 3));
    });
  }
"""

READOUT = """  function bdReadout(which, i) {
    const cv = bdPoints()[which];
    if (!cv || i >= cv.x.length) return;
    byId('bd-readout').textContent = (which === 'c' ? 'chord' : 'thickness') + ' point ' + (i + 1) + ' of ' + cv.x.length + ' at r = ' + (BD.root + cv.x[i] * BD.span).toFixed(3) + ' m: ' + mm(cv.y[i]) + ' mm, weight ' + sig(cv.w[i], 3);
    const wIn = byId('bd-weight');
    if (wIn && document.activeElement !== wIn) { wIn.disabled = false; wIn.value = String(+cv.w[i].toFixed(4)); }
  }
"""

DRAG_HELP = ('Drag a control point, or focus it: the up and down arrows change its value, the left and right arrows move it '
             'along the span, and Page Up and Page Down change its weight.')


def build(s):
    s = once(s, CSS_AFTER, CSS_AFTER + CSS)
    s = once(s, '  // the hover blade element of the program on the undeformed beam',
             open(os.path.join(HERE, 'designer_nurbs_core.js'), encoding='utf-8').read() + '  // the hover blade element of the program on the undeformed beam')
    s = between(s, "  // alone. The designer writes those strips, 32 of them.", "  const BD = { root:", HEADER)
    s = between(s, "  let bdM = (() =>", "  // the strips written into the setup, with what a beam needs", STATE)
    s = between(s, "  // a point moved to value: its function, averaged over each strip, added to the strips", "  // a preset or a saved blade, its strips and its twist", SHIFT)
    s = once(s, "    bdCp = null;\n    bdShown = d.id ? 'preset:' + d.id : 'saved:' + d.name;",
             "    bdUseCurves(d.id ? null : d.curves);\n    bdShown = d.id ? 'preset:' + d.id : 'saved:' + d.name;")
    s = once(s, "twist: finite(setup.twist) ? setup.twist : -8, saved: new Date().toISOString().slice(0, 10) });",
             "twist: finite(setup.twist) ? setup.twist : -8, saved: new Date().toISOString().slice(0, 10), curves: clone(bdPoints()) });")
    s = once(s, "  // which blades receive the strips, in words: the program's rule for each model and each kind of laws",
             IMPORT + "  // which blades receive the strips, in words: the program's rule for each model and each kind of laws")

    # the words and the controls of the designer
    s = once(s, "'<p class=\"bd-lead\">Start from a preset, or drag a control point to shape the blade. The program reads a beam\\'s chord and thickness strip by strip, over 32 equal strips from the root at 0.44 m to the tip at 2.0 m; the curve of the control points sets those strips, and the strips are what the run receives. A blade saved here stays in this browser, beside the presets.</p>'",
             "'<p class=\"bd-lead\">Start from a preset, or shape the blade by its control points. The program reads a beam\\'s chord and thickness strip by strip, over 32 equal strips from the root at 0.44 m to the tip at 2.0 m. Each of the two is drawn here as a NURBS curve: drag a point up or down to change its value, along the span to move it, and raise its weight to pull the curve toward it. The strips follow the curve, and the strips are what the run receives. A blade saved here stays in this browser with its curves, beside the presets.</p>'")
    assert s.count('Drag a control point up or down, or focus it and press the arrow keys.') == 2
    s = s.replace('Drag a control point up or down, or focus it and press the arrow keys.', DRAG_HELP)
    s = once(s, "Moving a point adds its B-spline, averaged over each strip, to the strips.</figcaption>",
             "Moving a point, or changing its weight, adds the change of the curve\\'s mean over each strip to the strips; a weight other than 1 is printed beside its point, and with Shift pressed while dragging, a point moves up and down alone.</figcaption>")
    s = once(s, "<b id=\"bd-m\"></b><button type=\"button\" data-bd-m=\"1\" aria-label=\"more control points\">+</button><span class=\"bd-readout\" id=\"bd-readout\" aria-live=\"polite\"></span></div>'",
             "<b id=\"bd-m\"></b><button type=\"button\" data-bd-m=\"1\" aria-label=\"more control points\">+</button>' +\n"
             "        '<span>Degree</span><span class=\"bd-seg\" role=\"group\" aria-label=\"the degree of the curves\">' + [1, 2, 3].map(p => '<button type=\"button\" data-bd-p=\"' + p + '\" aria-pressed=\"false\">' + p + '</button>').join('') + '</span>' +\n"
             "        '<label for=\"bd-weight\">Weight</label><input type=\"number\" id=\"bd-weight\" step=\"0.1\" min=\"0.1\" max=\"10\" disabled aria-describedby=\"bd-readout\">' +\n"
             "        '<span class=\"bd-readout\" id=\"bd-readout\" aria-live=\"polite\"></span></div>'")
    s = once(s, "'<details class=\"bd-table\"><summary>The strips sent, root to tip</summary><div class=\"scroll\" id=\"bd-strips\"></div></details>' +",
             "'<details class=\"bd-table\"><summary>The strips sent, root to tip</summary><div class=\"scroll\" id=\"bd-strips\"></div></details>' +\n"
             "      '<details class=\"bd-table bd-nurbs\"><summary>The curves as NURBS</summary><p class=\"bd-small\">Each curve in its form in JSON: its degree, its clamped knots, its control points as the radius r and the value, both in m, and the weight of each point. Copy it to keep the curves, or paste curves of the same form, from a CAD model for example, and use them: the strips become their means. The two curves share a degree, 1 to 3, and a count of points, 3 to 12; the first point of each lies at the root, ' + BD.root + ' m, and the last at the tip, ' + BD.tip + ' m.</p>' +\n"
             "      '<textarea id=\"bd-json\" rows=\"14\" spellcheck=\"false\" aria-label=\"The curves as NURBS, in JSON\" aria-describedby=\"bd-json-note\"></textarea>' +\n"
             "      '<div class=\"bd-save\"><button type=\"button\" data-bd-json>Use these curves</button><button type=\"button\" data-bd-json-reset>Show the current curves</button></div><p class=\"bd-small\" id=\"bd-json-note\" aria-live=\"polite\"></p></details>' +")

    # the drawing
    s = once(s, "const cmax = Math.max(0.24, 1.12 * Math.max(...s.c, ...cp.c)), hmax = Math.max(0.03, 1.15 * Math.max(...s.h, ...cp.h));",
             "const cmax = Math.max(0.24, 1.12 * Math.max(...s.c, ...cp.c.y)), hmax = Math.max(0.03, 1.15 * Math.max(...s.h, ...cp.h.y));")
    s = between(s, "  function bdHandles(holder, which, cp, xs, ys, label) {", "  function bdDraw() {", HANDLES)
    s = once(s, "const s = setupStrips(), cp = bdPoints(), sc = bdScales(s, cp), hasChord = !!entryOf('chord'), gx = bsGreville(bdM);\n    const xs = gx.map(u => bdX(BD.root + u * BD.span)), L = (BDR - BDL) / s.n, X = k => (BDL + L * k).toFixed(1);",
             "const s = setupStrips(), cp = bdPoints(), sc = bdScales(s, cp), hasChord = !!entryOf('chord');\n    const xsOf = cv => cv.x.map(f => bdX(BD.root + f * BD.span)), xc = xsOf(cp.c), xh = xsOf(cp.h), L = (BDR - BDL) / s.n, X = k => (BDL + L * k).toFixed(1);")
    s = once(s, "const sample = cpv => Array.from({ length: 161 }, (_, i) => [BDL + (BDR - BDL) * i / 160, bsValue(cpv, i / 160)]);",
             "const sample = cv => Array.from({ length: 161 }, (_, i) => { const P = nbAt(cv, i / 160); return [bdX(BD.root + P.x * BD.span), P.y]; });")
    s = once(s, "hasChord ? cp.c.map((v, i) => xs[i].toFixed(1) + ',' + yc(v).toFixed(1)).join(' ') : ''",
             "hasChord ? cp.c.y.map((v, i) => xc[i].toFixed(1) + ',' + yc(v).toFixed(1)).join(' ') : ''")
    s = once(s, "if (hasChord) bdHandles(hc, 'c', cp.c, xs, cp.c.map(yc), 'chord');", "if (hasChord) bdHandles(hc, 'c', cp.c, xc, cp.c.y.map(yc), 'chord');")
    s = once(s, "cp.h.map((v, i) => xs[i].toFixed(1) + ',' + yh(v).toFixed(1)).join(' ')", "cp.h.y.map((v, i) => xh[i].toFixed(1) + ',' + yh(v).toFixed(1)).join(' ')")
    s = once(s, "bdHandles(svgH.querySelector('.bd-handles'), 'h', cp.h, xs, cp.h.map(yh), 'thickness');",
             "bdHandles(svgH.querySelector('.bd-handles'), 'h', cp.h, xh, cp.h.y.map(yh), 'thickness');")
    s = once(s, "    root.querySelector('[data-bd-m=\"1\"]').disabled = bdM >= 12;\n",
             "    root.querySelector('[data-bd-m=\"1\"]').disabled = bdM >= 12;\n"
             "    root.querySelectorAll('[data-bd-p]').forEach(b => { const p = +b.dataset.bdP; b.setAttribute('aria-pressed', String(p === bdDeg())); b.disabled = p > bdM - 1; });\n"
             "    const wIn = byId('bd-weight'), fcv = bdFocus && cp[bdFocus.which] && bdFocus.i < cp[bdFocus.which].x.length ? cp[bdFocus.which] : null;\n"
             "    wIn.disabled = !fcv;\n"
             "    if (!fcv) wIn.value = ''; else if (document.activeElement !== wIn) wIn.value = String(+fcv.w[bdFocus.i].toFixed(4));\n"
             "    const ta = byId('bd-json');\n"
             "    if (ta && !bdJsonDirty && document.activeElement !== ta) ta.value = bdJsonText(cp);\n")
    s = between(s, "  function bdReadout(which, i) {", "  // the events of the designer, attached once each time build() draws it", READOUT)

    # the events
    s = once(s, "      else if (t.dataset.bdM) {\n        bdM = Math.min(12, Math.max(3, bdM + +t.dataset.bdM));\n        try { localStorage.setItem(KEY + '-blade-points', String(bdM)); } catch (e) { /* storage unavailable */ }\n        bdCp = null; bdFocus = null;\n        bdDraw();\n      }\n",
             "      else if (t.dataset.bdM) {\n        bdM = Math.min(12, Math.max(3, bdM + +t.dataset.bdM));\n        try { localStorage.setItem(KEY + '-blade-points', String(bdM)); } catch (e) { /* storage unavailable */ }\n        bdFocus = null; bdJsonDirty = false;\n        bdReset();\n"
             "        bdMsg = 'The curves are fitted again to the strips with ' + bdM + ' points of degree ' + bdDeg() + ', each at its Greville abscissa with weight 1.';\n        bdDraw();\n      }\n"
             "      else if (t.dataset.bdP) {\n        bdP = +t.dataset.bdP;\n        try { localStorage.setItem(KEY + '-blade-degree', String(bdP)); } catch (e) { /* storage unavailable */ }\n        bdFocus = null; bdJsonDirty = false;\n        bdReset();\n"
             "        bdMsg = 'The curves are fitted again to the strips with degree ' + bdDeg() + ', each point at its Greville abscissa with weight 1.';\n        bdDraw();\n      }\n"
             "      else if (t.hasAttribute('data-bd-json')) bdImport();\n"
             "      else if (t.hasAttribute('data-bd-json-reset')) { bdJsonDirty = false; byId('bd-json').removeAttribute('aria-invalid'); byId('bd-json-note').textContent = ''; bdDraw(); }\n")
    s = once(s, "    byId('bd-name').addEventListener('keydown', ev => { if (ev.key === 'Enter') { ev.preventDefault(); bdSave(); } });\n",
             "    byId('bd-name').addEventListener('keydown', ev => { if (ev.key === 'Enter') { ev.preventDefault(); bdSave(); } });\n"
             "    byId('bd-json').addEventListener('input', () => { bdJsonDirty = true; });\n"
             "    byId('bd-weight').addEventListener('input', ev => {\n"
             "      const v = Number(ev.target.value);\n"
             "      if (!bdFocus || !(finite(v) && v > 0)) return;\n"
             "      bdShift(bdFocus.which, bdFocus.i, { w: v });\n"
             "      bdReadout(bdFocus.which, bdFocus.i);\n"
             "    });\n")
    s = once(s, "      const moved = bdWrite(c, h);\n      bdCp = null; bdShown = 'drawn';\n", "      const moved = bdWrite(c, h);\n      bdShown = 'drawn';\n")
    s = once(s, "        return which === 'c' ? 2 * (BDC.y0 - y) / sc.kc : (BDH.base - y) / sc.kh;\n      };\n",
             "        return which === 'c' ? 2 * (BDC.y0 - y) / sc.kc : (BDH.base - y) / sc.kh;\n      };\n"
             "      // the span fraction under the pointer\n"
             "      const fracAt = ev => {\n"
             "        const m = svg.getScreenCTM();\n"
             "        if (!m) return undefined;\n"
             "        return (new DOMPoint(ev.clientX, ev.clientY).matrixTransform(m.inverse()).x - BDL) / (BDR - BDL);\n"
             "      };\n")
    s = once(s, "        bdActive = { which, i: +hit.dataset.i, id: ev.pointerId };\n",
             "        // the offset of the pointer from the point, so that the point does not jump to the pointer\n"
             "        const cv0 = bdPoints()[which], i0 = +hit.dataset.i, v0 = valueAt(ev), f0 = fracAt(ev);\n"
             "        bdActive = { which, i: i0, id: ev.pointerId, dy: v0 === null ? 0 : v0 - cv0.y[i0], dx: f0 === undefined ? 0 : f0 - cv0.x[i0] };\n")
    s = once(s, "        bdMove(which, bdActive.i, v);\n",
             "        const f = fracAt(ev);\n"
             "        bdShift(which, bdActive.i, ev.shiftKey || f === undefined ? { y: v - bdActive.dy } : { y: v - bdActive.dy, x: f - bdActive.dx });\n")
    s = once(s, "        const step = { ArrowUp: 1, ArrowRight: 1, ArrowDown: -1, ArrowLeft: -1 }[ev.key];\n        if (!step) return;\n        ev.preventDefault();\n        const i = +hit.dataset.i, d = (which === 'c' ? 0.001 : 0.0005) * (ev.shiftKey ? 5 : 1);\n        bdMove(which, i, bdPoints()[which][i] + step * d);\n",
             "        const i = +hit.dataset.i, cv = bdPoints()[which], big = ev.shiftKey ? 5 : 1, dy = (which === 'c' ? 0.001 : 0.0005) * big;\n"
             "        const act = { ArrowUp: { y: cv.y[i] + dy }, ArrowDown: { y: cv.y[i] - dy }, ArrowRight: { x: cv.x[i] + 0.005 * big }, ArrowLeft: { x: cv.x[i] - 0.005 * big },\n"
             "          PageUp: { w: cv.w[i] * 1.25 }, PageDown: { w: cv.w[i] / 1.25 } }[ev.key];\n"
             "        if (!act) return;\n"
             "        ev.preventDefault();\n"
             "        bdShift(which, i, act);\n")

    # the B-spline helpers of v46, which the NURBS core replaces and against which check_nurbs_core.js compares it
    a = s.index("  // the clamped B-spline of m points on [0, 1], of degree min(2, m - 1)")
    b = s.index("  // ---- NURBS: the curve of the designer ----")
    assert a < b and 'function bsFit' in s[a:b] and 'function bsKnots' in s[a:b]
    s = s[:a] + s[b:]
    for name in ['bsKnots(', 'bsBasis(', 'bsGreville(', 'bsValue(', 'bsMeans(', 'bsFit(', 'bsCache', 'bdMove(']:
        assert name not in s, name
    return s


if __name__ == '__main__':
    live, out = sys.argv[1:3]
    s = open(live, encoding='utf-8').read()
    assert s.startswith('<!DOCTYPE html>')
    open(out, 'w', encoding='utf-8').write(build(s))
    print('wrote', out)
