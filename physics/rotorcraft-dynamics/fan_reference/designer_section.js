  // ---- the section of the blade, a browser preview: the constants of a solid section of another shape ----
  // The program's beam has the solid rectangle of each strip's chord and thickness as its section, and a run
  // receives that rectangle. The preview draws a section of another shape, from a preset or as two NURBS curves in
  // the chord's coordinates, scaled to each strip's chord and greatest thickness, and compares its constants with
  // the rectangle's: the area, the second moments, the centroid and Saint-Venant's torsion constant (section_core).
  // A run uses none of them until the program declares a section.
  const SC_LINE = y => ({ p: 1, K: [0, 0, 1, 1], x: [0, 1], y: [y, y], w: [1, 1] });
  const SC_HALF = s => ({ p: 2, K: [0, 0, 0, 0.5, 0.5, 1, 1, 1], x: [0, 0, 0.5, 1, 1], y: [0, s / 2, s / 2, s / 2, 0], w: [1, Math.SQRT1_2, 1, Math.SQRT1_2, 1] });
  const SC_NACA = __SECTION_PRESETS__;
  const SC_PRESETS = [
    { id: 'rect', name: 'Rectangle (the program\'s)', sec: { lower: SC_LINE(-0.5), upper: SC_LINE(0.5) },
      note: 'The program\'s section: a solid rectangle of the strip\'s chord and thickness, the section a run receives. Its area and second moments are in closed form, and its torsion constant here is Saint-Venant\'s series. The program takes that series to first order, (1 − 0.63 t/c) c t³/3, under the written laws, and c t³/3 under the generated laws, whose section warps as a thin strip.' },
    { id: 'ellipse', name: 'Ellipse', sec: { lower: SC_HALF(-1), upper: SC_HALF(1) },
      note: 'A solid ellipse of the strip\'s chord and thickness, each side two rational quadratic arcs of weights 1, 1/√2 and 1, so that the NURBS curves are exact. Its torsion constant has the closed form πa³b³/(a² + b²), which checks the computation.' },
    { id: 'naca0012', name: 'NACA 0012', sec: SC_NACA.naca0012,
      note: 'The symmetric NACA 0012 of Abbott and von Doenhoff, each side a cubic curve of 12 points within 5e-6 of the chord of the formula. Its thickness, 12 per cent of the chord, is stretched to the strip\'s thickness.' },
    { id: 'naca23012', name: 'NACA 23012', sec: SC_NACA.naca23012,
      note: 'NACA 23012, the base of the HART-II blade\'s airfoil, which adds a trailing-edge tab (van der Wall, DLR, 2018). Each side is a cubic curve of 16 points within 1e-4 of the chord of the formula, from the leading edge, the point of least x, slightly ahead of the mean line\'s origin. Its thickness, 12 per cent of the chord, is stretched to the strip\'s thickness.' },
  ];
  const SC_STORE = KEY + '-section';
  let scState = (() => {
    try { const v = JSON.parse(localStorage.getItem(SC_STORE) || 'null'); return v && (SC_PRESETS.some(p => p.id === v.id) || (v.id === 'custom' && v.sec && v.sec.upper && v.sec.lower)) ? v : { id: 'rect' }; } catch (e) { return { id: 'rect' }; }
  })();
  let scK = 1, scTimer = 0, scJsonDirty = false;
  const scCache = new Map();
  const scKeep = () => { try { localStorage.setItem(SC_STORE, JSON.stringify(scState)); } catch (e) { /* storage unavailable */ } };
  // the shape shown: a preset or the section read from its form in JSON, with its greatest height
  function scShape() {
    const pr = SC_PRESETS.find(p => p.id === scState.id), sec = pr ? pr.sec : scState.sec;
    if (!sec.tau) sec.tau = scTau(sec);
    return { id: pr ? pr.id : 'custom', sec, name: pr ? pr.name : 'Your section', note: pr ? pr.note : 'The section read from its form in JSON below.' };
  }
  // the constants of the section of chord 1 and greatest thickness tau, by Richardson's extrapolation from meshes of
  // 48 by 8 and 96 by 16 columns and rows: their errors fall as the square of the mesh's size
  function scUnit(sh) {
    const key = sh.id === 'custom' ? JSON.stringify([sh.sec.upper, sh.sec.lower]) : sh.id;
    if (scCache.has(key)) return scCache.get(key);
    const a = scConstants(sh.sec, 1, sh.sec.tau, 48, 8), b = scConstants(sh.sec, 1, sh.sec.tau, 96, 16), r = {};
    ['A', 'xc', 'yc', 'Ixx', 'Iyy', 'Ixy'].forEach(k => { r[k] = (4 * b[k] - a[k]) / 3; });
    scCache.set(key, r);
    return r;
  }
  // Saint-Venant's series for the torsion constant of a solid rectangle
  function scRectJ(c, t) {
    const a = Math.max(c, t), b = Math.min(c, t);
    let s = 0;
    for (let n = 1; n < 200; n += 2) s += Math.tanh(n * Math.PI * a / (2 * b)) / n ** 5;
    return a * b ** 3 / 3 * (1 - 192 / Math.PI ** 5 * (b / a) * s);
  }
  // the constants of the section of a strip of chord c and thickness t: those of the unit section scaled, x by c and
  // y by t / tau, and J, which does not scale with them, from its own two meshes
  function scStrip(sh, c, t) {
    if (sh.id === 'rect') return { A: c * t, xc: c / 2, yc: 0, Ixx: c * t ** 3 / 12, Iyy: c ** 3 * t / 12, Ixy: 0, J: scRectJ(c, t) };
    const u = scUnit(sh), q = t / sh.sec.tau, a = scConstants(sh.sec, c, t, 48, 8), b = scConstants(sh.sec, c, t, 96, 16);
    return { A: c * q * u.A, xc: c * u.xc, yc: q * u.yc, Ixx: c * q ** 3 * u.Ixx, Iyy: c ** 3 * q * u.Iyy, Ixy: c * c * q * q * u.Ixy, J: (4 * b.J - a.J) / 3 };
  }
  function scSchedule() { clearTimeout(scTimer); if (!bdActive) scTimer = setTimeout(scDraw, 150); }
  function scDraw() {
    const box = byId('bd-sec');
    if (!box) return;
    const sh = scShape(), s = setupStrips(), C = resample(s.c, BD.n), T = resample(s.h, BD.n);
    scK = Math.min(BD.n, Math.max(1, Math.round(scK)));
    box.querySelectorAll('[data-sc]').forEach(b => b.setAttribute('aria-pressed', String(b.dataset.sc === sh.id)));
    byId('bd-sec-note').textContent = sh.note;
    const range = byId('bd-sec-k');
    if (document.activeElement !== range) range.value = String(scK);
    // the section of strip scK, to scale, the rectangle dashed
    const c = C[scK - 1], t = T[scK - 1], q = t / sh.sec.tau, k0 = scStrip(sh, c, t);
    const pts = cv => Array.from({ length: 121 }, (_, i) => { const P = nbAt(cv, i / 120); return [c * P.x, q * P.y]; });
    const lo = pts(sh.sec.lower), up = pts(sh.sec.upper), ys = [...lo, ...up].map(p => Math.abs(p[1])).concat([t / 2]);
    const kx = Math.min(620 / c, 92 / Math.max(...ys)), X = x => (60 + kx * x).toFixed(1), Y = y => (118 - kx * y).toFixed(1);
    const svg = byId('bd-sec-svg');
    let g = '<line class="sc-chord" x1="' + X(-0.04 * c) + '" x2="' + X(1.04 * c) + '" y1="' + Y(0) + '" y2="' + Y(0) + '"/>';
    g += '<rect class="sc-rect" x="' + X(0) + '" y="' + Y(t / 2) + '" width="' + (kx * c).toFixed(1) + '" height="' + (kx * t).toFixed(1) + '"/>';
    g += '<path class="sc-sec" d="M' + lo.map(p => X(p[0]) + ',' + Y(p[1])).join('L') + 'L' + up.slice().reverse().map(p => X(p[0]) + ',' + Y(p[1])).join('L') + 'Z"/>';
    [sh.sec.lower, sh.sec.upper].forEach(cv => {
      g += '<polyline class="sc-poly" points="' + cv.x.map((x, i) => X(c * x) + ',' + Y(q * cv.y[i])).join(' ') + '"/>';
      g += cv.x.map((x, i) => '<rect class="sc-pt" x="' + (+X(c * x) - 2.5).toFixed(1) + '" y="' + (+Y(q * cv.y[i]) - 2.5).toFixed(1) + '" width="5" height="5"/>').join('');
    });
    const cx = +X(k0.xc), cy = +Y(k0.yc);
    g += '<path class="sc-c" d="M' + (cx - 7) + ',' + cy + 'H' + (cx + 7) + 'M' + cx + ',' + (cy - 7) + 'V' + (cy + 7) + '"/><text x="' + (cx + 9) + '" y="' + (cy - 9) + '">centroid</text>';
    g += '<line class="sc-c" x1="' + X(c / 4) + '" x2="' + X(c / 4) + '" y1="' + (+Y(0) - 5) + '" y2="' + (+Y(0) + 5) + '"/><text x="' + X(c / 4) + '" y="' + (+Y(0) + 18) + '" text-anchor="middle">c/4</text>';
    g += '<text x="' + X(0) + '" y="226" text-anchor="start">leading edge</text><text x="' + X(c) + '" y="226" text-anchor="end">trailing edge</text>';
    svg.innerHTML = g;
    const r0 = BD.root + BD.span * (scK - 1) / BD.n, angle = 0.5 * Math.atan2(2 * k0.Ixy, k0.Iyy - k0.Ixx) * 180 / Math.PI;
    let check = '';
    if (sh.id === 'ellipse') { const a = c / 2, b = t / 2, Je = Math.PI * a ** 3 * b ** 3 / (a * a + b * b); check = ' Its closed form gives J = ' + sig(Je * 1e12, 6) + ' mm⁴, the computation ' + sig(k0.J * 1e12, 6) + ' mm⁴, a difference of ' + sig(Math.abs(k0.J / Je - 1) * 100, 2) + ' per cent.'; }
    byId('bd-sec-cap').innerHTML = '<b>The section of strip ' + scK + '</b>, from r = ' + r0.toFixed(3) + ' m: chord ' + mm(c) + ' mm and thickness ' + mm(t) + ' mm, drawn to scale, with the program\'s rectangle dashed and the control points of the two curves as squares. The cross marks the centroid, ' + sig(k0.xc / c * 100, 3) + ' per cent of the chord from the leading edge' + (Math.abs(angle) > 0.005 ? ', and the principal axes lie at ' + sig(angle, 2).replace('-', '−') + '° to the chord' : '') + '.' + check;
    byId('bd-sec-at').textContent = 'strip ' + scK + ' of ' + BD.n;
    // the table: the root, the middle and the tip strips, and the strip drawn
    const rows = [...new Set([1, BD.n / 2, BD.n, scK])].sort((a, b) => a - b), ratio = (v, w) => '<span class="bd-ratio">' + (!w ? '' : Math.abs(v / w - 1) < 5e-4 ? 'equal to the rectangle\'s' : sig(v / w, 3) + ' of the rectangle\'s') + '</span>';
    byId('bd-sec-rows').innerHTML = rows.map(kk => {
      const cc = C[kk - 1], tt = T[kk - 1], v = kk === scK ? k0 : scStrip(sh, cc, tt), R = { A: cc * tt, Ixx: cc * tt ** 3 / 12, Iyy: cc ** 3 * tt / 12, J: scRectJ(cc, tt) };
      return '<tr><th scope="row">' + kk + (kk === 1 ? ', root' : kk === BD.n ? ', tip' : kk === BD.n / 2 ? ', middle' : '') + '</th><td>' + mm(cc) + ' × ' + mm(tt) + '</td><td>' + sig(v.A * 1e6, 4) + ratio(v.A, R.A) + '</td><td>' + sig(v.Ixx * 1e12, 4) + ratio(v.Ixx, R.Ixx) +
        '</td><td>' + sig(v.Iyy * 1e12, 4) + ratio(v.Iyy, R.Iyy) + '</td><td>' + sig(v.J * 1e12, 4) + ratio(v.J, R.J) + '</td><td>' + sig(v.xc / cc * 100, 3) + ' %</td></tr>';
    }).join('');
    // the mass of a beam with this section, at the Material group's density
    const rho = finite(setup.density) ? setup.density : 2500, L = BD.span / BD.n, u = scUnit(sh);
    let m = 0, mr = 0;
    C.forEach((cc, kk) => { const tt = T[kk]; m += rho * L * (sh.id === 'rect' ? cc * tt : cc * (tt / sh.sec.tau) * u.A); mr += rho * L * cc * tt; });
    byId('bd-sec-mass').textContent = 'A beam with this section, at the density of the Material group, ' + rho + ' kg/m³, has a mass of ' + sig(m, 4) + ' kg, against ' + sig(mr, 4) + ' kg with the rectangle.';
    // the torsion constant the program gives the rectangle of the strip drawn, under each of its laws
    const Jw = (1 - 0.63 * Math.min(c, t) / Math.max(c, t)) * Math.max(c, t) * Math.min(c, t) ** 3 / 3, Jg = c * t ** 3 / 3;
    byId('bd-sec-prog').textContent = 'The program\'s own torsion constant of the rectangle of strip ' + scK + ': ' + sig(Jw * 1e12, 4) + ' mm⁴ under the written laws, Saint-Venant\'s series to first order, and ' + sig(Jg * 1e12, 4) + ' mm⁴ under the generated laws, the thin strip\'s c t³/3, ' + sig((Jg / scRectJ(c, t) - 1) * 100, 2) + ' per cent above the series.';
    const ta = byId('bd-sec-json');
    if (!scJsonDirty && document.activeElement !== ta) ta.value = scJsonText(sh.sec);
  }
  // the section in its form in JSON: each curve's degree, knots, points as [x, y] in fractions of the chord, weights
  function scJsonText(sec) {
    const f = cv => '{ "degree": ' + cv.p + ',\n  "knots": ' + JSON.stringify(cv.K.map(v => +v.toFixed(9))) + ',\n  "points": [' + cv.x.map((x, i) => JSON.stringify([+x.toFixed(7), +cv.y[i].toFixed(7)])).join(',\n             ') + '],\n  "weights": ' + JSON.stringify(cv.w.map(v => +v.toFixed(7))) + ' }';
    return '{\n "upper": ' + f(sec.upper) + ',\n "lower": ' + f(sec.lower) + '\n}';
  }
  // a curve of a section read from its form in JSON, or the reason it is refused
  function scRead(o, what) {
    if (!o || typeof o !== 'object') throw new Error('the ' + what + ' curve is missing');
    const p = o.degree, P = o.points, m = Array.isArray(P) ? P.length : 0;
    if (!Number.isInteger(p) || p < 1 || p > 3) throw new Error('the ' + what + ' curve has degree 1, 2 or 3');
    if (m < p + 1 || m > 24) throw new Error('the ' + what + ' curve has ' + (p + 1) + ' to 24 points');
    if (!P.every(v => Array.isArray(v) && v.length === 2 && v.every(Number.isFinite))) throw new Error('each point of the ' + what + ' curve is [x, y], two numbers');
    const W = o.weights === undefined ? P.map(() => 1) : o.weights;
    if (!Array.isArray(W) || W.length !== m || !W.every(v => Number.isFinite(v) && v > 0)) throw new Error('the ' + what + ' curve has one weight above zero for each point');
    const K = o.knots === undefined ? nbKnots(m, p) : o.knots;
    if (!Array.isArray(K) || K.length !== m + p + 1 || !K.every(Number.isFinite)) throw new Error('the ' + what + ' curve has m + p + 1 = ' + (m + p + 1) + ' knots');
    for (let i = 1; i < K.length; i++) if (K[i] < K[i - 1]) throw new Error('the knots of the ' + what + ' curve do not decrease');
    const k0 = K[0], k1 = K[K.length - 1];
    if (!(k1 > k0)) throw new Error('the knots of the ' + what + ' curve span an interval');
    for (let i = 0; i <= p; i++) if (K[i] !== k0 || K[K.length - 1 - i] !== k1) throw new Error('the knots of the ' + what + ' curve are clamped: the first ' + (p + 1) + ' equal, and the last ' + (p + 1));
    const Kn = K.map(v => (v - k0) / (k1 - k0));
    for (let i = p + 1; i < m; i++) if (!(Kn[i] > 0 && Kn[i] < 1)) throw new Error('each inner knot of the ' + what + ' curve lies strictly inside the knots\' interval');
    for (let i = p + 1; i < m; i++) { let r = 1; while (i + r < m && Kn[i + r] === Kn[i]) r++; if (r > p) throw new Error('an inner knot of the ' + what + ' curve repeats at most ' + p + ' times'); }
    if (P[0][0] !== 0 || P[m - 1][0] !== 1) throw new Error('the first point of the ' + what + ' curve lies at x = 0, the leading edge, and the last at x = 1, the trailing edge');
    for (let i = 1; i < m; i++) if (P[i][0] < P[i - 1][0]) throw new Error('the x of the ' + what + ' curve\'s points do not decrease, so that the curve is a function along the chord');
    return { p, K: Kn, x: P.map(v => v[0]), y: P.map(v => v[1]), w: W.slice() };
  }
  // a section pasted in its form in JSON: the upper curve at or above the lower along the whole chord
  function scImport() {
    const ta = byId('bd-sec-json'), note = byId('bd-sec-json-note');
    let sec;
    try {
      const o = JSON.parse(ta.value);
      sec = { upper: scRead(o && o.upper, 'upper'), lower: scRead(o && o.lower, 'lower') };
      let most = 0;
      for (let j = 0; j <= 400; j++) {
        const x = j / 400, h = scAt(sec.upper, x) - scAt(sec.lower, x);
        if (h < -1e-9) throw new Error('the upper curve lies at or above the lower along the whole chord, and at x = ' + x.toFixed(4) + ' it lies below');
        most = Math.max(most, h);
      }
      if (!(most > 0)) throw new Error('the two curves enclose a region');
    } catch (e) {
      ta.setAttribute('aria-invalid', 'true');
      note.textContent = 'Not used: ' + (e instanceof SyntaxError ? 'the text is not JSON (' + e.message + ')' : e.message) + '.';
      return;
    }
    ta.removeAttribute('aria-invalid');
    scState = { id: 'custom', sec };
    scKeep();
    scJsonDirty = false;
    note.textContent = 'Used: the section is drawn from these curves.';
    scDraw();
  }
  // the events of the preview, attached with the designer's
  function scMount() {
    const box = byId('bd-sec');
    if (!box) return;
    box.addEventListener('click', ev => {
      const t = ev.target.closest('button');
      if (!t || !box.contains(t)) return;
      if (t.dataset.sc) { scState = { id: t.dataset.sc }; scKeep(); scJsonDirty = false; byId('bd-sec-json').removeAttribute('aria-invalid'); byId('bd-sec-json-note').textContent = ''; scDraw(); }
      else if (t.hasAttribute('data-sc-json')) scImport();
      else if (t.hasAttribute('data-sc-json-reset')) { scJsonDirty = false; byId('bd-sec-json').removeAttribute('aria-invalid'); byId('bd-sec-json-note').textContent = ''; scDraw(); }
    });
    byId('bd-sec-k').addEventListener('input', ev => { scK = Number(ev.target.value); scDraw(); });
    byId('bd-sec-json').addEventListener('input', () => { scJsonDirty = true; });
  }
  // the markup of the preview, inside the designer
  function scRow() {
    return '<div class="bd-sec" id="bd-sec" role="group" aria-labelledby="bd-sec-title">' +
      '<div class="bd-ledger-h"><b id="bd-sec-title">The section</b> <span class="bd-badge">browser preview</span></div>' +
      '<p class="bd-small">The program\'s section is the solid rectangle of each strip\'s chord and thickness, and a run receives that rectangle. Here a solid section of another shape can be drawn, from a preset or as two NURBS curves along the chord, its greatest thickness the strip\'s thickness, and its constants compared with the rectangle\'s, strip by strip: the area, the second moments in flap and lag, the centroid, and Saint-Venant\'s torsion constant J, from the warping of the section on linear triangles. A run uses none of them until the program declares a section.</p>' +
      '<div class="bd-chips" role="group" aria-label="Section shapes">' + SC_PRESETS.map(p => '<button type="button" data-sc="' + p.id + '" aria-pressed="false">' + esc(p.name) + '</button>').join('') + '</div>' +
      '<p class="bd-note" id="bd-sec-note"></p>' +
      '<figure class="sch bd-fig"><div class="frame"><svg id="bd-sec-svg" viewBox="0 0 720 236" role="img" aria-label="The section of the chosen strip to scale, the program\'s rectangle dashed, the centroid and the quarter chord marked"></svg></div><figcaption id="bd-sec-cap"></figcaption></figure>' +
      '<div class="bd-tools"><label for="bd-sec-k">Strip</label><input type="range" id="bd-sec-k" min="1" max="' + BD.n + '" step="1" value="1"><span class="bd-readout" id="bd-sec-at"></span></div>' +
      '<div class="scroll"><table class="bd-sec-t"><thead><tr><th scope="col">strip</th><th scope="col">chord × thickness, mm</th><th scope="col">area, mm²</th><th scope="col">I in flap, mm⁴</th><th scope="col">I in lag, mm⁴</th><th scope="col">J, mm⁴</th><th scope="col">centroid, of the chord</th></tr></thead><tbody id="bd-sec-rows"></tbody></table></div>' +
      '<p class="bd-small" id="bd-sec-prog"></p>' +
      '<p class="bd-small" id="bd-sec-mass"></p>' +
      '<details class="bd-table bd-nurbs"><summary>The section as NURBS</summary><p class="bd-small">The two curves in their form in JSON: each curve\'s degree, 1 to 3, its clamped knots, its points as [x, y] in fractions of the chord, x from 0 at the leading edge to 1 at the trailing edge and not decreasing, and the weight of each point. Paste a section of the same form and use it.</p>' +
      '<textarea id="bd-sec-json" rows="12" spellcheck="false" aria-label="The section as NURBS, in JSON" aria-describedby="bd-sec-json-note"></textarea>' +
      '<div class="bd-save"><button type="button" data-sc-json>Use this section</button><button type="button" data-sc-json-reset>Show the current section</button></div><p class="bd-small" id="bd-sec-json-note" aria-live="polite"></p></details>' +
      '<p class="bd-small">For a run to receive such a section, the program needs it as an entry and, from it, for each strip: the axial stiffness EA, the bending stiffnesses EI in flap and in lag with their product, the torsion stiffness GJ with the warping, the mass and the inertia per length, and the places of the centroid and the shear centre on the chord. Under the generated laws the program would integrate them over the section itself, as it integrates over the rectangle now. That is a change of the program, not yet made.</p>' +
    '</div>';
  }
