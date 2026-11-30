// ===================== the Verification tab: the Campbell diagram of DYMORE's rotating beam =====================
// The data (#fan-data) are DYMORE's ten frequencies at each speed, sorted and named by the model of DYMORE's terms; the
// program's modes identified from each run's free vibration, named by the field that bears their kinetic energy; and the independent
// models of each code's terms. Since version 43 the program is the one installed with the correction of aa7592a, and
// Figure 3 also draws the program before it (program_before) on its model (model_program_before). Since version 44
// Figure 2 also shows the modified program of Section 7, whose kinetic energy is derived from the blade's kinematic
// description (matches_generated), against DYMORE. Every frequency is over Omega_ref = 109.12 rad/s.
(function () {
  const byId = id => document.getElementById(id);
  const KIND = { flap: { c: 1, shape: 'circle' }, lag: { c: 2, shape: 'square' }, torsion: { c: 3, shape: 'triangle' } };
  const FAMILIES = ['flap', 'lag', 'torsion'];
  const kindOf = name => name.split(' ')[0];
  let F = null;
  const data = () => (F || (F = JSON.parse(byId('fan-data').textContent)));
  function fit(svg, W) {
    const f = () => { const w = svg.getBoundingClientRect().width; if (w > 0) svg.style.setProperty('--k', (w / W).toFixed(3)); };
    f();
    if (window.ResizeObserver) new ResizeObserver(f).observe(svg);
  }
  // a marker of a family at (x, y): a circle, a square or a triangle, so that a family is never told by colour alone
  function marker(g, kind, x, y, r, cls) {
    const k = KIND[kind] || KIND.flap;
    if (k.shape === 'square') return node('rect', { x: (x - r * 0.9).toFixed(1), y: (y - r * 0.9).toFixed(1), width: (1.8 * r).toFixed(1), height: (1.8 * r).toFixed(1), class: cls }, g);
    if (k.shape === 'triangle') return node('path', { d: 'M' + x.toFixed(1) + ',' + (y - 1.25 * r).toFixed(1) + 'L' + (x + 1.1 * r).toFixed(1) + ',' + (y + 0.8 * r).toFixed(1) + 'L' + (x - 1.1 * r).toFixed(1) + ',' + (y + 0.8 * r).toFixed(1) + 'Z', class: cls }, g);
    return node('circle', { cx: x.toFixed(1), cy: y.toFixed(1), r: r, class: cls }, g);
  }
  function keySvg(kind, opts) {
    const c = KIND[kind] ? KIND[kind].c : 0, o = opts || {};
    const line = o.line === false ? '' : '<line x1="1" y1="5" x2="25" y2="5" class="line s' + c + (o.dash ? ' dash' : '') + (o.dot ? ' dot' : '') + '" style="fill:none;stroke-width:' + (o.dash || o.dot ? 1.6 : 2) + '"/>';
    const s = KIND[kind] ? KIND[kind].shape : 'circle';
    const mk = o.mark === false ? '' : s === 'square' ? '<rect x="10" y="2" width="6" height="6" class="pt s' + c + '"/>' : s === 'triangle' ? '<path d="M13,1.2L16.5,7.6L9.5,7.6Z" class="pt s' + c + '"/>' : '<circle cx="13" cy="5" r="3" class="pt s' + c + '"/>';
    return '<svg viewBox="0 0 26 10" width="26" height="10" aria-hidden="true">' + line + mk + '</svg>';
  }
  // labels beside the ends of their lines, moved apart where they would overlap, each with a short leader
  function edgeLabels(svg, labels, x0, gap) {
    labels.sort((a, b) => a.y - b.y);
    for (let i = 1; i < labels.length; i++) if (labels[i].y - labels[i - 1].y < gap) labels[i].y = labels[i - 1].y + gap;
    labels.forEach(l => {
      node('line', { x1: x0, x2: x0 + 8, y1: l.y0, y2: l.y, class: 'line thin s' + l.c, style: 'stroke-width:1' }, svg);
      text(svg, x0 + 11, l.y + 4, l.text, 'dlabel vf-halo');
    });
  }
  function axes(g, M, pw, ph, sx, sy, xt, yt, xlab, ylab, fmtY) {
    yt.forEach(y => { node('line', { x1: M.l, x2: M.l + pw, y1: sy(y), y2: sy(y), class: 'grid' }, g); text(g, M.l - 8, sy(y) + 4, fmtY ? fmtY(y) : String(y), 'tick end'); });
    xt.forEach(x => { node('line', { x1: sx(x), x2: sx(x), y1: M.t + ph, y2: M.t + ph + 5, class: 'tickmark' }, g); text(g, sx(x), M.t + ph + 18, String(x), 'tick mid'); });
    node('line', { x1: M.l, x2: M.l + pw, y1: M.t + ph, y2: M.t + ph, class: 'base' }, g);
    if (xlab) text(g, M.l + pw / 2, M.t + ph + 38, xlab, 'axlabel mid');
    if (ylab) text(g, M.l - 46, M.t - 18, ylab, 'axlabel');
  }
  function tipAt(host, tip, ev) {
    const rr = host.getBoundingClientRect();
    tip.style.display = 'block';
    let left = ev.clientX - rr.left + 16;
    if (left + tip.offsetWidth > rr.width) left = ev.clientX - rr.left - tip.offsetWidth - 16;
    tip.style.left = Math.max(0, left) + 'px';
    tip.style.top = Math.max(0, Math.min(rr.height - tip.offsetHeight, ev.clientY - rr.top - tip.offsetHeight / 2)) + 'px';
  }
  function svgX(svg, ev) { const p = svg.createSVGPoint(); p.x = ev.clientX; p.y = ev.clientY; return p.matrixTransform(svg.getScreenCTM().inverse()).x; }
  const pct = v => (v === null || v === undefined ? '—' : (v >= 0 ? '+' : '−') + Math.abs(100 * v).toFixed(v !== 0 && Math.abs(100 * v) < 0.1 ? 3 : 2) + ' %');
  const signed = y => (Math.abs(y) < 1e-12 ? '0' : (y > 0 ? '+' : '−') + String(+Math.abs(y).toPrecision(3)));
  const nearest = (xs, sx, x) => xs.reduce((j, r, k) => (Math.abs(sx(r) - x) < Math.abs(sx(xs[j]) - x) ? k : j), 0);
  // the program's branches: each named mode joined over the speeds
  function branches(program) {
    const by = {};
    program.forEach(s => s.modes.forEach(m => { (by[m.name] = by[m.name] || { name: m.name, kind: m.kind, pts: [] }).pts.push([s.ratio, m.f]); }));
    return Object.values(by).filter(b => KIND[b.kind]).map(b => ({ ...b, pts: b.pts.sort((p, q) => p[0] - q[0]) }));
  }

  // ---------------- Figure 1: the fan ----------------
  // The branches are labelled beside their last speed, in a strip of the frame beyond it; the rays are labelled outside
  // the frame, where they leave it, so that the two sets of labels never meet.
  function fan() {
    const host = byId('fan-plot');
    if (!host || host.dataset.drawn) return;
    host.dataset.drawn = '1';
    const D = data(), plot = host.querySelector('.plot');
    const W = 760, H = 570, M = { l: 58, r: 46, t: 34, b: 50 }, pw = W - M.l - M.r, ph = H - M.t - M.b, X1 = 1.35, Y1 = 16;
    const XL = Math.max(...D.dymore.ratios);
    const sx = v => M.l + (v / X1) * pw, sy = v => M.t + ph - (v / Y1) * ph;
    const svg = node('svg', { viewBox: '0 0 ' + W + ' ' + H, class: 'ch', role: 'img', 'aria-label': 'The natural frequencies of the benchmark beam against the rotor speed, both normalized by 109.12 rad/s. The figure shows the program\'s branches of flap, lag and torsion, DYMORE\'s ten frequencies at each of twelve speeds, and the rays of one to fifteen per revolution. A table of the numbers follows the figure.' }, plot);
    fit(svg, W);
    const g = node('g', {}, svg);
    axes(g, M, pw, ph, sx, sy, [0, 0.2, 0.4, 0.6, 0.8, 1, 1.2], [0, 2, 4, 6, 8, 10, 12, 14, 16], 'Ω/Ω_ref, the rotor speed', 'ω/Ω_ref');
    const rev = node('g', { class: 'fan-rev' }, svg);
    for (let n = 1; n <= 15; n++) {
      const xe = Math.min(X1, Y1 / n);
      node('line', { x1: sx(0), y1: sy(0), x2: sx(xe), y2: sy(n * xe) }, rev);
      if (xe === X1) text(rev, sx(X1) + 4, sy(n * X1) + 4, n + '/rev', 'reflabel');
      else if (n === 12 || n === 15) text(rev, sx(xe), M.t - 6, n + '/rev', 'reflabel mid');
    }
    const labels = [];
    branches(D.program).forEach(b => {
      const c = KIND[b.kind].c, pts = b.pts.filter(p => p[1] <= Y1);
      if (!pts.length) return;
      node('path', { d: pts.map((p, i) => (i ? 'L' : 'M') + sx(p[0]).toFixed(1) + ',' + sy(p[1]).toFixed(1)).join(''), class: 'line s' + c }, svg);
      const gg = node('g', {}, svg);
      pts.forEach(p => marker(gg, b.kind, sx(p[0]), sy(p[1]), 3.1, 'mk s' + c));
      const last = pts[pts.length - 1];
      if (last[0] > XL - 0.05) labels.push({ y0: sy(last[1]), y: sy(last[1]), text: b.name, c });
      else text(svg, sx(last[0]) + 6, sy(last[1]) - 8, b.name, 'dlabel vf-halo');     // a branch that leaves the top of the frame
    });
    const dg = node('g', { class: 'fan-ref' }, svg);
    D.dymore.ratios.forEach((r, j) => D.dymore.rows.forEach(row => { if (row[j] <= Y1) node('circle', { cx: sx(r).toFixed(1), cy: sy(row[j]).toFixed(1), r: 5.2 }, dg); }));
    edgeLabels(svg, labels, sx(XL) + 7, 13);
    const lg = document.createElement('div');
    lg.className = 'legend';
    lg.innerHTML = FAMILIES.map(k => '<span>' + keySvg(k) + ' the program, ' + k + '</span>').join('') +
      '<span><svg viewBox="0 0 26 10" width="26" height="10" aria-hidden="true"><circle cx="13" cy="5" r="4" class="fan-refpt"/></svg> DYMORE, sorted at each speed</span>' +
      '<span><svg viewBox="0 0 26 10" width="26" height="10" aria-hidden="true"><line x1="1" y1="9" x2="25" y2="1" class="fan-revkey"/></svg> n per revolution</span>';
    host.insertBefore(lg, plot);
    // hover: the speed nearest the pointer, DYMORE's ranks there and the program's modes of the same names
    const tip = document.createElement('div');
    tip.className = 'tip';
    plot.appendChild(tip);
    const cross = node('line', { class: 'cross', x1: -99, x2: -99, y1: M.t, y2: M.t + ph }, svg);
    const ov = node('rect', { x: M.l, y: M.t, width: pw, height: ph, class: 'overlay' }, svg);
    ov.addEventListener('pointermove', ev => {
      const r = D.dymore.ratios[nearest(D.dymore.ratios, sx, svgX(svg, ev))], ms = D.matches.filter(m => Math.abs(m.ratio - r) < 1e-6);
      cross.setAttribute('x1', sx(r)); cross.setAttribute('x2', sx(r));
      let h = '<b>Ω/Ω_ref = ' + r + '</b><table><tr><th>rank</th><th>mode</th><th>DYMORE</th><th>program</th><th>difference</th></tr>';
      ms.forEach(m => { h += '<tr><td>' + m.rank + '</td><td><span class="sw s' + KIND[kindOf(m.name)].c + '"></span>' + esc(m.name) + '</td><td>' + m.dymore.toFixed(4) + '</td><td>' + (m.program === null ? '—' : m.program.toFixed(4)) + '</td><td>' + pct(m.diff) + '</td></tr>'; });
      tip.innerHTML = h + '</table>';
      tipAt(plot, tip, ev);
    });
    ov.addEventListener('pointerleave', () => { tip.style.display = 'none'; cross.setAttribute('x1', -99); cross.setAttribute('x2', -99); });
    // the table view of every number
    const det = document.createElement('details');
    det.className = 'tbl';
    let t = '<summary>Table of the numbers</summary><div class="scroll"><table><thead><tr><th>Ω/Ω_ref</th><th>rank</th><th>mode</th><th>DYMORE</th><th>program</th><th>difference</th><th>model, DYMORE\'s terms</th><th>model, program\'s terms</th></tr></thead><tbody>';
    D.matches.forEach(m => { t += '<tr><td>' + m.ratio + '</td><td>' + m.rank + '</td><td style="text-align:left">' + esc(m.name) + '</td><td>' + m.dymore.toFixed(5) + '</td><td>' + (m.program === null ? '—' : m.program.toFixed(5)) + '</td><td>' + pct(m.diff) + '</td><td>' + m.model.toFixed(5) + '</td><td>' + m.model_program.toFixed(5) + '</td></tr>'; });
    det.innerHTML = t + '</tbody></table></div>';
    host.appendChild(det);
  }

  // ---------------- Figure 2: the differences, one panel for each family, each on its own scale ----------------
  // each view of Figure 2: the matches it reads, the difference it draws and the reference it names
  const REFS = {
    dymore: { matches: D => D.matches, key: 'diff', against: 'DYMORE', who: 'the program\'s' },
    model: { matches: D => D.matches, key: 'diff_model_program', against: 'the model of the program\'s terms', who: 'the program\'s' },
    generated: { matches: D => D.matches_generated || [], key: 'diff', against: 'DYMORE', who: 'the modified program of Section 7, its' }
  };
  let diffRef = 'dymore';
  function diff() {
    const host = byId('fan-diff');
    if (!host) return;
    const D = data(), plot = host.querySelector('.plot');
    plot.innerHTML = '';
    host.querySelectorAll('.legend').forEach(e => e.remove());
    const ref = REFS[diffRef] || REFS.dymore, key = ref.key, against = ref.against, matches = ref.matches(D);
    const W = 760, PH = 140, GAP = 50, M = { l: 62, r: 92, t: 30, b: 50 }, pw = W - M.l - M.r, X1 = 1.25;
    const H = M.t + FAMILIES.length * PH + (FAMILIES.length - 1) * GAP + M.b, sx = v => M.l + (v / X1) * pw;
    const svg = node('svg', { viewBox: '0 0 ' + W + ' ' + H, class: 'ch', role: 'img', 'aria-label': 'The relative difference of each of ' + ref.who + ' ten modes from ' + against + ', in per cent, against the rotor speed, with one panel for flap, one for lag and one for torsion, each on its own scale.' }, plot);
    fit(svg, W);
    const names = [...new Set(matches.map(m => m.name))];
    let bottom = 0;
    FAMILIES.forEach((fam, fi) => {
      const top = M.t + fi * (PH + GAP), c = KIND[fam].c;
      const series = names.filter(n => kindOf(n) === fam).map(n => ({ name: n, pts: matches.filter(m => m.name === n && m[key] !== null).map(m => [m.ratio, 100 * m[key]]) }));
      let lo = 0, hi = 0;
      series.forEach(s => s.pts.forEach(p => { lo = Math.min(lo, p[1]); hi = Math.max(hi, p[1]); }));
      if (hi - lo < 1e-12) hi = lo + 1;
      const step = niceStep(lo, hi);
      lo = Math.floor(lo / step + 1e-9) * step; hi = Math.ceil(hi / step - 1e-9) * step;
      const sy = v => top + PH - ((v - lo) / (hi - lo)) * PH, g = node('g', {}, svg);
      for (let y = lo; y <= hi + step * 1e-6; y += step) { node('line', { x1: M.l, x2: M.l + pw, y1: sy(y), y2: sy(y), class: 'grid' }, g); text(g, M.l - 8, sy(y) + 4, signed(y), 'tick end'); }
      if (lo < 0 && hi > 0) node('line', { x1: M.l, x2: M.l + pw, y1: sy(0), y2: sy(0), class: 'zero' }, g);
      text(g, M.l - 46, top - 14, fam + ', difference in %', 'axlabel');
      const labels = [];
      series.forEach(s => {
        if (!s.pts.length) return;
        node('path', { d: s.pts.map((p, i) => (i ? 'L' : 'M') + sx(p[0]).toFixed(1) + ',' + sy(p[1]).toFixed(1)).join(''), class: 'line thin s' + c }, svg);
        const gg = node('g', {}, svg);
        s.pts.forEach(p => marker(gg, fam, sx(p[0]), sy(p[1]), 2.7, 'mk s' + c));
        const last = s.pts[s.pts.length - 1];
        labels.push({ y0: sy(last[1]), y: sy(last[1]), text: s.name, c });
      });
      edgeLabels(svg, labels, M.l + pw + 6, 12.5);
      bottom = top + PH;
    });
    [0, 0.2, 0.4, 0.6, 0.8, 1, 1.2].forEach(x => { node('line', { x1: sx(x), x2: sx(x), y1: bottom, y2: bottom + 5, class: 'tickmark' }, svg); text(svg, sx(x), bottom + 18, String(x), 'tick mid'); });
    node('line', { x1: M.l, x2: M.l + pw, y1: bottom, y2: bottom, class: 'base' }, svg);
    text(svg, M.l + pw / 2, bottom + 38, 'Ω/Ω_ref, the rotor speed', 'axlabel mid');
    const lg = document.createElement('div');
    lg.className = 'legend';
    lg.innerHTML = FAMILIES.map(k => '<span>' + keySvg(k) + ' ' + k + '</span>').join('');
    host.insertBefore(lg, plot);
    const tip = document.createElement('div');
    tip.className = 'tip';
    plot.appendChild(tip);
    const cross = node('line', { class: 'cross', x1: -99, x2: -99, y1: M.t, y2: bottom }, svg);
    const ov = node('rect', { x: M.l, y: M.t, width: pw, height: bottom - M.t, class: 'overlay' }, svg);
    ov.addEventListener('pointermove', ev => {
      const rs = D.dymore.ratios, r = rs[nearest(rs, sx, svgX(svg, ev))];
      cross.setAttribute('x1', sx(r)); cross.setAttribute('x2', sx(r));
      const ms = matches.filter(m => Math.abs(m.ratio - r) < 1e-6).sort((a, b) => FAMILIES.indexOf(kindOf(a.name)) - FAMILIES.indexOf(kindOf(b.name)) || a.name.localeCompare(b.name));
      let h = '<b>Ω/Ω_ref = ' + r + ', ' + (diffRef === 'generated' ? 'the modified program of Section 7 ' : '') + 'against ' + against + '</b><table>';
      ms.forEach(m => { h += '<tr><td></td><td><span class="sw s' + KIND[kindOf(m.name)].c + '"></span>' + esc(m.name) + '</td><td>' + pct(m[key]) + '</td></tr>'; });
      tip.innerHTML = h + '</table>';
      tipAt(plot, tip, ev);
    });
    ov.addEventListener('pointerleave', () => { tip.style.display = 'none'; cross.setAttribute('x1', -99); cross.setAttribute('x2', -99); });
  }

  // ---------------- Figure 3: torsion, term by term ----------------
  // Each code's points on the model of its terms: DYMORE's (open circles, dashed), the installed program's (filled
  // triangles, solid: the model of its terms) and the program before the correction (hollow triangles, dotted: the same
  // terms without the propeller moment); the three lines named at their ends, a crosshair at each speed, a table.
  function tor() {
    const host = byId('fan-tor');
    if (!host || host.dataset.drawn) return;
    host.dataset.drawn = '1';
    const D = data(), plot = host.querySelector('.plot');
    const W = 860, H = 360, LAB = 112, M = { l: 58, r: LAB, t: 36, b: 50 }, gapX = LAB + 58;
    const pw = (W - M.l - M.r - gapX) / 2, ph = H - M.t - M.b, X1 = 1.25, XL = Math.max(...D.dymore.ratios);
    const svg = node('svg', { viewBox: '0 0 ' + W + ' ' + H, class: 'ch', role: 'img', 'aria-label': 'The first and second torsion frequencies against the rotor speed. DYMORE\'s values lie on the model of DYMORE\'s terms, the installed program\'s values on the model of its terms, and the values of the program before the correction on the same model without the propeller moment. A table of the numbers follows the figure.' }, plot);
    fit(svg, W);
    const get = (list, nm) => ((list || []).find(e => e.name === nm) || { pts: [] }).pts;
    const at = (pts, r) => { const p = pts.find(q => Math.abs(q[0] - r) < 1e-6); return p ? p[1] : null; };
    const f5 = v => (v === null ? '—' : v.toFixed(5));
    const tip = document.createElement('div');
    tip.className = 'tip';
    plot.appendChild(tip);
    const rows = [];
    ['torsion 1', 'torsion 2'].forEach((nm, k) => {
      const x0 = M.l + k * (pw + gapX);
      const dym = D.matches.filter(m => m.name === nm).map(m => [m.ratio, m.dymore]);
      const prog = D.matches.filter(m => m.name === nm && m.program !== null).map(m => [m.ratio, m.program]);
      const before = get(D.program_before, nm);
      const lines = { dym: get(D.model, nm), prog: get(D.model_program, nm), before: get(D.model_program_before, nm) };
      let lo = Infinity, hi = -Infinity;
      [dym, prog, before, lines.dym, lines.prog, lines.before].forEach(a => a.forEach(p => { lo = Math.min(lo, p[1]); hi = Math.max(hi, p[1]); }));
      const step = niceStep(lo, hi);
      lo = Math.floor(lo / step) * step; hi = Math.ceil(hi / step) * step;
      const sx = v => x0 + (v / X1) * pw, sy = v => M.t + ph - ((v - lo) / (hi - lo)) * ph;
      const g = node('g', {}, svg);
      const yt = [];
      for (let y = lo; y <= hi + 1e-9; y += step) yt.push(+y.toFixed(6));
      axes(g, { l: x0, t: M.t }, pw, ph, sx, sy, [0, 0.4, 0.8, 1.2], yt, 'Ω/Ω_ref', null, y => String(+y.toPrecision(4)));
      text(g, x0 - 46, M.t - 18, nm + ', ω/Ω_ref', 'axlabel');
      const path = (pts, cls) => { if (pts.length) node('path', { d: pts.map((q, i) => (i ? 'L' : 'M') + sx(q[0]).toFixed(1) + ',' + sy(q[1]).toFixed(1)).join(''), class: cls }, svg); };
      path(lines.dym, 'line dash thin sref');
      path(lines.before, 'line dot s3');
      path(lines.prog, 'line thin s3');
      const labels = [];
      [['dym', 'DYMORE', 'ref'], ['before', 'before the correction', 3], ['prog', 'installed', 3]].forEach(([key, label, c]) => {
        const v = at(lines[key], XL);
        if (v !== null) labels.push({ y0: sy(v), y: sy(v), text: label, c });
      });
      edgeLabels(svg, labels, sx(XL) + 7, 13);
      const dg = node('g', { class: 'fan-ref' }, svg);
      dym.forEach(p => node('circle', { cx: sx(p[0]).toFixed(1), cy: sy(p[1]).toFixed(1), r: 4.6 }, dg));
      const bg = node('g', {}, svg);
      before.forEach(p => marker(bg, 'torsion', sx(p[0]), sy(p[1]), 4.2, 'mk hollow s3'));
      const pg = node('g', {}, svg);
      prog.forEach(p => marker(pg, 'torsion', sx(p[0]), sy(p[1]), 4.2, 'mk s3'));
      // hover: the speed nearest the pointer, the three codes and the three models there
      const cross = node('line', { class: 'cross', x1: -99, x2: -99, y1: M.t, y2: M.t + ph }, svg);
      const ov = node('rect', { x: x0, y: M.t, width: pw, height: ph, class: 'overlay' }, svg);
      ov.addEventListener('pointermove', ev => {
        const rs = D.dymore.ratios, r = rs[nearest(rs, sx, svgX(svg, ev))];
        cross.setAttribute('x1', sx(r)); cross.setAttribute('x2', sx(r));
        const d = at(dym, r), rel = v => (v === null || d === null ? '' : pct((v - d) / d));
        const row = (name, v, diff) => '<tr><td></td><td>' + name + '</td><td>' + f5(v) + '</td><td>' + diff + '</td></tr>';
        tip.innerHTML = '<b>' + esc(nm) + ', Ω/Ω_ref = ' + r + '</b><table><tr><th></th><th></th><th>ω/Ω_ref</th><th>against DYMORE</th></tr>' +
          row('DYMORE', d, '') + row('the program, installed', at(prog, r), rel(at(prog, r))) + row('the program, before the correction', at(before, r), rel(at(before, r))) +
          row('model, DYMORE\'s terms', at(lines.dym, r), '') + row('model, the program\'s terms', at(lines.prog, r), '') + row('model, without the propeller moment', at(lines.before, r), '') + '</table>';
        tipAt(plot, tip, ev);
      });
      ov.addEventListener('pointerleave', () => { tip.style.display = 'none'; cross.setAttribute('x1', -99); cross.setAttribute('x2', -99); });
      D.dymore.ratios.forEach(r => rows.push([nm, r, at(dym, r), at(prog, r), at(before, r), at(lines.dym, r), at(lines.prog, r), at(lines.before, r)]));
    });
    const key = (mark, line) => '<svg viewBox="0 0 26 10" width="26" height="10" aria-hidden="true">' + line + mark + '</svg>';
    const tri = cls => '<path d="M13,1.2L16.5,7.6L9.5,7.6Z" class="pt ' + cls + '"/>';
    const lg = document.createElement('div');
    lg.className = 'legend';
    lg.innerHTML =
      '<span>' + key('<circle cx="13" cy="5" r="3.4" class="fan-refpt"/>', '<line x1="1" y1="5" x2="25" y2="5" class="line dash" style="stroke:var(--ink-2);fill:none;stroke-width:1.6"/>') + ' DYMORE, on the model of its terms</span>' +
      '<span>' + key(tri('s3'), '<line x1="1" y1="5" x2="25" y2="5" class="line s3" style="fill:none;stroke-width:2"/>') + ' the installed program, on the model of its terms</span>' +
      '<span>' + key(tri('hollow s3'), '<line x1="1" y1="5" x2="25" y2="5" class="line dot s3" style="fill:none"/>') + ' the program before the correction, on that model without the propeller moment</span>';
    host.insertBefore(lg, plot);
    const det = document.createElement('details');
    det.className = 'tbl';
    let t = '<summary>Table of the numbers</summary><div class="scroll"><table><thead><tr><th>mode</th><th>Ω/Ω_ref</th><th>DYMORE</th><th>program, installed</th><th>program, before the correction</th><th>model, DYMORE\'s terms</th><th>model, the program\'s terms</th><th>model, without the propeller moment</th></tr></thead><tbody>';
    rows.forEach(r => { t += '<tr><td style="text-align:left">' + esc(r[0]) + '</td><td>' + r[1] + '</td>' + r.slice(2).map(v => '<td>' + f5(v) + '</td>').join('') + '</tr>'; });
    det.innerHTML = t + '</tbody></table></div>';
    host.appendChild(det);
  }

  function drawAll() {
    if (!byId('fan-data')) return;
    fan();
    if (!byId('fan-diff').dataset.drawn) { byId('fan-diff').dataset.drawn = '1'; diff(); }
    tor();
  }
  document.addEventListener('verify-shown', drawAll);
  document.addEventListener('click', ev => {
    const b = ev.target.closest && ev.target.closest('#panel-verify .vf-tabs button');
    if (!b) return;
    diffRef = b.dataset.ref;
    b.parentNode.querySelectorAll('button').forEach(x => x.setAttribute('aria-pressed', x === b ? 'true' : 'false'));
    diff();
  });
  if (byId('panel-verify') && !byId('panel-verify').hidden) drawAll();
})();
