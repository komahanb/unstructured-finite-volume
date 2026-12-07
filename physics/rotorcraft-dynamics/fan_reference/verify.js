// ===================== the Verification tab: the fan of DYMORE's rotating strip =====================
// The data (#fan-data) are DYMORE's ten frequencies at each speed, sorted and named by the model of DYMORE's terms; the
// program's modes read from each run's free-vibration response, named by the field that bears their kinetic energy; and the independent
// models of each code's terms. Every frequency is over Omega_ref = 109.12 rad/s.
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
    const svg = node('svg', { viewBox: '0 0 ' + W + ' ' + H, class: 'ch', role: 'img', 'aria-label': 'The natural frequencies of the rotating strip against the speed of the hub, both over 109.12 rad/s: the program\'s branches of flap, lag and torsion, DYMORE\'s ten frequencies at each of twelve speeds, and the rays of one to fifteen per revolution. A table of the numbers follows the figure.' }, plot);
    fit(svg, W);
    const g = node('g', {}, svg);
    axes(g, M, pw, ph, sx, sy, [0, 0.2, 0.4, 0.6, 0.8, 1, 1.2], [0, 2, 4, 6, 8, 10, 12, 14, 16], 'Ω/Ω_ref, the speed of the hub', 'ω/Ω_ref');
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
  let diffRef = 'dymore';
  function diff() {
    const host = byId('fan-diff');
    if (!host) return;
    const D = data(), plot = host.querySelector('.plot');
    plot.innerHTML = '';
    host.querySelectorAll('.legend').forEach(e => e.remove());
    const key = diffRef === 'dymore' ? 'diff' : 'diff_model_program', against = diffRef === 'dymore' ? 'DYMORE' : 'the model of the program\'s terms';
    const W = 760, PH = 140, GAP = 50, M = { l: 62, r: 92, t: 30, b: 50 }, pw = W - M.l - M.r, X1 = 1.25;
    const H = M.t + FAMILIES.length * PH + (FAMILIES.length - 1) * GAP + M.b, sx = v => M.l + (v / X1) * pw;
    const svg = node('svg', { viewBox: '0 0 ' + W + ' ' + H, class: 'ch', role: 'img', 'aria-label': 'The relative difference of each of the program\'s ten modes from ' + against + ', in per cent, against the speed of the hub: one panel for flap, one for lag and one for torsion, each on its own scale.' }, plot);
    fit(svg, W);
    const names = [...new Set(D.matches.map(m => m.name))];
    let bottom = 0;
    FAMILIES.forEach((fam, fi) => {
      const top = M.t + fi * (PH + GAP), c = KIND[fam].c;
      const series = names.filter(n => kindOf(n) === fam).map(n => ({ name: n, pts: D.matches.filter(m => m.name === n && m[key] !== null).map(m => [m.ratio, 100 * m[key]]) }));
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
    text(svg, M.l + pw / 2, bottom + 38, 'Ω/Ω_ref, the speed of the hub', 'axlabel mid');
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
      const ms = D.matches.filter(m => Math.abs(m.ratio - r) < 1e-6).sort((a, b) => FAMILIES.indexOf(kindOf(a.name)) - FAMILIES.indexOf(kindOf(b.name)) || a.name.localeCompare(b.name));
      let h = '<b>Ω/Ω_ref = ' + r + ', against ' + against + '</b><table>';
      ms.forEach(m => { h += '<tr><td></td><td><span class="sw s' + KIND[kindOf(m.name)].c + '"></span>' + esc(m.name) + '</td><td>' + pct(m[key]) + '</td></tr>'; });
      tip.innerHTML = h + '</table>';
      tipAt(plot, tip, ev);
    });
    ov.addEventListener('pointerleave', () => { tip.style.display = 'none'; cross.setAttribute('x1', -99); cross.setAttribute('x2', -99); });
  }

  // ---------------- Figure 3: torsion, term by term ----------------
  function tor() {
    const host = byId('fan-tor');
    if (!host || host.dataset.drawn) return;
    host.dataset.drawn = '1';
    const D = data(), plot = host.querySelector('.plot');
    const W = 760, H = 340, gapX = 64, M = { l: 58, r: 24, t: 36, b: 50 }, pw = (W - M.l - M.r - gapX) / 2, ph = H - M.t - M.b;
    const svg = node('svg', { viewBox: '0 0 ' + W + ' ' + H, class: 'ch', role: 'img', 'aria-label': 'Torsion 1 and torsion 2 against the speed of the hub: DYMORE\'s values on the model of DYMORE\'s terms, the program\'s values on the model of the program\'s terms, and the model of the program\'s terms with the propeller moment added.' }, plot);
    fit(svg, W);
    const get = (list, nm) => (list.find(e => e.name === nm) || { pts: [] }).pts;
    ['torsion 1', 'torsion 2'].forEach((nm, k) => {
      const x0 = M.l + k * (pw + gapX), X1 = 1.25;
      const dym = D.matches.filter(m => m.name === nm).map(m => [m.ratio, m.dymore]);
      const prog = D.matches.filter(m => m.name === nm && m.program !== null).map(m => [m.ratio, m.program]);
      const lines = [{ pts: get(D.model, nm), cls: 'line dash thin', style: 'stroke:var(--ink-2)' },
        { pts: get(D.model_program, nm), cls: 'line thin s3' },
        { pts: get(D.model_program_fixed, nm), cls: 'line dot s3' }];
      let lo = Infinity, hi = -Infinity;
      [dym, prog, ...lines.map(l => l.pts)].forEach(a => a.forEach(p => { lo = Math.min(lo, p[1]); hi = Math.max(hi, p[1]); }));
      const step = niceStep(lo, hi);
      lo = Math.floor(lo / step) * step; hi = Math.ceil(hi / step) * step;
      const sx = v => x0 + (v / X1) * pw, sy = v => M.t + ph - ((v - lo) / (hi - lo)) * ph;
      const g = node('g', {}, svg);
      const yt = [];
      for (let y = lo; y <= hi + 1e-9; y += step) yt.push(+y.toFixed(6));
      axes(g, { l: x0, t: M.t }, pw, ph, sx, sy, [0, 0.4, 0.8, 1.2], yt, 'Ω/Ω_ref', null, y => String(+y.toPrecision(4)));
      text(g, x0 - 46, M.t - 18, nm + ', ω/Ω_ref', 'axlabel');
      lines.forEach(l => {
        if (!l.pts.length) return;
        const p = node('path', { d: l.pts.map((q, i) => (i ? 'L' : 'M') + sx(q[0]).toFixed(1) + ',' + sy(q[1]).toFixed(1)).join(''), class: l.cls }, svg);
        if (l.style) p.setAttribute('style', l.style);
      });
      const dg = node('g', { class: 'fan-ref' }, svg);
      dym.forEach(p => node('circle', { cx: sx(p[0]).toFixed(1), cy: sy(p[1]).toFixed(1), r: 4.6 }, dg));
      const pg = node('g', {}, svg);
      prog.forEach(p => marker(pg, 'torsion', sx(p[0]), sy(p[1]), 3.4, 'mk s3'));
    });
    const lg = document.createElement('div');
    lg.className = 'legend';
    lg.innerHTML = '<span><svg viewBox="0 0 26 10" width="26" height="10" aria-hidden="true"><circle cx="13" cy="5" r="4" class="fan-refpt"/></svg> DYMORE</span>' +
      '<span>' + keySvg('torsion', { line: false }) + ' the program</span>' +
      '<span><svg viewBox="0 0 26 10" width="26" height="10" aria-hidden="true"><line x1="1" y1="5" x2="25" y2="5" class="line dash" style="stroke:var(--ink-2);fill:none;stroke-width:1.6"/></svg> model, DYMORE\'s terms</span>' +
      '<span>' + keySvg('torsion', { mark: false }) + ' model, the program\'s terms</span>' +
      '<span>' + keySvg('torsion', { mark: false, dot: true }) + ' the program\'s terms with the propeller moment</span>';
    host.insertBefore(lg, plot);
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
