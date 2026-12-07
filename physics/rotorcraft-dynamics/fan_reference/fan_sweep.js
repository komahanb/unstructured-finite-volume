// The fan plot tab: the natural frequencies of the rotor against its speed, from a sweep of runs of the program, one
// run a speed. By default each run marches the hover to its turning equilibrium and solves the eigenproblem of the
// assembly linearized there (modes = yes): the program writes a modes record, each mode with its frequency, its decay,
// its residual and its kinetic energy by body and by blade field. As an option each run sets the blade in free
// vibration (kick above 0), and the service identifies its natural frequencies from the free-vibration record and
// returns them with the run's results (run_results, modes). The tab
// opens on the recorded sweep embedded in the page; with the connector it runs a sweep of its own, one run at a
// time, and remembers it in this browser, so that a sweep outlives a closed page and can be continued.
(function () {
  'use strict';
  const byId = id => document.getElementById(id);
  const panel = byId('panel-fan');
  if (!panel) return;
  const NS = 'http://www.w3.org/2000/svg';
  const SERVER = 'Rotorcraft', PROGRAM = 'rotor', OMEGA_REF = 109.12;
  const STORE = 'rotor-frontend-fan-sweep-v1', FORM = 'rotor-frontend-fan-form-v1', SETUP_STORE = 'rotor-frontend-setup-v1-declared';
  const RECORDED = JSON.parse(byId('fan-sweep-recorded').textContent);
  const SCHEMA = JSON.parse(byId('rotor-schema').textContent);
  const KIND = { flap: { c: 1, shape: 'circle' }, lag: { c: 2, shape: 'square' }, torsion: { c: 3, shape: 'triangle' }, axial: { c: 4, shape: 'diamond' }, rigid: { c: 5, shape: 'down' } };
  const FAMILIES = ['flap', 'lag', 'torsion', 'axial', 'rigid'];
  const esc = s => String(s).replace(/[&<>"]/g, c => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;' }[c]));
  // a mode's family by its name: a flexible blade's field, or a rigid body that holds most of its kinetic energy
  const kindOf = name => { const k = String(name).split(' ')[0]; return KIND[k] ? k : 'rigid'; };
  const sig = (v, p) => (v === null || v === undefined || !Number.isFinite(+v)) ? '—' : String(+(+v).toPrecision(p || 5));
  const duration = s => s < 90 ? Math.round(s) + ' s' : s < 5400 ? Math.round(s / 60) + ' min' : (s / 3600).toFixed(1) + ' h';
  const sleep = ms => new Promise(r => setTimeout(r, ms));
  const read = (key, fallback) => { try { const v = JSON.parse(localStorage.getItem(key) || 'null'); return v === null ? fallback : v; } catch (e) { return fallback; } };
  const write = (key, v) => { try { localStorage.setItem(key, JSON.stringify(v)); } catch (e) { /* storage unavailable */ } };
  const entries = Object.fromEntries(SCHEMA.entries.map(e => [e.name, e]));
  let limits = SCHEMA.limits || {};
  // the seconds an instant of the recorded sweep, the estimate of a sweep before its first run ends
  const RECORDED_RATE = (() => {
    const d = (RECORDED.speeds || []).filter(r => r.elapsed_s > 0 && r.instants > 0);
    const t = d.reduce((a, r) => a + r.elapsed_s, 0), n = d.reduce((a, r) => a + r.instants, 0);
    return n ? t / n : 0.6;
  })();
  // the radius of the blades' root: the program clamps each blade at its cap's outer face
  const ROOT = entries.root ? entries.root.default : 0.44;

  // ---------------- the form: the speeds, the blade and the march ----------------
  const DEFAULTS = { speeds: '0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0, 1.1, 1.2', blade: 'uniform', tip: 2.0,
    chord: 0.121, thickness: 0.02, density: 2500, modulus: 7e10, poisson: 0.3, laws: 'generated', method: 'isogeometric',
    span_points: 33, step: 1.5e-4, least: 640, kick: 1e-4, gravity: 0, frequencies: 'eigenanalysis' };
  const NUMBERS = ['tip', 'chord', 'thickness', 'density', 'modulus', 'poisson', 'span_points', 'step', 'least', 'kick', 'gravity'];
  const form = Object.assign({}, DEFAULTS, read(FORM, {}));
  function bindForm() {
    panel.querySelectorAll('[data-fs]').forEach(el => {
      const k = el.dataset.fs;
      if (el.type === 'radio') el.checked = form[k] === el.value; else el.value = form[k];
      el.addEventListener(el.tagName === 'SELECT' || el.type === 'radio' ? 'change' : 'input', () => {
        if (el.type === 'radio' && !el.checked) return;
        form[k] = NUMBERS.includes(k) ? (el.value.trim() === '' ? NaN : +el.value) : el.value;
        write(FORM, form);
        plan();
      });
    });
    byId('fs-defaults').addEventListener('click', () => {
      Object.assign(form, DEFAULTS);
      write(FORM, form);
      panel.querySelectorAll('[data-fs]').forEach(el => { if (el.type === 'radio') el.checked = form[el.dataset.fs] === el.value; else el.value = form[el.dataset.fs]; });
      plan();
    });
  }

  // the blade of Set up in this browser: its strips of chord and thickness, its tip, its material and its model
  function setupBlade() {
    const s = read(SETUP_STORE, null);
    if (!s || !Array.isArray(s.chord) || !Array.isArray(s.thickness)) return null;
    // a value Set up does not state is the uniform blade's
    const beam = s.blade_0 === 'beam', pick = (v, d) => (v === undefined || v === null || (typeof v === 'number' && !Number.isFinite(v)) ? d : v);
    return { chord: s.chord, thickness: s.thickness, strips: pick(s.strips, 1), tip: pick(s.tip, form.tip), density: pick(s.density, form.density),
      modulus: pick(s.modulus, form.modulus), poisson: pick(s.poisson, form.poisson), laws: pick(s.laws, form.laws),
      method: beam ? pick(s.method_0, form.method) : form.method, degree: beam ? pick(s.degree_0, 0) : 0, span_points: pick(s.span_points, form.span_points) };
  }
  function bladeOf() {
    if (form.blade === 'setup') {
      const b = setupBlade();
      if (b) return b;
    }
    return { chord: [[form.chord]], thickness: [[form.thickness]], strips: 1, tip: form.tip, density: form.density, modulus: form.modulus,
      poisson: form.poisson, laws: form.laws, method: form.method, degree: 0, span_points: form.span_points };
  }
  // the reason a value is refused by the program's declaration, or ''
  function refused(name, v) {
    const e = entries[name];
    if (!e) return '';
    if (e.kind === 'choice') return e.choices.includes(v) ? '' : name + ' is one of ' + e.choices.join(', ');
    if (e.kind === 'points') {
      const pts = Array.isArray(v) ? v : [];
      if (pts.length < (e.least || 1) || pts.length > (e.most || 64)) return name + ' has ' + (e.least || 1) + ' to ' + (e.most || 64) + ' points';
      return pts.every(p => Array.isArray(p) && p.every(x => Number.isFinite(+x) && +x > 0)) ? '' : 'each point of ' + name + ' is above zero';
    }
    if (!Number.isFinite(v)) return name + ' is a number';
    if (e.low !== undefined && (e.open_low ? v <= e.low : v < e.low)) return name + ' is ' + (e.open_low ? 'above ' : 'at least ') + e.low;
    if (e.high !== undefined && (e.open_high ? v >= e.high : v > e.high)) return name + ' is ' + (e.open_high ? 'below ' : 'at most ') + e.high;
    if (e.kind === 'integer' && !Number.isInteger(v)) return name + ' is a whole number';
    return '';
  }
  // the runs of the sweep: at each speed the steps of a revolution nearest the step, one interval of bdf(2); for the
  // eigenanalysis one revolution, to the equilibrium the march holds, and for the identification the revolutions that
  // give at least the least instants
  function rowsOf(f) {
    const ratios = [...new Set(String(f.speeds).split(/[\s,;]+/).filter(Boolean).map(Number))].sort((a, b) => a - b);
    return ratios.map(r => {
      const w = r * OMEGA_REF, steps = Math.max(16, Math.round(2 * Math.PI / (w * f.step))), revs = f.frequencies === 'identification' ? Math.max(1, Math.ceil(f.least / steps)) : 1;
      return { ratio: r, speed: +w.toFixed(6), steps, revs, instants: revs * steps + 1 };
    });
  }
  function setupOf(f, b, row) {
    return { blade_0: 'beam', method_0: b.method, degree_0: b.degree || 0, blade_90: 'rigid', blade_180: 'rigid', blade_270: 'rigid',
      laws: b.laws, span_points: b.span_points, chord: b.chord, thickness: b.thickness, strips: b.strips, root: ROOT, tip: b.tip,
      density: b.density, modulus: b.modulus, poisson: b.poisson, speed: row.speed, gravity: f.gravity, hover: 'yes',
      collective: 'no', longitudinal: 'no', lateral: 'no', custom: 'no', intervals: [['bdf', 2, row.revs, row.steps]],
      kick: f.frequencies === 'identification' ? f.kick : 0, modes: f.frequencies === 'identification' ? 'no' : 'yes',
      aerodynamics: 'lift_coefficient', lift_coefficient: 0, monitors: 'no' };
  }
  function problems(f, b, rows) {
    const out = [];
    if (!rows.length) out.push('give at least one speed, as fractions of Ω_ref');
    if (rows.some(r => !Number.isFinite(r.ratio) || r.ratio <= 0)) out.push('each speed is a number above zero');
    if (!(f.step > 0)) out.push('the step is above zero');
    if (f.frequencies === 'identification' && !(f.least >= 2)) out.push('the least instants are at least 2');
    if (f.frequencies === 'identification' && !(f.kick > 0)) out.push('the initial velocity is above zero, so that the blade vibrates freely');
    ['tip', 'density', 'modulus', 'poisson', 'span_points', 'gravity'].forEach(k => { const m = refused(k, b[k] === undefined ? f[k] : b[k]); if (m) out.push(m); });
    ['laws'].forEach(k => { const m = refused(k, b[k]); if (m) out.push(m); });
    // under the generated laws a beam is a region of the box, which the library discretizes by a mesh alone, so the
    // program stops at once on a beam by finite element
    if (b.laws === 'generated' && b.method === 'finite_element') out.push('under the generated laws the program stops at once on a beam by finite element: choose isogeometric' + (form.blade === 'setup' && setupBlade() ? ' for the blade at 0° in Set up' : ''));
    ['chord', 'thickness'].forEach(k => { const m = refused(k, b[k]); if (m) out.push(m); });
    if (limits.span_points && b.span_points > limits.span_points) out.push('the service runs at most ' + limits.span_points + ' span points');
    const most = limits.instants || Infinity, over = rows.filter(r => r.instants > most);
    if (over.length) out.push('Ω/Ω_ref = ' + over.map(r => r.ratio).join(', ') + ' would march more than the service\'s ' + most + ' instants a run: raise the step or remove the speed');
    return out;
  }

  // ---------------- the sweep: one run a speed through the connector ----------------
  let mcp = null, running = false, stopAsked = false, currentId = null;
  let sweep = read(STORE, null);
  let view = 'recorded';
  const call = (tool, input) => mcp.callTool(SERVER, tool, input, { cache: false }).then(r => r.payload);
  const note = s => { byId('fs-note').textContent = s; };
  function save() { write(STORE, sweep); }
  function rate(sw) {
    const done = Object.values(sw ? sw.rows : {}).filter(r => r.state === 'finished' && r.elapsed_s > 0 && r.instants > 0);
    const t = done.reduce((a, r) => a + r.elapsed_s, 0), n = done.reduce((a, r) => a + r.instants, 0);
    return n ? t / n : RECORDED_RATE;
  }
  function plan() {
    const b = bladeOf(), rows = rowsOf(form), bad = problems(form, b, rows);
    const tb = byId('fs-plan');
    const spi = rate(sweep);
    let total = 0;
    tb.innerHTML = rows.map(r => { const s = r.instants * spi; total += s; return '<tr><td class="n">' + sig(r.ratio, 4) + '</td><td class="n">' + sig(r.speed, 6) + '</td><td class="n">' + r.revs + '</td><td class="n">' + r.steps + '</td><td class="n">' + r.instants + '</td><td class="n">' + duration(s) + '</td></tr>'; }).join('');
    const fromSetup = form.blade === 'setup', sb = setupBlade();
    byId('fs-blade-note').textContent = fromSetup ? (sb ? 'The blade of Set up in this browser: ' + (sb.strips > 1 ? sb.strips + ' strips of chord and thickness' : 'one chord and one thickness') + ', tip ' + sig(sb.tip, 4) + ' m, ' + sb.laws + ' laws, ' + sb.method + ' on ' + sb.span_points + ' points. The fields below apply to the uniform blade alone.' : 'Set up has no blade in this browser yet, so the uniform blade below is run.') : '';
    panel.querySelectorAll('.fs-uniform').forEach(el => { el.disabled = fromSetup && !!sb; });
    byId('fs-why').innerHTML = bad.map(m => '<span class="mark bad">✕</span>' + esc(m)).join('<br>');
    byId('fs-estimate').textContent = rows.length ? rows.length + ' runs, ' + rows.reduce((a, r) => a + r.instants, 0) + ' instants, about ' + duration(total) + ' at ' + sig(spi, 2) + ' s an instant' : '';
    byId('fs-run').disabled = !mcp || running || bad.length > 0;
    return { b, rows, bad };
  }
  function slim(ms) { return (ms || []).map(m => ({ name: m.name, f: m.f, omega: m.omega, field: m.field, damping: m.damping, halves: m.halves, residual: m.residual })); }
  // the modes of the program's eigenanalysis from its modes record: the lists of names, frequencies, decays and
  // residuals, one entry a mode
  function eigenModes(rec) {
    const list = v => (Array.isArray(v) ? v : v === undefined ? [] : [v]);
    const names = list(rec.name), f = list(rec.f), omega = list(rec.omega), damping = list(rec.damping), residual = list(rec.residual), dominant = list(rec.dominant);
    return names.map((n, k) => ({ name: String(n).trim(), f: +f[k], omega: +omega[k], field: String(dominant[k] || '').trim(), damping: +damping[k], residual: +residual[k] }));
  }
  async function runSweep(resume) {
    if (running) return;
    if (!resume) {
      const p = plan();
      if (p.bad.length || !mcp) return;
      sweep = { form: Object.assign({}, form), blade: p.b, rows: {}, plan: p.rows, status: 'running', started: Date.now() };
    }
    sweep.status = 'running';
    save();
    running = true; stopAsked = false; view = 'sweep'; ui(); draw();
    try {
      for (const row of sweep.plan) {
        if (stopAsked) break;
        const key = String(row.ratio);
        let r = sweep.rows[key];
        if (r && r.modes) continue;
        if (!r || !r.id) {
          note('Starting the run at Ω/Ω_ref = ' + row.ratio + '.');
          const st = await call('start_program_run', { program: PROGRAM, setup: setupOf(sweep.form, sweep.blade, row) });
          r = sweep.rows[key] = { id: st.id, ratio: row.ratio, speed: row.speed };
          save();
        }
        currentId = r.id;
        let st;
        for (;;) {
          st = await call('run_status', { id: r.id });
          progress(row, st);
          if (st.state !== 'running') break;
          if (stopAsked) { try { await call('stop_run', { id: r.id }); } catch (e) { /* it has ended */ } }
          await sleep(document.hidden ? 20000 : 5000);
        }
        Object.assign(r, { state: st.state, elapsed_s: st.elapsed_s, instants: st.instants, installed: st.installed });
        if (st.state === 'finished') {
          const res = await call('run_results', { id: r.id, tail: 0 });
          const rot = (res && res.rotor) || {};
          if (sweep.form.frequencies === 'identification') {
            const bl = (rot.modes || [])[0];
            r.modes = bl ? slim(bl.modes) : [];
            r.fit = bl ? bl.info.fit : null;
            if (rot.modes_refused) r.refused = rot.modes_refused;
            else if (!bl) r.refused = 'the run wrote no free-vibration record';
          } else {
            const rec = ((rot.records || {}).modes || [])[0];
            r.modes = rec ? eigenModes(rec) : [];
            r.mismatch = rec ? rec.rate_mismatch : null;
            if (!rec) r.refused = 'the run wrote no modes record';
          }
        } else {
          r.modes = [];
          r.refused = 'the run ' + st.state;
        }
        save(); draw();
      }
      sweep.status = stopAsked ? 'stopped' : 'done';
      note(stopAsked ? 'The sweep stopped at your request.' : 'The sweep is done: ' + Object.values(sweep.rows).filter(r => r.modes && r.modes.length).length + ' speeds with natural frequencies.');
    } catch (e) {
      sweep.status = 'stopped';
      note('The sweep stopped: ' + ((e && e.message) || e));
    }
    running = false; currentId = null; save(); ui(); draw();
  }
  function progress(row, st) {
    const bar = byId('fs-bar'), done = Object.values(sweep.rows).filter(r => r.modes).length;
    bar.hidden = false;
    bar.max = sweep.plan.length;
    bar.value = done + (st.instants ? Math.min(1, (st.blocks_done || 0) / st.instants) : 0);
    const left = sweep.plan.filter(p => !(sweep.rows[String(p.ratio)] || {}).modes).reduce((a, p) => a + p.instants, 0) - (st.blocks_done || 0);
    note('Run ' + (done + 1) + ' of ' + sweep.plan.length + ', Ω/Ω_ref = ' + row.ratio + ' (' + st.id + '): ' + (st.blocks_done || 0) + ' of ' + st.instants + ' instants, ' + duration(st.elapsed_s || 0) + '. About ' + duration(Math.max(0, left) * rate(sweep)) + ' to the end of the sweep.');
  }
  function stop() {
    stopAsked = true;
    note('Stopping the run that is going…');
    if (currentId && mcp) call('stop_run', { id: currentId }).catch(() => {});
  }

  // ---------------- the figure ----------------
  function node(tag, attrs, parent) {
    const e = document.createElementNS(NS, tag);
    for (const k in attrs) e.setAttribute(k, attrs[k]);
    if (parent) parent.appendChild(e);
    return e;
  }
  function text(parent, x, y, s, cls) { const t = node('text', { x, y, class: cls || '' }, parent); t.textContent = s; return t; }
  function marker(g, kind, x, y, r, cls) {
    const k = KIND[kind] || KIND.flap;
    if (k.shape === 'square') return node('rect', { x: (x - r * 0.9).toFixed(1), y: (y - r * 0.9).toFixed(1), width: (1.8 * r).toFixed(1), height: (1.8 * r).toFixed(1), class: cls }, g);
    if (k.shape === 'triangle') return node('path', { d: 'M' + x.toFixed(1) + ',' + (y - 1.25 * r).toFixed(1) + 'L' + (x + 1.1 * r).toFixed(1) + ',' + (y + 0.8 * r).toFixed(1) + 'L' + (x - 1.1 * r).toFixed(1) + ',' + (y + 0.8 * r).toFixed(1) + 'Z', class: cls }, g);
    if (k.shape === 'down') return node('path', { d: 'M' + x.toFixed(1) + ',' + (y + 1.25 * r).toFixed(1) + 'L' + (x + 1.1 * r).toFixed(1) + ',' + (y - 0.8 * r).toFixed(1) + 'L' + (x - 1.1 * r).toFixed(1) + ',' + (y - 0.8 * r).toFixed(1) + 'Z', class: cls }, g);
    if (k.shape === 'diamond') return node('path', { d: 'M' + x.toFixed(1) + ',' + (y - 1.3 * r).toFixed(1) + 'L' + (x + 1.1 * r).toFixed(1) + ',' + y.toFixed(1) + 'L' + x.toFixed(1) + ',' + (y + 1.3 * r).toFixed(1) + 'L' + (x - 1.1 * r).toFixed(1) + ',' + y.toFixed(1) + 'Z', class: cls }, g);
    return node('circle', { cx: x.toFixed(1), cy: y.toFixed(1), r, class: cls }, g);
  }
  function keySvg(kind) {
    const c = KIND[kind].c, g = document.createElementNS(NS, 'svg');
    g.setAttribute('viewBox', '0 0 26 10'); g.setAttribute('width', '26'); g.setAttribute('height', '10'); g.setAttribute('aria-hidden', 'true');
    node('line', { x1: 1, y1: 5, x2: 25, y2: 5, class: 'line s' + c, style: 'fill:none;stroke-width:2' }, g);
    marker(g, kind, 13, 5, 3.2, 'mk s' + c);
    return g.outerHTML;
  }
  // the speeds of the view, each with its modes
  function shown() {
    if (view === 'sweep' && sweep) {
      return sweep.plan.map(p => { const r = sweep.rows[String(p.ratio)] || {}; return { ratio: p.ratio, speed: p.speed, id: r.id, modes: r.modes || null, refused: r.refused, elapsed_s: r.elapsed_s, instants: r.instants, fit: r.fit }; });
    }
    return RECORDED.speeds;
  }
  function draw() {
    const fig = byId('fs-fig'), host = fig.querySelector('.plot');
    host.innerHTML = '';
    fig.querySelectorAll('.legend').forEach(e => e.remove());
    const speeds = shown(), done = speeds.filter(s => s.modes && s.modes.length);
    const W = 760, H = 560, M = { l: 58, r: 74, t: 30, b: 50 }, pw = W - M.l - M.r, ph = H - M.t - M.b;
    const xmax = Math.max(1.2, ...speeds.map(s => s.ratio)), X1 = Math.ceil((xmax + 0.15) * 20) / 20, Y1 = 16;
    const sx = v => M.l + (v / X1) * pw, sy = v => M.t + ph - (v / Y1) * ph;
    const svg = node('svg', { viewBox: '0 0 ' + W + ' ' + H, class: 'ch', role: 'img', 'aria-label': 'The natural frequencies of the blade against the rotor speed, both over Ω_ref = 109.12 rad/s: each named mode joined over the speeds, with the rays of one to fifteen per revolution. A table of the numbers follows the figure.' }, host);
    const fit = () => { const w = svg.getBoundingClientRect().width; if (w > 0) svg.style.setProperty('--k', (w / W).toFixed(3)); };
    fit();
    if (window.ResizeObserver) new ResizeObserver(fit).observe(svg);
    const g = node('g', {}, svg);
    for (let y = 0; y <= Y1; y += 2) { node('line', { x1: M.l, x2: M.l + pw, y1: sy(y), y2: sy(y), class: 'grid' }, g); text(g, M.l - 8, sy(y) + 4, String(y), 'tick end'); }
    for (let x = 0; x <= X1 + 1e-9; x += 0.2) { const xx = sx(+x.toFixed(1)); node('line', { x1: xx, x2: xx, y1: M.t + ph, y2: M.t + ph + 5, class: 'tickmark' }, g); text(g, xx, M.t + ph + 19, String(+x.toFixed(1)), 'tick mid'); }
    node('line', { x1: M.l, x2: M.l + pw, y1: M.t + ph, y2: M.t + ph, class: 'base' }, g);
    node('line', { x1: M.l, x2: M.l, y1: M.t, y2: M.t + ph, class: 'base' }, g);
    text(g, M.l + pw / 2, H - 8, 'Ω/Ω_ref, the rotor speed', 'axlabel mid');
    const yl = text(g, 16, M.t + ph / 2, 'ω/Ω_ref, the natural frequency', 'axlabel mid');
    yl.setAttribute('transform', 'rotate(-90 16 ' + (M.t + ph / 2) + ')');
    const rev = node('g', { class: 'fan-rev' }, svg);
    for (let n = 1; n <= 15; n++) {
      const xe = Math.min(X1, Y1 / n);
      node('line', { x1: sx(0), y1: sy(0), x2: sx(xe), y2: sy(n * xe) }, rev);
      if (xe === X1) text(rev, sx(X1) + 4, sy(n * X1) + 4, n + '/rev', 'reflabel');
      else if (n === 12 || n === 15) text(rev, sx(xe), M.t - 6, n + '/rev', 'reflabel mid');
    }
    const by = {};
    done.forEach(s => s.modes.forEach(m => { if (m.f <= Y1) (by[m.name] = by[m.name] || { name: m.name, kind: kindOf(m.name), pts: [] }).pts.push([s.ratio, m.f]); }));
    const branches = Object.values(by).filter(b => KIND[b.kind]).map(b => ({ ...b, pts: b.pts.sort((p, q) => p[0] - q[0]) }));
    // the model of the program's terms beneath the recorded sweep, dashed and clipped to the plot (hart_blade_model.py)
    const model = view !== 'sweep' && RECORDED.model ? RECORDED.model.curves.filter(m => branches.some(b => b.name === m.name)) : [];
    if (model.length) {
      const cp = node('clipPath', { id: 'fs-clip' }, node('defs', {}, svg));
      node('rect', { x: M.l, y: M.t, width: pw, height: ph }, cp);
      const gm = node('g', { 'clip-path': 'url(#fs-clip)' }, svg);
      model.forEach(m => node('path', { d: m.pts.filter(p => p[0] <= X1).map((p, i) => (i ? 'L' : 'M') + sx(p[0]).toFixed(1) + ',' + sy(p[1]).toFixed(1)).join(''), class: 'line dash fs-model s' + KIND[kindOf(m.name)].c }, gm));
      svg.setAttribute('aria-label', svg.getAttribute('aria-label').replace('. A table', ', and the model of the program\'s terms dashed. A table'));
    }
    const labels = [];
    branches.forEach(b => {
      const c = KIND[b.kind].c;
      node('path', { d: b.pts.map((p, i) => (i ? 'L' : 'M') + sx(p[0]).toFixed(1) + ',' + sy(p[1]).toFixed(1)).join(''), class: 'line s' + c }, svg);
      const gg = node('g', {}, svg);
      b.pts.forEach(p => marker(gg, b.kind, sx(p[0]), sy(p[1]), 3.4, 'mk s' + c));
      const last = b.pts[b.pts.length - 1];
      labels.push({ x: sx(last[0]) + 7, y: sy(last[1]) + 4, text: b.name });
    });
    // the labels beside the last speed of each branch, moved apart where they would meet
    labels.sort((a, b) => a.y - b.y);
    for (let k = 1; k < labels.length; k++) if (Math.abs(labels[k].x - labels[k - 1].x) < 60 && labels[k].y - labels[k - 1].y < 13) labels[k].y = labels[k - 1].y + 13;
    labels.forEach(l => text(svg, l.x, l.y, l.text, 'dlabel vf-halo'));
    if (!done.length) text(svg, M.l + pw / 2, M.t + ph / 2, view === 'sweep' ? 'The frequencies appear here as each run ends.' : 'No recorded frequencies.', 'reflabel mid');
    const present = FAMILIES.filter(k => branches.some(b => b.kind === k));
    const lg = document.createElement('div');
    lg.className = 'legend';
    lg.innerHTML = present.map(k => '<span>' + keySvg(k) + ' ' + (k === 'rigid' ? 'rigid body' : k) + '</span>').join('') +
      (model.length ? '<span><svg viewBox="0 0 26 10" width="26" height="10" aria-hidden="true"><line x1="1" y1="5" x2="25" y2="5" class="fan-modelkey"/></svg> the model of the program\'s terms</span>' : '') +
      '<span><svg viewBox="0 0 26 10" width="26" height="10" aria-hidden="true"><line x1="1" y1="9" x2="25" y2="1" class="fan-revkey"/></svg> n per revolution</span>';
    fig.querySelector('.frame').insertBefore(lg, host);
    // hover: the modes at the speed nearest the pointer
    const tip = document.createElement('div');
    tip.className = 'tip';
    host.appendChild(tip);
    const cross = node('line', { class: 'cross', x1: -99, x2: -99, y1: M.t, y2: M.t + ph }, svg);
    const ov = node('rect', { x: M.l, y: M.t, width: pw, height: ph, class: 'overlay' }, svg);
    ov.addEventListener('pointermove', ev => {
      if (!done.length) return;
      const p = svg.createSVGPoint(); p.x = ev.clientX; p.y = ev.clientY;
      const x = p.matrixTransform(svg.getScreenCTM().inverse()).x;
      const s = done.reduce((a, b) => (Math.abs(sx(b.ratio) - x) < Math.abs(sx(a.ratio) - x) ? b : a));
      cross.setAttribute('x1', sx(s.ratio)); cross.setAttribute('x2', sx(s.ratio));
      tip.innerHTML = '<b>Ω/Ω_ref = ' + s.ratio + '</b> (' + sig(s.speed || s.ratio * OMEGA_REF, 6) + ' rad/s)<table><tr><th>mode</th><th>ω/Ω_ref</th><th>Hz</th></tr>' +
        s.modes.map(m => '<tr><td><span class="sw s' + (KIND[kindOf(m.name)] || KIND.flap).c + '"></span>' + esc(m.name) + '</td><td>' + m.f.toFixed(4) + '</td><td>' + (m.omega / (2 * Math.PI)).toFixed(2) + '</td></tr>').join('') + '</table>';
      tip.style.display = 'block';
      const rr = host.getBoundingClientRect();
      let left = ev.clientX - rr.left + 16;
      if (left + tip.offsetWidth > rr.width) left = ev.clientX - rr.left - tip.offsetWidth - 16;
      tip.style.left = Math.max(0, left) + 'px';
      tip.style.top = Math.max(0, Math.min(rr.height - tip.offsetHeight, ev.clientY - rr.top - tip.offsetHeight / 2)) + 'px';
    });
    ov.addEventListener('pointerleave', () => { tip.style.display = 'none'; cross.setAttribute('x1', -99); cross.setAttribute('x2', -99); });
    table(speeds);
    caption(speeds, done);
  }
  function table(speeds) {
    let t = '<thead><tr><th>Ω/Ω_ref</th><th>Ω, rad/s</th><th>run</th><th>mode</th><th>ω/Ω_ref</th><th>ω, rad/s</th><th>Hz</th><th>halves or residual</th></tr></thead><tbody>';
    speeds.forEach(s => {
      if (!s.modes || !s.modes.length) { const why = s.refused || (Array.isArray(s.modes) ? 'no natural frequency read below 16 per revolution' : s.id ? 'running' : 'not run yet'); t += '<tr><td>' + s.ratio + '</td><td>' + sig(s.speed, 6) + '</td><td>' + esc(s.id || '—') + '</td><td style="text-align:left" colspan="5">' + esc(why) + '</td></tr>'; return; }
      s.modes.forEach((m, k) => {
        const h = Array.isArray(m.halves) ? Math.max(...m.halves.map(v => (v === null ? NaN : v))) : Number.isFinite(m.residual) ? m.residual : NaN;
        t += '<tr><td>' + (k ? '' : s.ratio) + '</td><td>' + (k ? '' : sig(s.speed, 6)) + '</td><td>' + (k ? '' : esc(s.id || '—')) + '</td><td style="text-align:left">' + esc(m.name) + '</td><td>' + m.f.toFixed(5) + '</td><td>' + m.omega.toFixed(2) + '</td><td>' + (m.omega / (2 * Math.PI)).toFixed(2) + '</td><td>' + (Number.isFinite(h) ? h.toExponential(1) : '—') + '</td></tr>';
      });
    });
    byId('fs-table').querySelector('table').innerHTML = t + '</tbody>';
  }
  function caption(speeds, done) {
    const c = byId('fs-caption'), title = byId('fs-title');
    if (view === 'sweep' && sweep) {
      const b = sweep.blade;
      title.textContent = 'Your sweep: the natural frequencies of the blade against the rotor speed';
      c.textContent = 'The sweep of this browser, started ' + new Date(sweep.started).toLocaleString('en-IN') + ' (' + sweep.status + '): ' + done.length + ' of ' + speeds.length +
        ' speeds with natural frequencies. The blade is clamped at its cap\'s outer face, ' + sig(ROOT, 3) + ' m, to its tip at ' + sig(b.tip, 4) + ' m, ' +
        (b.strips > 1 ? 'with the ' + b.strips + ' strips of Set up' : 'chord ' + sig(b.chord[0][0], 4) + ' m and thickness ' + sig(b.thickness[0][0], 4) + ' m') +
        ', density ' + sig(b.density, 5) + ' kg/m³, modulus ' + sig(b.modulus / 1e9, 4) + ' GPa and Poisson\'s ratio ' + sig(b.poisson, 3) + '; ' + b.laws + ' laws, ' + b.method + ' on ' + b.span_points + ' span points' +
        (b.laws === 'generated' ? ', the section warped as a thin strip, so that its torsion constant is c t³/3' : ', the torsion constant Saint-Venant\'s series to first order, (1 − 0.63 t/c) c t³/3') + '. Both axes are over Ω_ref = 109.12 rad/s.';
      return;
    }
    title.textContent = RECORDED.title;
    c.textContent = RECORDED.caption;
  }

  // ---------------- the state of the tab ----------------
  function ui() {
    const has = !!sweep;
    byId('fs-run').hidden = running;
    byId('fs-stop').hidden = !running;
    byId('fs-continue').hidden = running || !has || sweep.status === 'done' || !mcp;
    byId('fs-views').hidden = !has;
    byId('fs-view-recorded').setAttribute('aria-pressed', view === 'recorded' ? 'true' : 'false');
    byId('fs-view-sweep').setAttribute('aria-pressed', view === 'sweep' ? 'true' : 'false');
    if (!running) byId('fs-bar').hidden = true;
    plan();
  }
  function init() {
    bindForm();
    byId('fs-run').addEventListener('click', () => runSweep(false));
    byId('fs-continue').addEventListener('click', () => runSweep(true));
    byId('fs-stop').addEventListener('click', stop);
    byId('fs-view-recorded').addEventListener('click', () => { view = 'recorded'; ui(); draw(); });
    byId('fs-view-sweep').addEventListener('click', () => { if (sweep) { view = 'sweep'; ui(); draw(); } });
    if (sweep && sweep.status === 'running') sweep.status = 'stopped';     // the page closed while it went
    ui(); draw();
    (async () => {
      try { mcp = window.claude && typeof window.claude.use === 'function' ? await window.claude.use('mcp') : null; } catch (e) { mcp = null; }
      if (!mcp) { note('This view cannot reach the ' + SERVER + ' connector, so it shows the recorded sweep and runs none.'); ui(); return; }
      try {
        const s = await call('program_setup', { program: PROGRAM });
        if (s && s.limits) limits = s.limits;
        note('The connector is ready. Run the sweep starts one run a speed, in turn' + (s && s.installed ? ', with the program installed at ' + s.installed : '') + '.');
      } catch (e) {
        note('The connector did not reply: ' + ((e && e.message) || e));
      }
      ui();
    })();
  }
  init();
  document.addEventListener('fan-shown', draw);
})();
