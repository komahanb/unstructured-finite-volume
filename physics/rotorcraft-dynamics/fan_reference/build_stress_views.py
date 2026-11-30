"""Roadmap item 4 on the rotorcraft page: the flexible blade in the assembly drawn with its strips' chords and
thicknesses, coloured by its von Mises stress, inside the outline of its airfoil; and a Results view of the records the
install of 30 November 2026 added (the stress at the six points of each section, the loads of the air along the span and
the pitch of each cap). Also the page's evaluator of the blade element reads the run's root and tip.

    import build_stress_views; s = build_stress_views.apply(s)"""


def apply(s):
    def once(old, new):
        nonlocal s
        assert s.count(old) == 1, (old[:90], s.count(old))
        s = s.replace(old, new)

    # ---- the scene's bar: the colour of the blade and its airfoil
    once('<button type="button" class="btn quiet" id="rv-reset">Reset the view</button><span id="rv-scene-note" class="hint" aria-live="polite"></span></div>',
         '<label>Colour <select id="rv-colour"><option value="field">the field chosen under Fields</option><option value="stress">the stress over its bound</option></select></label>'
         '<label class="rv-check"><input type="checkbox" id="rv-airfoil" checked> the airfoil</label>'
         '<button type="button" class="btn quiet" id="rv-reset">Reset the view</button><span id="rv-scene-note" class="hint" aria-live="polite"></span></div>\n'
         '<div id="rv-colour-key" class="rv-key" hidden></div>')
    # ---- the views: one more
    once('<div id="rv-structure" class="rv-view" hidden></div>', '<div id="rv-structure" class="rv-view" hidden></div>\n<div id="rv-stress" class="rv-view" hidden></div>')
    once('aria-pressed="false">Structure</button>', 'aria-pressed="false">Structure</button><button type="button" data-view="stress" aria-pressed="false">Loads and stress</button>')
    once("['scene', 'fields', 'motion', 'functions', 'march', 'monitors', 'structure'].forEach(v => { byId('rv-' + v).hidden = v !== st.view; });",
         "['scene', 'fields', 'motion', 'functions', 'march', 'monitors', 'structure', 'stress'].forEach(v => { byId('rv-' + v).hidden = v !== st.view; });")
    # ---- the state
    once("shape: 'carpet', scale: 0, trace: '', of: '', qty: 'position' };",
         "shape: 'carpet', scale: 0, trace: '', of: '', qty: 'position', colour: 'field', airfoil: true, node: {}, statistic: 'greatest' };")
    # ---- the section, the planform and the stress, at the level of the results (the scene and the views read them)
    once('  // ---------------- state ----------------\n', SHARED + '\n  // ---------------- state ----------------\n')
    # ---- the scene: the blade by stations of its strips, a ring of six points, and the airfoil's skin
    a = s.index('    // a flexible blade: stations along the span, each a section of four corners, moved by the field\n')
    b = s.index('      return { g, rootC, tipC, chord, thick, L, F };\n    }\n', a) + len('      return { g, rootC, tipC, chord, thick, L, F };\n    }\n')
    s = s[:a] + FLEXIBLE + s[b:]
    once("""        const fl = flexible(F, sc.boxes.slice(8 * k, 8 * k + 8));
        const m = new T.Mesh(fl.g, new T.MeshStandardMaterial({ vertexColors: true, roughness: 0.55, metalness: 0.05, side: T.DoubleSide }));
        m.matrixAutoUpdate = false;
        m.userData = { body: 'blade_' + F.blade };
        world.add(m);
        blades.push({ m, fl, host: r.bodies[F.host], F });""",
         """        const box = sc.boxes.slice(8 * k, 8 * k + 8), S = stressOf(r, F);
        const fl = flexible(F, box, planform(d, r, F, box), S);
        const m = new T.Mesh(fl.g, new T.MeshStandardMaterial({ vertexColors: true, roughness: 0.55, metalness: 0.05, side: T.DoubleSide }));
        m.matrixAutoUpdate = false;
        m.userData = { body: 'blade_' + F.blade };
        world.add(m);
        // the airfoil's skin, translucent and drawn after the opaque bodies, so that the coloured section shows through it
        const skin = new T.Mesh(fl.skin, new T.MeshStandardMaterial({ color: blade, transparent: true, opacity: 0.2, depthWrite: false, roughness: 0.5, metalness: 0, side: T.DoubleSide }));
        skin.matrixAutoUpdate = false;
        skin.renderOrder = 1;
        world.add(skin);
        blades.push({ m, fl, host: r.bodies[F.host], F, skin, S });""")
    a = s.index('    function deflect({ m, fl, host: H, F }, i, f) {\n')
    b = s.index('      m.geometry.computeVertexNormals();\n    }\n', a) + len('      m.geometry.computeVertexNormals();\n    }\n')
    s = s[:a] + DEFLECT + s[b:]
    # the key of the colours, whenever the scene is shown or the colour changes
    once("        byId('rv-scene-note').textContent = '';\n        resize();\n        api.update();",
         "        byId('rv-scene-note').textContent = '';\n        colourKey();\n        resize();\n        api.update();")
    once("    api.retrace = function () { if (api.ready) { drawTrace(); api.update(); } };",
         "    api.retrace = function () { if (api.ready) { drawTrace(); api.update(); } };\n" + KEY)
    once("    byId('rv-reset').addEventListener('click', () => scene.reframe());",
         "    byId('rv-reset').addEventListener('click', () => scene.reframe());\n"
         "    byId('rv-colour').addEventListener('change', ev => { st.colour = ev.target.value; if (scene.ready) { scene.colourKey(); scene.update(); } });\n"
         "    byId('rv-airfoil').addEventListener('change', ev => { st.airfoil = ev.target.checked; if (scene.ready) scene.update(); });")
    # ---- the view of the loads and the stress
    once("""    } else {
      const mons = r.of('monitor');""", """    } else if (which === 'stress') {
      parts.push(stressView(r, d, fig, pickers));
    } else {
      const mons = r.of('monitor');""")
    once('  function azimuthAxis(a) {\n', VIEW + '  function azimuthAxis(a) {\n')
    # ---- the evaluator of the blade element: the run's root and tip, which the program declares since 30 November 2026
    old = """    const R = G.tip, span = G.tip - G.root;"""
    assert s.count(old) == 1, s.count(old)
    s = s.replace(old, """    const root = fin(values.root) && values.root >= 0 ? values.root : G.root, tip = fin(values.tip) && values.tip > root ? values.tip : G.tip;
    const R = tip, span = tip - root;""")
    once("      const c = chordList[Math.min(n - 1, Math.max(0, Math.floor((r - G.root) / span * n)))];",
         "      const c = chordList[Math.min(n - 1, Math.max(0, Math.floor((r - root) / span * n)))];")
    once("      const p = at(G.root + L * (j + 0.5 + 0.5 * s)), w = rule.w[i] * L / 2;",
         "      const p = at(root + L * (j + 0.5 + 0.5 * s)), w = rule.w[i] * L / 2;")
    once("    return { T, P: Pi + P0, Pi, P0, balance: largest, points, at, Om, R, A: Math.PI * R * R, rule: rule.x.length };",
         "    return { T, P: Pi + P0, Pi, P0, balance: largest, points, at, Om, R, root, A: Math.PI * R * R, rule: rule.x.length };")
    # ---- the styles
    once('</head>', '<style>\n' + CSS + '</style>\n</head>')
    return s


SHARED = r"""  // ---------------- the section, the planform and the stress of a flexible blade ----------------
  // The six points of a beam's section at which the program records the stress: the corners and the middles of its
  // upper and lower faces, across the chord (y) and through the thickness (z) as fractions of each, in the order of a
  // ring around the section.
  const RING = [[-0.5, -0.5], [0, -0.5], [0.5, -0.5], [0.5, 0.5], [0, 0.5], [-0.5, 0.5]];
  // The airfoil around it: the NACA 0012 of the strip's chord (the airfoil of the default drag polar), its trailing
  // edge closed, its leading edge at +y, the side toward which the hub turns the blade. It is drawn for orientation:
  // the program's beam takes the section as the solid rectangle of the chord and the thickness, so the rectangle
  // reaches the airfoil's leading and trailing edges. A ring from the trailing edge over the upper surface and back
  // under the lower, as (y, z) over the chord.
  const AIRFOIL = (() => {
    const n = 12, up = [], lo = [];
    for (let i = 0; i <= n; i++) {
      const x = 0.5 * (1 - Math.cos((Math.PI * i) / n));
      const t = 0.6 * (0.2969 * Math.sqrt(x) - 0.126 * x - 0.3516 * x * x + 0.2843 * x ** 3 - 0.1036 * x ** 4);
      up.push([0.5 - x, t]); lo.push([0.5 - x, -t]);
    }
    return up.slice().reverse().concat(lo.slice(1, n));
  })();
  // the box of the blade of a field: the eight corners the scene records for it
  function boxOf(d, F) {
    const sc = d && d.scene, k = sc ? (sc.blades || []).findIndex(a => String(a) === String(F.blade)) : -1;
    return k >= 0 && sc.boxes ? sc.boxes.slice(8 * k, 8 * k + 8) : null;
  }
  // the planform of a flexible blade: the chord and the thickness of each strip of a beam's span, from the run's setup
  // record and, where the run found a design, from its coordinates; a plate and a solid keep the box of the scene
  function planform(d, r, F, c) {
    const box = { chord: Math.hypot(...K.sub(c[2], c[0])), thick: Math.hypot(...K.sub(c[4], c[0])) };
    const v = ((d && d.recs && d.recs.setup) || [])[0] || null;
    if (F.model !== 'beam' || !v) return { n: 1, chords: [box.chord], thicks: [box.thick], box, designed: false };
    const n = Number.isInteger(v.strips) && v.strips > 0 ? Math.min(64, v.strips) : 1;
    const x = r.of('design')[0] || null, az = String(F.blade), ks = Array.from({ length: n }, (_, k) => k + 1);
    const take = names => (x && Array.isArray(x.coordinates) && Array.isArray(x.thickness) && names.every(nm => x.coordinates.includes(nm)) ? names.map(nm => x.thickness[x.coordinates.indexOf(nm)]) : null);
    const point = (name, k, beyond) => (Array.isArray(v[name]) && Array.isArray(v[name][k]) && finite(v[name][k][0]) ? v[name][k][0] : beyond);
    const foundC = take(ks.map(k => 'c' + az + '_' + k)) || take(ks.map(k => 'c' + k));
    const foundH = take(ks.map(k => 'h' + az + '_' + k)) || take(ks.map(k => 'h' + k));
    // the generated laws give each strip of a beam its chord, a strip beyond the entry's points the default 0.121 m;
    // the written laws, the first point; each strip its thickness, beyond the points 0.02 m
    const chords = foundC || ks.map(k => (v.laws === 'generated' ? point('chord', k - 1, 0.121) : box.chord));
    const thicks = foundH || ks.map(k => point('thickness', k - 1, 0.02));
    return { n, chords, thicks, box, designed: !!(foundC || foundH) };
  }
  // the stress record of a beam: the von Mises stress at the six points of the section of each node of the span, its
  // greatest and its mean over the march and its value at the instant of the peak, with the bound ks_bound times the
  // yield stress under which the design keeps it
  function stressOf(r, F) {
    const x = r.of('stress').find(q => String(q.blade) === String(F.blade) && q.model === 'beam');
    if (!x || !Array.isArray(x.nodes) || !Array.isArray(x.section) || !Array.isArray(x.greatest)) return null;
    const v = ((D() && D().recs && D().recs.setup) || [])[0] || {};
    const kb = finite(v.ks_bound) ? v.ks_bound : 0.25;
    const ring = RING.map(([a, b]) => x.section.findIndex(p => Math.abs(p[0] - a) < 1e-9 && Math.abs(p[1] - b) < 1e-9));
    return { rec: x, s: x.nodes.map(p => (Array.isArray(p) ? p[0] : p)), ring, kb, bound: kb * x.yield, yield: x.yield };
  }
  // one statistic of the stress at the distance s from the root, at each point of the ring, linear between the nodes
  function stressAt(S, s, stat) {
    const xs = S.s, A = S.rec[stat] || S.rec.greatest, n = xs.length;
    const of = j => S.ring.map(i => (i >= 0 ? A[j][i] : NaN));
    if (s <= xs[0]) return of(0);
    if (s >= xs[n - 1]) return of(n - 1);
    let j = 0;
    while (j < n - 2 && xs[j + 1] < s) j++;
    const f = (s - xs[j]) / (xs[j + 1] - xs[j]), p = of(j), q = of(j + 1);
    return p.map((v, k) => v + f * (q[k] - v));
  }
  // a stress over its bound to one of six equal bands, the sequential half of the page's map from its neutral middle
  // (zero) to its darkest (the last sixth below the bound, and above it), so that the key's six equal swatches are exact
  const stressColour = x => Number.isFinite(x) ? map()[5 + Math.min(5, Math.floor(6 * Math.max(0, x)))] : [0.5, 0.5, 0.5];
  const rgbOf = c => 'rgb(' + c.map(v => Math.round(255 * v)).join(',') + ')';
"""

FLEXIBLE = r"""    // a flexible blade: stations along the span, each strip from its start to its end, both ends included, so that adjacent
    // strips of different chords meet in a step; each station a ring of the six points of the section, and a ring of
    // the airfoil around it
    function ringGeometry(ns, nr) {
      const g = new T.BufferGeometry(), idx = [];
      for (let j = 0; j < ns - 1; j++) for (let k = 0; k < nr; k++) {
        const a = j * nr + k, b = j * nr + ((k + 1) % nr), cc = (j + 1) * nr + ((k + 1) % nr), d = (j + 1) * nr + k;
        idx.push(a, d, cc, a, cc, b);
      }
      const e = (ns - 1) * nr;
      for (let k = 1; k < nr - 1; k++) { idx.push(0, k, k + 1); idx.push(e, e + k + 1, e + k); }
      g.setAttribute('position', new T.BufferAttribute(new Float32Array(ns * nr * 3), 3));
      g.setAttribute('color', new T.BufferAttribute(new Float32Array(ns * nr * 3), 3));
      g.setIndex(idx);
      return g;
    }
    function flexible(F, c, geo, S) {
      const mid = (a, b) => a.map((v, k) => (v + b[k]) / 2);
      const rootC = mid(mid(c[0], c[2]), mid(c[4], c[6])), tipC = mid(mid(c[1], c[3]), mid(c[5], c[7]));
      const ec = K.scale(K.sub(c[2], c[0]), 1 / geo.box.chord), eh = K.scale(K.sub(c[4], c[0]), 1 / geo.box.thick);
      const L = Math.hypot(...K.sub(tipC, rootC)), n = geo.n, m = Math.max(1, Math.ceil(120 / n)), stations = [];
      for (let k = 0; k < n; k++) for (let j = 0; j <= m; j++) stations.push({ s: (L * (k + j / m)) / n, c: geo.chords[k], h: geo.thicks[k] });
      // the greatest stress over its bound at each point of each station's ring, read once: the record is of the whole march
      const sig = S ? stations.map(q => stressAt(S, q.s, 'greatest').map(x => x / S.bound)) : null;
      return { g: ringGeometry(stations.length, RING.length), skin: ringGeometry(stations.length, AIRFOIL.length), rootC, tipC, ec, eh, L, F, stations, sig, geo };
    }
"""

DEFLECT = r"""    function deflect({ m, fl, host: H, F, skin }, i, f) {
      const pose = K.bodyAt(H, i, f);
      place(m, pose, H.r0);
      place(skin, pose, H.r0);
      skin.visible = !!st.airfoil;
      const pos = m.geometry.attributes.position.array, col = m.geometry.attributes.color.array, sp = skin.geometry.attributes.position.array;
      const ax = F.axes, a1 = ax[0], a2 = ax[1], a3 = ax[2];
      const at = n => { const s = sampler(F, n, 'primal'); return s ? s.at(st.t) : null; };
      const U = at('u'), V = at('v'), W = at('w'), P = at('phi');
      const byStress = st.colour === 'stress' && fl.sig;
      const S = byStress ? null : sampler(F, st.field, st.cls, st.design), lim = S ? S.lim : 1, cv = S ? S.at(st.t) : null;
      const k = st.scale || 1, nr = RING.length, na = AIRFOIL.length;
      fl.stations.forEach((q, j) => {
        const base = K.add(fl.rootC, K.scale(K.sub(fl.tipC, fl.rootC), q.s / fl.L));
        const u = U ? U(q.s) : 0, v = V ? V(q.s) : 0, w = W ? W(q.s) : 0, ph = P ? P(q.s) : 0;
        // the point (y, z) of the section, displaced by p = u a1 + (v - z phi) a2 + (w + y phi) a3, magnified
        const put = (arr, o, y, z) => {
          const X = K.add(K.add(base, K.scale(fl.ec, y)), K.scale(fl.eh, z));
          const p = K.add(K.add(K.scale(a1, u), K.scale(a2, v - z * ph)), K.scale(a3, w + y * ph));
          arr.set(K.add(X, K.scale(p, k)), o);
        };
        const rgb = byStress ? null : cv ? colour(cv(q.s) / lim) : [0.6, 0.6, 0.6];
        RING.forEach(([a, b], r) => {
          put(pos, 3 * (nr * j + r), a * q.c, b * q.h);
          col.set(byStress ? stressColour(fl.sig[j][r]) : rgb, 3 * (nr * j + r));
        });
        if (st.airfoil) AIRFOIL.forEach(([a, b], r) => put(sp, 3 * (na * j + r), a * q.c, b * q.c));
      });
      m.geometry.attributes.position.needsUpdate = true;
      m.geometry.attributes.color.needsUpdate = true;
      m.geometry.computeVertexNormals();
      if (st.airfoil) { skin.geometry.attributes.position.needsUpdate = true; skin.geometry.computeVertexNormals(); }
    }
"""

KEY = r"""    // the key of the colours by the stress: the six bands of the sequential half of the map, from zero to the bound
    function colourKey() {
      const key = byId('rv-colour-key'), b = blades.find(x => x.S);
      if (!key) return;
      const sel = byId('rv-colour');
      if (sel) { sel.querySelector('option[value="stress"]').disabled = !b; if (!b && st.colour === 'stress') { st.colour = 'field'; sel.value = 'field'; } }
      key.hidden = !(st.colour === 'stress' && b);
      if (key.hidden) return;
      const bands = map().slice(5).map(rgbOf), mpa = v => num(v / 1e6, 4) + ' MPa';
      key.innerHTML = '<span class="rv-key-end">0</span><span class="rv-key-bar" aria-hidden="true">' + bands.map(c => '<i style="background:' + c + '"></i>').join('') + '</span>' +
        '<span class="rv-key-end">' + mpa(b.S.bound) + ', the bound</span>' +
        '<span class="hint">The von Mises stress at the six points of each section, its greatest over the march, linear between the nodes of the span; ' +
        'six equal bands from zero to the bound, ks_bound ' + num(b.S.kb, 3) + ' times the yield stress ' + mpa(b.S.yield) + ', and a value above the bound takes the darkest.</span>';
    }
    api.colourKey = colourKey;
"""

VIEW = r"""  // ---------------- the loads of the air, the stress and the pitch of the caps ----------------
  // The records the install of 30 November 2026 added: of each flexible beam, the von Mises stress at the six points of
  // the section of each node of the span and the loads of the air at the same nodes; of each cap, its pitch at each instant.
  function stressView(r, d, fig, pickers) {
    const parts = [], v = ((d && d.recs && d.recs.setup) || [])[0] || {};
    const root = finite(v.root) ? v.root : 0.44, MPa = x => num(x / 1e6, 4) + ' MPa';
    const beams = r.fields.filter(F => F.model === 'beam').map(F => ({ F, S: stressOf(r, F), box: boxOf(d, F) })).filter(b => b.S && b.box);
    if (beams.length) {
      parts.push('<h3>The stress in the section</h3><p class="body">The program forms the failure index of a beam from the Green strain of its placement at six points of each section: the four corners and the middles of the upper and lower faces. ' +
        'Its record gives the von Mises stress there at each node of the span, the greatest and the mean over the march and the value at the instant of the peak. ' +
        'The section is drawn to scale, viewed from the tip toward the root with the leading edge to the right, inside the NACA 0012 of the same chord: the outline is for orientation, since the program takes the section as the solid rectangle of the chord and the thickness.</p>');
      beams.forEach(({ F, S, box }) => {
        const geo = planform(d, r, F, box), id = 'rs-' + (++figures), rec = S.rec, n = S.s.length;
        let peak = 0, at = [0, 0];
        rec.greatest.forEach((row, j) => row.forEach((x, i) => { if (x > peak) { peak = x; at = [j, i]; } }));
        if (!Number.isInteger(st.node[F.blade])) st.node[F.blade] = at[0];
        const where = i => { const p = rec.section[i]; return (p[1] > 0 ? 'upper' : 'lower') + ' face, ' + (p[0] > 0 ? 'leading corner' : p[0] < 0 ? 'trailing corner' : 'middle'); };
        parts.push('<figure id="' + id + '" class="live-ch rs-sec"><p class="fig-title">The section of the beam at ' + esc(String(F.blade)) + '°, its six points coloured by the stress</p>' +
          '<div class="rs-ctl"><label>node of the span <input type="range" min="0" max="' + (n - 1) + '" step="1" value="' + st.node[F.blade] + '" aria-label="The node of the span"></label><output aria-live="polite"></output>' +
          '<div class="seg" role="group" aria-label="The statistic">' + [['greatest', 'greatest over the march'], ['mean', 'mean over the march'], ['at_peak', 'at the instant of the peak']].map(([k, t]) =>
            '<button type="button" data-stat="' + k + '" aria-pressed="' + (k === st.statistic) + '">' + t + '</button>').join('') + '</div></div>' +
          '<div class="frame"><div class="plot"></div></div><figcaption>The greatest stress of the march is ' + MPa(peak) + ' at r = ' + num(root + S.s[at[0]], 4) + ' m, on the ' + where(at[1]) + ', at ' + num(rec.peak_angle, 4) + '° of azimuth. ' +
          'Each point bears its value; the colour is its band of six equal bands between zero and the bound, ' + MPa(S.bound) + ' (ks_bound ' + num(S.kb, 3) + ' times the yield stress ' + MPa(S.yield) + ').' +
          (geo.n > 1 ? ' The beam has ' + geo.n + ' strips' + (geo.designed ? ' as the design found them' : '') + '; the drawing keeps one scale along the span, so the section shrinks where the chord does.' : '') + '</figcaption></figure>');
        pickers.push(() => sectionDraw(id, F, S, geo, root));
        // along the span: the greatest of each face, the bound as a reference
        const face = sign => S.s.map((s, j) => [root + s, Math.max(...rec.section.map((p, i) => (Math.sign(p[1]) === sign ? rec.greatest[j][i] : -Infinity))) / 1e6]);
        const ticks = []; for (let t = Math.ceil(root * 5) / 5; t <= root + S.s[n - 1] + 1e-9; t += 0.2) ticks.push(+t.toFixed(2));
        parts.push(fig('The stress of the beam at ' + F.blade + '° along its span', { aria: 'The greatest von Mises stress of each face of the section over the march, along the span, with the bound.', height: 260,
          x: { label: 'r, the radius, m', name: 'r', min: root, max: root + S.s[n - 1], ticks, fmt: x => num(x, 4) + ' m' }, y: { label: 'MPa', fmt: x => num(x, 4) + ' MPa', tick: x => num(x, 3) },
          refs: [{ y: S.bound / 1e6, label: 'the bound, ' + MPa(S.bound) }],
          series: [{ name: 'the lower face', c: 1, pts: face(-1) }, { name: 'the upper face', c: 2, pts: face(1) }] },
          'The greatest over the march of the three points of each face, at each of the ' + n + ' nodes of the quadrature; the first node lies ' + num(1000 * S.s[0], 3) + ' mm from the root, so the stress at the root face itself is not recorded.'));
      });
    } else parts.push('<h3>The stress in the section</h3><p class="body">This report has no record of the stress: its blades are rigid, or its program was installed before 30 November 2026.</p>');
    // the loads of the air along the span
    const loads = r.of('loads');
    if (loads.length) {
      parts.push('<h3>The loads of the air along the span</h3>');
      loads.forEach(x => {
        const n = x.radius.length, ord = x.radius.map((_, j) => j).sort((p, q) => x.radius[p] - x.radius[q]), xs = ord.map(j => x.radius[j]);
        const q = (k, stat) => ord.map(j => (x[k + '_' + stat] || [])[j]);
        const lo = xs[0], hi = xs[n - 1], ticks = []; for (let t = Math.ceil(lo * 5) / 5; t <= hi + 1e-9; t += 0.2) ticks.push(+t.toFixed(2));
        const X = { label: 'r, the radius, m', name: 'r', min: Math.min(lo, root), max: hi, ticks, fmt: v => num(v, 4) + ' m' };
        let spread = 0;
        x.quantities.forEach(k => { const a = q(k, 'least'), b = q(k, 'greatest'), m = Math.max(...q(k, 'mean').map(Math.abs), 1e-300); a.forEach((v, j) => { spread = Math.max(spread, Math.abs(b[j] - v) / m); }); });
        const line = (k, c, name) => ({ name, c, pts: xs.map((r0, j) => [r0, q(k, 'mean')[j]]) });
        parts.push(fig('The loads on the beam at ' + x.blade + '°', { aria: 'The lift, the drag and the load on the lag per unit span, their means over the march, along the radius.', height: 260, x: X,
          y: { label: 'N/m', fmt: v => num(v, 5) + ' N/m', tick: v => num(v, 3) }, series: [line('lift', 1, "L′, the lift"), line('drag', 2, "D′, the drag"), line('lag', 3, 'the load on the lag')] },
          'Their means over the march at the ' + n + ' points of the quadrature; the least and the greatest over the march ' + (spread > 0 ? 'differ from the mean by ' + num(spread, 2) + ' of its largest value at most' : 'equal the mean at every point') + '.'));
        parts.push(fig('The angles of the beam at ' + x.blade + '°', { aria: 'The pitch, the angle of attack and the inflow angle of the blade element along the radius.', height: 240, x: X,
          y: { label: 'degrees', fmt: v => num(v, 5) + '°', tick: v => num(v, 3) }, series: [line('theta', 1, 'θ, the pitch'), line('alpha', 2, 'α, the angle of attack'), line('inflow', 3, 'λ/r̄, the inflow angle')] }, ''));
        const ck = loadsCheck(x, v, r, d);
        if (ck) parts.push('<p class="body">' + ck + '</p>');
      });
    } else parts.push('<h3>The loads of the air along the span</h3><p class="body">This report has no record of the loads of the air: its run takes no blade element, or its program was installed before 30 November 2026.</p>');
    // the pitch of the caps
    const pitch = r.of('pitch')[0];
    if (pitch && Array.isArray(pitch.angle)) {
      const ser = (pitch.blades || []).map((b, k) => ({ name: 'the cap at ' + b + '°', c: k + 1, pts: along(pitch.angle, pitch['pitch_' + b]) }));
      const big = Math.max(...ser.flatMap(s => s.pts.map(p => Math.abs(p[1] || 0))));
      parts.push('<h3>The pitch of the caps</h3>' + fig('The pitch of each cap over the march', { aria: 'The pitch of each blade\'s cap, read from its turning, at each instant.', height: 240, x: azimuthAxis(pitch.angle),
        y: { label: 'degrees', fmt: v => num(v, 5) + '°', tick: v => num(v, 3) }, series: ser },
        'The pitch the swashplate gives each cap, read from the cap\'s turning, at each instant; its largest size in this report is ' + num(big, 3) + '°.' +
        (big < 1e-4 ? ' The push rods are still, so the pitch is the turning the hub\'s flexibility allows, not a command.' : '')));
    } else parts.push('<h3>The pitch of the caps</h3><p class="body">This report has no record of the caps\' pitch: its program was installed before 30 November 2026.</p>');
    return parts.join('');
  }
  // the loads record against this page's evaluation of the program's formulas at the run's setup record, point by point
  function loadsCheck(x, v, r, d) {
    if (!v || v.aerodynamics !== 'blade_element' || !window.rotorAero) return '';
    if (v.blade_pitch === 'cap') return 'This run takes <code>blade_pitch</code> = cap, so the program adds each cap\'s pitch, which this page does not reconstruct; the loads are not checked point by point.';
    const des = r.of('design')[0] || null, ev = rotorAero.evaluate(v, rotorAero.chords(v, des, +x.blade), v['degree_' + x.blade]);
    const pts = ev.points.slice().sort((p, q) => p.r - q.r), ord = x.radius.map((_, j) => j).sort((p, q) => x.radius[p] - x.radius[q]);
    if (pts.length !== ord.length) return 'This page evaluates ' + pts.length + ' points of the quadrature and the record has ' + ord.length + ', so the loads are not checked point by point.';
    let dr = 0, dl = 0;
    pts.forEach((p, i) => { const j = ord[i]; dr = Math.max(dr, Math.abs(p.r - x.radius[j])); dl = Math.max(dl, Math.abs(p.Lp - x.lift_mean[j]) / Math.max(Math.abs(x.lift_mean[j]), 1e-300)); });
    return 'At the run\'s own setup record, this page\'s evaluation of the program\'s formulas (<code>rotorAero</code>) gives the same ' + pts.length + ' radii to ' + num(dr, 2) + ' m and the recorded L′ at each to a relative difference of ' + num(dl, 2) + ' at most: a check of code against code.';
  }
  // the section at one node: the rectangle of the strip's chord and thickness, hatched, inside its airfoil, and the six
  // points coloured by the stress, each with its value; a slider over the nodes and a choice of the statistic
  function sectionDraw(id, F, S, geo, root) {
    const fig = byId(id);
    if (!fig) return;
    const plot = fig.querySelector('.plot'), slider = fig.querySelector('input[type=range]'), out = fig.querySelector('output');
    const W = 760, H = 222, cx = W / 2, cy = 96, k = 560 / Math.max(...geo.chords), rec = S.rec, span = S.s[S.s.length - 1];
    const svg = node('svg', { viewBox: '0 0 ' + W + ' ' + H, class: 'ch rs', role: 'img', 'aria-label': 'The section of the beam at the chosen node: the rectangle of its chord and thickness inside the outline of a NACA 0012 airfoil, and the von Mises stress at its six points.' }, plot);
    const fit = () => { const w = svg.getBoundingClientRect().width; if (w > 0) svg.style.setProperty('--k', (w / W).toFixed(3)); };
    fit();
    if (window.ResizeObserver) new ResizeObserver(fit).observe(svg);
    const defs = node('defs', {}, svg), pat = node('pattern', { id: id + '-h', width: 6, height: 6, patternUnits: 'userSpaceOnUse', patternTransform: 'rotate(45)' }, defs);
    node('line', { x1: 0, y1: 0, x2: 0, y2: 6, class: 'rs-hatch' }, pat);
    const g = node('g', {}, svg);
    // the key: the six bands from zero to the bound
    const bands = map().slice(5).map(rgbOf), kx = W - 236, ky = H - 26;
    bands.forEach((c, i) => node('rect', { x: kx + 36 * i, y: ky, width: 34, height: 9, class: 'rs-sw', style: 'fill:' + c }, svg));
    text(svg, kx, ky - 5, '0', 'tick');
    text(svg, kx + 216, ky - 5, num(S.bound / 1e6, 3) + ' MPa', 'tick end');
    text(svg, 16, H - 16, 'leading edge →', 'reflabel');
    function draw() {
      const j = +slider.value, s = S.s[j], strip = Math.min(geo.n - 1, Math.floor((s / span) * geo.n * (1 - 1e-12)));
      const c = geo.chords[Math.max(0, strip)], h = geo.thicks[Math.max(0, strip)], A = rec[st.statistic] || rec.greatest;
      st.node[F.blade] = j;
      while (g.firstChild) g.removeChild(g.firstChild);
      const X = y => cx + y * k, Y = z => cy - z * k;
      node('path', { d: AIRFOIL.map((p, i) => (i ? 'L' : 'M') + X(p[0] * c).toFixed(1) + ',' + Y(p[1] * c).toFixed(1)).join('') + 'Z', class: 'rs-airfoil' }, g);
      node('rect', { x: X(-c / 2).toFixed(1), y: Y(h / 2).toFixed(1), width: (c * k).toFixed(1), height: Math.max(1, h * k).toFixed(1), class: 'rs-rect', style: 'fill:url(#' + id + '-h)' }, g);
      // each point with its value, those of the upper face above the airfoil and those of the lower face below
      const top = Y(0.06 * c) - 14, bottom = Y(-0.06 * c) + 24;
      rec.section.forEach((p, i) => {
        const x0 = X(p[0] * c), y0 = Y(p[1] * h), val = A[j][i], ratio = val / S.bound;
        const lx = Math.max(40, Math.min(W - 40, x0)), ly = p[1] > 0 ? Math.min(top, y0 - 16) : Math.max(bottom, y0 + 26);
        node('line', { x1: x0.toFixed(1), y1: y0.toFixed(1), x2: lx.toFixed(1), y2: (p[1] > 0 ? ly + 4 : ly - 14).toFixed(1), class: 'rs-lead' }, g);
        const t = text(g, lx, ly, num(val / 1e6, 4) + ' MPa', 'dlabel mid');
        t.setAttribute('class', 'dlabel mid');
        const dot = node('circle', { cx: x0.toFixed(1), cy: y0.toFixed(1), r: 7, class: 'rs-pt', style: 'fill:' + rgbOf(stressColour(ratio)) }, g);
        node('title', {}, dot).textContent = (p[1] > 0 ? 'the upper face' : 'the lower face') + ', y/c = ' + p[0] + ', z/h = ' + p[1] + ': ' + num(val / 1e6, 5) + ' MPa, ' + num(ratio, 3) + ' of the bound';
      });
      out.textContent = 'r = ' + num(root + s, 4) + ' m, node ' + (j + 1) + ' of ' + S.s.length + ', strip ' + (strip + 1) + ' of ' + geo.n + ': chord ' + num(c, 4) + ' m, thickness ' + num(h, 3) + ' m';
    }
    slider.addEventListener('input', draw);
    fig.querySelectorAll('button[data-stat]').forEach(b => b.addEventListener('click', () => {
      st.statistic = b.dataset.stat;
      fig.querySelectorAll('button[data-stat]').forEach(x => x.setAttribute('aria-pressed', String(x === b)));
      draw();
    }));
    draw();
  }
"""

CSS = """/* ---- item 4 of the plan: the stress of the section, the colour key of the scene ---- */
.rv-check { display: inline-flex; align-items: center; gap: 4px; }
.rv-key { display: flex; flex-wrap: wrap; align-items: center; gap: 4px 8px; margin: 6px 0 4px; font-family: var(--sans); font-size: 12.5px; color: var(--ink-2); }
.rv-key-bar { display: inline-flex; gap: 2px; } .rv-key-bar i { display: inline-block; width: 30px; height: 10px; border-radius: 2px; box-shadow: inset 0 0 0 1px var(--ink-2); }
.rv-key-end { font-variant-numeric: tabular-nums; }
.rv-key .hint { flex-basis: 100%; margin: 0; }
.rs-ctl { display: flex; flex-wrap: wrap; align-items: center; gap: 6px 14px; margin: 4px 0 8px; font-family: var(--sans); font-size: 13px; color: var(--ink-2); }
.rs-ctl input[type=range] { width: min(320px, 70vw); vertical-align: middle; }
.rs-ctl output { font-variant-numeric: tabular-nums; }
svg.rs { min-width: 0; }
.ch .rs-airfoil { fill: var(--surface); stroke: var(--ink-2); stroke-width: 1.4; }
.ch .rs-rect { stroke: var(--ink); stroke-width: 1.2; }
.rs-hatch { stroke: var(--muted); stroke-width: 1; }
.ch .rs-pt { stroke: var(--ink-2); stroke-width: 1; } .ch .rs-sw { stroke: var(--ink-2); stroke-width: 1; }
.ch .rs-lead { stroke: var(--muted); stroke-width: 0.8; }
"""
