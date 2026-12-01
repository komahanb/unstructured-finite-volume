// The check of the designer's NURBS core (designer_nurbs_core.js): with unit weights at the Greville abscissae it
// reproduces the B-spline of page v46, whose functions are copied below as they were; rational curves of degrees 1
// to 3 against an independent trapezoid rule and central differences; the exact quarter circle; the form in JSON.
//     node check_nurbs_core.js
const fs = require('fs'), path = require('path');
  function bsKnots(m) {
    const p = Math.min(2, m - 1), K = [];
    for (let i = 0; i <= p; i++) K.push(0);
    for (let j = 1; j < m - p; j++) K.push(j / (m - p));
    for (let i = 0; i <= p; i++) K.push(1);
    return { p, K };
  }
  function bsBasis(u, m) {
    const { p, K } = bsKnots(m), N = new Array(m).fill(0), left = [0], right = [0], v = [1];
    let s = p;
    while (s < m - 1 && u >= K[s + 1]) s++;
    for (let j = 1; j <= p; j++) {
      left[j] = u - K[s + 1 - j]; right[j] = K[s + j] - u;
      let saved = 0;
      for (let r = 0; r < j; r++) { const t = v[r] / (right[r + 1] + left[j - r]); v[r] = saved + right[r + 1] * t; saved = left[j - r] * t; }
      v[j] = saved;
    }
    for (let j = 0; j <= p; j++) N[s - p + j] = v[j];
    return N;
  }
  const bsGreville = m => { const { p, K } = bsKnots(m); return Array.from({ length: m }, (_, i) => { let t = 0; for (let j = 1; j <= p; j++) t += K[i + j]; return t / p; }); };
  const bsValue = (cp, u) => bsBasis(u, cp.length).reduce((t, v, i) => t + v * cp[i], 0);
  // the mean of each function over each of n strips: three Gauss points on each piece between knots, exact for
  // the quadratics
  const bsCache = new Map();
  function bsMeans(n, m) {
    const key = n + ':' + m;
    if (bsCache.has(key)) return bsCache.get(key);
    const { K } = bsKnots(m), inner = [...new Set(K)].filter(x => x > 0 && x < 1);
    const G = [-Math.sqrt(0.6), 0, Math.sqrt(0.6)], W = [5 / 9, 8 / 9, 5 / 9];
    const A = Array.from({ length: n }, (_, k) => {
      const a = k / n, b = (k + 1) / n, cuts = [a, ...inner.filter(x => x > a && x < b), b], row = new Array(m).fill(0);
      for (let j = 0; j + 1 < cuts.length; j++) {
        const h = (cuts[j + 1] - cuts[j]) / 2, mid = (cuts[j + 1] + cuts[j]) / 2;
        G.forEach((g, q) => bsBasis(mid + h * g, m).forEach((v, i) => { row[i] += W[q] * h * v; }));
      }
      return row.map(v => v * n);
    });
    bsCache.set(key, A);
    return A;
  }
  // the points whose strip means are nearest the strips s, by least squares: the normal equations, m at most 12
  function bsFit(s, m) {
    const A = bsMeans(s.length, m), M = Array.from({ length: m }, () => new Array(m + 1).fill(0));
    A.forEach((row, k) => row.forEach((a, i) => { if (!a) return; row.forEach((b, j) => { M[i][j] += a * b; }); M[i][m] += a * s[k]; }));
    for (let c = 0; c < m; c++) {
      let p = c;
      for (let r = c + 1; r < m; r++) if (Math.abs(M[r][c]) > Math.abs(M[p][c])) p = r;
      [M[c], M[p]] = [M[p], M[c]];
      for (let r = c + 1; r < m; r++) { const f = M[r][c] / M[c][c]; for (let j = c; j <= m; j++) M[r][j] -= f * M[c][j]; }
    }
    const x = new Array(m).fill(0);
    for (let r = m - 1; r >= 0; r--) { let t = M[r][m]; for (let j = r + 1; j < m; j++) t -= M[r][j] * x[j]; x[r] = t / M[r][r]; }
    return x;
  }


// the core's names declared at the top of this module: a const made inside eval stays inside it
eval(fs.readFileSync(path.join(__dirname, 'designer_nurbs_core.js'), 'utf8').replace(/^  const /gm, '  var '));

const assert = (c, m) => { if (!c) { console.log('FAIL', m); process.exitCode = 1; } };
const maxd = (A, B) => { let d = 0; A.forEach((r, k) => (Array.isArray(r) ? r : [r]).forEach((v, i) => { d = Math.max(d, Math.abs(v - (Array.isArray(B[k]) ? B[k][i] : B[k]))); })); return d; };
let worst = 0;
// 1. the regression gate: unit weights at the Greville abscissae give the B-spline's strip means and fit
for (let m = 3; m <= 12; m++) {
  const p = Math.min(2, m - 1), K = nbKnots(m, p), cv = { p, K, x: nbGreville(K, m, p), y: new Array(m).fill(0), w: new Array(m).fill(1) };
  const dA = maxd(nbMatrix(cv, 32), bsMeans(32, m));
  const strips = Array.from({ length: 32 }, (_, k) => 0.16 - 0.08 * (k + 0.5) / 32 + 0.01 * Math.sin(k));
  const dF = maxd(nbFit(cv, strips), bsFit(strips, m));
  const dK = maxd(K, bsKnots(m).K), dG = maxd(cv.x, bsGreville(m));
  worst = Math.max(worst, dA, dF, dK, dG);
  console.log('m=' + m + ' p=' + p + '  matrix ' + dA.toExponential(2) + '  fit ' + dF.toExponential(2) + '  knots ' + dK.toExponential(1) + '  greville ' + dG.toExponential(1));
}
console.log('regression gate, the largest difference:', worst.toExponential(2)); assert(worst < 1e-12, 'regression gate');
// 2. a rational curve: rows sum to one, weights scale-free, the means against a fine trapezoid rule over the span
const brute = (cv, n, N) => Array.from({ length: n }, (_, k) => { const a = nbU(cv, k / n), b = nbU(cv, (k + 1) / n); let t = 0, prev = nbAt(cv, a); for (let j = 1; j <= N; j++) { const P = nbAt(cv, a + (b - a) * j / N); t += (P.y + prev.y) / 2 * (P.x - prev.x); prev = P; } return t * n; });
const fd = cv => { let d = 0; for (let j = 1; j < 200; j++) { const u = j / 200, h = 1e-6, P = nbAt(cv, u); if (cv.K.some(k => Math.abs(k - u) < 1e-4)) continue; d = Math.max(d, Math.abs(P.dx - (nbAt(cv, u + h).x - nbAt(cv, u - h).x) / (2 * h)), Math.abs(P.dy - (nbAt(cv, u + h).y - nbAt(cv, u - h).y) / (2 * h))); } return d; };
for (const p of [1, 2, 3]) {
  const m = 7, K = nbKnots(m, p), cv = { p, K, x: [0, 0.1, 0.3, 0.45, 0.7, 0.85, 1], y: [0.15, 0.2, 0.12, 0.18, 0.09, 0.11, 0.08], w: [1, 3, 0.4, 1.7, 0.6, 5, 1] };
  const A = nbMatrix(cv, 32), rows = Math.max(...A.map(r => Math.abs(r.reduce((t, v) => t + v, 0) - 1)));
  const scaled = Object.assign({}, cv, { w: cv.w.map(v => v * 7.3) }), dS = maxd(nbMeans(scaled, 32), nbMeans(cv, 32));
  const dB = maxd(nbMeans(cv, 32), brute(cv, 32, 20000)), dD = fd(cv);
  console.log('p=' + p + ' rational: rows sum to 1 within ' + rows.toExponential(1) + ', scaled weights ' + dS.toExponential(1) + ', against the trapezoid rule ' + dB.toExponential(2) + ', derivative against central differences ' + dD.toExponential(1));
  assert(rows < 1e-9 && dS < 1e-12 && dB < 1e-8 && dD < 1e-6, 'rational p=' + p);
  // the fit reproduces a curve's own means
  const y0 = cv.y.slice(), fit = nbFit(Object.assign({}, cv), nbMeans(cv, 32)); assert(maxd(fit, y0) < 1e-9, 'fit of own means p=' + p);
  console.log('     the fit of its own means returns its values within ' + maxd(fit, y0).toExponential(1));
  // x increases along u
  let prevx = -1, mono = true; for (let j = 0; j <= 2000; j++) { const P = nbAt(cv, j / 2000); if (P.x < prevx - 1e-15 || P.dx < 0) mono = false; prevx = P.x; } assert(mono, 'x increases p=' + p);
}
// 3. the exact circle: points (0,0), (0,1), (1,1) of weights 1, 1/sqrt 2, 1 are a quarter of the unit circle about (1, 0)
{
  const cv = { p: 2, K: [0, 0, 0, 1, 1, 1], x: [0, 0, 1], y: [0, 1, 1], w: [1, Math.SQRT1_2, 1] };
  let dc = 0; for (let j = 0; j <= 100; j++) { const P = nbAt(cv, j / 100); dc = Math.max(dc, Math.abs((P.x - 1) ** 2 + P.y ** 2 - 1)); }
  const F = x => { const s = x - 1; return (s * Math.sqrt(1 - s * s) + Math.asin(s)) / 2; };
  const exact = Array.from({ length: 32 }, (_, k) => (F((k + 1) / 32) - F(k / 32)) * 32);
  const dm = maxd(nbMeans(cv, 32), exact);
  console.log('circle: on the circle within ' + dc.toExponential(1) + ', strip means against the exact ' + dm.toExponential(2));
  assert(dc < 1e-14 && dm < 1e-9, 'circle');
}
// 4. the form in JSON, read back
{
  const p = 2, K = nbKnots(6, p), cv = { p, K, x: [0, 0.15, 0.4, 0.6, 0.8, 1], y: [0.15, 0.2, 0.12, 0.18, 0.09, 0.1], w: [1, 2, 0.5, 1, 1.5, 1] };
  const form = nbForm(cv, 0.44, 1.56), back = nbRead(form, p, 'chord', 0.44, 2.0, 0.02, 0.5);
  console.log('form read back: x ' + maxd(back.x, cv.x).toExponential(1) + ', y ' + maxd(back.y, cv.y).toExponential(1) + ', w ' + maxd(back.w, cv.w).toExponential(1));
  assert(maxd(back.x, cv.x) < 1e-6 && maxd(back.y, cv.y) < 1e-6, 'form');
  const bad = [ [{ points: [[0.44, 0.1], [1, 0.1]], weights: [1, 1] }, 'too few'], [Object.assign({}, form, { weights: form.weights.map((v, i) => i === 2 ? -1 : v) }), 'weight'],
    [Object.assign({}, form, { points: form.points.map((q, i) => i === 0 ? [0.5, q[1]] : q) }), 'root'], [Object.assign({}, form, { knots: [0, 0, 0.2, 0.4, 0.6, 0.8, 1, 1, 1] }), 'clamped'],
    [Object.assign({}, form, { knots: [0, 0, 0, 0, 0.5, 0.8, 1, 1, 1] }), 'inner at 0'], [Object.assign({}, form, { points: form.points.map((q, i) => i === 2 ? [0.6, q[1]] : q) }), 'order'] ];
  bad.forEach(([o, why]) => { let msg = ''; try { nbRead(o, p, 'chord', 0.44, 2.0, 0.02, 0.5); } catch (e) { msg = e.message; } console.log('  refused (' + why + '): ' + msg); assert(msg, 'refuse ' + why); });
}
// 5. the cost of one matrix of 12 points, cubic, rational
{ const p = 3, K = nbKnots(12, p), cv = { p, K, x: nbGreville(K, 12, p), y: new Array(12).fill(0.1), w: Array.from({ length: 12 }, (_, i) => 1 + (i % 3)) };
  const t0 = process.hrtime.bigint(); for (let r = 0; r < 20; r++) nbMatrix(cv, 32); console.log('one matrix, 12 cubic points: ' + (Number(process.hrtime.bigint() - t0) / 20e6).toFixed(2) + ' ms'); }
