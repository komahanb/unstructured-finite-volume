// The NURBS curves of the section presets NACA 0012 and NACA 23012 (section_presets.json): the formulas of Abbott
// and von Doenhoff, the thickness laid normal to the mean line, fitted by clamped cubic B-splines in the parameter s
// of the chord, x = s^2, from the leading edge, the point of least x, to the trailing edge; the fit's distance from
// the formula and the section's constants printed for 8 to 12 points, or 14 to 20 with the argument more.
//     node fit_sections.js <directory for the JSON of the chosen fits> [more]
const fs = require('fs'), path = require('path');
process.argv.splice(2, 0, '', '');
eval(fs.readFileSync(path.join(__dirname, 'designer_nurbs_core.js'), 'utf8') + '\n' + fs.readFileSync(path.join(__dirname, 'section_core.js'), 'utf8') + `
// NACA sections: the thickness laid normal to the mean line (Abbott and von Doenhoff), the points of the surface
// by the parameter s of the chord, x = s^2, so that the contour is smooth through the leading edge
const yt = (x, tau) => 5 * tau * (0.2969 * Math.sqrt(x) - 0.1260 * x - 0.3516 * x * x + 0.2843 * x ** 3 - 0.1015 * x ** 4);
const camber230 = x => { const m = 0.2025, k1 = 15.957; return x <= m ? [k1 / 6 * (x ** 3 - 3 * m * x * x + m * m * (3 - m) * x), k1 / 6 * (3 * x * x - 6 * m * x + m * m * (3 - m))] : [k1 * m ** 3 / 6 * (1 - x), -k1 * m ** 3 / 6]; };
const flat = x => [0, 0];
function surface(sigma, tau, mean) { // sigma < 0: the upper surface at s = -sigma; sigma >= 0: the lower at s = sigma
  const s = Math.abs(sigma), x = s * s, [yc, d] = mean(x), th = Math.atan(d), t = yt(x, tau), up = sigma < 0;
  return up ? [x - t * Math.sin(th), yc + t * Math.cos(th)] : [x + t * Math.sin(th), yc - t * Math.cos(th)];
}
// least squares of a clamped cubic B-spline on the given inner knots (unit weights) to samples [v, x, y]: the ends
// fixed at the first and last samples, and x of the second point equal to the first, so that the tangent at the
// leading edge is normal to the chord; the fixed values eliminated from the normal equations
function fitCurve(samples, inner) {
  const p = 3, K = [0, 0, 0, 0, ...inner, 1, 1, 1, 1], m = K.length - p - 1, cv = { p, K, x: [], y: [], w: new Array(m).fill(1) };
  const M = Array.from({ length: m }, () => new Array(m).fill(0)), bx = new Array(m).fill(0), by = new Array(m).fill(0);
  samples.forEach(([v, x, y]) => { const s = nbSpan(v, p, K, m), N = nbFuns(v, s, p, K); for (let a = 0; a <= p; a++) { const i = s - p + a; bx[i] += N[a] * x; by[i] += N[a] * y; for (let b = 0; b <= p; b++) M[i][s - p + b] += N[a] * N[b]; } });
  const first = samples[0], last = samples[samples.length - 1];
  const solveFixed = (b, fixed) => {
    const free = [...Array(m).keys()].filter(i => !(i in fixed)), n = free.length;
    const G = free.map(i => [...free.map(j => M[i][j]), b[i] - Object.keys(fixed).reduce((t, j) => t + M[i][+j] * fixed[j], 0)]);
    for (let c = 0; c < n; c++) { let q = c; for (let k = c + 1; k < n; k++) if (Math.abs(G[k][c]) > Math.abs(G[q][c])) q = k; [G[c], G[q]] = [G[q], G[c]]; for (let k = c + 1; k < n; k++) { const f = G[k][c] / G[c][c]; for (let j = c; j <= n; j++) G[k][j] -= f * G[c][j]; } }
    const z = new Array(n).fill(0); for (let k = n - 1; k >= 0; k--) { let t = G[k][n]; for (let j = k + 1; j < n; j++) t -= G[k][j] * z[j]; z[k] = t / G[k][k]; }
    const out = new Array(m); Object.keys(fixed).forEach(j => { out[+j] = fixed[j]; }); free.forEach((i, k) => { out[i] = z[k]; }); return out;
  };
  cv.x = solveFixed(bx, { 0: first[1], 1: first[1], [m - 1]: last[1] });
  cv.y = solveFixed(by, { 0: first[2], [m - 1]: last[2] });
  return cv;
}
function naca(tau, mean, m) {
  // the leading edge: the point of least x on the contour
  let sLE = 0, xmin = 0;
  for (let j = 0; j <= 20000; j++) { const s = 0.05 * j / 20000, P = surface(-s, tau, mean); if (P[0] < xmin) { xmin = P[0]; sLE = s; } }
  const scale = 1 / (1 - xmin), norm = ([x, y]) => [(x - xmin) * scale, y * scale];
  const N = 4000, up = [], lo = [];
  // the parameter v of each curve: the parameter of the chord, s, from the leading edge, its span mapped to [0, 1]
  for (let j = 0; j <= N; j++) { const v = j / N, s = sLE + (1 - sLE) * v; up.push([v, ...norm(surface(-s, tau, mean))]); }
  for (let j = 0; j <= N; j++) { const v = j / N, sg = -sLE + (1 + sLE) * v; lo.push([v, ...norm(surface(sg, tau, mean))]); }
  up[N][1] = 1; lo[N][1] = 1;
  // the inner knots: closer near the leading edge, and one at the parameter of the mean line's junction, x = 0.2025
  const sm = Math.sqrt(0.2025), vu = (sm - sLE) / (1 - sLE), vl = (sm + sLE) / (1 + sLE);
  const base = Array.from({ length: m - 4 }, (_, j) => (j + 1) / (m - 3));
  const withJ = v => { const k = base.reduce((q, x, i) => Math.abs(x - v) < Math.abs(base[q] - v) ? i : q, 0), out = base.slice(); out[k] = v; return out; };
  const U = fitCurve(up, mean === flat ? base : withJ(vu)), L = fitCurve(lo, mean === flat ? base : withJ(vl));
  // the distance of the fit from the contour, on the samples
  const err = (cv, smp) => Math.max(...smp.map(([v, x, y]) => { const P = nbAt(cv, v); return Math.hypot(P.x - x, P.y - y); }));
  const mono = cv => cv.x.every((x, i) => i === 0 || x >= cv.x[i - 1] - 1e-12);
  return { lower: L, upper: U, xmin, sLE, errU: err(U, up), errL: err(L, lo), mono: mono(U) && mono(L) };
}
if (process.argv[5] === 'debug') {
  const r = naca(0.12, camber230, 12);
  ['upper', 'lower'].forEach(w => { const cv = r[w]; console.log(w, 'x of the points', cv.x.map(v => v.toFixed(5)).join(' ')); });
  // the error along v, from fresh samples
  let sLE = r.sLE, xmin = r.xmin, scale = 1 / (1 - xmin);
  for (const v of [0, 0.002, 0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.3, 0.45, 0.5, 0.7, 0.9, 1]) {
    const su = sLE + (1 - sLE) * v, sl = -sLE + (1 + sLE) * v;
    const pu = surface(-su, 0.12, camber230), pl = surface(sl, 0.12, camber230);
    const qu = nbAt(r.upper, v), ql = nbAt(r.lower, v);
    console.log('v=' + v + ' upper err ' + Math.hypot(qu.x - (pu[0] - xmin) * scale, qu.y - pu[1] * scale).toExponential(1) + ' lower err ' + Math.hypot(ql.x - (pl[0] - xmin) * scale, ql.y - pl[1] * scale).toExponential(1));
  }
  process.exit(0);
}
for (const [name, tau, mean] of [['NACA 0012', 0.12, flat], ['NACA 23012', 0.12, camber230]]) {
  for (const m of (process.argv[5] === "more" ? [14, 16, 20] : [8, 10, 12])) {
    const r = naca(tau, mean, m);
    const sec = { lower: r.lower, upper: r.upper }; sec.tau = scTau(sec);
    const k1 = scConstants(sec, 1, sec.tau, 48, 8), k2 = scConstants(sec, 1, sec.tau, 96, 16), JR = (4 * k2.J - k1.J) / 3;
    console.log(name + ' m=' + m + ': leading edge at x = ' + r.xmin.toExponential(2) + ' (s = ' + r.sLE.toFixed(4) + '), fit error upper ' + r.errU.toExponential(1) + ' lower ' + r.errL.toExponential(1) + ' of the chord, x increasing ' + r.mono + '; tau ' + sec.tau.toFixed(5) + '; A/c^2 ' + k2.A.toFixed(5) + ', xc/c ' + k2.xc.toFixed(4) + ', yc/c ' + k2.yc.toFixed(5) + ', Ixx/c^4 ' + k2.Ixx.toExponential(4) + ', Iyy/c^4 ' + k2.Iyy.toExponential(4) + ', Ixy/c^4 ' + k2.Ixy.toExponential(2) + ', J/c^4 ' + JR.toExponential(4) + ' (meshes ' + k1.J.toExponential(4) + ', ' + k2.J.toExponential(4) + ')');
    if (m === (name === "NACA 0012" ? 12 : 16)) fs.writeFileSync(process.argv[4] + '/' + name.replace(' ', '_') + '.json', JSON.stringify({ tau: sec.tau, lower: r.lower, upper: r.upper }));
  }
}
`);
