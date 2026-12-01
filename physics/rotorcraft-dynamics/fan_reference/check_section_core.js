// The check of the section's core (section_core.js): the area, the second moments and Saint-Venant's torsion
// constant of a solid rectangle against the closed forms and Saint-Venant's series, and of an exact NURBS ellipse
// against its closed forms, on three meshes, so that the order of convergence shows.
//     node check_section_core.js
const fs = require('fs'), path = require('path');
eval(fs.readFileSync(path.join(__dirname, 'designer_nurbs_core.js'), 'utf8') + '\n' + fs.readFileSync(path.join(__dirname, 'section_core.js'), 'utf8') + `
const line = y => ({ p: 1, K: [0, 0, 1, 1], x: [0, 1], y: [y, y], w: [1, 1] });
const rect = { lower: line(-0.5), upper: line(0.5) };
const r2 = Math.SQRT1_2, half = s => ({ p: 2, K: [0, 0, 0, 0.5, 0.5, 1, 1, 1], x: [0, 0, 0.5, 1, 1], y: [0, s * 0.5, s * 0.5, s * 0.5, 0], w: [1, r2, 1, r2, 1] });
const ellipse = { lower: half(-1), upper: half(1) };
rect.tau = scTau(rect); ellipse.tau = scTau(ellipse);
const series = (c, t) => { let s = 0; for (let n = 1; n < 400; n += 2) s += Math.tanh(n * Math.PI * c / (2 * t)) / n ** 5; return c * t ** 3 / 3 * (1 - 192 / Math.PI ** 5 * (t / c) * s); };
console.log('tau: rectangle ' + rect.tau + ', ellipse ' + ellipse.tau);
for (const [c, t] of [[0.121, 0.121], [0.121, 0.0605], [0.121, 0.02], [0.121, 0.0121]]) {
  for (const [nx, ny] of [[48, 8], [96, 16], [192, 32]]) {
    const k = scConstants(rect, c, t, nx, ny), J = series(c, t);
    console.log('rectangle c/t=' + (c / t).toFixed(2) + ' mesh ' + nx + 'x' + ny + ': A ' + (k.A / (c * t) - 1).toExponential(1) + ', Ixx ' + (k.Ixx / (c * t ** 3 / 12) - 1).toExponential(1) + ', Iyy ' + (k.Iyy / (c ** 3 * t / 12) - 1).toExponential(1) + ', J ' + (k.J / J - 1).toExponential(2) + ' (beta ' + (k.J / (c * t ** 3)).toFixed(5) + ' against ' + (J / (c * t ** 3)).toFixed(5) + '), xc ' + (k.xc / c).toFixed(6) + ', Ixy ' + k.Ixy.toExponential(1));
  }
}
for (const [c, t] of [[0.121, 0.121], [0.121, 0.03], [0.121, 0.012]]) {
  for (const [nx, ny] of [[96, 16], [192, 32], [384, 48]]) {
    const a = c / 2, b = t / 2, k = scConstants(ellipse, c, t, nx, ny), J = Math.PI * a ** 3 * b ** 3 / (a * a + b * b);
    console.log('ellipse c/t=' + (c / t).toFixed(2) + ' mesh ' + nx + 'x' + ny + ': A ' + (k.A / (Math.PI * a * b) - 1).toExponential(1) + ', Ixx ' + (k.Ixx / (Math.PI * a * b ** 3 / 4) - 1).toExponential(1) + ', Iyy ' + (k.Iyy / (Math.PI * a ** 3 * b / 4) - 1).toExponential(1) + ', J ' + (k.J / J - 1).toExponential(2) + ', nodes ' + k.nodes);
  }
}
const t0 = process.hrtime.bigint(); for (let r = 0; r < 10; r++) scConstants(rect, 0.121, 0.02, 96, 16); console.log('one section 96x16: ' + (Number(process.hrtime.bigint() - t0) / 10e6).toFixed(1) + ' ms');
`);
