  // ---- the section: a solid region between a lower and an upper curve along the chord ----
  // A section sec = { lower, upper } is a pair of NURBS curves (nbAt of the designer's core) in the chord's coordinates:
  // x from 0 at the leading edge to 1 at the trailing edge, increasing along each curve, and y across the chord, the
  // upper curve above the lower. Scaled to a strip, x is multiplied by the chord c and y by t / tau, with tau the
  // section's greatest height, so that the strip's thickness t is the section's greatest thickness. The constants
  // are integrals over the region, on linear triangles between the two curves: the area, the centroid, the second
  // moments, and Saint-Venant's torsion constant J = Ip - w K w, where the warping function w is the stationary point
  // of the energy (1/2) int |grad w|^2 - int ((y - yc) dw/dx - (x - xc) dw/dy) over the region, its Neumann law the
  // traction-free lateral face.
  // the height of a curve at x, by the parameter at which its x is x
  const scAt = (cv, x) => nbAt(cv, nbU(cv, x)).y;
  // the greatest height of a section, on 2001 points along the chord, refined by golden sections
  function scTau(sec) {
    const h = x => scAt(sec.upper, x) - scAt(sec.lower, x);
    let top = 0, xb = 0;
    for (let j = 0; j <= 2000; j++) { const x = j / 2000, v = h(x); if (v > top) { top = v; xb = x; } }
    let a = Math.max(0, xb - 1 / 2000), b = Math.min(1, xb + 1 / 2000);
    const g = (Math.sqrt(5) - 1) / 2;
    for (let it = 0; it < 60; it++) { const c = b - g * (b - a), d = a + g * (b - a); if (h(c) > h(d)) b = d; else a = c; }
    return Math.max(top, h((a + b) / 2));
  }
  // the triangles of a section scaled to chord c and thickness t: nx + 1 columns at x = (1 - cos(pi j / nx)) / 2,
  // denser at the two edges, each of ny + 1 nodes from the lower curve to the upper, a column of no height one node
  function scMesh(sec, c, t, nx, ny) {
    const sy = t / sec.tau, X = [], Y = [], cols = [], tri = [];
    for (let j = 0; j <= nx; j++) {
      const x = (1 - Math.cos(Math.PI * j / nx)) / 2, yu = scAt(sec.upper, x), yl = scAt(sec.lower, x), col = [];
      if (yu - yl <= 1e-12) { col.push(X.length); X.push(c * x); Y.push(sy * (yu + yl) / 2); }
      else for (let k = 0; k <= ny; k++) { col.push(X.length); X.push(c * x); Y.push(sy * (yl + (yu - yl) * k / ny)); }
      cols.push(col);
    }
    for (let j = 0; j < nx; j++) {
      const a = cols[j], b = cols[j + 1];
      if (a.length > 1 && b.length > 1) for (let k = 0; k < ny; k++) { tri.push([a[k], b[k], b[k + 1]]); tri.push([a[k], b[k + 1], a[k + 1]]); }
      else if (a.length === 1 && b.length > 1) for (let k = 0; k < ny; k++) tri.push([a[0], b[k], b[k + 1]]);
      else if (a.length > 1 && b.length === 1) for (let k = 0; k < ny; k++) tri.push([a[k], b[0], a[k + 1]]);
    }
    return { X, Y, tri };
  }
  // the constants of a section scaled to chord c and thickness t: area A, centroid (xc, yc) from the leading edge
  // on the chord, the second moments about the centroid Ixx (of y, flap bending), Iyy (of x, lag bending) and Ixy,
  // the polar moment Ip and Saint-Venant's torsion constant J. The stiffness of the warping is a band matrix, the
  // nodes column by column, solved by Cholesky with the first node fixed at zero
  function scConstants(sec, c, t, nx, ny) {
    const { X, Y, tri } = scMesh(sec, c, t, nx || 96, ny || 16), n = X.length;
    let A = 0, Sx = 0, Sy = 0;
    const geo = tri.map(([i, j, k]) => {
      const a2 = (X[j] - X[i]) * (Y[k] - Y[i]) - (X[k] - X[i]) * (Y[j] - Y[i]), ar = Math.abs(a2) / 2;
      const bx = [Y[j] - Y[k], Y[k] - Y[i], Y[i] - Y[j]].map(v => v / a2), cy = [X[k] - X[j], X[i] - X[k], X[j] - X[i]].map(v => v / a2);
      A += ar; Sx += ar * (X[i] + X[j] + X[k]) / 3; Sy += ar * (Y[i] + Y[j] + Y[k]) / 3;
      return { ar, bx, cy };
    });
    const xc = Sx / A, yc = Sy / A;
    // second moments, exact on each triangle: int f^2 = (A/6)(f1^2 + f2^2 + f3^2 + f1 f2 + f2 f3 + f3 f1)
    let Ixx = 0, Iyy = 0, Ixy = 0;
    const q2 = (a, b, c3) => (a * a + b * b + c3 * c3 + a * b + b * c3 + c3 * a) / 6, q11 = (a, b, c3, d, e, f) => (2 * (a * d + b * e + c3 * f) + a * e + a * f + b * d + b * f + c3 * d + c3 * e) / 12;
    tri.forEach(([i, j, k], e) => {
      const ar = geo[e].ar, x1 = X[i] - xc, x2 = X[j] - xc, x3 = X[k] - xc, y1 = Y[i] - yc, y2 = Y[j] - yc, y3 = Y[k] - yc;
      Ixx += ar * q2(y1, y2, y3); Iyy += ar * q2(x1, x2, x3); Ixy += ar * q11(x1, x2, x3, y1, y2, y3);
    });
    // the band stiffness of the warping and its load
    let bw = 0;
    tri.forEach(t3 => { bw = Math.max(bw, Math.max(...t3) - Math.min(...t3)); });
    const K = Array.from({ length: n }, () => new Float64Array(bw + 1)), f = new Float64Array(n);
    tri.forEach((t3, e) => {
      const { ar, bx, cy } = geo[e], xm = (X[t3[0]] + X[t3[1]] + X[t3[2]]) / 3 - xc, ym = (Y[t3[0]] + Y[t3[1]] + Y[t3[2]]) / 3 - yc;
      for (let a = 0; a < 3; a++) {
        f[t3[a]] += ar * (ym * bx[a] - xm * cy[a]);
        for (let b = 0; b < 3; b++) { const I = t3[a], Jn = t3[b]; if (Jn > I) continue; K[I][I - Jn] += ar * (bx[a] * bx[b] + cy[a] * cy[b]); }
      }
    });
    // the first node fixed at zero, then Cholesky on the band: L[i][i - j] for j = i - bw .. i
    // K[i][d] is the entry (i, i - d): the row and the column of node 0 become those of the identity
    K[0][0] = 1;
    for (let i = 1; i <= bw && i < n; i++) K[i][i] = 0;
    f[0] = 0;
    const L = K;
    for (let i = 0; i < n; i++) {
      for (let j = Math.max(0, i - bw); j <= i; j++) {
        let s = L[i][i - j];
        for (let k = Math.max(0, i - bw); k < j; k++) if (j - k <= bw) s -= L[i][i - k] * L[j][j - k];
        if (i === j) L[i][0] = Math.sqrt(s); else L[i][i - j] = s / L[j][0];
      }
    }
    const w = new Float64Array(n);
    for (let i = 0; i < n; i++) { let s = f[i]; for (let k = Math.max(0, i - bw); k < i; k++) s -= L[i][i - k] * w[k]; w[i] = s / L[i][0]; }
    for (let i = n - 1; i >= 0; i--) { let s = w[i]; for (let k = i + 1; k <= Math.min(n - 1, i + bw); k++) s -= L[k][k - i] * w[k]; w[i] = s / L[i][0]; }
    const Ip = Ixx + Iyy;
    let wKw = 0;
    for (let i = 0; i < n; i++) wKw += w[i] * f[i];
    return { A, xc, yc, Ixx, Iyy, Ixy, Ip, J: Ip - wKw, nodes: n, triangles: tri.length };
  }
