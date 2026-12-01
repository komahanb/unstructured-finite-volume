  // ---- NURBS: the curve of the designer ----
  // A curve cv = { p, K, x, y, w } of m control points (x_i, y_i) with weights w_i > 0, on a clamped knot vector K of
  // degree p from 0 to 1 (Piegl and Tiller, The NURBS Book): x is the span fraction, 0 at the root and 1 at the tip,
  // and y the chord or the thickness in m. The first point lies at the root and the last at the tip, and the x_i
  // increase, so that x(u) increases and the curve is a function of the span: the derivative of a rational curve
  // with positive weights is a positive combination of differences of its points. With unit weights and each point at
  // its Greville abscissa, x(u) = u and the curve is the polynomial B-spline of the span fraction that the designer
  // drew before v47.
  // the uniform clamped knots of m points of degree p
  function nbKnots(m, p) {
    const K = [];
    for (let i = 0; i <= p; i++) K.push(0);
    for (let j = 1; j < m - p; j++) K.push(j / (m - p));
    for (let i = 0; i <= p; i++) K.push(1);
    return K;
  }
  // the Greville abscissa of each point: the mean of its p knots
  const nbGreville = (K, m, p) => Array.from({ length: m }, (_, i) => { let t = 0; for (let j = 1; j <= p; j++) t += K[i + j]; return t / p; });
  // the knot span of u, K[s] <= u < K[s + 1], the last span at u = 1 (algorithm A2.1)
  function nbSpan(u, p, K, m) {
    if (u >= K[m]) return m - 1;
    if (u <= K[p]) return p;
    let lo = p, hi = m;
    while (hi - lo > 1) { const mid = (lo + hi) >> 1; if (u < K[mid]) hi = mid; else lo = mid; }
    return lo;
  }
  // the q + 1 functions of degree q not zero on span s, at u (algorithm A2.2)
  function nbFuns(u, s, q, K) {
    const N = [1], left = [0], right = [0];
    for (let j = 1; j <= q; j++) {
      left[j] = u - K[s + 1 - j]; right[j] = K[s + j] - u;
      let saved = 0;
      for (let r = 0; r < j; r++) { const t = N[r] / (right[r + 1] + left[j - r]); N[r] = saved + right[r + 1] * t; saved = left[j - r] * t; }
      N[j] = saved;
    }
    return N;
  }
  // the point of cv at u, its derivative and the functions of its span: C = A / W and C' = (A' - W' C) / W in the
  // homogeneous coordinates, N'_i = p (N_i,p-1 / (K_i+p - K_i) - N_i+1,p-1 / (K_i+p+1 - K_i+1))
  function nbAt(cv, u) {
    const { p, K, x, y, w } = cv, m = x.length, s = nbSpan(u, p, K, m), N = nbFuns(u, s, p, K), L = nbFuns(u, s, p - 1, K);
    let W = 0, Wd = 0, X = 0, Xd = 0, Y = 0, Yd = 0;
    for (let j = 0; j <= p; j++) {
      const i = s - p + j, da = K[i + p] - K[i], db = K[i + p + 1] - K[i + 1];
      const d = p * ((j > 0 && da > 0 ? L[j - 1] / da : 0) - (j < p && db > 0 ? L[j] / db : 0));
      const a = N[j] * w[i], b = d * w[i];
      W += a; Wd += b; X += a * x[i]; Xd += b * x[i]; Y += a * y[i]; Yd += b * y[i];
    }
    const cx = X / W, cy = Y / W;
    return { s, N, W, x: cx, y: cy, dx: (Xd - Wd * cx) / W, dy: (Yd - Wd * cy) / W };
  }
  // the parameter u at which x(u) = X, by bisection: x increases from 0 to 1
  function nbU(cv, X) {
    if (X <= 0) return 0;
    if (X >= 1) return 1;
    let lo = 0, hi = 1;
    for (let it = 0; it < 64 && hi - lo > 1e-16; it++) { const mid = (lo + hi) / 2; if (nbAt(cv, mid).x < X) lo = mid; else hi = mid; }
    return (lo + hi) / 2;
  }
  // the matrix of the strip means: row k lists the means over the k-th of n equal strips of each rational function
  // R_i = w_i N_i / W, so that the curve's strip means are A y. The mean over a strip is n times the integral of
  // R_i(u) x'(u) du between the parameters of its ends, on the pieces between knots, eight Gauss points each, exact
  // for the polynomial case
  const NB_G = [-0.9602898564975363, -0.7966664774136267, -0.5255324099163290, -0.1834346424956498, 0.1834346424956498, 0.5255324099163290, 0.7966664774136267, 0.9602898564975363];
  const NB_W = [0.1012285362903763, 0.2223810344533745, 0.3137066458778873, 0.3626837833783620, 0.3626837833783620, 0.3137066458778873, 0.2223810344533745, 0.1012285362903763];
  function nbMatrix(cv, n) {
    const { p, K, w } = cv, m = cv.x.length, A = Array.from({ length: n }, () => new Array(m).fill(0));
    const ub = Array.from({ length: n + 1 }, (_, k) => nbU(cv, k / n)), inner = [...new Set(K)].filter(v => v > 0 && v < 1);
    for (let k = 0; k < n; k++) {
      const a = ub[k], b = ub[k + 1], cuts = [a, ...inner.filter(v => v > a && v < b), b];
      for (let j = 0; j + 1 < cuts.length; j++) {
        const h = (cuts[j + 1] - cuts[j]) / 2, mid = (cuts[j + 1] + cuts[j]) / 2;
        if (!(h > 0)) continue;
        for (let q = 0; q < 8; q++) {
          const P = nbAt(cv, mid + h * NB_G[q]), f = NB_W[q] * h * P.dx * n / P.W;
          for (let jj = 0; jj <= p; jj++) { const i = P.s - p + jj; A[k][i] += f * P.N[jj] * w[i]; }
        }
      }
    }
    return A;
  }
  const nbMeans = (cv, n) => nbMatrix(cv, n).map(row => row.reduce((t, a, i) => t + a * cv.y[i], 0));
  // the values y whose strip means are nearest the strips s, the points' places and weights fixed: least squares by
  // the normal equations, m at most 12
  function nbFit(cv, s) {
    const A = nbMatrix(cv, s.length), m = cv.x.length, M = Array.from({ length: m }, () => new Array(m + 1).fill(0));
    A.forEach((row, k) => row.forEach((a, i) => { if (!a) return; row.forEach((b, j) => { M[i][j] += a * b; }); M[i][m] += a * s[k]; }));
    for (let c = 0; c < m; c++) {
      let piv = c;
      for (let r = c + 1; r < m; r++) if (Math.abs(M[r][c]) > Math.abs(M[piv][c])) piv = r;
      [M[c], M[piv]] = [M[piv], M[c]];
      for (let r = c + 1; r < m; r++) { const f = M[r][c] / M[c][c]; for (let j = c; j <= m; j++) M[r][j] -= f * M[c][j]; }
    }
    const y = new Array(m).fill(0);
    for (let r = m - 1; r >= 0; r--) { let t = M[r][m]; for (let j = r + 1; j < m; j++) t -= M[r][j] * y[j]; y[r] = t / M[r][r]; }
    return y;
  }
  // a curve of m points of degree p on uniform knots, each point at its Greville abscissa with unit weight, fitted
  // to the strips s
  function nbUniform(m, p, s) {
    const K = nbKnots(m, p), cv = { p, K, x: nbGreville(K, m, p), y: new Array(m).fill(0), w: new Array(m).fill(1) };
    cv.y = nbFit(cv, s);
    return cv;
  }
  // a curve read from its form in JSON, or the reason it is refused: the degree, the knots, the points as [r, value]
  // in m from the root to the tip, the weights
  function nbRead(o, p, what, root, tip, lo, hi) {
    if (!o || typeof o !== 'object') throw new Error('the ' + what + ' curve is missing');
    const P = o.points, W = o.weights === undefined ? (Array.isArray(P) ? P.map(() => 1) : []) : o.weights;
    if (!Array.isArray(P) || P.length < p + 1 || P.length > 12) throw new Error('the ' + what + ' curve has ' + (p + 1) + ' to 12 points');
    const m = P.length;
    if (!P.every(q => Array.isArray(q) && q.length === 2 && q.every(Number.isFinite))) throw new Error('each point of the ' + what + ' curve is [r, value], two numbers');
    if (!Array.isArray(W) || W.length !== m || !W.every(v => Number.isFinite(v) && v > 0)) throw new Error('the ' + what + ' curve has one weight above zero for each point');
    const K = o.knots === undefined ? nbKnots(m, p) : o.knots;
    if (!Array.isArray(K) || K.length !== m + p + 1 || !K.every(Number.isFinite)) throw new Error('the ' + what + ' curve has m + p + 1 = ' + (m + p + 1) + ' knots');
    for (let i = 1; i < K.length; i++) if (K[i] < K[i - 1]) throw new Error('the knots of the ' + what + ' curve do not decrease');
    const k0 = K[0], k1 = K[K.length - 1];
    if (!(k1 > k0)) throw new Error('the knots of the ' + what + ' curve span an interval');
    for (let i = 0; i <= p; i++) if (K[i] !== k0 || K[K.length - 1 - i] !== k1) throw new Error('the knots of the ' + what + ' curve are clamped: the first ' + (p + 1) + ' equal, and the last ' + (p + 1));
    const Kn = K.map(v => (v - k0) / (k1 - k0));
    for (let i = p + 1; i < m; i++) if (!(Kn[i] > 0 && Kn[i] < 1)) throw new Error('each inner knot of the ' + what + ' curve lies strictly inside the knots\' interval');
    for (let i = p + 1; i < m; i++) { let r = 1; while (i + r < m && Kn[i + r] === Kn[i]) r++; if (r > p) throw new Error('an inner knot of the ' + what + ' curve repeats at most ' + p + ' times, so that the curve is connected'); }
    const span = tip - root;
    if (Math.abs(P[0][0] - root) > 1e-9 || Math.abs(P[m - 1][0] - tip) > 1e-9) throw new Error('the first point of the ' + what + ' curve lies at the root, r = ' + root + ' m, and the last at the tip, r = ' + tip + ' m');
    for (let i = 1; i < m; i++) if (!(P[i][0] > P[i - 1][0])) throw new Error('the radii of the ' + what + ' curve\'s points increase');
    if (!P.every(q => q[1] >= lo && q[1] <= hi)) throw new Error('each value of the ' + what + ' curve lies between ' + lo + ' and ' + hi + ' m');
    return { p, K: Kn, x: P.map((q, i) => i === 0 ? 0 : i === m - 1 ? 1 : (q[0] - root) / span), y: P.map(q => q[1]), w: W.slice() };
  }
  // the form in JSON of a curve: its knots, its points as [r, value] in m and its weights
  const nbForm = (cv, root, span) => ({ knots: cv.K.map(v => +v.toFixed(9)), points: cv.x.map((f, i) => [+(root + f * span).toFixed(6), +cv.y[i].toFixed(6)]), weights: cv.w.map(v => +v.toFixed(6)) });
