/* Statistics: distributions, tests, multiple testing, correlation, outlier
   tests, PCA, clustering, densities. Plain JavaScript, no libraries; checked
   against SciPy in XNova's tests. */

function finite(a) { const out = []; for (const x of a) if (isNum(x)) out.push(x); return out; }
// indexed loops: quicker than for...of on typed arrays and their views
function sum(a) { let s = 0; for (let i = 0; i < a.length; i++) s += a[i]; return s; }
function mean(a) { return a.length ? sum(a) / a.length : NaN; }
function variance(a, m = mean(a)) { const n = a.length; if (n < 2) return NaN; let s = 0; for (let i = 0; i < n; i++) { const d = a[i] - m; s += d * d; } return s / (n - 1); }
function sd(a) { return Math.sqrt(variance(a)); }
function sorted(a) { return Float64Array.from(a).sort(); }
function quantileSorted(s, q) {
  if (!s.length) return NaN;
  const at = (s.length - 1) * q, lo = Math.floor(at), hi = Math.ceil(at);
  return s[lo] + (s[hi] - s[lo]) * (at - lo);
}
function median(a) { return quantileSorted(sorted(a), 0.5); }
/* the k-th smallest value (from 0), by selection: the array's values move,
   and those after position k are none smaller */
function selectK(a, k) {
  let lo = 0, hi = a.length - 1;
  while (hi > lo) {
    const pivot = a[(lo + hi) >> 1];
    let i = lo, j = hi;
    while (i <= j) {
      while (a[i] < pivot) i++;
      while (a[j] > pivot) j--;
      if (i <= j) { const t = a[i]; a[i] = a[j]; a[j] = t; i++; j--; }
    }
    if (k <= j) hi = j; else if (k >= i) lo = i; else break;
  }
  return a[k];
}
/* quantiles as quantileSorted gives them, without sorting (the values move) */
function quantilesInPlace(a, qs) {
  const n = a.length;
  return qs.map(q => {
    if (!n) return NaN;
    const at = (n - 1) * q, lo = Math.floor(at), v = selectK(a, lo);
    if (at === lo) return v;
    let next = Infinity;
    for (let i = lo + 1; i < n; i++) if (a[i] < next) next = a[i];
    return v + (next - v) * (at - lo);
  });
}
/* the values (not missing) of each of `cols` in a matrix stored row by row
   (n rows, m columns), copied a block of rows at a time: reading thousands
   of columns one by one would jump through memory */
function columnValues(V, n, m, cols) {
  const nc = cols.length, counts = new Int32Array(nc);
  for (let i = 0; i < n; i++) { const base = i * m; for (let a = 0; a < nc; a++) { const x = V[base + cols[a]]; if (x === x) counts[a]++; } }
  const out = cols.map((_, a) => new Float32Array(counts[a])), at = new Int32Array(nc);
  for (let i0 = 0; i0 < n; i0 += 64) {
    const i1 = Math.min(n, i0 + 64);
    for (let a = 0; a < nc; a++) {
      const j = cols[a], o = out[a];
      let f = at[a];
      for (let i = i0; i < i1; i++) { const x = V[i * m + j]; if (x === x) o[f++] = x; }
      at[a] = f;
    }
  }
  return out;
}
/* per row, the variance of the values in `cols` (NaN below `least` values) */
function rowVariances(V, n, m, cols, least = 2) {
  const out = new Float64Array(n);
  for (let i = 0; i < n; i++) {
    const base = i * m;
    let k = 0, mu = 0, m2 = 0;
    for (const j of cols) { const x = V[base + j]; if (x === x) { k++; const d = x - mu; mu += d / k; m2 += d * (x - mu); } }
    out[i] = k >= Math.max(2, least) ? m2 / (k - 1) : NaN;
  }
  return out;
}
function mad(a) { const m = median(a); return median(a.map(x => Math.abs(x - m))) * 1.4826; }

/* ---------- special functions ---------- */
function lgamma(x) {
  const g = 7, c = [0.99999999999980993, 676.5203681218851, -1259.1392167224028, 771.32342877765313, -176.61502916214059,
    12.507343278686905, -0.13857109526572012, 9.9843695780195716e-6, 1.5056327351493116e-7];
  if (x < 0.5) return Math.log(Math.PI / Math.abs(Math.sin(Math.PI * x))) - lgamma(1 - x);
  x -= 1;
  let a = c[0];
  const t = x + g + 0.5;
  for (let i = 1; i < g + 2; i++) a += c[i] / (x + i);
  return 0.5 * Math.log(2 * Math.PI) + (x + 0.5) * Math.log(t) - t + Math.log(a);
}
function betacf(a, b, x) {
  const MAXIT = 300, EPS = 3e-16, FPMIN = 1e-300;
  let qab = a + b, qap = a + 1, qam = a - 1, c = 1, d = 1 - qab * x / qap;
  if (Math.abs(d) < FPMIN) d = FPMIN;
  d = 1 / d;
  let h = d;
  for (let m = 1; m <= MAXIT; m++) {
    const m2 = 2 * m;
    let aa = m * (b - m) * x / ((qam + m2) * (a + m2));
    d = 1 + aa * d; if (Math.abs(d) < FPMIN) d = FPMIN;
    c = 1 + aa / c; if (Math.abs(c) < FPMIN) c = FPMIN;
    d = 1 / d; h *= d * c;
    aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2));
    d = 1 + aa * d; if (Math.abs(d) < FPMIN) d = FPMIN;
    c = 1 + aa / c; if (Math.abs(c) < FPMIN) c = FPMIN;
    d = 1 / d;
    const del = d * c;
    h *= del;
    if (Math.abs(del - 1) < EPS) break;
  }
  return h;
}
/* the regularized incomplete beta function I_x(a, b) */
function betai(a, b, x) {
  if (x <= 0) return 0;
  if (x >= 1) return 1;
  const bt = Math.exp(lgamma(a + b) - lgamma(a) - lgamma(b) + a * Math.log(x) + b * Math.log(1 - x));
  return x < (a + 1) / (a + b + 2) ? bt * betacf(a, b, x) / a : 1 - bt * betacf(b, a, 1 - x) / b;
}
/* the regularized incomplete gamma functions P(a, x) and Q(a, x) */
function gammq(a, x) {
  if (x <= 0) return 1;
  if (x < a + 1) {
    let ap = a, del = 1 / a, s = del;
    for (let n = 0; n < 500; n++) { ap += 1; del *= x / ap; s += del; if (Math.abs(del) < Math.abs(s) * 1e-16) break; }
    return 1 - s * Math.exp(-x + a * Math.log(x) - lgamma(a));
  }
  let b = x + 1 - a, c = 1 / 1e-300, d = 1 / b, h = d;
  for (let i = 1; i < 500; i++) {
    const an = -i * (i - a);
    b += 2;
    d = an * d + b; if (Math.abs(d) < 1e-300) d = 1e-300;
    c = b + an / c; if (Math.abs(c) < 1e-300) c = 1e-300;
    d = 1 / d;
    const del = d * c;
    h *= del;
    if (Math.abs(del - 1) < 1e-16) break;
  }
  return Math.exp(-x + a * Math.log(x) - lgamma(a)) * h;
}
/* two-sided p of Student's t */
function tTwoSided(t, df) { if (!isNum(t) || !(df > 0)) return NaN; return betai(df / 2, 0.5, df / (df + t * t)); }
/* upper tail of F */
function fUpper(F, d1, d2) { if (!isNum(F) || F < 0) return NaN; return betai(d2 / 2, d1 / 2, d2 / (d2 + d1 * F)); }
function chi2Upper(x, k) { return gammq(k / 2, x / 2); }
/* the normal distribution's upper tail, accurate far out */
function normUpper(z) { return z >= 0 ? 0.5 * gammq(0.5, z * z / 2) : 1 - 0.5 * gammq(0.5, z * z / 2); }
/* Student's t quantile (upper tail p), by bisection */
function tQuantile(p, df) {
  let lo = 0, hi = 1e3;
  for (let i = 0; i < 200; i++) { const mid = (lo + hi) / 2; if (tTwoSided(mid, df) / 2 > p) lo = mid; else hi = mid; }
  return (lo + hi) / 2;
}

/* ---------- tests: two groups of values (NaN already removed) ---------- */
function welch(a, b) {
  const na = a.length, nb = b.length;
  if (na < 2 || nb < 2) return { t: NaN, df: NaN, p: NaN };
  const ma = mean(a), mb = mean(b), va = variance(a, ma) / na, vb = variance(b, mb) / nb, se = Math.sqrt(va + vb);
  if (!(se > 0)) return { t: NaN, df: NaN, p: NaN };
  const t = (ma - mb) / se, df = (va + vb) ** 2 / (va * va / (na - 1) + vb * vb / (nb - 1));
  return { t, df, p: tTwoSided(t, df) };
}
function student(a, b) {
  const na = a.length, nb = b.length;
  if (na < 2 || nb < 2) return { t: NaN, df: NaN, p: NaN };
  const ma = mean(a), mb = mean(b), df = na + nb - 2;
  const sp = ((na - 1) * variance(a, ma) + (nb - 1) * variance(b, mb)) / df, se = Math.sqrt(sp * (1 / na + 1 / nb));
  if (!(se > 0)) return { t: NaN, df, p: NaN };
  const t = (ma - mb) / se;
  return { t, df, p: tTwoSided(t, df) };
}
/* pairs: [a_i, b_i] */
function paired(pairs) {
  const d = pairs.map(([x, y]) => x - y), n = d.length;
  if (n < 2) return { t: NaN, df: NaN, p: NaN };
  const m = mean(d), se = sd(d) / Math.sqrt(n);
  if (!(se > 0)) return { t: NaN, df: n - 1, p: NaN };
  const t = m / se;
  return { t, df: n - 1, p: tTwoSided(t, n - 1) };
}
/* average ranks (1-based) and the tie correction term sum(t^3 - t) */
function ranks(values) {
  const n = values.length, order = Array.from(values.keys()).sort((i, j) => values[i] - values[j]), r = new Float64Array(n);
  let ties = 0;
  for (let i = 0; i < n;) {
    let j = i;
    while (j + 1 < n && values[order[j + 1]] === values[order[i]]) j++;
    const avg = (i + j) / 2 + 1;
    for (let k = i; k <= j; k++) r[order[k]] = avg;
    const t = j - i + 1;
    if (t > 1) ties += t * t * t - t;
    i = j + 1;
  }
  return { r, ties };
}
/* Mann-Whitney U, two-sided, normal approximation with tie and continuity corrections */
function mannWhitney(a, b) {
  const na = a.length, nb = b.length;
  if (na < 1 || nb < 1) return { u: NaN, p: NaN };
  const { r, ties } = ranks([...a, ...b]);
  let ra = 0;
  for (let i = 0; i < na; i++) ra += r[i];
  const u = ra - na * (na + 1) / 2, n = na + nb, mu = na * nb / 2;
  const sigma = Math.sqrt(na * nb / 12 * ((n + 1) - ties / (n * (n - 1))));
  if (!(sigma > 0)) return { u, p: 1 };
  const z = (Math.abs(u - mu) - 0.5) / sigma;
  return { u, z, p: Math.min(1, 2 * normUpper(Math.max(0, z))) };
}
function anova(groups) {
  const gs = groups.filter(g => g.length > 0), k = gs.length, all = gs.flat(), n = all.length;
  if (k < 2 || n - k < 1) return { F: NaN, p: NaN };
  const grand = mean(all);
  let ssb = 0, ssw = 0;
  for (const g of gs) { const m = mean(g); ssb += g.length * (m - grand) ** 2; for (const x of g) ssw += (x - m) ** 2; }
  const df1 = k - 1, df2 = n - k, F = (ssb / df1) / (ssw / df2);
  return { F, df1, df2, p: ssw > 0 ? fUpper(F, df1, df2) : NaN };
}
function kruskal(groups) {
  const gs = groups.filter(g => g.length > 0), k = gs.length, all = gs.flat(), n = all.length;
  if (k < 2) return { H: NaN, p: NaN };
  const { r, ties } = ranks(all);
  let h = 0, at = 0;
  for (const g of gs) { let s = 0; for (let i = 0; i < g.length; i++) s += r[at + i]; at += g.length; h += s * s / g.length; }
  h = 12 / (n * (n + 1)) * h - 3 * (n + 1);
  const c = 1 - ties / (n * n * n - n);
  if (c > 0) h /= c;
  return { H: h, df: k - 1, p: chi2Upper(h, k - 1) };
}
/* Benjamini-Hochberg q-values (NaN stays NaN) */
function bh(p) {
  const idx = [], q = new Float64Array(p.length).fill(NaN);
  for (let i = 0; i < p.length; i++) if (isNum(p[i])) idx.push(i);
  idx.sort((i, j) => p[i] - p[j]);
  const m = idx.length;
  let min = 1;
  for (let k = m - 1; k >= 0; k--) { min = Math.min(min, p[idx[k]] * m / (k + 1)); q[idx[k]] = min; }
  return q;
}
function bonferroni(p) { const m = p.filter(isNum).length; return Float64Array.from(p, x => isNum(x) ? Math.min(1, x * m) : NaN); }

function pearson(x, y) {
  const n = x.length;
  if (n < 3) return { r: NaN, p: NaN, n };
  const mx = mean(x), my = mean(y);
  let sxy = 0, sxx = 0, syy = 0;
  for (let i = 0; i < n; i++) { const a = x[i] - mx, b = y[i] - my; sxy += a * b; sxx += a * a; syy += b * b; }
  const r = sxy / Math.sqrt(sxx * syy);
  const t = r * Math.sqrt((n - 2) / Math.max(1e-300, 1 - r * r));
  return { r, p: Math.abs(r) >= 1 ? 0 : tTwoSided(t, n - 2), n };
}
function spearman(x, y) {
  if (x.length < 3) return { r: NaN, p: NaN, n: x.length };
  return pearson(Array.from(ranks(x).r), Array.from(ranks(y).r));
}
/* Dixon's Q (r10) for 3 to 10 values: critical values at 90, 95, 99%
   confidence (Rorabacher, Anal. Chem. 1991) */
const DIXON = { 3: [0.941, 0.970, 0.994], 4: [0.765, 0.829, 0.926], 5: [0.642, 0.710, 0.821], 6: [0.560, 0.625, 0.740],
  7: [0.507, 0.568, 0.680], 8: [0.468, 0.526, 0.634], 9: [0.437, 0.493, 0.598], 10: [0.412, 0.466, 0.568] };
function dixonQ(values) {
  const n = values.length;
  if (n < 3 || n > 10) return null;
  const order = Array.from(values.keys()).sort((i, j) => values[i] - values[j]);
  const lo = values[order[0]], hi = values[order[n - 1]], range = hi - lo;
  if (!(range > 0)) return null;
  const qLow = (values[order[1]] - lo) / range, qHigh = (hi - values[order[n - 2]]) / range;
  const high = qHigh >= qLow, q = high ? qHigh : qLow, index = high ? order[n - 1] : order[0];
  const crit = DIXON[n];
  const level = q > crit[2] ? 99 : q > crit[1] ? 95 : q > crit[0] ? 90 : 0;
  return { q, index, crit, level, test: "Dixon's Q" };
}
/* Grubbs' test, two-sided, for more than 10 values */
function grubbs(values, alpha = 0.05) {
  const n = values.length;
  if (n < 7) return null;
  const m = mean(values), s = sd(values);
  if (!(s > 0)) return null;
  let index = 0, g = 0;
  values.forEach((x, i) => { const d = Math.abs(x - m) / s; if (d > g) { g = d; index = i; } });
  const t = tQuantile(alpha / (2 * n), n - 2), crit = (n - 1) / Math.sqrt(n) * Math.sqrt(t * t / (n - 2 + t * t));
  return { q: g, index, crit: [crit], level: g > crit ? 95 : 0, test: "Grubbs" };
}
/* an outlier among a group's values: Dixon for 3-10, Grubbs above */
function outlierTest(values) { return values.length <= 10 ? dixonQ(values) : grubbs(values); }

/* ---------- random numbers ---------- */
function mulberry32(seed) {
  let a = seed >>> 0;
  return () => { a |= 0; a = a + 0x6D2B79F5 | 0; let t = Math.imul(a ^ a >>> 15, 1 | a); t = t + Math.imul(t ^ t >>> 7, 61 | t) ^ t; return ((t ^ t >>> 14) >>> 0) / 4294967296; };
}
function gaussian(rand) { let u = 0; while (u === 0) u = rand(); return Math.sqrt(-2 * Math.log(u)) * Math.cos(2 * Math.PI * rand()); }

/* ---------- multivariate ---------- */
/* eigenvalues and vectors of a symmetric matrix (Jacobi rotations); A is
   an array of Float64Array rows and is overwritten. Sorted, largest first. */
function jacobiEigen(A) {
  const n = A.length, V = Array.from({ length: n }, (_, i) => { const r = new Float64Array(n); r[i] = 1; return r; });
  for (let sweep = 0; sweep < 60; sweep++) {
    let off = 0;
    for (let i = 0; i < n; i++) for (let j = i + 1; j < n; j++) off += A[i][j] * A[i][j];
    if (off < 1e-22) break;
    for (let p = 0; p < n; p++) for (let q = p + 1; q < n; q++) {
      const apq = A[p][q];
      if (Math.abs(apq) < 1e-300) continue;
      const theta = (A[q][q] - A[p][p]) / (2 * apq);
      const t = Math.sign(theta || 1) / (Math.abs(theta) + Math.sqrt(theta * theta + 1)), c = 1 / Math.sqrt(t * t + 1), s = t * c;
      for (let k = 0; k < n; k++) {
        const akp = A[k][p], akq = A[k][q];
        A[k][p] = c * akp - s * akq; A[k][q] = s * akp + c * akq;
      }
      for (let k = 0; k < n; k++) {
        const apk = A[p][k], aqk = A[q][k];
        A[p][k] = c * apk - s * aqk; A[q][k] = s * apk + c * aqk;
      }
      for (let k = 0; k < n; k++) {
        const vkp = V[k][p], vkq = V[k][q];
        V[k][p] = c * vkp - s * vkq; V[k][q] = s * vkp + c * vkq;
      }
    }
  }
  const order = Array.from({ length: n }, (_, i) => i).sort((i, j) => A[j][j] - A[i][i]);
  return { values: order.map(i => A[i][i]), vectors: order.map(i => Float64Array.from(V, row => row[i])) };
}
/* PCA of X (rows: samples, columns: features; complete), centred, scaled
   to unit variance with `scale`. Scores, the share of variance of each
   component, and the features' loadings. */
const SUBSET = 2000;
function pca(X, k = 3, scale = false) {
  const n = X.length, p = n ? X[0].length : 0;
  if (n < 3 || p < 2) return null;
  // thousands of samples: the components fitted on 2,000 of them, chosen at
  // random (the same each time), and every sample projected onto them
  if (n > SUBSET) {
    const rand = mulberry32(42), pick = Array.from({ length: n }, (_, i) => i);
    for (let i = n - 1; i > 0; i--) { const j = Math.floor(rand() * (i + 1)); [pick[i], pick[j]] = [pick[j], pick[i]]; }
    const fit = pca(pick.slice(0, SUBSET).map(i => X[i]), k, scale);
    if (!fit) return null;
    const mu = new Float64Array(p), sdv = new Float64Array(p).fill(1);
    for (const row of X) for (let j = 0; j < p; j++) mu[j] += row[j];
    for (let j = 0; j < p; j++) mu[j] /= n;
    if (scale) { const v = new Float64Array(p); for (const row of X) for (let j = 0; j < p; j++) v[j] += (row[j] - mu[j]) ** 2; for (let j = 0; j < p; j++) sdv[j] = Math.sqrt(v[j] / (n - 1)) || 1; }
    // unit axes from the loadings (a loading is the axis times the component's SD)
    const axes = fit.loadings.map(l => { let nn = 0; for (const x of l) nn += x * x; nn = Math.sqrt(nn) || 1; return Float64Array.from(l, x => x / nn); });
    const scores = X.map(row => axes.map(a => { let s = 0; for (let j = 0; j < p; j++) s += ((row[j] - mu[j]) / sdv[j]) * a[j]; return s; }));
    return { scores, explained: fit.explained, loadings: fit.loadings, subset: SUBSET };
  }
  const Z = X.map(r => Float64Array.from(r));
  for (let j = 0; j < p; j++) {
    let m = 0; for (let i = 0; i < n; i++) m += Z[i][j]; m /= n;
    let v = 0; for (let i = 0; i < n; i++) { Z[i][j] -= m; v += Z[i][j] * Z[i][j]; }
    if (scale) { const s = Math.sqrt(v / (n - 1)) || 1; for (let i = 0; i < n; i++) Z[i][j] /= s; }
  }
  let total = 0;
  for (const r of Z) for (const x of r) total += x * x;
  k = Math.min(k, n - 1);
  let scores, values, U;
  if (n <= 500) {
    // the samples' Gram matrix
    const G = Array.from({ length: n }, () => new Float64Array(n));
    for (let a = 0; a < n; a++) for (let b = a; b < n; b++) {
      let s = 0; const ra = Z[a], rb = Z[b];
      for (let j = 0; j < p; j++) s += ra[j] * rb[j];
      G[a][b] = G[b][a] = s;
    }
    const e = jacobiEigen(G);
    values = e.values.slice(0, k).map(v => Math.max(0, v));
    U = e.vectors.slice(0, k);
    scores = Array.from({ length: n }, (_, i) => values.map((v, c) => U[c][i] * Math.sqrt(v)));
  } else {
    // subspace iteration
    const kk = k + 4, rand = mulberry32(7);
    let Q = Array.from({ length: kk }, () => Float64Array.from({ length: p }, () => gaussian(rand)));
    const orth = M => { for (let a = 0; a < M.length; a++) { for (let b = 0; b < a; b++) { let d = 0; for (let j = 0; j < M[a].length; j++) d += M[a][j] * M[b][j]; for (let j = 0; j < M[a].length; j++) M[a][j] -= d * M[b][j]; } let nn = 0; for (const x of M[a]) nn += x * x; nn = Math.sqrt(nn) || 1; for (let j = 0; j < M[a].length; j++) M[a][j] /= nn; } return M; };
    const times = (M) => M.map(q => Float64Array.from(Z, r => { let s = 0; for (let j = 0; j < p; j++) s += r[j] * q[j]; return s; }));
    const timesT = (M) => M.map(y => { const out = new Float64Array(p); for (let i = 0; i < n; i++) { const yi = y[i], r = Z[i]; if (yi) for (let j = 0; j < p; j++) out[j] += yi * r[j]; } return out; });
    orth(Q);
    for (let it = 0; it < 6; it++) Q = orth(timesT(times(Q)));
    const B = times(Q); // kk vectors of length n
    const C = Array.from({ length: kk }, (_, a) => Float64Array.from({ length: kk }, (_, b) => { let s = 0; for (let i = 0; i < n; i++) s += B[a][i] * B[b][i]; return s; }));
    const e = jacobiEigen(C);
    values = e.values.slice(0, k).map(v => Math.max(0, v));
    U = e.vectors.slice(0, k).map((w, c) => { const u = new Float64Array(n); for (let a = 0; a < kk; a++) for (let i = 0; i < n; i++) u[i] += w[a] * B[a][i]; const s = Math.sqrt(values[c]) || 1; for (let i = 0; i < n; i++) u[i] /= s; return u; });
    scores = Array.from({ length: n }, (_, i) => values.map((v, c) => U[c][i] * Math.sqrt(v)));
  }
  // loadings: the features' weights in each component
  const loadings = values.map((v, c) => {
    const out = new Float64Array(p), s = Math.sqrt(v) || 1;
    for (let i = 0; i < n; i++) { const u = U[c][i]; for (let j = 0; j < p; j++) out[j] += Z[i][j] * u; }
    for (let j = 0; j < p; j++) out[j] /= s;
    return out;
  });
  return { scores, explained: values.map(v => total > 0 ? v / total : 0), loadings };
}
/* average-linkage hierarchical clustering of a distance matrix: the leaf
   order (each cluster contiguous) and the merges, `{a, b, height}` with
   leaves named `l<index>` and merges `n<k>`, for a dendrogram */
function hclust(D) {
  const n = D.length;
  if (n < 2) return { order: n ? [0] : [], tree: [] };
  const d = D.map(r => Float64Array.from(r)), size = new Array(n).fill(1), alive = new Array(n).fill(true);
  const members = Array.from({ length: n }, (_, i) => [i]), node = Array.from({ length: n }, (_, i) => "l" + i), tree = [];
  for (let step = 0; step < n - 1; step++) {
    let best = Infinity, a = -1, b = -1;
    for (let i = 0; i < n; i++) if (alive[i]) { const di = d[i]; for (let j = i + 1; j < n; j++) if (alive[j] && di[j] < best) { best = di[j]; a = i; b = j; } }
    if (a < 0) break;
    for (let k = 0; k < n; k++) if (alive[k] && k !== a && k !== b) {
      const v = (d[a][k] * size[a] + d[b][k] * size[b]) / (size[a] + size[b]);
      d[a][k] = d[k][a] = v;
    }
    tree.push({ a: node[a], b: node[b], height: isFinite(best) ? best : 0 });
    node[a] = "n" + (tree.length - 1);
    members[a] = members[a].concat(members[b]);
    size[a] += size[b]; alive[b] = false;
  }
  return { order: members[alive.indexOf(true)], tree };
}
/* a Gaussian kernel density at `points` (Silverman's bandwidth) */
function kde(values, points) {
  const n = values.length;
  if (n < 2) return points.map(() => 0);
  const s = sd(values), iqr = quantileSorted(sorted(values), 0.75) - quantileSorted(sorted(values), 0.25);
  const h = 0.9 * Math.min(s, iqr / 1.34 || s) * Math.pow(n, -0.2) || 0.1;
  return points.map(x => { let t = 0; for (const v of values) { const z = (x - v) / h; t += Math.exp(-0.5 * z * z); } return t / (n * h * Math.sqrt(2 * Math.PI)); });
}

/* ---------- limma's moderated t (Smyth, Stat. Appl. Genet. Mol. Biol. 2004) ---------- */
/* polygamma functions: recurrence up to 6, then the asymptotic series */
function digamma(x) {
  let r = 0;
  while (x < 6) { r -= 1 / x; x += 1; }
  const f = 1 / (x * x);
  return r + Math.log(x) - 0.5 / x - f * (1 / 12 - f * (1 / 120 - f * (1 / 252 - f * (1 / 240 - f / 132))));
}
function trigamma(x) {
  let r = 0;
  while (x < 6) { r += 1 / (x * x); x += 1; }
  const f = 1 / (x * x);
  return r + 1 / x + f / 2 + (f / x) * (1 / 6 - f * (1 / 30 - f * (1 / 42 - f / 30)));
}
function tetragamma(x) {
  let r = 0;
  while (x < 6) { r -= 2 / (x * x * x); x += 1; }
  const f = 1 / (x * x);
  return r - f - f / x - f * f / 2 + f ** 3 / 6 - f ** 4 / 6 + 3 * f ** 5 / 10 - 5 * f ** 6 / 6;
}
/* y with trigamma(y) = x (limma's trigammaInverse: Newton's method) */
function trigammaInverse(x) {
  if (!isNum(x)) return NaN;
  if (x > 1e7) return 1 / Math.sqrt(x);
  if (x < 1e-6) return 1 / x;
  let y = 0.5 + 1 / x;
  for (let iter = 0; iter < 50; iter++) {
    const tri = trigamma(y), dif = tri * (1 - tri / x) / tetragamma(y);
    y += dif;
    if (-dif / y < 1e-8) break;
  }
  return y;
}
/* the prior of the residual variances (limma's fitFDist, no covariate):
   their scale s0^2 and degrees of freedom d0 (Infinity: no spread beyond
   sampling) */
function fitFDist(s2, df) {
  const x = [], d = [];
  for (let i = 0; i < s2.length; i++) if (isNum(s2[i]) && isNum(df[i]) && s2[i] > -1e-15 && df[i] > 1e-15) { x.push(Math.max(s2[i], 0)); d.push(df[i]); }
  const n = x.length;
  if (n <= 1) return { s0sq: NaN, d0: NaN };
  let m = median(x);
  if (m === 0) m = 1;
  let emean = 0;
  const e = x.map((v, i) => { const z = Math.log(Math.max(v, 1e-5 * m)); return z - digamma(d[i] / 2) + Math.log(d[i] / 2); });
  for (const v of e) emean += v;
  emean /= n;
  let evar = 0, tri = 0;
  for (let i = 0; i < n; i++) { evar += (e[i] - emean) ** 2; tri += trigamma(d[i] / 2); }
  evar = evar / (n - 1) - tri / n;
  if (evar > 0) { const d0 = 2 * trigammaInverse(evar); return { d0, s0sq: Math.exp(emean + digamma(d0 / 2) - Math.log(d0 / 2)) }; }
  return { d0: Infinity, s0sq: Math.exp(emean) };
}
/* moderated t-tests of rows with coefficient `coef`, unscaled standard
   error `unscaled`, residual variance `s2` on `df` degrees of freedom:
   p-values (and the prior), as limma's eBayes */
function moderatedT(coef, unscaled, s2, df) {
  const { d0, s0sq } = fitFDist(s2, df);
  let pooled = 0;
  for (const v of df) if (isNum(v) && v > 0) pooled += v;
  const p = new Float64Array(coef.length).fill(NaN), t = new Float64Array(coef.length).fill(NaN);
  for (let i = 0; i < coef.length; i++) {
    if (!isNum(coef[i]) || !isNum(s2[i]) || !(df[i] > 0)) continue;
    const post = isFinite(d0) ? (d0 * s0sq + df[i] * s2[i]) / (d0 + df[i]) : s0sq;
    const dft = Math.min(isFinite(d0) ? df[i] + d0 : pooled, pooled);
    t[i] = coef[i] / (unscaled[i] * Math.sqrt(post));
    p[i] = tTwoSided(t[i], dft);
  }
  return { p, t, d0, s0sq };
}

/* ---------- normalization: quantile, vsn ---------- */
/* each used column's values mapped onto the mean quantile function of the
   columns (missing values left out; tied values share the mean of the
   target over their ranks, as preprocessCore's normalize.quantiles) */
function quantileNormalize(V, n, m, cols) {
  const out = Float32Array.from(V), lists = columnValues(V, n, m, cols).map(v => Float64Array.from(v).sort());
  const N = Math.max(0, ...lists.map(v => v.length));
  if (N < 2) return out;
  const at = (s, p) => { const x = p * (s.length - 1), k = Math.floor(x), f = x - k; return k + 1 < s.length ? s[k] * (1 - f) + s[k + 1] * f : s[s.length - 1]; };
  const target = new Float64Array(N);
  let used = 0;
  for (const s of lists) if (s.length >= 2) { used++; for (let k = 0; k < N; k++) target[k] += at(s, k / (N - 1)); }
  for (let k = 0; k < N; k++) target[k] /= used || 1;
  cols.forEach((j, a) => {
    const idx = [];
    for (let i = 0; i < n; i++) if (isNum(V[i * m + j])) idx.push(i);
    const L = idx.length;
    if (L < 2) return;
    idx.sort((x, y) => V[x * m + j] - V[y * m + j]);
    for (let r = 0; r < L;) {
      let e = r;
      while (e + 1 < L && V[idx[e + 1] * m + j] === V[idx[r] * m + j]) e++;
      let value = 0;
      for (let k = r; k <= e; k++) value += at(target, k / (L - 1));
      value /= e - r + 1;
      for (let k = r; k <= e; k++) out[idx[k] * m + j] = value;
      r = e + 1;
    }
  });
  return out;
}

/* the minimum of f (value and gradient) from x0: L-BFGS (memory 10) with a
   backtracking line search */
function lbfgs(fg, x0, { maxIter = 500, tol = 1e-10, pgtol = 0 } = {}) {
  let x = Float64Array.from(x0), [f, g] = fg(x);
  if (pgtol > 0 && Math.max(...g.map(Math.abs)) <= pgtol) return { x, f };
  const S = [], Y = [], R = [];
  for (let iter = 0; iter < maxIter; iter++) {
    // the direction: two-loop recursion
    const q = Float64Array.from(g), al = [];
    for (let k = S.length - 1; k >= 0; k--) { let s = 0; for (let i = 0; i < q.length; i++) s += S[k][i] * q[i]; al[k] = R[k] * s; for (let i = 0; i < q.length; i++) q[i] -= al[k] * Y[k][i]; }
    if (S.length) { const k = S.length - 1; let sy = 0, yy = 0; for (let i = 0; i < q.length; i++) { sy += S[k][i] * Y[k][i]; yy += Y[k][i] * Y[k][i]; } const h = sy / yy; for (let i = 0; i < q.length; i++) q[i] *= h; }
    else { let gn = 0; for (const v of g) gn += v * v; const h = 1 / Math.max(1, Math.sqrt(gn)); for (let i = 0; i < q.length; i++) q[i] *= h; }
    for (let k = 0; k < S.length; k++) { let s = 0; for (let i = 0; i < q.length; i++) s += Y[k][i] * q[i]; const b = R[k] * s; for (let i = 0; i < q.length; i++) q[i] += S[k][i] * (al[k] - b); }
    let slope = 0;
    for (let i = 0; i < q.length; i++) { q[i] = -q[i]; slope += q[i] * g[i]; }
    if (!(slope < 0)) { S.length = Y.length = R.length = 0; for (let i = 0; i < q.length; i++) q[i] = -g[i] * 1e-3; slope = 0; for (let i = 0; i < q.length; i++) slope += q[i] * g[i]; }
    let step = 1, xn, fn, gn2;
    for (let ls = 0; ls < 40; ls++) {
      xn = x.map((v, i) => v + step * q[i]);
      [fn, gn2] = fg(xn);
      if (isFinite(fn) && fn <= f + 1e-4 * step * slope) break;
      step /= 2;
    }
    if (!isFinite(fn) || fn > f) break;
    const s = xn.map((v, i) => v - x[i]), y = gn2.map((v, i) => v - g[i]);
    let sy = 0;
    for (let i = 0; i < s.length; i++) sy += s[i] * y[i];
    if (sy > 1e-12) { S.push(s); Y.push(y); R.push(1 / sy); if (S.length > 10) { S.shift(); Y.shift(); R.shift(); } }
    const done = Math.abs(f - fn) <= tol * Math.max(1, Math.abs(f), Math.abs(fn));
    x = xn; f = fn; g = gn2;
    if (done || (pgtol > 0 && Math.max(...g.map(Math.abs)) <= pgtol)) break;
  }
  return { x, f };
}

/* variance-stabilizing normalization (Huber et al., Bioinformatics 2002), as
   R's vsn (vsn2, justvsn) fits it: arsinh(a_j + e^b_j * y) = mu_i + e by
   maximum profile likelihood, from a = 0 and b = 1, stopping as its
   L-BFGS-B does (factr 5e7, pgtol 2e-4); 7 rounds of least trimmed squares
   (the rows within the 90% quantile of their residuals in each of 5 slices
   by mean, all of the lowest slice); returned as justvsn does, on a
   log2-like scale (glog2 minus log2(2 e^mean(b))). `V` holds log2 values;
   the used columns are transformed */
function vsnNormalize(V, n, m, cols) {
  const out = Float32Array.from(V), C = cols.length;
  const rows = [];
  // every row with a value (one value adds to the likelihood's Jacobian, as in vsn)
  for (let i = 0; i < n; i++) { let k = 0; for (const j of cols) if (isNum(V[i * m + j])) k++; if (k >= 1) rows.push(i); }
  if (rows.length < 42 || C < 2) return out;
  const y = new Float64Array(rows.length * C).fill(NaN);
  rows.forEach((i, r) => cols.forEach((j, c) => { const v = V[i * m + j]; if (isNum(v)) y[r * C + c] = 2 ** v; }));
  let par = new Float64Array(2 * C);
  for (let c = 0; c < C; c++) par[C + c] = 1;
  let subset = rows.map((_, r) => r);
  const h = new Float64Array(rows.length * C), mu = new Float64Array(rows.length);
  const transform = (p, list) => {
    for (const r of list) {
      let s = 0, k = 0;
      for (let c = 0; c < C; c++) { const v = y[r * C + c]; if (v === v) { const z = p[c] + Math.exp(p[C + c]) * v; h[r * C + c] = Math.asinh(z); s += h[r * C + c]; k++; } }
      mu[r] = s / k;
    }
  };
  const fg = p => {
    transform(p, subset);
    let N = 0, rss = 0;
    for (const r of subset) for (let c = 0; c < C; c++) { const v = y[r * C + c]; if (v === v) { N++; const d = h[r * C + c] - mu[r]; rss += d * d; } }
    const s2 = rss / N, g = new Float64Array(2 * C);
    let f = 0.5 * N * Math.log(s2);
    for (const r of subset) for (let c = 0; c < C; c++) {
      const v = y[r * C + c]; if (v !== v) continue;
      const eb = Math.exp(p[C + c]), z = p[c] + eb * v, q = 1 + z * z, sq = Math.sqrt(q), res = h[r * C + c] - mu[r];
      f += 0.5 * Math.log(q) - p[C + c];
      g[c] += res / sq / s2 + z / q;
      g[C + c] += res * eb * v / sq / s2 + z * eb * v / q - 1;
    }
    return [f, g];
  };
  for (let round = 0; round < 7; round++) {
    par = lbfgs(fg, par, { maxIter: 60000, tol: 5e7 * 2.220446e-16, pgtol: 2e-4 }).x;
    if (round === 6) break;
    // the rows within the 90% quantile of their residuals in each of 5 slices by mean (rows with a gap
    // have none), and every row of the lowest slice
    const all = rows.map((_, r) => r);
    transform(par, all);
    const rvar = all.map(r => { let s = 0; for (let c = 0; c < C; c++) { if (y[r * C + c] !== y[r * C + c]) return NaN; s += (h[r * C + c] - mu[r]) ** 2; } return s; });
    const byMean = all.slice().sort((a, b) => mu[a] - mu[b]), next = [];
    for (let sl = 0; sl < 5; sl++) {
      const slice = byMean.slice(Math.floor(sl * all.length / 5), Math.floor((sl + 1) * all.length / 5));
      const v = slice.map(r => rvar[r]).filter(isNum);
      const cut = v.length ? quantileSorted(Float64Array.from(v).sort(), 0.9) : -Infinity;
      for (const r of slice) if (sl === 0 || rvar[r] <= cut) next.push(r);
    }
    subset = next;
  }
  // log2-like: arsinh(x) ~ ln(2x) for large x, centred on the columns' mean scale
  let mb = 0;
  for (let c = 0; c < C; c++) mb += par[C + c] / C;
  const shift = 1 + mb / Math.LN2;
  for (let i = 0; i < n; i++) cols.forEach((j, c) => { const v = V[i * m + j]; if (isNum(v)) out[i * m + j] = Math.asinh(par[c] + Math.exp(par[C + c]) * 2 ** v) / Math.LN2 - shift; });
  out.vsn = { a: Array.from(par.slice(0, C)), b: Array.from(par.slice(C)), rows: subset.length };
  return out;
}

/* ---------- imputation: MinProb, kNN ---------- */
/* imputeLCMD's MinProb: each sample's missing values drawn around its 1%
   quantile, with the median of the rows' standard deviations */
function imputeMinProb(V, n, m, cols, seed = 20261213) {
  const out = Float32Array.from(V), rand = mulberry32(seed), got = columnValues(V, n, m, cols);
  const sds = [];
  for (let i = 0; i < n; i++) { const v = []; for (const j of cols) { const x = V[i * m + j]; if (isNum(x)) v.push(x); } if (v.length >= 2) sds.push(sd(v)); }
  const s = sds.length ? median(sds) : 0;
  cols.forEach((j, a) => {
    if (got[a].length < 3) return;
    const q = quantileSorted(Float64Array.from(got[a]).sort(), 0.01);
    for (let i = 0; i < n; i++) if (!isNum(V[i * m + j])) out[i * m + j] = q + s * gaussian(rand);
  });
  return out;
}
/* impute's knn (Troyanskaya et al. 2001): a row's missing values are the
   mean of its k = 10 nearest rows' (Euclidean over its measured samples,
   among the rows measured in all used samples); rows missing in more than
   half the samples take each sample's mean */
function imputeKnn(V, n, m, cols, k = 10) {
  const out = Float32Array.from(V), C = cols.length;
  const complete = [];
  for (let i = 0; i < n; i++) if (cols.every(j => isNum(V[i * m + j]))) complete.push(i);
  // a large table: 3000 of its complete rows, the same each time
  let pool = complete;
  if (pool.length > 3000) { const rand = mulberry32(20261213); pool = pool.map(i => [rand(), i]).sort((a, b) => a[0] - b[0]).slice(0, 3000).map(x => x[1]); }
  const colMean = columnValues(V, n, m, cols).map(v => v.length ? mean(v) : NaN);
  for (let i = 0; i < n; i++) {
    const miss = [], have = [];
    cols.forEach((j, a) => (isNum(V[i * m + j]) ? have : miss).push(a));
    if (!miss.length) continue;
    if (miss.length > C / 2 || pool.length < k) { for (const a of miss) out[i * m + cols[a]] = colMean[a]; continue; }
    const best = [];
    for (const o of pool) {
      let d = 0;
      for (const a of have) { const x = V[i * m + cols[a]] - V[o * m + cols[a]]; d += x * x; }
      d /= have.length;
      if (best.length < k) { best.push([d, o]); if (best.length === k) best.sort((x, y) => x[0] - y[0]); }
      else if (d < best[k - 1][0]) { best[k - 1] = [d, o]; best.sort((x, y) => x[0] - y[0]); }
    }
    for (const a of miss) { let s = 0; for (const [, o] of best) s += V[o * m + cols[a]]; out[i * m + cols[a]] = s / best.length; }
  }
  return out;
}

/* ---------- MDS, as limma's plotMDS ---------- */
/* X: rows samples, columns features (complete). The distance of two samples:
   the root mean square of their `top` largest log2 differences (pairwise
   selection; beyond 300 samples, the `top` most variable features for every
   pair: common selection); then classical scaling (Torgerson, as cmdscale):
   two dimensions and the share of each eigenvalue */
function mds(X, top = 500) {
  const m = X.length, n = m ? X[0].length : 0;
  if (m < 3 || n < 2) return null;
  const D2 = Array.from({ length: m }, () => new Float64Array(m));
  const k = Math.min(top, n);
  if (m <= 300) {
    const d = new Float64Array(n);
    for (let i = 0; i < m; i++) for (let j = i + 1; j < m; j++) {
      for (let f = 0; f < n; f++) { const x = X[i][f] - X[j][f]; d[f] = x * x; }
      const s = k < n ? Float64Array.from(d).sort().subarray(n - k) : d;
      let t = 0; for (const v of s) t += v;
      D2[i][j] = D2[j][i] = t / k;
    }
  } else {
    const v = new Float64Array(n);
    for (let f = 0; f < n; f++) { let mu = 0; for (let i = 0; i < m; i++) mu += X[i][f]; mu /= m; let s = 0; for (let i = 0; i < m; i++) s += (X[i][f] - mu) ** 2; v[f] = s; }
    const keep = Array.from(v.keys()).sort((a, b) => v[b] - v[a]).slice(0, k);
    for (let i = 0; i < m; i++) for (let j = i + 1; j < m; j++) { let t = 0; for (const f of keep) t += (X[i][f] - X[j][f]) ** 2; D2[i][j] = D2[j][i] = t / k; }
  }
  // B = -1/2 J D2 J
  const rowMean = D2.map(r => r.reduce((a, b) => a + b, 0) / m), all = rowMean.reduce((a, b) => a + b, 0) / m;
  const B = D2.map((r, i) => Array.from(r, (x, j) => -0.5 * (x - rowMean[i] - rowMean[j] + all)));
  const { values, vectors } = jacobiEigen(B);
  const pos = values.filter(v => v > 0).reduce((a, b) => a + b, 0) || 1;
  const coords = [0, 1].map(c => Array.from(vectors[c], x => x * Math.sqrt(Math.max(0, values[c]))));
  return { x: coords[0], y: coords[1], share: [values[0] / pos, values[1] / pos], pairwise: m <= 300, top: k };
}
