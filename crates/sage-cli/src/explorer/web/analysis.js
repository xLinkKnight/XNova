/* Statistics on the quantities: comparisons the user defines (volcano,
   ratios), ANOVA across conditions, PCA, correlation, clustering,
   distributions, overlaps; and the drawer of one protein, peptide or
   crosslink. Everything follows the design (conditions, samples used). */

/* ---------- the compute layer ---------- */
const CACHE = new Map();
function cached(key, fn) {
  const k = key + "@" + S.version;
  if (!CACHE.has(k)) { if (CACHE.size > 80) CACHE.clear(); CACHE.set(k, fn()); }
  return CACHE.get(k);
}
function usedColumns(ds) { const out = []; for (let j = 0; j < ds.m; j++) { const s = ds.sampleIndex[j]; if (s >= 0 && included(s)) out.push(j); } return out; }
function columnsOf(ds, conds) { return usedColumns(ds).filter(j => conds.includes(sampleOf(ds.sampleIndex[j]).condition)); }
function colSample(ds, j) { return S.samples[ds.sampleIndex[j]]; }
/* log2 values; `median`: each sample's median moved to the samples' mean
   median; `quantile`: the used samples' quantile functions made one;
   `vsn`: variance-stabilized (intensities only) */
function prepared(ds, normalize) {
  if (normalize === "quantile") return cached(`qnorm:${ds.id}`, () => quantileNormalize(ds.log2, ds.n, ds.m, usedColumns(ds)));
  if (normalize === "vsn") return ds.scale === "intensity" ? cached(`vsn:${ds.id}`, () => vsnNormalize(ds.log2, ds.n, ds.m, usedColumns(ds))) : ds.log2;
  if (normalize !== "median") return ds.log2;
  return cached(`norm:${ds.id}`, () => {
    const { n, m, log2 } = ds, med = new Float64Array(m), has = [];
    columnValues(log2, n, m, Array.from({ length: m }, (_, j) => j)).forEach((v, j) => { if (v.length) { med[j] = quantilesInPlace(v, [0.5])[0]; has.push(med[j]); } });
    const target = has.length ? mean(has) : 0, out = new Float32Array(n * m);
    for (let i = 0; i < n; i++) for (let j = 0; j < m; j++) out[i * m + j] = log2[i * m + j] - med[j] + target;
    return out;
  });
}
/* missing values filled in `cols`: half the row's minimum (log2 minus 1), or
   drawn from a down-shifted normal (Perseus: 1.8 SD down, 0.3 SD wide) */
function imputed(V, ds, cols, mode) {
  if (mode === "none") return V;
  if (mode === "minprob") return imputeMinProb(V, ds.n, ds.m, cols);
  if (mode === "knn") return imputeKnn(V, ds.n, ds.m, cols);
  const { n, m } = ds, out = Float32Array.from(V);
  if (mode === "halfmin") {
    for (let i = 0; i < n; i++) {
      let lo = Infinity;
      for (const j of cols) { const x = V[i * m + j]; if (isNum(x) && x < lo) lo = x; }
      if (!isFinite(lo)) continue;
      for (const j of cols) if (!isNum(V[i * m + j])) out[i * m + j] = lo - 1;
    }
  } else {
    const rand = mulberry32(20261213), got = columnValues(V, n, m, cols);
    const mu = got.map(v => v.length >= 3 ? mean(v) : NaN), s = got.map((v, a) => v.length >= 3 ? Math.sqrt(variance(v, mu[a])) : NaN);
    for (let i = 0; i < n; i++) cols.forEach((j, a) => { if (mu[a] === mu[a] && !isNum(V[i * m + j])) out[i * m + j] = mu[a] - 1.8 * s[a] + 0.3 * s[a] * gaussian(rand); });
  }
  return out;
}
function rowLabel(ds, i) {
  if (ds.level === "protein" || ds.level === "gene") return ds.level === "gene" ? ds.ids[i] : geneOf(ds.protein[i]) || ds.ids[i];
  if (ds.level === "site") return `${geneOf(ds.protein[i]) || accession(ds.protein[i])} ${String(ds.ids[i]).replace(/^.*:/, "")}`;
  if (ds.level === "residue_pair" || ds.level === "protein_pair") return ds.ids[i].replace(/\b(sp|tr|sg)\|[^|]+\|/g, "").replace(/_[A-Z0-9]+(?=[: ]|$)/g, "");
  return ds.ids[i];
}
function proteinDataset() { const a = dataset(S.active.dataset); return a && a.level === "protein" ? a : S.datasets.find(d => d.level === "protein") || null; }
function activeComparison() { return S.comparisons.find(c => c.id === S.active.comparison) || S.comparisons[0] || null; }

/* a comparison: per row, log2 fold change, test, p, q and the call */
function compareResult(c) {
  return cached(`cmp:${c.id}:${c.dataset}:${c.num}:${c.den}:${c.test}:${c.correction}:${c.minValid}:${c.impute}:${c.normalize}:${c.fc}:${c.q}:${c.useP}`, () => {
    const ds = dataset(c.dataset);
    const fail = message => ({ ok: false, message });
    if (!ds) return fail("This comparison's quantities are not in this page.");
    if (!c.num.length || !c.den.length) return fail("Pick a condition on each side.");
    if (c.num.some(x => c.den.includes(x))) return fail("A condition cannot be on both sides.");
    const A = columnsOf(ds, c.num), B = columnsOf(ds, c.den);
    if (A.length < 2 || B.length < 2) return fail(`Needs two samples or more on each side; now ${A.length} and ${B.length} (samples left out do not count).`);
    const V = imputed(prepared(ds, c.normalize), ds, [...A, ...B], c.impute);
    const { n, m } = ds;
    let pairs = null;
    const moderated = c.test === "limma" || c.test === "limma_paired";
    if (c.test === "paired" || c.test === "limma_paired") {
      const repA = new Map(A.map(j => [sampleOf(ds.sampleIndex[j]).bio_rep, j])), repB = new Map(B.map(j => [sampleOf(ds.sampleIndex[j]).bio_rep, j]));
      pairs = [...repA.keys()].filter(r => r && repB.has(r)).map(r => [repA.get(r), repB.get(r)]);
      if (pairs.length < 2) return fail("A paired test needs replicates numbered alike on both sides (set them on the Experiment page).");
    }
    const fc = new Float64Array(n).fill(NaN), p = new Float64Array(n).fill(NaN), meanA = new Float64Array(n).fill(NaN), meanB = new Float64Array(n).fill(NaN);
    const nA = new Uint16Array(n), nB = new Uint16Array(n), cvA = new Float64Array(n).fill(NaN), cvB = new Float64Array(n).fill(NaN);
    // the CV of the linear values (Welford's running sums)
    const cv = vals => { let k = 0, mu = 0, m2 = 0; for (const x of vals) { const l = 2 ** x, d = l - mu; k++; mu += d / k; m2 += d * (l - mu); } return k >= 2 && mu > 0 ? 100 * Math.sqrt(m2 / (k - 1)) / mu : NaN; };
    // each row's values on each side, in buffers used again for every row
    const bufA = new Float64Array(A.length), bufB = new Float64Array(B.length);
    // limma: each row's coefficient, its unscaled standard error, residual variance and df
    const lm = moderated ? { coef: new Float64Array(n).fill(NaN), un: new Float64Array(n).fill(NaN), s2: new Float64Array(n).fill(NaN), df: new Float64Array(n).fill(NaN) } : null;
    for (let i = 0; i < n; i++) {
      const base = i * m;
      let ka = 0, kb = 0;
      for (const j of A) { const x = V[base + j]; if (x === x) bufA[ka++] = x; }
      for (const j of B) { const x = V[base + j]; if (x === x) bufB[kb++] = x; }
      const a = bufA.subarray(0, ka), b = bufB.subarray(0, kb);
      nA[i] = a.length; nB[i] = b.length;
      if (a.length) meanA[i] = mean(a);
      if (b.length) meanB[i] = mean(b);
      if (a.length && b.length) fc[i] = meanA[i] - meanB[i];
      cvA[i] = cv(a); cvB[i] = cv(b);
      if (a.length < c.minValid || b.length < c.minValid) continue;
      let r;
      if (c.test === "student") r = student(a, b);
      else if (c.test === "mwu") r = mannWhitney(a, b);
      else if (c.test === "limma") {
        const df = a.length + b.length - 2;
        if (df > 0) { const ma = mean(a), mb = mean(b); let ss = 0; for (const x of a) ss += (x - ma) ** 2; for (const x of b) ss += (x - mb) ** 2; lm.coef[i] = ma - mb; lm.un[i] = Math.sqrt(1 / a.length + 1 / b.length); lm.s2[i] = ss / df; lm.df[i] = df; }
        continue;
      }
      else if (c.test === "limma_paired") {
        const d = pairs.map(([x, y]) => V[i * m + x] - V[i * m + y]).filter(isNum);
        if (d.length) fc[i] = mean(d);
        if (d.length >= Math.max(2, c.minValid)) { lm.coef[i] = mean(d); lm.un[i] = 1 / Math.sqrt(d.length); lm.s2[i] = variance(d); lm.df[i] = d.length - 1; }
        continue;
      }
      else if (c.test === "paired") { const pr = pairs.map(([x, y]) => [V[i * m + x], V[i * m + y]]).filter(([x, y]) => isNum(x) && isNum(y)); r = pr.length >= Math.max(2, c.minValid) ? paired(pr) : { p: NaN }; if (pr.length) fc[i] = mean(pr.map(([x, y]) => x - y)); }
      else r = welch(a, b);
      p[i] = r.p;
    }
    let prior = null;
    if (moderated) { const r = moderatedT(lm.coef, lm.un, lm.s2, lm.df); p.set(r.p); prior = { d0: r.d0, s0sq: r.s0sq }; }
    const q = c.correction === "bonferroni" ? bonferroni(p) : c.correction === "none" ? Float64Array.from(p) : bh(p);
    const call = new Int8Array(n);
    let up = 0, down = 0, tested = 0;
    for (let i = 0; i < n; i++) {
      if (isNum(p[i])) tested++;
      const s = c.useP ? p[i] : q[i];
      if (isNum(s) && s <= c.q && Math.abs(fc[i]) >= c.fc) { call[i] = fc[i] > 0 ? 1 : -1; if (call[i] > 0) up++; else down++; }
    }
    return { ok: true, ds, A, B, fc, p, q, call, up, down, tested, meanA, meanB, nA, nB, cvA, cvB, prior };
  });
}
const TESTS = [["welch", "Welch's t-test"], ["student", "Student's t-test"], ["limma", "Moderated t-test (limma)"], ["paired", "Paired t-test (by replicate)"], ["limma_paired", "Moderated paired t-test (limma, by replicate)"], ["mwu", "Mann-Whitney U"]];
const CORRECTIONS = [["bh", "Benjamini-Hochberg (FDR)"], ["bonferroni", "Bonferroni"], ["none", "None"]];
const IMPUTE = [["none", "None: test the values measured"], ["halfmin", "Half the protein's minimum"], ["normal", "Down-shifted normal (Perseus)"], ["minprob", "MinProb (each sample's 1% quantile)"], ["knn", "k nearest neighbours (k = 10)"]];
const NORMALIZE = [["none", "As quantified"], ["median", "Median-centred per sample"], ["quantile", "Quantile"], ["vsn", "Variance-stabilizing (vsn; intensities)"]];

/* ---------- volcano ---------- */
const VOLCANO_DEFAULTS = { labels: 12, colorBy: "call", yAxis: "p", pointSize: 3 };
const SEL = { ds: null, row: null, brushed: null };
function volcanoSpec(st, c, res, opts = {}) {
  const ds = res.ds, n = ds.n, useQ = st.yAxis === "q";
  const rows = [];
  for (let i = 0; i < n; i++) if (isNum(res.fc[i]) && isNum(res.p[i])) rows.push(i);
  const yOf = i => -Math.log10(Math.max(1e-300, useQ ? res.q[i] : res.p[i]));
  const up = st.up || cssVar("--up"), down = st.down || cssVar("--down"), ns = cssVar("--ns");
  const organisms = ds.level === "protein" ? [...new Set(rows.map(i => organismOf(ds.protein[i])).filter(Boolean))] : [];
  const byOrg = st.colorBy === "organism" && organisms.length > 1;
  const orgColor = o => paletteColor(organisms.indexOf(o));
  const lim = Math.max(1, ...rows.map(i => Math.abs(res.fc[i]))) * 1.06;
  let threshold = -Math.log10(c.q);
  if (!useQ && !c.useP) { let pmax = 0; for (const i of rows) if (res.q[i] <= c.q && res.p[i] > pmax) pmax = res.p[i]; threshold = pmax > 0 ? -Math.log10(pmax) : NaN; }
  const sig = rows.filter(i => res.call[i]).sort((a, b) => res.p[a] - res.p[b]);
  const labelRows = sig.slice(0, opts.mini ? Math.min(8, st.labels) : st.labels);
  const selected = SEL.ds === ds.id ? SEL.row : null;
  const ordered = [...rows.filter(i => !res.call[i]), ...rows.filter(i => res.call[i])];
  return {
    title: `${comparisonName(c)}`,
    height: opts.height || 460,
    size: (avail, s2) => { const h = s2.height || opts.height || 460; return { width: Math.min(avail, Math.round(h * 2.2)), height: h }; },
    x: { type: "linear", domain: [-lim, lim], label: `log2 fold change (${c.num.join("+")} / ${c.den.join("+")})` },
    y: { type: "linear", domain: [0, Math.max(threshold || 0, ...rows.map(yOf)) * 1.06 || 1], label: useQ ? "−log10 q-value" : "−log10 p-value" },
    layers: [
      { type: "vline", values: [-c.fc, c.fc], color: cssVar("--axis"), dash: "4 4" },
      isNum(threshold) ? { type: "hline", value: threshold, color: cssVar("--axis"), dash: "4 4" } : null,
      {
        type: "points", data: ordered, x: i => res.fc[i], y: yOf,
        fill: i => byOrg ? orgColor(organismOf(ds.protein[i])) : res.call[i] > 0 ? up : res.call[i] < 0 ? down : ns,
        r: i => res.call[i] ? 1 : 0.72, opacity: i => res.call[i] || byOrg ? 1 : 0.55,
        selected: i => i === selected || (SEL.brushed && SEL.ds === ds.id && SEL.brushed.has(i)),
        tip: i => `<b>${esc(rowLabel(ds, i))}</b>${ds.level === "protein" ? ` <span class="m">${esc(accession(ds.protein[i]))}</span><br><span class="m">${esc(info(ds.protein[i]).description)}</span>` : ""}<br>log2 FC <b>${fmtNum(res.fc[i], 2)}</b> · p ${fmtP(res.p[i])} · q ${fmtP(res.q[i])}<br><span class="m">mean ${fmtNum(res.meanA[i], 2)} vs ${fmtNum(res.meanB[i], 2)} · n ${res.nA[i]} vs ${res.nB[i]}</span>`,
        click: i => { SEL.ds = ds.id; SEL.row = i; openFeature(ds, i); bus.emit("select", { ds: ds.id, row: i }); },
        labels: st.labels > 0 ? { items: labelRows, text: i => rowLabel(ds, i).slice(0, 24), color: i => res.call[i] > 0 ? up : down } : null,
      },
    ],
    legend: byOrg ? organisms.map(o => ({ key: o, label: o, color: orgColor(o) }))
      : [{ key: "up", label: `up ${fmtInt(res.up)}`, color: up, styleKey: "up" }, { key: "down", label: `down ${fmtInt(res.down)}`, color: down, styleKey: "down" }, { key: "ns", label: "not changed", color: ns }],
    onBrush: opts.mini ? null : picked => { SEL.ds = ds.id; SEL.brushed = picked.length ? new Set(picked) : null; bus.emit("brush", { ds: ds.id }); },
    extras: [
      { key: "labels", label: "Labels on the strongest", min: 0, max: 40, step: 1 },
      { key: "yAxis", label: "y axis", type: "select", options: [["p", "p-value"], ["q", "q-value (adjusted)"]] },
      ...(organisms.length > 1 ? [{ key: "colorBy", label: "Colour by", type: "select", options: [["call", "Up, down, not changed"], ["organism", "Organism"]] }] : []),
    ],
    csv: () => rows.map(i => ({ id: ds.ids[i], label: rowLabel(ds, i), log2_fc: res.fc[i], p: res.p[i], q: res.q[i], mean_a: res.meanA[i], mean_b: res.meanB[i], n_a: res.nA[i], n_b: res.nB[i], call: res.call[i] })),
  };
}

/* ---------- Comparisons page ---------- */
const CMPUI = { filter: "all", q: "", table: null, apply: null };
bus.on("brush", () => { if (CMPUI.table && CMPUI.table.root.isConnected && CMPUI.apply) { CMPUI.filter = SEL.brushed ? "brushed" : "all"; CMPUI.apply(); } });
RENDER.compare = sec => {
  const groups = groupConditions();
  sec.innerHTML = `
    <div class="pagehead"><div><h1>Comparisons</h1><p>Choose the conditions on each side, the test, its correction and cut-offs. Several conditions on one side are pooled. Every comparison follows the design: change a condition or leave a sample out on the Experiment page and the results follow.</p></div>
      <div class="right"><button class="btn" data-a="new">${ICONS.plus} Comparison</button>
        <select class="input" id="eachref" title="A comparison of every other condition against this one"><option value="">Each against...</option>${groups.map(g => `<option>${esc(g)}</option>`).join("")}</select>
        <button class="btn" data-a="pairs" title="Every pair of conditions">All pairs</button></div></div>
    <div class="grid g-1-2">
      <div class="card glass" id="cmpside"></div>
      <div class="card glass"><div class="head"><h2 id="cmptitle">Volcano plot</h2><span class="sub" id="cmpsub"></span></div><div id="volcano"></div><p class="note">Hover for the values, click a point for its details, drag a rectangle to pick several (the table below then shows those).</p></div>
    </div>
    <div class="card glass"><div class="head"><h2>Results</h2><span class="sub" id="ressub"></span>
      <div class="right"><input class="input sm" id="resq" placeholder="Filter" style="width:200px" value="${esc(CMPUI.q)}"><div class="seg" id="resf"><button data-f="all">All</button><button data-f="changed">Changed</button><button data-f="up">Up</button><button data-f="down">Down</button><button data-f="brushed">Picked</button></div><button class="btn sm" id="resprof" title="The first 20 rows shown (pick some on the volcano plot, or filter), across the samples">Profiles</button></div></div><div id="restable"></div></div>
    <div class="grid g2">
      <div class="card glass"><div class="head"><h2>Ratios</h2><span class="sub">the distribution of log2 fold changes${""}</span></div><div id="ratios"></div><div id="ratiotable"></div></div>
      <div class="card glass"><div class="head"><h2>Across conditions</h2><span class="sub">one-way ANOVA or Kruskal-Wallis</span></div><div id="anova"></div></div>
    </div>`;
  sec.querySelector('[data-a="new"]').onclick = () => {
    const g = groupConditions(), ds = S.active.dataset || (S.datasets[0] || {}).id;
    const c = newComparison(g.slice(1, 2).length ? [g[1]] : [], g.slice(0, 1), ds);
    S.comparisons.push(c); S.active.comparison = c.id; save(); invalidate("compare", "overview");
  };
  sec.querySelector("#eachref").onchange = ev => {
    const ref = ev.target.value; if (!ref) return;
    const ds = (activeComparison() || {}).dataset || S.active.dataset;
    let added = 0;
    for (const g of groupConditions()) if (g !== ref && !S.comparisons.some(c => c.num.join() === g && c.den.join() === ref && c.dataset === ds)) { S.comparisons.push(newComparison([g], [ref], ds)); added++; }
    toast(`${added} comparison${added === 1 ? "" : "s"} added.`); save(); invalidate("compare", "overview");
  };
  sec.querySelector('[data-a="pairs"]').onclick = () => {
    const g = groupConditions(), ds = (activeComparison() || {}).dataset || S.active.dataset;
    if (g.length * (g.length - 1) / 2 > 45 && !confirm(`${g.length * (g.length - 1) / 2} comparisons: add them all?`)) return;
    let added = 0;
    for (let a = 0; a < g.length; a++) for (let b = a + 1; b < g.length; b++) if (!S.comparisons.some(c => c.num.join() === g[b] && c.den.join() === g[a] && c.dataset === ds)) { S.comparisons.push(newComparison([g[b]], [g[a]], ds)); added++; }
    toast(`${added} comparison${added === 1 ? "" : "s"} added.`); save(); invalidate("compare", "overview");
  };
  drawComparisonSide(sec);
  drawComparison(sec);
};
function drawComparisonSide(sec) {
  const side = sec.querySelector("#cmpside"), c = activeComparison();
  const list = S.comparisons.map(x => { const r = compareResult(x); return `<div class="cmp${c && x.id === c.id ? " on" : ""}" data-id="${x.id}"><span class="nm" title="${esc(comparisonName(x))}">${esc(comparisonName(x))}</span><span class="ct">${r.ok ? `<span style="color:var(--up)">▲${fmtInt(r.up)}</span><span style="color:var(--down)">▼${fmtInt(r.down)}</span>` : `<span class="faint" title="${esc(r.message)}">–</span>`}</span><button class="x" data-del="${x.id}" title="Delete">×</button></div>`; }).join("");
  const chips = (side, sel) => S.design.conditions.map(cd => { const n = conditionCounts()[cd.name] || 0; return `<span class="chip click${sel.includes(cd.name) ? " on" : ""}" data-side="${side}" data-c="${esc(cd.name)}" title="${n} sample${n === 1 ? "" : "s"} used"><i class="sw" style="background:${cd.color}"></i>${esc(cd.name)} <span class="faint">${n}</span></span>`; }).join("");
  const opt = (list2, v) => list2.map(([k, l]) => `<option value="${k}"${String(v) === k ? " selected" : ""}>${esc(l)}</option>`).join("");
  side.innerHTML = `<div class="head"><h2>Comparisons</h2><span class="sub">${S.comparisons.length}</span></div>
    <div class="cmplist">${list || `<div class="empty">None yet. Add one above${groupConditions().length < 2 ? ", after grouping samples into conditions on the Experiment page" : ""}.</div>`}</div>
    ${c ? `<h3>This comparison</h3>
    <div class="field"><span>Quantities</span><div class="row" style="flex-wrap:nowrap"><select class="input" data-k="dataset" style="flex:1;min-width:0">${S.datasets.map(d => `<option value="${d.id}"${d.id === c.dataset ? " selected" : ""}>${esc(d.label)}</option>`).join("")}</select><button class="btn sm" data-a="derive" title="Peptides or sites summed into proteins or genes, or relative to their protein">Derived…</button></div></div>
    <div class="vs" style="margin:10px 0"><div class="field"><span>Numerator (A)</span><div class="picker">${chips("num", c.num)}</div></div><div class="mid">vs</div><div class="field"><span>Denominator (B)</span><div class="picker">${chips("den", c.den)}</div></div></div>
    <div class="grid g2" style="gap:10px">
      <label class="field"><span>Test</span><select class="input" data-k="test">${opt(TESTS, c.test)}</select></label>
      <label class="field"><span>Correction</span><select class="input" data-k="correction">${opt(CORRECTIONS, c.correction)}</select></label>
      <label class="field"><span>Values per side, at least</span><input class="input" type="number" min="1" max="50" data-k="minValid" value="${c.minValid}"></label>
      <label class="field"><span>Missing values</span><select class="input" data-k="impute">${opt(IMPUTE, c.impute)}</select></label>
      <label class="field"><span>Normalization</span><select class="input" data-k="normalize">${opt(NORMALIZE, c.normalize)}</select></label>
      <label class="field"><span>|log2 FC| at least</span><input class="input" type="number" min="0" step="0.1" data-k="fc" value="${c.fc}"></label>
      <label class="field"><span>${c.useP ? "p" : "q"}-value at most</span><input class="input" type="number" min="0" max="1" step="0.01" data-k="q" value="${c.q}"></label>
      <label class="check" style="margin-top:18px"><input type="checkbox" data-k="useP"${c.useP ? " checked" : ""}> Cut on p, not q</label>
    </div>
    <p class="note">The fold change is the difference of the sides' mean log2 values (the ratio of geometric means). Imputed values change the test, not which proteins were measured; leave imputation off unless the missing values are below detection.</p>` : ""}`;
  const derive = side.querySelector('[data-a="derive"]');
  if (derive) derive.onclick = () => derivedDialog(d => { if (d) c.dataset = d.id; save(); drawComparisonSide(sec); drawComparison(sec); invalidate("overview", "proteins"); });
  side.querySelectorAll(".cmp").forEach(e => e.onclick = ev => { if (ev.target.closest("[data-del]")) return; S.active.comparison = e.dataset.id; save(); drawComparisonSide(sec); drawComparison(sec); invalidate("overview", "proteins"); });
  side.querySelectorAll("[data-del]").forEach(b => b.onclick = () => { S.comparisons = S.comparisons.filter(x => x.id !== b.dataset.del); if (S.active.comparison === b.dataset.del) S.active.comparison = (S.comparisons[0] || {}).id || null; save(); invalidate("compare", "overview", "proteins"); });
  side.querySelectorAll("[data-side]").forEach(ch => ch.onclick = () => {
    const k = ch.dataset.side, name = ch.dataset.c, other = k === "num" ? "den" : "num";
    c[k] = c[k].includes(name) ? c[k].filter(x => x !== name) : [...c[k], name];
    c[other] = c[other].filter(x => x !== name);
    save(); drawComparisonSide(sec); drawComparison(sec); invalidate("overview", "proteins");
  });
  side.querySelectorAll("[data-k]").forEach(inp => inp.addEventListener("change", () => {
    const k = inp.dataset.k;
    c[k] = inp.type === "checkbox" ? inp.checked : inp.type === "number" ? Math.max(0, +inp.value) : inp.value;
    if (k === "minValid") c[k] = Math.max(1, Math.round(c[k]));
    save(); drawComparisonSide(sec); drawComparison(sec); invalidate("overview", "proteins");
  }));
}
function drawComparison(sec) {
  const c = activeComparison(), vol = sec.querySelector("#volcano");
  if (!c) { vol.innerHTML = `<div class="empty">No comparison.</div>`; sec.querySelector("#restable").innerHTML = ""; return; }
  const res = compareResult(c);
  sec.querySelector("#cmptitle").textContent = comparisonName(c);
  if (!res.ok) {
    vol.innerHTML = `<div class="empty">${esc(res.message)}</div>`;
    sec.querySelector("#cmpsub").textContent = "";
    ["#restable", "#ratios", "#ratiotable"].forEach(s => sec.querySelector(s).innerHTML = "");
    drawAnova(sec);
    return;
  }
  const ds = res.ds;
  sec.querySelector("#cmpsub").textContent = `${ds.label} · ${res.A.length} vs ${res.B.length} samples · ${fmtInt(res.tested)} tested · ${TESTS.find(t => t[0] === c.test)[1]}${res.prior ? ` (prior: d0 ${isFinite(res.prior.d0) ? fmtNum(res.prior.d0, 2) : "∞"}, s0 ${fmtSig(Math.sqrt(res.prior.s0sq), 3)})` : ""}, ${CORRECTIONS.find(t => t[0] === c.correction)[1]}${c.normalize === "vsn" && ds.scale !== "intensity" ? " · vsn needs intensities: as quantified" : ""}`;
  figure(vol, "volcano", st => volcanoSpec(st, c, res, {}), VOLCANO_DEFAULTS);
  drawResultTable(sec, c, res);
  drawRatios(sec, c, res);
  drawAnova(sec);
}
function drawResultTable(sec, c, res) {
  const ds = res.ds, n = ds.n, isProt = ds.level === "protein";
  const cols = [
    { key: "label", label: isProt ? "Gene" : "Feature", width: "minmax(120px, 1.2fr)", value: i => rowLabel(ds, i), html: i => `<b>${esc(rowLabel(ds, i))}</b>` },
    ...(isProt ? [{ key: "acc", label: "Protein", width: "minmax(90px, .8fr)", value: i => accession(ds.protein[i]), cls: "acc" }, { key: "desc", label: "Description", width: "minmax(160px, 2fr)", value: i => info(ds.protein[i]).description }] : []),
    { key: "fc", label: "log2 FC", width: "78px", num: true, value: i => res.fc[i], html: i => fmtNum(res.fc[i], 2) },
    { key: "p", label: "p-value", width: "84px", num: true, value: i => res.p[i], html: i => fmtP(res.p[i]) },
    { key: "q", label: "q-value", width: "84px", num: true, value: i => res.q[i], html: i => fmtP(res.q[i]) },
    { key: "ma", label: `Mean A`, width: "76px", num: true, value: i => res.meanA[i], html: i => fmtNum(res.meanA[i], 2), title: "Mean log2 of " + c.num.join(" + ") },
    { key: "mb", label: `Mean B`, width: "76px", num: true, value: i => res.meanB[i], html: i => fmtNum(res.meanB[i], 2), title: "Mean log2 of " + c.den.join(" + ") },
    { key: "na", label: "n A", width: "52px", num: true, value: i => res.nA[i] },
    { key: "nb", label: "n B", width: "52px", num: true, value: i => res.nB[i] },
    { key: "cva", label: "CV A %", width: "70px", num: true, value: i => res.cvA[i], html: i => fmtNum(res.cvA[i], 1) },
    { key: "cvb", label: "CV B %", width: "70px", num: true, value: i => res.cvB[i], html: i => fmtNum(res.cvB[i], 1) },
    { key: "call", label: "Change", width: "76px", value: i => res.call[i], html: i => callPill(res.call[i]) },
  ];
  CMPUI.table = new VTable(sec.querySelector("#restable"), {
    columns: cols, height: 420, sortKey: "p", sortDir: 1, csvName: comparisonName(c).replace(/\W+/g, "_"),
    foot: (shown, total) => `${fmtInt(shown)} of ${fmtInt(total)}<span class="spacer"></span><button class="btn sm ghost" data-csv>CSV</button>`,
    onClick: i => { SEL.ds = ds.id; SEL.row = i; openFeature(ds, i); if (FIGS.volcano) FIGS.volcano.redraw(); },
  });
  const all = Array.from({ length: n }, (_, i) => i).filter(i => isNum(res.fc[i]));
  const apply = () => {
    const match = textMatcher(CMPUI.q), f = CMPUI.filter;
    CMPUI.table.setRows(all.filter(i => (f === "all" || (f === "changed" && res.call[i]) || (f === "up" && res.call[i] > 0) || (f === "down" && res.call[i] < 0) || (f === "brushed" && SEL.brushed && SEL.ds === ds.id && SEL.brushed.has(i)))
      && (!match || match(rowLabel(ds, i), ds.ids[i], isProt ? info(ds.protein[i]).description : ""))));
    sec.querySelectorAll("#resf button").forEach(b => b.classList.toggle("on", b.dataset.f === f));
  };
  sec.querySelectorAll("#resf button").forEach(b => b.onclick = () => { CMPUI.filter = b.dataset.f; apply(); });
  sec.querySelector("#resprof").onclick = () => openProfiles(ds, CMPUI.table.view.slice(0, 20), comparisonName(c));
  sec.querySelector("#resq").oninput = debounce(ev => { CMPUI.q = ev.target.value; apply(); }, 150);
  sec.querySelector("#ressub").textContent = `${fmtInt(res.up)} up, ${fmtInt(res.down)} down at |log2 FC| ≥ ${c.fc} and ${c.useP ? "p" : "q"} ≤ ${c.q}`;
  CMPUI.apply = apply;
  apply();
}
/* several rows across the samples used (condition order), or each
   condition's mean ± SD: up to 20, each its colour; gaps where a sample has
   no value */
const PROFILE = { mode: "samples" };
function openProfiles(ds, rows, title) {
  if (!rows.length) { toast("No rows shown to plot."); return; }
  rows = rows.slice(0, 20);
  const scrim = el("div", { class: "scrim" });
  scrim.innerHTML = `<div class="dialog glass" role="dialog" style="width:min(1200px,100%)"><div class="dhead row" style="justify-content:space-between"><h2>Profiles: ${esc(title || ds.label)}</h2>
    <div class="row"><div class="seg" id="profmode"><button data-m="samples">Each sample</button><button data-m="conditions">Condition means ± SD</button></div><button class="btn sm icon ghost" data-a="close">${ICONS.close}</button></div></div>
    <p>${rows.length} rows of ${esc(ds.label)} (log2${ds.scale === "log2ratio" ? " ratios" : ""}), the samples used in condition order.</p><div id="profplot"></div></div>`;
  document.body.appendChild(scrim);
  const close = () => scrim.remove();
  scrim.addEventListener("mousedown", ev => { if (ev.target === scrim) close(); });
  scrim.querySelector('[data-a="close"]').onclick = close;
  const draw = () => {
    scrim.querySelectorAll("#profmode button").forEach(b => b.classList.toggle("on", b.dataset.m === PROFILE.mode));
    const conds = S.design.conditions.map(c => c.name);
    const cols = usedColumns(ds).slice().sort((a, b) => conds.indexOf(sampleOf(ds.sampleIndex[a]).condition) - conds.indexOf(sampleOf(ds.sampleIndex[b]).condition));
    const byCond = PROFILE.mode === "conditions";
    const keys = byCond ? conds.filter(c => cols.some(j => sampleOf(ds.sampleIndex[j]).condition === c)) : cols.map(j => S.samples[ds.sampleIndex[j]].name);
    const value = (i, key) => {
      if (!byCond) { const j = cols[keys.indexOf(key)]; return ds.log2[i * ds.m + j]; }
      const v = cols.filter(j => sampleOf(ds.sampleIndex[j]).condition === key).map(j => ds.log2[i * ds.m + j]).filter(isNum);
      return v.length ? mean(v) : NaN;
    };
    const sdOf = (i, key) => { const v = cols.filter(j => sampleOf(ds.sampleIndex[j]).condition === key).map(j => ds.log2[i * ds.m + j]).filter(isNum); return v.length >= 2 ? sd(v) : 0; };
    const layers = [], all = [];
    rows.forEach((i, k) => {
      const color = paletteColor(k);
      let run = [];
      const flush = () => { if (run.length > 1) layers.push({ type: "line", points: run, color, width: 1.4, tip: p => `<b>${esc(rowLabel(ds, i))}</b><br>${esc(p[0])}: ${fmtNum(p[1], 2)}` }); run = []; };
      for (const key of keys) { const v = value(i, key); if (isNum(v)) { run.push([key, v]); all.push(v); if (byCond) { const e = sdOf(i, key); if (e) { layers.push({ type: "line", points: [[key, v - e], [key, v + e]], color, width: 1, opacity: 0.6 }); all.push(v - e, v + e); } } } else flush(); }
      flush();
      layers.push({ type: "points", data: keys.filter(key => isNum(value(i, key))), x: key => key, y: key => value(i, key), fill: () => color, r: () => 0.8, tip: key => `<b>${esc(rowLabel(ds, i))}</b><br>${esc(key)}: ${fmtNum(value(i, key), 2)}`, click: () => openFeature(ds, i) });
    });
    figure(scrim.querySelector("#profplot"), "profiles", st => ({
      title: `Profiles, ${ds.label}`, height: 420, size: (avail, s2) => ({ width: bandWidth(keys.length, avail, byCond ? 90 : 34), height: s2.height || 420 }),
      x: { type: "band", domain: keys, padding: 0.2, labelChars: 18 }, y: { type: "linear", domain: extent(all, 0.08), label: ds.scale === "log2ratio" ? "log2 ratio" : "log2 value" },
      layers, legend: rows.map((i, k) => ({ key: String(i), label: rowLabel(ds, i), color: paletteColor(k) })),
      csv: () => rows.map(i => Object.fromEntries([["row", rowLabel(ds, i)], ...keys.map(key => [key, value(i, key)])])),
    }), { pointSize: 4 });
  };
  scrim.querySelectorAll("#profmode button").forEach(b => b.onclick = () => { PROFILE.mode = b.dataset.m; draw(); });
  draw();
}
/* the fold changes' distribution, by organism where there are several */
function drawRatios(sec, c, res) {
  const ds = res.ds, rows = [];
  for (let i = 0; i < ds.n; i++) if (isNum(res.fc[i]) && res.nA[i] >= c.minValid && res.nB[i] >= c.minValid) rows.push(i);
  const orgs = ds.level === "protein" ? [...new Set(rows.map(i => organismOf(ds.protein[i])).filter(Boolean))] : [];
  const groups = orgs.length > 1 ? orgs.map(o => ({ key: o, rows: rows.filter(i => organismOf(ds.protein[i]) === o) })) : [{ key: "all", rows }];
  const fcs = rows.map(i => res.fc[i]);
  if (fcs.length < 5) { sec.querySelector("#ratios").innerHTML = `<div class="empty">Too few values.</div>`; sec.querySelector("#ratiotable").innerHTML = ""; return; }
  const lo = quantileSorted(sorted(fcs), 0.002), hi = quantileSorted(sorted(fcs), 0.998), grid = [];
  for (let k = 0; k <= 120; k++) grid.push(lo + (hi - lo) * k / 120);
  const curves = groups.map((g, gi) => ({ ...g, color: groups.length > 1 ? paletteColor(gi) : cssVar("--accent"), dens: kde(g.rows.map(i => res.fc[i]).filter(v => v >= lo && v <= hi), grid), med: median(g.rows.map(i => res.fc[i])) }));
  figure(sec.querySelector("#ratios"), "ratios", st => ({
    height: 280,
    x: { type: "linear", domain: [lo, hi], label: `log2 (${c.num.join("+")} / ${c.den.join("+")})` },
    y: { type: "linear", domain: [0, Math.max(...curves.flatMap(cv => cv.dens)) * 1.08], label: "Density" },
    layers: [
      { type: "vline", value: 0, color: cssVar("--axis") },
      ...curves.map(cv => ({ type: "line", points: grid.map((g, k) => [g, cv.dens[k]]), color: cv.color, area: true, areaOpacity: 0.12, base: 0, tip: p => `<b>${esc(cv.key)}</b><br>log2 ratio ${fmtNum(p[0], 2)}` })),
      ...curves.map(cv => ({ type: "vline", value: cv.med, color: cv.color, dash: "3 3" })),
    ],
    legend: curves.map(cv => ({ key: cv.key, label: `${cv.key === "all" ? "all" : cv.key}: median ${fmtNum(cv.med, 2)}`, color: cv.color, shape: "line" })),
    csv: () => rows.map(i => ({ id: ds.ids[i], organism: ds.level === "protein" ? organismOf(ds.protein[i]) : "", log2_ratio: res.fc[i] })),
  }));
  sec.querySelector("#ratiotable").innerHTML = `<table style="width:100%;font-size:12.5px;border-collapse:collapse;margin-top:8px"><tr class="muted"><td>Group</td><td style="text-align:right">n</td><td style="text-align:right">Median log2</td><td style="text-align:right">Ratio</td><td style="text-align:right">IQR</td></tr>${curves.map(cv => {
    const v = sorted(cv.rows.map(i => res.fc[i]));
    return `<tr><td><span class="dot" style="background:${cv.color}"></span> ${esc(cv.key)}</td><td style="text-align:right">${fmtInt(v.length)}</td><td style="text-align:right"><b>${fmtNum(cv.med, 3)}</b></td><td style="text-align:right">${fmtNum(Math.pow(2, cv.med), 3)}</td><td style="text-align:right">${fmtNum(quantileSorted(v, 0.75) - quantileSorted(v, 0.25), 3)}</td></tr>`;
  }).join("")}</table>`;
}
/* ANOVA (or Kruskal-Wallis) across chosen conditions */
const ANOVA = { conds: null, test: "anova" };
function drawAnova(sec) {
  const host = sec.querySelector("#anova"), groups = groupConditions();
  const c = activeComparison(), ds = dataset(c ? c.dataset : S.active.dataset);
  if (!ds || groups.length < 3) { host.innerHTML = `<div class="empty">Needs three conditions or more with two samples or more each.</div>`; return; }
  if (!ANOVA.conds || ANOVA.conds.some(x => !groups.includes(x))) ANOVA.conds = groups.slice();
  const res = cached(`anova:${ds.id}:${ANOVA.conds}:${ANOVA.test}`, () => {
    const cols = ANOVA.conds.map(cn => columnsOf(ds, [cn])), { n, m } = ds, V = ds.log2;
    const p = new Float64Array(n).fill(NaN), stat = new Float64Array(n).fill(NaN);
    const ng = cols.length, cnt = new Int32Array(ng), mu = new Float64Array(ng), m2 = new Float64Array(ng);
    for (let i = 0; i < n; i++) {
      if (ANOVA.test === "kruskal") {
        const g = cols.map(cs => cs.map(j => V[i * m + j]).filter(isNum)).filter(x => x.length >= 2);
        if (g.length < 2) continue;
        const r = kruskal(g);
        p[i] = r.p; stat[i] = r.H;
        continue;
      }
      // one-way ANOVA from each condition's count, mean and sum of squares
      const base = i * m;
      cnt.fill(0); mu.fill(0); m2.fill(0);
      for (let g = 0; g < ng; g++) for (const j of cols[g]) { const x = V[base + j]; if (x === x) { const k = ++cnt[g], d = x - mu[g]; mu[g] += d / k; m2[g] += d * (x - mu[g]); } }
      let k = 0, total = 0, sumx = 0;
      for (let g = 0; g < ng; g++) if (cnt[g] >= 2) { k++; total += cnt[g]; sumx += cnt[g] * mu[g]; }
      if (k < 2 || total - k < 1) continue;
      const grand = sumx / total;
      let ssb = 0, ssw = 0;
      for (let g = 0; g < ng; g++) if (cnt[g] >= 2) { ssb += cnt[g] * (mu[g] - grand) ** 2; ssw += m2[g]; }
      const df1 = k - 1, df2 = total - k, F = (ssb / df1) / (ssw / df2);
      p[i] = ssw > 0 ? fUpper(F, df1, df2) : NaN; stat[i] = F;
    }
    return { p, q: bh(p), stat, cols };
  });
  const sig = Array.from({ length: ds.n }, (_, i) => i).filter(i => res.q[i] <= 0.05).sort((a, b) => res.p[a] - res.p[b]);
  host.innerHTML = `<div class="row" style="margin-bottom:8px"><div class="picker">${groups.map(g => `<span class="chip click${ANOVA.conds.includes(g) ? " on" : ""}" data-g="${esc(g)}"><i class="sw" style="background:${conditionColor(g)}"></i>${esc(g)}</span>`).join("")}</div>
    <select class="input sm" id="anovatest"><option value="anova"${ANOVA.test === "anova" ? " selected" : ""}>One-way ANOVA</option><option value="kruskal"${ANOVA.test === "kruskal" ? " selected" : ""}>Kruskal-Wallis</option></select></div>
    <p class="note" style="margin:0 0 8px">${fmtInt(sig.length)} of ${fmtInt(res.p.filter(isNum).length)} differ (Benjamini-Hochberg q ≤ 0.05) · ${esc(ds.label)}. The heat map shows the 40 strongest, as z-scores of each condition's mean.</p><div id="anovaheat"></div>`;
  host.querySelectorAll("[data-g]").forEach(ch => ch.onclick = () => { const g = ch.dataset.g; ANOVA.conds = ANOVA.conds.includes(g) ? ANOVA.conds.filter(x => x !== g) : [...ANOVA.conds, g]; if (ANOVA.conds.length >= 2) drawAnova(sec); });
  host.querySelector("#anovatest").onchange = ev => { ANOVA.test = ev.target.value; drawAnova(sec); };
  const top = sig.slice(0, 40);
  if (!top.length) return;
  const means = top.map(i => res.cols.map(cs => { const v = cs.map(j => ds.log2[i * ds.m + j]).filter(isNum); return v.length ? mean(v) : NaN; }));
  const z = means.map(r => { const v = r.filter(isNum), mu = mean(v), s = sd(v) || 1; return r.map(x => isNum(x) ? (x - mu) / s : NaN); });
  const dist = z.map(a => z.map(b => { let s2 = 0, k = 0; for (let t = 0; t < a.length; t++) if (isNum(a[t]) && isNum(b[t])) { s2 += (a[t] - b[t]) ** 2; k++; } return k ? Math.sqrt(s2 / k) : 2; }));
  const hc = hclust(dist), conds = ANOVA.conds.slice();
  const keys = hc.order.map(String);
  figure(host.querySelector("#anovaheat"), "anova-heat", (st, avail) => heatmapSpec(st, {
    rows: keys, cols: conds, order: hc.order, tree: hc.tree,
    value: (i, j) => z[hc.order[i]][j], color: v => divergingColor(v, 1.6),
    rowLabel: k => rowLabel(ds, top[+k]), colLabel: c2 => c2, colColor: c2 => conditionColor(c2),
    tip: cl => { const k = hc.order[cl.i]; return `<b>${esc(rowLabel(ds, top[k]))}</b><br>${esc(conds[cl.j])}: mean log2 ${fmtNum(means[k][cl.j], 2)} (z ${fmtNum(z[k][cl.j], 2)})<br><span class="m">q ${fmtP(res.q[top[k]])}</span>`; },
    click: cl => openFeature(ds, top[hc.order[cl.i]]),
    legend: [{ gradient: gradientOf(t => divergingColor(-1.6 + 3.2 * t, 1.6)), min: "−1.6", max: "+1.6", label: "z-score of the condition means" }],
    csv: () => hc.order.map(k => Object.fromEntries([["id", ds.ids[top[k]]], ["label", rowLabel(ds, top[k])], ["p", res.p[top[k]]], ["q", res.q[top[k]]], ...conds.map((cn, j) => ["mean_" + cn, means[k][j]])])),
  }, avail), HEAT_DEFAULTS);
}

/* ---------- PCA ---------- */
const PCA_DEFAULTS = { pcx: 1, pcy: 2, ellipses: true, colorBy: "condition", scale: false, names: false, pointSize: 5 };
function pcaResult(ds, scaleIt = false) {
  if (!ds) return { ok: false, message: "No quantities." };
  return cached(`pca:${ds.id}:${scaleIt}`, () => {
    const cols = usedColumns(ds);
    if (cols.length < 3) return { ok: false, message: "PCA needs three samples or more." };
    const V = ds.log2, { n, m } = ds;
    let rows = [];
    for (let i = 0; i < n; i++) { let ok = true; for (const j of cols) if (!isNum(V[i * m + j])) { ok = false; break; } if (ok) rows.push(i); }
    let note = `${fmtInt(rows.length)} complete rows`;
    if (rows.length < 30) {
      rows = [];
      for (let i = 0; i < n; i++) { let k = 0; for (const j of cols) if (isNum(V[i * m + j])) k++; if (k >= cols.length * 0.7) rows.push(i); }
      note = `${fmtInt(rows.length)} rows measured in 70% of samples or more, the gaps filled with the row's mean`;
    }
    if (rows.length < 3) return { ok: false, message: "Too few proteins measured in every sample." };
    // the most variable rows, at most 3000, keep the computation quick
    if (rows.length > 3000) {
      const rv = rowVariances(V, n, m, cols), v = rows.map(i => [i, rv[i]]).sort((a, b) => b[1] - a[1]);
      rows = v.slice(0, 3000).map(e => e[0]);
      note += ", the 3,000 most variable";
    }
    // samples x rows, read row by row (the values are stored that way)
    const X = cols.map(() => new Float64Array(rows.length)), nc = cols.length;
    for (let k = 0; k < rows.length; k++) {
      const base = rows[k] * m;
      let s = 0, c = 0;
      for (let a = 0; a < nc; a++) { const x = V[base + cols[a]]; X[a][k] = x; if (x === x) { s += x; c++; } }
      if (c < nc) for (let a = 0; a < nc; a++) if (X[a][k] !== X[a][k]) X[a][k] = s / c;
    }
    const r = pca(X, 5, scaleIt);
    if (!r) return { ok: false, message: "PCA could not be computed." };
    if (r.subset) note += `; the components fitted on ${fmtInt(r.subset)} samples chosen at random, all ${fmtInt(cols.length)} placed on them`;
    return { ok: true, ds, cols, rows, note, ...r };
  });
}
function ellipse(points, conf = 5.991) {
  if (points.length < 3) return null;
  const mx = mean(points.map(p => p[0])), my = mean(points.map(p => p[1]));
  let sxx = 0, syy = 0, sxy = 0;
  for (const [x, y] of points) { sxx += (x - mx) ** 2; syy += (y - my) ** 2; sxy += (x - mx) * (y - my); }
  const n = points.length - 1; sxx /= n; syy /= n; sxy /= n;
  const tr = sxx + syy, det = sxx * syy - sxy * sxy, l1 = tr / 2 + Math.sqrt(Math.max(0, tr * tr / 4 - det)), l2 = tr / 2 - Math.sqrt(Math.max(0, tr * tr / 4 - det));
  const angle = Math.abs(sxy) < 1e-12 ? (sxx >= syy ? 0 : Math.PI / 2) : Math.atan2(l1 - sxx, sxy);
  const a = Math.sqrt(Math.max(0, l1 * conf)), b = Math.sqrt(Math.max(0, l2 * conf)), out = [];
  for (let k = 0; k <= 64; k++) { const t = 2 * Math.PI * k / 64; out.push([mx + a * Math.cos(t) * Math.cos(angle) - b * Math.sin(t) * Math.sin(angle), my + a * Math.cos(t) * Math.sin(angle) + b * Math.sin(t) * Math.cos(angle)]); }
  return out;
}
function pcaSpec(st, p, opts = {}) {
  const ds = p.ds, X = Math.max(1, Math.min(5, st.pcx)) - 1, Y = Math.max(1, Math.min(5, st.pcy)) - 1;
  const pts = p.cols.map((j, k) => ({ j, k, s: ds.sampleIndex[j], x: p.scores[k][X], y: p.scores[k][Y] }));
  const times = pts.map(d => { const r = S.samples[d.s].runs.map(x => S.runs[x].time).filter(isNum); return r.length ? Math.min(...r) : NaN; });
  const tmin = Math.min(...times.filter(isNum)), tmax = Math.max(...times.filter(isNum));
  const batches = [...new Set(pts.map(d => sampleOf(d.s).batch))];
  const colorOf = (d, k) => st.colorBy === "time" && isNum(times[k]) ? sequentialColor(0.15 + 0.85 * (times[k] - tmin) / Math.max(1, tmax - tmin)) : st.colorBy === "batch" ? paletteColor(batches.indexOf(sampleOf(d.s).batch)) : conditionColor(sampleOf(d.s).condition);
  const ell = [];
  if (st.ellipses && st.colorBy === "condition") for (const c of S.design.conditions) {
    const e = ellipse(pts.filter(d => sampleOf(d.s).condition === c.name).map(d => [d.x, d.y]));
    if (e) ell.push({ type: "line", points: e, color: c.color, closed: true, fill: c.color, fillOpacity: 0.08, width: 0.7, opacity: 0.6 });
  }
  const allX = [...pts.map(d => d.x), ...ell.flatMap(e => e.points.map(q => q[0]))], allY = [...pts.map(d => d.y), ...ell.flatMap(e => e.points.map(q => q[1]))];
  const ex = p.explained;
  return {
    title: `PCA, ${ds.label}`,
    height: opts.height || 440,
    size: (avail, s2) => { const h = s2.height || opts.height || 440; return { width: Math.min(avail, Math.round(h * 1.9)), height: h }; },
    x: { type: "linear", domain: extent(allX, 0.06), label: `PC${X + 1} (${fmtNum(100 * ex[X], 1)}%)` },
    y: { type: "linear", domain: extent(allY, 0.06), label: `PC${Y + 1} (${fmtNum(100 * ex[Y], 1)}%)` },
    layers: [
      ...ell,
      { type: "points", data: pts, x: d => d.x, y: d => d.y, fill: d => colorOf(d, d.k), stroke: d => qcFlagsOfSample(d.s).some(f => f.kind !== "drift") ? cssVar("--bad") : null,
        tip: d => `<b>${esc(S.samples[d.s].name)}</b><br>${esc(sampleOf(d.s).condition)}${sampleOf(d.s).batch ? " · batch " + esc(sampleOf(d.s).batch) : ""}<br><span class="m">PC${X + 1} ${fmtNum(d.x, 2)}, PC${Y + 1} ${fmtNum(d.y, 2)}${isNum(times[d.k]) ? " · " + esc(fmtDate(times[d.k])) : ""}</span><br><span class="m">click to see it, or leave it out</span>`,
        click: d => openSample(d.s),
        labels: st.names ? { items: pts, text: d => S.samples[d.s].name.slice(-16) } : null },
    ],
    legend: st.colorBy === "batch" ? batches.map((b, i) => ({ key: b, label: b || "no batch", color: paletteColor(i) }))
      : st.colorBy === "time" ? [{ key: "early", label: "first run", color: sequentialColor(0.15) }, { key: "late", label: "last run", color: sequentialColor(1) }]
      : S.design.conditions.filter(c => pts.some(d => sampleOf(d.s).condition === c.name)).map(c => ({ key: c.name, label: c.name, color: c.color, condition: true })),
    extras: [
      { key: "pcx", label: "x axis", type: "select", options: ex.map((e, i) => [String(i + 1), `PC${i + 1} (${fmtNum(100 * e, 1)}%)`]) },
      { key: "pcy", label: "y axis", type: "select", options: ex.map((e, i) => [String(i + 1), `PC${i + 1} (${fmtNum(100 * e, 1)}%)`]) },
      { key: "colorBy", label: "Colour by", type: "select", options: [["condition", "Condition"], ["batch", "Batch"], ["time", "Acquisition time"]] },
      { key: "ellipses", label: "95% ellipses per condition", type: "check" },
      { key: "names", label: "Sample names", type: "check" },
      { key: "scale", label: "Scale each protein to unit variance", type: "check" },
    ],
    csv: () => pts.map(d => Object.fromEntries([["sample", S.samples[d.s].name], ["condition", sampleOf(d.s).condition], ...p.scores[d.k].map((v, i) => ["PC" + (i + 1), v])])),
  };
}
/* the sample drawer: its runs, and whether it counts */
function openSample(s) {
  detailOpened(() => openSample(s));
  const smp = S.samples[s], d = sampleOf(s), dr = $("detail");
  dr.innerHTML = `<div class="dhead"><h2>${esc(smp.name)}</h2><span class="spacer"></span><button class="btn sm icon ghost" data-a="close">${ICONS.close}</button></div>
    <p class="dsub">${esc(d.condition)}${d.bio_rep ? " · replicate " + esc(d.bio_rep) : ""}${d.batch ? " · batch " + esc(d.batch) : ""}${smp.plex ? " · " + esc(smp.plex) + " " + esc(smp.channel) : ""}</p>
    <div class="row" style="margin-bottom:12px"><button class="btn sm${d.include ? " danger" : ""}" data-a="toggle">${d.include ? "Leave this sample out" : "Use this sample"}</button><button class="btn sm" data-a="exp">Change its condition</button></div>
    ${qcFlagsOfSample(s).map(f => `<div class="flag"><span class="dot" style="background:${levelColor(f.level)}"></span><span>${esc(f.text)}</span></div>`).join("")}
    <h3 style="font-size:12px;color:var(--muted);text-transform:uppercase;letter-spacing:.7px">Runs</h3>
    ${smp.runs.map(r => `<div class="flag"><span class="mono">${esc(S.runs[r].file)}</span><span class="t">${esc(fmtDate(S.runs[r].time))} <button class="btn sm ghost" data-run="${r}">QC</button></span></div>`).join("")}`;
  dr.classList.add("on");
  dr.querySelector('[data-a="close"]').onclick = () => dr.classList.remove("on");
  dr.querySelector('[data-a="toggle"]').onclick = () => { d.include = !d.include; designChanged("include"); openSample(s); };
  dr.querySelector('[data-a="exp"]').onclick = () => { dr.classList.remove("on"); designFilter = smp.name; go("experiment", () => { invalidate("experiment"); const t = $("expdesign"); if (t) t.scrollIntoView({ behavior: "smooth" }); }); };
  dr.querySelectorAll("[data-run]").forEach(b => b.onclick = () => openRun(+b.dataset.run));
}

/* ---------- dataset picker ---------- */
/* MDS of the samples used (limma's plotMDS): the rows measured in all of them */
function mdsResult(ds) {
  return cached(`mds:${ds.id}`, () => {
    const cols = usedColumns(ds), { n, m } = ds, rows = [];
    for (let i = 0; i < n; i++) if (cols.every(j => isNum(ds.log2[i * m + j]))) rows.push(i);
    if (cols.length < 3) return { ok: false, message: "MDS needs three samples or more." };
    if (rows.length < 10) return { ok: false, message: "Too few rows measured in every sample used." };
    const X = cols.map(j => Float64Array.from(rows, i => ds.log2[i * m + j]));
    const r = mds(X, 500);
    return r ? { ok: true, cols, rows, ...r } : { ok: false, message: "No MDS for these samples." };
  });
}
function drawMds(sec, ds) {
  const host = sec.querySelector("#mds");
  if (!host || !ds) return;
  const r = mdsResult(ds);
  if (!r.ok) { host.innerHTML = `<div class="empty">${esc(r.message)}</div>`; return; }
  sec.querySelector("#mdssub").textContent = `${fmtInt(r.rows.length)} rows measured in all ${r.cols.length} samples used; distances from the ${r.top} largest log2 differences ${r.pairwise ? "of each pair" : "(the most variable rows)"}, as limma's plotMDS`;
  const pts = r.cols.map((j, k) => ({ s: ds.sampleIndex[j], x: r.x[k], y: r.y[k] }));
  figure(host, "mds", st => ({
    title: "Multidimensional scaling", height: 380,
    x: { type: "linear", domain: extent(pts.map(p => p.x), 0.12), label: `Leading log2 FC dim 1 (${fmtNum(100 * r.share[0], 0)}%)` },
    y: { type: "linear", domain: extent(pts.map(p => p.y), 0.12), label: `Leading log2 FC dim 2 (${fmtNum(100 * r.share[1], 0)}%)` },
    size: (avail, s2) => { const h = s2.height || 380; return { width: Math.min(avail, Math.round(h * 1.9)), height: h }; },
    layers: [{ type: "points", data: pts, x: p => p.x, y: p => p.y, fill: p => conditionColor(sampleOf(p.s).condition),
      tip: p => `<b>${esc(S.samples[p.s].name)}</b><br>${esc(sampleOf(p.s).condition)}<br><span class="m">dim 1 ${fmtNum(p.x, 2)}, dim 2 ${fmtNum(p.y, 2)}</span>`, click: p => openSample(p.s),
      labels: st.names ? { items: pts, text: p => S.samples[p.s].name.slice(-16) } : null }],
    legend: S.design.conditions.filter(c => pts.some(p => sampleOf(p.s).condition === c.name)).map(c => ({ key: c.name, label: c.name, color: c.color, condition: true })),
    extras: [{ key: "names", label: "Sample names", type: "check" }],
    csv: () => pts.map(p => ({ sample: S.samples[p.s].name, condition: sampleOf(p.s).condition, dim1: p.x, dim2: p.y })),
  }), { pointSize: 6, names: true });
}
function datasetPicker(id) {
  return `<select class="input" id="${id}" title="Which quantities">${S.datasets.map(d => `<option value="${d.id}"${d.id === S.active.dataset ? " selected" : ""}>${esc(d.label)} · ${fmtInt(d.n)}</option>`).join("")}</select>`;
}
function wirePicker(sec, id) {
  const s = sec.querySelector("#" + id);
  if (s) s.onchange = () => { S.active.dataset = s.value; save(); invalidate("multivariate", "distributions", "overview", "proteins"); };
}

/* ---------- Multivariate ---------- */
RENDER.multivariate = sec => {
  const ds = dataset(S.active.dataset);
  const st = figStyle("pca", PCA_DEFAULTS);
  const p = pcaResult(ds, !!st.scale);
  sec.innerHTML = `
    <div class="pagehead"><div><h1>Multivariate</h1><p>How the samples relate: principal components, correlations and clustering, on the samples used.</p></div><div class="right">${datasetPicker("mvds")}</div></div>
    <div class="grid g-3-2"><div class="card glass"><div class="head"><h2>Principal components</h2><span class="sub">${p.ok ? esc(p.note) + (st.scale ? ", scaled" : ", centred") : ""}</span></div><div id="pca"></div></div>
      <div class="card glass"><div class="head"><h2>What drives PC${st.pcx}</h2><span class="sub">the largest loadings</span></div><div id="loadings"></div><div id="scree"></div></div></div>
    <div class="card glass"><div class="head"><h2>Multidimensional scaling</h2><span class="sub" id="mdssub"></span></div><div id="mds"></div></div>
    <div class="card glass"><div class="head"><h2>Sample correlation</h2><span class="sub" id="corsub"></span><div class="right"><div class="seg" id="cormethod"><button data-m="pearson">Pearson</button><button data-m="spearman">Spearman</button></div><div class="seg" id="cororder"><button data-o="cluster">Clustered</button><button data-o="condition">By condition</button></div></div></div><div id="corr"></div></div>
    <div class="card glass"><div class="head"><h2>Clustered heat map</h2><span class="sub" id="hmsub"></span><div class="right"><select class="input sm" id="hmn" title="How many rows"><option value="25">25 rows</option><option value="50">50 rows</option><option value="100">100 rows</option><option value="200">200 rows</option><option value="500">500 rows</option></select><select class="input sm" id="hmwhich"><option value="var">most variable</option><option value="sig">changed in the comparison</option></select><select class="input sm" id="hmcols" title="Columns"><option value="auto">columns: automatic</option><option value="samples">each sample</option><option value="means">condition means</option></select></div></div><div id="heat"></div></div>`;
  wirePicker(sec, "mvds");
  drawMds(sec, ds);
  if (!p.ok) { sec.querySelector("#pca").innerHTML = `<div class="empty">${esc(p.message)}</div>`; }
  else {
    figure(sec.querySelector("#pca"), "pca", s2 => { const q = pcaResult(ds, !!s2.scale); return q.ok ? pcaSpec(s2, q) : null; }, PCA_DEFAULTS);
    const X = Math.max(1, Math.min(5, st.pcx)) - 1, load = p.loadings[X];
    const top = Array.from(load.keys()).sort((a, b) => Math.abs(load[b]) - Math.abs(load[a])).slice(0, 15);
    figure(sec.querySelector("#loadings"), "pca-loadings", s2 => ({
      height: 300,
      x: { type: "linear", domain: extent(top.map(k => load[k]), 0.1, true), label: `Loading on PC${X + 1}` },
      y: { type: "band", domain: top.map(String), padding: 0.25, labels: k => rowLabel(ds, p.rows[+k]).slice(0, 20) },
      layers: [{ type: "bars", data: top, x: k => String(k), y: k => load[k], fill: k => load[k] > 0 ? cssVar("--up") : cssVar("--down"), tip: k => `<b>${esc(rowLabel(ds, p.rows[k]))}</b><br>loading ${fmtNum(load[k], 3)}`, click: k => openFeature(ds, p.rows[k]) }],
      csv: () => top.map(k => ({ id: ds.ids[p.rows[k]], label: rowLabel(ds, p.rows[k]), loading: load[k] })),
    }));
    figure(sec.querySelector("#scree"), "pca-scree", s2 => ({
      height: 170,
      x: { type: "band", domain: p.explained.map((_, i) => "PC" + (i + 1)), padding: 0.35 },
      y: { type: "linear", domain: [0, Math.max(...p.explained) * 110], label: "% variance" },
      layers: [{ type: "bars", data: p.explained.map((e, i) => ["PC" + (i + 1), 100 * e]), x: d => d[0], y: d => d[1], fill: () => cssVar("--accent-2"), tip: d => `<b>${d[0]}</b>: ${fmtNum(d[1], 1)}% of the variance` }],
    }));
  }
  drawCorrelation(sec, ds);
  drawHeatmap(sec, ds);
};
const CORR = { method: "pearson", order: "cluster" };
function drawCorrelation(sec, ds) {
  sec.querySelectorAll("#cormethod button").forEach(b => { b.classList.toggle("on", b.dataset.m === CORR.method); b.onclick = () => { CORR.method = b.dataset.m; drawCorrelation(sec, ds); }; });
  sec.querySelectorAll("#cororder button").forEach(b => { b.classList.toggle("on", b.dataset.o === CORR.order); b.onclick = () => { CORR.order = b.dataset.o; drawCorrelation(sec, ds); }; });
  const host = sec.querySelector("#corr");
  if (!ds) { host.innerHTML = ""; return; }
  const cols = usedColumns(ds);
  if (cols.length < 2) { host.innerHTML = `<div class="empty">Needs two samples or more.</div>`; return; }
  if (cols.length > 600) { host.innerHTML = `<div class="empty">${fmtInt(cols.length)} samples: too many for a sample-by-sample matrix here. Use the PCA, or leave samples out.</div>`; return; }
  const r = cached(`corr:${ds.id}:${CORR.method}`, () => {
    const { n, m } = ds, V = ds.log2;
    // the 2,000 most variable rows keep it quick
    let rows = Array.from({ length: n }, (_, i) => i).filter(i => cols.filter(j => isNum(V[i * m + j])).length >= 2);
    if (rows.length > 2000) rows = rows.map(i => [i, variance(cols.map(j => V[i * m + j]).filter(isNum))]).sort((a, b) => b[1] - a[1]).slice(0, 2000).map(e => e[0]);
    const k = cols.length, M = Array.from({ length: k }, () => new Float64Array(k));
    for (let a = 0; a < k; a++) for (let b = a; b < k; b++) {
      if (a === b) { M[a][b] = 1; continue; }
      const x = [], y = [];
      for (const i of rows) { const u = V[i * m + cols[a]], v = V[i * m + cols[b]]; if (isNum(u) && isNum(v)) { x.push(u); y.push(v); } }
      const c = CORR.method === "spearman" ? spearman(x, y) : pearson(x, y);
      M[a][b] = M[b][a] = c.r;
    }
    const order = hclust(M.map(row => Array.from(row, v => 1 - (isNum(v) ? v : 0)))).order;
    return { M, order, rows: rows.length };
  });
  const order = CORR.order === "cluster" ? r.order : cols.map((_, k) => k).sort((a, b) => S.design.conditions.findIndex(c => c.name === sampleOf(ds.sampleIndex[cols[a]]).condition) - S.design.conditions.findIndex(c => c.name === sampleOf(ds.sampleIndex[cols[b]]).condition) || a - b);
  const vals = []; r.M.forEach((row, a) => row.forEach((v, b) => { if (a !== b && isNum(v)) vals.push(v); }));
  const lo = Math.min(...vals), name = k => colSample(ds, cols[k]).name;
  sec.querySelector("#corsub").textContent = `${CORR.method === "pearson" ? "Pearson's r" : "Spearman's ρ"} of log2 values over ${fmtInt(r.rows)} rows; colour from ${fmtNum(lo, 3)} to 1`;
  const keys = order.map(k => String(k));
  const condOf = k => sampleOf(ds.sampleIndex[cols[+k]]).condition;
  figure(host, "corr", (st, avail) => heatmapSpec(st, {
    rows: keys, cols: keys, square: true,
    value: (i, j) => r.M[order[i]][order[j]], color: v => sequentialColor((v - lo) / Math.max(1e-9, 1 - lo)),
    rowLabel: k => name(+k), colLabel: k => name(+k), colColor: k => conditionColor(condOf(k)),
    tip: c => `<b>${esc(name(order[c.i]))}</b> · ${esc(name(order[c.j]))}<br>${CORR.method === "pearson" ? "r" : "ρ"} = <b>${fmtNum(r.M[order[c.i]][order[c.j]], 4)}</b><br><span class="m">${esc(condOf(order[c.i]))} · ${esc(condOf(order[c.j]))}</span>`,
    click: c => openSample(ds.sampleIndex[cols[order[c.i]]]),
    legend: [{ gradient: gradientOf(sequentialColor), min: fmtNum(lo, 2), max: "1", label: CORR.method === "pearson" ? "Pearson's r" : "Spearman's ρ" },
      ...S.design.conditions.filter(c => cols.some(j => sampleOf(ds.sampleIndex[j]).condition === c.name)).map(c => ({ key: c.name, label: c.name, color: c.color, condition: true }))],
    annotate: ctx => keys.map(k => `<rect x="${(ctx.m.l - 6).toFixed(1)}" y="${ctx.sy(k).toFixed(1)}" width="4" height="${(ctx.sy.bandwidth + 0.3).toFixed(1)}" fill="${conditionColor(condOf(k))}"/>`).join(""),
    csv: () => order.map(a => Object.fromEntries([["sample", name(a)], ...order.map(b => [name(b), r.M[a][b]])])),
  }, avail), { ...HEAT_DEFAULTS, dendrogram: false });
}
const HEAT = { n: 50, which: "var", cols: "auto" };
function drawHeatmap(sec, ds) {
  const host = sec.querySelector("#heat"), selN = sec.querySelector("#hmn"), selW = sec.querySelector("#hmwhich");
  selN.value = String(HEAT.n); selW.value = HEAT.which;
  selN.onchange = () => { HEAT.n = +selN.value; drawHeatmap(sec, ds); };
  selW.onchange = () => { HEAT.which = selW.value; drawHeatmap(sec, ds); };
  if (!ds) return;
  const cols = usedColumns(ds), { m } = ds, V = ds.log2;
  if (cols.length < 2) { host.innerHTML = `<div class="empty">Needs two samples or more.</div>`; return; }
  let rows;
  const c = activeComparison(), res = c && c.dataset === ds.id ? compareResult(c) : null;
  if (HEAT.which === "sig" && res && res.ok) rows = Array.from({ length: ds.n }, (_, i) => i).filter(i => res.call[i]).sort((a, b) => res.p[a] - res.p[b]).slice(0, HEAT.n);
  else rows = cached(`var:${ds.id}`, () => { const rv = rowVariances(V, ds.n, m, cols, Math.ceil(cols.length * 0.7)); return Array.from(rv, (v, i) => [i, v]).filter(e => e[1] > 0).sort((a, b) => b[1] - a[1]).map(e => e[0]); }).slice(0, HEAT.n);
  if (rows.length < 2) { host.innerHTML = `<div class="empty">Too few rows${HEAT.which === "sig" ? " changed in the comparison" : ""}.</div>`; return; }
  // columns: each sample, or each condition's mean when there are many samples
  const condOrder = c2 => S.design.conditions.findIndex(cd => cd.name === c2);
  const byMeans = HEAT.cols === "means" || (HEAT.cols === "auto" && cols.length > 300);
  const groups = [...new Set(cols.map(j => sampleOf(ds.sampleIndex[j]).condition))].sort((a, b) => condOrder(a) - condOrder(b));
  const colsShown = byMeans ? groups.map(g => ({ key: g, label: g, cond: g, js: cols.filter(j => sampleOf(ds.sampleIndex[j]).condition === g) }))
    : cols.slice().sort((a, b) => condOrder(sampleOf(ds.sampleIndex[a]).condition) - condOrder(sampleOf(ds.sampleIndex[b]).condition) || a - b).map(j => ({ key: String(j), label: colSample(ds, j).name, cond: sampleOf(ds.sampleIndex[j]).condition, js: [j] }));
  const valueOf = (i, col2) => { if (col2.js.length === 1) return V[i * m + col2.js[0]]; const v = col2.js.map(j => V[i * m + j]).filter(isNum); return v.length ? mean(v) : NaN; };
  const z = rows.map(i => { const x = colsShown.map(c2 => valueOf(i, c2)), v = x.filter(isNum), mu = mean(v), s2 = sd(v) || 1; return x.map(y => isNum(y) ? (y - mu) / s2 : NaN); });
  const D = z.map(a => z.map(b => { let s2 = 0, k = 0; for (let t = 0; t < a.length; t++) if (isNum(a[t]) && isNum(b[t])) { s2 += (a[t] - b[t]) ** 2; k++; } return k ? Math.sqrt(s2 / k) : 2; }));
  const hc = hclust(D), rk = hc.order.map(String), ck = colsShown.map(c2 => c2.key);
  sec.querySelector("#hmsub").textContent = `${rows.length} rows, z-scored per row and clustered; ${byMeans ? "each condition's mean" : "samples by condition"} · ${HEAT.which === "sig" && res && res.ok ? comparisonName(c) : "the most variable in the samples used"}`;
  const colsSel = sec.querySelector("#hmcols");
  if (colsSel) { colsSel.value = HEAT.cols; colsSel.onchange = () => { HEAT.cols = colsSel.value; drawHeatmap(sec, ds); }; }
  figure(host, "heatmap", (st, avail) => heatmapSpec(st, {
    rows: rk, cols: ck, order: hc.order, tree: hc.tree,
    value: (i, j) => z[hc.order[i]][j], color: v => divergingColor(v, 2.5),
    rowLabel: k => rowLabel(ds, rows[+k]), colLabel: k => colsShown[ck.indexOf(k)].label, colColor: k => conditionColor(colsShown[ck.indexOf(k)].cond),
    tip: cl => { const ri = rows[hc.order[cl.i]], c2 = colsShown[cl.j]; return `<b>${esc(rowLabel(ds, ri))}</b><br>${esc(c2.label)}${byMeans ? ` (mean of ${c2.js.length})` : " · " + esc(c2.cond)}<br>log2 ${fmtNum(valueOf(ri, c2), 2)} · z ${fmtNum(z[hc.order[cl.i]][cl.j], 2)}`; },
    click: cl => openFeature(ds, rows[hc.order[cl.i]]),
    legend: [{ gradient: gradientOf(t => divergingColor(-2.5 + 5 * t, 2.5)), min: "−2.5", max: "+2.5", label: "z-score per row" },
      ...S.design.conditions.filter(cd => colsShown.some(c2 => c2.cond === cd.name)).map(cd => ({ key: cd.name, label: cd.name, color: cd.color, condition: true }))],
    csv: () => hc.order.map(r => Object.fromEntries([["id", ds.ids[rows[r]]], ["label", rowLabel(ds, rows[r])], ...colsShown.map((c2, k) => [c2.label, z[r][k]])])),
  }, avail), HEAT_DEFAULTS);
}

/* ---------- Distributions ---------- */
const DIST = { violin: true };
RENDER.distributions = sec => {
  const ds = dataset(S.active.dataset);
  sec.innerHTML = `
    <div class="pagehead"><div><h1>Distributions</h1><p>The quantities' spread per sample and condition, their reproducibility (CV) and completeness, and what each condition detects.</p></div><div class="right">${datasetPicker("dsds")}</div></div>
    <div class="card glass"><div class="head"><h2>Per sample</h2><span class="sub">log2 values, samples used, in condition order</span><div class="right"><div class="seg" id="distkind"><button data-v="1">Violin</button><button data-v="0">Box</button></div></div></div><div id="dist"></div></div>
    <div class="grid g2"><div class="card glass"><div class="head"><h2>Coefficient of variation</h2><span class="sub">per condition, on linear values, rows measured in two samples or more</span></div><div id="cv"></div></div>
      <div class="card glass"><div class="head"><h2>Completeness</h2><span class="sub">rows measured per sample</span></div><div id="missing"></div></div></div>
    <div class="card glass"><div class="head"><h2>Overlap between conditions</h2><span class="sub">a row counts for a condition when measured in half its samples or more</span></div><div id="overlap"></div></div>`;
  wirePicker(sec, "dsds");
  if (!ds) return;
  sec.querySelectorAll("#distkind button").forEach(b => { b.classList.toggle("on", (b.dataset.v === "1") === DIST.violin); b.onclick = () => { DIST.violin = b.dataset.v === "1"; RENDER.distributions(sec); }; });
  const cols = usedColumns(ds).sort((a, b) => S.design.conditions.findIndex(c => c.name === sampleOf(ds.sampleIndex[a]).condition) - S.design.conditions.findIndex(c => c.name === sampleOf(ds.sampleIndex[b]).condition) || a - b);
  const { n, m } = ds, V = ds.log2;
  // each sample's values (sorted when each is drawn; thousands get quartiles by selection)
  const big = cols.length > 150, got = columnValues(V, n, m, cols);
  const per = cols.map((j, a) => ({ key: colSample(ds, j).name, values: big ? got[a] : got[a].sort(), color: conditionColor(sampleOf(ds.sampleIndex[j]).condition), j }));
  const all = [];
  for (const p of per) { let lo = Infinity, hi = -Infinity; for (const x of p.values) { if (x < lo) lo = x; if (x > hi) hi = x; } if (p.values.length) all.push(lo, hi); }
  if (big) {
    // many samples: each condition's values pooled, and each sample's median and quartiles in order
    const conds = S.design.conditions.filter(c => per.some(p => sampleOf(ds.sampleIndex[p.j]).condition === c.name));
    const pooled = conds.map(c => { const v = []; for (const p of per) if (sampleOf(ds.sampleIndex[p.j]).condition === c.name) for (let k = 0; k < p.values.length; k += Math.max(1, Math.round(per.length / 40))) v.push(p.values[k]); return { key: c.name, values: sorted(v), color: c.color }; });
    const meds = per.map((p, k) => { const [q1, q2, q3] = quantilesInPlace(p.values, [0.25, 0.5, 0.75]); return { k, p, q1, q2, q3 }; });
    sec.querySelector("#dist").innerHTML = `<div class="grid g-1-2"><div id="distc"></div><div id="dists"></div></div>`;
    figure(sec.querySelector("#distc"), "dist-cond", st => ({
      height: 340, size: (avail, s2) => ({ width: bandWidth(pooled.length, avail, 56), height: s2.height || 340 }),
      x: { type: "band", domain: pooled.map(g => g.key), padding: 0.3 }, y: { type: "linear", domain: extent(all, 0.04), label: "log2 value" },
      layers: [{ type: "box", data: pooled, violin: true, tip: g => `<b>${esc(g.key)}</b><br>median ${fmtNum(quantileSorted(g.values, 0.5), 2)}` }],
      legend: conds.map(c => ({ key: c.name, label: c.name, color: c.color, condition: true })),
    }));
    figure(sec.querySelector("#dists"), "dist-medians", st => ({
      height: 340, x: { type: "linear", domain: [0, per.length], label: `${fmtInt(per.length)} samples, in condition order` }, y: { type: "linear", domain: extent(meds.flatMap(d => [d.q1, d.q3]), 0.1), label: "log2 median and quartiles" },
      layers: [
        { type: "points", data: meds, x: d => d.k, y: d => d.q1, fill: () => cssVar("--faint"), r: () => 0.45, hover: false },
        { type: "points", data: meds, x: d => d.k, y: d => d.q3, fill: () => cssVar("--faint"), r: () => 0.45, hover: false },
        { type: "points", data: meds, x: d => d.k, y: d => d.q2, fill: d => d.p.color, r: () => 0.8, tip: d => `<b>${esc(d.p.key)}</b> · ${esc(sampleOf(ds.sampleIndex[d.p.j]).condition)}<br>median ${fmtNum(d.q2, 2)} · quartiles ${fmtNum(d.q1, 2)} to ${fmtNum(d.q3, 2)}`, click: d => openSample(ds.sampleIndex[d.p.j]) },
      ],
      csv: () => meds.map(d => ({ sample: d.p.key, condition: sampleOf(ds.sampleIndex[d.p.j]).condition, q1: d.q1, median: d.q2, q3: d.q3 })),
    }));
  } else figure(sec.querySelector("#dist"), "dist", st => ({
    height: 380,
    size: (avail, s2) => ({ width: bandWidth(per.length, avail, DIST.violin ? 30 : 20), height: s2.height || 380 }),
    x: { type: "band", domain: per.map(p => p.key), padding: 0.15, labels: k => k, labelChars: 30 },
    y: { type: "linear", domain: extent(all, 0.04), label: ds.scale === "log2ratio" ? "log2 ratio" : "log2 value" },
    layers: [{ type: "box", data: per, violin: DIST.violin && per.length <= 150, tip: p => `<b>${esc(p.key)}</b> · ${esc(sampleOf(ds.sampleIndex[p.j]).condition)}<br>median ${fmtNum(quantileSorted(p.values, 0.5), 2)} · IQR ${fmtNum(quantileSorted(p.values, 0.75) - quantileSorted(p.values, 0.25), 2)}<br><span class="m">${fmtInt(p.values.length)} values</span>`, click: p => openSample(ds.sampleIndex[p.j]) }],
    legend: S.design.conditions.filter(c => per.some(p => sampleOf(ds.sampleIndex[p.j]).condition === c.name)).map(c => ({ key: c.name, label: c.name, color: c.color, condition: true })),
    csv: () => per.map(p => ({ sample: p.key, condition: sampleOf(ds.sampleIndex[p.j]).condition, n: p.values.length, q1: quantileSorted(p.values, 0.25), median: quantileSorted(p.values, 0.5), q3: quantileSorted(p.values, 0.75) })),
  }));
  // CV per condition
  const groups = groupConditions();
  const cvs = groups.map(g => {
    const cs = columnsOf(ds, [g]), out = [];
    for (let i = 0; i < n; i++) {
      // the mean and SD of the linear values (Welford's running sums)
      const base = i * m;
      let k = 0, mu = 0, m2 = 0;
      for (const j of cs) { const x = V[base + j]; if (x === x) { const l = 2 ** x, d = l - mu; k++; mu += d / k; m2 += d * (l - mu); } }
      if (k >= 2 && mu > 0) out.push(100 * Math.sqrt(m2 / (k - 1)) / mu);
    }
    return { key: g, values: sorted(out.filter(x => x < 400)), color: conditionColor(g) };
  }).filter(g => g.values.length >= 5);
  if (cvs.length) figure(sec.querySelector("#cv"), "cv", st => ({
    height: 320,
    size: (avail, s2) => ({ width: bandWidth(cvs.length, avail, 56), height: s2.height || 320 }),
    x: { type: "band", domain: cvs.map(g => g.key), padding: 0.3 },
    y: { type: "linear", domain: [0, Math.min(150, quantileSorted(sorted(cvs.flatMap(g => Array.from(g.values))), 0.99) * 1.1)], label: "CV (%)" },
    layers: [{ type: "box", data: cvs, violin: true, tip: g => `<b>${esc(g.key)}</b><br>median CV <b>${fmtNum(quantileSorted(g.values, 0.5), 1)}%</b><br><span class="m">${fmtInt(g.values.length)} rows · ${fmtNum(100 * g.values.filter(v => v <= 20).length / g.values.length, 0)}% below 20%</span>` }],
    legend: cvs.map(g => ({ key: g.key, label: `${g.key}: median ${fmtNum(quantileSorted(g.values, 0.5), 1)}%`, color: g.color, condition: true })),
    csv: () => cvs.map(g => ({ condition: g.key, rows: g.values.length, median_cv: quantileSorted(g.values, 0.5), below_20pct: g.values.filter(v => v <= 20).length })),
  }));
  else sec.querySelector("#cv").innerHTML = `<div class="empty">Needs conditions with two samples or more.</div>`;
  // completeness
  const counts = per.map(p => ({ key: p.key, n: p.values.length, color: p.color, j: p.j }));
  figure(sec.querySelector("#missing"), "missing", st => ({
    height: 320,
    size: (avail, s2) => ({ width: bandWidth(counts.length, avail, 16), height: s2.height || 320 }),
    x: { type: "band", domain: counts.map(c => c.key), padding: 0.25, labels: k => k, labelChars: 30, hide: counts.length > 800 },
    note: counts.length > 800 ? `${fmtInt(counts.length)} samples: hover for their names.` : "",
    y: { type: "linear", domain: [0, n * 1.05], label: "Rows measured" },
    layers: [{ type: "hline", value: n, color: cssVar("--axis"), dash: "4 4" }, { type: "bars", data: counts, x: c => c.key, y: c => c.n, fill: c => c.color, tip: c => `<b>${esc(c.key)}</b><br>${fmtInt(c.n)} of ${fmtInt(n)} (${fmtNum(100 * c.n / n, 1)}%)`, click: c => openSample(ds.sampleIndex[c.j]) }],
    csv: () => counts.map(c => ({ sample: c.key, measured: c.n, of: n })),
  }));
  drawOverlap(sec.querySelector("#overlap"), ds, groups);
};
/* Venn diagrams for two or three conditions, an UpSet plot beyond */
function drawOverlap(host, ds, groups) {
  if (groups.length < 2) { host.innerHTML = `<div class="empty">Needs two conditions with two samples or more.</div>`; return; }
  const { n, m } = ds, V = ds.log2;
  const sets = groups.slice(0, 8).map(g => { const cs = columnsOf(ds, [g]), s = new Set(); for (let i = 0; i < n; i++) { let k = 0; for (const j of cs) if (isNum(V[i * m + j])) k++; if (k >= cs.length / 2) s.add(i); } return { name: g, set: s, color: conditionColor(g) }; });
  const combos = new Map();
  for (let i = 0; i < n; i++) { const key = sets.map((s, k) => s.set.has(i) ? 1 : 0).join(""); if (key.includes("1")) combos.set(key, (combos.get(key) || 0) + 1); }
  if (sets.length <= 3) {
    const W = 560, H = 330, r = 110, cx = [W / 2 - 70, W / 2 + 70, W / 2], cy = [H / 2 - 30, H / 2 - 30, H / 2 + 75];
    const pos = sets.length === 2 ? [[W / 2 - 60, H / 2], [W / 2 + 60, H / 2]] : sets.map((_, k) => [cx[k], cy[k]]);
    const count = key => combos.get(key) || 0;
    const regions = sets.length === 2 ? [["10", pos[0][0] - 70, pos[0][1]], ["01", pos[1][0] + 70, pos[1][1]], ["11", W / 2, H / 2]]
      : [["100", cx[0] - 60, cy[0] - 25], ["010", cx[1] + 60, cy[1] - 25], ["001", cx[2], cy[2] + 60], ["110", W / 2, cy[0] - 50], ["101", cx[0] - 25, cy[2] - 10], ["011", cx[1] + 25, cy[2] - 10], ["111", W / 2, H / 2 + 5]];
    host.innerHTML = `<svg viewBox="0 0 ${W} ${H}" style="width:100%;max-width:620px;display:block;margin:auto" font-family="${esc(cssVar("--font"))}">
      ${sets.map((s, k) => `<circle cx="${pos[k][0]}" cy="${pos[k][1]}" r="${r}" fill="${s.color}" fill-opacity="0.18" stroke="${s.color}" stroke-width="1.5"/>`).join("")}
      ${regions.map(([key, x, y]) => `<text x="${x}" y="${y}" text-anchor="middle" font-size="15" font-weight="650" fill="${cssVar("--text")}">${fmtInt(count(key))}</text>`).join("")}
      ${sets.map((s, k) => `<text x="${pos[k][0] + (sets.length === 2 ? (k ? 1 : -1) * 70 : k === 2 ? 0 : (k ? 1 : -1) * 70)}" y="${sets.length === 3 && k === 2 ? pos[k][1] + r + 18 : pos[k][1] - r - 8}" text-anchor="middle" font-size="13" fill="${s.color}" font-weight="600">${esc(s.name)} (${fmtInt(s.set.size)})</text>`).join("")}</svg>`;
    return;
  }
  const top = [...combos.entries()].sort((a, b) => b[1] - a[1]).slice(0, 20);
  const W = Math.max(520, host.clientWidth || 800), left = 150, bw = (W - left - 20) / top.length, barH = 180, dotTop = barH + 40, rowH = 20, H = dotTop + sets.length * rowH + 10;
  const max = Math.max(...top.map(t => t[1]));
  host.innerHTML = `<svg viewBox="0 0 ${W} ${H}" style="width:100%;display:block" font-family="${esc(cssVar("--font"))}" font-size="11">
    ${top.map(([key, c], k) => { const x = left + k * bw + bw * 0.2, h = c / max * (barH - 20); return `<rect x="${x.toFixed(1)}" y="${(barH - h).toFixed(1)}" width="${(bw * 0.6).toFixed(1)}" height="${h.toFixed(1)}" fill="${cssVar("--accent")}" rx="2"><title>${fmtInt(c)}: ${sets.filter((s, i) => key[i] === "1").map(s => s.name).join(" + ")} only</title></rect><text x="${(x + bw * 0.3).toFixed(1)}" y="${(barH - h - 4).toFixed(1)}" text-anchor="middle" fill="${cssVar("--muted")}">${fmtInt(c)}</text>`; }).join("")}
    ${sets.map((s, i) => `<text x="${left - 10}" y="${dotTop + i * rowH + 4}" text-anchor="end" fill="${s.color}" font-weight="600">${esc(s.name)} (${fmtInt(s.set.size)})</text>`).join("")}
    ${top.map(([key], k) => { const x = left + k * bw + bw * 0.5, on = sets.map((_, i) => key[i] === "1"); const ys = on.map((o, i) => o ? dotTop + i * rowH : null).filter(v => v != null);
      return (ys.length > 1 ? `<line x1="${x}" x2="${x}" y1="${Math.min(...ys)}" y2="${Math.max(...ys)}" stroke="${cssVar("--text")}" stroke-width="2"/>` : "") + on.map((o, i) => `<circle cx="${x.toFixed(1)}" cy="${dotTop + i * rowH}" r="5" fill="${o ? cssVar("--text") : cssVar("--input")}" stroke="${cssVar("--border")}"/>`).join(""); }).join("")}</svg>`;
}

/* ---------- one protein, peptide, crosslink or quantified row ---------- */
function openFeature(ds, row) {
  if (ds.level === "protein") return openProtein(ds.protein[row], null, ds, row);
  detailOpened(() => openFeature(ds, row));
  const dr = $("detail");
  dr.innerHTML = `<div class="dhead"><h2>${esc(rowLabel(ds, row))}</h2><span class="spacer"></span><button class="btn sm icon ghost" data-a="close">${ICONS.close}</button></div>
    <p class="dsub">${esc(ds.label)}${ds.protein[row] ? " · " + esc(geneOf(ds.protein[row])) + " " + esc(accession(ds.protein[row])) : ""}</p><div id="fvals"></div><div id="fcmp"></div><div id="fev"></div>`;
  dr.classList.add("on");
  dr.querySelector('[data-a="close"]').onclick = () => dr.classList.remove("on");
  featureValues(dr.querySelector("#fvals"), ds, row);
  featureComparisons(dr.querySelector("#fcmp"), ds, row);
  featureEvidence(dr.querySelector("#fev"), ds, row);
}
/* each sample's value of a row, by condition */
function featureValues(host, ds, row) {
  const pts = [];
  for (let j = 0; j < ds.m; j++) { const s = ds.sampleIndex[j], v = ds.log2[row * ds.m + j]; if (s >= 0 && isNum(v)) pts.push({ j, s, v, c: sampleOf(s).condition }); }
  const missing = ds.m - pts.length;
  if (!pts.length) { host.innerHTML = `<div class="empty">Not quantified.</div>`; return; }
  const conds = S.design.conditions.map(c => c.name).filter(c => pts.some(p => p.c === c));
  const boxes = conds.map(c => ({ key: c, values: sorted(pts.filter(p => p.c === c && included(p.s)).map(p => p.v)), color: conditionColor(c) }));
  const rand = mulberry32(row + 1), jit = new Map(pts.map(p => [p.j, (rand() - 0.5) * 0.5]));
  figure(host, "feature-values", st => ({
    title: "Each sample", height: 280,
    size: (avail, s2) => ({ width: bandWidth(conds.length, avail, 48), height: s2.height || 280 }),
    x: { type: "band", domain: conds, padding: 0.35, labelChars: 24 },
    y: { type: "linear", domain: extent(pts.map(p => p.v), 0.12), label: ds.scale === "log2ratio" ? "log2 ratio" : "log2 value" },
    layers: [{ type: "box", data: boxes },
      { type: "points", data: pts, x: p => p.c, y: p => p.v, jitter: p => jit.get(p.j), fill: p => included(p.s) ? conditionColor(p.c) : cssVar("--faint"), r: () => 1.3, opacity: p => included(p.s) ? 1 : 0.6,
        tip: p => `<b>${esc(S.samples[p.s].name)}</b><br>${esc(p.c)}${included(p.s) ? "" : " · left out"}<br>log2 ${fmtNum(p.v, 3)}${ds.scale === "intensity" ? " · " + fmtSig(Math.pow(2, p.v), 4) : ""}`, click: p => openSample(p.s) }],
    csv: () => pts.map(p => ({ sample: S.samples[p.s].name, condition: p.c, used: included(p.s), log2: p.v })),
  }), { pointSize: 4 });
  if (missing) host.insertAdjacentHTML("beforeend", `<p class="note">${missing} sample${missing === 1 ? "" : "s"} without a value.</p>`);
}
function featureComparisons(host, ds, row) {
  const list = S.comparisons.filter(c => c.dataset === ds.id).map(c => [c, compareResult(c)]).filter(([, r]) => r.ok);
  if (!list.length) { host.innerHTML = ""; return; }
  host.innerHTML = `<h3 style="font-size:12px;color:var(--muted);text-transform:uppercase;letter-spacing:.7px;margin-top:14px">Comparisons</h3>
    <table style="width:100%;font-size:12.5px;border-collapse:collapse"><tr class="muted"><td>Comparison</td><td style="text-align:right">log2 FC</td><td style="text-align:right">p</td><td style="text-align:right">q</td><td></td></tr>
    ${list.map(([c, r]) => `<tr><td>${esc(comparisonName(c))}</td><td style="text-align:right"><b>${fmtNum(r.fc[row], 2)}</b></td><td style="text-align:right">${fmtP(r.p[row])}</td><td style="text-align:right">${fmtP(r.q[row])}</td><td style="text-align:right">${callPill(r.call[row])}</td></tr>`).join("")}</table>`;
}
/* a protein group's weight, isoelectric point and theoretical peptides (of
   its first protein), as facts */
function proteinFacts(T, row, fact) {
  if (!T || row == null) return "";
  const v = name => { const c = col(T, name); return c && isNum(c[row]) ? c[row] : null; };
  const mw = v("mw"), pI = v("pi"), theo = v("theoretical_peptides");
  return (mw != null ? fact("MW", fmtNum(mw, 1) + " kDa") : "") + (pI != null ? fact("pI", fmtNum(pI, 2)) : "") + (theo != null ? fact("Theoretical peptides", fmtInt(theo)) : "");
}
function openProtein(id, tableRow, ds, row) {
  detailOpened(() => openProtein(id, tableRow, ds, row));
  const dr = $("detail"), inf = info(id), T = S.data.proteins;
  ds = ds || proteinDataset();
  if (ds && row == null) { row = ds.protein.indexOf(id); if (row < 0) row = ds.ids.indexOf(id); }
  if (tableRow == null && T) { const prot = col(T, "protein"); tableRow = prot.indexOf(id); if (tableRow < 0) tableRow = null; }
  const P = S.data.peptides;
  let peps = [];
  if (P) { const g = col(P, "group"), pr = col(P, "protein"); const group = T && tableRow != null ? col(T, "group")[tableRow] : null; for (let k = 0; k < g.length; k++) if (pr[k] === id || (group && g[k].split(";").includes(group))) peps.push(k); }
  const pepCol = n => P ? col(P, n) : null;
  const fact = (k, v) => v != null && v !== "" ? `<div class="fact"><div class="k">${esc(k)}</div><div class="v">${v}</div></div>` : "";
  const acc = accession(id);
  dr.innerHTML = `<div class="dhead"><h2>${esc(inf.gene || entryName(id))} <span class="muted" style="font-weight:500">${esc(acc)}</span></h2><span class="spacer"></span><button class="btn sm icon ghost" data-a="close">${ICONS.close}</button></div>
    <p class="dsub">${esc(inf.description)}${inf.organism ? " · " + esc(inf.organism) : ""}${/^[A-Z0-9]{6,10}$/.test(acc) ? ` · <a href="https://www.uniprot.org/uniprotkb/${esc(acc)}" target="_blank" rel="noopener">UniProt</a>` : ""}</p>
    <div class="facts" style="margin-bottom:12px">${T && tableRow != null ? fact("q-value", fmtP(col(T, "q")[tableRow])) + fact("Peptides", fmtInt(col(T, "peptides")[tableRow])) + fact("PSMs", fmtInt(col(T, "psms")[tableRow])) + (col(T, "coverage") ? fact("Coverage", fmtNum(col(T, "coverage")[tableRow], 1) + "%") : "") + (col(T, "members")[tableRow] > 1 ? fact("Group", esc(col(T, "group")[tableRow].split("/").map(accession).join(", "))) : "") : ""}${inf.length ? fact("Length", fmtInt(inf.length) + " aa") : ""}${proteinFacts(T, tableRow, fact)}</div>
    ${inf.length && peps.length && pepCol("start") ? `<div class="covbar" id="covbar" title="Peptides at 1% FDR along the protein; modified residues as ticks"></div><div class="row muted" style="font-size:11.5px;justify-content:space-between;margin:2px 0 12px"><span>1</span><span>${fmtInt(inf.length)}</span></div>` : ""}
    <h3 style="font-size:12px;color:var(--muted);text-transform:uppercase;letter-spacing:.7px;margin-top:14px">Sequence</h3><div id="pseq"></div>
    <div id="fvals"></div><div id="fcmp"></div>
    ${peps.length ? `<h3 style="font-size:12px;color:var(--muted);text-transform:uppercase;letter-spacing:.7px;margin-top:14px">Peptides (${peps.length})</h3><div id="ppeps"></div>` : ""}`;
  dr.classList.add("on");
  dr.querySelector('[data-a="close"]').onclick = () => dr.classList.remove("on");
  const cb = dr.querySelector("#covbar");
  if (cb) {
    const start = pepCol("start"), seq = pepCol("sequence"), pep = pepCol("peptide"), cat = modCatalog();
    // the peptides, and as ticks the modifications the sequence view's legend draws
    const drawBar = () => {
      cb.innerHTML = peps.map(k => isNum(start[k]) ? `<i style="left:${(100 * (start[k] - 1) / inf.length).toFixed(2)}%;width:${Math.max(0.3, 100 * seq[k].length / inf.length).toFixed(2)}%" title="${esc(pep[k])} ${start[k]}-${start[k] + seq[k].length - 1}"></i>` : "").join("") +
        peps.flatMap(k => isNum(start[k]) ? parsePeptide(pep[k]).flatMap((r, x) => residueMods(r).map(m => {
          const e = cat.entry(m.tag, r.aa, m.term);
          return modShown(e) ? `<b style="left:${(100 * (start[k] - 1 + x) / inf.length).toFixed(2)}%;background:${modColor(e)}" title="${esc(r.aa)}${start[k] + x} ${esc(modLabel(e, r.aa))}"></b>` : "";
        })) : []).join("");
    };
    drawBar();
    onModsChange(cb, drawBar);
  }
  renderSequenceView(dr.querySelector("#pseq"), id);
  if (ds && row != null && row >= 0) { featureValues(dr.querySelector("#fvals"), ds, row); featureComparisons(dr.querySelector("#fcmp"), ds, row); }
  else dr.querySelector("#fvals").innerHTML = ds ? `<p class="note">Not quantified in ${esc(ds.label)}.</p>` : "";
  if (peps.length) {
    const host = dr.querySelector("#ppeps"), start = pepCol("start");
    new VTable(host, {
      columns: [{ key: "pep", label: "Peptide", width: "minmax(180px, 2fr)", value: k => pepCol("peptide")[k], html: k => peptideHtml(pepCol("peptide")[k]) },
        { key: "start", label: "Start", width: "64px", num: true, value: k => start ? start[k] : NaN, html: k => start && isNum(start[k]) ? fmtInt(start[k]) : "–" },
        { key: "psms", label: "PSMs", width: "58px", num: true, value: k => pepCol("psms")[k] },
        { key: "q", label: "q", width: "74px", num: true, value: k => pepCol("q")[k], html: k => fmtP(pepCol("q")[k]) },
        ...(pepCol("quant") ? [{ key: "quant", label: "Quant", width: "60px", value: k => quantFor(pepCol("quant")[k], id) ? 1 : 0,
          title: "Whether the peptide counts for this protein's quantity",
          html: k => quantFor(pepCol("quant")[k], id) ? `<span class="okmark" title="Counts for this protein's quantity">✓</span>` : `<span class="faint" title="${pepCol("quant")[k] ? "Counts for " + esc(pepCol("quant")[k].split(";").map(geneOf).join(", ")) : "Not in a protein's quantity"}">–</span>` }] : [])],
      height: Math.min(300, peps.length * 30 + 10), rowHeight: 30, sortKey: "start", sortDir: 1, foot: n => `${n} peptides`,
      onClick: k => openPeptide(k),
    }).setRows(peps);
  }
}
/* whether a peptide's quantity (its `quant` proteins) counts for protein `id` */
function quantFor(list, id) {
  if (!list) return false;
  const acc = accession(id);
  return list.split(";").some(p => p === id || accession(p) === acc);
}
function openPeptide(k) {
  detailOpened(() => openPeptide(k));
  const P = S.data.peptides, c = n => col(P, n), dr = $("detail");
  const pep = c("peptide")[k], prot = c("protein")[k];
  const ds = S.datasets.find(d => d.level === "peptide");
  let row = ds ? ds.ids.indexOf(pep) : -1;
  if (ds && row < 0) { const plain = c("sequence")[k]; row = ds.ids.findIndex(x => x.replace(/\[[^\]]*\]|\([^)]*\)/g, "").replace(/^[^A-Z]*/, "") === plain && x.length === pep.length); }
  dr.innerHTML = `<div class="dhead"><h2>${peptideHtml(pep)}</h2><span class="spacer"></span><button class="btn sm icon ghost" data-a="close">${ICONS.close}</button></div>
    <p class="dsub"><a href="#" data-prot>${esc(geneOf(prot))} ${esc(accession(prot))}</a>${isNum(c("start") && c("start")[k]) ? ` · residues ${c("start")[k]}-${c("start")[k] + c("sequence")[k].length - 1}` : ""}</p>
    <div class="facts">${[["q-value", fmtP(c("q")[k])], ["PSMs", fmtInt(c("psms")[k])], ["Charges", c("charges")[k]], ["Missed cleavages", c("missed_cleavages")[k]], ["Score", fmtNum(c("score")[k], 1)], ["RT", fmtNum(c("rt")[k], 2) + " min"], ["m/z", fmtNum(c("mz")[k], 4)]].map(([a, b]) => `<div class="fact"><div class="k">${a}</div><div class="v">${esc(b)}</div></div>`).join("")}</div>
    <div id="fvals" style="margin-top:12px"></div><div id="fcmp"></div><div id="fev"></div>`;
  dr.classList.add("on");
  dr.querySelector('[data-a="close"]').onclick = () => dr.classList.remove("on");
  dr.querySelector("[data-prot]").onclick = ev => { ev.preventDefault(); openProtein(prot); };
  if (ds && row >= 0) { featureValues(dr.querySelector("#fvals"), ds, row); featureComparisons(dr.querySelector("#fcmp"), ds, row); }
  evidenceSection(dr.querySelector("#fev"), { kind: "peptide", peptide: pep }, peptideHtml(pep));
}
function openCrosslink(r) {
  detailOpened(() => openCrosslink(r));
  const T = S.data.crosslinks, c = n => col(T, n), dr = $("detail");
  const pa = c("protein_a")[r], pb = c("protein_b")[r], sa = c("site_a")[r], sb = c("site_b")[r];
  const ds = S.datasets.find(d => d.level === "residue_pair");
  const num = s => String(s || "").replace(/[^0-9;]/g, "").split(";")[0];
  const row = ds ? ds.ids.findIndex(id => id === `${pa}:${num(sa)} - ${pb}:${num(sb)}` || id === `${pb}:${num(sb)} - ${pa}:${num(sa)}`) : -1;
  dr.innerHTML = `<div class="dhead"><h2>${esc(geneOf(pa))} ${esc(sa)} – ${esc(geneOf(pb))} ${esc(sb)}</h2><span class="spacer"></span><button class="btn sm icon ghost" data-a="close">${ICONS.close}</button></div>
    <p class="dsub">${esc(c("type")[r])}${c("topology") ? " · " + esc(c("topology")[r]) : ""} · ${esc(c("linker")[r] || "")}</p>
    <div class="facts">${[["Confidence", c("confidence")[r]], ["q-value", fmtP(c("q")[r])], ["CSMs at 1%", fmtInt(c("csms")[r])], ["CSMs at 5%", fmtInt(c("csms_5")[r])], ["Best score", fmtNum(c("score")[r], 2)], ["Charges", c("charges")[r]], ["Runs", c("files")[r]], ["Best CSM", `${c("best_file")[r]} ${String(c("best_scan")[r]).replace(/.*scan=/, "scan ")}`]]
      .map(([a, b]) => `<div class="fact"><div class="k">${a}</div><div class="v">${esc(b)}</div></div>`).join("")}</div>
    <div class="facts" style="margin-top:10px"><div class="fact"><div class="k">Peptide A</div><div class="v mono">${esc(c("peptide_a")[r])}</div></div><div class="fact"><div class="k">Peptide B</div><div class="v mono">${esc(c("peptide_b")[r])}</div></div></div>
    <div class="row" style="margin-top:10px"><button class="btn sm" data-seq="${esc(pa)}">${esc(geneOf(pa))}: its sequence and crosslinks</button>${pb !== pa ? `<button class="btn sm" data-seq="${esc(pb)}">${esc(geneOf(pb))}: its sequence and crosslinks</button>` : ""}</div>
    <div id="fvals" style="margin-top:12px"></div><div id="fcmp"></div><div id="fev"></div>`;
  dr.classList.add("on");
  dr.querySelector('[data-a="close"]').onclick = () => dr.classList.remove("on");
  if (ds && row >= 0) { featureValues(dr.querySelector("#fvals"), ds, row); featureComparisons(dr.querySelector("#fcmp"), ds, row); }
  if (c("best_file") && c("best_file")[r]) evidenceSection(dr.querySelector("#fev"), { kind: "crosslink", file: c("best_file")[r], scan: String(c("best_scan")[r]) }, `${esc(geneOf(pa))} ${esc(sa)} – ${esc(geneOf(pb))} ${esc(sb)}`);
  dr.querySelectorAll("[data-seq]").forEach(b => b.onclick = () => { SEQUI.mode = "crosslinks"; openProtein(b.dataset.seq); });
}
