/* The pages: Overview, Experiment, QC over time, and the protein, peptide
   and crosslink tables. Statistics pages are in analysis.js. */

/* ---------- QC metrics ---------- */
const QC_METRICS = [
  { key: "psms", label: "PSMs at 1% FDR", fmt: fmtInt, count: true },
  { key: "peptides", label: "Peptides at 1% FDR", fmt: fmtInt, count: true },
  { key: "proteins", label: "Protein groups at 1% FDR", fmt: fmtInt, count: true },
  { key: "csms", label: "CSMs at 1% FDR", fmt: fmtInt, count: true },
  { key: "crosslinks", label: "Unique crosslinks at 1% FDR", fmt: fmtInt, count: true },
  { key: "id_rate", label: "Identification rate (% of MS2)", fmt: x => fmtNum(x, 1) },
  { key: "csm_rate", label: "CSM rate (% of MS2)", fmt: x => fmtNum(x, 2) },
  { key: "ms2", label: "MS2 spectra", fmt: fmtInt, count: true, source: r => r.ms2 },
  { key: "ms1", label: "MS1 spectra", fmt: fmtInt, count: true, source: r => r.ms1 },
  { key: "ms1_tic", label: "MS1 total ion current", fmt: fmtSig, count: true, log: true, source: r => r.ms1_tic },
  { key: "ms1_it", label: "MS1 injection time (ms, median)", fmt: x => fmtNum(x, 1), source: r => r.ms1_it },
  { key: "ms2_it", label: "MS2 injection time (ms, median)", fmt: x => fmtNum(x, 1), source: r => r.ms2_it },
  { key: "precursor_ppm", label: "Precursor mass error (ppm, median)", fmt: x => fmtNum(x, 2), center: true },
  { key: "precursor_ppm_iqr", label: "Precursor mass error spread (ppm, IQR)", fmt: x => fmtNum(x, 2) },
  { key: "fragment_ppm", label: "Fragment mass error (ppm, median)", fmt: x => fmtNum(x, 2), center: true },
  { key: "csm_ppm", label: "CSM precursor mass error (ppm, median)", fmt: x => fmtNum(x, 2), center: true },
  { key: "rt_shift", label: "Retention time shift (min, median)", fmt: x => fmtNum(x, 2), center: true },
  { key: "fwhm", label: "Peak width (s, median FWHM)", fmt: x => fmtNum(x, 1) },
  { key: "precursors", label: "Quantified precursors", fmt: fmtInt, count: true },
  { key: "mbr", label: "Match-between-runs transfers (%)", fmt: x => fmtNum(x, 1) },
  { key: "missed_cleavages", label: "Missed cleavages (%)", fmt: x => fmtNum(x, 1) },
  { key: "charge_2", label: "Charge 2+ (% of PSMs)", fmt: x => fmtNum(x, 1) },
  { key: "charge_3", label: "Charge 3+ (% of PSMs)", fmt: x => fmtNum(x, 1) },
  { key: "charge_4plus", label: "Charge 4+ and above (% of PSMs)", fmt: x => fmtNum(x, 1) },
  { key: "rt_end", label: "Run length (min)", fmt: x => fmtNum(x, 1), source: r => r.rt_end },
];
function metricValue(run, m) { const v = m.source ? m.source(run) : run.metrics[m.key]; return isNum(v) ? v : NaN; }
function metric(key) { return QC_METRICS.find(m => m.key === key); }
function qcAvailable() { return QC_METRICS.filter(m => S.runs.filter(r => isNum(metricValue(r, m)) && (m.key !== "csm_ppm" || r.metrics.csms)).length >= 2); }
/* the identifications that matter most: CSMs in a crosslink search, PSMs otherwise */
function idMetric() {
  const has = k => S.runs.some(r => r.metrics[k] > 0);
  if (S.data.experiment.search === "crosslink" && has("csms")) return metric("csms");
  return has("psms") ? metric("psms") : has("csms") ? metric("csms") : qcAvailable()[0];
}
const hasTimes = () => S.runs.filter(r => isNum(r.time)).length >= Math.max(2, S.runs.length * 0.8);
/* the smallest spread that counts, per metric: a share of the median for
   counts, an amount for mass errors and times */
const FLOORS = { psms: [0.05], peptides: [0.05], proteins: [0.05], csms: [0.05], crosslinks: [0.05], ms2: [0.05], ms1: [0.05], ms1_tic: [0.10],
  precursors: [0.05], ms1_it: [0.10], ms2_it: [0.10], id_rate: [0, 2], csm_rate: [0, 0.5], precursor_ppm: [0, 0.5], fragment_ppm: [0, 1], csm_ppm: [0, 0.5],
  precursor_ppm_iqr: [0, 0.3], rt_shift: [0, 0.3], fwhm: [0, 1], mbr: [0, 2], missed_cleavages: [0, 1], charge_2: [0, 2], charge_3: [0, 2], charge_4plus: [0, 2], rt_end: [0, 1] };
function floorOf(key, med) { const f = FLOORS[key] || [0.02]; return f.length > 1 ? f[1] : Math.abs(med) * f[0]; }
/* the median and robust spread (1.4826 MAD, at least the metric's floor) of the runs used */
function robust(values, key) {
  const v = values.filter(isNum);
  if (v.length < 3) return null;
  const med = median(v), spread = Math.max(mad(v), floorOf(key, med), 1e-9);
  return { med, spread };
}
/* each used run's distance from its condition's median (from all runs' median
   where its condition has fewer than three runs), in robust SD of those distances */
function runDeviations(m, used) {
  const vals = new Map(used.map(r => [r.index, metricValue(r, m)]));
  const byCond = new Map();
  for (const r of used) { const c = runCondition(r.index); if (!byCond.has(c)) byCond.set(c, []); byCond.get(c).push(r.index); }
  const all = [...vals.values()].filter(isNum), global = median(all), center = new Map();
  for (const [c, rs] of byCond) {
    const v = rs.map(i => vals.get(i)).filter(isNum), med = v.length >= 3 && c && c !== "several" ? median(v) : global;
    for (const i of rs) center.set(i, med);
  }
  const resid = used.map(r => vals.get(r.index) - center.get(r.index)).filter(isNum);
  const spread = Math.max(1.4826 * median(resid.map(Math.abs)), floorOf(m.key, global), 1e-9);
  return { center, spread };
}

let qcCache = { version: -1, flags: [] };
function qcFlags() {
  if (qcCache.version === S.version) return qcCache.flags;
  const flags = [], used = S.runs.filter(r => runIncluded(r.index));
  const names = ["psms", "csms", "id_rate", "precursor_ppm", "fragment_ppm", "rt_shift", "fwhm", "ms1_tic", "ms2"];
  for (const key of names) {
    const m = metric(key);
    if (used.map(r => metricValue(r, m)).filter(isNum).length < 5) continue;
    const dev = runDeviations(m, used);
    for (const r of used) {
      const x = metricValue(r, m), med = dev.center.get(r.index);
      if (!isNum(x) || !isNum(med)) continue;
      const z = (x - med) / dev.spread;
      if (Math.abs(z) < 3.5) continue;
      const whose = runSamples(r.index).length === 1 && conditionCounts()[runCondition(r.index)] >= 3 ? "its condition's median" : "the runs' median";
      const rel = m.count && med ? `${Math.abs(Math.round(100 * (x - med) / med))}% ${x < med ? "below" : "above"} ${whose}` : `${fmtNum(Math.abs(x - med), 2)} ${x < med ? "below" : "above"} ${whose}`;
      flags.push({ run: r.index, metric: key, level: Math.abs(z) > 6 ? "bad" : "warn", z, kind: "outlier",
        text: `${r.file}: ${m.label.replace(/ \(.*\)$/, "")} ${m.fmt(x)}, ${rel} (robust z ${fmtNum(z, 1)})`, short: `${shortLabel(key)} ${z < 0 ? "low" : "high"}` });
    }
  }
  // drift over the acquisition sequence
  if (used.length >= 6) {
    const order = used.map((r, i) => isNum(r.time) ? r.time : i);
    for (const key of ["psms", "csms", "id_rate", "precursor_ppm", "rt_shift", "fwhm", "ms1_tic"]) {
      const m = metric(key), pairs = used.map((r, i) => [order[i], metricValue(r, m)]).filter(p => isNum(p[1]));
      if (pairs.length < 6) continue;
      const s = spearman(pairs.map(p => p[0]), pairs.map(p => p[1]));
      if (isNum(s.p) && s.p < 0.01 && Math.abs(s.r) >= 0.5) {
        const word = m.center ? (s.r > 0 ? "rises" : "falls") : (s.r > 0 ? "rises" : "falls");
        flags.push({ run: null, metric: key, level: "info", kind: "drift", rho: s.r, text: `${m.label.replace(/ \(.*\)$/, "")} ${word} over the acquisition sequence (Spearman ρ = ${fmtNum(s.r, 2)}, p ${s.p > 0 ? "= " + fmtP(s.p) : "< 1e-300"}, ${pairs.length} runs)`, short: "drift" });
      }
    }
  }
  // an outlier within a condition: Dixon's Q (3-10 samples) or Grubbs (more)
  const m = idMetric();
  if (m) for (const c of S.design.conditions) {
    const members = S.design.samples.map((s, i) => i).filter(i => included(i) && sampleOf(i).condition === c.name && S.samples[i].runs.length === 1);
    if (members.length < 3) continue;
    const vals = members.map(i => metricValue(S.runs[S.samples[i].runs[0]], m));
    if (vals.some(v => !isNum(v))) continue;
    const t = outlierTest(vals);
    if (t && t.level >= 95) {
      const i = members[t.index], run = S.samples[i].runs[0];
      flags.push({ run, metric: m.key, level: "warn", kind: "qtest", text: `${S.samples[i].name} in ${c.name}: ${m.label.replace(/ \(.*\)$/, "")} ${m.fmt(vals[t.index])}, an outlier of its condition (${t.test} ${fmtNum(t.q, 3)} > ${fmtNum(t.test === "Grubbs" ? t.crit[0] : t.crit[1], 3)} at 95%)`, short: `${t.test === "Grubbs" ? "Grubbs" : "Q-test"}` });
    }
  }
  const rank = { bad: 0, warn: 1, info: 2 };
  flags.sort((a, b) => rank[a.level] - rank[b.level] || Math.abs(b.z || 0) - Math.abs(a.z || 0));
  qcCache = { version: S.version, flags };
  return flags;
}
function shortLabel(key) { return ({ psms: "PSMs", csms: "CSMs", id_rate: "ID rate", precursor_ppm: "Mass error", fragment_ppm: "Fragment error", rt_shift: "RT shift", fwhm: "Peak width", ms1_tic: "TIC", ms2: "MS2" })[key] || key; }
function qcFlagsOfRun(r) { return qcFlags().filter(f => f.run === r); }
function qcFlagsOfSample(i) { return S.samples[i].runs.flatMap(r => qcFlagsOfRun(r)); }
const levelColor = l => cssVar(l === "bad" ? "--bad" : l === "warn" ? "--warn" : "--info");

/* runs on a time axis (acquisition time) or in their order */
function runX(useTime) { return r => useTime ? r.time : r.order; }
function orderRuns() {
  const byTime = S.runs.slice().sort((a, b) => (isNum(a.time) ? a.time : Infinity) - (isNum(b.time) ? b.time : Infinity) || a.index - b.index);
  byTime.forEach((r, i) => r.order = i + 1);
}

/* the QC chart: a metric per run over acquisition time, with the runs'
   median band, a rolling median and the flagged runs */
function qcSpec(st, key, opts = {}) {
  const m = metric(key), useTime = (opts.x || "time") === "time" && hasTimes(), X = runX(useTime);
  const runs = S.runs.filter(r => isNum(metricValue(r, m)) && isNum(X(r)));
  const used = runs.filter(r => runIncluded(r.index));
  const rb = robust(used.map(r => metricValue(r, m)), m.key);
  // the rolling median's window: 5 runs, wider with hundreds of runs (0 in the settings)
  const k = st.band || 2, win = Math.max(1, st.window || Math.max(5, 2 * Math.round(used.length / 200) + 1));
  const sortedUsed = used.slice().sort((a, b) => X(a) - X(b));
  const rolling = sortedUsed.map((r, i) => { const a = Math.max(0, i - Math.floor(win / 2)), b = Math.min(sortedUsed.length, a + win); return [X(r), median(sortedUsed.slice(a, b).map(q => metricValue(q, m)))]; });
  const flagged = new Set(qcFlags().filter(f => f.run != null && f.kind !== "drift").map(f => f.run));
  const ys = runs.map(r => metricValue(r, m));
  if (rb) { ys.push(rb.med + k * rb.spread, rb.med - k * rb.spread); }
  const colorBy = opts.colorBy || "condition";
  const batches = [...new Set(S.runs.map(r => batchOfRun(r.index)))];
  const colorOf = r => colorBy === "batch" ? paletteColor(batches.indexOf(batchOfRun(r.index))) : runColor(r.index);
  const sel = opts.selected;
  const legend = colorBy === "batch" ? batches.map((b, i) => ({ key: b, label: b || "no batch", color: paletteColor(i) }))
    : S.design.conditions.filter(c => runs.some(r => runCondition(r.index) === c.name)).map(c => ({ key: c.name, label: c.name, color: c.color, condition: true }));
  if (st.rolling !== false) legend.push({ key: "_roll", label: `rolling median (${win} runs)`, color: cssVar("--text"), shape: "line" });
  // hundreds of runs: smaller, lighter points, and the rolling median drawn over them
  const many = runs.length > 400;
  const trend = st.rolling !== false && rolling.length > 2 ? { type: "line", points: rolling, color: cssVar("--text"), width: many ? 2 : 1, opacity: many ? 0.95 : 0.55 } : null;
  if (runs.some(r => !runIncluded(r.index))) legend.push({ key: "_out", label: "left out", color: cssVar("--faint") });
  return {
    title: m.label,
    height: opts.height,
    x: useTime ? { type: "time", domain: extent(runs.map(X), 0.02), label: "Acquired" } : { type: "linear", domain: [0.5, runs.length + 0.5], label: "Run, in acquisition order", format: v => String(v) },
    y: { type: m.log ? "log" : "linear", domain: m.log ? [Math.min(...ys.filter(v => v > 0)) / 1.3, Math.max(...ys) * 1.3] : extent(ys, 0.1), label: opts.yLabel === false ? "" : m.label },
    layers: [
      rb && st.showBand !== false ? { type: "rect", y0: m.log ? Math.max(rb.med - k * rb.spread, 1e-9) : rb.med - k * rb.spread, y1: rb.med + k * rb.spread, fill: cssVar("--band") } : null,
      rb ? { type: "hline", value: rb.med, color: cssVar("--axis"), dash: "4 4" } : null,
      many ? null : trend,
      {
        type: "points", data: runs, x: X, y: r => metricValue(r, m),
        r: r => flagged.has(r.index) ? 1.5 : many ? 0.8 : 1.15,
        fill: r => runIncluded(r.index) ? colorOf(r) : cssVar("--faint"),
        opacity: r => runIncluded(r.index) ? (many && !flagged.has(r.index) ? 0.6 : 1) : 0.5,
        stroke: r => flagged.has(r.index) ? cssVar("--bad") : null,
        selected: sel ? r => sel.has(r.index) : null,
        tip: r => {
          const x = metricValue(r, m), z = rb ? (x - rb.med) / rb.spread : NaN, fl = qcFlagsOfRun(r.index);
          return `<b>${esc(r.file)}</b><br><span class="m">${esc(runSamples(r.index).map(i => S.samples[i].name).join(", "))} · ${esc(runCondition(r.index))}</span><br>${esc(m.label)}: <b>${m.fmt(x)}</b>${isNum(z) ? ` <span class="m">(z ${fmtNum(z, 1)})</span>` : ""}<br><span class="m">${useTime ? esc(fmtDate(r.time)) : "run " + r.order}${runIncluded(r.index) ? "" : " · left out"}</span>${fl.length ? `<br>${fl.map(f => `<span style="color:${levelColor(f.level)}">● ${esc(f.short)}</span>`).join(" ")}` : ""}`;
        },
        click: r => openRun(r.index),
      },
      many ? trend : null,
    ],
    legend,
    extras: [
      { key: "band", label: "Band: median ± k robust SD", min: 1, max: 4, step: 0.5 },
      { key: "window", label: "Rolling median over runs (0: by how many runs)", min: 0, max: 501, step: 1 },
      { key: "showBand", label: "Show the band", type: "check" },
      { key: "rolling", label: "Show the rolling median", type: "check" },
    ],
    csv: () => runs.map(r => ({ run: r.file, sample: runSamples(r.index).map(i => S.samples[i].name).join(";"), condition: runCondition(r.index), acquired: r.acquired || "", order: r.order, used: runIncluded(r.index), [m.key]: metricValue(r, m) })),
  };
}
function batchOfRun(r) { const ss = runSamples(r); return ss.length ? sampleOf(ss[0]).batch : ""; }

/* ---------- the run drawer ---------- */
function openRun(r) {
  detailOpened(() => openRun(r));
  const run = S.runs[r], d = $("detail"), ss = runSamples(r), used = runIncluded(r);
  const used2 = S.runs.filter(x => runIncluded(x.index));
  const rows = qcAvailable().map(m => {
    const x = metricValue(run, m), rb = robust(used2.map(q => metricValue(q, m)), m.key), z = rb && isNum(x) ? (x - rb.med) / rb.spread : NaN;
    return `<tr><td class="muted">${esc(m.label)}</td><td style="text-align:right"><b>${isNum(x) ? m.fmt(x) : "–"}</b></td><td style="text-align:right;color:${Math.abs(z) > 3.5 ? cssVar("--warn") : cssVar("--faint")}">${isNum(z) ? "z " + fmtNum(z, 1) : ""}</td></tr>`;
  }).join("");
  const method = run.method != null ? S.data.methods[run.method] : null;
  d.innerHTML = `<div class="dhead"><h2>${esc(run.file)}</h2><span class="spacer"></span><button class="btn sm icon ghost" data-a="close">${ICONS.close}</button></div>
    <p class="dsub">${esc(run.path || "")}</p>
    <div class="row" style="margin-bottom:12px">${ss.map(i => `<span class="chip"><i class="sw" style="background:${conditionColor(sampleOf(i).condition)}"></i><b>${esc(S.samples[i].name)}</b> ${esc(sampleOf(i).condition)}</span>`).join("")}
      ${ss.length ? `<button class="btn sm${used ? " danger" : ""}" data-a="toggle">${used ? "Leave this run out" : "Use this run"}</button>` : ""}</div>
    ${qcFlagsOfRun(r).map(f => `<div class="flag"><span class="dot" style="background:${levelColor(f.level)}"></span><span>${esc(f.text)}</span></div>`).join("")}
    <div class="facts" style="margin:12px 0">
      ${[["Acquired", fmtDate(run.time)], ["Instrument", run.instrument], ["Serial", run.serial], ["Software", run.software], ["Method", run.method_name || (method && method.name)], ["Sample id", run.sample_id], ["Vial", run.vial], ["Injection", isNum(run.injection_volume) ? run.injection_volume + " µl" : null], ["Run length", isNum(run.rt_end) ? fmtNum(run.rt_end, 1) + " min" : null], ["FAIMS CVs", run.faims && run.faims.length ? run.faims.join(", ") + " V" : null]]
      .filter(([, v]) => v != null && v !== "" && v !== "–").map(([k, v]) => `<div class="fact"><div class="k">${esc(k)}</div><div class="v">${esc(v)}</div></div>`).join("")}
    </div>
    <div id="runtic"></div>
    <h3 style="font-size:12px;color:var(--muted);text-transform:uppercase;letter-spacing:.7px;margin:14px 0 6px">Metrics <span class="faint" style="text-transform:none;letter-spacing:0">(z: robust, against the runs used)</span></h3>
    <table style="width:100%;font-size:12.5px;border-collapse:collapse">${rows}</table>`;
  d.classList.add("on");
  d.querySelector('[data-a="close"]').onclick = () => d.classList.remove("on");
  const tg = d.querySelector('[data-a="toggle"]');
  if (tg) tg.onclick = () => { for (const i of ss) sampleOf(i).include = !used; designChanged("include"); openRun(r); };
  if (run.tic && run.tic.length > 2) figure(d.querySelector("#runtic"), "runtic", st => ({
    title: "MS1 total ion current", height: 170,
    x: { type: "linear", domain: [0, Math.max(...run.tic.map(p => p[0])) * 1.01], label: "Retention time (min)" },
    y: { type: "linear", domain: [0, Math.max(...run.tic.map(p => p[1])) * 1.08], label: "TIC" },
    layers: [{ type: "line", points: run.tic, color: runColor(r), area: true, areaOpacity: 0.18, base: 0 }],
  }));
}

/* ---------- Overview ---------- */
RENDER.overview = sec => {
  const d = S.data, runs = S.runs, times = runs.map(r => r.time).filter(isNum);
  const hour = new Date().getHours(), greet = hour < 12 ? "Good morning." : hour < 18 ? "Good afternoon." : "Good evening.";
  const instruments = [...new Set(runs.map(r => r.instrument).filter(Boolean))];
  const xl = d.experiment.search === "crosslink";
  const sumMetric = k => runs.reduce((a, r) => a + (isNum(r.metrics[k]) ? r.metrics[k] : 0), 0);
  const perRun = k => runs.slice().sort((a, b) => (a.order || 0) - (b.order || 0)).map(r => r.metrics[k]);
  const proteinsN = tableLength(d.proteins), peptidesN = tableLength(d.peptides), crosslinksN = tableLength(d.crosslinks);
  const xlAt1 = d.crosslinks ? col(d.crosslinks, "q").filter(q => q <= 0.01).length : 0;
  const ds = dataset(S.active.dataset), quantified = ds ? ds.n : 0;
  const cmp = activeComparison(), res = cmp ? compareResult(cmp) : null;
  const flags = qcFlags(), groups = groupConditions();
  const kpi = (label, value, sub, spark, page, color) => `<div class="kpi glass${page ? " link" : ""}"${page ? ` data-go="${page}"` : ""}><div class="label">${label}</div><div class="val">${value}</div><div class="sub">${sub || ""}</div>${spark || ""}</div>`;
  const span = times.length ? `${fmtDate(Math.min(...times), false)}${Math.max(...times) - Math.min(...times) > 864e5 ? " to " + fmtDate(Math.max(...times), false) : ""}` : "";
  sec.innerHTML = `
    <div class="hero"><div><h1>${greet} <span>Here is ${esc(S.title)}.</span></h1>
      <p>${fmtInt(runs.length)} run${runs.length === 1 ? "" : "s"}${span ? ` acquired ${esc(span)}` : ""}${instruments.length ? ` on ${esc(instruments.join(", "))}` : ""} · searched with XNova ${esc(d.xnova)} (${xl ? "crosslinks" : "peptides"}${d.experiment.quant.length ? ", " + esc(d.experiment.quant.map(q => q.toUpperCase()).join(", ")) : ""}) · page made ${esc(d.created)}</p></div>
      <div class="actions"><button class="btn" data-go="experiment">Design and methods</button>${S.datasets.length ? `<button class="btn primary" data-go="compare">Compare conditions</button>` : ""}</div></div>
    <div class="kpis">
      ${kpi("Runs", fmtInt(runs.length), `${fmtInt(S.design.samples.filter(s => s.include).length)} samples used · ${groups.length} condition${groups.length === 1 ? "" : "s"} with replicates`, sparkBars(perRun(idMetric() ? idMetric().key : "psms"), cssVar("--accent")), "qc")}
      ${sumMetric("psms") ? kpi("PSMs at 1% FDR", fmtBig(sumMetric("psms")), `${fmtBig(sumMetric("psms") / Math.max(1, runs.length))} per run`, sparkBars(perRun("psms"), cssVar("--accent-2")), "qc") : ""}
      ${peptidesN ? kpi("Peptides", fmtInt(peptidesN), "at 1% FDR", sparkBars(perRun("peptides"), cssVar("--accent")), "peptides") : ""}
      ${proteinsN ? kpi("Protein groups", fmtInt(proteinsN), "at 1% FDR", sparkBars(perRun("proteins"), cssVar("--accent-2")), "proteins") : ""}
      ${xl ? kpi("Unique crosslinks", fmtInt(xlAt1), `at 1% FDR · ${fmtInt(crosslinksN)} reported · ${fmtBig(sumMetric("csms"))} CSMs`, sparkBars(perRun("crosslinks"), cssVar("--accent")), "crosslinks") : ""}
      ${ds ? kpi("Quantified", fmtInt(quantified), esc(ds.label), "", "distributions") : ""}
      ${res && res.ok ? kpi("Changed", fmtInt(res.up + res.down), `<span style="color:var(--up)">▲ ${fmtInt(res.up)}</span> <span style="color:var(--down)">▼ ${fmtInt(res.down)}</span> · ${esc(comparisonName(cmp))}`, "", "compare") : ""}
    </div>
    <div class="card glass"><div class="head"><h2>QC over acquisition time</h2><span class="sub">${idMetric() ? esc(idMetric().label) : ""}, each run by when it was measured</span><div class="right"><button class="btn sm" data-go="qc">All QC metrics</button></div></div><div id="ovqc"></div></div>
    <div class="card glass"><div class="head"><h2>Needs attention</h2><span class="sub">${flags.length ? fmtInt(flags.length) + " found" : "nothing found"}</span></div><div id="ovflags"></div></div>
    ${S.datasets.length ? `<div class="grid g2">
      <div class="card glass"><div class="head"><h2>${res && res.ok ? esc(comparisonName(cmp)) : "Comparison"}</h2><span class="sub">${cmp ? esc((dataset(cmp.dataset) || {}).label || "") : ""}</span><div class="right"><button class="btn sm" data-go="compare">Open</button></div></div><div id="ovvolcano"></div></div>
      <div class="card glass"><div class="head"><h2>Samples, PCA</h2><span class="sub">${ds ? esc(ds.label) : ""}</span><div class="right"><button class="btn sm" data-go="multivariate">Open</button></div></div><div id="ovpca"></div></div>
    </div>` : ""}
    <div class="card glass"><div class="head"><h2>Experiment</h2><div class="right"><button class="btn sm" data-go="experiment">Details</button></div></div><div id="ovexp"></div></div>`;
  sec.querySelectorAll("[data-go]").forEach(b => b.onclick = () => go(b.dataset.go));
  if (idMetric()) figure(sec.querySelector("#ovqc"), "ov-qc", st => qcSpec(st, idMetric().key, { height: 300 }), { band: 2, window: 0 });
  const fl = sec.querySelector("#ovflags");
  const notes = [];
  if (S.design.conditions.length === S.design.samples.length && S.design.samples.length > 1) notes.push({ level: "info", text: "Every sample is its own condition: group them on the Experiment page to compare conditions.", go: "experiment" });
  for (const n of d.notes || []) notes.push({ level: "info", text: n });
  const all = [...flags.slice(0, 7).map(f => ({ level: f.level, text: f.text, run: f.run })), ...notes];
  fl.innerHTML = all.length ? all.map((f, k) => `<div class="flag"><span class="dot" style="background:${levelColor(f.level)}"></span><span>${esc(f.text)}</span>${f.run != null ? `<button class="btn sm ghost" data-run="${f.run}" style="margin-left:auto">Open</button>` : f.go ? `<button class="btn sm ghost" data-go="${f.go}" style="margin-left:auto">Open</button>` : ""}</div>`).join("") + (flags.length > 7 ? `<div class="flag"><a href="#/qc">${flags.length - 7} more on the QC page</a></div>` : "")
    : `<div class="empty">No run stands out: every QC metric is within 3.5 robust SD of the runs' median, nothing drifts over the sequence, and no condition has an outlier.</div>`;
  fl.querySelectorAll("[data-run]").forEach(b => b.onclick = () => openRun(+b.dataset.run));
  fl.querySelectorAll("[data-go]").forEach(b => b.onclick = () => go(b.dataset.go));
  if (S.datasets.length) {
    if (cmp && res && res.ok) figure(sec.querySelector("#ovvolcano"), "ov-volcano", st => volcanoSpec(st, cmp, res, { height: 300, mini: true }), VOLCANO_DEFAULTS);
    else sec.querySelector("#ovvolcano").innerHTML = `<div class="empty">${res && !res.ok ? esc(res.message) : "No comparison yet: conditions with at least two samples each are needed."}<br><button class="btn sm" style="margin-top:10px" data-go="experiment">Set the conditions</button></div>`;
    sec.querySelectorAll("#ovvolcano [data-go]").forEach(b => b.onclick = () => go(b.dataset.go));
    // the PCA after the page is shown: thousands of samples take a moment
    const host = sec.querySelector("#ovpca");
    host.innerHTML = `<div class="empty">Computing the PCA...</div>`;
    setTimeout(() => {
      if (!host.isConnected) return;
      const p = pcaResult(ds);
      if (p && p.ok) figure(host, "ov-pca", st => pcaSpec(st, p, { height: 300 }), PCA_DEFAULTS);
      else host.innerHTML = `<div class="empty">${esc(p ? p.message : "No quantities.")}</div>`;
    }, 30);
  }
  renderMethodSummary(sec.querySelector("#ovexp"), true);
};

/* ---------- Experiment ---------- */
RENDER.experiment = sec => {
  const d = S.data, runs = S.runs, times = runs.map(r => r.time).filter(isNum);
  const instruments = [...new Set(runs.map(r => r.instrument).filter(Boolean))];
  const serials = [...new Set(runs.map(r => r.serial).filter(Boolean))];
  const software = [...new Set(runs.map(r => r.software).filter(Boolean))];
  const facts = [
    ["Experiment", S.title], ["Results folder", d.experiment.folder], ["Search", d.experiment.search === "crosslink" ? "Crosslinks (and linear peptides)" : "Peptides"],
    ["Quantification", d.experiment.quant.length ? d.experiment.quant.map(q => ({ lfq: "label-free", tmt: "TMT", silac: "SILAC" })[q] || q).join(", ") : "none"],
    ["Runs", fmtInt(runs.length)], ["Samples", `${fmtInt(S.samples.length)} (${fmtInt(S.design.samples.filter(s => s.include).length)} used)`], ["Conditions", fmtInt(S.design.conditions.length)],
    ["First run", times.length ? fmtDate(Math.min(...times)) : "–"], ["Last run", times.length ? fmtDate(Math.max(...times)) : "–"],
    ["Measured over", times.length > 1 ? fmtDuration((Math.max(...times) - Math.min(...times)) / 60000) : "–"],
    ["Instrument", instruments.join(", ") || "not recorded"], ...(serials.length ? [["Serial number", serials.join(", ")]] : []), ...(software.length ? [["Acquisition software", software.join(", ")]] : []),
    ["Searched with", `XNova ${d.xnova}`], ["This page", `made ${d.created}`],
  ];
  sec.innerHTML = `
    <div class="pagehead"><div><h1>Experiment</h1><p>What was measured, how, and how the samples are grouped. The design below can be changed here: every statistic follows it.</p></div></div>
    <div class="card glass"><div class="head"><h2>Overview</h2>${store.persistent ? "" : `<span class="pill warn" title="This browser does not let the page keep anything (a page opened inside another app, or private browsing): changes last until the page is closed">Changes are not kept</span>`}</div>
      ${kvTable(facts)}
      ${(d.notes || []).map(n => `<p class="note">${esc(n)}</p>`).join("")}</div>
    <div class="card glass" id="expmethods"></div>
    <div class="card glass" id="expsearch"></div>
    <div class="card glass" id="expdesign"></div>`;
  renderMethods(sec.querySelector("#expmethods"));
  renderSearchSettings(sec.querySelector("#expsearch"));
  renderDesign(sec.querySelector("#expdesign"));
};

/* the LC and MS methods the runs carry */
let methodShown = 0;
function renderMethods(host) {
  const methods = S.data.methods || [];
  if (!methods.length) { host.innerHTML = `<div class="head"><h2>Instrument and methods</h2></div><div class="empty">The spectrum files carry no method this page can read (Thermo .raw files carry theirs; mzML and timsTOF give the instrument and times).</div>`; return; }
  methodShown = Math.min(methodShown, methods.length - 1);
  const m = methods[methodShown];
  host.innerHTML = `<div class="head"><h2>Instrument and methods</h2><span class="sub">read from the spectrum files${m.instrument ? " · " + esc(m.instrument) : ""}</span>
      <div class="right">${methods.length > 1 ? `<select class="input sm" id="msel">${methods.map((x, i) => `<option value="${i}"${i === methodShown ? " selected" : ""}>${esc(x.name)} (${x.runs.length} run${x.runs.length === 1 ? "" : "s"})</option>`).join("")}</select>` : `<span class="chip">${esc(m.name)} · ${m.runs.length} run${m.runs.length === 1 ? "" : "s"}</span>`}</div></div>
    <div class="grid g2"><div><h3 style="margin-top:0">Liquid chromatography</h3><div id="mlc"></div></div><div><h3 style="margin-top:0">Mass spectrometry</h3><div id="mms"></div></div></div>
    ${m.text ? `<details style="margin-top:14px"><summary class="muted" style="cursor:pointer;font-size:13px">The method as the file holds it</summary>
      <div class="row" style="margin-top:8px"><input class="input sm" id="mfind" placeholder="Find in the method" style="width:240px"><span class="muted" id="mcount" style="font-size:12px"></span></div><pre class="method" id="mtext">${esc(m.text)}</pre></details>` : ""}`;
  const sel = host.querySelector("#msel");
  if (sel) sel.onchange = () => { methodShown = +sel.value; renderMethods(host); };
  const lc = m.lc;
  const lcHost = host.querySelector("#mlc");
  if (lc && lc.gradient && lc.gradient.length > 1) {
    lcHost.innerHTML = `<div style="margin-bottom:10px">${kvTable([["LC system", lc.system], ["Run time", isNum(lc.run_time) ? fmtNum(lc.run_time, 0) + " min" : null], ["Flow", lc.flow], ["Column oven", lc.oven], ["Gradient pump", lc.pump]].filter(([, v]) => v))}</div><div id="mgrad"></div>`;
    const g = lc.gradient, end = Math.max(isNum(lc.run_time) ? lc.run_time : 0, g[g.length - 1][0]);
    const pts = [...g, ...(g[g.length - 1][0] < end ? [[end, g[g.length - 1][1]]] : [])];
    figure(lcHost.querySelector("#mgrad"), "lc-gradient", st => ({
      title: "Gradient", height: 200,
      x: { type: "linear", domain: [0, end], label: "Time (min)" }, y: { type: "linear", domain: [0, 100], label: "%B" },
      layers: [{ type: "line", points: pts, color: cssVar("--accent"), area: true, areaOpacity: 0.16, base: 0, tip: p => `<b>${fmtNum(p[0], 1)} min</b>: ${fmtNum(p[1], 1)} %B` },
        { type: "points", data: g, x: p => p[0], y: p => p[1], fill: () => cssVar("--accent"), r: () => 0.9, tip: p => `<b>${fmtNum(p[0], 1)} min</b>: ${fmtNum(p[1], 1)} %B` }],
      csv: () => g.map(p => ({ minutes: p[0], percent_b: p[1] })),
    }));
  } else {
    // no gradient: what the method says of the LC, if anything, else the whole width to the MS method
    const note = `No LC gradient in this file's method${m.text ? " (the method text below may still describe it)" : ""}.`;
    const facts = lc ? [["LC system", lc.system], ["Run time", isNum(lc.run_time) ? fmtNum(lc.run_time, 0) + " min" : null], ["Flow", lc.flow], ["Column oven", lc.oven]].filter(([, v]) => v != null && v !== "") : [];
    if (facts.length) lcHost.innerHTML = kvTable(facts) + `<p class="note">${esc(note)}</p>`;
    else {
      const half = lcHost.parentElement, grid = half.parentElement;
      half.remove(); grid.classList.remove("g2");
      host.querySelector("#mms").insertAdjacentHTML("beforebegin", `<p class="note" style="margin:0 0 8px">${esc(note)}</p>`);
    }
  }
  const msHost = host.querySelector("#mms");
  if (m.ms && m.ms.length) {
    // the settings as rows, the scan types (Global, Full MS, dd-MS2 ...) as columns
    const sections = [...new Set(m.ms.map(f => f[0]))], keys = [...new Set(m.ms.map(f => f[1]))];
    const value = (sec, key) => { const f = m.ms.find(x => x[0] === sec && x[1] === key); return f ? f[2] : ""; };
    msHost.innerHTML = sections.length <= 6
      ? `<div class="dtwrap"><table class="dtable"><thead><tr><th>Setting</th>${sections.map(x => `<th>${esc(x)}</th>`).join("")}</tr></thead><tbody>${keys.map(k => `<tr><td class="k">${esc(k)}</td>${sections.map(x => `<td>${esc(value(x, k))}</td>`).join("")}</tr>`).join("")}</tbody></table></div>`
      : sections.map(x => `<div style="margin-bottom:10px"><div class="faint" style="font-size:11.5px;margin-bottom:5px">${esc(x)}</div>${kvTable(m.ms.filter(f => f[0] === x).map(f => [f[1], f[2]]))}</div>`).join("");
  } else msHost.innerHTML = `<div class="empty">No MS settings could be read from this method.</div>`;
  const find = host.querySelector("#mfind");
  if (find) find.addEventListener("input", debounce(() => {
    const q = find.value.trim(), pre = host.querySelector("#mtext");
    if (!q) { pre.innerHTML = esc(m.text); host.querySelector("#mcount").textContent = ""; return; }
    const re = new RegExp(q.replace(/[.*+?^${}()|[\]\\]/g, "\\$&"), "gi");
    let n = 0;
    pre.innerHTML = esc(m.text).replace(new RegExp(esc(q).replace(/[.*+?^${}()|[\]\\]/g, "\\$&"), "gi"), x => { n++; return `<mark>${x}</mark>`; });
    host.querySelector("#mcount").textContent = `${n} found`;
    const first = pre.querySelector("mark"); if (first) first.scrollIntoView({ block: "center" });
  }, 200));
}
/* a short version for the overview */
function renderMethodSummary(host) {
  const m = (S.data.methods || [])[0], runs = S.runs;
  const instruments = [...new Set(runs.map(r => r.instrument).filter(Boolean))];
  const ms = m ? m.ms.filter(f => ["Resolution", "Top N", "Collision energy", "Isolation window", "Method duration", "Dynamic exclusion"].includes(f[1])).slice(0, 8) : [];
  const lc = m && m.lc;
  const facts = [["Instrument", instruments.join(", ") || "not recorded"], ...(lc ? [["LC", [lc.system, lc.flow].filter(Boolean).join(", ")], ["Gradient", lc.gradient.length > 1 ? `${fmtNum(lc.gradient[0][1], 0)} to ${fmtNum(Math.max(...lc.gradient.map(p => p[1])), 0)} %B over ${fmtNum(lc.run_time || lc.gradient[lc.gradient.length - 1][0], 0)} min` : null]] : []),
    ...ms.map(f => [`${f[0] === "Global" || f[0] === "Data dependent" ? "" : f[0] + " "}${f[1]}`, f[2]])].filter(([, v]) => v);
  host.innerHTML = `<div class="facts">${facts.map(([k, v]) => `<div class="fact"><div class="k">${esc(k)}</div><div class="v">${esc(v)}</div></div>`).join("")}</div>`;
}
/* the search's settings, from results.json */
function renderSearchSettings(host) {
  const s = S.data.settings || {}, db = s.database || {}, enz = db.enzyme || {}, xl = s.crosslink, q = s.quant || {};
  const tol = t => !t ? "–" : t.ppm ? `${t.ppm[0]} to ${t.ppm[1]} ppm` : t.da ? `${t.da[0]} to ${t.da[1]} Da` : JSON.stringify(t);
  const site = k => ({ "[": "protein N-term", "]": "protein C-term", "^": "peptide N-term", "$": "peptide C-term" })[k] || k.replace(/^\[/, "protein N-term ").replace(/^\^/, "peptide N-term ");
  // a modification as configured: a mass, or { mass, name, ... }
  const mass = x => x && typeof x === "object" ? x.mass : x, named = x => x && typeof x === "object" && x.name ? x.name + " " : "";
  const mods = o => Object.entries(o || {}).map(([k, v]) => `${site(k)} ${[].concat(v).map(x => named(x) + (mass(x) > 0 ? "+" : "") + mass(x)).join("/")}`).join(", ") || "none";
  // as the page names them (the search's own list), else as configured
  const modList = kind => { const l = (S.data.modifications || []).filter(m => m.kind === kind); return l.length ? l.map(m => `${modLabel(m)} ${m.mass > 0 ? "+" : ""}${fmtNum(m.mass, 4)}`).join(", ") : null; };
  const rule = e => `cleaves after ${e.cleave_at}${e.restrict ? ", not before " + e.restrict : ""}${e.c_terminal === false ? " (N-terminal)" : ""}`;
  const enzyme = !db.enzyme ? "cleaves after KR, not before P (the default)"
    : Array.isArray(enz.enzymes) && enz.enzymes.length ? enz.enzymes.map(e => typeof e === "string" ? e : rule(e)).join(" + ")
    : enz.cleave_at === "" ? "none (non-specific)" : enz.cleave_at === "$" ? "none (whole proteins)" : rule({ ...enz, cleave_at: enz.cleave_at == null ? "KR" : enz.cleave_at });
  const fasta = String(db.fasta || "").split(/[\\/]/).pop();
  const facts = [
    ["Protein database", fasta || "–"], ["Decoys", db.generate_decoys === false ? "from the database" : `generated (${db.decoy_tag || "rev_"})`],
    ["Enzyme", enzyme],
    ["Missed cleavages", enz.missed_cleavages], ["Peptide length", enz.min_len != null ? `${enz.min_len} to ${enz.max_len}` : null], ["Semi-specific", enz.semi_enzymatic ? "yes" : null],
    ["Fixed modifications", modList("fixed") || mods(db.static_mods)], ["Variable modifications", modList("variable") || mods(db.variable_mods)], ["Labels", modList("label")], ["Max. variable per peptide", db.max_variable_mods],
    ["Precursor tolerance", tol(s.precursor_tol)], ["Fragment tolerance", tol(s.fragment_tol)], ["Precursor charges", s.precursor_charge ? s.precursor_charge.join(" to ") : null],
    ["Isotope errors", s.isotope_errors ? s.isotope_errors.join(" to ") : null], ["Fragment ions", (db.ion_kinds || []).join(", ")], ["Protein groups", s.protein_grouping === false ? "off" : "on"],
    ...(xl ? [["Crosslinker", String(xl.reagent || (xl.mass ? xl.mass + " Da" : "custom")).toUpperCase()], ["Linked residues", xl.residues], ["Crosslink search", xl.backend], ["Precursors", xl.precursors]] : []),
    ...(q.lfq ? [["Label-free", [q.lfq_settings && q.lfq_settings.mbr && q.lfq_settings.mbr.enabled ? "match-between-runs" : "no match-between-runs", q.lfq_settings && q.lfq_settings.normalize ? "normalized" : "", q.lfq_settings && q.lfq_settings.proteins && q.lfq_settings.proteins.maxlfq ? "MaxLFQ" : ""].filter(Boolean).join(", ")]] : []),
    ...(q.tmt ? [["TMT", String(q.tmt)]] : []),
  ].filter(([, v]) => v != null && v !== "");
  host.innerHTML = `<div class="head"><h2>Search settings</h2><span class="sub">XNova ${esc(S.data.xnova)}</span></div>
    ${kvTable(facts)}
    <details style="margin-top:12px"><summary class="muted" style="cursor:pointer;font-size:13px">Every setting (results.json)</summary><pre class="method">${esc(JSON.stringify(s, null, 2))}</pre></details>`;
}

/* ---------- QC over time ---------- */
const QCUI = { metric: null, x: "time", colorBy: "condition", sel: new Set() };
RENDER.qc = sec => {
  orderRuns();
  const avail = qcAvailable();
  if (!avail.length) { sec.innerHTML = `<div class="card glass"><div class="empty">No QC metrics: the results have no per-run tables.</div></div>`; return; }
  if (!QCUI.metric || !avail.some(m => m.key === QCUI.metric)) QCUI.metric = (idMetric() || avail[0]).key;
  const flags = qcFlags(), times = hasTimes();
  sec.innerHTML = `
    <div class="pagehead"><div><h1>QC over acquisition time</h1><p>Each run by when it was measured: drifts, failed runs and outliers stand out against the runs' median. Click a run for its details, or to leave it out.</p></div>
      <div class="right"><select class="input" id="qcmetric">${avail.map(m => `<option value="${m.key}"${m.key === QCUI.metric ? " selected" : ""}>${esc(m.label)}</option>`).join("")}</select>
      <div class="seg" id="qcx"><button data-x="time"${times ? "" : " disabled"} class="${QCUI.x === "time" && times ? "on" : ""}">Time</button><button data-x="order" class="${QCUI.x === "order" || !times ? "on" : ""}">Order</button></div>
      <div class="seg" id="qccolor"><button data-c="condition" class="${QCUI.colorBy === "condition" ? "on" : ""}">Condition</button><button data-c="batch" class="${QCUI.colorBy === "batch" ? "on" : ""}">Batch</button></div></div></div>
    <div class="card glass"><div class="head"><h2 id="qctitle"></h2><span class="sub">band: the runs' median ± ${figStyle("qc-main", { band: 2 }).band} robust SD (1.4826 × MAD of the runs used)</span></div><div id="qcmain"></div></div>
    <div class="card glass"><div class="head"><h2>What stands out</h2><span class="sub">robust z beyond 3.5, drift (Spearman's ρ over the sequence, p &lt; 0.01), and outliers within a condition (Dixon's Q for 3 to 10 samples, Grubbs above)</span></div><div id="qcflags"></div></div>
    ${S.runs.some(r => r.tic && r.tic.length) ? `<div class="card glass"><div class="head"><h2>MS1 total ion current</h2><span class="sub">each run's chromatogram, coloured by condition</span></div><div id="qctic"></div></div>` : ""}
    <div class="card glass"><div class="head"><h2>Every metric, every run</h2><span class="sub">robust z of each metric against the runs used (red above, blue below the median); runs in acquisition order</span></div><div id="qcheat"></div></div>
    <div class="card glass"><div class="head"><h2>Runs</h2><span class="sub">every metric; click a run for its details</span></div><div id="qctable"></div></div>
    ${S.data.diagnostics ? `<div id="qcdiag"></div>` : ""}`;
  sec.querySelector("#qcmetric").onchange = ev => { QCUI.metric = ev.target.value; drawQcMain(sec); };
  sec.querySelectorAll("#qcx button").forEach(b => b.onclick = () => { if (b.disabled) return; QCUI.x = b.dataset.x; sec.querySelectorAll("#qcx button").forEach(x => x.classList.toggle("on", x === b)); drawQcMain(sec); drawTic(sec); });
  sec.querySelectorAll("#qccolor button").forEach(b => b.onclick = () => { QCUI.colorBy = b.dataset.c; sec.querySelectorAll("#qccolor button").forEach(x => x.classList.toggle("on", x === b)); drawQcMain(sec); });
  drawQcMain(sec);
  const fl = sec.querySelector("#qcflags");
  fl.innerHTML = flags.length ? flags.map(f => `<div class="flag"><span class="dot" style="background:${levelColor(f.level)}"></span><span>${esc(f.text)}</span>
      ${f.run != null ? `<span class="t"><button class="btn sm ghost" data-show="${f.metric}" data-run="${f.run}">Show</button>${runSamples(f.run).length ? `<button class="btn sm ghost" data-out="${f.run}">${runIncluded(f.run) ? "Leave out" : "Use"}</button>` : ""}</span>` : `<span class="t"><button class="btn sm ghost" data-show="${f.metric}">Show</button></span>`}</div>`).join("")
    : `<div class="empty">Nothing stands out.</div>`;
  fl.querySelectorAll("[data-show]").forEach(b => b.onclick = () => { QCUI.metric = b.dataset.show; QCUI.sel = new Set(b.dataset.run != null ? [+b.dataset.run] : []); sec.querySelector("#qcmetric").value = QCUI.metric; drawQcMain(sec); sec.querySelector("#qcmain").scrollIntoView({ behavior: "smooth", block: "center" }); });
  fl.querySelectorAll("[data-out]").forEach(b => b.onclick = () => { const r = +b.dataset.out, on = runIncluded(r); for (const i of runSamples(r)) sampleOf(i).include = !on; designChanged("include"); });
  drawTic(sec);
  drawQcHeat(sec, avail);
  drawRunTable(sec, avail);
  drawDiagnostics(sec);
};
function drawQcMain(sec) {
  sec.querySelector("#qctitle").textContent = metric(QCUI.metric).label;
  figure(sec.querySelector("#qcmain"), "qc-main", st => qcSpec(st, QCUI.metric, { x: QCUI.x, colorBy: QCUI.colorBy, height: 380, selected: QCUI.sel }), { band: 2, window: 0 });
}
function drawTic(sec) {
  const host = sec.querySelector("#qctic");
  if (!host) return;
  const runs = S.runs.filter(r => r.tic && r.tic.length > 2);
  const maxT = Math.max(...runs.map(r => r.tic[r.tic.length - 1][0])), maxI = Math.max(...runs.map(r => Math.max(...r.tic.map(p => p[1]))));
  figure(host, "qc-tic", st => {
    const hover = [];
    for (const r of runs) for (let i = 0; i < r.tic.length; i += 3) hover.push({ r, p: r.tic[i] });
    return {
      height: 300,
      x: { type: "linear", domain: [0, maxT * 1.01], label: "Retention time (min)" },
      y: { type: "linear", domain: [0, maxI * 1.05], label: "MS1 TIC" },
      layers: [
        ...runs.map(r => ({ type: "line", points: r.tic, color: runIncluded(r.index) ? runColor(r.index) : cssVar("--faint"), width: runs.length > 60 ? 0.6 : 0.9, opacity: runs.length > 60 ? 0.45 : 0.8 })),
        { type: "points", data: hover, x: d => d.p[0], y: d => d.p[1], fill: () => "transparent", opacity: () => 0, r: () => 1, tip: d => `<b>${esc(d.r.file)}</b><br><span class="m">${esc(runCondition(d.r.index))}</span><br>${fmtNum(d.p[0], 1)} min: ${fmtBig(d.p[1])}`, click: d => openRun(d.r.index) },
      ],
      legend: S.design.conditions.filter(c => runs.some(r => runCondition(r.index) === c.name)).map(c => ({ key: c.name, label: c.name, color: c.color, condition: true })),
      csv: () => runs.flatMap(r => r.tic.map(p => ({ run: r.file, minutes: p[0], tic: p[1] }))),
    };
  });
}
function drawQcHeat(sec, avail) {
  const runs = S.runs.slice().sort((a, b) => a.order - b.order);
  const used = runs.filter(r => runIncluded(r.index));
  const ms = avail.filter(m => !["ms1", "rt_end"].includes(m.key));
  const z = ms.map(m => { const rb = robust(used.map(r => metricValue(r, m)), m.key); return runs.map(r => { const x = metricValue(r, m); return rb && isNum(x) ? (x - rb.med) / rb.spread : NaN; }); });
  figure(sec.querySelector("#qcheat"), "qc-heat", (st, room) => {
    // more runs than columns fit: runs grouped, each column showing its group's most extreme run
    const fit = Math.max(40, Math.floor((room - 260) / 4)), k = runs.length > fit ? Math.ceil(runs.length / fit) : 1;
    const groups = [];
    for (let a = 0; a < runs.length; a += k) groups.push(runs.slice(a, a + k).map((r, t) => a + t));
    const extreme = (i, g) => g.reduce((best, j) => (isNum(z[i][j]) && (!isNum(z[i][best]) || Math.abs(z[i][j]) > Math.abs(z[i][best]))) ? j : best, g[0]);
    const keys = groups.map((g, gi) => String(gi));
    return heatmapSpec(st, {
      rows: ms.map(m => m.key), cols: keys,
      value: (i, j) => z[i][extreme(i, groups[j])], color: v => divergingColor(v, 4),
      rowLabel: key => shortName(metric(key).label),
      colLabel: key => { const g = groups[+key]; return k === 1 ? runs[g[0]].file.replace(/\.(raw|mzml|mzml\.gz|d)$/i, "") : `runs ${g[0] + 1}-${g[g.length - 1] + 1}`; },
      xLabel: k > 1 ? `Runs in acquisition order, ${k} per column (each column shows its most extreme run)` : "Runs, in acquisition order",
      tip: c => { const m = ms[c.i], g = groups[c.j], j = extreme(c.i, g), r = runs[j], x = metricValue(r, m); return `<b>${esc(r.file)}</b>${k > 1 ? ` <span class="m">(the most extreme of runs ${g[0] + 1}-${g[g.length - 1] + 1})</span>` : ""}<br>${esc(m.label)}: <b>${isNum(x) ? m.fmt(x) : "–"}</b>${isNum(z[c.i][j]) ? ` <span class="m">(z ${fmtNum(z[c.i][j], 1)})</span>` : ""}`; },
      click: c => openRun(runs[extreme(c.i, groups[c.j])].index),
      legend: [{ gradient: gradientOf(t => divergingColor(-4 + 8 * t, 4)), min: "−4", max: "+4", label: "robust z against the runs used" }],
      csv: () => runs.map((r, j) => Object.fromEntries([["run", r.file], ...ms.map((m, i) => [m.key + "_z", z[i][j]])])),
    }, room);
  }, { ...HEAT_DEFAULTS, dendrogram: false });
}
function shortName(label) { return label.replace(/ \(.*\)$/, "").replace(" at 1% FDR", ""); }
function drawRunTable(sec, avail) {
  const ms = avail.filter(m => ["psms", "peptides", "proteins", "csms", "crosslinks", "id_rate", "ms2", "precursor_ppm", "fragment_ppm", "rt_shift", "fwhm", "missed_cleavages", "mbr"].includes(m.key));
  const cols = [
    { key: "use", label: "Use", width: "58px", value: r => runIncluded(r.index) ? 1 : 0, html: r => runSamples(r.index).length ? `<label class="switch" title="Use this run in the statistics"><input type="checkbox" data-f="use"${runIncluded(r.index) ? " checked" : ""}><i></i></label>` : "" },
    { key: "order", label: "#", width: "48px", num: true, value: r => r.order },
    { key: "file", label: "Run", width: "minmax(180px, 2fr)", value: r => r.file, cls: "acc" },
    { key: "cond", label: "Condition", width: "minmax(100px, 1fr)", value: r => runCondition(r.index), html: r => `<span class="dot" style="background:${runColor(r.index)}"></span> ${esc(runCondition(r.index))}` },
    { key: "time", label: "Acquired", width: "150px", value: r => r.time, html: r => esc(fmtDate(r.time)), csv: r => r.acquired || "" },
    ...ms.map(m => ({ key: m.key, label: shortLabel(m.key) === m.key ? shortName(m.label) : shortLabel(m.key), width: "minmax(78px, .8fr)", num: true, value: r => metricValue(r, m), html: r => { const x = metricValue(r, m); return isNum(x) ? m.fmt(x) : "–"; }, title: m.label })),
    { key: "flags", label: "Flags", width: "minmax(90px, 1fr)", value: r => qcFlagsOfRun(r.index).length, html: r => qcFlagsOfRun(r.index).map(f => `<span class="pill ${f.level === "bad" ? "bad" : "warn"}">${esc(f.short)}</span>`).join(" ") },
  ];
  const t = new VTable(sec.querySelector("#qctable"), {
    columns: cols, height: Math.min(560, S.runs.length * 34 + 12), sortKey: "order", sortDir: 1, csvName: "runs",
    rowClass: r => runIncluded(r.index) ? "" : "out",
    foot: (n) => `${fmtInt(n)} runs<span class="spacer"></span><button class="btn sm ghost" data-csv>CSV</button>`,
    onClick: r => openRun(r.index),
    onInput: (r, target) => { if (target.dataset.f === "use") { for (const i of runSamples(r.index)) sampleOf(i).include = target.checked; designChanged("include"); } },
  });
  t.setRows(S.runs);
}

/* ---------- proteins ---------- */
const PROT = { q: "", organism: "", quantified: false, changed: false, table: null };
RENDER.proteins = sec => {
  const T = S.data.proteins, n = tableLength(T);
  if (!n) { sec.innerHTML = `<div class="card glass"><div class="empty">No protein table in these results.</div></div>`; return; }
  const prot = col(T, "protein"), grp = col(T, "group"), q = col(T, "q"), pep = col(T, "peptides"), upep = col(T, "unique_peptides"), psms = col(T, "psms"), cov = col(T, "coverage"), members = col(T, "members");
  const mw = col(T, "mw"), pI = col(T, "pi"), theo = col(T, "theoretical_peptides");
  const ds = proteinDataset(), cmp = activeComparison(), res = cmp && (dataset(cmp.dataset) || {}).level === "protein" ? compareResult(cmp) : null;
  const rowOf = ds ? new Map(ds.ids.map((id, i) => [id, i])) : new Map();
  const leadRow = ds ? new Map(ds.protein.map((p, i) => [p, i])) : new Map();
  const quantRow = i => rowOf.has(grp[i]) ? rowOf.get(grp[i]) : rowOf.has(prot[i]) ? rowOf.get(prot[i]) : leadRow.get(prot[i]);
  const rows = Array.from({ length: n }, (_, i) => ({ i, qr: ds ? quantRow(i) : undefined }));
  const organisms = [...new Set(prot.map(organismOf).filter(Boolean))].sort();
  sec.innerHTML = `
    <div class="pagehead"><div><h1>Proteins</h1><p>${fmtInt(n)} protein groups at 1% FDR${ds ? `, ${fmtInt(ds.n)} quantified (${esc(ds.label)})` : ""}.${res && res.ok ? ` Changes: ${esc(comparisonName(cmp))}.` : ""}</p></div></div>
    <div class="card glass">
      <div class="row" style="margin-bottom:12px">
        <input class="input" id="pq" placeholder="Gene, accession or description; several with commas; /regex/" style="width:min(420px,100%)" value="${esc(PROT.q)}">
        ${organisms.length > 1 ? `<select class="input" id="porg"><option value="">Every organism</option>${organisms.map(o => `<option${o === PROT.organism ? " selected" : ""}>${esc(o)}</option>`).join("")}</select>` : ""}
        ${ds ? `<label class="check"><input type="checkbox" id="pquant"${PROT.quantified ? " checked" : ""}> Quantified</label>` : ""}
        ${res && res.ok ? `<label class="check"><input type="checkbox" id="pchanged"${PROT.changed ? " checked" : ""}> Changed in ${esc(comparisonName(cmp))}</label>` : ""}
      </div>
      <div id="ptable"></div></div>`;
  const cols = [
    { key: "gene", label: "Gene", width: "minmax(90px, .8fr)", value: r => geneOf(prot[r.i]), html: r => `<b>${esc(geneOf(prot[r.i]))}</b>` },
    { key: "acc", label: "Protein", width: "minmax(100px, .9fr)", value: r => accession(prot[r.i]), cls: "acc", html: r => esc(accession(prot[r.i])) + (members[r.i] > 1 ? ` <span class="faint">+${members[r.i] - 1}</span>` : "") },
    { key: "desc", label: "Description", width: "minmax(180px, 2.4fr)", value: r => info(prot[r.i]).description, html: r => `<span title="${esc(info(prot[r.i]).description)}">${esc(info(prot[r.i]).description)}</span>` },
    ...(organisms.length > 1 ? [{ key: "org", label: "Organism", width: "minmax(90px, 1fr)", value: r => organismOf(prot[r.i]) }] : []),
    { key: "q", label: "q-value", width: "84px", num: true, value: r => q[r.i], html: r => fmtP(q[r.i]) },
    { key: "pep", label: "Peptides", width: "78px", num: true, value: r => pep[r.i], html: r => `${fmtInt(pep[r.i])}${upep && upep[r.i] !== pep[r.i] ? ` <span class="faint">(${fmtInt(upep[r.i])})</span>` : ""}` },
    { key: "psms", label: "PSMs", width: "70px", num: true, value: r => psms[r.i], html: r => fmtInt(psms[r.i]) },
    ...(cov ? [{ key: "cov", label: "Coverage", width: "118px", value: r => cov[r.i], html: r => isNum(cov[r.i]) ? `<span class="bar"><i style="width:${Math.min(100, cov[r.i])}%"></i></span> ${fmtNum(cov[r.i], 0)}%` : "–", csv: r => cov[r.i] }] : []),
    ...(mw ? [{ key: "mw", label: "MW (kDa)", width: "84px", num: true, value: r => mw[r.i], html: r => isNum(mw[r.i]) ? fmtNum(mw[r.i], 1) : "–", csv: r => mw[r.i],
      title: "Molecular weight of the group's first protein in kDa, from its sequence: average masses, no modifications (as UniProt gives it)" }] : []),
    ...(pI ? [{ key: "pi", label: "pI", width: "58px", num: true, value: r => pI[r.i], html: r => isNum(pI[r.i]) ? fmtNum(pI[r.i], 2) : "–", csv: r => pI[r.i],
      title: "Isoelectric point of the group's first protein, from its sequence (Bjellqvist's pK values, as ExPASy's Compute pI/Mw)" }] : []),
    ...(theo ? [{ key: "theo", label: "Theoretical peptides", width: "92px", num: true, value: r => theo[r.i], html: r => isNum(theo[r.i]) ? fmtInt(theo[r.i]) : "–", csv: r => theo[r.i],
      title: "Theoretical peptides of the group's first protein: its digest by the search's enzyme with no missed cleavage, at the search's peptide lengths, each sequence once" }] : []),
    ...(ds ? [{ key: "nq", label: "Quantified", width: "92px", num: true, value: r => r.qr == null ? NaN : quantCount(ds, r.qr), html: r => r.qr == null ? "–" : `${quantCount(ds, r.qr)}/${ds.m}` }] : []),
    ...(res && res.ok ? [
      { key: "fc", label: "log2 FC", width: "78px", num: true, value: r => r.qr == null ? NaN : res.fc[r.qr], html: r => r.qr == null ? "–" : fmtNum(res.fc[r.qr], 2) },
      { key: "cq", label: "q (test)", width: "84px", num: true, value: r => r.qr == null ? NaN : res.q[r.qr], html: r => r.qr == null ? "–" : fmtP(res.q[r.qr]) },
      { key: "chg", label: "Change", width: "80px", value: r => r.qr == null ? 0 : res.call[r.qr], html: r => r.qr == null ? "" : callPill(res.call[r.qr]) },
    ] : []),
  ];
  PROT.table = new VTable(sec.querySelector("#ptable"), {
    id: "proteins", columns: cols, height: Math.max(360, innerHeight - 280), sortKey: res && res.ok ? "cq" : "psms", sortDir: res && res.ok ? 1 : -1, csvName: "proteins",
    foot: (shown, total) => `${fmtInt(shown)} of ${fmtInt(total)} protein groups<span class="spacer"></span><button class="btn sm ghost" data-csv>CSV</button>`,
    onClick: r => openProtein(prot[r.i], r.i),
  });
  const apply = () => {
    const match = textMatcher(PROT.q);
    PROT.table.setRows(rows.filter(r => {
      const id = prot[r.i];
      if (PROT.organism && organismOf(id) !== PROT.organism) return false;
      if (PROT.quantified && r.qr == null) return false;
      if (PROT.changed && (r.qr == null || !res || !res.call[r.qr])) return false;
      return !match || match(geneOf(id), accession(id), info(id).description, grp[r.i]);
    }));
  };
  sec.querySelector("#pq").addEventListener("input", debounce(ev => { PROT.q = ev.target.value; apply(); }, 150));
  const org = sec.querySelector("#porg"); if (org) org.onchange = () => { PROT.organism = org.value; apply(); };
  const qn = sec.querySelector("#pquant"); if (qn) qn.onchange = () => { PROT.quantified = qn.checked; apply(); };
  const ch = sec.querySelector("#pchanged"); if (ch) ch.onchange = () => { PROT.changed = ch.checked; apply(); };
  apply();
};
/* a matcher for a search box: words or comma-separated terms (all must match), or /regex/ */
function textMatcher(text) {
  const t = String(text || "").trim();
  if (!t) return null;
  const m = t.match(/^\/(.+)\/(i?)$/);
  if (m) { try { const re = new RegExp(m[1], m[2] || "i"); return (...fields) => fields.some(f => re.test(String(f || ""))); } catch (e) { return null; } }
  const terms = t.toLowerCase().split(/[,;]+/).map(s => s.trim()).filter(Boolean);
  if (terms.length > 1) return (...fields) => { const hay = fields.join(" ").toLowerCase(); return terms.some(term => hay.includes(term)); };
  const words = t.toLowerCase().split(/\s+/);
  return (...fields) => { const hay = fields.join(" ").toLowerCase(); return words.every(w => hay.includes(w)); };
}
function callPill(c) { return c > 0 ? `<span class="st up">Up</span>` : c < 0 ? `<span class="st down">Down</span>` : `<span class="st ns">–</span>`; }
function quantCount(ds, row) { let n = 0; for (let j = 0; j < ds.m; j++) if (isNum(ds.log2[row * ds.m + j])) n++; return n; }

/* ---------- peptides ---------- */
const PEP = { q: "", mods: false, table: null };
RENDER.peptides = sec => {
  const T = S.data.peptides, n = tableLength(T);
  if (!n) { sec.innerHTML = `<div class="card glass"><div class="empty">No peptide table in these results.</div></div>`; return; }
  const pep = col(T, "peptide"), prot = col(T, "protein"), charges = col(T, "charges"), mc = col(T, "missed_cleavages"), psms = col(T, "psms"), q = col(T, "q"), score = col(T, "score"), rt = col(T, "rt"), mz = col(T, "mz"), seq = col(T, "sequence"), start = col(T, "start");
  const len = col(T, "length"), vmods = col(T, "variable_mods"), fmods = col(T, "fixed_mods");
  sec.innerHTML = `
    <div class="pagehead"><div><h1>Peptides</h1><p>${fmtInt(n)} peptides at 1% FDR; modified residues in colour.</p></div></div>
    <div class="card glass"><div class="row" style="margin-bottom:12px">
      <input class="input" id="peq" placeholder="Sequence, gene or protein; /regex/" style="width:min(420px,100%)" value="${esc(PEP.q)}">
      <label class="check"><input type="checkbox" id="pemods"${PEP.mods ? " checked" : ""}> Modified only</label></div><div id="petable"></div></div>`;
  const quant = col(T, "quant");
  const cols = [
    { key: "pep", label: "Peptide", width: "minmax(220px, 2.6fr)", value: r => pep[r], html: r => peptideHtml(pep[r]), csv: r => pep[r] },
    { key: "gene", label: "Protein", width: "minmax(110px, 1fr)", value: r => geneOf(prot[r]), html: r => `<b>${esc(geneOf(prot[r]))}</b> <span class="faint mono">${esc(accession(prot[r]))}</span>` },
    { key: "start", label: "Position", width: "76px", num: true, value: r => start ? start[r] : NaN, html: r => start && isNum(start[r]) ? fmtInt(start[r]) : "–" },
    { key: "z", label: "Charges", width: "70px", value: r => charges[r] },
    { key: "mc", label: "Missed", width: "62px", num: true, value: r => mc[r] },
    ...(len ? [{ key: "len", label: "Residues", width: "70px", num: true, value: r => len[r], title: "The peptide's length: its residues" }] : []),
    ...(vmods ? [{ key: "vmods", label: "Variable mods", width: "70px", num: true, value: r => vmods[r],
      title: `Variable modifications on the peptide: ${modNames("variable") || "the search's variable ones"}, and any other it carries (a crosslinker's monolink); labels are not counted` }] : []),
    ...(fmods ? [{ key: "fmods", label: "Fixed mods", width: "70px", num: true, value: r => fmods[r],
      title: `Fixed modifications on the peptide: ${modNames("fixed") || "the search's static ones"}` }] : []),
    { key: "psms", label: "PSMs", width: "64px", num: true, value: r => psms[r], html: r => fmtInt(psms[r]) },
    { key: "q", label: "q-value", width: "84px", num: true, value: r => q[r], html: r => fmtP(q[r]) },
    { key: "score", label: "Score", width: "70px", num: true, value: r => score[r], html: r => fmtNum(score[r], 1) },
    { key: "rt", label: "RT (min)", width: "72px", num: true, value: r => rt[r], html: r => fmtNum(rt[r], 2) },
    { key: "mz", label: "m/z", width: "86px", num: true, value: r => mz[r], html: r => fmtNum(mz[r], 4) },
    ...(quant ? [{ key: "quant", label: "Quant", width: "64px", value: r => quant[r] ? 1 : 0, csv: r => quant[r],
      title: "Whether the peptide's quantity counts for a protein's (label-free: the protein quantities' peptides, by the search's uniqueness rule; TMT: a PSM TMT-Integrator used)",
      html: r => quant[r] ? `<span class="okmark" title="Counts for ${esc(quant[r].split(";").map(p => geneOf(p) + " " + accession(p)).join(", "))}">✓</span>` : `<span class="faint" title="Not in a protein's quantity">–</span>` }] : []),
  ];
  PEP.table = new VTable(sec.querySelector("#petable"), {
    id: "peptides", columns: cols, height: Math.max(360, innerHeight - 280), sortKey: "psms", sortDir: -1, csvName: "peptides",
    foot: (shown, total) => `${fmtInt(shown)} of ${fmtInt(total)} peptides<span class="spacer"></span><button class="btn sm ghost" data-csv>CSV</button>`,
    onClick: r => openPeptide(r),
  });
  const all = Array.from({ length: n }, (_, i) => i);
  const apply = () => {
    const match = textMatcher(PEP.q);
    PEP.table.setRows(all.filter(r => (!PEP.mods || pep[r] !== seq[r]) && (!match || match(pep[r], seq[r], geneOf(prot[r]), prot[r]))));
  };
  sec.querySelector("#peq").addEventListener("input", debounce(ev => { PEP.q = ev.target.value; apply(); }, 150));
  sec.querySelector("#pemods").onchange = ev => { PEP.mods = ev.target.checked; apply(); };
  apply();
};

/* ---------- crosslinks ---------- */
const XL = { q: "", type: "", conf: "", table: null };
RENDER.crosslinks = sec => {
  const T = S.data.crosslinks, n = tableLength(T);
  if (!n) { sec.innerHTML = `<div class="card glass"><div class="empty">No crosslinks in these results.</div></div>`; return; }
  const c = name => col(T, name);
  const q = c("q"), type = c("type"), conf = c("confidence"), csms = c("csms"), score = c("score"), pa = c("protein_a"), pb = c("protein_b"), sa = c("site_a"), sb = c("site_b"), seq = c("sequence"), files = c("files"), topo = c("topology");
  const types = [...new Set(type)].filter(Boolean), confs = [...new Set(conf)].filter(Boolean);
  const at1 = q.filter(x => x <= 0.01).length;
  const byType = types.map(t => [t, type.filter((x, i) => x === t && q[i] <= 0.01).length]);
  sec.innerHTML = `
    <div class="pagehead"><div><h1>Crosslinks</h1><p>${fmtInt(n)} unique crosslinks reported, ${fmtInt(at1)} at 1% FDR.</p></div></div>
    <div class="kpis">${byType.map(([t, k]) => `<div class="kpi glass"><div class="label">${esc(t)}</div><div class="val">${fmtInt(k)}</div><div class="sub">at 1% FDR</div></div>`).join("")}
      <div class="kpi glass"><div class="label">Protein pairs</div><div class="val">${fmtInt(new Set(pa.map((a, i) => q[i] <= 0.01 ? [a, pb[i]].sort().join("|") : null).filter(Boolean)).size)}</div><div class="sub">at 1% FDR</div></div></div>
    <div class="grid g2"><div class="card glass"><div class="head"><h2>Crosslinks per protein pair</h2><span class="sub">at 1% FDR, the 25 with most</span></div><div id="xlpairs"></div></div>
      <div class="card glass"><div class="head"><h2>CSMs per run</h2><span class="sub">at 1% FDR</span></div><div id="xlruns"></div></div></div>
    <div class="card glass"><div class="row" style="margin-bottom:12px">
      <input class="input" id="xq" placeholder="Protein, gene, site (K123) or sequence; /regex/" style="width:min(420px,100%)" value="${esc(XL.q)}">
      <select class="input" id="xtype"><option value="">Every type</option>${types.map(t => `<option${t === XL.type ? " selected" : ""}>${esc(t)}</option>`).join("")}</select>
      ${confs.length > 1 ? `<select class="input" id="xconf"><option value="">Every confidence</option>${confs.map(t => `<option${t === XL.conf ? " selected" : ""}>${esc(t)}</option>`).join("")}</select>` : ""}
      </div><div id="xtable"></div></div>`;
  // pairs
  const pairCount = new Map();
  pa.forEach((a, i) => { if (q[i] > 0.01) return; const k = a === pb[i] ? geneOf(a) : [geneOf(a), geneOf(pb[i])].sort().join(" – "); pairCount.set(k, (pairCount.get(k) || 0) + 1); });
  const top = [...pairCount.entries()].sort((a, b) => b[1] - a[1]).slice(0, 25);
  figure(sec.querySelector("#xlpairs"), "xl-pairs", st => ({
    height: Math.max(220, top.length * 20 + 40),
    x: { type: "linear", domain: [0, Math.max(1, ...top.map(t => t[1])) * 1.05], label: "Unique crosslinks" },
    y: { type: "band", domain: top.map(t => t[0]), padding: 0.25 },
    layers: [{ type: "bars", data: top, x: t => t[0], y: t => t[1], fill: t => t[0].includes(" – ") ? cssVar("--accent-2") : cssVar("--accent"), tip: t => `<b>${esc(t[0])}</b><br>${fmtInt(t[1])} crosslinks`, click: t => { XL.q = t[0].split(" – ")[0]; sec.querySelector("#xq").value = XL.q; apply(); } }],
    legend: [{ key: "intra", label: "within a protein", color: cssVar("--accent") }, { key: "inter", label: "between proteins", color: cssVar("--accent-2") }],
    csv: () => top.map(t => ({ pair: t[0], crosslinks: t[1] })),
  }));
  orderRuns();
  const runs = S.runs.slice().sort((a, b) => a.order - b.order);
  figure(sec.querySelector("#xlruns"), "xl-runs", st => ({
    height: 300,
    size: (avail, s2) => ({ width: bandWidth(runs.length, avail, 18), height: s2.height || 300 }),
    x: { type: "band", domain: runs.map(r => r.file), padding: 0.3, labels: f => f.replace(/\.(raw|mzml|mzml\.gz|d)$/i, ""), labelChars: 30, hide: runs.length > 800 },
    y: { type: "linear", domain: [0, Math.max(1, ...runs.map(r => r.metrics.csms || 0)) * 1.08], label: "CSMs" },
    layers: [{ type: "bars", data: runs, x: r => r.file, y: r => r.metrics.csms || 0, fill: r => runColor(r.index), opacity: r => runIncluded(r.index) ? 1 : 0.35, tip: r => `<b>${esc(r.file)}</b><br>${fmtInt(r.metrics.csms)} CSMs, ${fmtInt(r.metrics.crosslinks)} crosslinks`, click: r => openRun(r.index) }],
    csv: () => runs.map(r => ({ run: r.file, csms: r.metrics.csms, crosslinks: r.metrics.crosslinks })),
  }));
  // each crosslink's row of the residue-pair quantities (as its details find it)
  const xlds = S.datasets.find(d => d.level === "residue_pair");
  const xlrow = xlds ? new Map(xlds.ids.map((id, k) => [id, k])) : null;
  const site1 = v => String(v || "").replace(/[^0-9;]/g, "").split(";")[0];
  const xlq = xlrow ? r => { const x = xlrow.get(`${pa[r]}:${site1(sa[r])} - ${pb[r]}:${site1(sb[r])}`); return x != null ? x : xlrow.get(`${pb[r]}:${site1(sb[r])} - ${pa[r]}:${site1(sa[r])}`); } : null;
  const cols = [
    { key: "conf", label: "Confidence", width: "92px", value: r => conf[r], html: r => conf[r] ? `<span class="pill ${conf[r] === "High" ? "ok" : conf[r] === "Medium" ? "info" : "warn"}">${esc(conf[r])}</span>` : "" },
    { key: "q", label: "q-value", width: "80px", num: true, value: r => q[r], html: r => fmtP(q[r]) },
    { key: "type", label: "Type", width: "minmax(90px, .7fr)", value: r => type[r] },
    { key: "a", label: "Protein A", width: "minmax(120px, 1fr)", value: r => geneOf(pa[r]) + sa[r], html: r => `<b>${esc(geneOf(pa[r]))}</b> ${esc(sa[r])}` },
    { key: "b", label: "Protein B", width: "minmax(120px, 1fr)", value: r => geneOf(pb[r]) + sb[r], html: r => `<b>${esc(geneOf(pb[r]))}</b> ${esc(sb[r])}` },
    { key: "seq", label: "Peptides", width: "minmax(240px, 2.6fr)", value: r => seq[r], cls: "acc" },
    { key: "csms", label: "CSMs", width: "64px", num: true, value: r => csms[r], html: r => fmtInt(csms[r]) },
    { key: "score", label: "Score", width: "70px", num: true, value: r => score[r], html: r => fmtNum(score[r], 1) },
    { key: "files", label: "Runs", width: "58px", num: true, value: r => files[r] },
    ...(topo ? [{ key: "topo", label: "Topology", width: "84px", value: r => topo[r] }] : []),
    ...(xlq ? [{ key: "nq", label: "Quantified", width: "92px", num: true, value: r => xlq(r) == null ? NaN : quantCount(xlds, xlq(r)), html: r => xlq(r) == null ? "–" : `${quantCount(xlds, xlq(r))}/${xlds.m}`, title: "Samples with a quantity of its residue pair (label-free crosslink quantification)" }] : []),
  ];
  XL.table = new VTable(sec.querySelector("#xtable"), {
    columns: cols, height: Math.max(360, innerHeight - 300), sortKey: "q", sortDir: 1, csvName: "crosslinks",
    foot: (shown, total) => `${fmtInt(shown)} of ${fmtInt(total)} crosslinks<span class="spacer"></span><button class="btn sm ghost" data-csv>CSV</button>`,
    onClick: r => openCrosslink(r),
  });
  const all = Array.from({ length: n }, (_, i) => i);
  const apply = () => {
    const match = textMatcher(XL.q);
    XL.table.setRows(all.filter(r => (!XL.type || type[r] === XL.type) && (!XL.conf || conf[r] === XL.conf) && (!match || match(geneOf(pa[r]), geneOf(pb[r]), pa[r], pb[r], sa[r], sb[r], seq[r]))));
  };
  sec.querySelector("#xq").addEventListener("input", debounce(ev => { XL.q = ev.target.value; apply(); }, 150));
  sec.querySelector("#xtype").onchange = ev => { XL.type = ev.target.value; apply(); };
  const xc = sec.querySelector("#xconf"); if (xc) xc.onchange = () => { XL.conf = xc.value; apply(); };
  apply();
};
