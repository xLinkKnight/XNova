/* The search's diagnostics on the QC page (sage.exe works them out when it
   writes the page, from the match table): the scores of the rank-1 targets
   and decoys, the mass errors of the targets at 1% (overall, per run, against
   m/z), where they fall in RT x m/z, their charges, lengths and missed
   cleavages, and the search's steps and times from its log. */

const DIAGUI = { errors: "precursor" };
function drawDiagnostics(sec) {
  const D = S.data.diagnostics, host = sec.querySelector("#qcdiag");
  if (!D || !host) return;
  const unit = D.unit, pct = (a, b) => b ? `${fmtNum(100 * a / b, 1)}%` : "–";
  const cal = (S.data.qc && Array.isArray(S.data.qc.mass_calibration)) ? S.data.qc.mass_calibration : [];
  const steps = D.steps || [], total = D.total_seconds || steps.reduce((a, s) => a + s[1], 0);
  host.innerHTML = `<div class="pagehead" style="margin-top:22px"><div><h1>Search diagnostics</h1><p>How the search went, from <code>${esc(D.source)}</code>: ${fmtInt(D.targets)} rank-1 target and ${fmtInt(D.decoys)} decoy ${unit}${D.stride > 1 ? ` (every ${D.stride}th row of a very large table)` : ""}; ${fmtInt(D.accepted)} targets at ${fmtNum(100 * D.q, 0)}% FDR (spectrum q-value), ${pct(D.accepted, D.targets)} of them.</p></div></div>
    ${steps.length ? `<div class="card glass"><div class="head"><h2>The search's steps</h2><span class="sub">from its log · ${esc(fmtDuration(total / 60))} in all</span></div><div class="steps">${steps.map(([name, s], k) => `<div class="step" style="flex:${Math.max(s, total * 0.04)};background:${PALETTE[k % PALETTE.length]}" title="${esc(name)}: ${s >= 90 ? fmtDuration(s / 60) : fmtNum(s, 1) + " s"}"><b>${esc(name)}</b><span>${s >= 90 ? esc(fmtDuration(s / 60)) : fmtNum(s, 1) + " s"}</span></div>`).join("")}</div></div>` : ""}
    <div class="grid g2"><div class="card glass"><div class="head"><h2>Scores</h2><span class="sub">${esc(D.score)}, rank-1 targets and decoys</span></div><div id="dgscore"></div></div>
      <div class="card glass"><div class="head"><h2>Precursor mass error</h2><span class="sub">targets at ${fmtNum(100 * D.q, 0)}%${cal.length ? "; after the search's recalibration" : ""}</span></div><div id="dgppm"></div></div></div>
    <div class="grid g2"><div class="card glass"><div class="head"><h2>Mass error per run</h2><span class="sub">median ± MAD (× 1.4826)</span>${D.fragment_ppm ? `<div class="right"><div class="seg" id="dgwhich"><button data-w="precursor">Precursor</button><button data-w="fragment">Fragments</button></div></div>` : ""}</div><div id="dgruns"></div></div>
      <div class="card glass"><div class="head"><h2>Mass error against m/z</h2><span class="sub">targets at ${fmtNum(100 * D.q, 0)}%, log density</span></div><div id="dgppmmz"></div></div></div>
    <div class="grid g2"><div class="card glass"><div class="head"><h2>Identifications in RT × m/z</h2><span class="sub">targets at ${fmtNum(100 * D.q, 0)}%, every run, log density</span></div><div id="dgrtmz"></div></div>
      <div class="card glass"><div class="head"><h2>Charges, lengths, missed cleavages</h2><span class="sub">targets at ${fmtNum(100 * D.q, 0)}%</span></div><div id="dgcounts"></div></div></div>
    ${cal.length ? `<div class="card glass"><div class="head"><h2>Recalibration</h2><span class="sub">what the search took off each run's masses</span></div><div id="dgcal"></div></div>` : ""}`;
  const centers = h => h.target.map((_, k) => h.lo + (k + 0.5) * (h.hi - h.lo) / h.target.length);
  // scores: two histograms
  const sc = D.scores, xs = centers(sc);
  figure(host.querySelector("#dgscore"), "diag-scores", st => ({
    title: "Scores of targets and decoys", height: 260,
    x: { type: "linear", domain: [sc.lo, sc.hi], label: D.score }, y: { type: "linear", domain: [0, Math.max(1, ...sc.target, ...sc.decoy) * 1.08], label: unit },
    layers: [{ type: "line", points: xs.map((x, k) => [x, sc.target[k]]), color: cssVar("--accent"), area: true, areaOpacity: 0.16, base: 0, tip: p => `targets: ${fmtInt(p[1])} at ${fmtNum(p[0], 2)}` },
      { type: "line", points: xs.map((x, k) => [x, sc.decoy[k]]), color: cssVar("--info"), area: true, areaOpacity: 0.16, base: 0, tip: p => `decoys: ${fmtInt(p[1])} at ${fmtNum(p[0], 2)}` }],
    legend: [{ label: "targets", color: cssVar("--accent") }, { label: "decoys", color: cssVar("--info") }],
    csv: () => xs.map((x, k) => ({ score: x, targets: sc.target[k], decoys: sc.decoy[k] })),
  }));
  // precursor error histogram (and fragments)
  const pp = D.precursor_ppm, fp = D.fragment_ppm;
  if (pp) figure(host.querySelector("#dgppm"), "diag-ppm", st => ({
    title: "Precursor mass error", height: 260,
    x: { type: "linear", domain: [pp.lo, pp.hi], label: "ppm" }, y: { type: "linear", domain: [0, Math.max(1, ...pp.target) * 1.08], label: unit },
    layers: [{ type: "line", points: centers(pp).map((x, k) => [x, pp.target[k]]), color: cssVar("--accent"), area: true, areaOpacity: 0.16, base: 0, tip: p => `${fmtInt(p[1])} at ${fmtNum(p[0], 2)} ppm` }],
    csv: () => centers(pp).map((x, k) => ({ ppm: x, count: pp.target[k] })),
  }));
  // per run: median and MAD
  const runs = (D.runs || []).map(r => { const i = S.runs.findIndex(x => x.file === r.file); return { ...r, i, label: i >= 0 && runSamples(i).length === 1 ? S.samples[runSamples(i)[0]].name : r.file.replace(/\.[^.]+$/, ""), cond: i >= 0 ? runCondition(i) : "" }; });
  const drawRuns = () => {
    const which = D.fragment_ppm ? DIAGUI.errors : "precursor", color = which === "fragment" ? cssVar("--accent-2") : cssVar("--accent");
    const rs = runs.filter(r => r[which]);
    if (!rs.length) return;
    host.querySelectorAll("#dgwhich button").forEach(b => b.classList.toggle("on", b.dataset.w === which));
    figure(host.querySelector("#dgruns"), "diag-runs", st => ({
      title: `${which === "fragment" ? "Fragment" : "Precursor"} mass error per run`, height: 260, size: (avail, s2) => ({ width: bandWidth(rs.length, avail, 26), height: s2.height || 260 }),
      x: { type: "band", domain: rs.map(r => r.label), padding: 0.3, labelChars: 18 },
      y: { type: "linear", domain: extent(rs.flatMap(r => [r[which][0] - r[which][1], r[which][0] + r[which][1]]).concat([0]), 0.12), label: "ppm" },
      layers: [{ type: "hline", value: 0, color: cssVar("--axis"), dash: "3 3" },
        ...rs.map(r => ({ type: "line", points: [[r.label, r[which][0] - r[which][1]], [r.label, r[which][0] + r[which][1]]], color, width: 1.6 })),
        { type: "points", data: rs, x: r => r.label, y: r => r[which][0], fill: r => r.cond ? conditionColor(r.cond) : color, r: () => 1.3,
          tip: r => `<b>${esc(r.label)}</b>${r.cond ? ` · ${esc(r.cond)}` : ""}<br>precursor ${fmtNum(r.precursor[0], 2)} ± ${fmtNum(r.precursor[1], 2)} ppm${r.fragment ? `<br>fragments ${fmtNum(r.fragment[0], 2)} ± ${fmtNum(r.fragment[1], 2)} ppm` : ""}<br>${fmtInt(r.n)} ${unit}`, click: r => r.i >= 0 && openRun(r.i) }],
      csv: () => runs.map(r => ({ run: r.file, sample: r.label, matches: r.n, precursor_median: r.precursor[0], precursor_mad: r.precursor[1], fragment_median: r.fragment ? r.fragment[0] : "", fragment_mad: r.fragment ? r.fragment[1] : "" })),
    }));
  };
  host.querySelectorAll("#dgwhich button").forEach(b => b.onclick = () => { DIAGUI.errors = b.dataset.w; drawRuns(); });
  drawRuns();
  // density maps
  const densitySpec = (d, title, xl, yl, key) => {
    if (!d) return null;
    const top = Math.max(1, ...d.counts), ny = d.ny, nx = d.nx;
    const at = (lo, hi, n, k) => lo + (k + 0.5) * (hi - lo) / n;
    const every = n => Math.max(1, Math.round(n / 6));
    return st => ({
      title, height: 300,
      x: { type: "band", domain: [...Array(nx).keys()], padding: 0, labels: k => k % every(nx) === 0 ? fmtNum(at(d.x[0], d.x[1], nx, k), 0) : "", label: xl, noAxis: true },
      y: { type: "band", domain: [...Array(ny).keys()], padding: 0, labels: k => k % every(ny) === 0 ? fmtNum(at(d.y[0], d.y[1], ny, ny - 1 - k), d.y[1] - d.y[0] < 30 ? 1 : 0) : "", label: yl },
      layers: [{ type: "heat", rows: ny, cols: nx, value: (i, j) => { const c = d.counts[(ny - 1 - i) * nx + j]; return c ? Math.log10(c + 1) / Math.log10(top + 1) : NaN; }, color: v => sequentialColor(v),
        rowKey: i => i, colKey: j => j, tip: ({ i, j }) => `${xl} ${fmtNum(at(d.x[0], d.x[1], nx, j), 2)} · ${yl} ${fmtNum(at(d.y[0], d.y[1], ny, ny - 1 - i), 2)}<br>${fmtInt(d.counts[(ny - 1 - i) * nx + j])} ${unit}` }],
      legend: [{ gradient: gradientOf(t => sequentialColor(t)), min: "1", max: fmtInt(top), label: `${unit} per bin (log)` }],
      csv: () => d.counts.map((c, k) => ({ [key[0]]: at(d.x[0], d.x[1], nx, k % nx), [key[1]]: at(d.y[0], d.y[1], ny, Math.floor(k / nx)), count: c })).filter(r => r.count),
    });
  };
  const rtmz = densitySpec(D.rt_mz, "Identifications in RT × m/z", "RT (min)", "m/z", ["rt", "mz"]);
  if (rtmz) figure(host.querySelector("#dgrtmz"), "diag-rtmz", rtmz);
  const ppmmz = densitySpec(D.ppm_mz, "Mass error against m/z", "m/z", "ppm", ["mz", "ppm"]);
  if (ppmmz) figure(host.querySelector("#dgppmmz"), "diag-ppmmz", ppmmz);
  // charges, lengths, missed cleavages
  const counts = [["charge", D.charges, "z"], ["length", D.lengths, "residues"], ["missed", D.missed, "missed cleavages"]].filter(([, m]) => m && Object.keys(m).length);
  const box = host.querySelector("#dgcounts");
  box.innerHTML = `<div class="grid g3" style="gap:8px">${counts.map(([k]) => `<div id="dgc-${k}"></div>`).join("")}</div>`;
  for (const [k, m, label] of counts) {
    const keys = Object.keys(m).map(Number).sort((a, b) => a - b), n = keys.reduce((a, x) => a + m[x], 0);
    figure(box.querySelector("#dgc-" + k), "diag-" + k, st => ({
      title: label, height: 220, x: { type: "band", domain: keys.map(String), padding: 0.2, label }, y: { type: "linear", domain: [0, Math.max(...keys.map(x => m[x])) * 1.08], label: unit },
      layers: [{ type: "bars", data: keys, x: x => String(x), y: x => m[x], fill: () => cssVar("--accent"), tip: x => `${label} ${x}: ${fmtInt(m[x])} (${fmtNum(100 * m[x] / n, 1)}%)` }],
      csv: () => keys.map(x => ({ [k]: x, count: m[x] })),
    }));
  }
  if (cal.length) {
    new VTable(host.querySelector("#dgcal"), {
      columns: Object.keys(cal[0]).map(key => ({ key, label: key.replace(/_/g, " "), width: key === "file" ? "minmax(200px, 2fr)" : "minmax(90px, 1fr)", num: typeof cal[0][key] === "number", value: r => r[key], html: r => typeof r[key] === "number" ? fmtSig(r[key], 4) : esc(r[key]) })),
      height: Math.min(300, cal.length * 30 + 10), rowHeight: 30, foot: n => `${fmtInt(n)} runs`,
    }).setRows(cal);
  }
}
