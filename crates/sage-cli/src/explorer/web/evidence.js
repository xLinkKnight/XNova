/* Evidence: a peptide's PSMs and a crosslink's CSMs, and each one's spectrum
   in its raw data (its precursor, the chromatogram of its isotopes, its ion
   mobility peak, its annotated MS2). XNova serves this page when its Results
   explorer button opens it, and reads the search's matches and runs for it;
   the spectra are the raw-data viewer's match card, in a frame. A page opened
   from its file shows no spectra. */

/* XNova's local server, when it serves this page: the session's token and
   this explorer's number, from the page's own address */
const XN = (() => {
  const m = location.protocol === "http:" && location.pathname.match(/^\/explorer\/([0-9a-f]{32})\/(\d+)\//);
  return m ? { token: m[1], explorer: m[2] } : null;
})();

async function xnApi(path, body) {
  const opts = { method: body ? "POST" : "GET", headers: { "X-XNova-Token": XN.token } };
  if (body) { opts.headers["Content-Type"] = "application/json"; opts.body = JSON.stringify(body); }
  let r;
  try { r = await fetch("/api/" + path, opts); }
  catch (e) { throw new Error("XNova does not answer: keep XNova open while you use this page, or open the results explorer from XNova again."); }
  const data = await r.json().catch(() => ({}));
  if (!r.ok) throw new Error(data.error || `XNova answered ${r.status}.`);
  return data;
}

/* the search's results folder, read once by XNova (its matches: seconds for a large search) */
let xnFolderP = null;
function xnFolder() {
  if (!xnFolderP) xnFolderP = xnApi(`explorer/${XN.explorer}/results`).catch(e => { xnFolderP = null; throw e; });
  return xnFolderP;
}
/* the PSMs or CSMs of an identification ({kind: "peptide", peptide} or {kind: "crosslink", file, scan}) */
const EVIDENCE = new Map();
function evidenceOf(req) {
  const key = JSON.stringify(req);
  if (!EVIDENCE.has(key)) {
    const p = xnFolder().then(f => xnApi(`results/${f.id}/evidence`, req).then(ev => ({ ...ev, folder: f.id })));
    p.catch(() => EVIDENCE.delete(key));
    EVIDENCE.set(key, p);
  }
  return EVIDENCE.get(key);
}

/* a run of the search, by its file name: its sample and condition colour */
function evidenceRun(file) {
  const r = S.runs.find(x => x.file === file), stem = String(file).replace(/\.(raw|d|mzml|mzml\.gz|mgf)$/i, "");
  if (!r) return { label: stem, color: cssVar("--faint"), tip: file };
  const ss = runSamples(r.index), s = ss.length === 1 ? ss[0] : null;
  if (s == null) return { label: stem, color: cssVar("--faint"), tip: file };
  const c = sampleOf(s).condition;
  return { label: S.samples[s].name, color: conditionColor(c), tip: `${file} · ${c}${included(s) ? "" : " · left out"}` };
}
/* a Thermo native id shows as its scan number (timsTOF: the precursor) */
const scanLabel = scan => String(scan).replace(/^.*\bscan=/, "");
function evidenceRunNote(ev) {
  const bad = (ev.runs || []).filter(r => !r.found || !r.readable);
  if (!bad.length) return "";
  const missing = bad.filter(r => !r.found).length, other = bad.length - missing;
  return [missing ? `${missing} of its runs ${missing === 1 ? "was" : "were"} not found where the search read ${missing === 1 ? "it" : "them"} (the spectrum window can locate ${missing === 1 ? "it" : "them"})` : "",
    other ? `${other} ${other === 1 ? "is" : "are"} neither a timsTOF .d nor a Thermo .raw run (no raw data to show)` : ""].filter(Boolean).join("; ") + ".";
}
function evidenceColumns(ev, compact) {
  const unread = new Set((ev.runs || []).filter(r => !r.found || !r.readable).map(r => r.name));
  return [
    { key: "run", label: "Sample", width: compact ? "minmax(64px, 1.4fr)" : "minmax(80px, 1.7fr)", value: e => evidenceRun(e.file).label, title: "Sort by the run's sample (its file and condition on hover)",
      html: e => { const r = evidenceRun(e.file); return `<span title="${esc(r.tip)}${unread.has(e.file) ? " · its raw data cannot be read" : ""}"><i class="evdot" style="background:${r.color}"></i>${unread.has(e.file) ? "⚠ " : ""}${esc(r.label)}</span>`; } },
    { key: "scan", label: "Scan", width: compact ? "58px" : "70px", num: true, value: e => +scanLabel(e.scan) || scanLabel(e.scan), html: e => `<span title="${esc(e.scan)}">${esc(scanLabel(e.scan))}</span>` },
    { key: "charge", label: "z", width: "28px", num: true, value: e => e.charge, html: e => fmtInt(e.charge) },
    { key: "rt", label: "RT", width: "52px", num: true, value: e => e.rt, html: e => fmtNum(e.rt, 2), title: "Retention time (min)" },
    ...(compact ? [] : [{ key: "ppm", label: "ppm", width: "50px", num: true, value: e => e.ppm, html: e => fmtNum(e.ppm, 1), title: "Precursor mass error (ppm)" }]),
    { key: "score", label: "Score", width: compact ? "50px" : "54px", num: true, value: e => e.score, html: e => fmtNum(e.score, 1), title: "Hyperscore" },
    { key: "q", label: "q", width: "60px", num: true, value: e => e.spectrum_q, html: e => fmtP(e.spectrum_q), title: "Spectrum q-value (faded above 1%)" },
    ...(ev.rows.some(e => e.quant != null) ? [{ key: "quant", label: "Quant", width: compact ? "52px" : "minmax(70px, .9fr)", value: e => e.quant === "used" ? 1 : 0, csv: e => e.quant,
      title: "Whether the quantification used the match (label-free: it placed its run's peak; TMT: TMT-Integrator used its reporter ions), or why not",
      html: e => e.quant === "used" ? `<span class="okmark" title="Used for the quantity">✓</span>` : `<span class="faint" title="${esc(e.quant || "")}">${compact ? "–" : esc(e.quant || "–")}</span>` }] : []),
  ];
}

/* the Spectra section of a peptide's or a crosslink's details: its PSMs or
   CSMs (best first), a click opens the spectrum window; `title` is HTML */
function evidenceSection(host, req, title) {
  if (!host) return;
  const unit = req.kind === "crosslink" ? "CSM" : "PSM";
  const head = `<h3 class="dh3">Spectra</h3>`;
  if (!XN) {
    host.innerHTML = head + `<p class="note">This ${req.kind === "crosslink" ? "crosslink" : "peptide"}'s ${unit}s and their spectra show when XNova opens this page: its <b>Results explorer</b> button (XNova reads the search's runs for it; keep XNova open).</p>`;
    return;
  }
  host.innerHTML = head + `<p class="note evwait"><span class="spin"></span>XNova is reading the search's matches (once; seconds for a large search)…</p>`;
  evidenceOf(req).then(ev => {
    if (!host.isConnected) return;
    if (!ev.rows.length) { host.innerHTML = head + `<p class="note">No rank-1 ${unit} of it in the search's table.</p>`; return; }
    const more = ev.total > ev.rows.length ? ` (the best ${fmtInt(ev.rows.length)} listed)` : "";
    host.innerHTML = head + `<div class="row evtop"><button class="btn sm primary" data-a="best">Best spectrum</button><button class="btn sm" data-a="runs" title="Its precursor's chromatogram in every run">Across runs</button><span class="muted">${fmtInt(ev.total)} ${unit}${ev.total === 1 ? "" : "s"}, ${fmtInt(ev.accepted)} at 1% FDR${more}. Click one for its spectrum in its raw data.</span></div><div class="evtable"></div><p class="note evrunnote"></p>`;
    host.querySelector(".evrunnote").textContent = evidenceRunNote(ev);
    host.querySelector('[data-a="best"]').onclick = () => openEvidence(req, ev, ev.rows[0], title);
    host.querySelector('[data-a="runs"]').onclick = () => openEvidence(req, ev, ev.rows[0], title, "runs");
    new VTable(host.querySelector(".evtable"), {
      columns: evidenceColumns(ev, false), height: Math.min(300, ev.rows.length * 30 + 10), rowHeight: 30,
      rowClass: e => (e.spectrum_q > 0.01 ? "out" : ""), foot: n => `${fmtInt(n)} ${unit}s, best first <span class="spacer"></span><a href="#" data-csv>CSV</a>`,
      csvName: `${unit}s`, onClick: e => openEvidence(req, ev, e, title),
    }).setRows(ev.rows);
  }).catch(e => { if (host.isConnected) host.innerHTML = head + `<p class="note bad">${esc(e.message)}</p>`; });
}

/* ---------- the spectrum window: the list beside the raw-data viewer's match card ---------- */
const EVW = { ev: null, req: null, cur: null, table: null, folder: null, mode: "spectrum", runs: null, sameScale: false };
function evidenceWindow() {
  let scrim = $("evscrim");
  if (scrim) return scrim;
  scrim = el("div", { id: "evscrim", class: "scrim evscrim hidden" });
  scrim.innerHTML = `<div class="evbox glass" role="dialog" aria-modal="true" aria-labelledby="evtitle">
    <div class="evhead"><h2 id="evtitle"></h2><span class="muted" id="evpos"></span><span class="spacer"></span>
      <div class="seg" id="evmode"><button data-m="spectrum" title="The selected match's spectrum in its raw data">Spectrum</button><button data-m="runs" title="Its precursor's chromatogram in every run: where it was identified, and the peak the quantification took (identified by MS2, or matched between runs)">Across runs</button></div>
      <button class="btn sm" data-a="prev" title="The spectrum above in the list (↑)">↑</button>
      <button class="btn sm" data-a="next" title="The spectrum below in the list (↓)">↓</button>
      <button class="btn sm icon ghost" data-a="close" title="Close (Esc)">${ICONS.close}</button></div>
    <div class="evbody"><div class="evside"><div class="evlist"></div><p class="note" id="evnote"></p></div>
      <div class="edge edge-x evsplit" title="Drag to widen or narrow the list; double-click: as it was"></div>
      <div class="evmain"><iframe id="evframe" title="The spectrum in its raw data"></iframe><div id="evruns" class="evruns hidden"></div></div></div></div>`;
  document.body.appendChild(scrim);
  wireEvidenceSplit(scrim);
  scrim.addEventListener("mousedown", ev => { if (ev.target === scrim) closeEvidence(); });
  scrim.querySelector('[data-a="close"]').onclick = closeEvidence;
  scrim.querySelector('[data-a="prev"]').onclick = () => stepEvidence(-1);
  scrim.querySelector('[data-a="next"]').onclick = () => stepEvidence(1);
  scrim.querySelectorAll("#evmode button").forEach(b => { b.onclick = () => evidenceMode(b.dataset.m); b.classList.toggle("on", b.dataset.m === "spectrum"); });
  // the keys, here or in the frame (it passes them on)
  const key = k => { if (k === "ArrowUp") stepEvidence(-1); else if (k === "ArrowDown") stepEvidence(1); else if (k === "Escape") closeEvidence(); };
  document.addEventListener("keydown", ev => {
    if (scrim.classList.contains("hidden") || !["ArrowUp", "ArrowDown", "Escape"].includes(ev.key) || /INPUT|SELECT|TEXTAREA/.test(document.activeElement?.tagName || "")) return;
    ev.preventDefault(); ev.stopPropagation(); key(ev.key);
  }, true);
  window.addEventListener("message", ev => { if (ev.origin === location.origin && ev.data && ev.data.xnova === "key" && !scrim.classList.contains("hidden")) key(ev.data.key); });
  return scrim;
}
function openEvidence(req, ev, row, title, mode) {
  overlayOpened(() => openEvidence(req, ev, row, title, mode));
  const scrim = evidenceWindow();
  scrim.classList.remove("hidden");
  $("evtitle").innerHTML = title;
  $("evnote").textContent = evidenceRunNote(ev);
  if (EVW.ev !== ev) {
    EVW.ev = ev; EVW.req = req; EVW.runs = null;
    const unit = req.kind === "crosslink" ? "CSM" : "PSM";
    EVW.table = new VTable(scrim.querySelector(".evlist"), {
      columns: evidenceColumns(ev, true), height: 400, rowHeight: 30, rowClass: e => (e.spectrum_q > 0.01 ? "out" : ""),
      foot: n => `${fmtInt(n)} ${unit}s${ev.total > n ? ` of ${fmtInt(ev.total)}` : ""}`, onClick: e => showEvidence(e),
    }).setRows(ev.rows);
  }
  if (mode === "runs") { EVW.cur = row; EVW.table.select(row); $("evpos").textContent = ""; evidenceMode("runs"); }
  else showEvidence(row);
}
function showEvidence(e) {
  const ev = EVW.ev;
  EVW.cur = e;
  EVW.table.select(e);
  const v = EVW.table.view;
  $("evpos").textContent = `${fmtInt(v.indexOf(e) + 1)} of ${fmtInt(v.length)}`;
  if (EVW.mode !== "spectrum") evidenceMode("spectrum", true);
  const frame = $("evframe"), w = frame.contentWindow;
  // the frame opens the next match itself; a new frame for another folder
  if (EVW.folder === ev.folder && w && w.xnovaMatch) { w.xnovaMatch.open(ev.table, e.row); return; }
  EVW.folder = ev.folder;
  frame.src = "/?" + new URLSearchParams({ t: XN.token, embed: "match", results: ev.folder, table: ev.table, row: e.row, theme: S.theme });
}
function stepEvidence(d) {
  if (!EVW.table || !EVW.cur) return;
  const v = EVW.table.view, i = clamp(v.indexOf(EVW.cur) + d, 0, v.length - 1);
  if (v[i] && v[i] !== EVW.cur) showEvidence(v[i]);
}
/* the window's right side: the selected match's spectrum, or the chromatograms across runs */
function evidenceMode(mode, quiet) {
  EVW.mode = mode;
  document.querySelectorAll("#evmode button").forEach(b => b.classList.toggle("on", b.dataset.m === mode));
  $("evframe").classList.toggle("hidden", mode !== "spectrum");
  $("evruns").classList.toggle("hidden", mode !== "runs");
  if (mode === "spectrum" && !quiet && EVW.cur) showEvidence(EVW.cur);
  if (mode === "runs") renderRuns();
}
/* the precursor's chromatograms across runs (cached per identification) */
const XICS = new Map();
function xicsOf(req) {
  const key = JSON.stringify(req);
  if (!XICS.has(key)) {
    const p = xnFolder().then(f => xnApi(`results/${f.id}/xics?ppm=15`, req));
    p.catch(() => XICS.delete(key));
    XICS.set(key, p);
  }
  return XICS.get(key);
}
/* runs in the design's order: by condition, then sample */
function runOrder(name) {
  const r = S.runs.find(x => x.file === name);
  if (!r) return [1e9, name];
  const ss = runSamples(r.index), s = ss.length === 1 ? ss[0] : null;
  const c = s == null ? "" : sampleOf(s).condition, ci = S.design.conditions.findIndex(x => x.name === c);
  return [ci < 0 ? 1e8 : ci, s == null ? name : S.samples[s].name];
}
const ISO_COLORS = () => [cssVar("--accent"), "#ff8a3d", "#f5b400"];
function renderRuns() {
  const host = $("evruns"), req = EVW.req, mine = EVW.req;
  if (EVW.runs && EVW.runs.req === req) return drawRuns(host, EVW.runs.data);
  host.innerHTML = `<p class="note evwait"><span class="spin"></span>XNova is tracing its precursor in every run (opening each run once: a second or two each)…</p>`;
  xicsOf(req).then(data => { if (EVW.req !== mine) return; EVW.runs = { req, data }; if (EVW.mode === "runs") drawRuns(host, data); })
    .catch(e => { if (EVW.req === mine) host.innerHTML = `<p class="note bad">${esc(e.message)}</p>`; });
}
function drawRuns(host, d) {
  const runs = d.runs.slice().sort((a, b) => { const x = runOrder(a.name), y = runOrder(b.name); return x[0] - y[0] || String(x[1]).localeCompare(String(y[1]), undefined, { numeric: true }); });
  const [x0, x1] = d.window, colors = ISO_COLORS();
  const peak = r => Math.max(0, ...(r.series || []).flat());
  const top = Math.max(1, ...runs.map(peak));
  const quantified = runs.filter(r => r.lfq), mbr = quantified.filter(r => !r.lfq.ms2).length;
  const W = 300, H = 120, L = 6, R = 6, T = 8, B = 18;
  const sx = x => L + (x - x0) / (x1 - x0 || 1) * (W - L - R);
  const tile = r => {
    const run = evidenceRun(r.name), q = r.lfq;
    const badge = q ? (q.ms2 ? `<span class="evbadge ms2" title="Identified by MS2 in this run">MS2</span>` : `<span class="evbadge mbr" title="Not identified in this run: its peak was matched between runs">MBR</span>`) : `<span class="evbadge none" title="No quantity in this run">–</span>`;
    let body;
    if (!r.series) body = `<div class="evtilemsg">${esc(r.error || (!r.found ? "run not found" : !r.readable ? "not a .d or .raw run" : "no data"))}</div>`;
    else {
      const ymax = (EVW.sameScale ? top : peak(r)) || 1, sy = y => T + (1 - y / ymax) * (H - T - B);
      const lines = r.series.map((ys, k) => `<path d="${ys.map((y, i) => `${i ? "L" : "M"}${sx(r.rt[i]).toFixed(1)},${sy(y).toFixed(1)}`).join("")}" fill="none" stroke="${colors[k % 3]}" stroke-width="${k ? 1 : 1.6}" opacity="${k ? 0.8 : 1}"/>`).reverse().join("");
      const area = q && isNum(q.start) && isNum(q.end) ? `<rect x="${sx(q.start).toFixed(1)}" y="${T}" width="${Math.max(1, sx(q.end) - sx(q.start)).toFixed(1)}" height="${H - T - B}" fill="${cssVar("--accent")}" opacity="0.10"/>` : "";
      const apex = q && isNum(q.apex) ? `<line x1="${sx(q.apex).toFixed(1)}" x2="${sx(q.apex).toFixed(1)}" y1="${T}" y2="${H - B}" stroke="${cssVar("--muted")}" stroke-dasharray="2 3"/>` : "";
      const ids = r.ids.map(t => `<path d="M${sx(t).toFixed(1)},${T - 1}l-4,-6h8z" fill="${cssVar("--ok")}"><title>identified at ${fmtNum(t, 2)} min</title></path>`).join("");
      const ticks = [x0, (x0 + x1) / 2, x1].map(t => `<text x="${sx(t).toFixed(1)}" y="${H - 4}" text-anchor="${t === x0 ? "start" : t === x1 ? "end" : "middle"}" font-size="10" fill="${cssVar("--muted")}">${fmtNum(t, 1)}</text>`).join("");
      body = `<svg viewBox="0 -8 ${W} ${H + 8}" preserveAspectRatio="none" class="evsvg">${area}${apex}${lines}${ids}<line x1="${L}" x2="${W - R}" y1="${H - B}" y2="${H - B}" stroke="${cssVar("--axis")}"/>${ticks}</svg>`;
    }
    return `<div class="evtile${r.ids.length ? " click" : ""}" data-file="${esc(r.name)}" title="${esc(run.tip)}${r.ids.length ? " · click for its best spectrum here" : ""}">
      <div class="evtilehead"><i class="evdot" style="background:${run.color}"></i><b>${esc(run.label)}</b>${badge}<span class="spacer"></span><span class="muted">${q && isNum(q.intensity) ? fmtSig(q.intensity, 3) : ""}</span></div>${body}</div>`;
  };
  host.innerHTML = `<div class="row evrunshead"><span class="muted">m/z ${fmtNum(d.mz, 4)}, ${d.charge}+${d.im ? `, 1/K0 ${fmtNum(d.im, 3)} ± 0.05` : ""} · isotopes M, M+1, M+2 ± ${d.ppm} ppm · ${fmtNum(x0, 1)}–${fmtNum(x1, 1)} min${d.source ? ` · peaks from ${esc(d.source)}: ${quantified.length} runs, ${mbr} matched between runs` : ""}</span><span class="spacer"></span>
      <label class="chip click"><input type="checkbox" id="evsame" ${EVW.sameScale ? "checked" : ""}> one intensity scale</label></div>
    <div class="evlegend muted"><span><i style="background:${colors[0]}"></i>M</span><span><i style="background:${colors[1]}"></i>M+1</span><span><i style="background:${colors[2]}"></i>M+2</span><span><b style="color:${cssVar("--ok")}">▼</b> identified</span><span><i class="box"></i>the quantified peak (dashed: apex)</span></div>
    <div class="evtiles">${runs.map(tile).join("")}</div><div id="evrunstable"></div>`;
  host.querySelector("#evsame").onchange = ev => { EVW.sameScale = ev.target.checked; drawRuns(host, d); };
  host.querySelectorAll(".evtile.click").forEach(t => t.onclick = () => { const e = EVW.ev.rows.find(x => x.file === t.dataset.file); if (e) showEvidence(e); });
  new VTable(host.querySelector("#evrunstable"), {
    columns: [
      { key: "run", label: "Sample", width: "minmax(120px, 2fr)", value: r => evidenceRun(r.name).label, html: r => { const x = evidenceRun(r.name); return `<span title="${esc(x.tip)}"><i class="evdot" style="background:${x.color}"></i>${esc(x.label)}</span>`; } },
      { key: "how", label: "Quantity from", width: "minmax(110px, 1fr)", value: r => r.lfq ? (r.lfq.ms2 ? "MS2" : "match between runs") : "–" },
      { key: "int", label: "Intensity", width: "92px", num: true, value: r => r.lfq ? r.lfq.intensity : NaN, html: r => r.lfq ? fmtSig(r.lfq.intensity, 4) : "–" },
      { key: "apex", label: "Apex RT", width: "72px", num: true, value: r => r.lfq ? r.lfq.apex : NaN, html: r => r.lfq ? fmtNum(r.lfq.apex, 2) : "–" },
      { key: "ids", label: "Matches", width: "70px", num: true, value: r => r.ids.length },
      { key: "q", label: "Peak q", width: "70px", num: true, value: r => r.lfq ? r.lfq.q : NaN, html: r => r.lfq ? fmtP(r.lfq.q) : "–", title: "The peak's extraction q-value" },
    ],
    height: Math.min(260, runs.length * 30 + 10), rowHeight: 30, foot: n => `${fmtInt(n)} runs <span class="spacer"></span><a href="#" data-csv>CSV</a>`, csvName: "across-runs",
    onClick: r => { const e = EVW.ev.rows.find(x => x.file === r.name); if (e) showEvidence(e); },
  }).setRows(runs);
}
function closeEvidence() { const s = $("evscrim"); if (s && !s.classList.contains("hidden")) { s.classList.add("hidden"); overlayClosed(); } }
/* the frame follows the page's theme */
function evidenceTheme() {
  const w = $("evframe") && $("evframe").contentWindow;
  if (w && w.xnovaMatch) w.xnovaMatch.theme(S.theme);
  if (EVW.mode === "runs" && EVW.runs) drawRuns($("evruns"), EVW.runs.data);
}

/* the evidence of a quantified row: a peptide (a precursor's charge left off), or a residue pair's best CSM */
function featureEvidence(host, ds, row) {
  const id = ds.ids[row];
  if (ds.level === "peptide" && id) return evidenceSection(host, { kind: "peptide", peptide: String(id).replace(/\/\d+$/, "") }, peptideHtml(String(id).replace(/\/\d+$/, "")));
  const X = S.data.crosslinks;
  if (ds.level === "residue_pair" && X && col(X, "best_file")) {
    const c = n => col(X, n), num = s => String(s || "").replace(/[^0-9;]/g, "").split(";")[0];
    for (let r = 0; r < c("protein_a").length; r++) {
      const pa = c("protein_a")[r], pb = c("protein_b")[r], sa = num(c("site_a")[r]), sb = num(c("site_b")[r]);
      if (id === `${pa}:${sa} - ${pb}:${sb}` || id === `${pb}:${sb} - ${pa}:${sa}`)
        return evidenceSection(host, { kind: "crosslink", file: c("best_file")[r], scan: String(c("best_scan")[r]) }, esc(rowLabel(ds, row)));
    }
  }
  if (host) host.innerHTML = "";
}
