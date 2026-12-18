/* Trace: any peptide traced by hand in every run (the chromatogram of its
   isotopes over each whole run, its apex, the MS2 spectra that isolated it,
   the nearest annotated with it), and diagnostic ions looked for in every
   MS2 spectrum of a run. Through XNova (a page opened from its file has no
   raw data). */

const TRACE = { proforma: "", charge: 2, ppm: 10, result: null, run: null, scan: null, diag: { file: "", ions: "204.0867, 186.0761, 168.0655, 138.0545, 126.0550", ppm: 10, result: null, ion: 0 } };
const DIAG_PRESETS = [
  ["HexNAc oxonium ions (O-GlcNAc, N-glycans)", "204.0867, 186.0761, 168.0655, 144.0655, 138.0545, 126.0550"],
  ["Hexose oxonium ion", "163.0601, 145.0495"],
  ["TMT reporter ions (11-plex)", "126.1277, 127.1248, 127.1311, 128.1281, 128.1344, 129.1315, 129.1378, 130.1348, 130.1411, 131.1382, 131.1445"],
  ["Acetyl-lysine immonium ions", "143.1179, 126.0913"],
  ["Phosphotyrosine immonium ion", "216.0420"],
];

RENDER.trace = sec => {
  if (!XN) { sec.innerHTML = `<div class="card glass"><div class="empty">Tracing reads the raw data through XNova: open this page from XNova (its Results explorer button).</div></div>`; return; }
  sec.innerHTML = `<div class="pagehead"><div><h1>Trace</h1><p>Any peptide in every run: the chromatogram of its isotopes, where it peaks, and the MS2 spectra that isolated it, annotated with it. And diagnostic ions in every MS2 spectrum of a run. Nothing here changes the results.</p></div></div>
    <div class="card glass"><div class="head"><h2>Trace a peptide</h2><span class="sub" id="trsub"></span></div>
      <div class="row" style="align-items:end;gap:10px">
        <label class="field" style="flex:1;min-width:260px"><span>Peptide (ProForma, every modification written, fixed ones too)</span><input class="input mono" id="trpep" spellcheck="false" placeholder="e.g. LVINGNPITIFQER, PEPM[Oxidation]TIDEK, [Acetyl]-SAC[+57.0215]DEK" value="${esc(TRACE.proforma)}"></label>
        <label class="field" style="width:90px"><span>Charge</span><input class="input" type="number" id="trz" min="1" max="10" value="${TRACE.charge}"></label>
        <label class="field" style="width:90px"><span>± ppm</span><input class="input" type="number" id="trppm" min="1" max="100" value="${TRACE.ppm}"></label>
        <button class="btn primary" id="trgo">Trace</button></div>
      <div id="trout"></div></div>
    <div class="card glass" id="trspec" style="margin-top:14px;display:none"><div class="head"><h2 id="trspectitle">Spectrum</h2><span class="sub" id="trspecsub"></span><div class="right" id="trcands"></div></div>
      <iframe id="trframe" title="The spectrum annotated with the peptide" style="width:100%;height:760px;border:1px solid var(--border);border-radius:var(--radius-s);background:var(--solid)"></iframe></div>
    <div class="card glass" style="margin-top:14px"><div class="head"><h2>Diagnostic ions in a run</h2><span class="sub" id="dgsub"></span></div>
      <div class="row" style="align-items:end;gap:10px">
        <label class="field" style="min-width:220px"><span>Run</span><select class="input" id="dgrun">${S.runs.map(r => `<option value="${esc(r.file)}"${r.file === TRACE.diag.file ? " selected" : ""}>${esc(runSamples(r.index).length === 1 ? S.samples[runSamples(r.index)[0]].name + " · " + r.file : r.file)}</option>`).join("")}</select></label>
        <label class="field" style="min-width:240px"><span>Ions</span><select class="input" id="dgpreset"><option value="">Choose a set…</option>${DIAG_PRESETS.map(([l, v], k) => `<option value="${k}">${esc(l)}</option>`).join("")}</select></label>
        <label class="field" style="flex:1;min-width:260px"><span>m/z (comma-separated)</span><input class="input mono" id="dgions" spellcheck="false" value="${esc(TRACE.diag.ions)}"></label>
        <label class="field" style="width:90px"><span>± ppm</span><input class="input" type="number" id="dgppm" min="1" max="100" value="${TRACE.diag.ppm}"></label>
        <button class="btn primary" id="dggo">Look</button></div>
      <div id="dgout"></div></div>`;
  const go = () => {
    TRACE.proforma = sec.querySelector("#trpep").value.trim(); TRACE.charge = +sec.querySelector("#trz").value || 2; TRACE.ppm = +sec.querySelector("#trppm").value || 10;
    if (TRACE.proforma) traceRun(sec);
  };
  sec.querySelector("#trgo").onclick = go;
  sec.querySelector("#trpep").onkeydown = e => { if (e.key === "Enter") go(); };
  sec.querySelector("#dgpreset").onchange = e => { if (e.target.value !== "") sec.querySelector("#dgions").value = DIAG_PRESETS[+e.target.value][1]; };
  sec.querySelector("#dggo").onclick = () => diagnosticRun(sec);
  if (TRACE.result) drawTrace(sec);
  if (TRACE.diag.result) drawDiag(sec);
};

async function traceRun(sec) {
  const out = sec.querySelector("#trout");
  out.innerHTML = `<p class="note"><span class="spin"></span>XNova is tracing ${esc(TRACE.proforma)} (${TRACE.charge}+) through every run (a few seconds a run the first time)…</p>`;
  try {
    const f = await xnFolder();
    TRACE.result = await xnApi(`results/${f.id}/trace`, { proforma: TRACE.proforma, charge: TRACE.charge, ppm: TRACE.ppm });
    TRACE.result.folder = f.id;
    TRACE.run = null;
    drawTrace(sec);
  } catch (e) { out.innerHTML = `<p class="note bad">${esc(e.message)}</p>`; }
}
function drawTrace(sec) {
  const d = TRACE.result, out = sec.querySelector("#trout"), colors = ISO_COLORS();
  const runs = d.runs.slice().sort((a, b) => { const x = runOrder(a.name), y = runOrder(b.name); return x[0] - y[0] || String(x[1]).localeCompare(String(y[1]), undefined, { numeric: true }); });
  sec.querySelector("#trsub").textContent = `m/z ${fmtNum(d.mz, 4)} (${d.charge}+), mass ${fmtNum(d.mass, 4)} Da, isotopes ± ${d.ppm} ppm`;
  const all = runs.filter(r => r.rt && r.rt.length);
  const x0 = Math.min(...all.map(r => r.rt[0])), x1 = Math.max(...all.map(r => r.rt[r.rt.length - 1]));
  const W = 300, H = 110, T = 8, B = 18, sx = x => 4 + (x - x0) / (x1 - x0 || 1) * (W - 8);
  const top = Math.max(1, ...all.map(r => r.apex_intensity || 0));
  const tile = r => {
    const run = evidenceRun(r.name);
    let body;
    if (!r.rt) body = `<div class="evtilemsg">${esc(r.error || (!r.found ? "run not found" : "not a .d or .raw run"))}</div>`;
    else {
      const ymax = Math.max(1, ...r.series[0]), sy = y => T + (1 - y / ymax) * (H - T - B);
      const lines = r.series.map((ys, k) => `<path d="${ys.map((y, i) => `${i ? "L" : "M"}${sx(r.rt[i]).toFixed(1)},${sy(y).toFixed(1)}`).join("")}" fill="none" stroke="${colors[k % 3]}" stroke-width="${k ? 0.8 : 1.2}" opacity="${k ? 0.75 : 1}"/>`).reverse().join("");
      const cands = (r.candidates || []).map((c, k) => `<path d="M${sx(c.rt).toFixed(1)},${T - 1}l-3.5,-6h7z" fill="${k ? cssVar("--faint") : cssVar("--ok")}"><title>MS2 ${esc(c.scan)} at ${fmtNum(c.rt, 2)} min${k ? "" : " (nearest the apex)"}</title></path>`).join("");
      const ticks = [x0, (x0 + x1) / 2, x1].map(t => `<text x="${sx(t).toFixed(1)}" y="${H - 4}" text-anchor="${t === x0 ? "start" : t === x1 ? "end" : "middle"}" font-size="10" fill="${cssVar("--muted")}">${fmtNum(t, 0)}</text>`).join("");
      body = `<svg viewBox="0 -8 ${W} ${H + 8}" preserveAspectRatio="none" class="evsvg" style="height:108px">${lines}${cands}<line x1="4" x2="${W - 4}" y1="${H - B}" y2="${H - B}" stroke="${cssVar("--axis")}"/>${ticks}</svg>`;
    }
    const sel = TRACE.run === r.name ? " sel" : "";
    return `<div class="evtile${r.candidates && r.candidates.length ? " click" : ""}${sel}" data-file="${esc(r.name)}" title="${esc(run.tip)}">
      <div class="evtilehead"><i class="evdot" style="background:${run.color}"></i><b>${esc(run.label)}</b><span class="spacer"></span><span class="muted">${r.apex != null ? `apex ${fmtNum(r.apex, 2)} min · ${fmtSig(r.apex_intensity, 3)}` : ""}</span></div>${body}
      <div class="muted" style="font-size:11px;padding:2px 2px 4px">${r.rt ? `${fmtInt(r.isolated || 0)} MS2 isolated it${r.candidates && r.candidates.length ? `; nearest the apex: ${esc(r.candidates[0].scan)} at ${fmtNum(r.candidates[0].rt, 2)} min` : ""}` : ""}</div></div>`;
  };
  out.innerHTML = `<div class="evlegend muted" style="margin-top:10px"><span><i style="background:${colors[0]}"></i>M</span><span><i style="background:${colors[1]}"></i>M+1</span><span><i style="background:${colors[2]}"></i>M+2</span><span><b style="color:${cssVar("--ok")}">▼</b> the MS2 nearest the apex (grey: others that isolated it)</span><span>each run on its own scale; whole runs</span></div>
    <div class="evtiles">${runs.map(tile).join("")}</div>`;
  out.querySelectorAll(".evtile.click").forEach(t => t.onclick = () => { const r = runs.find(x => x.name === t.dataset.file); TRACE.run = r.name; out.querySelectorAll(".evtile").forEach(x => x.classList.toggle("sel", x === t)); showTraced(sec, r, r.candidates[0]); });
  const first = runs.find(r => r.name === TRACE.run) || runs.filter(r => r.candidates && r.candidates.length).sort((a, b) => (b.apex_intensity || 0) - (a.apex_intensity || 0))[0];
  if (first) { TRACE.run = first.name; out.querySelectorAll(".evtile").forEach(x => x.classList.toggle("sel", x.dataset.file === first.name)); showTraced(sec, first, first.candidates[0]); }
}
/* a run's MS2 spectrum annotated with the traced peptide, in the viewer's match card */
function showTraced(sec, r, c) {
  const box = sec.querySelector("#trspec"), frame = sec.querySelector("#trframe"), d = TRACE.result;
  box.style.display = "";
  sec.querySelector("#trspectitle").textContent = `${evidenceRun(r.name).label}: MS2 ${c.scan}`;
  sec.querySelector("#trspecsub").textContent = `${fmtNum(c.rt, 2)} min; the apex at ${fmtNum(r.apex, 2)} min`;
  sec.querySelector("#trcands").innerHTML = (r.candidates || []).map(x => `<span class="chip click${x === c ? " on" : ""}" data-scan="${esc(x.scan)}" title="${fmtNum(x.rt, 2)} min">${esc(x.scan)}</span>`).join(" ");
  sec.querySelectorAll("#trcands [data-scan]").forEach(ch => ch.onclick = () => showTraced(sec, r, r.candidates.find(x => x.scan === ch.dataset.scan)));
  const open = () => frame.contentWindow.xnovaMatch.openScan(r.name, c.scan, d.proforma, d.charge, { rt: c.rt, mz: d.mz });
  if (frame.contentWindow && frame.contentWindow.xnovaMatch && frame.dataset.folder === String(d.folder)) { open(); return; }
  frame.dataset.folder = d.folder;
  frame.onload = () => setTimeout(() => { if (frame.contentWindow.xnovaMatch) open(); }, 50);
  frame.src = "/?" + new URLSearchParams({ t: XN.token, embed: "match", results: d.folder, theme: S.theme });
}

async function diagnosticRun(sec) {
  const q = TRACE.diag;
  q.file = sec.querySelector("#dgrun").value; q.ions = sec.querySelector("#dgions").value; q.ppm = +sec.querySelector("#dgppm").value || 10;
  const ions = q.ions.split(/[,;\s]+/).map(Number).filter(x => x > 0);
  const out = sec.querySelector("#dgout");
  if (!ions.length) { out.innerHTML = `<p class="note bad">No m/z to look for.</p>`; return; }
  out.innerHTML = `<p class="note"><span class="spin"></span>XNova is reading every MS2 spectrum of ${esc(q.file)} (up to a minute)…</p>`;
  try {
    const f = await xnFolder();
    q.result = await xnApi(`results/${f.id}/diagnostic`, { file: q.file, ions, ppm: q.ppm });
    q.ion = 0;
    drawDiag(sec);
  } catch (e) { out.innerHTML = `<p class="note bad">${esc(e.message)}</p>`; }
}
function drawDiag(sec) {
  const d = TRACE.diag.result, out = sec.querySelector("#dgout");
  const rows = d.rows.map(r => ({ scan: r[0], rt: r[1], mz: r[2], tic: r[3], hits: r[4] }));
  const k = TRACE.diag.ion;
  sec.querySelector("#dgsub").textContent = `${esc(d.file)}: ${fmtInt(rows.length)} of ${fmtInt(d.read)} MS2 spectra hold one of the ions${d.stopped ? ` (stopped after ${fmtInt(d.read)} of ${fmtInt(d.spectra)})` : ""} · ${fmtNum(d.seconds, 1)} s`;
  out.innerHTML = `<div class="row" style="margin:10px 0"><span class="muted">Plot:</span><div class="seg" id="dgion">${d.ions.map((m, i) => `<button data-i="${i}" class="${i === k ? "on" : ""}">${fmtNum(m, 4)}</button>`).join("")}</div></div><div id="dgplot"></div><div id="dgtable" style="margin-top:12px"></div>`;
  out.querySelectorAll("#dgion button").forEach(b => b.onclick = () => { TRACE.diag.ion = +b.dataset.i; drawDiag(sec); });
  const pts = rows.filter(r => r.hits[k] > 0);
  figure(out.querySelector("#dgplot"), "diag-ions", st => ({
    title: `m/z ${fmtNum(d.ions[k], 4)} in the MS2 spectra of ${d.file}`, height: 280,
    x: { type: "linear", domain: extent(rows.map(r => r.rt), 0.02), label: "RT (min)" },
    y: { type: "linear", domain: extent(pts.map(r => Math.log10(r.hits[k])), 0.08), label: "log10 intensity" },
    layers: [{ type: "points", data: pts, x: r => r.rt, y: r => Math.log10(r.hits[k]), fill: r => cssVar("--accent"), r: () => 0.7,
      tip: r => `MS2 ${esc(r.scan)} at ${fmtNum(r.rt, 2)} min, precursor m/z ${fmtNum(r.mz, 4)}<br>${d.ions.map((m, i) => `${fmtNum(m, 4)}: ${r.hits[i] ? fmtSig(r.hits[i], 3) : "–"}`).join("<br>")}` }],
    csv: () => rows.map(r => Object.assign({ scan: r.scan, rt: r.rt, precursor_mz: r.mz, tic: r.tic }, ...d.ions.map((m, i) => ({ [`mz_${m}`]: r.hits[i] })))),
  }), { pointSize: 3 });
  new VTable(out.querySelector("#dgtable"), {
    columns: [{ key: "scan", label: "MS2", width: "90px", num: true, value: r => +r.scan || r.scan },
      { key: "rt", label: "RT", width: "70px", num: true, value: r => r.rt, html: r => fmtNum(r.rt, 2) },
      { key: "mz", label: "Precursor m/z", width: "110px", num: true, value: r => r.mz, html: r => fmtNum(r.mz, 4) },
      ...d.ions.map((m, i) => ({ key: "i" + i, label: fmtNum(m, 3), width: "minmax(80px, 1fr)", num: true, value: r => r.hits[i] || NaN, html: r => r.hits[i] ? fmtSig(r.hits[i], 3) : "–" })),
      { key: "pct", label: "% of TIC", width: "80px", num: true, value: r => 100 * r.hits.reduce((a, b) => a + b, 0) / (r.tic || 1), html: r => fmtNum(100 * r.hits.reduce((a, b) => a + b, 0) / (r.tic || 1), 2) }],
    height: Math.min(360, rows.length * 30 + 10), rowHeight: 30, sortKey: "i" + k, sortDir: -1,
    foot: n => `${fmtInt(n)} spectra <span class="spacer"></span><a href="#" data-csv>CSV</a>`, csvName: "diagnostic-ions",
  }).setRows(rows);
}
