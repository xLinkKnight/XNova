"use strict";
// The raw-data viewer's page: open runs and results folders, the heat map
// (zoom, history, IDs on top), the selection (XIC, mobilogram, RT x 1/K0),
// spectra (arrow keys), the results table and the match panels.

const S = {
  run: null, // the run shown (its info)
  folder: null, // the results folder open (its info)
  ids: null, // the folder's IDs in the run shown
  idByScan: new Map(),
  // the range each view sums over: 1/K0 (RT x m/z), m/z (RT x 1/K0), RT in s (m/z x 1/K0);
  // group: the DIA window group of MS2 maps (null: every group)
  map: { axes: "rt_mz", level: "1", win: null, history: [], im: null, mz: null, rt: null, floor: null, group: null },
  sel: null, // {mz, rt}
  spectrum: null,
  cross: { rt: null, mz: null, im: null },
  // DIA windows drawn (light blue) on the maps and spectra
  dia: localStorage.getItem("xnova.dia") !== "off",
};

// timsTOF frames hold ion events; Thermo scans hold centroid peaks
const unitOf = () => (S.run && !S.run.mobility ? "scans" : "frames");
const eventsOf = () => (S.run && !S.run.mobility ? "peaks" : "ion events");
// the DIA windows shown, if any (with the toggle on)
const diaShown = () => (S.dia && S.run && S.run.dia.length ? S.run.dia : []);

const AXES = {
  rt_mz: { x: "RT (min)", y: "m/z", xScale: 1 / 60, yScale: 1 },
  rt_im: { x: "RT (min)", y: "1/K0 (V·s/cm²)", xScale: 1 / 60, yScale: 1 },
  mz_im: { x: "m/z", y: "1/K0 (V·s/cm²)", xScale: 1, yScale: 1 },
};

let heat, slice, tic, xicPlot, mobPlot, specPlot, table, matchView, rangeSlider, noiseSlider;

// ------------------------------------------------------------ opening

async function openRun(how, path) {
  status(how === "pick" ? "Choose a .d folder in the Windows folder picker…" : how === "pick_raw" ? "Choose a Thermo .raw file in the Windows file picker…" : "Opening " + path + "…");
  try {
    const info = how === "open" ? await api("runs/open", { method: "POST", body: { path } }) : await api("runs/" + how, { method: "POST", body: {} });
    if (info.cancelled) { status(""); return; }
    await setRun(info);
    status("Opened " + info.name + ".", "ok");
  } catch (e) {
    status(e.message, "err");
  }
}

async function openResults(how, path) {
  status(how === "pick" ? "Choose an XNova results folder in the Windows folder picker…" : "Reading " + path + " (its matches and FASTA)…");
  try {
    const info = how === "pick" ? await api("results/pick", { method: "POST", body: {} }) : await api("results/open", { method: "POST", body: { path } });
    if (info.cancelled) { status(""); return; }
    await setFolder(info);
  } catch (e) {
    status(e.message, "err");
  }
}

async function openPath() {
  const path = $("path").value.trim().replace(/^"|"$/g, "");
  if (!path) return;
  // a .d folder (or a file in one), a Thermo .raw file, else a results folder
  if (/\.d([\\/][^\\/]*)?$/i.test(path) || /\.raw$/i.test(path)) await openRun("open", path);
  else await openResults("open", path);
}

async function showRecent() {
  try {
    const st = await api("state");
    const box = $("recent");
    box.innerHTML = "";
    const list = (label, items, open) => {
      if (!items.length) return;
      box.append(el("span", { class: "muted", text: label }));
      for (const p of items.slice(0, 6)) {
        const name = p.split(/[\\/]/).filter(Boolean).pop();
        box.append(el("button", { class: "link", title: p, text: name, onclick: () => open(p) }));
      }
    };
    list("Recent runs:", st.recent.runs || [], (p) => openRun("open", p));
    list("Recent results:", st.recent.results || [], (p) => openResults("open", p));
    return st;
  } catch (e) {
    status(e.message, "err");
    return null;
  }
}

// ------------------------------------------------------------ a run

async function setRun(info) {
  S.run = info;
  S.map.win = null; S.map.history = []; S.map.im = null; S.map.mz = null; S.map.rt = null; S.map.group = null;
  S.sel = null; S.cross = { rt: null, mz: null, im: null };
  // the last run's selection is not this run's
  $("sel-card").classList.remove("shown");
  $("sel-status").textContent = "";
  $("app").classList.add("shown");
  // without ion mobility (Thermo): RT x m/z only, no 1/K0 ranges, gates or mobilograms
  $("app").classList.toggle("nomob", !info.mobility);
  $("app").classList.toggle("dia", info.dia.length > 0);
  for (const o of document.querySelectorAll("#hm-axes .mob-opt")) o.disabled = !info.mobility;
  if (!info.mobility && S.map.axes !== "rt_mz") { S.map.axes = "rt_mz"; $("hm-axes").value = "rt_mz"; }
  $("hm-axes").title = info.mobility ? "" : "This run has no ion mobility: RT × m/z only";
  $("noise-unit").textContent = info.mobility ? "detector counts" : "intensity";
  renderGroups();
  document.body.classList.add("loaded");
  $("acq-title").textContent = info.name;
  const meta = $("filemeta");
  meta.innerHTML = "";
  const item = (label, value) => meta.append(el("div", {}, el("span", { text: label }), el("b", { text: value })));
  for (const [label, value] of info.metadata) item(label, value);
  item("Acquisition", info.acquisition);
  item(info.mobility ? "Frames" : "Scans", `${fmtInt(info.frames)} (${fmtInt(info.ms1_frames)} MS1, ${fmtInt(info.ms2_frames)} MS2)`);
  if (!info.dia.length) item("Precursors", fmtInt(info.precursors));
  // Thermo scan headers carry no peak counts (each map counts its own)
  if (info.mobility) item("Ion events", `${fmtSi(info.ms1_events)} MS1, ${fmtSi(info.ms2_events)} MS2`);
  item("Gradient", info.rt_range[1] >= 120 ? fmt(info.rt_range[1] / 60, 1) + " min" : fmt(info.rt_range[1], 1) + " s");
  const span = (r) => fmt(r[0], 1) + "–" + fmt(r[1], 1);
  item("m/z range", info.ms1_mz_range ? `${span(info.ms1_mz_range)} MS1, ${span(info.mz_range)} all scans` : span(info.mz_range));
  if (info.mobility) item("1/K0 range", fmt(info.im_range[0], 3) + "–" + fmt(info.im_range[1], 3) + (info.calibrated ? " (calibrated)" : " (linear)"));
  if (info.dia.length) {
    const groups = new Set(info.dia.map((w) => w.group)).size;
    const lo = Math.min(...info.dia.map((w) => w.mz[0])), hi = Math.max(...info.dia.map((w) => w.mz[1]));
    item("DIA windows", (groups < info.dia.length ? `${fmtInt(info.dia.length)} in ${fmtInt(groups)} groups` : fmtInt(info.dia.length)) +
      `, m/z ${fmt(lo, 1)}–${fmt(hi, 1)}`);
  }
  meta.append(el("div", { class: "wide", title: info.path }, el("span", { text: info.mobility ? "Folder" : "File" }), el("b", { class: "path", text: info.path })));
  // the run's place among the open runs
  renderRunChoice();
  renderTic(false);
  showNoise();
  const t = info.tic.ms1;
  // IDs of the open results in this run
  await loadIds();
  computeMap();
  // the most intense MS1 frame's spectrum
  const [r0, r1] = [t.rt[0] || 0, t.rt[t.rt.length - 1] || 0];
  let best = -1;
  for (let i = 0; i < t.sum.length; i++) {
    const inside = t.rt[i] >= r0 + 0.1 * (r1 - r0) && t.rt[i] <= r0 + 0.85 * (r1 - r0);
    if (inside && (best < 0 || t.sum[i] > t.sum[best])) best = i;
  }
  if (t.id.length) showSpectrum({ frame: t.id[Math.max(0, best)] });
}

// TIC (Bruker's summed intensity of each MS1 frame) and base peak
function renderTic(keepView) {
  if (!S.run) return;
  const t = S.run.tic.ms1;
  const base = $("tic-kind").value === "max";
  tic.opts.yLabel = base ? "base peak" : "TIC";
  tic.set({ x: [t.rt[0] || 0, t.rt[t.rt.length - 1] || 1], series: [{ x: t.rt, y: base ? t.max : t.sum, color: base ? "ACCENT" : "INK" }] }, keepView);
  showRange();
}

// everything drawn again in the theme's colours
function redrawAll() {
  for (const m of HeatMap.all) { m.cache = null; m.paint(); }
  renderTic(true);
  drawOverlay();
  if (S.spectrum) showSpectrum({ index: S.spectrum.index });
  if (S.sel) showSelection();
  if (matchView.panel) matchView.render(matchView.panel);
  if (table.file && $("tbl-hist-col").value) table.histogram();
  for (const p of Plot.all) if (p.canvas.offsetParent) p.draw();
}

// ---- DIA: the window groups (MS2 maps of one group) ----
function renderGroups() {
  const sel = $("hm-group");
  sel.innerHTML = "";
  sel.append(el("option", { value: "", text: "all" }));
  const groups = new Map();
  for (const w of S.run.dia) {
    if (!groups.has(w.group)) groups.set(w.group, []);
    groups.get(w.group).push(w);
  }
  const thermo = !S.run.mobility;
  for (const [g, ws] of groups) {
    const lo = Math.min(...ws.map((w) => w.mz[0])), hi = Math.max(...ws.map((w) => w.mz[1]));
    const where = ws.length <= 3 ? ws.map((w) => `${fmt(w.mz[0], 1)}–${fmt(w.mz[1], 1)}`).join(", ") : `${fmt(lo, 1)}–${fmt(hi, 1)} (${ws.length} windows)`;
    // dia-PASEF numbers its groups; Thermo windows are numbered here
    sel.append(el("option", { value: g, text: thermo ? `${g + 1}: m/z ${where}` : `group ${g}: m/z ${where}` }));
  }
  sel.value = S.map.group === null ? "" : String(S.map.group);
  showGroupChoice();
}

// the window group applies to MS2 maps only
function showGroupChoice() {
  $("hm-group-box").classList.toggle("off", S.map.level !== "2");
}

async function renderRunChoice() {
  const st = await api("state").catch(() => null);
  const sel = $("run-choice");
  sel.innerHTML = "";
  if (!st || st.runs.length < 2) { sel.classList.add("off"); return; }
  sel.classList.remove("off");
  for (const r of st.runs) sel.append(el("option", { value: r.id, text: r.name }));
  sel.value = S.run.id;
}

// ------------------------------------------------------------ heat map

function mapWindow() {
  const r = S.run;
  const ax = S.map.axes;
  // Thermo MS1 maps: the survey scans' m/z range (MS2 scans reach lower)
  const mz = S.map.level === "1" && r.ms1_mz_range ? r.ms1_mz_range : r.mz_range;
  const full = {
    x: ax === "mz_im" ? mz : r.rt_range,
    y: ax === "rt_mz" ? mz : r.im_range,
  };
  return S.map.win || full;
}

// a canvas on screen (a hidden tab's canvases have no size to bin for)
function onScreen(canvas) { return canvas.offsetParent !== null && canvas.clientWidth > 0; }

let mapToken = 0;
async function computeMap() {
  if (!S.run) return;
  // binned for the canvas's size: wait until it is shown
  if (!onScreen($("heat"))) { S.map.stale = true; return; }
  S.map.stale = false;
  const ax = S.map.axes;
  const f = heat.frame();
  const win = mapWindow();
  heat.opts.xLabel = AXES[ax].x; heat.opts.yLabel = AXES[ax].y;
  heat.opts.xScale = AXES[ax].xScale; heat.opts.yScale = AXES[ax].yScale;
  showRange();
  const cut = summed();
  const params = {
    axes: ax, level: S.map.level, x0: win.x[0], x1: win.x[1], y0: win.y[0], y1: win.y[1], nx: f.nx, ny: f.ny,
    im0: ax === "rt_mz" && cut ? cut[0] : null, im1: ax === "rt_mz" && cut ? cut[1] : null,
    mz0: ax === "rt_im" && cut ? cut[0] : null, mz1: ax === "rt_im" && cut ? cut[1] : null,
    rt0: ax === "mz_im" && cut ? cut[0] : null, rt1: ax === "mz_im" && cut ? cut[1] : null,
    floor: S.map.floor,
    group: S.map.level === "2" ? S.map.group : null,
  };
  const token = ++mapToken;
  const rtWin = ax === "mz_im" ? cut || S.run.rt_range : win.x;
  const frames = S.run.tic[S.map.level === "2" ? "ms2" : "ms1"].rt.filter((m) => m * 60 >= rtWin[0] && m * 60 <= rtWin[1]).length;
  $("hm-status").textContent = `binning ${S.map.level === "2" && S.map.group !== null ? "a window group's" : fmtInt(frames)}${S.map.level === "all" ? "+" : ""} ${unitOf()}…`;
  heat.setMessage("");
  try {
    const { buffer, headers } = await api(`runs/${S.run.id}/map?${query(params)}`, { binary: true });
    if (token !== mapToken) return;
    const head = new DataView(buffer, 0, 16);
    const nx = head.getUint32(4, true), ny = head.getUint32(8, true);
    const values = new Float32Array(buffer, 16, nx * ny);
    heat.setGrid({ nx, ny, values, x: win.x.slice(), y: win.y.slice() });
    const took = headers.get("X-Kept") ? "kept from before" : fmtInt(+headers.get("X-Millis")) + " ms";
    $("hm-status").textContent = `${fmtInt(+headers.get("X-Frames"))} ${unitOf()}, ${fmtSi(+headers.get("X-Events"))} ${eventsOf()}, ${took}`;
    $("hm-back").disabled = !S.map.history.length;
    drawOverlay();
  } catch (e) {
    if (e.status === 409 || token !== mapToken) return;
    $("hm-status").textContent = "";
    heat.clear(e.message);
  }
}

// the axis each view sums over: its label, unit, display scale (RT: seconds shown in minutes)
const RANGE = {
  rt_mz: { label: "1/K0 range", unit: "V·s/cm²", key: "im", scale: 1, digits: 3 },
  rt_im: { label: "m/z range", unit: "", key: "mz", scale: 1, digits: 3 },
  mz_im: { label: "RT range", unit: "min", key: "rt", scale: 60, digits: 2 },
};

function fullRange() {
  const r = S.run;
  return S.map.axes === "rt_mz" ? r.im_range : S.map.axes === "rt_im" ? r.mz_range : r.rt_range;
}

// the range the current view sums over (null: all of it)
function summed() {
  return S.map[RANGE[S.map.axes].key];
}

function setRange(r) {
  if (!S.run) return;
  const [a, b] = fullRange();
  if (r) r = [Math.max(a, r[0]), Math.min(b, r[1])];
  // the whole range, or nothing left: no filter
  if (r && (r[1] <= r[0] || (r[0] <= a + 1e-9 && r[1] >= b - 1e-9))) r = null;
  S.map[RANGE[S.map.axes].key] = r;
  computeMap();
  drawOverlay();
  if (S.sel && S.map.axes === "mz_im") showSelection();
}

// the range row of the current view
function showRange() {
  if (!S.run) return;
  const d = RANGE[S.map.axes];
  const [a, b] = fullRange();
  const r = summed();
  $("rng-label").textContent = d.label;
  $("rng-unit").textContent = d.unit;
  for (const id of ["rng-lo", "rng-hi"]) $(id).step = d.key === "im" ? "0.01" : d.key === "rt" ? "0.5" : "1";
  $("rng-lo").value = r ? +(r[0] / d.scale).toFixed(d.digits) : "";
  $("rng-hi").value = r ? +(r[1] / d.scale).toFixed(d.digits) : "";
  $("rng-lo").placeholder = +(a / d.scale).toFixed(d.digits);
  $("rng-hi").placeholder = +(b / d.scale).toFixed(d.digits);
  if (rangeSlider) rangeSlider.set(r ? (r[0] - a) / (b - a) : 0, r ? (r[1] - a) / (b - a) : 1);
  $("rng-full").disabled = !r;
  $("hm-range").classList.toggle("on", !!r);
  $("rng-note").textContent = r ? "" : "all of it";
  // the TIC shades the RT range in view
  const rt = S.map.axes === "mz_im" ? r : mapWindow().x;
  const full = S.map.axes === "mz_im" ? !r : rt[0] <= S.run.rt_range[0] + 1e-6 && rt[1] >= S.run.rt_range[1] - 1e-6;
  if (tic.data) { tic.data.spans = full ? [] : [{ x0: rt[0] / 60, x1: rt[1] / 60, color: "ACCENT/0.12" }]; tic.draw(); }
}

// ---- the noise floor: detector counts below which ion events are left out ----
// the slider's log scale runs to the run's most intense frame peak
function noiseTop() {
  const m = S.run ? Math.max(...S.run.tic.ms1.max, 10) : 1e5;
  return Math.log10(Math.max(10, m));
}
const countsAt = (f) => (f <= 0.001 ? 0 : Math.round(Math.pow(10, f * noiseTop())));
const fractionOf = (c) => (c > 0 ? Math.min(1, Math.log10(Math.max(1, c)) / noiseTop()) : 0);

function setFloor(c) {
  S.map.floor = c > 0 ? c : null;
  showNoise();
  computeMap();
  if (S.sel) showSelection();
}

function showNoise() {
  const c = S.map.floor;
  $("noise").value = c ? c : "";
  if (noiseSlider) noiseSlider.set(fractionOf(c || 0));
  $("noise-off").disabled = !c;
  $("hm-noise").classList.toggle("on", !!c);
  $("noise-note").textContent = c ? "" : "off: every ion event";
}

function zoomTo(win) {
  S.map.history.push(mapWindow());
  S.map.win = win;
  computeMap();
  if (S.sel) showSelection();
}

function back() {
  if (!S.map.history.length) return;
  S.map.win = S.map.history.pop();
  computeMap();
  if (S.sel) showSelection();
}

// the IDs (and the crosshair) in the map's coordinates
function drawOverlay() {
  if (!S.run) return;
  const ax = S.map.axes;
  const pick = (rt, mz, im) => (ax === "rt_mz" ? [rt, mz] : ax === "rt_im" ? [rt, im] : [mz, im]);
  const points = [];
  if (S.ids && $("ov-show").checked) {
    const shown = new Set([...document.querySelectorAll("#ov-classes input:checked")].map((i) => +i.value));
    const d = S.ids;
    const cut = summed();
    // the value of each point on the summed-over axis
    const hidden = (i) => (ax === "rt_mz" ? d.im[i] : ax === "rt_im" ? d.mz[i] : d.rt[i] * 60);
    for (let i = 0; i < d.rt.length; i++) {
      if (!shown.has(d.class[i])) continue;
      if (cut) { const h = hidden(i); if (h === null || h === undefined || h < cut[0] || h > cut[1]) continue; }
      const [x, y] = pick(d.rt[i] * 60, d.mz[i], d.im[i]);
      if (y === null || y === undefined || x === null) continue;
      points.push({ x, y, color: ID_CLASSES[d.class[i]].color, size: d.class[i] > 1 ? 3.4 : 2.4, title: d.title[i], scan: d.scan[i], q: d.q[i], cls: d.class[i] });
    }
  }
  heat.setPoints(points);
  heat.setRegions(mapRegions());
  const c = S.cross;
  const [cx, cy] = pick(c.rt, c.mz, c.im);
  heat.setCross(cx === null && cy === null ? null : { x: cx, y: cy });
}

// The DIA windows in the map's coordinates: m/z bands (RT x m/z), 1/K0 bands
// (RT x 1/K0), boxes (m/z x 1/K0). An MS2 map of one group shows that
// group's; a summed-over range keeps the windows that reach into it.
function mapRegions() {
  const ax = S.map.axes;
  const cut = summed();
  const group = S.map.level === "2" ? S.map.group : null;
  const out = [];
  for (const w of diaShown()) {
    if (group !== null && w.group !== group) continue;
    if (ax !== "rt_mz" && !w.im) continue;
    if (cut && ax === "rt_mz" && w.im && (w.im[1] < cut[0] || w.im[0] > cut[1])) continue;
    if (cut && ax === "rt_im" && (w.mz[1] < cut[0] || w.mz[0] > cut[1])) continue;
    if (ax === "rt_mz") out.push({ y0: w.mz[0], y1: w.mz[1] });
    else if (ax === "rt_im") out.push({ y0: w.im[0], y1: w.im[1] });
    else out.push({ x0: w.mz[0], x1: w.mz[1], y0: w.im[0], y1: w.im[1] });
  }
  return out;
}

// the DIA windows that isolate an m/z (the selection's): their 1/K0 ranges
function windowsOf(mz) {
  return diaShown().filter((w) => w.im && mz >= w.mz[0] && mz <= w.mz[1]);
}

async function loadIds() {
  S.ids = null;
  S.idByScan = new Map();
  if (!S.folder || !S.run) return;
  try {
    S.ids = await api(`runs/${S.run.id}/ids?${query({ results: S.folder.id })}`);
    S.ids.scan.forEach((s, i) => S.idByScan.set(s, i));
    // crosslink results: the linear peptides (many) start hidden, so the crosslinks show
    if (!S.ovTouched && S.ids.class.some((c) => c >= 2)) {
      const linear = document.querySelector('#ov-classes input[value="1"]');
      if (linear) linear.checked = false;
    }
    const n = S.ids.rt.length;
    const ided = S.ids.class.filter((c) => c > 0).length;
    $("ov-count").textContent = n ? `${fmtInt(ided)} identified at 1% (and ${fmtInt(n - ided)} rank-1 matches above it) in this run` : "No matches of these results in this run.";
  } catch (e) {
    $("ov-count").textContent = e.message;
  }
}

// ------------------------------------------------------------ selection (XIC, mobilogram, RT x 1/K0)

let selToken = 0;
async function showSelection() {
  if (!S.run || !S.sel) return;
  $("sel-card").classList.add("shown");
  if (!onScreen($("xic"))) { S.selStale = true; return; }
  S.selStale = false;
  $("sel-mz").value = S.sel.mz.toFixed(4);
  const ax = S.map.axes;
  const win = mapWindow();
  const rt = ax === "mz_im" ? summed() || S.run.rt_range : win.x;
  const gate = [parseFloat($("sel-im0").value), parseFloat($("sel-im1").value)];
  const gated = S.run.mobility && isFinite(gate[0]) && isFinite(gate[1]);
  const f = slice.frame();
  const ms2 = S.map.level === "2";
  const params = {
    mz: S.sel.mz, tol: $("sel-tol").value, unit: $("sel-unit").value, level: ms2 ? "2" : "1",
    rt0: rt[0], rt1: rt[1], nx: f.nx, ny: f.ny, bins: 300, floor: S.map.floor,
    im0: gated ? gate[0] : null, im1: gated ? gate[1] : null,
    // DIA: a fragment's XIC within the window group of the MS2 map
    group: ms2 ? S.map.group : null,
  };
  const token = ++selToken;
  $("sel-status").textContent = "tracing…";
  try {
    const r = await api(`runs/${S.run.id}/selection?${query(params)}`);
    if (token !== selToken) return;
    const level = ms2 ? "MS2 fragment" + (S.map.group !== null ? " (one window group)" : "") : "MS1";
    $("sel-status").textContent = `${level} XIC of m/z ${fmt(r.window[0], 4)}–${fmt(r.window[1], 4)}: ${fmtSi(r.events)} ${eventsOf()}, ${r.millis} ms`;
    const marks = S.sel.rt !== null && S.sel.rt !== undefined ? [{ x: S.sel.rt / 60, color: "INK", dash: [4, 3] }] : [];
    xicPlot.set({ x: [r.rt[0] / 60, r.rt[1] / 60], series: [{ x: r.xic.rt, y: r.xic.y || [], color: "ACCENT", label: "XIC" }], marks });
    if (!S.run.mobility) return;
    // the DIA windows that isolate this m/z (MS1): where along 1/K0 it was fragmented
    const isolating = ms2 ? [] : windowsOf(S.sel.mz);
    mobPlot.set({ x: [S.run.im_range[0], S.run.im_range[1]], series: [{ x: r.mobilogram.im, y: r.mobilogram.y || [], color: "MS2C", fill: "MS2C/0.1", label: "mobilogram" }],
      spans: isolating.map((w) => ({ x0: w.im[0], x1: w.im[1], color: "DIAC/0.14", edge: "DIAC/0.85" })) });
    if (r.slice) {
      slice.setGrid({ nx: r.slice.nx, ny: r.slice.ny, values: decodeFloats(r.slice.values), x: r.slice.x, y: r.slice.y });
      slice.setRegions(isolating.map((w) => ({ y0: w.im[0], y1: w.im[1] })));
      slice.setCross(S.sel.rt !== null && S.sel.rt !== undefined ? { x: S.sel.rt, y: null } : null);
    }
  } catch (e) {
    if (e.status === 409 || token !== selToken) return;
    $("sel-status").textContent = e.message;
  }
}

function select(mz, rt) {
  S.sel = { mz, rt: rt ?? null };
  showSelection();
}

// ------------------------------------------------------------ spectra

async function showSpectrum(which) {
  if (!S.run) return;
  try {
    const s = await api(`runs/${S.run.id}/spectrum?${query(which)}`);
    S.spectrum = s;
    $("idx").value = s.index;
    $("idxtotal").textContent = "of " + fmtInt(s.total);
    $("prev-ms2").disabled = s.prev_ms2 === null;
    $("next-ms2").disabled = s.next_ms2 === null;
    const pill = $("lvl");
    pill.textContent = s.kind === "ms1" ? "MS1" : s.kind === "dia" ? "MS2 · DIA" : "MS2";
    pill.className = "lvl " + s.kind;
    const meta = $("specmeta");
    meta.innerHTML = "";
    const item = (label, value) => meta.append(el("span", {}, label + " ", el("b", { text: value })));
    const mob = S.run.mobility;
    item("RT", fmt(s.rt, 3) + " min");
    // the DIA windows shaded on the spectrum: every window on MS1, a DIA
    // spectrum's own window, a Thermo DIA scan's isolation window
    let windows = [];
    if (s.kind === "ms1") {
      item(mob ? "frame" : "scan", s.frame);
      item("peaks", fmtInt(s.peaks));
      item(mob ? "summed" : "TIC", fmtSi(s.summed));
      windows = diaShown().map((w) => w.mz);
    } else if (s.kind === "dia") {
      const w = s.window;
      item("frame", s.frame);
      item("window group", w.group);
      item("isolation", `m/z ${fmt(w.mz[0], 2)}–${fmt(w.mz[1], 2)}`);
      if (w.im) item("1/K0", `${fmt(w.im[0], 3)}–${fmt(w.im[1], 3)}`);
      item("scans", `${w.scans[0]}–${w.scans[1]}`);
      if (w.ce) item("CE", fmt(w.ce, 1) + " eV");
      item("peaks", fmtInt(s.peaks));
      if (S.dia) windows = [w.mz];
    } else {
      const p = s.precursor || {};
      item(mob ? "precursor" : "scan", p.id);
      item("m/z", fmt(s.precursor_mz ?? p.mz, 4));
      item("charge", s.charge ? s.charge + "+" : "–");
      if (mob) item("1/K0", fmt(p.apex_im, 4));
      const w = s.windows[0];
      if (w) {
        item("isolation", fmt(w.isolation_mz, 3) + " ± " + fmt(w.isolation_width / 2, 2));
        if (w.ce) item("CE", fmt(w.ce, 1) + " eV");
        if (diaShown().length && w.isolation_width > 0) windows = [[w.isolation_mz - w.isolation_width / 2, w.isolation_mz + w.isolation_width / 2]];
      }
      if (mob) item("frames", s.windows.length);
      item("peaks", fmtInt(s.peaks));
      // the results name a spectrum by its precursor (timsTOF) or Thermo native id
      const key = s.native_id || String(p.id);
      const id = S.idByScan.get(key);
      if (id !== undefined && S.ids.title[id]) {
        meta.append(el("span", {}, "identified ", el("button", { class: "link", text: S.ids.title[id] + " (q " + fmt(S.ids.q[id], 4) + ")", onclick: () => openMatchAt(S.run.name, key) })));
      }
    }
    const marks = s.kind === "ms2" && s.precursor_mz ? [{ x: s.precursor_mz, color: "MS2C", dash: [5, 4] }] : [];
    let lo = Infinity, hi = 0;
    for (const m of s.mz) { if (m < lo) lo = m; if (m > hi) hi = m; }
    if (!s.mz.length) { lo = S.run.mz_range[0]; hi = S.run.mz_range[1]; }
    // the windows shaded stay in view (a DIA spectrum's fragments can all lie outside its window)
    for (const [a, b] of windows) { if (a < lo) lo = a; if (b > hi) hi = b; }
    const spans = windows.map(([a, b]) => ({ x0: a, x1: b, color: "DIAC/0.12", edge: "DIAC/0.8" }));
    specPlot.set({ x: [Math.max(0, lo - 10), hi + 10], series: [{ kind: "sticks", x: s.mz, y: s.intensity, color: s.kind === "ms1" ? "INK" : "MS2C" }], marks, spans });
    // line the maps up with it
    S.cross.rt = s.rt * 60;
    if (s.kind === "ms2" && s.precursor) { S.cross.mz = s.precursor_mz ?? s.precursor.mz; S.cross.im = mob ? s.precursor.apex_im : null; }
    drawOverlay();
  } catch (e) {
    status(e.message, "err");
  }
}

// the most intense peak of the spectrum shown within +-half of an m/z (else the m/z)
function nearestPeak(mz, half) {
  const s = S.spectrum;
  if (!s) return mz;
  let best = -1;
  for (let i = 0; i < s.mz.length; i++) {
    if (Math.abs(s.mz[i] - mz) <= half && (best < 0 || s.intensity[i] > s.intensity[best])) best = i;
  }
  return best < 0 ? mz : s.mz[best];
}

function step(delta, ms2Only) {
  if (!S.spectrum) return;
  if (ms2Only) {
    const target = delta > 0 ? S.spectrum.next_ms2 : S.spectrum.prev_ms2;
    if (target !== null) showSpectrum({ index: target });
  } else {
    const i = S.spectrum.index + delta;
    if (i >= 0 && i < S.spectrum.total) showSpectrum({ index: i });
  }
}

// ------------------------------------------------------------ results

async function setFolder(info) {
  S.folder = info;
  $("app").classList.add("shown");
  document.body.classList.add("loaded");
  $("results-card").classList.add("shown");
  $("tabs").classList.remove("off");
  $("res-title").textContent = info.name;
  $("res-path").textContent = info.path;
  $("res-path").title = info.path;
  renderRuns(info);
  const missing = info.runs.filter((r) => !r.found).length;
  status(`Opened ${info.name}: ${fmtInt(info.matches)} matches, ${info.runs.length} runs` + (missing ? ` (${missing} not found where the search read them: use “Locate runs…”)` : "") + ".", missing ? "warn" : "ok");
  table.open(info);
  history.replaceState(null, "", "?" + query({ t: TOKEN, results: info.id }));
  if (S.run) { await loadIds(); drawOverlay(); }
  else {
    // show the first run found
    const first = info.runs.find((r) => r.found && r.tims);
    if (first) await viewRun(first.name);
  }
}

function renderRuns(info) {
  const box = $("res-runs");
  box.innerHTML = "";
  for (const r of info.runs) {
    const state = !r.tims ? "not a .d or .raw run" : r.found ? "" : "not found";
    box.append(el("div", { class: "runrow" + (state ? " missing" : "") },
      el("span", { class: "name", title: r.path || r.searched, text: r.name }),
      state ? el("span", { class: "muted", text: state }) : el("button", { text: "View", onclick: () => viewRun(r.name) })));
  }
}

async function viewRun(name) {
  try {
    status("Opening " + name + "…");
    const info = await api(`results/${S.folder.id}/open_run?${query({ name })}`);
    await setRun(info);
    status("");
  } catch (e) {
    status(e.message, "err");
  }
}

async function locateRuns() {
  status("Choose the folder that holds the runs (or a folder above them)…");
  try {
    const info = await api(`results/${S.folder.id}/locate`, { method: "POST", body: {} });
    if (info.cancelled) { status(""); return; }
    S.folder = info;
    renderRuns(info);
    status(`Found ${info.found} more runs.`, info.found ? "ok" : "warn");
  } catch (e) {
    status(e.message, "err");
  }
}

// a spectrum's match (map point, spectrum link, evidence row)
async function openMatchAt(file, scan, kind) {
  if (!S.folder) return;
  try {
    const r = await api(`results/${S.folder.id}/find?${query({ file, scan, kind })}`);
    await openMatch(r.table, r.row);
  } catch (e) {
    status(e.message, "err");
  }
}

async function openMatch(tableName, row) {
  $("match-card").classList.add("shown");
  await matchView.open(S.folder.id, tableName, row);
  const p = matchView.panel;
  if (EMBED || !p || !p.match) return;
  // the maps follow: the match's run, crosshair and selection
  if (!S.run || S.run.id !== p.run.id) {
    const info = await api(`runs/${p.run.id}/info`);
    await setRun(info);
  }
  S.cross = { rt: p.match.rt * 60, mz: p.match.exp_mz, im: p.match.im };
  drawOverlay();
  select(p.match.exp_mz, p.match.rt * 60);
  if (p.precursor) showSpectrum({ precursor: p.precursor.id });
}

function showMatchOnMaps(p) {
  setTab("raw");
  const m = p.match;
  const rt = m.rt * 60;
  if (S.map.axes === "rt_mz") zoomTo({ x: [rt - 120, rt + 120], y: [m.exp_mz - 6, m.exp_mz + 6] });
  else if (S.map.axes === "rt_im" && m.im) zoomTo({ x: [rt - 120, rt + 120], y: [m.im - 0.08, m.im + 0.08] });
  else if (m.im) zoomTo({ x: [m.exp_mz - 6, m.exp_mz + 6], y: [m.im - 0.08, m.im + 0.08] });
  $("heat-card").scrollIntoView({ behavior: "smooth", block: "start" });
}

function setTab(tab) {
  for (const b of document.querySelectorAll("#tabs button")) b.classList.toggle("on", b.dataset.tab === tab);
  $("raw").hidden = tab !== "raw";
  $("tablesec").hidden = tab !== "table";
  if (tab === "raw") {
    for (const m of HeatMap.all) { m.cache = null; m.paint(); }
    for (const p of Plot.all) if (p.canvas.offsetParent) p.draw();
    if (S.map.stale) computeMap();
    if (S.selStale) showSelection();
  } else {
    table.renderRows();
  }
}

// ------------------------------------------------------------ start

function init() {
  applyTheme(initialTheme());
  heat = new HeatMap($("heat"), {
    onZoom: (win) => zoomTo(win),
    onBack: () => back(),
    onResize: () => computeMap(),
    onHover: (v, point) => {
      if (!v) { $("hm-read").textContent = ""; return; }
      const ax = S.map.axes;
      const x = ax === "mz_im" ? "m/z " + fmt(v.x, 4) : "RT " + fmt(v.x / 60, 3) + " min";
      const y = ax === "rt_mz" ? "m/z " + fmt(v.y, 4) : "1/K0 " + fmt(v.y, 4);
      $("hm-read").textContent = point ? `${point.title} (q ${fmt(point.q, 4)}): click to open` : `${x} · ${y} · ${v.value ? fmtSi(v.value) : "–"}`;
    },
    onClick: (v, point) => {
      if (point && point.title && S.folder) return openMatchAt(S.run.name, point.scan, point.cls === 1 ? "linear" : "crosslink");
      const ax = S.map.axes;
      if (ax === "rt_mz") {
        // the ion under the click: the most intense peak near it in that RT's spectrum
        // (a pixel of the full map spans about a unit of m/z)
        const win = mapWindow();
        const half = Math.max((3 * (win.y[1] - win.y[0])) / heat.frame().ny, v.y * 20e-6);
        showSpectrum({ rt: v.x, level: S.map.level === "2" ? "2" : "1" }).then(() => select(nearestPeak(v.y, half), v.x));
      }
      else if (ax === "rt_im") showSpectrum({ rt: v.x, level: S.map.level === "2" ? "2" : "1" });
      else select(v.x, null);
    },
  });
  slice = new HeatMap($("heat-im"), {
    xLabel: "RT (min)", yLabel: "1/K0", xScale: 1 / 60, margin: { l: 64, r: 64, t: 6, b: 34 },
    onClick: (v) => { if (S.sel) { S.sel.rt = v.x; showSelection(); } showSpectrum({ rt: v.x, level: "1" }); },
    onZoom: (win) => { $("sel-im0").value = win.y[0].toFixed(3); $("sel-im1").value = win.y[1].toFixed(3); showSelection(); },
  });
  tic = new Plot($("tic"), { xLabel: "RT (min)", yLabel: "intensity", formatX: (v) => fmt(v, 3),
    onClick: (x) => showSpectrum({ rt: x * 60, level: "1" }),
    onZoom: (v) => {
      if (S.map.axes === "mz_im") setRange([v[0] * 60, v[1] * 60]);
      else zoomTo({ x: [v[0] * 60, v[1] * 60], y: mapWindow().y });
    } });
  xicPlot = new Plot($("xic"), { xLabel: "RT (min)", yLabel: "intensity", formatX: (v) => fmt(v, 3), onClick: (x) => { S.sel.rt = x * 60; showSpectrum({ rt: x * 60, level: "1" }); } });
  mobPlot = new Plot($("mob"), { xLabel: "1/K0 (V·s/cm²)", yLabel: "intensity" });
  specPlot = new Plot($("plot"), { xLabel: "m/z", yLabel: "intensity", onClick: (x) => { if (S.spectrum) select(x, S.spectrum.rt * 60); } });
  table = new ResultsTable({ onRow: (file, row) => openMatch(file, row) });
  matchView = new MatchView({
    // in a results explorer: the whole viewer at this match, in a new tab
    onShow: (p) => EMBED ? p.match.row >= 0 && window.open(`./?${query({ t: TOKEN, results: S.folder.id, table: p.match.table, row: p.match.row })}`, "_blank", "noopener") : showMatchOnMaps(p),
    onEvidence: (file, scan) => openMatchAt(file, scan),
    onSpectrum: (p) => { setTab("raw"); showSpectrum({ precursor: p.precursor.id }); $("spectrum-card").scrollIntoView({ behavior: "smooth" }); },
  });

  // heat map controls
  const cmap = $("hm-cmap");
  MAP_CHOICES.forEach(([label], i) => cmap.append(el("option", { value: i, text: label })));
  const restyle = () => {
    const [, map, reversed] = MAP_CHOICES[+cmap.value];
    const style = { map, reversed, contrast: $("hm-contrast").value };
    heat.setStyle(style); slice.setStyle(style);
    const kept = JSON.parse(localStorage.getItem("xnova.heat") || "{}");
    localStorage.setItem("xnova.heat", JSON.stringify(Object.assign(kept, { contrast: $("hm-contrast").value })));
  };
  // the default colour map suits the theme: light at the low end on white, dark on the dark panel
  const defaultMap = () => MAP_CHOICES.findIndex(([label]) => label === (isDark() ? "Magma" : "Magma (rev)"));
  const saved = JSON.parse(localStorage.getItem("xnova.heat") || "{}");
  cmap.value = saved.chosen && saved.cmap !== undefined ? saved.cmap : defaultMap();
  if (saved.contrast) $("hm-contrast").value = saved.contrast;
  restyle();
  cmap.addEventListener("change", () => { restyle(); localStorage.setItem("xnova.heat", JSON.stringify({ cmap: cmap.value, contrast: $("hm-contrast").value, chosen: true })); });
  $("theme").addEventListener("click", () => {
    const next = isDark() ? "light" : "dark";
    applyTheme(next);
    localStorage.setItem("xnova.theme", next);
    if (!JSON.parse(localStorage.getItem("xnova.heat") || "{}").chosen) cmap.value = defaultMap();
    restyle();
    redrawAll();
  });
  $("hm-contrast").addEventListener("change", restyle);
  $("hm-axes").addEventListener("change", () => { S.map.axes = $("hm-axes").value; S.map.win = null; S.map.history = []; computeMap(); });
  $("hm-ms").addEventListener("change", () => { S.map.level = $("hm-ms").value; showGroupChoice(); computeMap(); drawOverlay(); if (S.sel) showSelection(); });
  // DIA: an MS2 map of one window group, and the windows drawn or not
  $("hm-group").addEventListener("change", () => {
    const v = $("hm-group").value;
    S.map.group = v === "" ? null : parseInt(v, 10);
    computeMap(); drawOverlay();
    if (S.sel) showSelection();
  });
  $("hm-dia").checked = S.dia;
  $("hm-dia").addEventListener("change", () => {
    S.dia = $("hm-dia").checked;
    localStorage.setItem("xnova.dia", S.dia ? "on" : "off");
    drawOverlay();
    if (S.spectrum) showSpectrum({ index: S.spectrum.index });
    if (S.sel) showSelection();
  });
  $("hm-reset").addEventListener("click", () => { S.map.win = null; S.map.history = []; computeMap(); if (S.sel) showSelection(); });
  $("hm-back").addEventListener("click", back);
  // the summed-over range: typed (Enter or leaving the field), or the sliders (on release)
  const typed = () => {
    const d = RANGE[S.map.axes];
    const lo = parseFloat($("rng-lo").value), hi = parseFloat($("rng-hi").value);
    if (!isFinite(lo) || !isFinite(hi)) { setRange(null); return; }
    setRange([Math.min(lo, hi) * d.scale, Math.max(lo, hi) * d.scale]);
  };
  for (const id of ["rng-lo", "rng-hi"]) {
    $(id).addEventListener("change", typed);
    $(id).addEventListener("keydown", (e) => { if (e.key === "Enter") typed(); });
  }
  const slid = (lo, hi, apply) => {
    if (!S.run) return;
    const [a, b] = fullRange();
    const r = [a + (b - a) * lo, a + (b - a) * hi];
    const d = RANGE[S.map.axes];
    $("rng-lo").value = +(r[0] / d.scale).toFixed(d.digits);
    $("rng-hi").value = +(r[1] / d.scale).toFixed(d.digits);
    if (apply) setRange(r);
  };
  rangeSlider = new DualSlider($("rng-slider"), {
    onInput: (lo, hi) => slid(lo, hi, false),
    onChange: (lo, hi) => slid(lo, hi, true),
  });
  $("rng-full").addEventListener("click", () => setRange(null));
  // the noise floor: typed, or the one-dot slider (applied on release)
  noiseSlider = new DualSlider($("noise-slider"), {
    single: true,
    labels: ["noise floor"],
    onInput: (f) => { const c = countsAt(f); $("noise").value = c || ""; $("noise-note").textContent = c ? "" : "off: every ion event"; },
    onChange: (f) => setFloor(countsAt(f)),
  });
  const typedFloor = () => { const c = parseFloat($("noise").value); setFloor(isFinite(c) && c > 0 ? Math.round(c) : 0); };
  $("noise").addEventListener("change", typedFloor);
  $("noise").addEventListener("keydown", (e) => { if (e.key === "Enter") typedFloor(); });
  $("noise-off").addEventListener("click", () => setFloor(0));
  showNoise();

  // selection controls
  $("sel-mz").addEventListener("change", () => { const v = parseFloat($("sel-mz").value); if (isFinite(v)) select(v, S.sel ? S.sel.rt : null); });
  for (const id of ["sel-tol", "sel-unit", "sel-im0", "sel-im1"]) $(id).addEventListener("change", () => showSelection());
  $("sel-clear-im").addEventListener("click", () => { $("sel-im0").value = ""; $("sel-im1").value = ""; showSelection(); });

  // spectrum navigation
  $("prev").addEventListener("click", () => step(-1));
  $("next").addEventListener("click", () => step(1));
  $("prev-ms2").addEventListener("click", () => step(-1, true));
  $("next-ms2").addEventListener("click", () => step(1, true));
  $("idx").addEventListener("change", () => showSpectrum({ index: parseInt($("idx").value, 10) || 0 }));
  document.addEventListener("keydown", (e) => {
    const tag = (document.activeElement && document.activeElement.tagName) || "";
    if (EMBED) {
      // the explorer steps through its list (up, down) and closes (Escape)
      if (!/INPUT|SELECT|TEXTAREA/.test(tag) && ["ArrowUp", "ArrowDown", "Escape"].includes(e.key)) {
        parent.postMessage({ xnova: "key", key: e.key }, location.origin);
        e.preventDefault();
      }
      return;
    }
    if (/INPUT|SELECT|TEXTAREA/.test(tag) || $("raw").hidden) return;
    if (document.activeElement && document.activeElement.id === "tbl-grid") return;
    if (e.key === "ArrowRight") { step(1, e.shiftKey); e.preventDefault(); }
    if (e.key === "ArrowLeft") { step(-1, e.shiftKey); e.preventDefault(); }
  });

  // opening
  $("open-run").addEventListener("click", () => openRun("pick"));
  $("open-raw").addEventListener("click", () => openRun("pick_raw"));
  $("open-results").addEventListener("click", () => openResults("pick"));
  for (const id of ["open-run", "open-raw", "open-results"]) $(id).addEventListener("keydown", (e) => { if (e.key === "Enter") $(id).click(); });
  $("open-path").addEventListener("click", openPath);
  $("path").addEventListener("keydown", (e) => { if (e.key === "Enter") openPath(); });
  $("run-choice").addEventListener("change", async () => {
    const info = await api(`runs/${$("run-choice").value}/info`);
    await setRun(info);
  });

  // results
  const classes = $("ov-classes");
  ID_CLASSES.forEach((c, i) => {
    const box = el("input", { type: "checkbox", value: i });
    box.checked = i > 0;
    box.addEventListener("change", () => { S.ovTouched = true; drawOverlay(); });
    classes.append(el("label", { class: "swatch" }, box, el("i", { style: `background:${c.color}` }), c.label));
  });
  $("ov-show").addEventListener("change", drawOverlay);
  $("tic-kind").addEventListener("change", () => renderTic(true));
  $("res-locate").addEventListener("click", locateRuns);
  for (const b of document.querySelectorAll("#tabs button")) b.addEventListener("click", () => setTab(b.dataset.tab));
  addFigureButtons();

  if (EMBED && TOKEN) { startEmbed(); return; }
  if (location.protocol === "file:" || !TOKEN) {
    status("Open this page from XNova (Raw data viewer… at the top of its window): XNova serves it and reads the data. Opened from a file, or without XNova's address, it cannot reach XNova.", "err");
    return;
  }
  start();
}

// in a results explorer's spectrum window: the match card alone; the
// explorer opens its matches (window.xnovaMatch) and sets the theme
async function startEmbed() {
  document.body.classList.add("embed");
  $("app").classList.add("shown");
  $("match-card").classList.add("shown");
  $("m-show").textContent = "Open in the raw-data viewer";
  $("m-show").title = "This match in the whole raw-data viewer (its run's heat maps, spectra and results table), in a new tab";
  const params = new URLSearchParams(location.search);
  let ready = null;
  window.xnovaMatch = {
    open: async (table, row) => { await ready; return openMatch(table, row); },
    openScan: async (file, scan, proforma, charge, info) => { await ready; return openScanPanel(file, scan, proforma, charge, info); },
    theme: (name) => { if (name === "dark" || name === "light") { applyTheme(name); redrawAll(); } },
  };
  ready = api(`results/${params.get("results")}/info`).then((info) => { S.folder = info; });
  try {
    await ready;
    const t = params.get("table"), row = params.get("row");
    if (t && row !== null) await openMatch(t, parseInt(row, 10));
  } catch (e) {
    $("m-title").textContent = e.message;
  }
}

// a spectrum annotated with a peptide traced by hand (no match): its MS2,
// and the what-if box to try another
async function openScanPanel(file, scan, proforma, charge, info = {}) {
  $("match-card").classList.add("shown");
  $("m-title").textContent = "Reading the spectrum…";
  try {
    const a = await api(`results/${S.folder.id}/annotate?${query({ file, scan, proforma, charge, model: $("m-model").value })}`);
    const here = "A peptide traced by hand: its chromatogram in every run is in the explorer.";
    const p = {
      match: { title: `${proforma}, ${charge}+ (traced by hand)`, kind: "Linear", class: "Traced", peptide: proforma, partner: "", proteins: "", file, scan, charge,
        rt: info.rt, exp_mz: info.mz, calc_mz: info.mz, ppm: 0, im: null, score: NaN, spectrum_q: NaN, q: NaN, target: true, table: "", row: -1 },
      precursor: null, ms1: { error: here }, xic: { error: here }, mobilogram: { error: here }, ms2: a, evidence: [],
    };
    matchView.request = { folderId: S.folder.id, table: "", row: -1 };
    matchView.retrace = () => openScanPanel(file, scan, proforma, charge, info);
    matchView.panel = p;
    matchView.render(p);
  } catch (e) {
    $("m-title").textContent = e.message;
  }
}

async function start() {
  const st = await showRecent();
  if (!st) return;
  const params = new URLSearchParams(location.search);
  const results = params.get("results");
  if (results) {
    try {
      const info = await api(`results/${results}/info`);
      await setFolder(info);
      const t = params.get("table"), row = params.get("row");
      if (t && row !== null) { await openMatch(t, parseInt(row, 10)); $("match-card").scrollIntoView({ block: "start" }); }
      return;
    } catch (e) {
      status(e.message, "err");
    }
  }
  if (st.runs.length) {
    const info = await api(`runs/${st.runs[st.runs.length - 1].id}/info`);
    await setRun(info);
  }
}

document.addEventListener("DOMContentLoaded", init);
