/* XNova results explorer: data, state, design model, formatting, routing.
   All scripts share one scope (they are concatenated into the page). */
"use strict";

const $ = id => document.getElementById(id);
const esc = s => String(s == null ? "" : s).replace(/[&<>"']/g, c => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;", "'": "&#39;" }[c]));
const clamp = (x, a, b) => Math.max(a, Math.min(b, x));
const isNum = x => typeof x === "number" && isFinite(x);
function el(tag, attrs, html) {
  const e = document.createElement(tag);
  if (attrs) for (const [k, v] of Object.entries(attrs)) {
    if (k === "class") e.className = v; else if (k === "style") e.style.cssText = v;
    else if (k.startsWith("on")) e.addEventListener(k.slice(2), v); else if (v != null && v !== false) e.setAttribute(k, v);
  }
  if (html != null) e.innerHTML = html;
  return e;
}
function debounce(fn, ms) { let t = 0; return (...a) => { clearTimeout(t); t = setTimeout(() => fn(...a), ms); }; }
function uid() { return Math.random().toString(36).slice(2, 9); }

/* ---------- formatting ---------- */
const NF = new Intl.NumberFormat("en-US");
const fmtInt = n => isNum(n) ? NF.format(Math.round(n)) : "–";
function fmtNum(x, d = 2) { return isNum(x) ? x.toFixed(d) : "–"; }
function fmtSig(x, s = 3) {
  if (!isNum(x)) return "–";
  if (x === 0) return "0";
  const a = Math.abs(x);
  if (a >= 1e5 || a < 1e-3) return x.toExponential(Math.max(0, s - 1)).replace("e+", "e");
  return String(+x.toPrecision(s));
}
function fmtP(p) { if (!isNum(p)) return "–"; if (p === 0) return "0"; return p < 0.001 ? p.toExponential(1) : p.toFixed(3); }
function fmtBig(n) {
  if (!isNum(n)) return "–";
  const a = Math.abs(n);
  if (a >= 1e9) return (n / 1e9).toFixed(a >= 1e10 ? 1 : 2) + "B";
  if (a >= 1e6) return (n / 1e6).toFixed(a >= 1e7 ? 1 : 2) + "M";
  if (a >= 1e4) return (n / 1e3).toFixed(1) + "k";
  return fmtInt(n);
}
const MONTHS = ["Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec"];
function parseTime(s) { if (!s) return NaN; const t = Date.parse(s.length === 19 ? s : s); return t; }
function fmtDate(t, withTime = true) {
  if (!isNum(t)) return "–";
  const d = new Date(t);
  const day = `${d.getDate()} ${MONTHS[d.getMonth()]} ${d.getFullYear()}`;
  return withTime ? `${day}, ${String(d.getHours()).padStart(2, "0")}:${String(d.getMinutes()).padStart(2, "0")}` : day;
}
function fmtDuration(min) {
  if (!isNum(min)) return "–";
  if (min < 90) return `${Math.round(min)} min`;
  if (min < 60 * 48) return `${(min / 60).toFixed(1)} h`;
  return `${(min / 1440).toFixed(1)} days`;
}
/* key-value pairs as a table: rows of a key and its value, in as many column
   pairs as the width allows (values are HTML-escaped) */
/* settings as a table of name and value, in as many columns as fit; empty values left out,
   paths free to break after their separators */
function kvTable(pairs) {
  return `<div class="kv">${pairs.filter(([, v]) => v != null && v !== "").map(([k, v]) => `<div><span class="k">${esc(k)}</span><span class="v">${esc(v).replace(/([\\/])/g, "$1<wbr>")}</span></div>`).join("")}</div>`;
}
/* UniProt-style ids: sp|P12345|NAME_HUMAN -> accession P12345, entry NAME_HUMAN */
function accession(id) { const p = String(id || "").split("|"); return p.length >= 3 ? p[1] : String(id || ""); }
function entryName(id) { const p = String(id || "").split("|"); return p.length >= 3 ? p[2] : String(id || ""); }

/* ---------- store: the page's changes, kept in the browser ---------- */
const store = (() => {
  let mem = {}, ok = false;
  try { const k = "__xnova_test"; localStorage.setItem(k, "1"); localStorage.removeItem(k); ok = true; } catch (e) { ok = false; }
  return {
    persistent: ok,
    get(key) { try { const v = ok ? localStorage.getItem(key) : mem[key]; return v ? JSON.parse(v) : null; } catch (e) { return null; } },
    set(key, value) { const v = JSON.stringify(value); try { if (ok) localStorage.setItem(key, v); else mem[key] = v; } catch (e) { mem[key] = v; } },
    remove(key) { try { if (ok) localStorage.removeItem(key); } catch (e) { } delete mem[key]; },
  };
})();

/* ---------- events ---------- */
const bus = (() => {
  const handlers = {};
  return {
    on(evt, fn) { (handlers[evt] = handlers[evt] || []).push(fn); },
    emit(evt, payload) { for (const fn of handlers[evt] || []) { try { fn(payload); } catch (e) { console.error(e); } } },
  };
})();

/* ---------- toasts and tooltips ---------- */
function toast(text, ms = 2600) {
  const t = el("div", { class: "toast" }, esc(text));
  $("toasts").appendChild(t);
  setTimeout(() => t.remove(), ms);
}
const tip = {
  show(html, x, y) {
    const t = $("tip"); t.innerHTML = html; t.classList.add("on");
    const r = t.getBoundingClientRect();
    let left = x + 14, top = y + 14;
    if (left + r.width > innerWidth - 8) left = x - r.width - 14;
    if (top + r.height > innerHeight - 8) top = y - r.height - 14;
    t.style.left = Math.max(8, left) + "px"; t.style.top = Math.max(8, top) + "px";
  },
  hide() { $("tip").classList.remove("on"); },
};

/* ---------- colours ---------- */
const PALETTE = ["#ff5c8a", "#4cc9f0", "#ffd166", "#06d6a0", "#c77dff", "#ff9f1c", "#8ac926", "#f15bb5", "#00bbf9", "#9b5de5", "#e76f51", "#2ec4b6", "#ef476f", "#118ab2", "#b5179e", "#90be6d"];
const PALETTE_LIGHT = ["#cb4537", "#212dbc", "#b7791f", "#086418", "#7b2cbf", "#d1495b", "#3a86ff", "#e36414", "#2a9d8f", "#8338ec", "#6a994e", "#bc4749", "#0077b6", "#9d4edd", "#43aa8b", "#f3722c"];
function paletteColor(i) { return (document.body.dataset.theme === "light" ? PALETTE_LIGHT : PALETTE)[i % PALETTE.length]; }
function cssVar(name) { return getComputedStyle(document.body).getPropertyValue(name).trim(); }

/* ---------- state ---------- */
const S = {
  data: null, key: "", title: "",
  runs: [], samples: [], datasets: [], proteinInfo: {},
  design: null, base: null, version: 0,
  comparisons: [], active: { comparison: null, dataset: null },
  figures: {}, theme: "dark", motion: true,
};

/* the data inside the page: gzip-compressed JSON, base64 */
async function loadData() {
  const text = $("xnova-data").textContent.trim();
  if (!text || text === "XNOVA" + ":DATA") throw new Error("This page holds no results.");
  const bin = atob(text);
  const bytes = new Uint8Array(bin.length);
  for (let i = 0; i < bin.length; i++) bytes[i] = bin.charCodeAt(i);
  if (typeof DecompressionStream === "undefined") throw new Error("This browser cannot unpack the results (it needs DecompressionStream: Chrome 80, Edge 80, Firefox 113, Safari 16.4 or later).");
  const stream = new Blob([bytes]).stream().pipeThrough(new DecompressionStream("gzip"));
  return JSON.parse(await new Response(stream).text());
}

/* a column of a table: by name */
function col(table, name) { if (!table) return null; const c = table.columns.find(c => c.name === name); return c ? c.values : null; }
function tableLength(table) { return table && table.columns.length ? table.columns[0].values.length : 0; }

function prepare(data) {
  S.data = data;
  S.key = "xnova-explorer/" + (data.experiment.folder || data.experiment.name);
  S.runs = data.runs.map((r, i) => ({ ...r, index: i, time: parseTime(r.acquired) }));
  S.proteinInfo = data.protein_info || {};
  S.samples = data.samples.map((s, i) => ({ ...s, index: i }));
  // each run's samples, looked up once (thousands of runs)
  S.runSamples = S.runs.map(() => []);
  S.samples.forEach(s => { for (const r of s.runs) if (S.runSamples[r]) S.runSamples[r].push(s.index); });
  // each dataset once, on a log2 scale (NaN for none): the statistics use it
  const byName = new Map(S.samples.map((s, i) => [s.name, i]));
  S.datasets = data.datasets.map(d => {
    const n = d.ids.length, m = d.samples.length, values = d.values, log = d.scale === "intensity";
    // a folder's datasets come as log2 already
    const lg = d.log2 || (values instanceof Float32Array && !log ? values : new Float32Array(n * m));
    if (lg !== values && lg !== d.log2) for (let k = 0; k < n * m; k++) { const x = values[k]; lg[k] = x == null || x !== x ? NaN : (log ? (x > 0 ? Math.log2(x) : NaN) : x); }
    const sampleIndex = d.samples.map(name => byName.has(name) ? byName.get(name) : -1);
    d.values = null;
    return { ...d, n, m, log2: lg, sampleIndex, rowIndex: null };
  });
  S.active.dataset = (S.datasets.find(d => d.level === "protein") || S.datasets[0] || {}).id || null;
  S.base = baseDesign();
  const saved = store.get(S.key) || {};
  S.title = saved.title || data.experiment.name;
  S.theme = saved.theme || "dark";
  S.motion = saved.motion !== false;
  S.figures = saved.figures || {};
  S.design = applySaved(S.base, saved.design);
  S.tables = saved.tables && typeof saved.tables === "object" ? saved.tables : {};
  restoreDerived(saved.derived);
  S.comparisons = Array.isArray(saved.comparisons) ? saved.comparisons : [];
  if (saved.dataset && S.datasets.some(d => d.id === saved.dataset)) S.active.dataset = saved.dataset;
  if (!S.comparisons.length) S.comparisons = defaultComparisons();
  S.active.comparison = (S.comparisons.find(c => c.id === saved.comparison) || S.comparisons[0] || {}).id || null;
}

/* everything the page keeps of its changes (and a view file holds) */
function viewState() {
  const design = { samples: {}, order: S.design.conditions.map(c => c.name), colors: {} };
  for (const s of S.design.samples) design.samples[s.name] = { condition: s.condition, include: s.include, bio_rep: s.bio_rep, batch: s.batch };
  for (const c of S.design.conditions) design.colors[c.name] = c.color;
  return { v: 1, title: S.title, theme: S.theme, motion: S.motion, figures: S.figures, design, comparisons: S.comparisons, comparison: S.active.comparison, dataset: S.active.dataset, derived: S.derived || [], tables: S.tables || {} };
}
const save = debounce(() => store.set(S.key, viewState()), 300);
/* the view as a file, to give someone (with the page) or to keep: design,
   comparisons, derived quantities, figure settings, title */
function exportView() {
  const view = { kind: "xnova-explorer-view", experiment: S.data.experiment.name, saved: new Date().toISOString(), xnova: S.data.xnova, ...viewState() };
  download(`${String(S.title).replace(/[^\w.-]+/g, "_")}.xnova-view.json`, JSON.stringify(view, null, 1), "application/json");
}
function importView() {
  const input = el("input", { type: "file", accept: ".json,application/json" });
  input.onchange = async () => {
    const file = input.files[0];
    if (!file) return;
    let view;
    try { view = JSON.parse(await file.text()); } catch (e) { toast(`${file.name}: not a view file`); return; }
    if (!view || view.kind !== "xnova-explorer-view" || !view.design) { toast(`${file.name}: not a results explorer view`); return; }
    const known = new Set(S.samples.map(s => s.name)), theirs = Object.keys(view.design.samples || {});
    const shared = theirs.filter(n => known.has(n)).length;
    if (!shared) { toast(`${file.name}: none of its samples are in this page`); return; }
    if (view.experiment !== S.data.experiment.name && !confirm(`This view was saved for "${view.experiment}"; ${shared} of its ${theirs.length} samples are here. Use it?`)) return;
    const { kind, experiment, saved, xnova, ...state } = view;
    store.set(S.key, state);
    location.reload();
  };
  input.click();
}

/* ---------- the design: samples, conditions, which samples count ---------- */
function baseDesign() {
  const conditions = [];
  const samples = S.samples.map(s => {
    if (!conditions.some(c => c.name === s.condition)) conditions.push({ name: s.condition, color: null });
    return { name: s.name, condition: s.condition, include: s.kind !== "excluded" && s.kind !== "exclude", bio_rep: s.bio_rep || "", batch: s.batch || "", kind: s.kind || "sample" };
  });
  conditions.forEach((c, i) => c.color = paletteColor(i));
  return { samples, conditions };
}
function applySaved(base, saved) {
  const design = { samples: base.samples.map(s => ({ ...s })), conditions: base.conditions.map(c => ({ ...c })) };
  if (!saved || !saved.samples) return design;
  for (const s of design.samples) {
    const e = saved.samples[s.name];
    if (!e) continue;
    if (typeof e.condition === "string" && e.condition) s.condition = e.condition;
    if (typeof e.include === "boolean") s.include = e.include;
    if (typeof e.bio_rep === "string") s.bio_rep = e.bio_rep;
    if (typeof e.batch === "string") s.batch = e.batch;
  }
  const order = Array.isArray(saved.order) ? saved.order : [];
  const used = new Set(design.samples.map(s => s.condition));
  const names = [...order.filter(n => used.has(n) || (saved.colors && n in saved.colors)), ...[...used].filter(n => !order.includes(n))];
  design.conditions = names.map((name, i) => ({ name, color: (saved.colors && saved.colors[name]) || (base.conditions.find(c => c.name === name) || {}).color || paletteColor(i) }));
  return design;
}
function designChanged(why) {
  // drop conditions nothing uses, unless just created
  S.version++;
  save();
  bus.emit("design", why);
}
function condition(name) { return S.design.conditions.find(c => c.name === name); }
function conditionColor(name) { const c = condition(name); return c ? c.color : "#999"; }
function sampleOf(i) { return S.design.samples[i]; }
function included(i) { const s = S.design.samples[i]; return !!s && s.include; }
let countsCache = { version: -1, counts: {} };
function conditionCounts() {
  if (countsCache.version === S.version && countsCache.design === S.design) return countsCache.counts;
  const counts = {};
  for (const s of S.design.samples) if (s.include) counts[s.condition] = (counts[s.condition] || 0) + 1;
  countsCache = { version: S.version, design: S.design, counts };
  return counts;
}
/* the design's differences from the search's */
function designEdits() {
  let left = 0, moved = 0, other = 0;
  S.design.samples.forEach((s, i) => {
    const b = S.base.samples[i];
    if (s.include !== b.include) left++;
    if (s.condition !== b.condition) moved++;
    if (s.bio_rep !== b.bio_rep || s.batch !== b.batch) other++;
  });
  return { left, moved, other, any: left + moved + other > 0 };
}
/* conditions that are really groups: more than one included sample */
function groupConditions() {
  const counts = conditionCounts();
  return S.design.conditions.filter(c => (counts[c.name] || 0) >= 2).map(c => c.name);
}
/* the runs of a sample, and the samples of a run */
function runSamples(runIndex) { return S.runSamples[runIndex] || []; }
function runIncluded(runIndex) { const ss = runSamples(runIndex); return ss.length === 0 || ss.some(i => included(i)); }
function runCondition(runIndex) { const ss = runSamples(runIndex); return ss.length === 1 ? S.design.samples[ss[0]].condition : (ss.length ? "several" : ""); }
function runColor(runIndex) { const ss = runSamples(runIndex); return ss.length === 1 ? conditionColor(S.design.samples[ss[0]].condition) : cssVar("--muted"); }

/* comparisons made when none were saved: each condition against the first, when there are groups */
function defaultComparisons() {
  const groups = groupConditions();
  const ds = S.active.dataset;
  if (groups.length < 2 || !ds) return [];
  const ref = groups[0];
  return groups.slice(1, 13).map(g => newComparison([g], [ref], ds));
}
function newComparison(num, den, dataset) {
  return { id: uid(), num, den, dataset, test: "welch", correction: "bh", minValid: 2, impute: "none", normalize: "none", fc: 1, q: 0.05, useP: false };
}
function comparisonName(c) { return `${c.num.join(" + ")} vs ${c.den.join(" + ")}`; }
function dataset(id) { return S.datasets.find(d => d.id === id); }

/* protein information: gene, description, organism, length */
function info(id) {
  const i = S.proteinInfo[id];
  return i ? { gene: i[0] || "", description: i[1] || "", organism: i[2] || "", length: i[3] || 0 } : { gene: "", description: "", organism: "", length: 0 };
}
function geneOf(id) { const i = info(id); return i.gene || entryName(id); }
function organismOf(id) { return info(id).organism || ""; }

/* modified peptides: [+42.0106]-PEPT[+79.9663]IDE -> residues with their
   modifications (mod), the N-terminus' on the first (nterm), a C-terminus'
   (PEPTIDE-[x]) on the last (cterm) */
function parsePeptide(p) {
  const out = []; let i = 0; const s = String(p || "");
  let nterm = null, dash = false;
  const end = (at, close) => { const j = s.indexOf(close, at); return j < 0 ? s.length : j; };
  if (s.startsWith("[")) { const j = end(0, "]"); nterm = s.slice(1, j); i = j + 1; if (s[i] === "-") i++; }
  while (i < s.length) {
    const c = s[i];
    if (c === "[" || c === "(") { const j = end(i, c === "[" ? "]" : ")"); if (out.length) out[out.length - 1][dash ? "cterm" : "mod"] = s.slice(i + 1, j); i = j + 1; continue; }
    if (c === "-") { dash = out.length > 0; i++; continue; }
    out.push({ aa: c, mod: null }); dash = false; i++;
  }
  if (nterm && out.length) out[0].nterm = nterm;
  return out;
}
function peptideHtml(p) {
  return `<span class="seq">${parsePeptide(p).map(r => r.mod || r.nterm || r.cterm ? `<span class="mod" title="${esc([r.nterm ? "N-term " + r.nterm : "", r.mod || "", r.cterm ? "C-term " + r.cterm : ""].filter(Boolean).join(" "))}">${esc(r.aa)}</span>` : esc(r.aa)).join("")}</span>`;
}

/* ---------- pages and routing ---------- */
const ICONS = {
  overview: '<svg viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="2" stroke-linecap="round"><rect x="3" y="3" width="7" height="9" rx="2"/><rect x="14" y="3" width="7" height="5" rx="2"/><rect x="14" y="12" width="7" height="9" rx="2"/><rect x="3" y="16" width="7" height="5" rx="2"/></svg>',
  experiment: '<svg viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="2" stroke-linecap="round"><path d="M9 3h6M10 3v6l-5 9a2 2 0 0 0 1.7 3h10.6a2 2 0 0 0 1.7-3l-5-9V3"/></svg>',
  qc: '<svg viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="2" stroke-linecap="round"><path d="M3 12h4l3-8 4 16 3-8h4"/></svg>',
  proteins: '<svg viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="2" stroke-linecap="round"><circle cx="6" cy="6" r="2.5"/><circle cx="18" cy="8" r="2.5"/><circle cx="9" cy="18" r="2.5"/><path d="M8 7.5 16 8M7.5 8.5l1.2 7.2M16.5 10l-5.5 6.5"/></svg>',
  peptides: '<svg viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="2" stroke-linecap="round"><path d="M4 7h16M4 12h10M4 17h13"/></svg>',
  crosslinks: '<svg viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="2" stroke-linecap="round"><path d="M4 6h7M13 18h7M8 6c0 6 8 6 8 12"/></svg>',
  compare: '<svg viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="2" stroke-linecap="round"><path d="M3 21h18M5 18l3-6M19 18l-3-6M12 18V4"/><circle cx="7" cy="8" r="1.4"/><circle cx="17" cy="6" r="1.4"/></svg>',
  gear: '<svg viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="2" stroke-linecap="round"><circle cx="12" cy="12" r="3"/><path d="M19.4 15a1.7 1.7 0 0 0 .3 1.8l.1.1a2 2 0 1 1-2.8 2.8l-.1-.1a1.7 1.7 0 0 0-1.8-.3 1.7 1.7 0 0 0-1 1.5V21a2 2 0 1 1-4 0v-.1a1.7 1.7 0 0 0-1.1-1.5 1.7 1.7 0 0 0-1.8.3l-.1.1a2 2 0 1 1-2.8-2.8l.1-.1a1.7 1.7 0 0 0 .3-1.8 1.7 1.7 0 0 0-1.5-1H3a2 2 0 1 1 0-4h.1a1.7 1.7 0 0 0 1.5-1.1 1.7 1.7 0 0 0-.3-1.8l-.1-.1a2 2 0 1 1 2.8-2.8l.1.1a1.7 1.7 0 0 0 1.8.3H9a1.7 1.7 0 0 0 1-1.5V3a2 2 0 1 1 4 0v.1a1.7 1.7 0 0 0 1 1.5 1.7 1.7 0 0 0 1.8-.3l.1-.1a2 2 0 1 1 2.8 2.8l-.1.1a1.7 1.7 0 0 0-.3 1.8V9a1.7 1.7 0 0 0 1.5 1H21a2 2 0 1 1 0 4h-.1a1.7 1.7 0 0 0-1.5 1z"/></svg>',
  popout: '<svg viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="2" stroke-linecap="round"><path d="M14 4h6v6M20 4l-9 9M18 14v5a1 1 0 0 1-1 1H5a1 1 0 0 1-1-1V7a1 1 0 0 1 1-1h5"/></svg>',
  trace: '<svg viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="2" stroke-linecap="round"><path d="M3 18h3l3-11 4 15 3-9 2 5h3"/></svg>',
  pathways: '<svg viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="2" stroke-linecap="round"><circle cx="5" cy="6" r="2"/><circle cx="19" cy="6" r="2"/><circle cx="12" cy="18" r="2"/><path d="M7 6h10M6 8l5 8M18 8l-5 8"/></svg>',
  multivariate: '<svg viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="2" stroke-linecap="round"><ellipse cx="9" cy="10" rx="5" ry="4"/><ellipse cx="16" cy="15" rx="4" ry="3"/><circle cx="8" cy="10" r=".8"/><circle cx="16" cy="15" r=".8"/></svg>',
  distributions: '<svg viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="2" stroke-linecap="round"><path d="M6 3c-3 6 3 12 0 18M12 3c-4 6 4 12 0 18M18 3c-2 6 2 12 0 18"/></svg>',
  edit: '<svg viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="2" stroke-linecap="round"><path d="M4 20h4L19 9l-4-4L4 16v4zM14 6l4 4"/></svg>',
  download: '<svg viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="2" stroke-linecap="round"><path d="M12 4v11m-5-5 5 5 5-5M5 20h14"/></svg>',
  close: '<svg viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="2" stroke-linecap="round"><path d="M6 6l12 12M18 6 6 18"/></svg>',
  plus: '<svg viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="2" stroke-linecap="round"><path d="M12 5v14M5 12h14"/></svg>',
};
const PAGES = [
  { id: "overview", label: "Overview", group: "" },
  { id: "experiment", label: "Experiment", group: "" },
  { id: "qc", label: "QC over time", group: "" },
  { id: "proteins", label: "Proteins", group: "Results", when: () => tableLength(S.data.proteins) > 0, count: () => tableLength(S.data.proteins) },
  { id: "peptides", label: "Peptides", group: "Results", when: () => tableLength(S.data.peptides) > 0, count: () => tableLength(S.data.peptides) },
  { id: "crosslinks", label: "Crosslinks", group: "Results", when: () => tableLength(S.data.crosslinks) > 0, count: () => tableLength(S.data.crosslinks) },
  { id: "trace", label: "Trace", group: "Results", when: () => typeof XN !== "undefined" && !!XN },
  { id: "compare", label: "Comparisons", group: "Statistics", when: () => S.datasets.length > 0 },
  { id: "multivariate", label: "Multivariate", group: "Statistics", when: () => S.datasets.length > 0 },
  { id: "distributions", label: "Distributions", group: "Statistics", when: () => S.datasets.length > 0 },
  { id: "pathways", label: "Pathways", group: "Statistics", when: () => S.datasets.length > 0 },
];
const RENDER = {};          // page id -> render function (set by the page scripts)
const dirty = new Set();    // pages to render again when shown
let current = "";
function buildNav() {
  let html = "", group = null;
  for (const p of PAGES) {
    if (p.when && !p.when()) continue;
    if (p.group !== group) { if (p.group) html += `<div class="navlabel">${esc(p.group)}</div>`; group = p.group; }
    const count = p.count ? `<span class="count">${fmtBig(p.count())}</span>` : "";
    html += `<a href="#/${p.id}" data-page="${p.id}">${ICONS[p.id] || ""}<span>${esc(p.label)}</span>${count}</a>`;
  }
  $("nav").innerHTML = html;
}
function route() {
  const id = (location.hash.match(/^#\/([\w-]+)/) || [])[1] || "overview";
  const page = PAGES.find(p => p.id === id && (!p.when || p.when())) ? id : "overview";
  show(page);
}
function show(id) {
  if (current && current !== id) window.scrollTo(0, 0);
  current = id;
  for (const p of PAGES) { const sec = $("page-" + p.id); if (sec) sec.classList.toggle("on", p.id === id); }
  document.querySelectorAll("#nav a").forEach(a => a.classList.toggle("on", a.dataset.page === id));
  $("crumbpage").textContent = (PAGES.find(p => p.id === id) || {}).label || "";
  const sec = $("page-" + id);
  if (sec && (!sec.dataset.ready || dirty.has(id))) { sec.dataset.ready = "1"; dirty.delete(id); render(id); }
  tip.hide();
}
function render(id) {
  const sec = $("page-" + id);
  if (!sec || !RENDER[id]) return;
  try { RENDER[id](sec); addHelp(sec); } catch (e) { console.error(e); sec.innerHTML = `<div class="card glass"><div class="empty">This page could not be drawn: ${esc(e.message)}</div></div>`; }
}
/* a change that affects pages: the one shown is drawn again now, the others when shown */
function invalidate(...ids) {
  for (const id of (ids.length ? ids : PAGES.map(p => p.id))) {
    if (id === current) render(id); else dirty.add(id);
  }
}
function go(id, then) { if (current === id) { if (then) then(); return; } location.hash = "#/" + id; if (then) setTimeout(then, 60); }
