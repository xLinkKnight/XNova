"use strict";
// Shared helpers of the raw-data viewer: the API (with this session's token),
// number formatting, nice axis ticks, and colour maps.

const $ = (id) => document.getElementById(id);
const TOKEN = new URLSearchParams(location.search).get("t") || "";
// in a frame of a results explorer's spectrum window: the match card alone,
// opened (and stepped through) by the explorer
const EMBED = new URLSearchParams(location.search).get("embed") === "match" && window.parent !== window;

// ---- XNova's colours (app.css), read again when the theme changes ----
const AXIS_FONT = "11px -apple-system, BlinkMacSystemFont, 'Segoe UI', Roboto, sans-serif";
let INK = "#2d3036", MUTED = "#686460", LINE = "#eae2e6", ACCENT = "#da0078", PANEL = "#ffffff", MS2C = "#b45309", OKC = "#197837";
// DIA isolation windows: light blue
let DIAC = "#3b9ad9";

function readTheme() {
  const css = getComputedStyle(document.documentElement);
  const v = (name, fallback) => (css.getPropertyValue(name) || "").trim() || fallback;
  INK = v("--ink", INK); MUTED = v("--muted", MUTED); LINE = v("--line", LINE); ACCENT = v("--accent", ACCENT);
  PANEL = v("--card", PANEL); MS2C = v("--ms2", MS2C); OKC = v("--ok", OKC); DIAC = v("--dia", DIAC);
}

function isDark() { return document.documentElement.dataset.theme === "dark"; }

// The theme: XNova's own (when it opened the page), the last chosen, else the system's
function initialTheme() {
  const asked = new URLSearchParams(location.search).get("theme");
  if (asked === "dark" || asked === "light") return asked;
  const saved = localStorage.getItem("xnova.theme");
  if (saved) return saved;
  return window.matchMedia && window.matchMedia("(prefers-color-scheme: dark)").matches ? "dark" : "light";
}
function applyTheme(name) {
  document.documentElement.dataset.theme = name;
  readTheme();
}

// "#rgb" or "#rrggbb" as [r, g, b]
function rgbOf(hex) {
  const h = hex.trim().replace("#", "");
  const n = parseInt(h.length === 3 ? h.split("").map((c) => c + c).join("") : h, 16);
  return Number.isNaN(n) ? [255, 255, 255] : [(n >> 16) & 255, (n >> 8) & 255, n & 255];
}

// A colour by name ("INK", "ACCENT/0.1": with an alpha), looked up when
// drawn: plots keep names, so a theme switch or a light figure redraws them
// in its own colours. Other colours pass through.
function themed(c) {
  if (typeof c !== "string") return c;
  const m = c.match(/^(INK|MUTED|LINE|ACCENT|PANEL|MS2C|OKC|DIAC)(?:\/([\d.]+))?$/);
  if (!m) return c;
  const v = { INK, MUTED, LINE, ACCENT, PANEL, MS2C, OKC, DIAC }[m[1]];
  return m[2] ? alpha(v, parseFloat(m[2])) : v;
}

// a colour with an alpha, as rgba()
function alpha(hex, a) {
  const [r, g, b] = rgbOf(hex);
  return `rgba(${r},${g},${b},${a})`;
}

class ApiError extends Error {
  constructor(status, message) { super(message); this.status = status; }
}

async function api(path, { method = "GET", body = null, binary = false, signal = null } = {}) {
  const opts = { method, headers: { "X-XNova-Token": TOKEN }, signal };
  if (body !== null) {
    opts.headers["Content-Type"] = "application/json";
    opts.body = typeof body === "string" ? body : JSON.stringify(body);
  }
  let r;
  try {
    r = await fetch("/api/" + path, opts);
  } catch (e) {
    if (e.name === "AbortError") throw e;
    // no answer at all: XNova (which serves this page) was closed or restarted
    serverGone();
    throw new ApiError(0, OFFLINE);
  }
  if (!r.ok) {
    let message = r.status + " " + r.statusText;
    try { const j = await r.json(); if (j.error) message = j.error; } catch (_) { /* not JSON */ }
    throw new ApiError(r.status, message);
  }
  if (binary) return { buffer: await r.arrayBuffer(), headers: r.headers };
  return r.json();
}

const OFFLINE = "XNova is not answering: the raw-data viewer works only while the XNova window that opened it is open. " +
  "Open the viewer again from XNova (Raw data viewer… at the top of its window): each start of XNova gives the page a new address.";

// say it once, plainly, and grey the page out
function serverGone() {
  if (document.body.classList.contains("offline")) return;
  document.body.classList.add("offline");
  status(OFFLINE, "err");
}

function query(params) {
  return Object.entries(params)
    .filter(([, v]) => v !== null && v !== undefined && v !== "")
    .map(([k, v]) => encodeURIComponent(k) + "=" + encodeURIComponent(v)).join("&");
}

function status(message, kind) {
  const box = $("status");
  if (!message) { box.className = ""; box.textContent = ""; return; }
  box.textContent = message;
  box.className = "shown " + (kind || "info");
}

function el(tag, attrs = {}, ...children) {
  const e = document.createElement(tag);
  for (const [k, v] of Object.entries(attrs)) {
    if (v === null || v === undefined || v === false) continue;
    if (k === "class") e.className = v;
    else if (k === "text") e.textContent = v;
    else if (k.startsWith("on")) e.addEventListener(k.slice(2), v);
    else if (k === "style") e.style.cssText = v;
    else e.setAttribute(k, v === true ? "" : v);
  }
  for (const c of children.flat()) {
    if (c === null || c === undefined || c === false) continue;
    e.append(c instanceof Node ? c : document.createTextNode(String(c)));
  }
  return e;
}

// ---- numbers ----
function fmt(v, digits = 4) {
  if (v === null || v === undefined || Number.isNaN(v)) return "–";
  if (typeof v !== "number") return String(v);
  if (v !== 0 && (Math.abs(v) >= 1e6 || Math.abs(v) < 1e-3)) return v.toExponential(2);
  return Number(v.toFixed(digits)).toString();
}
function fmtInt(v) {
  if (v === null || v === undefined || Number.isNaN(v)) return "–";
  return Math.round(v).toLocaleString("en-US");
}
function fmtSi(v) {
  if (!isFinite(v)) return "–";
  const a = Math.abs(v);
  if (a >= 1e9) return (v / 1e9).toFixed(a >= 1e10 ? 0 : 1) + "G";
  if (a >= 1e6) return (v / 1e6).toFixed(a >= 1e7 ? 0 : 1) + "M";
  if (a >= 1e3) return (v / 1e3).toFixed(a >= 1e4 ? 0 : 1) + "k";
  return String(Math.round(v * 100) / 100);
}

// Ticks at 1, 2 or 5 times a power of ten
function niceTicks(lo, hi, count) {
  if (!(hi > lo)) return [];
  const raw = (hi - lo) / Math.max(1, count);
  const p = Math.pow(10, Math.floor(Math.log10(raw)));
  const f = raw / p;
  const step = (f < 1.5 ? 1 : f < 3 ? 2 : f < 7 ? 5 : 10) * p;
  const out = [];
  for (let v = Math.ceil(lo / step) * step; v <= hi + step * 1e-9; v += step) out.push(Math.abs(v) < step * 1e-9 ? 0 : v);
  return out;
}
function tickText(v, ticks) {
  const step = ticks.length > 1 ? Math.abs(ticks[1] - ticks[0]) : Math.abs(v) || 1;
  const d = Math.max(0, Math.min(6, -Math.floor(Math.log10(step) + 1e-9)));
  return v.toFixed(d);
}

// ---- colour maps: 10 samples each (low to high), interpolated to 256 ----
const COLOR_MAPS = {
  inferno: "000004 1b0c42 4b0c6b 781c6d a52c60 cf4446 ed6925 fb9a06 f7d03c fcffa4",
  viridis: "440154 482878 3e4a89 31688e 26828e 1f9e89 35b779 6dcd59 b4de2c fde725",
  magma: "000004 180f3e 451077 721f81 9f2f7f cd4071 f1605d fd9567 fec98d fcfdbf",
  plasma: "0d0887 47039f 7301a8 9c179e bd3786 d8576b ed7953 fa9e3b fdc926 f0f921",
  cividis: "00204d 00336f 39486b 575c6d 707173 8a8779 a69d75 c4b56c e4cf5b ffea46",
  turbo: "30123b 4662d7 36aaf9 1ae4b6 72fe5e c7ef34 faba39 f66b19 cb2a04 7a0403",
  hot: "0b0000 4d0000 900000 d20000 ff1700 ff5900 ff9b00 ffdd00 ffff3a ffffff",
  jet: "00007f 0000e8 0050ff 00c4ff 4affad adff4a ffd700 ff6a00 e80000 7f0000",
  greys: "ffffff f0f0f0 d9d9d9 bdbdbd 969696 737373 525252 252525 101010 000000",
};
// [label, map, reversed]: reversed maps start light, for a white page
const MAP_CHOICES = [
  ["Inferno (rev)", "inferno", true], ["Inferno", "inferno", false],
  ["Viridis (rev)", "viridis", true], ["Viridis", "viridis", false],
  ["Magma (rev)", "magma", true], ["Magma", "magma", false], ["Plasma (rev)", "plasma", true],
  ["Cividis (rev)", "cividis", true], ["Turbo", "turbo", false],
  ["Hot (rev)", "hot", true], ["Jet", "jet", false], ["Greys (rev)", "greys", false],
];
const lutCache = new Map();
// 256 x RGB; `toe`: the lowest 12% fade in from the card's colour (white, or
// the dark theme's panel)
function colorLut(name, reversed, toe = true) {
  const key = name + reversed + toe + PANEL;
  if (lutCache.has(key)) return lutCache.get(key);
  let stops = COLOR_MAPS[name].split(" ").map((h) => [0, 2, 4].map((i) => parseInt(h.slice(i, i + 2), 16)));
  if (reversed) stops = stops.reverse();
  const back = rgbOf(PANEL);
  const lut = new Uint8ClampedArray(256 * 3);
  for (let i = 0; i < 256; i++) {
    const t = (i / 255) * (stops.length - 1), a = Math.floor(t), b = Math.min(stops.length - 1, a + 1), f = t - a;
    for (let c = 0; c < 3; c++) {
      let v = stops[a][c] + (stops[b][c] - stops[a][c]) * f;
      if (toe && i < 31) v = back[c] + (v - back[c]) * (0.25 + 0.75 * (i / 31));
      lut[i * 3 + c] = v;
    }
  }
  lutCache.set(key, lut);
  return lut;
}

// Identification classes (as the server numbers them) and their colours,
// as in XNova's mobiligram
const ID_CLASSES = [
  { label: "not identified at 1%", color: "#bebebe" },
  { label: "linear peptide", color: "#0072b2" },
  { label: "loop-link", color: "#cc79a7" },
  { label: "crosslink, within a protein", color: "#ff9d35" },
  { label: "crosslink, between proteins", color: "#ff523b" },
  { label: "crosslink, multivalent", color: "#6fb120" },
];

// Ion series colours of annotated spectra (as the Annotated spectra tab)
const SERIES_COLORS = {
  b: "#1f77b4", y: "#d62728", c: "#2ca02c", z: "#ff7f0e", a: "#9467bd", x: "#8c564b",
  precursor: "#5a5a5a", immonium: "#17becf", internal: "#e377c2", other: "#bcbd22", diagnostic: "#7c3aed",
};
const STUB_COLORS = ["#009688", "#e69f00", "#cc0099", "#56b4e9", "#8d6e63", "#607d8b"];
function seriesColor(s) {
  if (!s) return "#a8a8a8";
  if (s.startsWith("stub")) return STUB_COLORS[(parseInt(s.slice(4), 10) || 0) % STUB_COLORS.length];
  return SERIES_COLORS[s] || "#a8a8a8";
}

function decodeFloats(b64) {
  const bin = atob(b64);
  const bytes = new Uint8Array(bin.length);
  for (let i = 0; i < bin.length; i++) bytes[i] = bin.charCodeAt(i);
  return new Float32Array(bytes.buffer);
}

// ---- one slider with two dots: a range. The span between the dots is in the
// accent colour; the dots cannot cross. Values are fractions 0..1. With
// `single`, one dot: a threshold, with the part kept (right of it) in the
// accent colour. ----
const KNOB = 16;
class DualSlider {
  constructor(root, { onInput = null, onChange = null, minGap = 0.002, labels = ["range start", "range end"], single = false } = {}) {
    this.root = root;
    this.single = single;
    this.lo = 0;
    this.hi = 1;
    this.minGap = minGap;
    this.onInput = onInput;
    this.onChange = onChange;
    root.classList.add("dual");
    root.innerHTML = "";
    this.span = el("div", { class: "dual-span" });
    this.knobs = (single ? labels.slice(0, 1) : labels).map((label) => el("button", { class: "dual-knob", type: "button", role: "slider", "aria-label": label, "aria-valuemin": "0", "aria-valuemax": "100" }));
    root.append(el("div", { class: "dual-track" }), this.span, ...this.knobs);
    this.knobs.forEach((k, i) => {
      k.addEventListener("pointerdown", (e) => { e.stopPropagation(); this.grab(e, i); });
      k.addEventListener("keydown", (e) => this.key(e, i));
    });
    // a press on the track moves the nearer dot there, and drags it
    root.addEventListener("pointerdown", (e) => {
      if (e.button !== 0) return;
      const f = this.fraction(e);
      const i = this.single || f < this.lo ? 0 : f > this.hi ? 1 : f - this.lo <= this.hi - f ? 0 : 1;
      this.move(i, f);
      this.grab(e, i);
    });
    this.render();
  }

  fraction(e) {
    const r = this.root.getBoundingClientRect();
    return Math.min(1, Math.max(0, (e.clientX - r.left - KNOB / 2) / Math.max(1, r.width - KNOB)));
  }

  // a dot to `f`, stopped by the other dot
  move(i, f) {
    f = Math.min(1, Math.max(0, f));
    if (this.single) this.lo = f;
    else if (i === 0) this.lo = Math.min(f, this.hi - this.minGap);
    else this.hi = Math.max(f, this.lo + this.minGap);
    this.lo = Math.max(0, this.lo);
    this.hi = Math.min(1, this.hi);
    this.render();
    if (this.onInput) this.onInput(this.lo, this.hi);
  }

  grab(e, i) {
    e.preventDefault();
    const knob = this.knobs[i];
    knob.focus();
    this.knobs.forEach((k, j) => (k.style.zIndex = j === i ? 2 : 1));
    try { knob.setPointerCapture(e.pointerId); } catch (_) { /* pointer already gone */ }
    this.root.classList.add("dragging");
    // dots on top of each other: the drag's direction picks the dot (left: the start, right: the end)
    const width = this.root.getBoundingClientRect().width - KNOB;
    const together = !this.single && (this.hi - this.lo) * width < KNOB / 2;
    const startX = e.clientX;
    let which = together ? null : i;
    const moved = (ev) => {
      if (which === null) {
        if (Math.abs(ev.clientX - startX) < 2) return;
        which = ev.clientX < startX ? 0 : 1;
      }
      this.move(which, this.fraction(ev));
    };
    const done = () => {
      knob.removeEventListener("pointermove", moved);
      knob.removeEventListener("pointerup", done);
      knob.removeEventListener("pointercancel", done);
      this.root.classList.remove("dragging");
      if (this.onChange) this.onChange(this.lo, this.hi);
    };
    knob.addEventListener("pointermove", moved);
    knob.addEventListener("pointerup", done);
    knob.addEventListener("pointercancel", done);
  }

  // arrow keys: 1% (Shift: 10%); Home and End: the ends. Applied once the keys rest.
  key(e, i) {
    const step = e.shiftKey ? 0.1 : 0.01;
    const now = i ? this.hi : this.lo;
    const to = { ArrowLeft: now - step, ArrowDown: now - step, ArrowRight: now + step, ArrowUp: now + step, Home: 0, End: 1 }[e.key];
    if (to === undefined) return;
    e.preventDefault();
    this.move(i, to);
    clearTimeout(this.timer);
    this.timer = setTimeout(() => { if (this.onChange) this.onChange(this.lo, this.hi); }, 350);
  }

  set(lo, hi = 1) {
    this.lo = Math.min(1, Math.max(0, lo));
    this.hi = this.single ? 1 : Math.min(1, Math.max(this.lo, hi));
    this.render();
  }

  render() {
    const at = (f) => `calc(${KNOB / 2}px + (100% - ${KNOB}px) * ${f})`;
    this.span.style.left = at(this.lo);
    this.span.style.width = `calc((100% - ${KNOB}px) * ${this.hi - this.lo})`;
    this.knobs[0].style.left = at(this.lo);
    this.knobs[0].setAttribute("aria-valuenow", Math.round(this.lo * 100));
    if (!this.single) {
      this.knobs[1].style.left = at(this.hi);
      this.knobs[1].setAttribute("aria-valuenow", Math.round(this.hi * 100));
    }
  }
}
