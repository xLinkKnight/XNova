"use strict";
// Heat maps of binned ion events: one cell per screen pixel (binned by XNova),
// coloured here: log10 intensity, a contrast floor at a percentile of the
// occupied cells, the lowest values fading in from white, and isolated peaks
// drawn a pixel wider so they show. The full picture (map, axes, colour bar)
// is rendered once per grid, size, colour map and contrast into a hidden
// canvas; hovering and dragging then only copy it and draw on top.

const CONTRAST = { none: 0, low: 0.2, medium: 0.5, high: 0.75, max: 0.9 };

class HeatMap {
  constructor(canvas, opts = {}) {
    this.canvas = canvas;
    this.opts = Object.assign({ margin: { l: 64, r: 64, t: 10, b: 36 }, colorbar: true }, opts);
    this.grid = null; // {nx, ny, values, x: [lo, hi], y: [lo, hi]}
    this.style = { map: "inferno", reversed: true, contrast: "medium" };
    this.points = []; // {x, y, color, title, key, size}
    this.regions = []; // DIA windows: {x0, x1, y0, y1} (an axis left out: all of it)
    this.cross = null; // {x, y}
    this.message = "";
    this.cache = null;
    this.drag = null;
    this.hover = null;
    canvas.addEventListener("mousemove", (e) => this.onMove(e));
    canvas.addEventListener("mouseleave", () => { this.hover = null; this.paint(); if (this.opts.onHover) this.opts.onHover(null); });
    canvas.addEventListener("mousedown", (e) => this.onDown(e));
    window.addEventListener("mouseup", (e) => this.onUp(e));
    canvas.addEventListener("dblclick", (e) => { e.preventDefault(); if (this.opts.onBack) this.opts.onBack(); });
    HeatMap.all.push(this);
  }

  // The plot area in CSS pixels, and how many device pixels it holds
  frame(w = this.canvas.clientWidth, h = this.canvas.clientHeight) {
    const { l, r, t, b } = this.opts.margin;
    const dpr = Math.min(1.5, window.devicePixelRatio || 1);
    const f = { x: l, y: t, w: Math.max(10, w - l - r), h: Math.max(10, h - t - b), dpr };
    f.nx = Math.max(16, Math.min(4096, Math.round(f.w * dpr)));
    f.ny = Math.max(16, Math.min(4096, Math.round(f.h * dpr)));
    return f;
  }

  setGrid(grid) { this.grid = grid; this.cache = null; this.message = ""; this.paint(); }
  setStyle(style) { Object.assign(this.style, style); this.cache = null; this.paint(); }
  setPoints(points) { this.points = points || []; this.overlay = null; this.paint(); }
  setRegions(regions) { this.regions = regions || []; this.paint(); }
  setCross(cross) { this.cross = cross; this.paint(); }
  setMessage(text) { this.message = text; this.paint(); }
  clear(text) { this.grid = null; this.cache = null; this.message = text || ""; this.paint(); }

  // ---- the hidden picture ----
  render() {
    const dpr = Math.min(2, window.devicePixelRatio || 1);
    const w = this.canvas.clientWidth, h = this.canvas.clientHeight;
    const off = document.createElement("canvas");
    off.width = Math.round(w * dpr); off.height = Math.round(h * dpr);
    const ctx = off.getContext("2d");
    ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
    this.base(ctx, w, h);
    this.cache = { canvas: off, w, h, dpr };
  }

  // the background, the coloured map and its axes, at any size
  base(ctx, w, h) {
    ctx.fillStyle = PANEL; ctx.fillRect(0, 0, w, h);
    const f = this.frame(w, h);
    const g = this.grid;
    let range = null;
    if (g) {
      const image = this.colour(g);
      range = image.range;
      const tmp = document.createElement("canvas");
      tmp.width = g.nx; tmp.height = g.ny;
      tmp.getContext("2d").putImageData(image.data, 0, 0);
      ctx.imageSmoothingEnabled = false;
      ctx.drawImage(tmp, f.x, f.y, f.w, f.h);
    }
    this.axes(ctx, f, w, h, range);
    return f;
  }

  // Draw the map as it is in view, with its identifications and crosshair,
  // into any 2D context (a figure: SVG, PDF, PNG)
  paintTo(ctx, w, h) {
    const f = this.base(ctx, w, h);
    if (this.grid) this.marks(ctx, f);
  }

  // the DIA windows, the identifications and the crosshair, clipped to the map
  marks(ctx, f) {
    const g = this.grid;
    const X = (v) => f.x + ((v - g.x[0]) / (g.x[1] - g.x[0])) * f.w;
    const Y = (v) => f.y + f.h - ((v - g.y[0]) / (g.y[1] - g.y[0])) * f.h;
    ctx.save();
    ctx.beginPath(); ctx.rect(f.x, f.y, f.w, f.h); ctx.clip();
    // DIA windows: light blue, under the identifications; a band (one axis
    // given) has its two edges drawn, a box (both) its outline
    if (this.regions.length) {
      ctx.fillStyle = themed("DIAC/0.14");
      ctx.strokeStyle = themed("DIAC/0.85");
      ctx.lineWidth = 1;
      for (const r of this.regions) {
        const hasX = r.x0 !== undefined, hasY = r.y0 !== undefined;
        const a = hasX ? X(r.x0) : f.x, b = hasX ? X(r.x1) : f.x + f.w;
        const top = hasY ? Y(r.y1) : f.y, bottom = hasY ? Y(r.y0) : f.y + f.h;
        if (b < f.x || a > f.x + f.w || bottom < f.y || top > f.y + f.h) continue;
        ctx.fillRect(a, top, b - a, bottom - top);
        ctx.beginPath();
        if (hasX && hasY) ctx.rect(Math.round(a) + 0.5, Math.round(top) + 0.5, Math.round(b - a), Math.round(bottom - top));
        else if (hasY) {
          for (const y of [top, bottom]) { const py = Math.round(y) + 0.5; ctx.moveTo(f.x, py); ctx.lineTo(f.x + f.w, py); }
        } else {
          for (const x of [a, b]) { const px = Math.round(x) + 0.5; ctx.moveTo(px, f.y); ctx.lineTo(px, f.y + f.h); }
        }
        ctx.stroke();
      }
    }
    for (const p of this.points) {
      if (p.x < g.x[0] || p.x > g.x[1] || p.y < g.y[0] || p.y > g.y[1]) continue;
      const px = X(p.x), py = Y(p.y), r = p.size || 3;
      ctx.strokeStyle = p.color;
      ctx.lineWidth = 1.4;
      ctx.beginPath(); ctx.arc(px, py, r, 0, 2 * Math.PI); ctx.stroke();
    }
    if (this.cross) {
      ctx.strokeStyle = INK; ctx.lineWidth = 1; ctx.setLineDash([5, 4]);
      if (this.cross.x !== undefined && this.cross.x !== null) {
        const px = Math.round(X(this.cross.x)) + 0.5;
        ctx.beginPath(); ctx.moveTo(px, f.y); ctx.lineTo(px, f.y + f.h); ctx.stroke();
      }
      if (this.cross.y !== undefined && this.cross.y !== null) {
        const py = Math.round(Y(this.cross.y)) + 0.5;
        ctx.beginPath(); ctx.moveTo(f.x, py); ctx.lineTo(f.x + f.w, py); ctx.stroke();
      }
      ctx.setLineDash([]);
      if (this.cross.x !== null && this.cross.y !== null && this.cross.x !== undefined && this.cross.y !== undefined) {
        ctx.strokeStyle = INK; ctx.lineWidth = 2;
        ctx.beginPath(); ctx.arc(X(this.cross.x), Y(this.cross.y), 7, 0, 2 * Math.PI); ctx.stroke();
      }
    }
    ctx.restore();
  }

  colour(g) {
    const n = g.nx * g.ny, v = g.values;
    // log10 of the occupied cells
    const logs = new Float32Array(n);
    const occupied = [];
    let top = -Infinity;
    for (let i = 0; i < n; i++) {
      if (v[i] > 0) {
        const l = Math.log10(v[i]);
        logs[i] = l;
        if (l > top) top = l;
        if (occupied.length < 400000 || (i & 7) === 0) occupied.push(l);
      } else logs[i] = -Infinity;
    }
    const data = new ImageData(g.nx, g.ny);
    const px = data.data;
    const back = rgbOf(PANEL);
    for (let o = 0; o < px.length; o += 4) { px[o] = back[0]; px[o + 1] = back[1]; px[o + 2] = back[2]; px[o + 3] = 255; }
    if (!occupied.length) return { data, range: null };
    occupied.sort((a, b) => a - b);
    const floor = occupied[Math.min(occupied.length - 1, Math.floor(CONTRAST[this.style.contrast] * occupied.length))];
    const span = Math.max(1e-6, top - floor);
    // sparse maps: an empty cell takes its brightest neighbour (one pixel wider)
    let src = logs;
    if (occupied.length < 0.2 * n) {
      src = new Float32Array(logs);
      for (let y = 0; y < g.ny; y++) {
        for (let x = 0; x < g.nx; x++) {
          const i = y * g.nx + x;
          if (logs[i] !== -Infinity) continue;
          let m = -Infinity;
          if (x > 0 && logs[i - 1] > m) m = logs[i - 1];
          if (x < g.nx - 1 && logs[i + 1] > m) m = logs[i + 1];
          if (y > 0 && logs[i - g.nx] > m) m = logs[i - g.nx];
          if (y < g.ny - 1 && logs[i + g.nx] > m) m = logs[i + g.nx];
          src[i] = m;
        }
      }
    }
    const lut = colorLut(this.style.map, this.style.reversed);
    for (let y = 0; y < g.ny; y++) {
      const row = (g.ny - 1 - y) * g.nx; // the image's top row is the highest y
      for (let x = 0; x < g.nx; x++) {
        const l = src[y * g.nx + x];
        if (!(l >= floor)) continue;
        const k = Math.min(255, Math.max(0, Math.round(((l - floor) / span) * 255))) * 3;
        const o = (row + x) * 4;
        px[o] = lut[k]; px[o + 1] = lut[k + 1]; px[o + 2] = lut[k + 2];
      }
    }
    return { data, range: [floor, top] };
  }

  axes(ctx, f, w, h, range) {
    const g = this.grid;
    ctx.strokeStyle = LINE; ctx.lineWidth = 1;
    ctx.strokeRect(f.x + 0.5, f.y + 0.5, f.w, f.h);
    ctx.font = AXIS_FONT; ctx.fillStyle = MUTED;
    if (!g) {
      ctx.textAlign = "center"; ctx.textBaseline = "middle";
      ctx.fillText(this.message || "", f.x + f.w / 2, f.y + f.h / 2);
      return;
    }
    const sx = this.opts.xScale || 1, sy = this.opts.yScale || 1;
    const xt = niceTicks(g.x[0] * sx, g.x[1] * sx, Math.max(2, Math.floor(f.w / 90)));
    ctx.textAlign = "center"; ctx.textBaseline = "top";
    for (const v of xt) {
      const px = Math.round(f.x + ((v / sx - g.x[0]) / (g.x[1] - g.x[0])) * f.w) + 0.5;
      ctx.beginPath(); ctx.moveTo(px, f.y + f.h); ctx.lineTo(px, f.y + f.h + 4); ctx.stroke();
      ctx.fillText(tickText(v, xt), px, f.y + f.h + 6);
    }
    const yt = niceTicks(g.y[0] * sy, g.y[1] * sy, Math.max(2, Math.floor(f.h / 45)));
    ctx.textAlign = "right"; ctx.textBaseline = "middle";
    for (const v of yt) {
      const py = Math.round(f.y + f.h - ((v / sy - g.y[0]) / (g.y[1] - g.y[0])) * f.h) + 0.5;
      ctx.beginPath(); ctx.moveTo(f.x - 4, py); ctx.lineTo(f.x, py); ctx.stroke();
      ctx.fillText(tickText(v, yt), f.x - 6, py);
    }
    ctx.textAlign = "center"; ctx.textBaseline = "bottom";
    ctx.fillText(this.opts.xLabel || "", f.x + f.w / 2, h - 1);
    ctx.save(); ctx.translate(12, f.y + f.h / 2); ctx.rotate(-Math.PI / 2); ctx.fillText(this.opts.yLabel || "", 0, 0); ctx.restore();
    // colour bar: log10 intensity
    if (this.opts.colorbar && range) {
      const bx = f.x + f.w + 14, bw = 10;
      const lut = colorLut(this.style.map, this.style.reversed);
      for (let i = 0; i < f.h; i++) {
        const k = Math.round((1 - i / f.h) * 255) * 3;
        ctx.fillStyle = `rgb(${lut[k]},${lut[k + 1]},${lut[k + 2]})`;
        ctx.fillRect(bx, f.y + i, bw, 1.2);
      }
      ctx.strokeStyle = LINE; ctx.strokeRect(bx + 0.5, f.y + 0.5, bw, f.h);
      ctx.textAlign = "left"; ctx.textBaseline = "middle"; ctx.fillStyle = MUTED;
      const ticks = niceTicks(range[0], range[1], 4);
      for (const t of ticks) {
        const py = f.y + f.h - ((t - range[0]) / Math.max(1e-9, range[1] - range[0])) * f.h;
        ctx.fillText(fmtSi(Math.pow(10, t)), bx + bw + 4, py);
      }
    }
  }

  // ---- painting: the hidden picture, then what moves ----
  paint() {
    const dpr = Math.min(2, window.devicePixelRatio || 1);
    const w = this.canvas.clientWidth, h = this.canvas.clientHeight;
    if (!w || !h) return;
    if (this.canvas.width !== Math.round(w * dpr) || this.canvas.height !== Math.round(h * dpr)) {
      this.canvas.width = Math.round(w * dpr); this.canvas.height = Math.round(h * dpr); this.cache = null;
    }
    if (!this.cache || this.cache.w !== w || this.cache.h !== h) this.render();
    const ctx = this.canvas.getContext("2d");
    ctx.setTransform(1, 0, 0, 1, 0, 0);
    ctx.drawImage(this.cache.canvas, 0, 0);
    ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
    const f = this.frame();
    const g = this.grid;
    if (!g) return;
    const X = (v) => f.x + ((v - g.x[0]) / (g.x[1] - g.x[0])) * f.w;
    const Y = (v) => f.y + f.h - ((v - g.y[0]) / (g.y[1] - g.y[0])) * f.h;
    this.marks(ctx, f);
    ctx.save();
    ctx.beginPath(); ctx.rect(f.x, f.y, f.w, f.h); ctx.clip();
    if (this.drag && this.drag.x1 !== undefined) {
      const a = Math.min(this.drag.x0, this.drag.x1), b = Math.max(this.drag.x0, this.drag.x1);
      const c = Math.min(this.drag.y0, this.drag.y1), d = Math.max(this.drag.y0, this.drag.y1);
      ctx.fillStyle = alpha(ACCENT, 0.12); ctx.fillRect(a, c, b - a, d - c);
      ctx.strokeStyle = ACCENT; ctx.lineWidth = 1; ctx.strokeRect(a + 0.5, c + 0.5, b - a, d - c);
    }
    ctx.restore();
    if (this.hover && this.hover.point) {
      const p = this.hover.point;
      ctx.strokeStyle = INK; ctx.lineWidth = 1.5;
      ctx.beginPath(); ctx.arc(X(p.x), Y(p.y), (p.size || 3) + 3, 0, 2 * Math.PI); ctx.stroke();
    }
  }

  pos(e) {
    const r = this.canvas.getBoundingClientRect();
    return { x: e.clientX - r.left, y: e.clientY - r.top };
  }

  // data values at a canvas position (null outside the map)
  at(p) {
    const f = this.frame(), g = this.grid;
    if (!g || p.x < f.x || p.x > f.x + f.w || p.y < f.y || p.y > f.y + f.h) return null;
    const x = g.x[0] + ((p.x - f.x) / f.w) * (g.x[1] - g.x[0]);
    const y = g.y[0] + ((f.y + f.h - p.y) / f.h) * (g.y[1] - g.y[0]);
    const ix = Math.min(g.nx - 1, Math.floor(((p.x - f.x) / f.w) * g.nx));
    const iy = Math.min(g.ny - 1, Math.floor(((f.y + f.h - p.y) / f.h) * g.ny));
    return { x, y, value: g.values[iy * g.nx + ix] || 0 };
  }

  nearestPoint(p) {
    const f = this.frame(), g = this.grid;
    if (!g || !this.points.length) return null;
    let best = null, bestD = 36;
    for (const q of this.points) {
      if (!q.title) continue;
      const px = f.x + ((q.x - g.x[0]) / (g.x[1] - g.x[0])) * f.w;
      const py = f.y + f.h - ((q.y - g.y[0]) / (g.y[1] - g.y[0])) * f.h;
      const d = (px - p.x) ** 2 + (py - p.y) ** 2;
      if (d < bestD) { bestD = d; best = q; }
    }
    return best;
  }

  onMove(e) {
    if (!this.grid) return;
    const p = this.pos(e);
    const f = this.frame();
    if (this.drag) {
      this.drag.x1 = Math.max(f.x, Math.min(f.x + f.w, p.x));
      this.drag.y1 = Math.max(f.y, Math.min(f.y + f.h, p.y));
      this.paint();
      return;
    }
    const v = this.at(p);
    const point = v ? this.nearestPoint(p) : null;
    this.hover = v ? { v, point } : null;
    this.paint();
    if (this.opts.onHover) this.opts.onHover(v, point);
  }

  onDown(e) {
    if (!this.grid || e.button !== 0) return;
    const p = this.pos(e);
    if (!this.at(p)) return;
    this.drag = { x0: p.x, y0: p.y, at: p };
    e.preventDefault();
  }

  onUp(e) {
    if (!this.drag) return;
    const d = this.drag;
    this.drag = null;
    const f = this.frame(), g = this.grid;
    if (d.x1 !== undefined && (Math.abs(d.x1 - d.x0) > 5 || Math.abs(d.y1 - d.y0) > 5)) {
      const xa = Math.min(d.x0, d.x1), xb = Math.max(d.x0, d.x1);
      const ya = Math.min(d.y0, d.y1), yb = Math.max(d.y0, d.y1);
      const X = (px) => g.x[0] + ((px - f.x) / f.w) * (g.x[1] - g.x[0]);
      const Y = (py) => g.y[0] + ((f.y + f.h - py) / f.h) * (g.y[1] - g.y[0]);
      // a thin drag zooms one axis only
      const win = {
        x: Math.abs(d.x1 - d.x0) > 5 ? [X(xa), X(xb)] : g.x.slice(),
        y: Math.abs(d.y1 - d.y0) > 5 ? [Y(yb), Y(ya)] : g.y.slice(),
      };
      this.paint();
      if (this.opts.onZoom) this.opts.onZoom(win);
    } else {
      this.paint();
      const v = this.at(d.at);
      if (v && this.opts.onClick) this.opts.onClick(v, this.nearestPoint(d.at), e);
    }
  }
}
HeatMap.all = [];

window.addEventListener("resize", () => {
  clearTimeout(HeatMap.timer);
  HeatMap.timer = setTimeout(() => { for (const m of HeatMap.all) { m.cache = null; if (m.opts.onResize) m.opts.onResize(); else m.paint(); } }, 200);
});
