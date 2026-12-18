"use strict";
// The results table: every column of a result file, typed by XNova
// (numbers, text, or a choice of a few values), with a filter under each
// header, sorting, presets, a distribution plot and export. XNova filters and
// sorts; the page only fetches the rows in view (200 at a time).

const ROW_H = 26, HEAD_H = 58, PAGE = 200;

class ResultsTable {
  constructor(opts) {
    this.opts = opts; // {onRow(file, row)}
    this.folder = null;
    this.file = null;
    this.columns = [];
    this.visible = [];
    this.filters = {}; // column -> {op, ...} (with its text as typed: .text)
    this.sort = null;
    this.search = "";
    this.filtered = 0;
    this.total = 0;
    this.pages = new Map();
    this.loading = new Set();
    this.selected = null; // underlying row index
    this.selectedAt = null; // position in the filtered list
    this.generation = 0;
    this.grid = $("tbl-grid");
    this.grid.addEventListener("scroll", () => this.renderRows());
    this.grid.addEventListener("keydown", (e) => this.onKey(e));
    $("tbl-file").addEventListener("change", () => this.load($("tbl-file").value));
    let timer = null;
    $("tbl-search").addEventListener("input", () => {
      clearTimeout(timer);
      timer = setTimeout(() => { this.search = $("tbl-search").value; this.refresh(); }, 250);
    });
    $("tbl-clear").addEventListener("click", () => { this.filters = {}; this.search = ""; $("tbl-search").value = ""; this.sort = null; this.renderHead(); this.refresh(); });
    $("tbl-export").addEventListener("click", () => this.exportRows());
    $("tbl-columns").addEventListener("click", (e) => this.chooseColumns(e));
    $("tbl-hist-col").addEventListener("change", () => this.histogram());
    this.hist = new Plot($("tbl-hist"), { xLabel: "", yLabel: "rows", zoom: false, margin: { l: 52, r: 12, t: 10, b: 30 } });
    document.addEventListener("mousedown", (e) => {
      const pop = document.querySelector(".popover");
      if (pop && !pop.contains(e.target) && !e.target.closest("[data-pops]")) pop.remove();
    });
  }

  async open(folder) {
    this.folder = folder;
    const sel = $("tbl-file");
    sel.innerHTML = "";
    for (const t of folder.tables) sel.append(el("option", { value: t, text: t }));
    if (!folder.tables.length) { $("tbl-count").textContent = "This folder has no result tables."; return; }
    await this.load(folder.tables[0]);
  }

  async load(file) {
    this.file = file;
    $("tbl-file").value = file;
    this.filters = {}; this.sort = null; this.search = ""; $("tbl-search").value = "";
    this.selected = null; this.selectedAt = null;
    $("tbl-count").textContent = "Reading " + file + "…";
    try {
      const meta = await api(`results/${this.folder.id}/columns/${encodeURIComponent(file)}`);
      this.columns = meta.columns;
      this.linked = meta.linked;
      this.total = meta.rows;
      const saved = localStorage.getItem("xnova.cols." + file);
      const names = this.columns.map((c) => c.name);
      this.visible = saved ? JSON.parse(saved).filter((n) => names.includes(n)) : names.slice();
      if (!this.visible.length) this.visible = names.slice();
      this.presets();
      const hs = $("tbl-hist-col");
      hs.innerHTML = "";
      hs.append(el("option", { value: "", text: "Distribution of…" }));
      for (const c of this.columns) hs.append(el("option", { value: c.name, text: c.name }));
      this.hist.clear("");
      $("tbl-hist").classList.add("off");
      this.renderHead();
      await this.refresh();
    } catch (e) {
      $("tbl-count").textContent = "";
      status(file + ": " + e.message, "err");
    }
  }

  column(name) { return this.columns.find((c) => c.name === name); }

  // ---- presets ----
  presets() {
    const box = $("tbl-presets");
    box.innerHTML = "";
    const has = (n) => !!this.column(n);
    const add = (label, tip, apply) => box.append(el("button", { text: label, title: tip, onclick: () => { apply(); this.renderHead(); this.refresh(); } }));
    if (has("label")) add("Targets", "label = 1 (target, or target-target for crosslinks)", () => this.setFilter("label", { op: "in", values: ["1"] }, "1"));
    if (has("rank")) add("Rank 1", "rank = 1: the best match of each spectrum", () => this.setFilter("rank", { op: "range", min: 1, max: 1 }, "=1"));
    const qs = ["spectrum_q", "crosslink_q", "peptide_q", "protein_group_q", "CSM q-value", "Crosslink q-value", "Best CSM q-value"].filter(has);
    if (qs.length) add("q ≤ 1%", "every q-value column at 1% or below: " + qs.join(", "), () => qs.forEach((q) => this.setFilter(q, { op: "range", min: null, max: 0.01 }, "<=0.01")));
    if (this.file === "crosslinks.sage.tsv" && has("crosslink_q")) {
      add("XNova's 1% report", "the rows of crosslinks_FDRfiltered.sage.tsv: target-target, spectrum and crosslink q-values at 1% or below", () => {
        this.setFilter("label", { op: "in", values: ["1"] }, "1");
        this.setFilter("spectrum_q", { op: "range", min: null, max: 0.01 }, "<=0.01");
        this.setFilter("crosslink_q", { op: "range", min: null, max: 0.01 }, "<=0.01");
      });
    }
  }

  setFilter(col, filter, text) {
    if (!filter) { delete this.filters[col]; return; }
    filter.col = col;
    filter.text = text;
    this.filters[col] = filter;
  }

  // "<=0.01", ">5", "1..3", "=2", "7"
  static parseNumber(text) {
    const t = text.trim().replace(/\s+/g, "");
    if (!t) return null;
    const NUM = String.raw`(-?(?:\d+\.?\d*|\.\d+)(?:e-?\d+)?)`;
    let m = t.match(new RegExp("^(<=|<|>=|>|=)?" + NUM + "$", "i"));
    if (m) {
      const v = parseFloat(m[2]);
      if (!isFinite(v)) return undefined;
      switch (m[1]) {
        case "<": case "<=": return { op: "range", min: null, max: v };
        case ">": case ">=": return { op: "range", min: v, max: null };
        default: return { op: "range", min: v, max: v };
      }
    }
    m = t.match(new RegExp("^" + NUM + String.raw`(?:\.\.|–|to)` + NUM + "$", "i"));
    if (m) return { op: "range", min: parseFloat(m[1]), max: parseFloat(m[2]) };
    return undefined;
  }

  // "/regex/", "a;b;c" (any of), else "contains"
  static parseText(text) {
    const t = text.trim();
    if (!t) return null;
    if (t.length > 2 && t.startsWith("/") && t.endsWith("/")) return { op: "regex", value: t.slice(1, -1) };
    if (/[;,\n]/.test(t)) return { op: "list", values: t.split(/[;,\n]+/).map((s) => s.trim()).filter(Boolean) };
    return { op: "contains", value: t };
  }

  widthOf(c) {
    const n = c.name;
    let w = Math.max(64, Math.min(180, n.length * 7 + 26));
    if (c.kind === "text" && !c.choices) w = /protein|peptide|species|sequence|crosslinks|proforma|title/i.test(n) ? 240 : 150;
    if (/file/i.test(n)) w = 230;
    return w;
  }

  // the columns' widths the user set, per table file
  userWidths() { try { return JSON.parse(localStorage.getItem("xnova.widths." + this.file) || "{}"); } catch (e) { return {}; } }

  renderHead() {
    const head = $("tbl-head");
    head.innerHTML = "";
    let x = 0;
    const names = el("div", { class: "trow thead-names" });
    const filters = el("div", { class: "trow thead-filters" });
    this.widths = {};
    const user = this.userWidths();
    for (const name of this.visible) {
      const c = this.column(name);
      if (!c) continue;
      const w = user[name] || this.widthOf(c);
      this.widths[name] = w;
      const arrow = this.sort && this.sort.col === name ? (this.sort.desc ? " ▼" : " ▲") : "";
      const cell = el("div", {
        class: "tcell th" + (c.kind === "number" ? " num" : ""), style: `width:${w}px`, title: name + " (click to sort; drag to move; drag the right edge to resize)", draggable: "true",
        onclick: () => {
          if (this.dragged) return;
          if (!this.sort || this.sort.col !== name) this.sort = { col: name, desc: c.kind === "number" && /score|intensity|hyperscore|matched|peaks|psms/i.test(name) };
          else if (!this.sort.desc) this.sort.desc = true;
          else this.sort = null;
          this.renderHead(); this.refresh();
        },
      }, name + arrow);
      // resize: drag the right edge (double-click: the default width)
      const rz = el("i", { class: "rz", title: "Drag to resize; double-click for the default width" });
      rz.addEventListener("click", (e) => e.stopPropagation());
      rz.addEventListener("dblclick", (e) => { e.stopPropagation(); const u = this.userWidths(); delete u[name]; localStorage.setItem("xnova.widths." + this.file, JSON.stringify(u)); this.renderHead(); this.renderRows(); });
      rz.addEventListener("mousedown", (e) => {
        e.preventDefault(); e.stopPropagation();
        const start = e.clientX, from = this.widths[name];
        const width = (ev) => Math.max(40, Math.round(from + ev.clientX - start));
        const move = (ev) => { cell.style.width = width(ev) + "px"; };
        const up = (ev) => {
          document.removeEventListener("mousemove", move); document.removeEventListener("mouseup", up);
          const u = this.userWidths(); u[name] = width(ev);
          localStorage.setItem("xnova.widths." + this.file, JSON.stringify(u));
          // the release is no click on the title (no sort)
          this.dragged = true; setTimeout(() => { this.dragged = false; }, 0);
          this.renderHead(); this.renderRows();
        };
        document.addEventListener("mousemove", move); document.addEventListener("mouseup", up);
      });
      cell.append(rz);
      // move: drag a title onto another
      cell.addEventListener("dragstart", (e) => { this.dragName = name; e.dataTransfer.setData("text/plain", name); e.dataTransfer.effectAllowed = "move"; cell.classList.add("dragging"); });
      cell.addEventListener("dragend", () => { cell.classList.remove("dragging"); this.dragName = null; names.querySelectorAll(".dropl,.dropr").forEach((x) => x.classList.remove("dropl", "dropr")); });
      cell.addEventListener("dragover", (e) => { if (!this.dragName || this.dragName === name) return; e.preventDefault(); const r = cell.getBoundingClientRect(), right = e.clientX > r.left + r.width / 2; cell.classList.toggle("dropr", right); cell.classList.toggle("dropl", !right); });
      cell.addEventListener("dragleave", () => cell.classList.remove("dropl", "dropr"));
      cell.addEventListener("drop", (e) => {
        e.preventDefault();
        const from = this.dragName;
        if (!from || from === name) return;
        const r = cell.getBoundingClientRect(), right = e.clientX > r.left + r.width / 2;
        this.visible.splice(this.visible.indexOf(from), 1);
        this.visible.splice(this.visible.indexOf(name) + (right ? 1 : 0), 0, from);
        localStorage.setItem("xnova.cols." + this.file, JSON.stringify(this.visible));
        this.dragged = true; setTimeout(() => { this.dragged = false; }, 0);
        this.renderHead(); this.renderRows();
      });
      names.append(cell);
      filters.append(this.filterCell(c, w));
      x += w;
    }
    names.style.width = filters.style.width = x + "px";
    head.append(names, filters);
    this.rowWidth = x;
    $("tbl-body").style.width = x + "px";
  }

  filterCell(c, w) {
    const f = this.filters[c.name];
    const cell = el("div", { class: "tcell tf", style: `width:${w}px` });
    if (c.choices && c.choices.length <= 40) {
      const chosen = f && f.op === "in" ? f.values : null;
      const label = chosen ? (chosen.length === 1 ? chosen[0] || "(empty)" : chosen.length + " of " + c.choices.length) : "all";
      cell.append(el("button", {
        class: "choice" + (chosen ? " on" : ""), "data-pops": "1", text: label + " ▾",
        title: c.choices.map(([v, n]) => (v || "(empty)") + ": " + fmtInt(n)).join("\n"),
        onclick: (e) => this.choicePopover(e.currentTarget, c),
      }));
      return cell;
    }
    const input = el("input", {
      type: "text", value: f ? f.text : "", spellcheck: "false",
      placeholder: c.kind === "number" ? "<=0.01, 2..5" : "text, a;b, /re/",
      title: c.kind === "number"
        ? "Numbers: <=0.01, >5, 2..5 or =3. Empty: no filter."
        : "Text: holds this (case ignored). Several (any of them): separate with ; or , (paste a list of proteins). Regular expression: /…/",
    });
    if (f) input.classList.add("on");
    const apply = () => {
      const parsed = c.kind === "number" ? ResultsTable.parseNumber(input.value) : ResultsTable.parseText(input.value);
      if (parsed === undefined) { input.classList.add("bad"); return; }
      input.classList.remove("bad");
      this.setFilter(c.name, parsed, input.value);
      input.classList.toggle("on", !!parsed);
      this.refresh();
    };
    input.addEventListener("keydown", (e) => { if (e.key === "Enter") apply(); });
    input.addEventListener("change", apply);
    cell.append(input);
    return cell;
  }

  choicePopover(button, c) {
    document.querySelectorAll(".popover").forEach((p) => p.remove());
    const f = this.filters[c.name];
    const chosen = new Set(f && f.op === "in" ? f.values : c.choices.map(([v]) => v));
    const pop = el("div", { class: "popover" });
    const list = el("div", { class: "poplist" });
    for (const [v, n] of c.choices) {
      const box = el("input", { type: "checkbox" });
      box.checked = chosen.has(v);
      box.addEventListener("change", () => { if (box.checked) chosen.add(v); else chosen.delete(v); });
      list.append(el("label", {}, box, el("span", { text: v === "" ? "(empty)" : v }), el("span", { class: "count", text: fmtInt(n) })));
    }
    const done = () => {
      const all = chosen.size === c.choices.length;
      this.setFilter(c.name, all ? null : { op: "in", values: [...chosen] }, "");
      pop.remove(); this.renderHead(); this.refresh();
    };
    pop.append(
      el("div", { class: "poptools" },
        el("button", { text: "All", onclick: () => { c.choices.forEach(([v]) => chosen.add(v)); list.querySelectorAll("input").forEach((i) => (i.checked = true)); } }),
        el("button", { text: "None", onclick: () => { chosen.clear(); list.querySelectorAll("input").forEach((i) => (i.checked = false)); } }),
        el("button", { class: "solid", text: "Apply", onclick: done })),
      list);
    document.body.append(pop);
    const r = button.getBoundingClientRect();
    pop.style.left = Math.min(window.innerWidth - 260, r.left + window.scrollX) + "px";
    pop.style.top = r.bottom + window.scrollY + 4 + "px";
  }

  chooseColumns(e) {
    document.querySelectorAll(".popover").forEach((p) => p.remove());
    const pop = el("div", { class: "popover wide" });
    const shown = new Set(this.visible);
    const list = el("div", { class: "poplist cols" });
    for (const c of this.columns) {
      const box = el("input", { type: "checkbox" });
      box.checked = shown.has(c.name);
      box.addEventListener("change", () => { if (box.checked) shown.add(c.name); else shown.delete(c.name); });
      list.append(el("label", {}, box, el("span", { text: c.name })));
    }
    const apply = () => {
      this.visible = this.columns.map((c) => c.name).filter((n) => shown.has(n));
      if (!this.visible.length) this.visible = [this.columns[0].name];
      localStorage.setItem("xnova.cols." + this.file, JSON.stringify(this.visible));
      pop.remove(); this.renderHead(); this.pages.clear(); this.renderRows();
    };
    pop.append(el("div", { class: "poptools" },
      el("button", { text: "All", onclick: () => { this.columns.forEach((c) => shown.add(c.name)); list.querySelectorAll("input").forEach((i) => (i.checked = true)); } }),
      el("button", { text: "None", onclick: () => { shown.clear(); list.querySelectorAll("input").forEach((i) => (i.checked = false)); } }),
      el("button", { class: "solid", text: "Apply", onclick: apply })), list);
    document.body.append(pop);
    const r = e.currentTarget.getBoundingClientRect();
    pop.style.left = Math.min(window.innerWidth - 420, r.left + window.scrollX) + "px";
    pop.style.top = r.bottom + window.scrollY + 4 + "px";
  }

  body(offset = 0, limit = PAGE, columns = false) {
    const q = {
      filters: Object.values(this.filters).map(({ text, ...f }) => f),
      search: this.search,
      sort: this.sort,
      offset, limit,
    };
    if (columns) q.columns = this.visible;
    return q;
  }

  async refresh() {
    this.pages.clear();
    this.loading.clear();
    this.generation++;
    this.grid.scrollTop = 0;
    this.selectedAt = null;
    await this.fetchPage(0);
    this.histogram();
  }

  async fetchPage(p) {
    if (this.pages.has(p) || this.loading.has(p)) return;
    this.loading.add(p);
    const generation = this.generation;
    try {
      const r = await api(`results/${this.folder.id}/query/${encodeURIComponent(this.file)}`, { method: "POST", body: this.body(p * PAGE) });
      if (generation !== this.generation) return;
      this.filtered = r.filtered;
      this.total = r.total;
      this.pages.set(p, r.rows);
      $("tbl-count").textContent = fmtInt(r.filtered) + " of " + fmtInt(r.total) + " rows";
      $("tbl-body").style.height = this.filtered * ROW_H + "px";
      this.renderRows();
    } catch (e) {
      if (generation === this.generation) status(e.message, "err");
    } finally {
      this.loading.delete(p);
    }
  }

  renderRows() {
    const body = $("tbl-body");
    const top = Math.max(0, this.grid.scrollTop - HEAD_H);
    const first = Math.max(0, Math.floor(top / ROW_H) - 8);
    const last = Math.min(this.filtered, Math.ceil((top + this.grid.clientHeight) / ROW_H) + 8);
    const needed = new Set();
    for (let i = first; i < last; i++) needed.add(Math.floor(i / PAGE));
    for (const p of needed) if (!this.pages.has(p)) this.fetchPage(p);
    body.innerHTML = "";
    for (let i = first; i < last; i++) {
      const page = this.pages.get(Math.floor(i / PAGE));
      if (!page) continue;
      const row = page[i % PAGE];
      if (!row) continue;
      const index = row[0];
      const r = el("div", {
        class: "trow tr" + (index === this.selected ? " sel" : "") + (this.linked ? " linked" : ""),
        style: `top:${i * ROW_H}px;width:${this.rowWidth}px`,
        onclick: () => this.pick(index, i),
      });
      for (const name of this.visible) {
        const ci = this.columns.findIndex((c) => c.name === name);
        if (ci < 0) continue;
        const c = this.columns[ci];
        const v = row[ci + 1];
        r.append(el("div", { class: "tcell" + (c.kind === "number" ? " num" : ""), style: `width:${this.widths[name]}px`, title: v }, v));
      }
      body.append(r);
    }
  }

  pick(index, at) {
    this.selected = index;
    this.selectedAt = at;
    this.renderRows();
    if (this.linked && this.opts.onRow) this.opts.onRow(this.file, index);
  }

  onKey(e) {
    if (this.selectedAt === null || (e.key !== "ArrowDown" && e.key !== "ArrowUp")) return;
    e.preventDefault();
    const at = Math.max(0, Math.min(this.filtered - 1, this.selectedAt + (e.key === "ArrowDown" ? 1 : -1)));
    const page = this.pages.get(Math.floor(at / PAGE));
    if (!page || !page[at % PAGE]) return;
    const rowTop = HEAD_H + at * ROW_H;
    if (rowTop < this.grid.scrollTop + HEAD_H) this.grid.scrollTop = rowTop - HEAD_H;
    if (rowTop + ROW_H > this.grid.scrollTop + this.grid.clientHeight) this.grid.scrollTop = rowTop + ROW_H - this.grid.clientHeight;
    this.pick(page[at % PAGE][0], at);
  }

  exportRows() {
    if (!this.file) return;
    const q = JSON.stringify(this.body(0, null, true));
    const a = el("a", { href: `/api/results/${this.folder.id}/export/${encodeURIComponent(this.file)}?${query({ q, t: TOKEN })}`, download: "" });
    document.body.append(a); a.click(); a.remove();
    status(`Exporting ${fmtInt(this.filtered)} rows (the columns shown) as TSV: your browser saves it to its downloads folder.`, "ok");
  }

  async histogram() {
    const col = $("tbl-hist-col").value;
    const canvas = $("tbl-hist");
    if (!col) { canvas.classList.add("off"); return; }
    canvas.classList.remove("off");
    try {
      const h = await api(`results/${this.folder.id}/histogram/${encodeURIComponent(this.file)}?${query({ col, bins: 60 })}`, { method: "POST", body: this.body() });
      if (h.kind === "number") {
        if (!h.bins.length) { this.hist.clear("no numbers in the rows shown"); return; }
        const xs = [], ys = [];
        for (const [a, b, n] of h.bins) { xs.push(a, a, b, b); ys.push(0, n, n, 0); }
        this.hist.opts.xLabel = col;
        this.hist.set({ x: [h.bins[0][0], h.bins[h.bins.length - 1][1]], series: [{ x: xs, y: ys, color: "ACCENT", fill: "ACCENT/0.25", width: 1 }] });
      } else {
        const xs = [], ys = [], texts = [];
        h.values.forEach(([v, n], i) => { xs.push(i + 1); ys.push(n); texts.push({ x: i + 1, y: n, text: (v || "(empty)").slice(0, 18) }); });
        this.hist.opts.xLabel = col + " (most common values)";
        this.hist.set({ x: [0, h.values.length + 1], series: [{ kind: "sticks", x: xs, y: ys, color: "ACCENT", width: 9 }], texts });
      }
    } catch (e) {
      this.hist.clear(e.message);
    }
  }
}
