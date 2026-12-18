/* A table that draws only the rows in view: tens of thousands of rows, as
   fast as a few dozen. Sorting by any column, a click per row, controls in
   cells, CSV of the rows shown. Its columns are the user's to arrange: drag a
   title's right edge to resize (double-click it to fit), drag a title to move
   the column, and the footer's Columns button (a gear; or a right-click on
   the titles) shows or hides columns; each table's layout is kept with the
   page's changes. */

/* the width of a text in the tables' title and cell fonts */
const TEXT_PROBE = document.createElement("canvas").getContext("2d");
function textWidthIn(text, font) {
  TEXT_PROBE.font = `${font} ${getComputedStyle(document.body).getPropertyValue("--font") || "sans-serif"}`;
  return TEXT_PROBE.measureText(String(text == null ? "" : text)).width;
}
/* a table's layout: { order: [keys], hidden: [keys], widths: { key: px } } */
function tableLayout(id) {
  if (!S.tables) S.tables = {};
  return S.tables[id] || (S.tables[id] = {});
}

class VTable {
  /* columns: [{ key, label, width ("120px", "1fr"), num, cls, value(row), html(row), csv(row), title, noCsv }];
     opts.id: the layout's name (default: the column keys) */
  constructor(host, opts) {
    this.opts = { rowHeight: 34, height: 460, ...opts };
    this.allCols = opts.columns;
    this.id = opts.id || "vt:" + opts.columns.map(c => c.key).join(",");
    this.rows = []; this.view = [];
    this.sortKey = opts.sortKey || null; this.sortDir = opts.sortDir || 1;
    this.selected = null;
    this.root = el("div", { class: "vt" });
    this.root.innerHTML = `<div class="vthead"></div><div class="vtbody" style="height:${this.opts.height}px"><div class="vtspace"></div></div><div class="vtfoot"></div>`;
    host.innerHTML = ""; host.appendChild(this.root);
    this.body = this.root.querySelector(".vtbody");
    this.space = this.root.querySelector(".vtspace");
    this.foot = this.root.querySelector(".vtfoot");
    this.head = this.root.querySelector(".vthead");
    this.layout();
    let raf = 0;
    this.body.addEventListener("scroll", () => { if (!raf) raf = requestAnimationFrame(() => { raf = 0; this.draw(); }); this.head.scrollLeft = this.body.scrollLeft; });
    this.body.addEventListener("click", ev => {
      const r = ev.target.closest(".vtrow");
      if (!r || ev.target.closest("input, select, button, a, label")) return;
      const row = this.view[+r.dataset.i];
      if (this.opts.onClick) this.opts.onClick(row, ev);
    });
    this.body.addEventListener("change", ev => {
      const r = ev.target.closest(".vtrow");
      if (r && this.opts.onInput) this.opts.onInput(this.view[+r.dataset.i], ev.target, ev);
    });
    this.head.addEventListener("contextmenu", ev => { ev.preventDefault(); this.columnMenu(ev.clientX, ev.clientY); });
  }

  /* the columns shown, in the user's order, at their widths; the titles drawn */
  layout() {
    const L = tableLayout(this.id), keys = this.allCols.map(c => c.key);
    const order = (L.order || []).filter(k => keys.includes(k));
    for (const k of keys) if (!order.includes(k)) order.splice(Math.min(keys.indexOf(k), order.length), 0, k);
    const hidden = new Set((L.hidden || []).filter(k => keys.includes(k)));
    this.cols = order.map(k => this.allCols.find(c => c.key === k)).filter(c => !hidden.has(c.key));
    if (!this.cols.length) this.cols = this.allCols.slice(0, 1);
    this.tpl = this.cols.map(c => this.widthOf(c, L)).join(" ");
    this.head.style.gridTemplateColumns = this.tpl;
    this.head.innerHTML = this.cols.map(c => `<div class="${c.num ? "num" : ""}" data-k="${esc(c.key)}" draggable="true" title="${esc(c.title || "Sort; drag to move; drag the right edge to resize")}"><span class="hl"></span><i class="rz" title="Drag to resize; double-click to fit"></i></div>`).join("");
    this.titles();
    this.head.querySelectorAll(":scope > div").forEach(h => this.wireTitle(h));
  }
  /* a column's width: the user's, else its own, at least as wide as its title */
  widthOf(c, L) {
    const user = L.widths && L.widths[c.key];
    if (user) return `${Math.round(user)}px`;
    const fit = Math.ceil(textWidthIn(c.label, "600 12.5px") + 34);
    const w = c.width || "1fr";
    let m;
    if ((m = w.match(/^(\d+(?:\.\d+)?)px$/))) return `${Math.max(+m[1], fit)}px`;
    if ((m = w.match(/^minmax\((\d+(?:\.\d+)?)px,\s*(.+)\)$/))) return `minmax(${Math.max(+m[1], fit)}px, ${m[2]})`;
    if (/^\d+(\.\d+)?fr$/.test(w)) return `minmax(${fit}px, ${w})`;
    return w;
  }
  titles() {
    this.head.querySelectorAll(":scope > div").forEach(h => {
      const c = this.cols.find(x => x.key === h.dataset.k);
      h.querySelector(".hl").textContent = c.label + (h.dataset.k === this.sortKey ? (this.sortDir > 0 ? " ↑" : " ↓") : "");
    });
  }
  wireTitle(h) {
    const key = h.dataset.k, rz = h.querySelector(".rz");
    h.onclick = ev => {
      if (ev.target === rz || this.moved) return;
      if (this.sortKey === key) this.sortDir = -this.sortDir; else { this.sortKey = key; this.sortDir = this.cols.find(c => c.key === key).num ? -1 : 1; }
      this.sort(); this.draw(true);
    };
    // resize: drag the right edge
    rz.onmousedown = ev => {
      ev.preventDefault(); ev.stopPropagation();
      const start = ev.clientX, from = h.getBoundingClientRect().width, i = this.cols.findIndex(c => c.key === key);
      const parts = this.tpl.split(/ (?![^(]*\))/);
      const width = e => Math.max(36, Math.round(from + e.clientX - start));
      const move = e => { parts[i] = `${width(e)}px`; this.setTemplate(parts.join(" ")); };
      const up = e => {
        document.removeEventListener("mousemove", move); document.removeEventListener("mouseup", up);
        const L = tableLayout(this.id); L.widths = { ...(L.widths || {}), [key]: width(e) };
        this.saveLayout();
        // the release is no click on the title (no sort)
        this.moved = true; setTimeout(() => { this.moved = false; }, 0);
      };
      document.addEventListener("mousemove", move); document.addEventListener("mouseup", up);
    };
    rz.onclick = ev => ev.stopPropagation();
    // double-click: as wide as the title and the values
    rz.ondblclick = ev => {
      ev.stopPropagation();
      const c = this.cols.find(x => x.key === key);
      let w = textWidthIn(c.label, "600 12.5px") + 34;
      for (const r of this.view.slice(0, 300)) {
        const t = c.value ? c.value(r) : r[c.key];
        w = Math.max(w, textWidthIn(typeof t === "number" ? (Number.isInteger(t) ? fmtInt(t) : fmtSig(t, 4)) : t, "13px") + 24);
      }
      const L = tableLayout(this.id); L.widths = { ...(L.widths || {}), [key]: Math.min(600, Math.ceil(w)) };
      this.saveLayout(); this.relayout();
    };
    // move: drag the title onto another
    h.addEventListener("dragstart", ev => { ev.dataTransfer.setData("text/plain", key); ev.dataTransfer.effectAllowed = "move"; this.dragKey = key; h.classList.add("dragging"); });
    h.addEventListener("dragend", () => { h.classList.remove("dragging"); this.head.querySelectorAll(".dropl,.dropr").forEach(x => x.classList.remove("dropl", "dropr")); this.dragKey = null; });
    h.addEventListener("dragover", ev => {
      if (!this.dragKey || this.dragKey === key) return;
      ev.preventDefault();
      const r = h.getBoundingClientRect(), right = ev.clientX > r.left + r.width / 2;
      h.classList.toggle("dropr", right); h.classList.toggle("dropl", !right);
    });
    h.addEventListener("dragleave", () => h.classList.remove("dropl", "dropr"));
    h.addEventListener("drop", ev => {
      ev.preventDefault();
      const from = this.dragKey;
      if (!from || from === key) return;
      const r = h.getBoundingClientRect(), right = ev.clientX > r.left + r.width / 2;
      this.moveColumn(from, key, right);
      this.moved = true; setTimeout(() => { this.moved = false; }, 0);
    });
  }
  /* column `from` before (or after) column `to` */
  moveColumn(from, to, after) {
    const L = tableLayout(this.id), keys = this.allCols.map(c => c.key);
    const order = (L.order || []).filter(k => keys.includes(k));
    for (const k of keys) if (!order.includes(k)) order.splice(Math.min(keys.indexOf(k), order.length), 0, k);
    order.splice(order.indexOf(from), 1);
    order.splice(order.indexOf(to) + (after ? 1 : 0), 0, from);
    L.order = order;
    this.saveLayout(); this.relayout();
  }
  setTemplate(tpl) {
    this.tpl = tpl;
    this.head.style.gridTemplateColumns = tpl;
    this.body.querySelectorAll(".vtrow").forEach(r => { r.style.gridTemplateColumns = tpl; });
  }
  saveLayout() { if (typeof save === "function") save(); }
  relayout() { this.layout(); this.sort(); this.draw(true); }

  /* show or hide columns, and the layout back as it was */
  columnMenu(x, y) {
    document.querySelectorAll(".vtmenu").forEach(m => m.remove());
    const L = tableLayout(this.id), hidden = new Set(L.hidden || []);
    const shown = this.cols.map(c => c.key), order = shown.concat(this.allCols.map(c => c.key).filter(k => !shown.includes(k)));
    const menu = el("div", { class: "vtmenu glass", role: "dialog" }, `<b>Columns</b>
      <div class="vtcols">${order.map(k => { const c = this.allCols.find(x => x.key === k); return `<label><input type="checkbox" data-k="${esc(k)}"${hidden.has(k) ? "" : " checked"}> ${esc(c.label || c.title || k)}</label>`; }).join("")}</div>
      <p>Drag a column's title to move it, its right edge to resize it (double-click to fit).</p>
      <div class="row"><button class="btn sm" data-a="all">Show all</button><button class="btn sm" data-a="reset" title="Every column back, in its place and width">Reset</button></div>`);
    document.body.appendChild(menu);
    menu.style.left = Math.max(8, Math.min(window.innerWidth - menu.offsetWidth - 8, x)) + "px";
    menu.style.top = Math.max(8, Math.min(window.innerHeight - menu.offsetHeight - 8, y)) + "px";
    menu.querySelectorAll("input[data-k]").forEach(box => box.onchange = () => {
      const h = new Set(tableLayout(this.id).hidden || []);
      if (box.checked) h.delete(box.dataset.k); else h.add(box.dataset.k);
      if (h.size >= this.allCols.length) { box.checked = true; return; }
      tableLayout(this.id).hidden = [...h];
      this.saveLayout(); this.relayout();
    });
    menu.querySelector('[data-a="all"]').onclick = () => { tableLayout(this.id).hidden = []; this.saveLayout(); this.relayout(); menu.remove(); };
    menu.querySelector('[data-a="reset"]').onclick = () => { delete S.tables[this.id]; this.saveLayout(); this.relayout(); menu.remove(); };
    // closed by a click elsewhere or Escape
    const close = () => { menu.remove(); document.removeEventListener("mousedown", off, true); document.removeEventListener("keydown", key, true); };
    const off = ev => { if (!menu.contains(ev.target)) close(); };
    const key = ev => { if (ev.key === "Escape") { ev.stopPropagation(); close(); } };
    setTimeout(() => { document.addEventListener("mousedown", off, true); document.addEventListener("keydown", key, true); }, 0);
  }

  setRows(rows) { this.rows = rows; this.sort(); this.draw(true); return this; }
  sort() {
    this.view = this.rows.slice();
    const c = this.allCols.find(c => c.key === this.sortKey);
    if (c) {
      const val = c.value || (r => r[c.key]), dir = this.sortDir;
      const keyed = this.view.map(r => [val(r), r]);
      keyed.sort((a, b) => {
        const x = a[0], y = b[0], xn = x == null || (typeof x === "number" && isNaN(x)), yn = y == null || (typeof y === "number" && isNaN(y));
        if (xn || yn) return xn === yn ? 0 : xn ? 1 : -1;
        return (typeof x === "number" && typeof y === "number" ? x - y : String(x).localeCompare(String(y), undefined, { numeric: true })) * dir;
      });
      this.view = keyed.map(k => k[1]);
    }
    this.titles();
  }
  draw(reset) {
    const rh = this.opts.rowHeight, n = this.view.length;
    this.space.style.height = n * rh + "px";
    if (reset) this.drawn = null;
    const top = this.body.scrollTop, h = this.body.clientHeight || this.opts.height;
    const a = Math.max(0, Math.floor(top / rh) - 8), b = Math.min(n, Math.ceil((top + h) / rh) + 8);
    if (this.drawn && this.drawn[0] === a && this.drawn[1] === b) return;
    this.drawn = [a, b];
    let html = "";
    for (let i = a; i < b; i++) {
      const r = this.view[i], cls = (this.opts.rowClass ? this.opts.rowClass(r) : "") + (this.selected != null && this.selected === r ? " sel" : "");
      html += `<div class="vtrow ${cls}" data-i="${i}" style="top:${i * rh}px;height:${rh}px;grid-template-columns:${this.tpl}">${this.cols.map(c => `<div class="${c.num ? "num " : ""}${c.cls || ""}">${c.html ? c.html(r) : esc(c.value ? c.value(r) : r[c.key])}</div>`).join("")}</div>`;
    }
    this.body.querySelectorAll(".vtrow").forEach(e => e.remove());
    this.space.insertAdjacentHTML("beforebegin", html);
    this.foot.innerHTML = (this.opts.foot ? this.opts.foot(n, this.rows.length) : `${fmtInt(n)} rows`) +
      `<button class="btn sm ghost vtgear" type="button" title="Show, hide or reset the columns (or right-click a column's title)">${ICONS.gear}Columns</button>`;
    const csv = this.foot.querySelector("[data-csv]");
    if (csv) csv.onclick = ev => { ev.preventDefault(); this.csv(); };
    const gear = this.foot.querySelector(".vtgear");
    gear.onclick = ev => { ev.stopPropagation(); const r = gear.getBoundingClientRect(); this.columnMenu(r.right - 270, r.top - 12 - Math.min(440, 110 + this.allCols.length * 26)); };
  }
  /* select a row and bring it into view */
  select(row, scroll = true) {
    this.selected = row;
    const i = this.view.indexOf(row);
    if (scroll && i >= 0) {
      const rh = this.opts.rowHeight, top = this.body.scrollTop, h = this.body.clientHeight;
      if (i * rh < top || (i + 1) * rh > top + h) this.body.scrollTop = Math.max(0, i * rh - h / 3);
    }
    this.draw(true);
  }
  csv(name) {
    if (!this.view.length) return;
    const rows = this.view.map(r => { const o = {}; for (const c of this.cols) if (!c.noCsv) o[c.label] = c.csv ? c.csv(r) : c.value ? c.value(r) : r[c.key]; return o; });
    download((name || this.opts.csvName || "table") + ".csv", toCsv(rows), "text/csv");
  }
}
