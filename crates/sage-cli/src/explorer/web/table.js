/* A table that draws only the rows in view: tens of thousands of rows, as
   fast as a few dozen. Sorting by any column, a click per row, controls in
   cells, CSV of the rows shown. */

class VTable {
  /* columns: [{ key, label, width ("120px", "1fr"), num, cls, value(row), html(row), csv(row), title }] */
  constructor(host, opts) {
    this.opts = { rowHeight: 34, height: 460, ...opts };
    this.cols = opts.columns;
    this.rows = []; this.view = [];
    this.sortKey = opts.sortKey || null; this.sortDir = opts.sortDir || 1;
    this.selected = null;
    this.root = el("div", { class: "vt" });
    const tpl = this.cols.map(c => c.width || "1fr").join(" ");
    this.root.innerHTML = `<div class="vthead" style="grid-template-columns:${tpl}">${this.cols.map(c => `<div class="${c.num ? "num" : ""}" data-k="${esc(c.key)}" title="${esc(c.title || "Sort")}">${esc(c.label)}</div>`).join("")}</div>
      <div class="vtbody" style="height:${this.opts.height}px"><div class="vtspace"></div></div><div class="vtfoot"></div>`;
    host.innerHTML = ""; host.appendChild(this.root);
    this.tpl = tpl;
    this.body = this.root.querySelector(".vtbody");
    this.space = this.root.querySelector(".vtspace");
    this.foot = this.root.querySelector(".vtfoot");
    this.head = this.root.querySelector(".vthead");
    this.head.querySelectorAll("div").forEach(h => h.onclick = () => { const k = h.dataset.k; if (this.sortKey === k) this.sortDir = -this.sortDir; else { this.sortKey = k; this.sortDir = this.cols.find(c => c.key === k).num ? -1 : 1; } this.sort(); this.draw(true); });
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
  }
  setRows(rows) { this.rows = rows; this.sort(); this.draw(true); return this; }
  sort() {
    this.view = this.rows.slice();
    const c = this.cols.find(c => c.key === this.sortKey);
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
    this.head.querySelectorAll("div").forEach(h => { const c2 = this.cols.find(c => c.key === h.dataset.k); h.textContent = c2.label + (h.dataset.k === this.sortKey ? (this.sortDir > 0 ? " ↑" : " ↓") : ""); });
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
    this.foot.innerHTML = this.opts.foot ? this.opts.foot(n, this.rows.length) : `${fmtInt(n)} rows`;
    const csv = this.foot.querySelector("[data-csv]");
    if (csv) csv.onclick = () => this.csv();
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
