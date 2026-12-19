/* The page's adjustable edges, and the details panel at the bottom of the
   window. Drag the side panel's right edge, the details panel's top edge,
   the figure editor's left edge and the spectrum window's split; each size
   is kept in this browser (for every experiment). A protein's, peptide's or
   crosslink's details open in the bottom part of the window, their sections
   side by side, the page above it still scrolling. */

const UI_KEY = "xnova-explorer/ui";
const UI = Object.assign({ side: 236, detail: 0.46, figdrawer: 380, evside: 430 }, store.get(UI_KEY) || {});
function saveUi() { store.set(UI_KEY, UI); }
function applyUi() {
  const b = document.body.style;
  b.setProperty("--side", Math.round(UI.side) + "px");
  b.setProperty("--detail-h", Math.round(UI.detail * window.innerHeight) + "px");
  b.setProperty("--figdrawer-w", Math.round(UI.figdrawer) + "px");
  b.setProperty("--evside-w", Math.round(UI.evside) + "px");
}
/* a drag of `handle` along `axis`: onMove(delta from the press), onEnd() */
function dragEdge(handle, axis, onStart, onMove, onEnd) {
  handle.addEventListener("mousedown", ev => {
    if (ev.button !== 0) return;
    ev.preventDefault(); ev.stopPropagation();
    const start = axis === "x" ? ev.clientX : ev.clientY;
    onStart && onStart();
    document.body.classList.add("dragging-" + axis);
    const move = e => onMove((axis === "x" ? e.clientX : e.clientY) - start);
    const up = () => {
      document.removeEventListener("mousemove", move); document.removeEventListener("mouseup", up);
      document.body.classList.remove("dragging-" + axis);
      onEnd && onEnd();
    };
    document.addEventListener("mousemove", move); document.addEventListener("mouseup", up);
  });
}
function edgeHandle(cls, title) { return el("div", { class: "edge " + cls, title, role: "separator" }); }

/* the details panel: a top edge to drag, the sections side by side */
function layoutDetail(dr) {
  if (!dr.querySelector(":scope > .edge")) {
    const h = edgeHandle("edge-y detailedge", "Drag to make the details taller or shorter; double-click: half the window");
    let from = 0;
    dragEdge(h, "y", () => { from = UI.detail * window.innerHeight; },
      d => { UI.detail = clamp((from - d) / window.innerHeight, 0.18, 0.9); applyUi(); },
      () => { saveUi(); redrawFigures(); });
    h.addEventListener("dblclick", () => { UI.detail = 0.46; applyUi(); saveUi(); redrawFigures(); });
    dr.prepend(h);
  }
  // the header stays across; everything below in sections, a new one at each heading or block
  const kids = [...dr.children].filter(c => !c.classList.contains("edge") && !c.classList.contains("dhead") && !c.classList.contains("dsub") && !c.classList.contains("dsections"));
  if (!kids.length) return;
  let grid = dr.querySelector(":scope > .dsections");
  if (!grid) { grid = el("div", { class: "dsections" }); dr.appendChild(grid); }
  let sec = grid.lastElementChild;
  const starts = c => c.tagName === "H3" || ["fvals", "fcmp", "fev", "gsgenes"].includes(c.id);
  for (const c of kids) {
    if (!sec || starts(c)) { sec = el("div", { class: "dsec" }); grid.appendChild(sec); }
    sec.appendChild(c);
    if (c.id === "pseq") sec.classList.add("wide");
  }
}
/* lay out a panel as soon as its content is written (before its figures are drawn) */
function onWrite(node, fn) {
  const d = Object.getOwnPropertyDescriptor(Element.prototype, "innerHTML");
  Object.defineProperty(node, "innerHTML", { configurable: true, get() { return d.get.call(this); }, set(v) { d.set.call(this, v); fn(this); } });
  new MutationObserver(() => fn(node)).observe(node, { childList: true });
}
/* a row clicked to open the details should not end up behind them */
let lastPress = null;
document.addEventListener("mousedown", ev => { lastPress = ev.target; }, true);
function revealPressed() {
  const t = lastPress, dr = $("detail");
  if (!t || !t.isConnected || dr.contains(t)) return;
  const row = t.closest(".vtrow, tr, [data-r]") || t, r = row.getBoundingClientRect();
  const top = window.innerHeight - UI.detail * window.innerHeight - 10;
  if (r.bottom > top - 6 && r.top > 0) window.scrollBy({ top: r.bottom - top + 48, behavior: "smooth" });
}

function initLayout() {
  applyUi();
  window.addEventListener("resize", debounce(applyUi, 100));
  // the side panel's right edge
  const side = document.querySelector(".side");
  if (side) {
    const h = edgeHandle("edge-x sideedge", "Drag to widen or narrow the side panel; double-click: as it was");
    let from = 0;
    dragEdge(h, "x", () => { from = UI.side; }, d => { UI.side = clamp(from + d, 170, 440); applyUi(); }, () => { saveUi(); redrawFigures(); });
    h.addEventListener("dblclick", () => { UI.side = 236; applyUi(); saveUi(); redrawFigures(); });
    side.appendChild(h);
  }
  // the details panel (its content is written anew each time) and the figure editor
  const dr = $("detail"), fd = $("figdrawer");
  onWrite(dr, layoutDetail);
  new MutationObserver(() => {
    const on = dr.classList.contains("on"), was = document.body.classList.contains("detail-on");
    document.body.classList.toggle("detail-on", on);
    if (on && !was) requestAnimationFrame(revealPressed);
    if (!on && was) detailClosed();
  }).observe(dr, { attributes: true, attributeFilter: ["class"] });
  initHistory(dr);
  onWrite(fd, node => {
    if (node.querySelector(":scope > .edge")) return;
    const h = edgeHandle("edge-x figedge", "Drag to widen or narrow the editor");
    let from = 0;
    dragEdge(h, "x", () => { from = UI.figdrawer; }, d => { UI.figdrawer = clamp(from - d, 300, 760); applyUi(); }, saveUi);
    node.prepend(h);
  });
}
/* ---------- the details in the browser's history ----------
   Each details view opened (a protein, peptide, crosslink, run, sample,
   gene set or quantified row) and the spectrum window are steps in the
   browser's history, as the pages are: back and forward (the mouse's side
   buttons, Alt+arrows) reopen the view before or after, scrolled as it was
   left. A view closed (×, Esc) that was opened from the page itself is a
   step back, so that forward opens it again. The steps hold this page's
   views: after a reload, a step to an older view closes the panel. */
const NAV = { views: new Map(), next: 1, restoring: false, detail: 0, overlay: 0 };
function pageOfHash() { return (location.hash.match(/^#\/([\w-]+)/) || [])[1] || "overview"; }
function navState(extra) { return { xnDetail: NAV.detail, xnOverlay: NAV.overlay, xnPage: pageOfHash(), ...extra }; }
function navPush(state) { try { history.pushState(state, "", location.href); } catch (e) { } }
function navReplace(state) { try { history.replaceState(state, "", location.href); } catch (e) { } }
/* the details' scroll positions: the panel's and each section's */
function detailScrollers() { const dr = $("detail"); return [dr, ...dr.querySelectorAll(".dsections, .dsec")]; }
function detailScroll() { return detailScrollers().map(e => [Math.round(e.scrollTop), Math.round(e.scrollLeft)]); }
function setDetailScroll(list) { detailScrollers().forEach((e, i) => { if (list[i]) { e.scrollTop = list[i][0]; e.scrollLeft = list[i][1]; } }); }
/* the view shown keeps its scroll positions in its step */
function keepDetailScroll() {
  const st = history.state;
  if (st && NAV.detail && st.xnDetail === NAV.detail && !st.xnOverlay) navReplace({ ...st, xnScroll: detailScroll() });
}
/* a details view opened (`reopen` opens it again): a step, unless a step is being retraced */
function detailOpened(reopen) {
  if (NAV.restoring) return;
  keepDetailScroll();
  const from = NAV.detail, id = NAV.next++;
  NAV.views.set(id, reopen);
  NAV.detail = id; NAV.overlay = 0;
  navPush(navState({ xnFrom: from }));
}
/* the spectrum window opened over the details */
function overlayOpened(reopen) {
  if (NAV.restoring || NAV.overlay) return;
  keepDetailScroll();
  const id = NAV.next++;
  NAV.views.set(id, reopen);
  NAV.overlay = id;
  navPush(navState({ xnFrom: NAV.detail }));
}
/* closed by the user: a step back when the view was opened from the page. Decided
   once the code that closed it has run (this runs as a microtask): when that code
   moved to another page, as "Show in the design" does, the new page keeps its step */
function detailClosed() {
  if (NAV.restoring || !NAV.detail) return;
  const st = history.state || {}, id = NAV.detail;
  NAV.detail = 0;
  if (st.xnDetail === id && st.xnFrom === 0 && !st.xnOverlay && st.xnPage === pageOfHash()) history.back();
  else navReplace({ ...st, ...navState({ xnFrom: st.xnFrom || 0 }) });
}
function overlayClosed() {
  if (NAV.restoring || !NAV.overlay) return;
  const id = NAV.overlay;
  NAV.overlay = 0;
  queueMicrotask(() => { const st = history.state || {}; if (st.xnOverlay === id) history.back(); else if (st.xnOverlay) navReplace({ ...st, xnOverlay: 0 }); });
}
/* a step retraced: its details view (or none), and the spectrum window open or not */
function navRestore(st) {
  const dr = $("detail");
  NAV.restoring = true;
  lastPress = null;
  try {
    document.querySelectorAll(".scrim:not(.evscrim)").forEach(s => s.remove());
    if (st.xnDetail !== NAV.detail) {
      const view = st.xnDetail ? NAV.views.get(st.xnDetail) : null;
      if (view) { NAV.detail = st.xnDetail; view(); }
      else { NAV.detail = 0; dr.classList.remove("on"); }
    }
    if (NAV.detail && st.xnScroll) { const sc = st.xnScroll; requestAnimationFrame(() => requestAnimationFrame(() => setDetailScroll(sc))); }
    const over = st.xnOverlay ? NAV.views.get(st.xnOverlay) : null;
    if (over && st.xnOverlay !== NAV.overlay) { NAV.overlay = st.xnOverlay; over(); }
    else if (!over && NAV.overlay) { NAV.overlay = 0; closeEvidence(); }
  } catch (e) {
    console.error(e);
  } finally {
    NAV.restoring = false;
  }
}
function initHistory(dr) {
  // this step, and each page's when it is opened, hold the views shown then
  navReplace(navState({ xnFrom: 0 }));
  addEventListener("hashchange", () => { if (!history.state || history.state.xnDetail == null) navReplace(navState({ xnFrom: NAV.detail })); });
  addEventListener("popstate", ev => { if (ev.state && ev.state.xnDetail != null) navRestore(ev.state); });
  dr.addEventListener("scroll", debounce(keepDetailScroll, 250), true);
}

/* the spectrum window's split between its list and the spectrum */
function wireEvidenceSplit(scrim) {
  const h = scrim.querySelector(".evsplit");
  if (!h || h.dataset.wired) return;
  h.dataset.wired = "1";
  let from = 0;
  dragEdge(h, "x", () => { from = UI.evside; }, d => { UI.evside = clamp(from + d, 200, Math.max(260, window.innerWidth * 0.6)); applyUi(); }, () => { saveUi(); if (EVW.table) EVW.table.draw(true); });
  h.addEventListener("dblclick", () => { UI.evside = 430; applyUi(); saveUi(); if (EVW.table) EVW.table.draw(true); });
}
