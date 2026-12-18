/* Start: unpack the data, restore the saved changes, draw the first page;
   the search box, the theme, the background and the keyboard. */

/* ---------- the search box: proteins, peptides, crosslinks, runs ---------- */
function searchAll(text) {
  const q = text.trim(), low = q.toLowerCase(), out = [];
  if (q.length < 2) return out;
  const push = (score, kind, label, desc, open) => out.push({ score, kind, label, desc, open });
  const P = S.data.proteins;
  if (P) {
    const prot = col(P, "protein");
    for (let i = 0; i < prot.length && out.length < 400; i++) {
      const id = prot[i], inf = info(id), gene = (inf.gene || "").toLowerCase(), acc = accession(id).toLowerCase();
      const score = gene === low || acc === low ? 0 : gene.startsWith(low) || acc.startsWith(low) ? 1 : gene.includes(low) || acc.includes(low) || id.toLowerCase().includes(low) ? 2 : inf.description.toLowerCase().includes(low) ? 3 : -1;
      if (score >= 0) push(score, "protein", inf.gene || entryName(id), `${accession(id)} · ${inf.description}`, () => openProtein(id, i));
    }
  }
  const Pe = S.data.peptides;
  if (Pe && /^[a-z]{4,}$/i.test(q)) {
    const seq = col(Pe, "sequence"), up = q.toUpperCase();
    for (let k = 0, n = 0; k < seq.length && n < 40; k++) if (seq[k].includes(up)) { n++; push(seq[k] === up ? 1 : 4, "peptide", seq[k], geneOf(col(Pe, "protein")[k]), () => openPeptide(k)); }
  }
  const X = S.data.crosslinks;
  if (X) {
    const pa = col(X, "protein_a"), pb = col(X, "protein_b"), sa = col(X, "site_a"), sb = col(X, "site_b");
    for (let r = 0, n = 0; r < pa.length && n < 30; r++) {
      const hay = `${geneOf(pa[r])} ${sa[r]} ${geneOf(pb[r])} ${sb[r]} ${pa[r]} ${pb[r]}`.toLowerCase();
      if (hay.includes(low)) { n++; push(3, "crosslink", `${geneOf(pa[r])} ${sa[r]} – ${geneOf(pb[r])} ${sb[r]}`, col(X, "type")[r], () => openCrosslink(r)); }
    }
  }
  for (const r of S.runs) if (r.file.toLowerCase().includes(low)) push(2, "run", r.file, runCondition(r.index), () => openRun(r.index));
  S.samples.forEach(s => { if (s.name.toLowerCase().includes(low) && !s.runs.some(r => S.runs[r].file.toLowerCase().includes(low))) push(2, "sample", s.name, sampleOf(s.index).condition, () => openSample(s.index)); });
  for (const c of S.design.conditions) if (c.name.toLowerCase().includes(low)) push(2, "condition", c.name, `${conditionCounts()[c.name] || 0} samples`, () => { designFilter = c.name; go("experiment", () => invalidate("experiment")); });
  return out.sort((a, b) => a.score - b.score).slice(0, 30);
}
function wireSearch() {
  const q = $("q"), box = $("qres");
  let items = [], at = 0;
  const show = () => {
    items = searchAll(q.value); at = 0;
    if (!items.length) { box.classList.add("hidden"); return; }
    box.innerHTML = items.map((it, k) => `<div class="item${k === at ? " on" : ""}" data-k="${k}"><span class="k">${esc(it.kind)}</span><b>${esc(it.label)}</b><span class="d">${esc(it.desc || "")}</span></div>`).join("");
    box.classList.remove("hidden");
    box.querySelectorAll(".item").forEach(e => e.onmousedown = ev => { ev.preventDefault(); pick(+e.dataset.k); });
  };
  const pick = k => { const it = items[k]; if (!it) return; box.classList.add("hidden"); q.blur(); it.open(); };
  q.addEventListener("input", debounce(show, 120));
  q.addEventListener("focus", () => { if (q.value.trim().length >= 2) show(); });
  q.addEventListener("blur", () => setTimeout(() => box.classList.add("hidden"), 120));
  q.addEventListener("keydown", ev => {
    if (ev.key === "ArrowDown" || ev.key === "ArrowUp") { ev.preventDefault(); at = clamp(at + (ev.key === "ArrowDown" ? 1 : -1), 0, items.length - 1); box.querySelectorAll(".item").forEach((e, k) => e.classList.toggle("on", k === at)); }
    else if (ev.key === "Enter") pick(at);
    else if (ev.key === "Escape") { box.classList.add("hidden"); q.blur(); }
  });
}

function applyTheme() {
  document.body.dataset.theme = S.theme;
  // the condition colours follow the theme while they are the palette's own
  const other = S.theme === "light" ? PALETTE : PALETTE_LIGHT, mine = S.theme === "light" ? PALETTE_LIGHT : PALETTE;
  for (const c of S.design.conditions) { const k = other.indexOf(c.color); if (k >= 0) c.color = mine[k]; }
  for (const c of S.base.conditions) { const k = other.indexOf(c.color); if (k >= 0) c.color = mine[k]; }
}

(async function boot() {
  let data;
  try { data = $("xnova-data").textContent.trim() === "FOLDER" ? await openFolder() : await loadData(); }
  catch (e) { console.error(e); $("boot").innerHTML = `<div style="max-width:560px;line-height:1.5"><b>The results could not be opened.</b><br>${esc(e.message)}</div>`; return; }
  try { prepare(data); }
  catch (e) { console.error(e); $("boot").innerHTML = `<div style="max-width:520px;line-height:1.5"><b>The results could not be read.</b><br>${esc(e.message)}</div>`; return; }
  applyTheme();
  orderRuns();
  background.start(S.motion);
  $("title").textContent = S.title;
  $("title").addEventListener("keydown", ev => { if (ev.key === "Enter") { ev.preventDefault(); ev.target.blur(); } });
  $("title").addEventListener("blur", ev => { const t = ev.target.textContent.trim(); S.title = t || S.data.experiment.name; ev.target.textContent = S.title; document.title = S.title + " - XNova results explorer"; save(); invalidate("overview", "experiment"); });
  document.title = S.title + " - XNova results explorer";
  $("sidefoot").innerHTML = `<b>XNova ${esc(data.xnova)}</b><br>Page made ${esc(data.created)}<br>${store.persistent ? "Changes are kept in this browser." : "Changes last until the page is closed."}
    <div class="sidelinks"><a href="#" data-a="saveview" title="The design, comparisons, derived quantities and figure settings as a file: to give with the page, or to keep">Save view…</a> · <a href="#" data-a="openview" title="A view file saved from this experiment's page">Open view…</a> · <a href="#" data-a="print" title="The page shown, for a PDF (your browser's Save as PDF)">Print / PDF</a></div>`;
  $("sidefoot").querySelector('[data-a="saveview"]').onclick = ev => { ev.preventDefault(); exportView(); };
  $("sidefoot").querySelector('[data-a="openview"]').onclick = ev => { ev.preventDefault(); importView(); };
  $("sidefoot").querySelector('[data-a="print"]').onclick = ev => { ev.preventDefault(); window.print(); };
  // printed in the light theme (ink, paper), then back
  let printTheme = null;
  window.addEventListener("beforeprint", () => { if (S.theme !== "light") { printTheme = S.theme; S.theme = "light"; applyTheme(); redrawFigures(); } });
  window.addEventListener("afterprint", () => { if (printTheme) { S.theme = printTheme; printTheme = null; applyTheme(); redrawFigures(); } });
  initLayout();
  buildNav();
  wireSearch();
  $("themebtn").onclick = () => { S.theme = S.theme === "dark" ? "light" : "dark"; applyTheme(); save(); background.retheme(); invalidate(); evidenceTheme(); };
  $("motionbtn").onclick = () => { S.motion = background.toggle(); save(); toast(S.motion ? "The background moves." : "The background is still."); };
  bus.on("design", why => {
    qcCache.version = -1;
    for (const p of PAGES) if (p.id !== current) dirty.add(p.id);
    if (current === "experiment" && why !== "reset" && why !== "names" && why !== "import") {
      const host = $("expdesign"), keep = designTable && designTable.root.isConnected ? designTable.body.scrollTop : 0;
      if (host) { renderDesign(host); if (designTable) { designTable.body.scrollTop = keep; designTable.draw(true); } }
    } else render(current);
    for (const f of Object.values(FIGS)) if (f.root.isConnected && !f.root.closest(".page")) f.redraw();
  });
  document.addEventListener("keydown", ev => {
    const typing = /INPUT|TEXTAREA|SELECT/.test(document.activeElement.tagName) || document.activeElement.isContentEditable;
    if (ev.key === "/" && !typing) { ev.preventDefault(); $("q").focus(); }
    if (ev.key === "Escape") { $("detail").classList.remove("on"); $("figdrawer").classList.remove("on"); tip.hide(); }
  });
  addEventListener("hashchange", route);
  $("app").classList.remove("hidden");
  $("boot").remove();
  route();
})();
