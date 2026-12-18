/* Pathway enrichment, offline: a comparison's genes against gene sets (GMT
   files: imported and kept in this browser, or the gene sets beside XNova
   when it serves the page).
   - Over-representation: the up, down or changed genes among the tested
     ones, each set's hypergeometric p (one-sided), Benjamini-Hochberg q and
     odds ratio; the tested genes are the background.
   - Ranked: the 1D annotation enrichment of Cox & Mann (BMC Bioinformatics
     2012): the tested genes ranked by fold change, each set's members against
     the others by Mann-Whitney U (two-sided, normal approximation), and the
     score s = 2 (mean rank in - mean rank out) / n, from -1 to 1. */

const PATH = { collection: "", method: "ora", direction: "up", min: 5, max: 500, q: 0.05, comparison: null };
const GENESETS = { list: null, sets: new Map() };

/* ---------- gene set files ---------- */
/* GMT: name, description, genes (tab-separated); Enrichr's "GENE,1.0" weights dropped */
function parseGmt(text) {
  const sets = [];
  for (const line of text.split(/\r?\n/)) {
    const f = line.split("\t");
    if (f.length < 3 || !f[0].trim()) continue;
    const genes = [...new Set(f.slice(2).map(g => g.replace(/,.*$/, "").trim().toUpperCase()).filter(Boolean))];
    if (genes.length) sets.push({ name: f[0].trim(), desc: (f[1] || "").trim(), genes });
  }
  return sets;
}
function idb() {
  return new Promise((ok, fail) => {
    const r = indexedDB.open("xnova-genesets", 1);
    r.onupgradeneeded = () => r.result.createObjectStore("gmt");
    r.onsuccess = () => ok(r.result);
    r.onerror = () => fail(r.error);
  });
}
async function idbDo(mode, fn) {
  const db = await idb();
  return new Promise((ok, fail) => { const tx = db.transaction("gmt", mode); const r = fn(tx.objectStore("gmt")); tx.oncomplete = () => ok(r && r.result); tx.onerror = () => fail(tx.error); });
}
/* the collections: imported (this browser) and XNova's (when it serves the page) */
async function genesetList() {
  const list = [];
  try { for (const name of (await idbDo("readonly", st => st.getAllKeys())) || []) list.push({ id: "browser:" + name, name, source: "browser" }); } catch (e) { /* no IndexedDB (a private window) */ }
  if (XN) { try { const r = await xnApi("genesets"); for (const s of r.sets) list.push({ id: "xnova:" + s.name, name: s.name, source: "xnova", bytes: s.bytes }); GENESETS.folder = r.folder; } catch (e) { /* an older XNova */ } }
  GENESETS.list = list;
  return list;
}
async function genesetsOf(id) {
  if (GENESETS.sets.has(id)) return GENESETS.sets.get(id);
  const [source, name] = [id.slice(0, id.indexOf(":")), id.slice(id.indexOf(":") + 1)];
  let text;
  if (source === "browser") text = await idbDo("readonly", st => st.get(name));
  else { const r = await fetch("/api/genesets/" + encodeURIComponent(name), { headers: { "X-XNova-Token": XN.token } }); if (!r.ok) throw new Error(`${name}: XNova answered ${r.status}`); text = await r.text(); }
  if (!text) throw new Error(`${name}: not found`);
  const sets = parseGmt(text);
  GENESETS.sets.set(id, sets);
  return sets;
}
function importGmt(then) {
  const input = el("input", { type: "file", accept: ".gmt,.txt,text/plain", multiple: "multiple" });
  input.onchange = async () => {
    for (const file of input.files) {
      const text = await file.text(), sets = parseGmt(text);
      if (!sets.length) { toast(`${file.name}: no gene sets (GMT: name, description, genes, tab-separated)`); continue; }
      try { await idbDo("readwrite", st => st.put(text, file.name)); toast(`${file.name}: ${fmtInt(sets.length)} gene sets kept in this browser`); PATH.collection = "browser:" + file.name; }
      catch (e) { toast(`${file.name}: this browser keeps nothing here (${e.message || e})`); }
    }
    then && then();
  };
  input.click();
}

/* ---------- the tests ---------- */
/* P(X >= k), X hypergeometric: k of the n picked from N hold the K marked */
function hyperUpper(k, N, K, n) {
  if (k <= 0) return 1;
  const lc = (a, b) => lgamma(a + 1) - lgamma(b + 1) - lgamma(a - b + 1);
  const den = lc(N, n), hi = Math.min(K, n);
  let p = 0;
  for (let x = k; x <= hi; x++) p += Math.exp(lc(K, x) + lc(N - K, n - x) - den);
  return Math.min(1, p);
}
/* a comparison's genes: each gene's row with the lowest p (its fold change, p and call) */
function comparisonGenes(res) {
  const ds = res.ds, genes = new Map();
  for (let i = 0; i < ds.n; i++) {
    if (!isNum(res.p[i]) || !isNum(res.fc[i])) continue;
    const g = (ds.level === "gene" ? ds.ids[i] : geneOf(ds.protein[i]) || "").toUpperCase();
    if (!g) continue;
    const old = genes.get(g);
    if (!old || res.p[i] < res.p[old.row]) genes.set(g, { gene: g, row: i, fc: res.fc[i], p: res.p[i], call: res.call[i] });
  }
  return genes;
}
function enrichment(res, sets, opts) {
  const genes = comparisonGenes(res);
  const annotated = new Set();
  for (const s of sets) for (const g of s.genes) if (genes.has(g)) annotated.add(g);
  const universe = [...annotated], N = universe.length;
  const out = [];
  if (opts.method === "ranked") {
    // ranks of the fold changes (ties: mean rank), once
    const order = universe.slice().sort((a, b) => genes.get(a).fc - genes.get(b).fc), rank = new Map();
    let tie = 0;
    for (let i = 0; i < N;) { let j = i; while (j + 1 < N && genes.get(order[j + 1]).fc === genes.get(order[i]).fc) j++; const r = (i + j) / 2 + 1, t = j - i + 1; tie += t * t * t - t; for (let k = i; k <= j; k++) rank.set(order[k], r); i = j + 1; }
    const total = N * (N + 1) / 2;
    for (const s of sets) {
      const members = s.genes.filter(g => rank.has(g)), K = members.length;
      if (K < opts.min || K > opts.max || K >= N) continue;
      let R = 0;
      for (const g of members) R += rank.get(g);
      const U = R - K * (K + 1) / 2, mu = K * (N - K) / 2, v = K * (N - K) / 12 * ((N + 1) - tie / (N * (N - 1)));
      const z = v > 0 ? (U - mu) / Math.sqrt(v) : 0;
      const score = 2 * (R / K - (total - R) / (N - K)) / N;
      out.push({ set: s, K, k: K, score, p: Math.min(1, 2 * normUpper(Math.abs(z))), members });
    }
  } else {
    const picked = universe.filter(g => { const c = genes.get(g).call; return opts.direction === "up" ? c > 0 : opts.direction === "down" ? c < 0 : c !== 0; });
    const inList = new Set(picked), n = picked.length;
    for (const s of sets) {
      const members = s.genes.filter(g => annotated.has(g)), K = members.length;
      if (K < opts.min || K > opts.max) continue;
      const hits = members.filter(g => inList.has(g)), k = hits.length;
      const a = k, b = K - k, c = n - k, d = N - K - n + k;
      const odds = (a + 0.5) * (d + 0.5) / ((b + 0.5) * (c + 0.5));
      out.push({ set: s, K, k, odds, p: n ? hyperUpper(k, N, K, n) : 1, members: hits });
    }
    out.n = n;
  }
  const q = bh(out.map(r => r.p));
  out.forEach((r, i) => r.q = q[i]);
  out.sort((x, y) => x.p - y.p || (y.k - x.k));
  return { rows: out, N, genes, picked: out.n, sets: sets.length };
}

/* ---------- the page ---------- */
RENDER.pathways = sec => {
  const cmps = S.comparisons.filter(c => compareResult(c).ok);
  if (!PATH.comparison || !cmps.some(c => c.id === PATH.comparison)) PATH.comparison = (activeComparison() || cmps[0] || {}).id || null;
  sec.innerHTML = `<div class="card glass"><div class="head"><h2>Pathway enrichment</h2><span class="sub" id="pwsub"></span></div>
      <div class="grid g4" style="gap:10px;align-items:end">
        <label class="field"><span>Comparison</span><select class="input" id="pwcmp">${cmps.map(c => `<option value="${c.id}"${c.id === PATH.comparison ? " selected" : ""}>${esc(comparisonName(c))}</option>`).join("")}</select></label>
        <div class="field"><span>Method</span><div class="seg" id="pwmethod"><button data-m="ora" title="The changed genes among the tested ones: hypergeometric test">Over-representation</button><button data-m="ranked" title="Every tested gene ranked by fold change: 1D annotation enrichment (Mann-Whitney U)">Ranked (1D)</button></div></div>
        <div class="field" id="pwdirf"><span>Genes</span><div class="seg" id="pwdir"><button data-d="up">Up</button><button data-d="down">Down</button><button data-d="both">Changed</button></div></div>
        <label class="field"><span>Gene sets</span><div class="row" style="flex-wrap:nowrap"><select class="input" id="pwsets" style="flex:1;min-width:0"></select><button class="btn sm" id="pwimport" title="A GMT file: gene set name, description, gene symbols (tab-separated), as Enrichr, MSigDB or GO make them">Import GMT…</button><button class="btn sm ghost" id="pwdel" title="Forget this imported file">Remove</button></div></label>
        <label class="field"><span>Set size</span><div class="row" style="flex-wrap:nowrap"><input class="input" type="number" id="pwmin" min="1" value="${PATH.min}" style="width:70px"> to <input class="input" type="number" id="pwmax" min="2" value="${PATH.max}" style="width:80px"></div></label>
        <label class="field"><span>q-value at most</span><input class="input" type="number" id="pwq" min="0" max="1" step="0.01" value="${PATH.q}"></label>
      </div>
      <p class="note" id="pwnote"></p></div>
    <div class="card glass" style="margin-top:14px"><div class="head"><h2>Top gene sets</h2><span class="sub" id="pwdotsub"></span></div><div id="pwdot"></div></div>
    <div class="card glass" style="margin-top:14px"><div class="head"><h2>Gene sets</h2><span class="sub" id="pwtabsub"></span><div class="right"><input class="input sm" id="pwfilter" placeholder="Filter: a gene set or a gene" style="width:220px"></div></div><div id="pwtable"></div></div>`;
  const seg = (id, key, attr) => sec.querySelectorAll(`#${id} button`).forEach(b => { b.classList.toggle("on", b.dataset[attr] === PATH[key]); b.onclick = () => { PATH[key] = b.dataset[attr]; RENDER.pathways(sec); }; });
  seg("pwmethod", "method", "m"); seg("pwdir", "direction", "d");
  sec.querySelector("#pwdirf").classList.toggle("hidden", PATH.method !== "ora");
  sec.querySelector("#pwcmp").onchange = e => { PATH.comparison = e.target.value; RENDER.pathways(sec); };
  for (const [id, key] of [["pwmin", "min"], ["pwmax", "max"], ["pwq", "q"]]) sec.querySelector("#" + id).onchange = e => { PATH[key] = Math.max(0, +e.target.value); RENDER.pathways(sec); };
  sec.querySelector("#pwimport").onclick = () => importGmt(() => { GENESETS.list = null; RENDER.pathways(sec); });
  const note = sec.querySelector("#pwnote");
  const draw = async () => {
    const list = GENESETS.list || await genesetList();
    const sel = sec.querySelector("#pwsets");
    if (!list.some(s => s.id === PATH.collection)) PATH.collection = (list[0] || {}).id || "";
    sel.innerHTML = list.length ? list.map(s => `<option value="${esc(s.id)}"${s.id === PATH.collection ? " selected" : ""}>${esc(s.name)}${s.source === "xnova" ? " (XNova)" : ""}</option>`).join("") : `<option value="">None yet: import a GMT file</option>`;
    sel.onchange = e => { PATH.collection = e.target.value; RENDER.pathways(sec); };
    const del = sec.querySelector("#pwdel");
    del.classList.toggle("hidden", !PATH.collection.startsWith("browser:"));
    del.onclick = async () => { const name = PATH.collection.slice(8); await idbDo("readwrite", st => st.delete(name)); GENESETS.sets.delete(PATH.collection); GENESETS.list = null; PATH.collection = ""; toast(`${name} removed from this browser`); RENDER.pathways(sec); };
    const c = S.comparisons.find(x => x.id === PATH.comparison);
    if (!c) { note.textContent = "Make a comparison first (Comparisons page)."; return; }
    if (!PATH.collection) {
      note.innerHTML = `No gene sets yet. Import a GMT file of gene symbols for your organism: for instance an <a href="https://maayanlab.cloud/Enrichr/#libraries" target="_blank" rel="noopener">Enrichr library</a> (GO Biological Process, Reactome, WikiPathways), <a href="https://www.gsea-msigdb.org/gsea/msigdb" target="_blank" rel="noopener">MSigDB</a> (mind its licence) or a file of your own. It is kept in this browser and used offline.${XN ? ` GMT files in XNova's <code>genesets</code> folder${GENESETS.folder ? ` (${esc(GENESETS.folder)})` : ""} are offered too.` : ""}`;
      return;
    }
    note.innerHTML = `<span class="spin"></span> Reading the gene sets…`;
    let sets;
    try { sets = await genesetsOf(PATH.collection); } catch (e) { note.textContent = e.message; return; }
    const res = compareResult(c), t0 = performance.now();
    const E = enrichment(res, sets, PATH);
    const found = E.rows.filter(r => r.q <= PATH.q).length;
    const unit = res.ds.level === "gene" ? "genes" : "genes of the proteins";
    note.textContent = `${fmtInt(E.sets)} gene sets, ${fmtInt(E.rows.length)} with ${PATH.min}-${PATH.max} of the ${fmtInt(E.N)} tested ${unit} that the sets name (the background)` +
      (PATH.method === "ora" ? `; ${fmtInt(E.picked)} of them ${PATH.direction === "both" ? "changed" : PATH.direction} in ${comparisonName(c)} (its cut-offs).` : `; ranked by log2 fold change in ${comparisonName(c)}.`) + ` ${(performance.now() - t0).toFixed(0)} ms.`;
    sec.querySelector("#pwsub").textContent = `${fmtInt(found)} at q ≤ ${PATH.q}`;
    drawPathways(sec, E, res);
  };
  draw();
};
function drawPathways(sec, E, res) {
  const ora = PATH.method === "ora", top = E.rows.slice(0, 25).filter(r => r.p < 1);
  const xOf = r => ora ? Math.log2(r.odds) : r.score;
  const qColor = r => r.q <= PATH.q ? cssVar("--accent") : cssVar("--faint");
  const dot = sec.querySelector("#pwdot");
  if (!top.length) dot.innerHTML = `<div class="empty">No gene set reaches the genes picked.</div>`;
  else figure(dot, "pathways-dots", st => ({
    title: ora ? "Over-represented gene sets" : "Gene sets up or down the ranking",
    size: (avail, s2) => ({ width: avail, height: s2.height || Math.max(260, top.length * 24 + 70) }),
    x: { type: "linear", domain: extent(top.map(xOf).concat([0]), 0.12), label: ora ? "log2 odds ratio" : "score s (-1 to 1)" },
    y: { type: "band", domain: top.map((r, k) => k), labels: k => top[k].set.name, labelChars: 40, padding: 0.3 },
    layers: [{ type: "points", data: top, x: xOf, y: r => top.indexOf(r), fill: qColor, r: r => 0.8 + 1.6 * Math.sqrt(r.k / Math.max(...top.map(t => t.k))),
      tip: r => `<b>${esc(r.set.name)}</b>${r.set.desc ? `<br><span class="m">${esc(r.set.desc)}</span>` : ""}<br>${ora ? `${r.k} of ${r.K} genes picked · odds ratio ${fmtNum(r.odds, 2)}` : `${r.K} genes · score ${fmtNum(r.score, 3)}`}<br>p ${fmtP(r.p)} · q ${fmtP(r.q)}`,
      click: r => openGeneSet(r, E, res) }],
    csv: () => top.map(r => ({ gene_set: r.set.name, size: r.K, overlap: r.k, odds_ratio: r.odds, score: r.score, p: r.p, q: r.q, genes: r.members.join(";") })),
  }), { pointSize: 6 });
  sec.querySelector("#pwdotsub").textContent = `the ${top.length} lowest p; size: ${ora ? "genes picked" : "genes"}; accent: q ≤ ${PATH.q}`;
  const rows = E.rows;
  const table = new VTable(sec.querySelector("#pwtable"), {
    columns: [
      { key: "name", label: "Gene set", width: "minmax(220px, 3fr)", value: r => r.set.name, html: r => `<span title="${esc(r.set.desc || r.set.name)}">${esc(r.set.name)}</span>` },
      { key: "K", label: "Size", width: "60px", num: true, value: r => r.K },
      ...(ora ? [{ key: "k", label: "Picked", width: "64px", num: true, value: r => r.k }, { key: "odds", label: "Odds ratio", width: "84px", num: true, value: r => r.odds, html: r => fmtNum(r.odds, 2) }]
        : [{ key: "score", label: "Score", width: "70px", num: true, value: r => r.score, html: r => fmtNum(r.score, 3) }]),
      { key: "p", label: "p", width: "74px", num: true, value: r => r.p, html: r => fmtP(r.p) },
      { key: "q", label: "q", width: "74px", num: true, value: r => r.q, html: r => fmtP(r.q) },
      { key: "genes", label: ora ? "Genes picked" : "Genes", width: "minmax(160px, 2fr)", value: r => r.members.length, html: r => `<span class="muted">${esc(r.members.slice(0, 12).join(", "))}${r.members.length > 12 ? "…" : ""}</span>` },
    ],
    height: 460, rowHeight: 32, sortKey: "p", sortDir: 1, rowClass: r => (r.q <= PATH.q ? "" : "out"),
    foot: (n, all) => `${fmtInt(n)} of ${fmtInt(all)} gene sets <span class="spacer"></span><a href="#" data-csv>CSV</a>`, csvName: "gene-sets",
    onClick: r => openGeneSet(r, E, res),
  }).setRows(rows);
  sec.querySelector("#pwtabsub").textContent = `${fmtInt(rows.length)} tested`;
  const filter = sec.querySelector("#pwfilter");
  filter.oninput = debounce(() => { const t = filter.value.trim().toLowerCase(); table.setRows(t ? rows.filter(r => r.set.name.toLowerCase().includes(t) || r.members.some(g => g.toLowerCase() === t)) : rows); }, 150);
}
/* a gene set's genes in the comparison: fold change, p, and a click to the protein */
function openGeneSet(r, E, res) {
  const dr = $("detail"), ds = res.ds, ora = PATH.method === "ora";
  const genes = (ora ? r.members : r.set.genes.filter(g => E.genes.has(g))).map(g => E.genes.get(g)).filter(Boolean);
  dr.innerHTML = `<div class="dhead"><h2>${esc(r.set.name)}</h2><span class="spacer"></span><button class="btn sm icon ghost" data-a="close">${ICONS.close}</button></div>
    <p class="dsub">${r.set.desc ? esc(r.set.desc) + " · " : ""}${ora ? `${r.k} of its ${r.K} tested genes picked, odds ratio ${fmtNum(r.odds, 2)}` : `${r.K} tested genes, score ${fmtNum(r.score, 3)}`} · p ${fmtP(r.p)} · q ${fmtP(r.q)}</p><div id="gsgenes"></div>`;
  dr.classList.add("on");
  dr.querySelector('[data-a="close"]').onclick = () => dr.classList.remove("on");
  new VTable(dr.querySelector("#gsgenes"), {
    columns: [
      { key: "gene", label: "Gene", width: "minmax(90px, 1fr)", value: g => g.gene, html: g => `<b>${esc(g.gene)}</b>` },
      { key: "prot", label: "Protein", width: "minmax(110px, 1.4fr)", value: g => ds.ids[g.row], html: g => `<span class="acc">${esc(ds.level === "gene" ? ds.ids[g.row] : accession(ds.protein[g.row]))}</span>` },
      { key: "fc", label: "log2 FC", width: "72px", num: true, value: g => g.fc, html: g => fmtNum(g.fc, 2) },
      { key: "p", label: "p", width: "72px", num: true, value: g => g.p, html: g => fmtP(g.p) },
      { key: "call", label: "", width: "56px", value: g => g.call, html: g => callPill(g.call) },
    ],
    height: Math.min(560, genes.length * 30 + 10), rowHeight: 30, sortKey: "fc", sortDir: -1, foot: n => `${fmtInt(n)} genes <span class="spacer"></span><a href="#" data-csv>CSV</a>`, csvName: r.set.name,
    onClick: g => openFeature(ds, g.row),
  }).setRows(genes);
}
