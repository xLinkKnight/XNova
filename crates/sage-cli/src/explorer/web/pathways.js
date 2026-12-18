/* Pathway enrichment, offline: a comparison's genes against gene sets (GMT
   files: imported and kept in this browser, or the gene sets beside XNova
   when it serves the page).
   - Over-representation: the up, down or changed genes among the tested
     ones, each set's hypergeometric p (one-sided), Benjamini-Hochberg q and
     odds ratio; the tested genes are the background.
   - Ranked: the 1D annotation enrichment of Cox & Mann (BMC Bioinformatics
     2012): the tested genes ranked by fold change, each set's members against
     the others by Mann-Whitney U (two-sided, normal approximation), and the
     score s = 2 (mean rank in - mean rank out) / n, from -1 to 1.
   Gene Ontology sets keep their aspect (biological process, molecular
   function, cellular component) and each aspect is tested on its own: its
   background is the tested genes annotated in it, its q-values its own.
   GO comes from GO's own files, read by XNova: the ontology and an
   organism's annotations (GAF), shipped for 25 organisms in genesets/go; or
   from GMT files that say the aspect (MSigDB's GOBP_/GOMF_/GOCC_ names;
   Enrichr, g:Profiler and MSigDB file names). With GO's files, only the
   proteins of the file's organism are tested (by their UniProt species code
   or OS= name), found by accession, else by gene name. */

const PATH = { collection: "", method: "ora", direction: "up", min: 5, max: 500, q: 0.05, comparison: null, aspect: "all" };
const GENESETS = { list: null, sets: new Map(), about: new Map() };
const ASPECTS = { BP: "Biological process", MF: "Molecular function", CC: "Cellular component", other: "Other sets" };
const ASPECT_ORDER = ["BP", "MF", "CC", "other"];

/* a GMT file's aspect when its name says it (Enrichr's GO_Biological_Process_2023,
   MSigDB's c5.go.bp..., g:Profiler's hsapiens.GO:BP...) */
function aspectOfFile(file) {
  const f = String(file).toLowerCase();
  if (/biological.?process|(^|[^a-z])go[:._-]?bp([^a-z]|$)/.test(f)) return "BP";
  if (/molecular.?function|(^|[^a-z])go[:._-]?mf([^a-z]|$)/.test(f)) return "MF";
  if (/cellular.?component|(^|[^a-z])go[:._-]?cc([^a-z]|$)/.test(f)) return "CC";
  return null;
}
/* each set's aspect: its name's MSigDB prefix, else its file's; its GO id if it names one */
function tagAspects(sets, file) {
  const whole = aspectOfFile(file);
  for (const s of sets) {
    const m = /^GO(BP|MF|CC)_/i.exec(s.name);
    s.aspect = m ? m[1].toUpperCase() : whole;
    const id = /\b(GO:\d{7})\b/.exec(s.name + " " + (s.desc || ""));
    if (id) s.id = id[1];
  }
  return sets;
}
/* every gene the page's quantities name, and every protein with its gene,
   for asking XNova only for those (with a GO file's organism: only its proteins) */
function pageGenes(keep) {
  const genes = new Set(), proteins = new Map();
  for (const ds of S.datasets) {
    if (ds.level !== "protein" && ds.level !== "gene") continue;
    for (let i = 0; i < ds.n; i++) {
      if (ds.level === "gene") { if (ds.ids[i]) genes.add(String(ds.ids[i]).toUpperCase()); continue; }
      const id = ds.protein[i];
      if (keep && !keep(id)) continue;
      const g = String(geneOf(id) || "").toUpperCase();
      if (!g) continue;
      genes.add(g);
      const acc = accession(id);
      if (acc && acc !== id) proteins.set(acc, g);
    }
  }
  return { genes: [...genes], proteins: [...proteins] };
}
/* the page's proteins: of its protein-level quantities, else every protein it
   names (a crosslink search's) */
function pageProteins() {
  const out = new Set();
  for (const ds of S.datasets) if (ds.level === "protein") for (let i = 0; i < ds.n; i++) out.add(ds.protein[i]);
  return out.size ? [...out] : Object.keys(S.proteinInfo || {});
}
/* a protein's UniProt species code: its entry name's (G3P_HUMAN: HUMAN) */
function speciesCode(id) { const m = /_([A-Z0-9]{2,5})$/.exec(entryName(id)); return m && entryName(id) !== id ? m[1] : ""; }
/* a GO file's organism and the page's proteins: those of it (by species code
   or OS= name), and those of no organism the page can tell (kept too) */
function organismOfSets(item) {
  if (!item || !item.go || !(item.code || item.organism)) return null;
  const name = String(item.organism || "").toLowerCase();
  const of = id => {
    if (item.code && speciesCode(id) === item.code) return true;
    const os = organismOf(id).toLowerCase();
    return !!name && (os === name || os.startsWith(name + " "));
  };
  const unknown = id => !speciesCode(id) && !organismOf(id);
  let n = 0, other = 0, none = 0;
  for (const id of pageProteins()) { if (of(id)) n++; else if (unknown(id)) none++; else other++; }
  const label = item.common ? `${item.common}${item.organism && item.organism !== item.common ? ` (${item.organism})` : ""}` : item.organism || item.code;
  // no protein of it: every protein, by gene name
  return { label, n, other, none, of, unknown, keep: n ? (id => of(id) || unknown(id)) : null };
}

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
  if (XN) {
    try {
      const r = await xnApi("genesets");
      for (const s of r.sets) list.push({ id: "xnova:" + s.name, name: s.name, source: "xnova", bytes: s.bytes, go: s.kind === "go", code: s.code || "", organism: s.organism || "", common: s.common || "", taxon: s.taxon || "" });
      GENESETS.folder = r.folder;
    } catch (e) { /* an older XNova */ }
  }
  GENESETS.list = list;
  return list;
}
/* a collection as the list names it */
function setsLabel(s) {
  if (s.go && (s.common || s.organism)) return `GO · ${s.common || s.organism}${s.common && s.organism && s.organism !== s.common ? ` (${s.organism})` : ""}`;
  return s.name;
}
/* the GO file of the organism most of the page's proteins are of; human's
   when they name none (the organism most searched) */
function likelySets(list) {
  let best = null, most = 0;
  for (const item of list) {
    const o = organismOfSets(item);
    if (o && o.n > most) { most = o.n; best = item; }
  }
  return best || list.find(s => s.go && s.code === "HUMAN") || null;
}
/* which GO: the release that carries the files (to cite) and the ontology's
   own version (its data-version, releases/2026-07-26); GO's own files name
   no release date, XNova's copy names it */
function goVersion(r) {
  const ont = r.ontology ? String(r.ontology).replace(/^.*releases\//, "").replace(/\/.*$/, "") : "";
  if (r.release) return `GO release ${r.release} (ontology ${ont || "version not stated"})`;
  return ont ? `GO ontology ${ont} (the files name no release date)` : "GO (no version stated)";
}
async function genesetsOf(id) {
  if (GENESETS.sets.has(id)) return GENESETS.sets.get(id);
  const [source, name] = [id.slice(0, id.indexOf(":")), id.slice(id.indexOf(":") + 1)];
  const item = (GENESETS.list || []).find(s => s.id === id);
  if (item && item.go) {
    // GO's own files, read by XNova: the terms holding any of this page's
    // genes (of the file's organism), named as the page names them
    const org = organismOfSets(item), ask = pageGenes(org && org.keep);
    const r = await xnApi("genesets/" + encodeURIComponent(name), ask);
    const sets = r.sets.map(s => ({ name: s.name, desc: s.id, id: s.id, aspect: s.aspect, genes: s.genes }));
    const how = !r.matched ? "" : r.matched_by_accession >= r.matched ? " (all by their protein's accession)" : !r.matched_by_accession ? " (all by gene name)" : ` (${fmtInt(r.matched_by_accession)} by their protein's accession, the others by gene name)`;
    const found = r.matched != null ? ` It annotates ${fmtInt(r.matched)} of the ${fmtInt(ask.genes.length)} genes asked for${how}.` : "";
    GENESETS.about.set(id, `${goVersion(r)}; ${name}${r.date ? `, made ${r.date.slice(0, 10)}` : ""}: ${fmtInt(r.annotations)} annotations of ${fmtInt(r.genes)} genes, climbed up is_a and part_of.${found}`);
    GENESETS.sets.set(id, sets);
    return sets;
  }
  let text;
  if (source === "browser") text = await idbDo("readonly", st => st.get(name));
  else { const r = await fetch("/api/genesets/" + encodeURIComponent(name), { headers: { "X-XNova-Token": XN.token } }); if (!r.ok) throw new Error(`${name}: XNova answered ${r.status}`); text = await r.text(); }
  if (!text) throw new Error(`${name}: not found`);
  const sets = tagAspects(parseGmt(text), name);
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
/* a comparison's genes: each gene's row with the lowest p (its fold change,
   p and call); with keep, only those proteins */
function comparisonGenes(res, keep) {
  const ds = res.ds, genes = new Map();
  for (let i = 0; i < ds.n; i++) {
    if (!isNum(res.p[i]) || !isNum(res.fc[i])) continue;
    if (keep && ds.level === "protein" && !keep(ds.protein[i])) continue;
    const g = (ds.level === "gene" ? ds.ids[i] : geneOf(ds.protein[i]) || "").toUpperCase();
    if (!g) continue;
    const old = genes.get(g);
    if (!old || res.p[i] < res.p[old.row]) genes.set(g, { gene: g, row: i, fc: res.fc[i], p: res.p[i], call: res.call[i] });
  }
  return genes;
}
/* the test in each aspect apart (sets without one together): its own
   background and q-values */
function enrichment(res, sets, opts, keep) {
  const genes = comparisonGenes(res, keep);
  const groups = new Map();
  for (const s of sets) { const a = s.aspect || "other"; if (!groups.has(a)) groups.set(a, []); groups.get(a).push(s); }
  const aspects = ASPECT_ORDER.filter(a => groups.has(a));
  const by = {};
  let rows = [];
  for (const a of aspects) {
    const E = enrichOne(genes, groups.get(a), opts);
    for (const r of E.rows) r.aspect = a;
    by[a] = E;
    rows = rows.concat(E.rows);
  }
  rows.sort((x, y) => x.p - y.p || (y.k - x.k));
  const shown = Object.values(by);
  return { rows, genes, by, aspects: aspects.length > 1 || aspects[0] !== "other" ? aspects : [], N: shown.reduce((m, E) => Math.max(m, E.N), 0), picked: shown.reduce((m, E) => Math.max(m, E.picked || 0), 0), sets: shown.reduce((n, E) => n + E.sets, 0) };
}
function enrichOne(genes, sets, opts) {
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
  return { rows: out, N, picked: out.n, sets: sets.length };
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
        <div class="field hidden" id="pwaspf"><span>GO aspect</span><div class="seg" id="pwasp"></div></div>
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
    // first: GO of the organism most proteins are of
    if (!list.some(s => s.id === PATH.collection)) PATH.collection = (likelySets(list) || list[0] || {}).id || "";
    const group = (label, items) => items.length ? `<optgroup label="${esc(label)}">${items.map(s => `<option value="${esc(s.id)}"${s.id === PATH.collection ? " selected" : ""} title="${esc(s.name)}">${esc(setsLabel(s))}</option>`).join("")}</optgroup>` : "";
    sel.innerHTML = list.length ? group("Gene Ontology (XNova)", list.filter(s => s.go)) + group("Gene sets beside XNova", list.filter(s => s.source === "xnova" && !s.go)) + group("Imported into this browser", list.filter(s => s.source === "browser"))
      : `<option value="">None yet: import a GMT file</option>`;
    sel.onchange = e => { PATH.collection = e.target.value; RENDER.pathways(sec); };
    const del = sec.querySelector("#pwdel");
    del.classList.toggle("hidden", !PATH.collection.startsWith("browser:"));
    del.onclick = async () => { const name = PATH.collection.slice(8); await idbDo("readwrite", st => st.delete(name)); GENESETS.sets.delete(PATH.collection); GENESETS.list = null; PATH.collection = ""; toast(`${name} removed from this browser`); RENDER.pathways(sec); };
    const c = S.comparisons.find(x => x.id === PATH.comparison);
    if (!c) { note.textContent = "Make a comparison first (Comparisons page)."; return; }
    if (!PATH.collection) {
      note.innerHTML = `No gene sets yet. ${XN ? `XNova's release brings the Gene Ontology for 25 organisms in its <code>genesets/go</code> folder${GENESETS.folder ? ` (here: ${esc(GENESETS.folder)})` : ""}, which this XNova does not have: put GO's <code>go-basic.obo</code> and your organism's annotation file (a GAF from the <a href="https://current.geneontology.org/products/pages/downloads.html" target="_blank" rel="noopener">GO Consortium</a>) there, or GMT files. ` : `Opened from XNova, this page offers the Gene Ontology of 25 organisms. `}Or import a GMT file of gene symbols for your organism: for instance an <a href="https://maayanlab.cloud/Enrichr/#libraries" target="_blank" rel="noopener">Enrichr library</a> (GO Biological Process, Reactome, WikiPathways), <a href="https://www.gsea-msigdb.org/gsea/msigdb" target="_blank" rel="noopener">MSigDB</a> (mind its licence) or a file of your own. It is kept in this browser and used offline. GO sets keep their aspect (BP, MF, CC) when the names or the file name say it.`;
      return;
    }
    note.innerHTML = `<span class="spin"></span> Reading the gene sets…`;
    let sets;
    try { sets = await genesetsOf(PATH.collection); } catch (e) { note.textContent = e.message; return; }
    const res = compareResult(c), t0 = performance.now();
    // GO of an organism: its proteins only (the others are of other organisms)
    const item = list.find(s => s.id === PATH.collection), org = organismOfSets(item);
    const E = enrichment(res, sets, PATH, org && org.keep);
    const unit = res.ds.level === "gene" ? "genes" : "genes of the proteins";
    const ora = PATH.method === "ora", dir = PATH.direction === "both" ? "changed" : PATH.direction;
    // GO's aspects: each tested on its own; one shown, or all
    const aspf = sec.querySelector("#pwaspf");
    aspf.classList.toggle("hidden", !E.aspects.length);
    if (!E.aspects.includes(PATH.aspect)) PATH.aspect = "all";
    if (E.aspects.length) {
      const at = a => E.by[a].rows.filter(r => r.q <= PATH.q).length;
      sec.querySelector("#pwasp").innerHTML = [["all", "All", `Every aspect, each tested on its own`]].concat(E.aspects.map(a => [a, a === "other" ? "Other" : a, ASPECTS[a]]))
        .map(([a, label, title]) => `<button data-a="${a}" title="${esc(title)}: ${a === "all" ? E.aspects.reduce((n, x) => n + at(x), 0) : at(a)} at q ≤ ${PATH.q}"${PATH.aspect === a ? ` class="on"` : ""}>${label} <span class="n">${a === "all" ? E.aspects.reduce((n, x) => n + at(x), 0) : at(a)}</span></button>`).join("");
      sec.querySelectorAll("#pwasp button").forEach(b => b.onclick = () => { PATH.aspect = b.dataset.a; RENDER.pathways(sec); });
    }
    const rows = PATH.aspect === "all" ? E.rows : E.rows.filter(r => r.aspect === PATH.aspect);
    const found = rows.filter(r => r.q <= PATH.q).length;
    const how = ora ? `${dir} in ${comparisonName(c)} (its cut-offs)` : `ranked by log2 fold change in ${comparisonName(c)}`;
    if (E.aspects.length) {
      note.textContent = `${fmtInt(E.sets)} gene sets; each aspect tested on its own, against its tested ${unit} that it annotates: ` +
        E.aspects.map(a => `${ASPECTS[a].toLowerCase()} ${fmtInt(E.by[a].rows.length)} sets of ${PATH.min}-${PATH.max} among ${fmtInt(E.by[a].N)}${ora ? `, ${fmtInt(E.by[a].picked)} ${dir}` : ""}`).join("; ") +
        `. Genes ${how}. ${(performance.now() - t0).toFixed(0)} ms.` + (GENESETS.about.has(PATH.collection) ? ` ${GENESETS.about.get(PATH.collection).replace(/\.?$/, ".")}` : "");
    } else {
      note.textContent = `${fmtInt(E.sets)} gene sets, ${fmtInt(E.rows.length)} with ${PATH.min}-${PATH.max} of the ${fmtInt(E.N)} tested ${unit} that the sets name (the background)` +
        (ora ? `; ${fmtInt(E.picked)} of them ${how}.` : `; ${how}.`) + ` ${(performance.now() - t0).toFixed(0)} ms.`;
    }
    if (org && !org.n && org.other) note.textContent = `None of this page's proteins is of ${org.label}, by the UniProt species code of its entry name or its OS= name: its genes are matched by gene name alone. Pick the GO file of your organism. ` + note.textContent;
    else if (org && !org.n) note.textContent = `This page's proteins name no organism (no UniProt species code or OS= name): ${org.label}'s GO is matched to them by accession and gene name. Pick your organism's if it is another. ` + note.textContent;
    else if (org && org.keep && res.ds.level === "protein") {
      // the comparison's proteins: those tested, and those of other organisms
      const ids = [...new Set(res.ds.protein)], kept = ids.filter(org.keep).length;
      if (kept < ids.length) note.textContent = `${org.label} proteins only: ${fmtInt(kept)} of the comparison's ${fmtInt(ids.length)} proteins (${fmtInt(ids.length - kept)} of other organisms left out). ` + note.textContent;
    }
    sec.querySelector("#pwsub").textContent = `${fmtInt(found)} at q ≤ ${PATH.q}${E.aspects.length ? " (q within each aspect)" : ""}`;
    drawPathways(sec, E, res, rows);
  };
  draw();
};
function drawPathways(sec, E, res, rows) {
  const ora = PATH.method === "ora", byAspect = E.aspects.length > 1 && PATH.aspect === "all";
  // the lowest p: 25, or 8 of each aspect (in their order)
  const top = byAspect ? E.aspects.flatMap(a => rows.filter(r => r.aspect === a && r.p < 1).slice(0, 8)) : rows.slice(0, 25).filter(r => r.p < 1);
  const label = r => (byAspect ? (r.aspect === "other" ? "· " : r.aspect + " · ") : "") + r.set.name;
  const xOf = r => ora ? Math.log2(r.odds) : r.score;
  const qColor = r => r.q <= PATH.q ? cssVar("--accent") : cssVar("--faint");
  const dot = sec.querySelector("#pwdot");
  if (!top.length) dot.innerHTML = `<div class="empty">No gene set reaches the genes picked.</div>`;
  else figure(dot, "pathways-dots", st => ({
    title: ora ? "Over-represented gene sets" : "Gene sets up or down the ranking",
    size: (avail, s2) => ({ width: avail, height: s2.height || Math.max(260, top.length * 24 + 70) }),
    x: { type: "linear", domain: extent(top.map(xOf).concat([0]), 0.12), label: ora ? "log2 odds ratio" : "score s (-1 to 1)" },
    y: { type: "band", domain: top.map((r, k) => k), labels: k => label(top[k]), labelChars: 44, padding: 0.3 },
    layers: [{ type: "points", data: top, x: xOf, y: r => top.indexOf(r), fill: qColor, r: r => 0.8 + 1.6 * Math.sqrt(r.k / Math.max(...top.map(t => t.k))),
      tip: r => `<b>${esc(r.set.name)}</b>${r.aspect && r.aspect !== "other" ? `<br><span class="m">${ASPECTS[r.aspect]}${r.set.id ? " · " + esc(r.set.id) : ""}</span>` : r.set.desc ? `<br><span class="m">${esc(r.set.desc)}</span>` : ""}<br>${ora ? `${r.k} of ${r.K} genes picked · odds ratio ${fmtNum(r.odds, 2)}` : `${r.K} genes · score ${fmtNum(r.score, 3)}`}<br>p ${fmtP(r.p)} · q ${fmtP(r.q)}`,
      click: r => openGeneSet(r, E, res) }],
    csv: () => top.map(r => ({ gene_set: r.set.name, aspect: r.aspect || "", go_id: r.set.id || "", size: r.K, overlap: r.k, odds_ratio: r.odds, score: r.score, p: r.p, q: r.q, genes: r.members.join(";") })),
  }), { pointSize: 6 });
  sec.querySelector("#pwdotsub").textContent = `the ${byAspect ? "8 of each aspect with the" : top.length} lowest p; size: ${ora ? "genes picked" : "genes"}; accent: q ≤ ${PATH.q}`;
  const table = new VTable(sec.querySelector("#pwtable"), {
    columns: [
      { key: "name", label: "Gene set", width: "minmax(220px, 3fr)", value: r => r.set.name, csv: r => r.set.name, html: r => `<span title="${esc(r.set.desc || r.set.name)}">${esc(r.set.name)}</span>${r.set.id && r.set.id !== r.set.name ? ` <span class="faint">${esc(r.set.id)}</span>` : ""}` },
      ...(E.aspects.length ? [{ key: "aspect", label: "Aspect", width: "70px", value: r => ASPECT_ORDER.indexOf(r.aspect), csv: r => r.aspect, title: "The GO aspect: BP biological process, MF molecular function, CC cellular component", html: r => `<span class="aspect a-${r.aspect}" title="${esc(ASPECTS[r.aspect])}">${r.aspect === "other" ? "–" : r.aspect}</span>` }] : []),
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
  detailOpened(() => openGeneSet(r, E, res));
  const dr = $("detail"), ds = res.ds, ora = PATH.method === "ora";
  const genes = (ora ? r.members : r.set.genes.filter(g => E.genes.has(g))).map(g => E.genes.get(g)).filter(Boolean);
  dr.innerHTML = `<div class="dhead"><h2>${esc(r.set.name)}</h2><span class="spacer"></span><button class="btn sm icon ghost" data-a="close">${ICONS.close}</button></div>
    <p class="dsub">${r.aspect && r.aspect !== "other" ? ASPECTS[r.aspect] + " · " : ""}${r.set.id ? `<a href="https://www.ebi.ac.uk/QuickGO/term/${esc(r.set.id)}" target="_blank" rel="noopener" title="The term at QuickGO">${esc(r.set.id)}</a> · ` : r.set.desc ? esc(r.set.desc) + " · " : ""}${ora ? `${r.k} of its ${r.K} tested genes picked, odds ratio ${fmtNum(r.odds, 2)}` : `${r.K} tested genes, score ${fmtNum(r.score, 3)}`} · p ${fmtP(r.p)} · q ${fmtP(r.q)}</p><div id="gsgenes"></div>`;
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
