/* Derived quantities, made in the page and kept with its changes: peptides
   or sites summed (or their median taken) into proteins or genes, and
   peptides or sites relative to their protein (each sample's log2
   difference: a site's change apart from its protein's). */
function derivedDataset(def) {
  const src = dataset(def.source);
  if (!src) return null;
  const { m } = src;
  if (def.kind === "aggregate") {
    const keyOf = i => def.by === "gene" ? (geneOf(src.protein[i]) || accession(src.protein[i])) : src.protein[i];
    const groups = new Map();
    for (let i = 0; i < src.n; i++) { const k = keyOf(i); if (!k) continue; if (!groups.has(k)) groups.set(k, []); groups.get(k).push(i); }
    const ids = [...groups.keys()], n = ids.length, log2 = new Float32Array(n * m).fill(NaN), protein = [];
    const sum = def.method === "sum" && src.scale === "intensity";
    ids.forEach((k, r) => {
      const rows = groups.get(k);
      protein.push(src.protein[rows[0]]);
      for (let j = 0; j < m; j++) {
        if (sum) { let s = 0, c = 0; for (const i of rows) { const x = src.log2[i * m + j]; if (x === x) { s += 2 ** x; c++; } } if (c) log2[r * m + j] = Math.log2(s); }
        else { const v = []; for (const i of rows) { const x = src.log2[i * m + j]; if (x === x) v.push(x); } if (v.length) log2[r * m + j] = median(v); }
      }
    });
    const unit = def.by === "gene" ? "genes" : "proteins";
    return { id: def.id, label: `${src.label} → ${unit} (${sum ? "summed" : "median"})`, level: def.by === "gene" ? "gene" : "protein", scale: src.scale, quant: src.quant, source: src.source,
      samples: src.samples, sampleIndex: src.sampleIndex, ids, protein, n, m, log2, rowIndex: null, derived: def };
  }
  if (def.kind === "relative") {
    const prot = dataset(def.protein);
    if (!prot) return null;
    const row = new Map();
    for (let r = 0; r < prot.n; r++) { if (!row.has(prot.protein[r])) row.set(prot.protein[r], r); if (!row.has(prot.ids[r])) row.set(prot.ids[r], r); }
    const col = src.samples.map(s => prot.samples.indexOf(s));
    const keep = [];
    for (let i = 0; i < src.n; i++) if (row.has(src.protein[i])) keep.push(i);
    const n = keep.length, log2 = new Float32Array(n * m).fill(NaN);
    keep.forEach((i, r) => { const p = row.get(src.protein[i]); for (let j = 0; j < m; j++) { const a = src.log2[i * m + j], b = col[j] >= 0 ? prot.log2[p * prot.m + col[j]] : NaN; if (a === a && b === b) log2[r * m + j] = a - b; } });
    return { id: def.id, label: `${src.label} relative to their protein`, level: src.level, scale: "log2ratio", quant: src.quant, source: src.source,
      samples: src.samples, sampleIndex: src.sampleIndex, ids: keep.map(i => src.ids[i]), protein: keep.map(i => src.protein[i]), n, m, log2, rowIndex: null, derived: def };
  }
  return null;
}
/* the statistics are worked out again, the pages drawn again */
function derivedChanged() { S.version++; invalidate(); }
function addDerived(def) {
  const d = derivedDataset(def);
  if (!d) return null;
  S.datasets = S.datasets.filter(x => x.id !== d.id).concat([d]);
  return d;
}
/* the saved definitions, made again when the page opens */
function restoreDerived(list) {
  S.derived = [];
  for (const def of Array.isArray(list) ? list : []) if (addDerived(def)) S.derived.push(def);
}
function removeDerived(id) {
  S.derived = (S.derived || []).filter(d => d.id !== id);
  S.datasets = S.datasets.filter(d => d.id !== id);
  for (const c of S.comparisons) if (c.dataset === id) c.dataset = (proteinDataset() || S.datasets[0] || {}).id;
  if (S.active.dataset === id) S.active.dataset = (proteinDataset() || S.datasets[0] || {}).id;
}
/* the dialog: what to derive, from what; `done(dataset)` after */
function derivedDialog(done) {
  const finer = S.datasets.filter(d => (d.level === "peptide" || d.level === "site") && !d.derived);
  const proteins = S.datasets.filter(d => d.level === "protein" && !(d.derived && d.derived.kind === "relative"));
  const scrim = el("div", { class: "scrim" });
  const opt = list => list.map(d => `<option value="${d.id}">${esc(d.label)}</option>`).join("");
  const mine = (S.derived || []).map(d => { const x = dataset(d.id); return x ? `<div class="row" style="justify-content:space-between"><span>${esc(x.label)}</span><button class="btn sm ghost danger" data-rm="${d.id}">Remove</button></div>` : ""; }).join("");
  scrim.innerHTML = `<div class="dialog glass" role="dialog"><h2>Derived quantities</h2>
    <p>Made from the quantities in this page, kept with its changes, and offered wherever quantities are chosen.</p>
    ${finer.length ? `<div class="seg" id="dkind"><button data-k="aggregate" class="on">Sum into proteins or genes</button>${proteins.length ? `<button data-k="relative">Relative to their protein</button>` : ""}</div>
    <div class="grid g2" style="gap:10px;margin-top:12px">
      <label class="field"><span>From</span><select class="input" id="dsrc">${opt(finer)}</select></label>
      <label class="field dagg"><span>Into</span><select class="input" id="dby"><option value="protein">Proteins (lead protein)</option><option value="gene">Genes</option></select></label>
      <label class="field dagg"><span>How</span><select class="input" id="dmethod"><option value="sum">Sum of the intensities</option><option value="median">Median of the log2 values</option></select></label>
      <label class="field drel hidden"><span>Proteins from</span><select class="input" id="dprot">${opt(proteins)}</select></label>
    </div>
    <p class="note" id="dnote" style="margin-top:10px"></p>` : `<p>There are no peptide or site quantities in this page to derive from.</p>`}
    ${mine ? `<h3 style="font-size:12px;color:var(--muted);text-transform:uppercase;letter-spacing:.7px;margin-top:14px">Made so far</h3>${mine}` : ""}
    <div class="foot"><button class="btn" data-a="cancel">Close</button>${finer.length ? `<button class="btn primary" data-a="make">Make</button>` : ""}</div></div>`;
  document.body.appendChild(scrim);
  const close = () => scrim.remove();
  scrim.addEventListener("mousedown", ev => { if (ev.target === scrim) close(); });
  scrim.querySelector('[data-a="cancel"]').onclick = close;
  let kind = "aggregate";
  const note = () => { const n = scrim.querySelector("#dnote"); if (!n) return; n.textContent = kind === "aggregate" ? "Each sample's value of a protein (or gene): the sum of its rows' intensities, or the median of their log2 values (ratios: the median)." : "Each sample's log2 value minus its protein's in the same sample: a site's or peptide's change apart from its protein's amount (log2 ratios)."; };
  note();
  scrim.querySelectorAll("#dkind button").forEach(b => b.onclick = () => { kind = b.dataset.k; scrim.querySelectorAll("#dkind button").forEach(x => x.classList.toggle("on", x === b)); scrim.querySelectorAll(".dagg").forEach(e => e.classList.toggle("hidden", kind !== "aggregate")); scrim.querySelectorAll(".drel").forEach(e => e.classList.toggle("hidden", kind !== "relative")); note(); });
  scrim.querySelectorAll("[data-rm]").forEach(b => b.onclick = () => { removeDerived(b.dataset.rm); save(); derivedChanged(); close(); done && done(null); });
  const make = scrim.querySelector('[data-a="make"]');
  if (make) make.onclick = () => {
    const def = kind === "aggregate"
      ? { id: "derived-" + uid(), kind, source: scrim.querySelector("#dsrc").value, by: scrim.querySelector("#dby").value, method: scrim.querySelector("#dmethod").value }
      : { id: "derived-" + uid(), kind, source: scrim.querySelector("#dsrc").value, protein: scrim.querySelector("#dprot").value };
    const d = addDerived(def);
    if (!d) { toast("Those quantities are not in this page."); return; }
    S.derived = (S.derived || []).concat([def]);
    save(); derivedChanged(); close();
    toast(`${d.label}: ${fmtInt(d.n)} rows`);
    done && done(d);
  };
}
