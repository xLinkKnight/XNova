/* The design editor: which samples count, and their conditions, replicates
   and batches. Changes are kept in this browser, change every statistic
   at once, and export as a design.tsv for XNova's Design tab. */

let designTable = null, designSel = new Set(), designFilter = "";

function renderDesign(host) {
  const isTmt = S.samples.some(s => s.channel), edits = designEdits(), counts = conditionCounts();
  const singletons = S.design.conditions.length === S.design.samples.length && S.design.samples.length > 1;
  host.innerHTML = `
    <div class="head"><h2>Design</h2><span class="sub">${fmtInt(S.design.samples.length)} samples, ${fmtInt(S.design.samples.filter(s => s.include).length)} used, ${S.design.conditions.length} conditions</span>
      <div class="right">
        <button class="btn sm" data-a="names" title="Conditions from a part of each sample's or file's name">Assign from names</button>
        <button class="btn sm" data-a="import" title="A table with a sample or file column and a condition column (TSV or CSV)">Import a sample sheet</button>
        <button class="btn sm" data-a="export" title="This design as XNova's design.tsv: load it on the Design tab to search or quantify with it">Export design.tsv</button>
        <button class="btn sm" data-a="reset"${edits.any ? "" : " disabled"} title="Back to the design the search used">Reset</button>
      </div></div>
    ${edits.any ? `<div class="banner" style="margin-bottom:12px"><b>Edited here.</b> ${[edits.moved ? `${edits.moved} sample${edits.moved > 1 ? "s" : ""} in another condition` : "", edits.left ? `${edits.left} left out` : "", edits.other ? `${edits.other} with new replicates or batches` : ""].filter(Boolean).join(", ")}. Every statistic and figure uses this design; the quantities are the search's. To quantify without the samples left out, search again with the exported design.tsv.</div>` : ""}
    ${singletons ? `<div class="banner info" style="margin-bottom:12px">Each sample is its own condition, so there is nothing to compare yet. Group them: pick conditions in the table, use <b>Assign from names</b>, or import a sample sheet.</div>` : ""}
    <div class="condchips" id="condchips"></div>
    <div class="row" style="margin:12px 0 10px">
      <input class="input" id="dfilter" placeholder="Filter samples: text, or /regex/" value="${esc(designFilter)}" style="width:260px">
      <button class="btn sm" data-a="selshown">Select the samples shown</button>
      <span class="muted" style="font-size:12px">Click a row to select it; Shift-click for a range.</span>
    </div>
    <div id="bulk"></div>
    <div id="dtable"></div>`;
  // conditions
  const chips = host.querySelector("#condchips");
  chips.innerHTML = S.design.conditions.map((c, i) => `<span class="cond" draggable="true" data-i="${i}" title="Drag to reorder; click the name to rename it (a name in use merges the two)">
      <span class="grip">⋮⋮</span><input type="color" value="${toHex(c.color)}" data-color="${i}" title="Colour in every figure">
      <span class="name" contenteditable="true" spellcheck="false" data-name="${i}">${esc(c.name)}</span>
      <span class="n">${fmtInt(counts[c.name] || 0)}</span>${(counts[c.name] || 0) === 0 && !S.design.samples.some(s => s.condition === c.name) ? `<button data-del="${i}" title="Delete">×</button>` : ""}</span>`).join("") +
    `<button class="btn sm" data-a="newcond">${ICONS.plus} Condition</button>`;
  chips.querySelectorAll("[data-color]").forEach(inp => inp.addEventListener("input", debounce(() => { S.design.conditions[+inp.dataset.color].color = inp.value; designChanged("colour"); }, 150)));
  chips.querySelectorAll("[data-name]").forEach(span => {
    const commit = () => {
      const i = +span.dataset.name, old = S.design.conditions[i].name, name = span.textContent.trim();
      if (!name || name === old) { span.textContent = old; return; }
      renameCondition(old, name);
    };
    span.addEventListener("keydown", ev => { if (ev.key === "Enter") { ev.preventDefault(); span.blur(); } if (ev.key === "Escape") { span.textContent = S.design.conditions[+span.dataset.name].name; span.blur(); } });
    span.addEventListener("blur", commit);
  });
  chips.querySelectorAll("[data-del]").forEach(b => b.onclick = () => { S.design.conditions.splice(+b.dataset.del, 1); designChanged("conditions"); });
  let dragFrom = -1;
  chips.querySelectorAll(".cond").forEach(c => {
    c.addEventListener("dragstart", ev => { dragFrom = +c.dataset.i; c.classList.add("drag"); ev.dataTransfer.effectAllowed = "move"; });
    c.addEventListener("dragend", () => c.classList.remove("drag"));
    c.addEventListener("dragover", ev => { ev.preventDefault(); c.classList.add("over"); });
    c.addEventListener("dragleave", () => c.classList.remove("over"));
    c.addEventListener("drop", ev => {
      ev.preventDefault(); c.classList.remove("over");
      const to = +c.dataset.i;
      if (dragFrom < 0 || dragFrom === to) return;
      const [moved] = S.design.conditions.splice(dragFrom, 1);
      S.design.conditions.splice(to, 0, moved);
      designChanged("order");
    });
  });
  host.querySelector('[data-a="newcond"]').onclick = () => askText("New condition", "Its name:", "", name => {
    if (!name) return;
    if (condition(name)) return toast("That condition is there already.");
    S.design.conditions.push({ name, color: paletteColor(S.design.conditions.length) });
    designChanged("conditions");
  });
  host.querySelector('[data-a="names"]').onclick = () => assignFromNames();
  host.querySelector('[data-a="import"]').onclick = () => importSheet();
  host.querySelector('[data-a="export"]').onclick = () => exportDesign();
  host.querySelector('[data-a="reset"]').onclick = () => {
    S.design = applySaved(S.base, null);
    designSel.clear();
    designChanged("reset");
    toast("Back to the search's design.");
  };
  host.querySelector('[data-a="selshown"]').onclick = () => { for (const r of designRows()) designSel.add(r.i); renderBulk(host); designTable.draw(true); };
  const filter = host.querySelector("#dfilter");
  filter.addEventListener("input", debounce(() => { designFilter = filter.value; designTable.setRows(designRows()); }, 150));

  // the samples
  const runInfo = i => S.samples[i].runs.map(r => S.runs[r]);
  const firstTime = i => { const t = runInfo(i).map(r => r.time).filter(isNum); return t.length ? Math.min(...t) : NaN; };
  const idCount = i => { const rs = runInfo(i); const key = rs.some(r => isNum(r.metrics.psms)) ? "psms" : "csms"; return rs.reduce((a, r) => a + (r.metrics[key] || 0), 0); };
  const options = name => S.design.conditions.map(c => `<option${c.name === name ? " selected" : ""}>${esc(c.name)}</option>`).join("") + `<option value="__new">New condition...</option>`;
  const cols = [
    { key: "sel", label: "", width: "34px", noCsv: true, html: r => `<input type="checkbox" data-f="sel"${designSel.has(r.i) ? " checked" : ""} title="Select">` },
    { key: "use", label: "Use", width: "58px", value: r => sampleOf(r.i).include ? 1 : 0, html: r => `<label class="switch" title="Use this sample in the statistics, or leave it out"><input type="checkbox" data-f="use"${sampleOf(r.i).include ? " checked" : ""}><i></i></label>` },
    { key: "name", label: "Sample", width: "minmax(160px, 1.6fr)", value: r => r.s.name, html: r => `<span title="${esc(r.s.name)}">${esc(r.s.name)}</span>` },
    { key: "condition", label: "Condition", width: "minmax(130px, 1fr)", value: r => sampleOf(r.i).condition, html: r => `<select class="input" data-f="condition" style="border-left:4px solid ${conditionColor(sampleOf(r.i).condition)}">${options(sampleOf(r.i).condition)}</select>` },
    { key: "bio_rep", label: "Replicate", width: "84px", value: r => sampleOf(r.i).bio_rep, html: r => `<input class="input" data-f="bio_rep" value="${esc(sampleOf(r.i).bio_rep)}">` },
    { key: "batch", label: "Batch", width: "90px", value: r => sampleOf(r.i).batch, html: r => `<input class="input" data-f="batch" value="${esc(sampleOf(r.i).batch)}">` },
    ...(isTmt ? [{ key: "plex", label: "Plex", width: "70px", value: r => r.s.plex }, { key: "channel", label: "Channel", width: "74px", value: r => r.s.channel }] : []),
    { key: "runs", label: S.samples.some(s => s.runs.length > 1) ? "Runs" : "Run", width: "minmax(160px, 1.4fr)", value: r => runInfo(r.i).map(x => x.file).join(", "), cls: "acc" },
    { key: "acquired", label: "Acquired", width: "150px", value: r => firstTime(r.i), html: r => esc(fmtDate(firstTime(r.i))), csv: r => fmtDate(firstTime(r.i)) },
    { key: "ids", label: S.data.experiment.search === "crosslink" ? "CSMs" : "PSMs", width: "84px", num: true, value: r => idCount(r.i), html: r => fmtInt(idCount(r.i)) },
    { key: "flag", label: "QC", width: "minmax(80px, .8fr)", value: r => (qcFlagsOfSample(r.i)[0] || {}).text || "", html: r => { const f = qcFlagsOfSample(r.i); return f.length ? `<span class="pill warn" title="${esc(f.map(x => x.text).join("; "))}">${esc(f[0].short)}${f.length > 1 ? ` +${f.length - 1}` : ""}</span>` : ""; } },
  ];
  let lastClick = -1;
  designTable = new VTable(host.querySelector("#dtable"), {
    columns: cols, height: Math.min(520, Math.max(160, S.design.samples.length * 36 + 10)), rowHeight: 36, csvName: "design",
    rowClass: r => (sampleOf(r.i).include ? "" : "out") + (designSel.has(r.i) ? " sel" : ""),
    foot: (n, total) => `${fmtInt(n)} of ${fmtInt(total)} samples${designSel.size ? `, ${fmtInt(designSel.size)} selected` : ""}<span class="spacer"></span><button class="btn sm ghost" data-csv>CSV</button>`,
    onClick: (r, ev) => {
      const view = designTable.view, at = view.indexOf(r);
      if (ev.shiftKey && lastClick >= 0) { const [a, b] = [Math.min(lastClick, at), Math.max(lastClick, at)]; for (let k = a; k <= b; k++) designSel.add(view[k].i); }
      else if (designSel.has(r.i)) designSel.delete(r.i); else designSel.add(r.i);
      lastClick = at;
      renderBulk(host); designTable.draw(true);
    },
    onInput: (r, t) => {
      const s = sampleOf(r.i), f = t.dataset.f;
      if (f === "sel") { if (t.checked) designSel.add(r.i); else designSel.delete(r.i); renderBulk(host); designTable.draw(true); return; }
      const targets = designSel.has(r.i) && designSel.size > 1 && (f === "use" || f === "condition") ? [...designSel] : [r.i];
      if (f === "use") { for (const i of targets) sampleOf(i).include = t.checked; designChanged("include"); return; }
      if (f === "condition") {
        if (t.value === "__new") { askText("New condition", `For ${targets.length > 1 ? targets.length + " samples" : s.name}:`, "", name => { if (name) setCondition(targets, name); else designTable.draw(true); }); return; }
        setCondition(targets, t.value); return;
      }
      if (f === "bio_rep" || f === "batch") { s[f] = t.value.trim(); designChanged(f); }
    },
  });
  designTable.setRows(designRows());
  renderBulk(host);
}
function designRows() {
  let test = () => true;
  const f = designFilter.trim();
  if (f) {
    const m = f.match(/^\/(.+)\/(i?)$/);
    try {
      const re = m ? new RegExp(m[1], m[2]) : null, low = f.toLowerCase();
      test = s => re ? re.test(s.name) || s.runs.some(r => re.test(S.runs[r].file)) || re.test(sampleOf(s.index).condition)
        : s.name.toLowerCase().includes(low) || sampleOf(s.index).condition.toLowerCase().includes(low) || s.runs.some(r => S.runs[r].file.toLowerCase().includes(low));
    } catch (e) { test = () => true; }
  }
  return S.samples.filter(test).map(s => ({ i: s.index, s }));
}
function renderBulk(host) {
  const box = host.querySelector("#bulk");
  if (!designSel.size) { box.innerHTML = ""; return; }
  box.innerHTML = `<div class="bulk"><b>${fmtInt(designSel.size)} selected</b>
    <select class="input sm" id="bulkcond"><option value="">Condition...</option>${S.design.conditions.map(c => `<option>${esc(c.name)}</option>`).join("")}<option value="__new">New condition...</option></select>
    <button class="btn sm" data-b="use">Use</button><button class="btn sm" data-b="out">Leave out</button>
    <button class="btn sm" data-b="rep" title="Number them 1, 2, 3 ... within each condition">Number replicates</button>
    <span class="spacer"></span><button class="btn sm ghost" data-b="clear">Clear the selection</button></div>`;
  const ids = () => [...designSel];
  box.querySelector("#bulkcond").onchange = ev => {
    const v = ev.target.value;
    if (!v) return;
    if (v === "__new") askText("New condition", `For ${designSel.size} samples:`, "", name => { if (name) setCondition(ids(), name); });
    else setCondition(ids(), v);
  };
  box.querySelector('[data-b="use"]').onclick = () => { for (const i of ids()) sampleOf(i).include = true; designChanged("include"); };
  box.querySelector('[data-b="out"]').onclick = () => { for (const i of ids()) sampleOf(i).include = false; designChanged("include"); };
  box.querySelector('[data-b="rep"]').onclick = () => {
    const per = {};
    for (const i of ids().sort((a, b) => a - b)) { const c = sampleOf(i).condition; per[c] = (per[c] || 0) + 1; sampleOf(i).bio_rep = String(per[c]); }
    designChanged("bio_rep");
  };
  box.querySelector('[data-b="clear"]').onclick = () => { designSel.clear(); renderBulk(host); designTable.draw(true); };
}
function setCondition(indices, name) {
  const before = new Set(S.design.samples.map(s => s.condition));
  if (!condition(name)) S.design.conditions.push({ name, color: paletteColor(S.design.conditions.length) });
  for (const i of indices) sampleOf(i).condition = name;
  pruneConditions(before);
  designChanged("condition");
}
/* conditions emptied by a change are dropped; new, empty ones stay until deleted */
function pruneConditions(before) {
  const used = new Set(S.design.samples.map(s => s.condition));
  S.design.conditions = S.design.conditions.filter(c => used.has(c.name) || (before && !before.has(c.name)));
}
function renameCondition(old, name) {
  const existing = condition(name);
  for (const s of S.design.samples) if (s.condition === old) s.condition = name;
  if (existing) S.design.conditions = S.design.conditions.filter(c => c.name !== old);
  else condition(old).name = name;
  for (const c of S.comparisons) { c.num = c.num.map(n => n === old ? name : n); c.den = c.den.map(n => n === old ? name : n); }
  designChanged("rename");
  toast(existing ? `Merged into ${name}.` : `Renamed to ${name}.`);
}

/* ---------- small dialogs ---------- */
function dialog(html, wire) {
  const scrim = el("div", { class: "scrim" });
  scrim.innerHTML = `<div class="dialog glass" role="dialog">${html}</div>`;
  document.body.appendChild(scrim);
  const close = () => scrim.remove();
  scrim.addEventListener("mousedown", ev => { if (ev.target === scrim) close(); });
  scrim.addEventListener("keydown", ev => { if (ev.key === "Escape") close(); });
  wire(scrim.querySelector(".dialog"), close);
  const first = scrim.querySelector("input, select, textarea, button");
  if (first) first.focus();
  return close;
}
function askText(title, label, value, done) {
  dialog(`<h2>${esc(title)}</h2><label class="field"><span>${esc(label)}</span><input class="input" id="ask" value="${esc(value)}"></label>
    <div class="foot"><button class="btn" data-a="cancel">Cancel</button><button class="btn primary" data-a="ok">OK</button></div>`, (d, close) => {
    const inp = d.querySelector("#ask");
    const ok = () => { close(); done(inp.value.trim()); };
    d.querySelector('[data-a="ok"]').onclick = ok;
    d.querySelector('[data-a="cancel"]').onclick = () => { close(); done(""); };
    inp.addEventListener("keydown", ev => { if (ev.key === "Enter") ok(); });
  });
}

/* conditions from the names: a part of each name, or a pattern's first group */
function assignFromNames() {
  const sel = [...designSel];
  dialog(`<h2>Conditions from the names</h2>
    <p>Take each sample's condition from its name (or its file's name): a part between separators, or the first group of a regular expression. The preview shows what each sample would get.</p>
    <div class="row" style="margin-bottom:10px">
      <div class="seg" id="mode"><button data-m="part" class="on">Part of the name</button><button data-m="regex">Pattern</button></div>
      <div class="seg" id="src"><button data-s="sample" class="on">Sample name</button><button data-s="file">File name</button></div>
    </div>
    <div class="row" id="partrow"><label class="field"><span>Separator</span><select class="input" id="sep"><option value="_">_ (underscore)</option><option value="-">- (dash)</option><option value=".">. (dot)</option><option value=" ">space</option></select></label>
      <label class="field"><span>Part</span><input class="input" id="part" type="number" min="1" value="1" style="width:80px"></label>
      <label class="field"><span>Parts</span><input class="input" id="nparts" type="number" min="1" value="1" style="width:80px" title="How many parts, joined"></label>
      <label class="check" style="margin-top:18px"><input type="checkbox" id="fromend"> counted from the end</label></div>
    <div class="row hidden" id="rerow"><label class="field" style="flex:1"><span>Regular expression; the first (group) is the condition</span><input class="input" id="re" placeholder="e.g. _(ctrl|treated)_  or  ^([A-Z]+)_\\d+$"></label></div>
    <div class="row" style="margin:10px 0"><label class="check"><input type="checkbox" id="onlysel"${sel.length ? " checked" : " disabled"}> Only the ${sel.length} selected samples</label></div>
    <div id="summary" class="chips" style="margin-bottom:8px"></div>
    <div class="preview" id="pv"></div>
    <div class="foot"><button class="btn" data-a="cancel">Cancel</button><button class="btn primary" data-a="ok">Assign</button></div>`, (d, close) => {
    let mode = "part", src = "sample";
    const nameOf = i => src === "sample" ? S.samples[i].name : (S.runs[S.samples[i].runs[0]] || { file: S.samples[i].name }).file.replace(/\.(raw|mzml|mzml\.gz|d|mgf)$/i, "");
    const targets = () => d.querySelector("#onlysel").checked ? sel : S.samples.map(s => s.index);
    const compute = () => {
      const out = new Map();
      if (mode === "part") {
        const sep = d.querySelector("#sep").value, part = Math.max(1, +d.querySelector("#part").value || 1), n = Math.max(1, +d.querySelector("#nparts").value || 1), end = d.querySelector("#fromend").checked;
        for (const i of targets()) {
          const parts = nameOf(i).split(sep);
          const start = end ? parts.length - part - n + 1 : part - 1;
          const got = start >= 0 && start < parts.length ? parts.slice(start, start + n).join(sep) : "";
          out.set(i, got);
        }
      } else {
        let re = null;
        try { re = new RegExp(d.querySelector("#re").value); } catch (e) { re = null; }
        for (const i of targets()) { const m = re && d.querySelector("#re").value ? nameOf(i).match(re) : null; out.set(i, m ? (m[1] != null ? m[1] : m[0]) : ""); }
      }
      return out;
    };
    const preview = () => {
      const got = compute(), counts = {};
      for (const v of got.values()) if (v) counts[v] = (counts[v] || 0) + 1;
      d.querySelector("#summary").innerHTML = Object.entries(counts).slice(0, 40).map(([k, n]) => `<span class="chip"><b>${esc(k)}</b> ${n}</span>`).join("") || `<span class="muted" style="font-size:12.5px">No name matches yet.</span>`;
      d.querySelector("#pv").innerHTML = [...got.entries()].slice(0, 300).map(([i, v]) => `<div><span>${esc(nameOf(i))}</span><b>${v ? esc(v) : '<span class="faint">unchanged</span>'}</b></div>`).join("");
    };
    d.querySelectorAll("#mode button").forEach(b => b.onclick = () => { mode = b.dataset.m; d.querySelectorAll("#mode button").forEach(x => x.classList.toggle("on", x === b)); d.querySelector("#partrow").classList.toggle("hidden", mode !== "part"); d.querySelector("#rerow").classList.toggle("hidden", mode !== "regex"); preview(); });
    d.querySelectorAll("#src button").forEach(b => b.onclick = () => { src = b.dataset.s; d.querySelectorAll("#src button").forEach(x => x.classList.toggle("on", x === b)); preview(); });
    d.querySelectorAll("input, select").forEach(i => i.addEventListener("input", preview));
    d.querySelector('[data-a="cancel"]').onclick = close;
    d.querySelector('[data-a="ok"]').onclick = () => {
      const got = compute(), before = new Set(S.design.samples.map(s => s.condition));
      let n = 0;
      for (const [i, v] of got) if (v) { if (!condition(v)) S.design.conditions.push({ name: v, color: paletteColor(S.design.conditions.length) }); sampleOf(i).condition = v; n++; }
      pruneConditions(before);
      close(); designChanged("names"); toast(`${n} samples assigned.`);
    };
    preview();
  });
}

/* a sample sheet: a sample or file column, and condition, replicate and batch columns */
function importSheet() {
  const input = el("input", { type: "file", accept: ".tsv,.csv,.txt,.tab" });
  input.onchange = async () => {
    const file = input.files[0];
    if (!file) return;
    const text = await file.text();
    const lines = text.replace(/\r/g, "").split("\n").filter(l => l.trim());
    if (lines.length < 2) return toast("The sheet has no rows.");
    const sep = lines[0].includes("\t") ? "\t" : lines[0].split(";").length > lines[0].split(",").length ? ";" : ",";
    const split = l => l.split(sep).map(c => c.trim().replace(/^"(.*)"$/, "$1"));
    const head = split(lines[0]).map(h => h.toLowerCase().replace(/[^a-z0-9]/g, ""));
    const find = names => head.findIndex(h => names.includes(h));
    const keyCols = [find(["sample", "samplename", "name"]), find(["file", "filename", "run", "rawfile", "raw", "spectrumfile", "path"])].filter(c => c >= 0);
    const condCol = find(["condition", "group", "treatment", "class", "experiment", "cond"]);
    const repCol = find(["biorep", "replicate", "rep", "bioreplicate"]), batchCol = find(["batch"]);
    if (!keyCols.length || condCol < 0) return toast("The sheet needs a sample or file column and a condition column.");
    const bySample = new Map(S.samples.map(s => [s.name.toLowerCase(), s.index]));
    const byFile = new Map();
    for (const s of S.samples) for (const r of s.runs) { const f = S.runs[r].file.toLowerCase(); byFile.set(f, s.index); byFile.set(f.replace(/\.(raw|mzml|mzml\.gz|d|mgf)$/, ""), s.index); }
    let matched = 0, missed = 0;
    const before = new Set(S.design.samples.map(s => s.condition));
    for (const l of lines.slice(1)) {
      const c = split(l);
      let at = null;
      for (const k of keyCols) {
        const v = (c[k] || "").toLowerCase(), base = v.split(/[\\/]/).pop();
        at = bySample.get(v) ?? byFile.get(base) ?? byFile.get(base.replace(/\.(raw|mzml|mzml\.gz|d|mgf)$/, ""));
        if (at != null) break;
      }
      if (at == null) { missed++; continue; }
      const cond = c[condCol];
      if (cond) { if (!condition(cond)) S.design.conditions.push({ name: cond, color: paletteColor(S.design.conditions.length) }); sampleOf(at).condition = cond; }
      if (repCol >= 0 && c[repCol] != null) sampleOf(at).bio_rep = c[repCol];
      if (batchCol >= 0 && c[batchCol] != null) sampleOf(at).batch = c[batchCol];
      matched++;
    }
    pruneConditions(before);
    designChanged("import");
    toast(`${matched} rows matched${missed ? `, ${missed} not found` : ""}.`, 4000);
  };
  input.click();
}

/* XNova's design.tsv: a row per run and sample; samples left out are
   excluded runs (label-free) or empty channels (TMT) */
function exportDesign() {
  const head = ["file", "type", "plex", "fraction", "tech_rep", "batch", "channel", "role", "sample", "condition", "bio_rep"];
  const rows = [head.join("\t")];
  const clean = v => String(v == null ? "" : v).replace(/[\t\r\n]/g, " ");
  S.samples.forEach(s => {
    const d = sampleOf(s.index), tmt = !!s.channel;
    for (const r of s.runs) {
      const type = !d.include && !tmt ? "excluded" : (s.kind && s.kind !== "excluded" ? s.kind : "sample");
      const role = tmt && !d.include ? "empty" : s.role;
      rows.push([S.runs[r].file, type, s.plex, s.fraction, "", d.batch, s.channel, role, s.name, d.condition, d.bio_rep].map(clean).join("\t"));
    }
  });
  download("design.tsv", rows.join("\n") + "\n", "text/tab-separated-values");
  toast("design.tsv downloaded: load it on XNova's Design tab (Import).", 4000);
}
