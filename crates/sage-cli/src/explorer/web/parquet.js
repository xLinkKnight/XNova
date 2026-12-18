/* Reading Parquet in the page, for experiments too large to hold in one
   file: the explorer/ folder beside the page (each table a Delta Lake table
   of one Parquet file, and manifest.json). A plain Parquet reader: the
   footer (Thrift compact protocol), data pages version 1 and 2, PLAIN and
   dictionary encodings, definition levels for nulls, uncompressed or gzip
   pages (the browser decompresses gzip). Numbers come back as typed arrays
   (NaN for null), text as arrays (null for null). */

const PQ = (() => {
  const TD = new TextDecoder();
  class Thrift {
    constructor(bytes, pos = 0) { this.b = bytes; this.p = pos; }
    byte() { return this.b[this.p++]; }
    varint() { let shift = 1, result = 0, b; do { b = this.b[this.p++]; result += (b & 0x7f) * shift; shift *= 128; } while (b & 0x80); return result; }
    zigzag() { const v = this.varint(); return v % 2 ? -(v + 1) / 2 : v / 2; }
    binary() { const n = this.varint(), s = this.b.subarray(this.p, this.p + n); this.p += n; return s; }
    value(t) {
      switch (t) {
        case 1: return true;
        case 2: return false;
        case 3: return (this.byte() << 24) >> 24;
        case 4: case 5: case 6: return this.zigzag();
        case 7: { const v = new DataView(this.b.buffer, this.b.byteOffset + this.p, 8).getFloat64(0, true); this.p += 8; return v; }
        case 8: return this.binary();
        case 9: case 10: return this.list();
        case 11: return this.map();
        case 12: return this.struct();
      }
      throw new Error("Parquet footer: Thrift type " + t);
    }
    list() {
      const h = this.byte(), t = h & 15;
      let n = h >> 4;
      if (n === 15) n = this.varint();
      const out = [];
      for (let i = 0; i < n; i++) out.push(t === 1 || t === 2 ? this.byte() === 1 : this.value(t));
      return out;
    }
    map() {
      const n = this.varint(), out = new Map();
      if (!n) return out;
      const kv = this.byte();
      for (let i = 0; i < n; i++) out.set(this.value(kv >> 4), this.value(kv & 15));
      return out;
    }
    struct() {
      const out = {};
      let last = 0;
      for (;;) {
        const h = this.byte();
        if (h === 0) return out;
        const t = h & 15, d = h >> 4, id = d ? last + d : this.zigzag();
        last = id;
        out[id] = t === 1 ? true : t === 2 ? false : this.value(t);
      }
    }
  }
  const str = b => b instanceof Uint8Array ? TD.decode(b) : String(b);

  /* the footer: schema, row groups */
  function footer(bytes) {
    const n = bytes.length;
    if (n < 12 || TD.decode(bytes.subarray(0, 4)) !== "PAR1" || TD.decode(bytes.subarray(n - 4)) !== "PAR1") throw new Error("not a Parquet file");
    const len = new DataView(bytes.buffer, bytes.byteOffset).getUint32(n - 8, true);
    const meta = new Thrift(bytes, n - 8 - len).struct();
    const leaves = (meta[2] || []).slice(1).filter(e => !e[5]).map(e => ({ name: str(e[4]), type: e[1], length: e[2], optional: e[3] === 1, converted: e[6] }));
    return { meta, leaves, rows: meta[3] || 0 };
  }
  async function decompress(raw, codec) {
    if (!codec) return raw;
    if (codec === 2) return new Uint8Array(await new Response(new Blob([raw]).stream().pipeThrough(new DecompressionStream("gzip"))).arrayBuffer());
    throw new Error(`Parquet pages compressed with ${["", "Snappy", "", "LZO", "Brotli", "LZ4", "ZSTD", "LZ4"][codec] || codec} cannot be read here: write them uncompressed or with gzip`);
  }
  /* the RLE / bit-packed hybrid encoding (levels, dictionary indices) */
  function hybrid(data, p, end, bw, count) {
    const out = new Int32Array(count);
    if (bw === 0) return out;
    const byteW = (bw + 7) >> 3;
    let i = 0;
    while (i < count && p < end) {
      let h = 0, shift = 1, b;
      do { b = data[p++]; h += (b & 0x7f) * shift; shift *= 128; } while (b & 0x80);
      if (h % 2) {
        const groups = Math.floor(h / 2), start = p;
        let bit = 0;
        for (let k = 0; k < groups * 8 && i < count; k++) {
          let v = 0;
          for (let x = 0; x < bw; x++) { const at = bit + x; if (data[start + (at >> 3)] & (1 << (at & 7))) v |= 1 << x; }
          bit += bw; out[i++] = v;
        }
        p = start + groups * bw;
      } else {
        const run = Math.floor(h / 2);
        let v = 0;
        for (let k = 0; k < byteW; k++) v |= data[p++] << (8 * k);
        for (let k = 0; k < run && i < count; k++) out[i++] = v;
      }
    }
    return out;
  }
  /* PLAIN values */
  function plain(data, p, type, n, typeLength) {
    const view = (Ctor, size) => new Ctor(data.slice(p, p + n * size).buffer);
    switch (type) {
      case 0: { const out = new Uint8Array(n); for (let i = 0; i < n; i++) out[i] = (data[p + (i >> 3)] >> (i & 7)) & 1; return out; }
      case 1: return view(Int32Array, 4);
      case 2: { const v = view(BigInt64Array, 8), out = new Float64Array(n); for (let i = 0; i < n; i++) out[i] = Number(v[i]); return out; }
      case 4: return view(Float32Array, 4);
      case 5: return view(Float64Array, 8);
      case 6: {
        const out = new Array(n), dv = new DataView(data.buffer, data.byteOffset);
        for (let i = 0; i < n; i++) { const len = dv.getUint32(p, true); p += 4; out[i] = TD.decode(data.subarray(p, p + len)); p += len; }
        return out;
      }
      case 7: { const out = new Array(n); for (let i = 0; i < n; i++) { out[i] = TD.decode(data.subarray(p, p + typeLength)); p += typeLength; } return out; }
    }
    throw new Error("Parquet type " + type + " cannot be read here");
  }
  function makeColumn(leaf, n) { return leaf.type === 6 || leaf.type === 7 ? new Array(n).fill(null) : leaf.type === 4 ? new Float32Array(n).fill(NaN) : new Float64Array(n).fill(NaN); }
  /* one column chunk into `out` from `at` */
  async function readChunk(bytes, cm, leaf, out, at) {
    const codec = cm[4], total = cm[5];
    let pos = cm[11] > 0 && cm[11] < cm[9] ? cm[11] : cm[9];
    let dict = null, filled = 0;
    while (filled < total) {
      const t = new Thrift(bytes, pos), ph = t.struct();
      pos = t.p;
      const raw = bytes.subarray(pos, pos + ph[3]);
      pos += ph[3];
      if (ph[1] === 2) {
        const data = await decompress(raw, codec);
        dict = plain(data, 0, leaf.type, ph[7][1], leaf.length);
        continue;
      }
      let nv, enc, defs = null, data, p = 0;
      if (ph[1] === 0) {
        const dh = ph[5];
        nv = dh[1]; enc = dh[2];
        data = await decompress(raw, codec);
        if (leaf.optional) { const dl = new DataView(data.buffer, data.byteOffset).getUint32(0, true); defs = hybrid(data, 4, 4 + dl, 1, nv); p = 4 + dl; }
      } else if (ph[1] === 3) {
        const dh = ph[8], dl = dh[5] || 0, rl = dh[6] || 0;
        nv = dh[1]; enc = dh[4];
        if (leaf.optional) defs = hybrid(raw, rl, rl + dl, 1, nv);
        const rest = raw.subarray(rl + dl);
        data = dh[7] === false ? rest : await decompress(rest, codec);
      } else continue;
      let present = nv;
      if (defs) { present = 0; for (let i = 0; i < nv; i++) present += defs[i]; }
      let vals;
      if (enc === 0) vals = plain(data, p, leaf.type, present, leaf.length);
      else if (enc === 2 || enc === 8) { const idx = hybrid(data, p + 1, data.length, data[p], present); vals = Array.from(idx, i => dict[i]); }
      else throw new Error("Parquet encoding " + enc + " cannot be read here");
      let k = 0;
      for (let i = 0; i < nv; i++) if (!defs || defs[i]) out[at + filled + i] = vals[k++];
      filled += nv;
    }
  }
  /* a whole file: { names, columns: { name: values }, rows } */
  async function read(buffer, wanted) {
    const bytes = buffer instanceof Uint8Array ? buffer : new Uint8Array(buffer);
    const { meta, leaves, rows } = footer(bytes);
    const keep = wanted ? leaves.filter(l => wanted.includes(l.name)) : leaves;
    const columns = {};
    for (const l of keep) columns[l.name] = makeColumn(l, rows);
    let at = 0;
    for (const rg of meta[4] || []) {
      for (const cc of rg[1]) {
        const cm = cc[3], name = (cm[3] || []).map(str).join(".");
        const leaf = keep.find(l => l.name === name);
        if (leaf) await readChunk(bytes, cm, leaf, columns[name], at);
      }
      at += rg[3];
    }
    return { names: keep.map(l => l.name), columns, rows };
  }
  return { read, footer };
})();

/* ---------- the explorer/ folder ---------- */
/* over http(s): files beside the page */
function httpFolder(base) {
  return {
    async bytes(path) { const r = await fetch(new URL(path, base)); if (!r.ok) throw new Error(`${path}: ${r.status} ${r.statusText}`); return new Uint8Array(await r.arrayBuffer()); },
    async json(path) { return JSON.parse(TD_UTF8.decode(await this.bytes(path))); },
  };
}
const TD_UTF8 = new TextDecoder();
/* files the person chose or dropped: paths from the folder holding manifest.json */
function fileFolder(files) {
  const all = files.map(f => ({ f, path: (f.relPath || f.webkitRelativePath || f.name).replace(/\\/g, "/") }));
  const man = all.find(e => /(^|\/)manifest\.json$/.test(e.path) && !/datasets\//.test(e.path));
  if (!man) throw new Error("That folder holds no manifest.json: choose the explorer folder beside explorer.html.");
  const root = man.path.slice(0, man.path.length - "manifest.json".length);
  const map = new Map(all.filter(e => e.path.startsWith(root)).map(e => [e.path.slice(root.length), e.f]));
  return {
    async bytes(path) { const f = map.get(path); if (!f) throw new Error(`${path} is not in the folder chosen`); return new Uint8Array(await f.arrayBuffer()); },
    async json(path) { return JSON.parse(TD_UTF8.decode(await this.bytes(path))); },
  };
}
/* a dropped folder's files (with their paths) */
async function droppedFiles(items) {
  const out = [];
  const walk = async (entry, prefix) => {
    if (entry.isFile) { const f = await new Promise((ok, no) => entry.file(ok, no)); f.relPath = prefix + entry.name; out.push(f); return; }
    const reader = entry.createReader();
    for (;;) {
      const batch = await new Promise((ok, no) => reader.readEntries(ok, no));
      if (!batch.length) break;
      for (const e of batch) await walk(e, prefix + entry.name + "/");
    }
  };
  for (const it of items) { const e = it.webkitGetAsEntry && it.webkitGetAsEntry(); if (e) await walk(e, ""); }
  return out;
}

/* the page's data from the folder: the same shape as the data a page holds */
async function loadFolder(src, status) {
  const man = await src.json("manifest.json");
  const table = async name => man.tables[name] ? PQ.read(await src.bytes(man.tables[name])) : null;
  const plainTable = t => t && { columns: t.names.map(n => ({ name: n, values: Array.isArray(t.columns[n]) ? t.columns[n] : Array.from(t.columns[n]) })) };
  status("Reading the runs...");
  const R = await table("runs"), runs = [];
  for (let i = 0; i < R.rows; i++) {
    const r = { metrics: {}, tic: [] };
    for (const n of R.names) {
      const v = R.columns[n][i];
      if (n.startsWith("metric_")) { if (isNum(v)) r.metrics[n.slice(7)] = v; continue; }
      if (n === "faims") { r.faims = v ? String(v).split(";").map(Number) : []; continue; }
      if (n === "method") { r.method = isNum(v) ? v : null; continue; }
      if (v != null && !(typeof v === "number" && isNaN(v))) r[n] = v;
    }
    runs.push(r);
  }
  const T = await table("tic");
  if (T) { const run = T.columns.run, mi = T.columns.minutes, tic = T.columns.tic; for (let i = 0; i < T.rows; i++) if (runs[run[i]]) runs[run[i]].tic.push([mi[i], tic[i]]); }
  const Sm = await table("samples"), samples = [];
  for (let i = 0; i < Sm.rows; i++) {
    const s = {};
    for (const n of Sm.names) s[n] = Sm.columns[n][i] == null ? "" : Sm.columns[n][i];
    s.runs = s.runs ? String(s.runs).split(";").filter(x => x !== "").map(Number) : [];
    samples.push(s);
  }
  status("Reading the proteins, peptides and crosslinks...");
  const proteins = plainTable(await table("proteins")), peptides = plainTable(await table("peptides"));
  const crosslinks = plainTable(await table("crosslinks")), sites = plainTable(await table("sites"));
  const I = await table("protein_info"), protein_info = {};
  if (I) for (let i = 0; i < I.rows; i++) protein_info[I.columns.id[i]] = [I.columns.gene[i] || "", I.columns.description[i] || "", I.columns.organism[i] || "", I.columns.length[i] || 0, I.columns.sequence[i] || ""];
  const datasets = [];
  for (const [k, d] of man.datasets.entries()) {
    status(`Reading ${d.label} (${k + 1} of ${man.datasets.length}): ${fmtInt(d.rows)} rows x ${fmtInt(d.samples.length)} samples...`);
    const t = await PQ.read(await src.bytes(d.path));
    // straight into the page's log2 matrix (one copy: thousands of samples are large)
    const n = t.rows, m = d.samples.length, log2 = new Float32Array(n * m), log = d.scale === "intensity";
    d.columns.forEach((c, j) => { const v = t.columns[c]; for (let i = 0; i < n; i++) { const x = v[i]; log2[i * m + j] = log ? (x > 0 ? Math.log2(x) : NaN) : x; } t.columns[c] = null; });
    const extra = {};
    for (const e of d.extra || []) extra[e] = t.columns[e] || [];
    datasets.push({ id: d.id, label: d.label, level: d.level, scale: d.scale, quant: d.quant, source: d.source, samples: d.samples, ids: t.columns.id, protein: t.columns.protein, extra, log2 });
  }
  return { schema: man.schema, xnova: man.xnova, created: man.created, experiment: man.experiment, settings: man.settings, qc: man.qc, methods: man.methods || [], notes: man.notes || [], diagnostics: man.diagnostics || null,
    runs, samples, datasets, proteins, peptides, crosslinks, sites, protein_info, folderMode: true };
}

/* a page without its data: read explorer/ over http, or ask for the folder */
function openFolder() {
  const status = t => { $("boot").innerHTML = `<div><div class="ring"></div>${esc(t)}</div>`; };
  if (/^https?:$/.test(location.protocol)) { status("Reading the explorer folder..."); return loadFolder(httpFolder(new URL("explorer/", location.href)), status); }
  return new Promise((resolve, reject) => {
    $("boot").innerHTML = `<div class="pickfolder glass"><h2>This experiment's data are in a folder</h2>
      <p>It is too large to hold in one page: its tables are in <b>explorer</b>, the folder beside this page, as Parquet files. Open the page from XNova (<b>Open results explorer</b>), or let this page read that folder: choose it, or drop it here. Nothing leaves this computer.</p>
      <div class="row" style="justify-content:center"><button class="btn primary" id="pickbtn">Choose the explorer folder</button></div>
      <input type="file" id="pickin" webkitdirectory directory multiple hidden><p class="faint" id="pickerr"></p></div>`;
    const go = files => { try { const src = fileFolder(files); status("Reading the explorer folder..."); loadFolder(src, status).then(resolve, reject); } catch (e) { $("pickerr").textContent = e.message; } };
    $("pickbtn").onclick = () => $("pickin").click();
    $("pickin").onchange = () => go(Array.from($("pickin").files));
    const box = $("boot");
    box.addEventListener("dragover", e => { e.preventDefault(); box.classList.add("over"); });
    box.addEventListener("dragleave", () => box.classList.remove("over"));
    box.addEventListener("drop", async e => { e.preventDefault(); box.classList.remove("over"); go(await droppedFiles(Array.from(e.dataTransfer.items))); });
  });
}
