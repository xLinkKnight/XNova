/* The protein sequence view: the sequence in lines of ten-residue blocks,
   every peptide at 1% FDR mapped in lanes under it, modified residues and
   localized sites marked, crosslink sites marked, and a map of the whole
   protein with its crosslinks. Coloured by coverage depth, abundance,
   shared or unique peptides, confidence, PTM localization or crosslink
   sites. Each modification in its own colour, named in a legend under the
   view: a click there draws it or not (variable ones are drawn at first;
   fixed ones and labels are not), kept for the browser session. Hover for
   details; click a peptide to open it. */

const SEQ_MODES = [
  ["depth", "Coverage depth"], ["abundance", "Abundance"], ["shared", "Shared or unique peptides"],
  ["confidence", "Confidence (best q-value)"], ["ptm", "PTM localization"], ["crosslinks", "Crosslink sites"],
];
const SEQUI = { mode: "depth", lanes: true };
const MAX_LANES = 14;

/* ---------- modifications: named, coloured, drawn or not ---------- */
/* a parsed residue's modifications as written: [{ tag, term }], term "n" /
   "c" for one on the peptide's N- / C-terminus */
function residueMods(r) {
  const out = [];
  if (r.nterm) out.push({ tag: r.nterm, term: "n" });
  if (r.mod) out.push({ tag: r.mod, term: "" });
  if (r.cterm) out.push({ tag: r.cterm, term: "c" });
  return out;
}
/* fixed where the search's static modifications sit, a label (SILAC,
   labelled proteins) where its labels do, else variable (a crosslinker's
   monolink too): as the peptide table's counts */
function modKind(tag, aa, term) {
  const list = (S.data && S.data.modifications) || [], site = term === "n" ? "^" : term === "c" ? "$" : aa;
  const at = m => !m.sites || m.sites.includes(site);
  if (list.some(m => m.kind === "fixed" && m.tag === tag && at(m))) return "fixed";
  if (list.some(m => m.kind === "label" && m.tag === tag && at(m))) return "label";
  return "variable";
}
/* the search's modifications of a kind, named: "Carbamidomethyl (C)" */
function modNames(kind) {
  return ((S.data && S.data.modifications) || []).filter(m => m.kind === kind).map(m => m.name).join(", ");
}
/* every modification the page's peptides and sites carry, each once and in
   a fixed order (the search's own first), so that each keeps its colour */
function modCatalog() {
  return cached("modcatalog", () => {
    const entries = [], byKey = new Map(), known = (S.data && S.data.modifications) || [];
    const add = (tag, kind) => {
      const key = kind + ":" + tag;
      let e = byKey.get(key);
      if (!e) {
        const k = known.find(m => m.tag === tag && m.kind === kind), mass = k ? k.mass : parseFloat(tag);
        e = { key, tag, kind, name: k ? k.name : isNum(mass) && /^[+-]?\d/.test(tag) ? (mass > 0 ? "+" : "") + fmtNum(mass, 4) : tag, site: k ? k.site : "", mass, index: entries.length };
        entries.push(e); byKey.set(key, e);
      }
      return e;
    };
    for (const m of known) add(m.tag, m.kind);
    const scan = p => { if (p && /[[(]/.test(p)) for (const r of parsePeptide(p)) for (const m of residueMods(r)) add(m.tag, modKind(m.tag, r.aa, m.term)); };
    const P = S.data.peptides, X = S.data.crosslinks, T = S.data.sites;
    if (P) (col(P, "peptide") || []).forEach(scan);
    if (X) for (const c of ["peptide_a", "peptide_b"]) (col(X, c) || []).forEach(scan);
    if (T) { const mod = col(T, "modification"), res = col(T, "residue"); if (mod) mod.forEach((t, k) => { if (t) add(t, modKind(t, res ? res[k] : "", "")); }); }
    return { entries, byKey, entry: (tag, aa, term) => add(tag, modKind(tag, aa, term)) };
  });
}
/* a modification's colour: the page's palette, its pinks and yellows last
   (the coverage scale and the peptide lanes are pink to yellow) */
const MOD_COLORS = [1, 3, 4, 2, 5, 6, 8, 9, 11, 13, 0, 7, 10, 12, 14, 15];
function modColor(e, forExport) {
  const pal = forExport || document.body.dataset.theme === "light" ? PALETTE_LIGHT : PALETTE;
  return pal[MOD_COLORS[e.index % MOD_COLORS.length] % pal.length];
}
/* its name with where it sits, unless the name says so: "Oxidation (M)",
   "+176.0143 (K)" */
function modLabel(e, where) {
  if (/\(.+\)$/.test(e.name)) return e.name;
  const at = e.site || where;
  return at ? `${e.name} (${at})` : e.name;
}
/* which modifications are drawn: the user's choice, kept for the browser
   session (sessionStorage); at first the variable ones */
const SEQMODS = { key: "", state: {} };
function modState() {
  const key = S.key + "/sequence-modifications";
  if (SEQMODS.key !== key) {
    SEQMODS.key = key;
    try { SEQMODS.state = JSON.parse(sessionStorage.getItem(key) || "{}") || {}; } catch (e) { SEQMODS.state = {}; }
  }
  return SEQMODS.state;
}
function modShown(e) { const st = modState(); return e && (e.key in st ? !!st[e.key] : e.kind === "variable"); }
/* the views that draw modifications (sequence views, coverage bars): each
   host's own redraw, called when the choice changes */
const SEQ_REDRAW = new Set();
function onModsChange(host, redraw) { host._seqDraw = redraw; SEQ_REDRAW.add(host); }
function setModShown(keys, on) {
  const st = modState();
  for (const k of keys) st[k] = on;
  try { sessionStorage.setItem(SEQMODS.key, JSON.stringify(st)); } catch (e) { }
  for (const h of [...SEQ_REDRAW]) { if (h.isConnected) h._seqDraw(); else SEQ_REDRAW.delete(h); }
}

/* everything the results say about one protein's sequence */
function proteinEvidence(id) {
  return cached(`seqev:${id}`, () => {
    const seq = ((S.proteinInfo[id] || [])[4]) || "";
    const peps = [], sites = [], links = [], cat = modCatalog();
    // a peptide's modifications on the protein: each with its catalogue entry
    const modsOf = (peptide, at) => parsePeptide(peptide).flatMap((r, x) => residueMods(r).map(m => ({ pos: at + x, mod: m.tag, aa: r.aa, term: m.term, e: cat.entry(m.tag, r.aa, m.term) })));
    const P = S.data.peptides;
    if (P && seq) {
      const pep = col(P, "peptide"), sq = col(P, "sequence"), prots = col(P, "proteins"), groups = col(P, "group"), q = col(P, "q"), psms = col(P, "psms");
      const ab = col(P, "abundance"), pn = col(P, "proteins_n"), gn = col(P, "groups_n"), sc = col(P, "score");
      for (let k = 0; k < pep.length; k++) {
        const mine = prots[k].split(";").some(p => p === id) || (groups[k] || "").split(";").some(g => g.split("/").includes(id));
        if (!mine) continue;
        const at = seq.indexOf(sq[k]);
        if (at < 0) continue;
        const mods = modsOf(pep[k], at);
        peps.push({ k, start: at, end: at + sq[k].length, seq: sq[k], peptide: pep[k], q: q[k], psms: psms[k], abundance: ab ? ab[k] : NaN,
          shared: (gn ? gn[k] > 1 : false) || (pn ? pn[k] > 1 : false), groups: gn ? gn[k] : NaN, proteins: pn ? pn[k] : NaN, mods, score: sc ? sc[k] : NaN });
      }
    }
    const T = S.data.sites;
    if (T) {
      const pr = col(T, "protein"), pos = col(T, "position"), res = col(T, "residue"), mod = col(T, "modification"), prob = col(T, "probability"), lq = col(T, "localization_q"), sq2 = col(T, "site_q");
      for (let k = 0; k < pr.length; k++) if (pr[k] === id && isNum(pos[k])) sites.push({ pos: pos[k] - 1, residue: res[k], mod: mod[k], probability: prob ? prob[k] : NaN, q: lq ? lq[k] : NaN, siteQ: sq2 ? sq2[k] : NaN, e: cat.entry(mod[k], res[k], "") });
    }
    const X = S.data.crosslinks;
    if (X) {
      const pa = col(X, "protein_a"), pb = col(X, "protein_b"), sa = col(X, "site_a"), sb = col(X, "site_b"), q = col(X, "q"), csms = col(X, "csms"), type = col(X, "type");
      const peA = col(X, "peptide_a"), peB = col(X, "peptide_b"), xlPeps = new Map();
      const num = s => { const m = String(s || "").match(/(\d+)/); return m ? +m[1] - 1 : NaN; };
      for (let r = 0; r < pa.length; r++) {
        const a = pa[r] === id, b = pb[r] === id;
        if (!a && !b) continue;
        const intra = a && b;
        links.push({ r, intra, from: num(a ? sa[r] : sb[r]), to: intra ? num(sb[r]) : NaN, partner: intra ? "" : (a ? pb[r] : pa[r]), partnerSite: intra ? "" : (a ? sb[r] : sa[r]), site: a ? sa[r] : sb[r], q: q[r], csms: csms[r], type: type[r] });
        // the crosslinked peptides on this protein, each once
        if (seq) for (const pep of [a ? peA[r] : null, b ? peB[r] : null]) {
          if (!pep) continue;
          const plain = String(pep).replace(/\[[^\]]*\]|\([^)]*\)/g, "").replace(/[^A-Z]/g, "");
          const e = xlPeps.get(plain);
          if (e) { e.links++; e.psms += csms[r] || 0; if (q[r] < e.q) { e.q = q[r]; e.r = r; } continue; }
          xlPeps.set(plain, { peptide: pep, plain, q: q[r], psms: csms[r] || 0, r, links: 1 });
        }
      }
      for (const x of xlPeps.values()) {
        const at = seq.indexOf(x.plain);
        if (at < 0 || peps.some(p => p.seq === x.plain)) continue;
        const mods = modsOf(x.peptide, at);
        peps.push({ k: -1 - x.r, xl: true, r: x.r, links: x.links, start: at, end: at + x.plain.length, seq: x.plain, peptide: x.peptide, q: x.q, psms: x.psms, abundance: NaN, shared: false, mods, score: NaN });
      }
    }
    // residue by residue
    const n = seq.length, depth = new Uint16Array(n), unique = new Uint16Array(n), shared = new Uint16Array(n);
    const abundance = new Float64Array(n), bestQ = new Float64Array(n).fill(NaN), site = new Float64Array(n).fill(NaN), xl = new Uint16Array(n), modded = new Uint8Array(n);
    for (const p of peps) {
      for (let i = p.start; i < p.end; i++) {
        depth[i]++; if (p.shared) shared[i]++; else unique[i]++;
        if (isNum(p.abundance)) abundance[i] += p.abundance;
        if (isNum(p.q) && !(bestQ[i] <= p.q)) bestQ[i] = p.q;
      }
      for (const m of p.mods) if (m.pos >= 0 && m.pos < n) modded[m.pos] = 1;
    }
    for (const s of sites) if (s.pos >= 0 && s.pos < n) { site[s.pos] = Math.max(isNum(site[s.pos]) ? site[s.pos] : 0, isNum(s.probability) ? s.probability : 0); modded[s.pos] = 1; }
    for (const l of links) { if (l.from >= 0 && l.from < n) xl[l.from]++; if (l.intra && l.to >= 0 && l.to < n && l.to !== l.from) xl[l.to]++; }
    // lanes: each peptide in the first lane free at its start, the same lane on every line
    const lanes = [], lane = new Map();
    for (const p of peps.slice().sort((a, b) => a.start - b.start || b.end - a.end)) {
      let l = lanes.findIndex(end => end < p.start);
      if (l < 0) { l = lanes.length; lanes.push(0); }
      lanes[l] = p.end;
      lane.set(p, l);
    }
    return { seq, peps, sites, links, depth, unique, shared, abundance, bestQ, site, xl, modded, lane, lanes: lanes.length };
  });
}

/* a residue's colour in a mode; null for none */
function residueColor(ev, i, mode, pal) {
  switch (mode) {
    case "depth": { const d = ev.depth[i]; if (!d) return null; const mx = Math.max(1, ...ev.depth); return sequentialColor(0.3 + 0.7 * Math.log(1 + d) / Math.log(1 + mx)); }
    case "abundance": { const a = ev.abundance[i]; if (!(a > 0)) return ev.depth[i] ? pal.faintFill : null; return sequentialColor(0.25 + 0.75 * ev.abScale(a)); }
    case "shared": { const u = ev.unique[i], s = ev.shared[i]; return u && s ? pal.info : u ? pal.ok : s ? pal.warn : null; }
    case "confidence": { const q = ev.bestQ[i]; if (!isNum(q)) return null; return sequentialColor(0.25 + 0.75 * Math.min(1, -Math.log10(Math.max(q, 1e-12)) / 8)); }
    case "ptm": { const p = ev.drawn.site[i]; if (isNum(p)) return probColor(p, pal); return ev.drawn.at[i].length ? pal.warn : ev.depth[i] ? pal.faintFill : null; }
    case "crosslinks": { const x = ev.xl[i]; if (x) return pal.accent2; return ev.depth[i] ? pal.faintFill : null; }
  }
  return null;
}
/* localization probability: 0.5 amber to 1 green */
function probColor(p, pal) { return p >= 0.99 ? pal.ok : p >= 0.75 ? pal.okSoft : p >= 0.5 ? pal.warn : pal.bad; }
function peptideColor(ev, p, mode, pal) {
  switch (mode) {
    case "abundance": return isNum(p.abundance) && p.abundance > 0 ? sequentialColor(0.25 + 0.75 * ev.abScale(p.abundance)) : pal.faint;
    case "shared": return p.shared ? pal.warn : pal.ok;
    case "confidence": return isNum(p.q) ? sequentialColor(0.25 + 0.75 * Math.min(1, -Math.log10(Math.max(p.q, 1e-12)) / 8)) : pal.faint;
    case "ptm": return p.mods.some(m => modShown(m.e)) ? pal.text : pal.faint;
    case "crosslinks": return p.xl ? pal.accent2 : pal.faint;
  }
  return p.xl ? pal.accent2 : pal.accent;
}
function seqPalette(forExport) {
  if (forExport) return { text: "#111111", muted: "#555555", faint: "#b9b9b9", faintFill: "rgba(0,0,0,0.06)", accent: "#cb4537", accent2: "#212dbc", ok: "#1a8a3a", okSoft: "#7cbf6a", warn: "#c98a10", bad: "#cb4537", info: "#3a7bd5", bg: "#ffffff", line: "#999999" };
  return { text: cssVar("--text"), muted: cssVar("--muted"), faint: cssVar("--faint"), faintFill: cssVar("--input"), accent: cssVar("--accent"), accent2: cssVar("--accent-2"), ok: cssVar("--ok"), okSoft: "rgba(61,220,151,0.55)", warn: cssVar("--warn"), bad: cssVar("--bad"), info: cssVar("--info"), bg: null, line: cssVar("--axis") };
}

/* the view as one SVG `width` px wide */
function sequenceSvg(id, width, mode, opts = {}) {
  const ev = proteinEvidence(id), pal = seqPalette(opts.export), n = ev.seq.length;
  if (!n) return { svg: "", height: 0 };
  const abs = ev.peps.map(p => p.abundance).filter(a => a > 0), lo = abs.length ? Math.log10(Math.min(...abs)) : 0, hi = abs.length ? Math.log10(Math.max(...abs)) : 1;
  ev.abScale = a => hi > lo ? (Math.log10(a) - lo) / (hi - lo) : 0.5;
  const font = opts.font || cssVar("--mono") || "monospace", fs = opts.fontSize || 12, cw = fs * 0.78, gap = fs * 0.55, numW = fs * 3.6;
  const perLine = Math.max(10, Math.floor((width - numW - 16) / (10 * cw + gap)) * 10);
  const lanesShown = SEQUI.lanes ? Math.min(MAX_LANES, ev.lanes) : 0, laneH = 6, rowH = fs + 8;
  // the modifications drawn (the legend's choice): each residue's, and the localized sites
  const drawnAt = Array.from({ length: n }, () => []), drawnSite = new Float64Array(n).fill(NaN);
  for (const p of ev.peps) for (const m of p.mods) if (m.pos >= 0 && m.pos < n && modShown(m.e) && !drawnAt[m.pos].includes(m.e)) drawnAt[m.pos].push(m.e);
  for (const s of ev.sites) {
    if (!(s.pos >= 0 && s.pos < n) || !modShown(s.e)) continue;
    drawnSite[s.pos] = Math.max(isNum(drawnSite[s.pos]) ? drawnSite[s.pos] : 0, isNum(s.probability) ? s.probability : 0);
    if (!drawnAt[s.pos].includes(s.e)) drawnAt[s.pos].push(s.e);
  }
  ev.drawn = { at: drawnAt, site: drawnSite };
  // an exported view names the modifications it draws, under the lines
  const legend = opts.export ? [...new Set(drawnAt.flat())].sort((a, b) => a.index - b.index) : [];
  const legendRows = [];
  if (legend.length) {
    let row = [], x = numW;
    for (const e of legend) {
      const w = 16 + textWidthIn(modLabel(e), `${fs - 1}px`) + 18;
      if (row.length && x + w > width - 12) { legendRows.push(row); row = []; x = numW; }
      row.push([e, x]); x += w;
    }
    legendRows.push(row);
  }
  // each line: its block numbers above (every tenth residue), the residues, the peptide lanes
  const numH = fs - 1, lineH = numH + 2 + rowH + (lanesShown ? lanesShown * laneH + 6 : 0) + 8;
  const mapH = 86, top = mapH + 10, lines = Math.ceil(n / perLine), legendH = legendRows.length ? legendRows.length * (fs + 8) + 10 : 0;
  const height = top + lines * lineH + 6 + legendH;
  const out = [];
  if (pal.bg) out.push(`<rect width="${width}" height="${height}" fill="${pal.bg}"/>`);
  // the map: the whole protein, its coverage, sites and crosslinks
  const mx0 = numW, mx1 = width - 12, my = 44, px = i => mx0 + (i + 0.5) / n * (mx1 - mx0);
  out.push(`<rect x="${mx0}" y="${my - 3}" width="${mx1 - mx0}" height="6" rx="3" fill="${pal.faintFill}"/>`);
  for (const p of ev.peps) out.push(`<rect x="${px(p.start - 0.5).toFixed(1)}" y="${my - 3}" width="${Math.max(1, px(p.end - 0.5) - px(p.start - 0.5)).toFixed(1)}" height="6" fill="${peptideColor(ev, p, mode === "ptm" || mode === "crosslinks" ? "depth" : mode, pal)}" fill-opacity="0.55" data-p="${p.k}"/>`);
  for (const s of ev.sites) if (modShown(s.e)) out.push(`<path d="M${px(s.pos).toFixed(1)},${my - 6}l-3,-5h6z" fill="${probColor(isNum(s.probability) ? s.probability : 0, pal)}" data-s="${s.pos}"/>`);
  for (const l of ev.links) {
    if (!isNum(l.from)) continue;
    if (l.intra && isNum(l.to)) {
      const a = px(Math.min(l.from, l.to)), b = px(Math.max(l.from, l.to)), h = Math.min(34, 8 + (b - a) * 0.18);
      out.push(`<path d="M${a.toFixed(1)},${my - 4}C${a.toFixed(1)},${my - 4 - h} ${b.toFixed(1)},${my - 4 - h} ${b.toFixed(1)},${my - 4}" fill="none" stroke="${pal.accent}" stroke-width="${l.q <= 0.01 ? 1.4 : 0.8}" stroke-opacity="0.8" data-x="${l.r}"/>`);
    } else out.push(`<line x1="${px(l.from).toFixed(1)}" x2="${px(l.from).toFixed(1)}" y1="${my + 4}" y2="${my + 16}" stroke="${pal.accent2}" stroke-width="1.4" data-x="${l.r}"/>`);
  }
  // the map's own scale (the whole protein across), apart from the lines' numbers below it
  const ticks = linearTicks(1, n, Math.max(2, Math.round((mx1 - mx0) / 90)));
  for (const t of ticks) {
    out.push(`<line x1="${px(t - 1).toFixed(1)}" x2="${px(t - 1).toFixed(1)}" y1="${my + 18}" y2="${my + 22}" stroke="${pal.faint}"/>`);
    out.push(`<text x="${px(t - 1).toFixed(1)}" y="${my + 32}" font-size="${fs - 3}" fill="${pal.faint}" text-anchor="middle" font-family="${esc(cssVar("--font"))}">${t}</text>`);
  }
  out.push(`<text x="4" y="${my + 4}" font-size="${fs - 2}" fill="${pal.muted}" font-family="${esc(cssVar("--font"))}">1–${n}</text>`);
  out.push(`<line x1="4" x2="${width - 12}" y1="${mapH}" y2="${mapH}" stroke="${pal.faint}" stroke-opacity="0.45" stroke-dasharray="2 3"/>`);
  // the lines
  for (let L = 0; L < lines; L++) {
    const a = L * perLine, b = Math.min(n, a + perLine), y0 = top + L * lineH + numH + 2;
    const cx = i => numW + (i - a) * cw + Math.floor((i - a) / 10) * gap;
    // the line's first residue's number, on the residues' baseline and in their font
    out.push(`<text x="${numW - 8}" y="${y0 + fs + 1}" font-size="${fs - 1}" fill="${pal.muted}" text-anchor="end">${a + 1}</text>`);
    // every tenth residue's number, over that residue (as UniProt numbers its sequences)
    for (let pos = Math.ceil((a + 1) / 10) * 10; pos <= b; pos += 10) {
      out.push(`<text x="${(cx(pos - 1) + cw / 2).toFixed(1)}" y="${y0 - 2}" font-size="${fs - 3}" fill="${pal.faint}" text-anchor="middle" pointer-events="none">${pos}</text>`);
    }
    for (let i = a; i < b; i++) {
      const c = residueColor(ev, i, mode, pal), x = cx(i);
      if (c) out.push(`<rect x="${x.toFixed(1)}" y="${y0 + 1}" width="${(cw + 0.3).toFixed(1)}" height="${rowH - 2}" fill="${c}" fill-opacity="${mode === "depth" || mode === "abundance" || mode === "confidence" ? 0.75 : 0.85}" data-r="${i}"/>`);
      else out.push(`<rect x="${x.toFixed(1)}" y="${y0 + 1}" width="${(cw + 0.3).toFixed(1)}" height="${rowH - 2}" fill="transparent" data-r="${i}"/>`);
      const dm = drawnAt[i], bold = dm.length || ev.xl[i];
      out.push(`<text x="${(x + cw / 2).toFixed(1)}" y="${y0 + fs + 1}" font-size="${fs}" text-anchor="middle" fill="${ev.depth[i] || bold ? pal.text : pal.faint}"${bold ? ' font-weight="700"' : ""} pointer-events="none">${ev.seq[i]}</text>`);
      // a modified residue: a line just under its cell in its modification's colour (shared by two)
      if (dm.length) { const w = (cw - 0.6) / dm.length; dm.forEach((e, j) => out.push(`<rect x="${(x + 0.3 + j * w).toFixed(1)}" y="${(y0 + rowH + 0.2).toFixed(1)}" width="${w.toFixed(1)}" height="2.6" rx="1" fill="${modColor(e, opts.export)}" pointer-events="none"/>`)); }
      if (ev.xl[i]) out.push(`<path d="M${(x + cw / 2).toFixed(1)},${y0 - 4}l3,3l-3,3l-3,-3z" fill="${pal.accent2}" pointer-events="none"/>`);
      if (isNum(drawnSite[i])) out.push(`<circle cx="${(x + cw - 1.5).toFixed(1)}" cy="${y0 + 2.5}" r="2.2" fill="${probColor(drawnSite[i], pal)}" pointer-events="none"/>`);
    }
    if (!lanesShown) continue;
    for (const p of ev.peps) {
      const l = ev.lane.get(p);
      if (l >= lanesShown || p.end <= a || p.start >= b) continue;
      const s = Math.max(p.start, a), e = Math.min(p.end, b) - 1, x0 = cx(s), x1 = cx(e) + cw, yy = y0 + rowH + 4 + l * laneH;
      out.push(`<rect x="${x0.toFixed(1)}" y="${yy}" width="${Math.max(2, x1 - x0).toFixed(1)}" height="${laneH - 2}" rx="2" fill="${peptideColor(ev, p, mode, pal)}" data-p="${p.k}"/>`);
      for (const m of p.mods) if (m.pos >= s && m.pos <= e && modShown(m.e)) out.push(`<circle cx="${(cx(m.pos) + cw / 2).toFixed(1)}" cy="${yy + laneH / 2 - 1}" r="2.4" fill="${pal.bg || cssVar("--solid")}" stroke="${modColor(m.e, opts.export)}" stroke-width="1.5" pointer-events="none"/>`);
    }
    if (ev.lanes > lanesShown) {
      const hidden = ev.peps.filter(p => ev.lane.get(p) >= lanesShown && p.end > a && p.start < b).length;
      if (hidden) out.push(`<text x="${numW - 8}" y="${y0 + rowH + 4 + lanesShown * laneH}" font-size="${fs - 3}" fill="${pal.muted}" text-anchor="end" font-family="${esc(cssVar("--font"))}">+${hidden}</text>`);
    }
  }
  // the exported view's legend: each modification drawn, in its colour
  legendRows.forEach((row, k) => {
    const y = top + lines * lineH + 6 + 4 + k * (fs + 8) + fs / 2;
    for (const [e, x] of row) {
      out.push(`<rect x="${x}" y="${(y - 1.2).toFixed(1)}" width="11" height="2.4" rx="1" fill="${modColor(e, true)}"/>`);
      out.push(`<text x="${x + 16}" y="${(y + fs / 2 - 2).toFixed(1)}" font-size="${fs - 1}" fill="${pal.text}" font-family="${esc(cssVar("--font"))}">${esc(modLabel(e))}</text>`);
    }
  });
  return { svg: `<svg xmlns="http://www.w3.org/2000/svg" width="${width}" height="${height}" viewBox="0 0 ${width} ${height}" font-family="${esc(font)}">${out.join("")}</svg>`, height, ev };
}

/* the legend of this protein's modifications: each in its colour, with the
   residues it is on; a click draws it or not */
function seqModsLegend(ev) {
  const on = new Map();
  const of = e => { if (!on.has(e)) on.set(e, { pos: new Set(), peps: 0, at: new Set() }); return on.get(e); };
  for (const p of ev.peps) {
    for (const e of new Set(p.mods.map(m => m.e))) of(e).peps++;
    for (const m of p.mods) { const o = of(m.e); o.pos.add(m.pos); o.at.add(m.term === "n" ? "N-term" : m.term === "c" ? "C-term" : m.aa); }
  }
  for (const s of ev.sites) { const o = of(s.e); o.pos.add(s.pos); o.at.add(s.residue); }
  if (!on.size) return "";
  const list = [...on].sort((a, b) => a[0].index - b[0].index);
  const kinds = { fixed: "fixed", label: "label" };
  return `<span class="lab" title="This protein's modifications, from its peptides at 1% FDR and its localized sites. Click one to draw it or not; variable ones are drawn at first, fixed ones and labels are not. The choice is kept while this browser tab is open.">Modifications</span>` +
    list.map(([e, o]) => {
      const shown = modShown(e), c = modColor(e), where = [...o.at].sort().join(""), label = modLabel(e, where);
      const mass = isNum(e.mass) ? `${e.mass > 0 ? "+" : ""}${fmtNum(e.mass, 4)} Da` : "";
      const tip = `${label}: ${e.kind} modification${mass ? ", " + mass : ""}${e.tag !== e.name ? ` (written ${e.tag})` : ""}. On ${fmtInt(o.pos.size)} residue${o.pos.size === 1 ? "" : "s"} of this protein, in ${fmtInt(o.peps)} peptide${o.peps === 1 ? "" : "s"}. Click to ${shown ? "hide" : "draw"} it.`;
      return `<span class="${shown ? "" : "off"}" data-mk="${esc(e.key)}" title="${esc(tip)}" role="button" tabindex="0" aria-pressed="${shown}"><i class="ln" style="background:${c}"></i>${esc(label)}<em>${kinds[e.kind] ? kinds[e.kind] + " · " : ""}${fmtInt(o.pos.size)}</em></span>`;
    }).join("") +
    (list.length > 2 ? `<span class="act" data-mk-all="1">draw all</span><span class="act" data-mk-all="0">none</span>` : "");
}

function seqLegend(ev, mode) {
  const pal = seqPalette(false), sw = (c, t) => `<span><i style="background:${c}"></i>${esc(t)}</span>`;
  const items = {
    depth: [`<span class="grad">1<i style="background:linear-gradient(90deg,${gradientOf(t => sequentialColor(0.3 + 0.7 * t)).join(",")})"></i>${Math.max(1, ...ev.depth)} <em>peptides over a residue</em></span>`],
    abundance: [`<span class="grad">low<i style="background:linear-gradient(90deg,${gradientOf(t => sequentialColor(0.25 + 0.75 * t)).join(",")})"></i>high <em>summed peptide abundance (log)</em></span>`],
    shared: [sw(pal.ok, "unique peptides only"), sw(pal.warn, "shared peptides only"), sw(pal.info, "both")],
    confidence: [`<span class="grad">q 1<i style="background:linear-gradient(90deg,${gradientOf(t => sequentialColor(0.25 + 0.75 * t)).join(",")})"></i>q 1e-8 <em>best peptide q-value</em></span>`],
    ptm: [sw(pal.ok, "site probability ≥ 0.99"), sw(pal.okSoft, "≥ 0.75"), sw(pal.warn, "≥ 0.5, or modified without a site"), sw(pal.bad, "below 0.5")],
    crosslinks: [sw(pal.accent2, "crosslink site (◆)"), sw(pal.accent, "crosslink within the protein (arc on the map)")],
  };
  return (items[mode] || []).join("") + `<span class="faint" style="cursor:default">◆ crosslink site · ● localized site · ○ on a peptide, and a line under its residue: a modification, in its colour below</span>`;
}

/* the view in `host`, with its colour mode, lanes switch, full-width and download buttons */
function renderSequenceView(host, id, full = false) {
  const inf = info(id), ev = proteinEvidence(id);
  if (!ev.seq) { host.innerHTML = `<p class="note">The page has no sequence for this protein (its FASTA was not readable when the page was made).</p>`; return; }
  host.innerHTML = `<div class="row" style="margin:6px 0 8px"><select class="input sm" data-a="mode">${SEQ_MODES.map(([k, l]) => `<option value="${k}"${k === SEQUI.mode ? " selected" : ""}>${esc(l)}</option>`).join("")}</select>
      <label class="check" style="font-size:12.5px"><input type="checkbox" data-a="lanes"${SEQUI.lanes ? " checked" : ""}> Peptides under the sequence</label>
      <span class="spacer"></span>${full ? "" : `<button class="btn sm" data-a="full">Full width</button>`}<button class="btn sm" data-a="svg" title="Download the view as SVG (white background)">${ICONS.download} SVG</button></div>
    <div class="seqview"></div><div class="legend seqlegend"></div><div class="legend seqmods"></div>
    <p class="note">${fmtInt(ev.peps.filter(p => !p.xl).length)} peptides${ev.peps.some(p => p.xl) ? ` and ${fmtInt(ev.peps.filter(p => p.xl).length)} crosslinked peptides` : ""} at 1% FDR on ${fmtInt(ev.seq.length)} residues${ev.sites.length ? `, ${fmtInt(ev.sites.length)} localized sites` : ""}${ev.links.length ? `, ${fmtInt(ev.links.length)} crosslinks` : ""}${ev.lanes > MAX_LANES && SEQUI.lanes ? `; ${MAX_LANES} peptide lanes shown (+n: more peptides there)` : ""}.</p>`;
  const view = host.querySelector(".seqview"), mods = host.querySelector(".seqmods");
  const draw = () => {
    const w = Math.max(320, view.clientWidth || host.clientWidth || 540);
    const r = sequenceSvg(id, w, SEQUI.mode);
    view.innerHTML = r.svg;
    host.querySelector(".seqlegend").innerHTML = seqLegend(ev, SEQUI.mode);
    mods.innerHTML = seqModsLegend(ev);
  };
  draw();
  onModsChange(host, draw);
  // the legend: a modification drawn or not, or all of this protein's
  const toggle = t => {
    if (t.dataset.mkAll != null) setModShown([...mods.querySelectorAll("[data-mk]")].map(x => x.dataset.mk), t.dataset.mkAll === "1");
    else { const e = modCatalog().byKey.get(t.dataset.mk); if (e) setModShown([e.key], !modShown(e)); }
  };
  mods.onclick = e => { const t = e.target.closest("[data-mk],[data-mk-all]"); if (t) toggle(t); };
  mods.onkeydown = e => { const t = e.target.closest("[data-mk]"); if (t && (e.key === "Enter" || e.key === " ")) { e.preventDefault(); toggle(t); } };
  host.querySelector('[data-a="mode"]').onchange = e => { SEQUI.mode = e.target.value; draw(); };
  host.querySelector('[data-a="lanes"]').onchange = e => { SEQUI.lanes = e.target.checked; draw(); };
  const fb = host.querySelector('[data-a="full"]');
  if (fb) fb.onclick = () => openSequenceDialog(id);
  host.querySelector('[data-a="svg"]').onclick = () => {
    const w = Math.max(640, view.clientWidth || 900), r = sequenceSvg(id, w, SEQUI.mode, { export: true });
    download(`${(inf.gene || accession(id)).replace(/[^\w.-]+/g, "_")}_sequence_${SEQUI.mode}.svg`, '<?xml version="1.0" encoding="UTF-8"?>\n' + r.svg, "image/svg+xml");
  };
  // hover and click
  view.addEventListener("mousemove", e => {
    const t = e.target, ds = t.dataset || {};
    if (ds.r != null) {
      const i = +ds.r, sites = ev.sites.filter(s => s.pos === i), links = ev.links.filter(l => l.from === i || l.to === i), peps = ev.peps.filter(p => p.start <= i && p.end > i);
      // the modifications on this residue: in how many of its peptides each
      const here = new Map();
      for (const p of peps) for (const e of new Set(p.mods.filter(m => m.pos === i).map(m => m.e))) here.set(e, (here.get(e) || 0) + 1);
      tip.show(`<b>${ev.seq[i]}${i + 1}</b> <span class="m">${fmtInt(peps.length)} peptide${peps.length === 1 ? "" : "s"}${peps.length ? `, ${peps.filter(p => p.shared).length} shared` : ""}</span>
        ${isNum(ev.bestQ[i]) ? `<br>best q ${fmtP(ev.bestQ[i])}` : ""}${ev.abundance[i] > 0 ? ` · abundance ${fmtSig(ev.abundance[i], 3)}` : ""}
        ${[...here].map(([e, k]) => `<br><span style="color:${modColor(e)}">■</span> ${esc(modLabel(e, ev.seq[i]))} <span class="m">in ${fmtInt(k)} of the ${fmtInt(peps.length)} peptides${modShown(e) ? "" : " (not drawn)"}</span>`).join("")}
        ${sites.map(s => `<br>site ${esc(s.e ? modLabel(s.e, s.residue) : s.mod)}: probability <b>${fmtNum(s.probability, 3)}</b>${isNum(s.q) ? `, localization q ${fmtP(s.q)}` : ""}`).join("")}
        ${links.map(l => `<br>crosslink to ${l.intra ? esc(inf.gene || "itself") + " " + esc(l.to === i ? (l.from + 1) : (l.to + 1)) : esc(geneOf(l.partner)) + " " + esc(l.partnerSite)} <span class="m">(q ${fmtP(l.q)}, ${fmtInt(l.csms)} CSMs)</span>`).join("")}`, e.clientX, e.clientY);
    } else if (ds.p != null) {
      const p = ev.peps.find(x => x.k === +ds.p);
      if (p && p.xl) tip.show(`<b>${esc(p.seq)}</b><br>${p.start + 1}–${p.end} · crosslinked in ${fmtInt(p.links)} crosslink${p.links === 1 ? "" : "s"} · ${fmtInt(p.psms)} CSMs · best q ${fmtP(p.q)}<br><span class="m">click to open its best crosslink</span>`, e.clientX, e.clientY);
      else if (p) tip.show(`${peptideHtml(p.peptide)}<br>${p.start + 1}–${p.end} · ${fmtInt(p.psms)} PSMs · q ${fmtP(p.q)}${isNum(p.abundance) ? ` · abundance ${fmtSig(p.abundance, 3)}` : ""}<br><span class="m">${p.shared ? `shared (${isNum(p.groups) && p.groups > 1 ? p.groups + " protein groups" : p.proteins + " proteins"})` : "unique to this protein"}${p.mods.length ? " · " + p.mods.map(m => esc(m.aa + (m.pos + 1) + " " + (m.e ? m.e.name : m.mod))).join(", ") : ""}</span><br><span class="m">click to open it</span>`, e.clientX, e.clientY);
    } else if (ds.s != null) {
      const s = ev.sites.find(x => x.pos === +ds.s);
      if (s) tip.show(`<b>${esc(s.residue)}${s.pos + 1}</b> ${esc(s.e ? modLabel(s.e, s.residue) : s.mod)}<br>probability ${fmtNum(s.probability, 3)}${isNum(s.q) ? ` · localization q ${fmtP(s.q)}` : ""}`, e.clientX, e.clientY);
    } else if (ds.x != null) {
      const l = ev.links.find(x => x.r === +ds.x);
      if (l) tip.show(`<b>${esc(inf.gene || accession(id))} ${esc(l.site)}</b> – ${l.intra ? esc(inf.gene || "") + " " + (l.to + 1) : `<b>${esc(geneOf(l.partner))}</b> ${esc(l.partnerSite)}`}<br><span class="m">${esc(l.type)} · q ${fmtP(l.q)} · ${fmtInt(l.csms)} CSMs · click to open</span>`, e.clientX, e.clientY);
    } else tip.hide();
  });
  view.addEventListener("mouseleave", () => tip.hide());
  view.addEventListener("click", e => {
    const ds = e.target.dataset || {};
    if (ds.p != null) { const p = ev.peps.find(x => x.k === +ds.p); if (p && p.xl) openCrosslink(p.r); else if (p) openPeptide(p.k); }
    else if (ds.x != null) openCrosslink(+ds.x);
  });
  if (!host._ro) { host._ro = new ResizeObserver(debounce(() => { if (host.isConnected && host._seqDraw) host._seqDraw(); }, 150)); host._ro.observe(host); }
}
function openSequenceDialog(id) {
  const inf = info(id);
  dialog(`<div class="dhead row" style="margin-bottom:6px"><h2 style="margin:0">${esc(inf.gene || entryName(id))} <span class="muted" style="font-weight:500">${esc(accession(id))}</span></h2><span class="spacer"></span><button class="btn sm icon ghost" data-a="close">${ICONS.close}</button></div>
    <p>${esc(inf.description)}${inf.organism ? " · " + esc(inf.organism) : ""}</p><div id="seqfull"></div>`, (d, close) => {
    d.style.width = "min(1500px, 94vw)";
    d.querySelector('[data-a="close"]').onclick = close;
    renderSequenceView(d.querySelector("#seqfull"), id, true);
  });
}
