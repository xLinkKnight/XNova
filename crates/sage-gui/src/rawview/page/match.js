"use strict";
// The Match card: one PSM or CSM in its raw data. Its precursor in the
// parent MS1 frame (with the averagine envelope and the isolation window),
// the XIC of its isotopes gated to its peak along 1/K0, the mobilogram with
// the Gaussian XNova fitted (start, end, FWHM), the annotated MS2, and the
// other spectra of the same peptide(s).

// isotopes in the logo's gradient, fuchsia to amber
const isoColor = (k) => ["ACCENT", "#fa3e52", "#ff6622", "#fc8a00", "#d9a400", "MUTED"][k % 6];

class MatchView {
  constructor(opts) {
    this.opts = opts; // {onShow(panel), onEvidence(file, scan), onSpectrum(precursor)}
    this.ms1 = new Plot($("m-ms1"), { xLabel: "m/z", yLabel: "intensity" });
    this.mob = new Plot($("m-mob"), { xLabel: "1/K0 (V·s/cm²)", yLabel: "intensity", formatX: (v) => fmt(v, 4) });
    this.xic = new Plot($("m-xic"), { xLabel: "RT (min)", yLabel: "intensity", formatX: (v) => fmt(v, 3) });
    this.ms2 = new Plot($("m-ms2"), { xLabel: "m/z", yLabel: "intensity" });
    // what-if: the same spectrum annotated with an edited peptide, mirrored under it (zooming together)
    this.mirror = new Plot($("m-mirror"), { xLabel: "m/z", yLabel: "intensity", invert: true });
    this.ms2.opts.onZoom = (v) => { if (this.mirror.data) { this.mirror.view = v.slice(); this.mirror.draw(); } };
    this.mirror.opts.onZoom = (v) => { if (this.ms2.data) { this.ms2.view = v.slice(); this.ms2.draw(); } };
    this.whatif = null;
    $("w-go").addEventListener("click", () => this.annotateWhatIf());
    $("w-proforma").addEventListener("keydown", (e) => { if (e.key === "Enter") this.annotateWhatIf(); });
    $("w-reset").addEventListener("click", () => { if (this.panel) this.startWhatIf(this.panel); });
    this.panel = null;
    this.request = null;
    $("m-model").addEventListener("change", () => this.reload());
    $("m-ppm").addEventListener("change", () => this.reload());
    $("m-show").addEventListener("click", () => { if (this.panel) this.opts.onShow(this.panel); });
    $("m-spectrum").addEventListener("click", () => { if (this.panel && this.panel.precursor) this.opts.onSpectrum(this.panel); });
  }

  async open(folderId, table, row) {
    this.retrace = null;
    this.request = { folderId, table, row };
    await this.reload();
  }

  async reload() {
    if (!this.request) return;
    // a spectrum traced by hand: annotated again (ion types), not a match's panels
    if (this.request.row < 0) { if (this.retrace) await this.retrace(); return; }
    const { folderId, table, row } = this.request;
    const card = $("match-card");
    card.classList.add("shown");
    $("m-title").textContent = "Reading the raw data…";
    $("m-facts").innerHTML = "";
    const token = (this.loading = {});
    try {
      const panel = await api(`results/${folderId}/panel?${query({ table, row, model: $("m-model").value, ppm: $("m-ppm").value })}`);
      if (token !== this.loading) return;
      if (panel.not_tims) {
        $("m-title").textContent = panel.not_tims + " is neither a timsTOF (.d) nor a Thermo (.raw) run, the runs the raw-data viewer reads.";
        $("m-facts").append(el("p", { class: "muted", text: "Its annotated spectrum is on XNova's Annotated spectra tab." }));
        for (const p of [this.ms1, this.mob, this.xic, this.ms2]) p.clear("");
        return;
      }
      if (panel.missing_run) {
        $("m-title").textContent = panel.missing_run + " was not found where the search read it.";
        if (EMBED) {
          // no Results card here: the folder picker from this card
          const note = el("p", { class: "muted", text: "Say which folder holds the runs now: XNova looks there, and in the folders inside it, for every run it did not find." });
          const locate = el("button", { class: "solid", text: "Locate runs…" });
          locate.onclick = async () => {
            locate.disabled = true;
            try {
              const info = await api(`results/${folderId}/locate`, { method: "POST", body: {} });
              if (!info.cancelled) { if (info.found) await this.reload(); else note.textContent = "No run of these results was found there."; }
            } catch (e) { note.textContent = e.message; }
            locate.disabled = false;
          };
          $("m-facts").append(note, locate);
        }
        else $("m-facts").append(el("p", { class: "muted", text: "Use “Locate runs…” in the Results card to say where the runs are now." }));
        for (const p of [this.ms1, this.mob, this.xic, this.ms2]) p.clear("");
        return;
      }
      this.panel = panel;
      this.render(panel);
    } catch (e) {
      if (token !== this.loading) return;
      $("m-title").textContent = e.message;
      for (const p of [this.ms1, this.mob, this.xic, this.ms2]) p.clear("");
    }
  }

  render(p) {
    const m = p.match;
    // in a results explorer: no mobilogram for a run without ion mobility
    if (EMBED) $("app").classList.toggle("nomob", !m.im);
    $("m-title").textContent = m.title;
    const pill = $("m-class");
    pill.textContent = m.class;
    pill.style.background = (ID_CLASSES.find((c) => c.label === m.class) || ID_CLASSES[0]).color;
    const facts = $("m-facts");
    facts.innerHTML = "";
    const fact = (label, value, tip) => facts.append(el("div", { title: tip || "" }, el("span", { text: label }), el("b", { text: value })));
    fact("Run", m.file);
    // a Thermo native id: its scan number (the whole id on hover)
    const thermo = /\bscan=\d+/.test(m.scan);
    fact(thermo ? "Scan" : "Precursor (scan)", thermo ? m.scan.replace(/^.*scan=/, "") : m.scan, thermo ? m.scan : "");
    fact("Charge", m.charge + "+");
    fact("RT", fmt(m.rt, 3) + " min");
    fact("m/z (exp. / calc.)", fmt(m.exp_mz, 4) + " / " + fmt(m.calc_mz, 4), "exp_mz: the precursor XNova searched; calc_mz: the match's");
    fact("Mass error", fmt(m.ppm, 2) + " ppm");
    if (m.instrument_mz) fact("Instrument m/z", fmt(m.instrument_mz, 4), "the precursor the instrument recorded");
    if (m.im) fact("1/K0", fmt(m.im, 4) + (m.im_start ? `  (${fmt(m.im_start, 3)}–${fmt(m.im_end, 3)})` : ""), "apex; in brackets the peak's start and end (centre ± 2 sigma)");
    if (m.im_fwhm) fact("1/K0 FWHM", fmt(m.im_fwhm, 4));
    if (m.ccs) fact("CCS", fmt(m.ccs, 1) + " Å²");
    fact("Score", fmt(m.score, 3));
    fact("Spectrum q", fmt(m.spectrum_q, 4));
    fact(m.kind === "Linear" ? "Peptide q" : "Crosslink q", fmt(m.q, 4));
    if (!m.target) fact("Decoy", "yes");
    if (m.proteins) facts.append(el("div", { class: "wide" }, el("span", { text: "Proteins" }), el("b", { text: m.proteins })));

    // MS1 precursor (Thermo: in a scan, no 1/K0 gate)
    $("m-ms1-head").textContent = p.ms1.gate || p.ms1.error ? "Precursor in its MS1 frame" : "Precursor in its MS1 scan";
    if (p.ms1.error) this.ms1.clear(p.ms1.error);
    else {
      const iso = p.ms1.isotopes;
      const z = m.charge || 1;
      const lo = m.exp_mz - 1.6 / Math.max(1, z) - 0.4, hi = iso[iso.length - 1].mz + 0.6;
      const spans = p.ms1.isolation ? [{ x0: p.ms1.isolation[0], x1: p.ms1.isolation[1], color: "MS2C/0.1" }] : [];
      this.ms1.set({
        x: [lo, hi],
        series: [
          { kind: "sticks", x: p.ms1.mz, y: p.ms1.intensity, color: "INK", label: p.ms1.gate ? "parent frame" : "parent scan" },
          { x: iso.map((i) => i.mz), y: iso.map((i) => i.theory), color: "ACCENT", dots: true, dash: [3, 3], width: 1, label: "averagine (scaled)" },
        ],
        marks: [{ x: m.exp_mz, color: "ACCENT", dash: [] }, { x: m.calc_mz, color: "#16a085" }].concat(m.instrument_mz ? [{ x: m.instrument_mz, color: "#999", dash: [2, 2] }] : []),
        spans,
      });
      // Thermo: a scan, and no 1/K0 gate
      $("m-ms1-note").textContent = (p.ms1.gate ? `Frame ${p.ms1.frame} (RT ${fmt(p.ms1.rt, 3)} min), 1/K0 ${fmt(p.ms1.gate[0], 3)}–${fmt(p.ms1.gate[1], 3)}` : `Scan ${p.ms1.frame} (RT ${fmt(p.ms1.rt, 3)} min)`) +
        (p.ms1.isolation ? `; isolation ${fmt(p.ms1.isolation[0], 2)}–${fmt(p.ms1.isolation[1], 2)} shaded` : "") +
        ". Blue line: exp. m/z; green dashed: calc. m/z" + (m.instrument_mz ? "; grey: instrument m/z." : ".");
    }

    // XIC of the isotopes
    if (p.xic.error) this.xic.clear(p.xic.error);
    else {
      const marks = p.xic.marks.map((k) => ({ x: k.rt, color: k.kind === "ms2" ? MS2C : OKC, dash: k.kind === "ms2" ? [] : [4, 3] }));
      if (p.xic.rt_predicted) marks.push({ x: p.xic.rt_predicted, color: "#999", dash: [2, 3] });
      const series = p.xic.series.map((y, k) => ({ x: p.xic.rt, y, color: isoColor(k), label: p.xic.labels[k], width: k ? 1 : 1.6 }));
      this.xic.set({ x: [p.xic.rt[0] ?? 0, p.xic.rt[p.xic.rt.length - 1] ?? 1], series, marks });
      const ids = p.xic.marks.filter((k) => k.kind === "id").length;
      $("m-xic-note").textContent = `Isotopes ±${$("m-ppm").value} ppm` + (p.xic.gate ? `, 1/K0 ${fmt(p.xic.gate[0], 3)}–${fmt(p.xic.gate[1], 3)}` : "") + ". Orange: MS2 of this precursor" +
        (ids ? `; green: ${ids} other spectra of the same match in this run` : "") + (p.xic.rt_predicted ? "; grey: predicted RT" : "") + ".";
    }

    // mobilogram with the fitted peak
    if (p.mobilogram.error) this.mob.clear(p.mobilogram.error);
    else {
      const mo = p.mobilogram;
      const series = [{ x: mo.im, y: mo.y, color: "INK", label: "parent frame", fill: "INK/0.06" }];
      const spans = [];
      if (mo.gauss) {
        series.push({ x: mo.im, y: mo.gauss.y, color: "ACCENT", dash: [4, 3], label: "fitted Gaussian", width: 1.5 });
        spans.push({ x0: mo.gauss.start, x1: mo.gauss.end, color: "ACCENT/0.1" });
      }
      this.mob.set({ x: [mo.im[0], mo.im[mo.im.length - 1]], series, spans, marks: [{ x: mo.apex, color: "MS2C", dash: [] }] });
      $("m-mob-note").textContent = mo.gauss
        ? `Centre ${fmt(mo.gauss.centre, 4)}, FWHM ${fmt(mo.gauss.fwhm, 4)}; start–end shaded (centre ± 2 sigma). Orange: apex.`
        : "No peak width for this precursor (too few ion events). Orange: apex.";
    }

    // annotated MS2
    if (p.ms2.error && !p.ms2.peaks) this.ms2.clear(p.ms2.error);
    else {
      const pk = p.ms2.peaks;
      const x = pk.map((q) => q[0]), y = pk.map((q) => q[1]);
      const colors = pk.map((q) => (q[3] ? seriesColor(q[3]) : "#b4b4b4"));
      const labels = pk.map((q) => q[2]);
      const texts = pk.filter((q) => q[2]).map((q) => ({ x: q[0], y: q[1], text: q[2].split(", ")[0], color: seriesColor(q[3]) }));
      const top = Math.max(...x, 100);
      this.ms2.set({
        x: [0, top * 1.04],
        series: [{ kind: "sticks", x, y, colors, labels }],
        texts,
        marks: p.ms2.precursor_mz ? [{ x: p.ms2.precursor_mz, color: "MS2C", dash: [5, 4] }] : [],
      });
      $("m-ms2-note").textContent = p.ms2.error ? p.ms2.error
        : `${fmtInt(p.ms2.explained_peaks)} of ${fmtInt(pk.length)} peaks explained (${fmt(p.ms2.explained_intensity * 100, 1)}% of the intensity). ${p.ms2.proforma}`;
    }

    this.startWhatIf(p);

    // other spectra of the same match
    const ev = $("m-evidence");
    ev.innerHTML = "";
    const head = el("tr", {}, ["Run", "Scan", "RT (min)", "1/K0", "z", "Score", "Spectrum q", "q"].map((h) => el("th", { text: h })));
    const tbody = el("tbody");
    for (const e of p.evidence) {
      tbody.append(el("tr", { class: e.this ? "this" : "", onclick: () => !e.this && this.opts.onEvidence(e.file, e.scan) },
        // a Thermo native id shows as its scan number
        el("td", { text: e.file }), el("td", { text: String(e.scan).replace(/^.*scan=/, ""), title: e.scan }), el("td", { text: fmt(e.rt, 3) }), el("td", { text: fmt(e.im, 4) }),
        el("td", { text: e.charge }), el("td", { text: fmt(e.score, 3) }), el("td", { text: fmt(e.spectrum_q, 4) }), el("td", { text: fmt(e.q, 4) })));
    }
    ev.append(el("thead", {}, head), tbody);
    $("m-evidence-note").textContent = p.evidence.length
      ? `${p.evidence.length} target spectra of the same ${m.kind === "Linear" ? "peptide" : "peptides"} in the results (best first); click one to open it.`
      : "";
  }

  // ---- what-if ----
  startWhatIf(p) {
    const box = document.querySelector(".m-whatif");
    const linear = p.match.kind === "Linear" && p.ms2 && p.ms2.proforma && !p.ms2.error;
    box.classList.toggle("off", !linear);
    if (!linear) return;
    this.whatif = { pick: -1 };
    $("w-proforma").value = p.ms2.proforma;
    $("w-charge").value = p.match.charge;
    this.drawSequence();
    this.mirror.clear("Edit the peptide (or click a modified residue, then another one), then Annotate.");
    $("w-note").textContent = "";
  }

  // ProForma, simply: an N-terminal [mod]-, residues with their [mods], a C-terminal -[mod]
  parseProforma(text) {
    const out = { nterm: "", res: [], cterm: "" };
    let t = text.trim();
    const n = t.match(/^((?:\[[^\]]+\])+)-/);
    if (n) { out.nterm = n[1]; t = t.slice(n[0].length); }
    const c = t.match(/-((?:\[[^\]]+\])+)$/);
    if (c) { out.cterm = c[1]; t = t.slice(0, -c[0].length); }
    const re = /([A-Z])((?:\[[^\]]+\])*)/g;
    let m;
    while ((m = re.exec(t))) out.res.push({ aa: m[1], mods: m[2] || "" });
    return out;
  }

  joinProforma(p) {
    return (p.nterm ? p.nterm + "-" : "") + p.res.map((r) => r.aa + r.mods).join("") + (p.cterm ? "-" + p.cterm : "");
  }

  drawSequence() {
    const host = $("w-seq");
    host.innerHTML = "";
    const p = this.parseProforma($("w-proforma").value);
    if (!p.res.length || /\/\//.test($("w-proforma").value)) return;
    p.res.forEach((r, i) => {
      const b = el("b", { class: (r.mods ? "mod" : "") + (i === this.whatif.pick ? " pick" : ""), title: r.aa + (i + 1) + (r.mods ? " " + r.mods : ""), text: r.aa });
      b.onclick = () => {
        const w = this.whatif;
        if (w.pick < 0) { if (r.mods) { w.pick = i; this.drawSequence(); } return; }
        if (w.pick === i) { w.pick = -1; this.drawSequence(); return; }
        // the picked residue's modifications move here
        p.res[i].mods += p.res[w.pick].mods;
        p.res[w.pick].mods = "";
        w.pick = -1;
        $("w-proforma").value = this.joinProforma(p);
        this.drawSequence();
        this.annotateWhatIf();
      };
      host.append(b);
    });
  }

  async annotateWhatIf() {
    const p = this.panel;
    if (!p || !this.request) return;
    const proforma = $("w-proforma").value.trim(), charge = parseInt($("w-charge").value, 10) || p.match.charge;
    if (!proforma) return;
    this.drawSequence();
    $("w-note").textContent = "Annotating…";
    try {
      const a = await api(`results/${this.request.folderId}/annotate?${query({ file: p.match.file, scan: p.match.scan, proforma, charge, model: $("m-model").value })}`);
      const pk = a.peaks;
      const x = pk.map((q) => q[0]), y = pk.map((q) => q[1]);
      const colors = pk.map((q) => (q[3] ? seriesColor(q[3]) : "#b4b4b4"));
      const texts = pk.filter((q) => q[2]).map((q) => ({ x: q[0], y: q[1], text: q[2].split(", ")[0], color: seriesColor(q[3]) }));
      const range = this.ms2.data ? this.ms2.data.x.slice() : [0, Math.max(...x, 100) * 1.04];
      this.mirror.set({ x: range, series: [{ kind: "sticks", x, y, colors, labels: pk.map((q) => q[2]) }], texts,
        marks: a.precursor_mz ? [{ x: a.precursor_mz, color: "MS2C", dash: [5, 4] }] : [] });
      if (this.ms2.view) { this.mirror.view = this.ms2.view.slice(); this.mirror.draw(); }
      const o = p.ms2;
      $("w-note").textContent = `${fmtInt(a.explained_peaks)} of ${fmtInt(pk.length)} peaks explained (${fmt(a.explained_intensity * 100, 1)}% of the intensity) by ${a.proforma}, ${charge}+; ` +
        `the match: ${fmtInt(o.explained_peaks)} (${fmt(o.explained_intensity * 100, 1)}%). Only the annotation changes: the results do not.`;
    } catch (e) {
      this.mirror.clear("");
      $("w-note").textContent = e.message;
    }
  }
}
