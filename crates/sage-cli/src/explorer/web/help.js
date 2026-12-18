/* Help on the cards: a "?" by a card's title says what it shows and where its
   numbers come from (added after each page is drawn). */
const HELP = {
  "Overview": "The experiment at a glance: runs, the identifications at 1% FDR (PSMs, peptides, protein groups; crosslinks), the quantities and the first comparison. Every number comes from the results folder's tables.",
  "QC over acquisition time": "One metric per run, the runs placed by when they were measured (or their order). The band is the runs' median ± 2 robust SD (1.4826 × MAD of the runs used); points outside it are named under What stands out.",
  "What stands out": "Runs unlike the others: robust z beyond 3.5 against the runs used, drifts over the acquisition sequence (Spearman's ρ, p < 0.01), and outliers within a condition (Dixon's Q for 3 to 10 samples, Grubbs above).",
  "Needs attention": "The same checks as the QC page's What stands out: runs unlike the others, drifts, and outliers within a condition.",
  "MS1 total ion current": "Each run's MS1 ion current over its retention time, from the raw files (Thermo .raw, Bruker .d), coloured by condition.",
  "Every metric, every run": "The robust z of every QC metric of every run against the runs used: red above the median, blue below. Runs in acquisition order.",
  "Runs": "Every run with its QC metrics: from the spectrum files (time, instrument, spectra, injection times, ion current) and the results (identifications, mass errors, retention-time shift, peak widths, match-between-runs).",
  "Design": "Samples and their conditions, replicates and batches. Changing them changes every statistic at once; the changes are kept in this browser and export as design.tsv.",
  "Instrument and methods": "The LC and MS methods read from the Thermo raw files (gradient, flow, column oven; resolutions, AGC targets, injection times, isolation windows, collision energies).",
  "Search settings": "The settings of the search, from results.json.",
  "Comparisons": "Each comparison: its two sides (conditions), test, correction, values needed per side, imputation and normalization. limma's moderated t (Smyth 2004) is fitted to the two sides; its prior (d0, s0) is shown under the volcano plot.",
  "Results": "The comparison's rows: log2 fold change (mean log2 of side A minus side B), p, q (the correction chosen) and the call at the cut-offs. Profiles plots the first 20 rows shown across the samples.",
  "Ratios": "The distribution of the log2 fold changes, by organism when the proteins come from several (an expected-ratio benchmark shows its organisms' shifts here).",
  "Across conditions": "One-way ANOVA (or Kruskal-Wallis) across every condition with replicates: rows that differ anywhere.",
  "Principal components": "PCA of the rows measured in every sample used (centred; scaled when asked), with 95% ellipses per condition.",
  "Multidimensional scaling": "As limma's plotMDS: each pair of samples' distance is the root mean square of their 500 largest log2 differences (rows measured in every sample used), placed in two dimensions by classical scaling (cmdscale). Checked against limma 3.58.",
  "Sample correlation": "Pearson or Spearman correlation of every pair of samples over the rows both measured, clustered or in condition order.",
  "Clustered heat map": "The most variable (or most changed) rows, z-scored per row, clustered (average linkage, correlation distance).",
  "Per sample": "Each sample's log2 values: violins or boxes. Shifted medians call for normalization.",
  "Coefficient of variation": "Each condition's CV of the linear values per row (replicates' spread): lower is more reproducible.",
  "Completeness": "How many rows each sample measured.",
  "Overlap between conditions": "Rows measured in at least half of a condition's samples, and how the conditions share them (Venn diagram, or UpSet plot beyond three).",
  "Pathway enrichment": "The Gene Ontology of 25 organisms, which XNova brings (GO Consortium release 2026-08-05, CC BY 4.0; annotations climbed up is_a and part_of), or gene sets from GMT files (imported into this browser, or beside XNova). With GO, only the proteins of the file's organism are tested (by UniProt species code or OS= name), found by accession, else by gene name; the page starts with the organism most proteins are of. GO's aspects (biological process, molecular function, cellular component) are tested apart, each against the tested genes it annotates, with its own q-values. Over-representation: hypergeometric test of the changed genes among the tested ones that the sets name (one-sided p, Benjamini-Hochberg q, odds ratio). Ranked: 1D annotation enrichment (Cox & Mann 2012), Mann-Whitney U on the fold-change ranks, score from -1 to 1. Checked against R's phyper and wilcox.test.",
  "Top gene sets": "The 25 gene sets with the lowest p: odds ratio (or score) across, dot size the genes picked, accent where q passes.",
  "Gene sets": "Every gene set tested; click one for its genes, their fold changes and their proteins.",
  "The search's steps": "The search's time line from its log in the results folder (sage-gui's xnova_log, or search.log).",
  "Scores": "The score XNova ranks matches by (Sage's discriminant score after rescoring, else the hyperscore), for the rank-1 targets and decoys. Targets beyond the decoys' range are the confident identifications.",
  "Precursor mass error": "The precursor mass error (ppm) of the targets at 1% FDR: it should be narrow and centred near 0 (after the search's recalibration, when it ran).",
  "Mass error per run": "Each run's median mass error ± MAD (× 1.4826) of the targets at 1%, precursor or fragments: a run off the others was measured off calibration.",
  "Mass error against m/z": "The targets' precursor mass error against their m/z (log density): a slope means a calibration error that grows with m/z.",
  "Identifications in RT × m/z": "Where the targets at 1% eluted and at what m/z, every run together (log density): the gradient's use, and gaps.",
  "Charges, lengths, missed cleavages": "The targets at 1% by precursor charge, peptide length and missed cleavages.",
  "Trace a peptide": "Any peptide, written in ProForma with every modification: its m/z at the charge, the XIC of its first three isotopes (± ppm) over every whole run, its apex, and the MS2 spectra that isolated it; the one nearest the apex is annotated below. Nothing changes the results.",
  "Diagnostic ions in a run": "Every MS2 spectrum of a run (as the search read it): the most intense peak within ± ppm of each ion. Oxonium ions mark glycopeptides, reporter ions labelled peptides, immonium ions some modifications.",
  "Spectra": "The peptide's PSMs (or the crosslink's CSMs) in every run, rank 1, any q-value: a click shows the match in its raw data, through XNova.",
};
function addHelp(root) {
  root.querySelectorAll(".card .head h2, .pagehead h1").forEach(h => {
    const key = h.textContent.trim(), text = HELP[key];
    if (!text || h.parentElement.querySelector(":scope > .helpq")) return;
    const b = el("button", { class: "helpq", title: "What this shows", type: "button" }, "?");
    b.onclick = ev => { ev.stopPropagation(); showHelp(b, key, text); };
    h.insertAdjacentElement("afterend", b);
  });
}
function showHelp(anchor, title, text) {
  document.querySelectorAll(".helppop").forEach(p => p.remove());
  const pop = el("div", { class: "helppop glass", role: "dialog" }, `<b>${esc(title)}</b><p>${esc(text)}</p>`);
  document.body.appendChild(pop);
  const r = anchor.getBoundingClientRect();
  pop.style.left = Math.min(window.innerWidth - pop.offsetWidth - 12, Math.max(12, r.left - 20)) + "px";
  pop.style.top = Math.min(window.innerHeight - pop.offsetHeight - 12, r.bottom + 8) + "px";
  const off = ev => { if (!pop.contains(ev.target)) { pop.remove(); document.removeEventListener("mousedown", off, true); } };
  setTimeout(() => document.addEventListener("mousedown", off, true), 0);
}
/* a figure in a window of its own (as large as that window) */
function popOutFigure(fig) {
  const { svg } = fig.svgText();
  const w = window.open("", "_blank", "width=1200,height=800");
  if (!w) { toast("The browser blocked the new window."); return; }
  const bg = getComputedStyle(document.body).getPropertyValue("--solid").trim() || "#fff";
  w.document.write(`<!doctype html><title>${esc(String(fig.style().title || (fig.spec && fig.spec.title) || "Figure"))}</title><style>html,body{margin:0;height:100%;background:${bg}}svg{width:100%;height:100%;display:block}</style>${svg.replace("<svg ", '<svg preserveAspectRatio="xMidYMid meet" ')}`);
  w.document.close();
}
