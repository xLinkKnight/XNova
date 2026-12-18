<!-- nav -->
[Guide](README.md) · [Walkthrough](walkthrough.md) · [Files](files.md) · [Database & enzyme](database.md) · [Modifications](modifications.md) · [Tolerances & spectra](spectra.md) · [Scoring & output](scoring.md) · [Crosslinking](crosslinking.md) · [Quantification](quantification.md) · [Design](design.md) · [Progress](progress.md) · [Annotated spectra](annotated-spectra.md) · [Raw-data viewer](raw-data-viewer.md) · **Results explorer** · [What XNova does](features.md) · [Benchmarks](benchmark.md)
<!-- /nav -->

# Results explorer

`explorer.html` in the results folder: one page that holds the search's results and opens in any recent web browser (Chrome or Edge 80, Firefox 113, Safari 16.4 or later), offline and without XNova. Every search writes it; it takes a second or a few. Send the file to someone and they see what you see: it holds the results' tables, not the spectra. Opened from XNova, it also shows every peptide's and crosslink's [spectra](#spectra) in their raw data.

Beside it, the `explorer` folder holds the same tables as [Parquet files](#the-tables-as-parquet-delta-lake), for Python, R, DuckDB or Spark. A very large experiment's page reads its quantities from there instead of holding them (see [Large experiments](#large-experiments)).

<p align="center">
  <a href="images/explorer-overview.png?raw=true"><img src="images/explorer-overview.png" alt="The results explorer's Overview for the label-free example of the walkthrough: the runs, identifications and quantities, PSMs per run over acquisition time, what needs attention, a volcano plot and the samples' PCA"></a>
</p>

The [walkthrough](walkthrough.md) uses it step by step on a label-free experiment, from the search to its statistics.

## Opening it

- **sage-gui**: **Open results explorer**, under the results on the Progress tab and in the bar at the bottom of the window. For a folder searched before the explorer existed, or searched again since, XNova writes it first. XNova serves the page from this computer (`http://127.0.0.1:47913`; another port if that one is taken), which lets it show the [spectra](#spectra): keep XNova open while you use it.
- **The file**: double-click `explorer.html` in the results folder. Everything but the spectra.

Your changes (the design, comparisons, figures) are kept by the browser for the page's address: the page served by XNova and the double-clicked file each keep their own.
- **The command line**: `sage --explorer <results folder>` writes it for a folder searched before, from its `results.json` and tables. `--no-explorer`, or `"write_explorer": false` in the settings, leaves it out of a search.

## Pages

| Page | What it shows |
|---|---|
| Overview | the experiment at a glance: runs, identifications, quantities, the runs over acquisition time, what needs attention, the first comparison's volcano plot and the samples' PCA |
| Experiment | as compact tables: when and on what the runs were measured, the **LC method** (system, gradient as a chart, flow, column oven) and the **MS method** (resolutions, AGC targets, injection times, scan ranges, isolation windows, collision energies, top N, dynamic exclusion; a column per scan type) read from the Thermo files, and the search settings; then the **design** |
| QC over time | one metric at a time over each run's acquisition time (identifications, identification rate, MS1 and MS2 spectra, TIC, injection times, mass errors, retention-time shift, peak width, quantified precursors, match-between-runs, missed cleavages, charges), each run's MS1 TIC, a heat map of every metric for every run, a table of the runs, and the [search's diagnostics](#search-diagnostics) |
| Proteins, Peptides, Crosslinks | the identifications at 1% FDR with search and filters, and [which of them the quantification used](#what-the-quantification-used); a row opens its details at the bottom of the window: each sample's value by condition, its comparisons, a protein's [sequence view](#sequence-view), and a peptide's PSMs or a crosslink's CSMs with their [spectra](#spectra) and [chromatograms across runs](#chromatograms-across-runs) |
| Trace | (when XNova opens the page) [any peptide traced by hand](#trace) in every run, and diagnostic ions in every MS2 spectrum of a run |
| Comparisons | the comparisons you choose: a volcano plot, the results table, the ratios' distribution (by organism when there are several) and one-way ANOVA or Kruskal-Wallis across conditions |
| Multivariate | PCA (scores with 95% ellipses per condition, loadings, variance), multidimensional scaling as limma's plotMDS, the samples' correlation (Pearson or Spearman, clustered) and a clustered heat map of the most variable or most changed rows |
| Distributions | each sample's values (violins or boxes; for hundreds of samples, each condition pooled and each sample's median and quartiles), the coefficient of variation per condition, how many rows each sample measured, and the overlap between conditions (Venn diagram, or UpSet plot beyond three) |
| Pathways | [pathway enrichment](#pathway-enrichment) of a comparison, offline: the [Gene Ontology](#gene-ontology-biological-process-molecular-function-cellular-component) of 25 organisms, which XNova brings, its three aspects apart, or gene sets you give it |

Every figure follows the mouse: hover for values, click a point for its details, and on the volcano plot drag a rectangle to pick several (the table below then shows them; **Profiles** plots up to 20 of them across the samples, or as condition means ± SD). Search everything from the box at the top (press `/`): proteins, genes, peptides, crosslinks, runs, samples and conditions. A **?** by a card's title says what it shows and where its numbers come from.

## Tables and panels

A table's columns are as wide as their titles at first. Drag a column's title to move the column, and the title's right edge to make it wider or narrower (double-click the edge: as wide as its values). Right-click the titles, or click **Columns** (⚙) at the table's foot, to show or hide columns, show them all again, or reset the table. Each table keeps its columns with the page's other changes (and in a [saved view](#the-view-as-a-file-and-printing)).

A protein's, peptide's, crosslink's, run's, sample's or gene set's details open in a panel at the bottom of the window, their sections side by side, the page still above it; the row clicked is scrolled clear of the panel.

**Back and forward** (the browser's buttons, a mouse's side buttons, or Alt+← and Alt+→) step through the pages and the details you opened, as through web pages: open a protein, click a peptide in its sequence view, and back shows the protein again, scrolled where you left it; forward, the peptide. The spectrum window is a step too (back closes it), and closing details that you opened from the page itself is a step back, so that forward opens them again. The steps last while the page is open (after a reload, back to an earlier view closes the panel).

<p align="center">
  <a href="images/explorer-details.png?raw=true"><img src="images/explorer-details.png" alt="The Proteins page of the walkthrough's experiment with GAPDH's details in the panel at the bottom of the window: its q-value, peptides, PSMs, coverage, length, molecular weight, pI and theoretical peptides, its peptides along the protein, its values in H and HY, and the start of its sequence view"></a>
</p>
 Drag the panel's top edge to make it taller or shorter (double-click: half the window); × or Esc closes it. The side panel's right edge, the spectrum window's split between its list and the spectrum, the figure editor's left edge and the Trace page's spectrum (its bottom right corner) can be dragged too. The browser keeps these sizes for every experiment.

### What the protein and peptide tables compute

Besides the search's own numbers, the **Proteins** table gives, for each protein group's first protein:

- **MW (kDa)**: its molecular weight, from its sequence in the search's FASTA: [ExPASy's](https://web.expasy.org/compute_pi/) average residue masses and a water, without modifications, as UniProt gives a protein's mass (the same to the dalton for the seven human proteins checked, among them TP53, 43,653 Da, and albumin, 69,367 Da);
- **pI**: the pH at which its sequence carries no net charge, by Bjellqvist's pK values, as ExPASy's Compute pI/Mw uses them (Bjellqvist, B. et al. *Electrophoresis* 1993, 14 (10), 1023–1031, [doi:10.1002/elps.11501401163](https://doi.org/10.1002/elps.11501401163)): ubiquitin 6.56, calmodulin 4.09;
- **Theoretical peptides**: its peptides by the search's enzyme with no missed cleavage, of the search's peptide lengths, each sequence once (what iBAQ divides a protein's intensity by; none for a non-specific search).

The **Peptides** table gives each peptide's **Residues**, and how many of its modifications are **Fixed mods** (where the search's static modifications sit, such as Carbamidomethyl (C)) and **Variable mods** (every other one, a crosslinker's monolink among them; SILAC labels and labelled proteins' labels count as neither). A protein's details show its MW, pI and theoretical peptides too. A column's title says, on hover, how it is made; **Columns** hides the ones you do not need. The [Parquet tables](#the-tables-as-parquet-delta-lake) hold them as `mw`, `pi`, `theoretical_peptides`, `length`, `variable_mods` and `fixed_mods`.

## Spectra

When XNova opens the page, the details of a peptide or a crosslink end with its **Spectra**: every rank-1 match of it in the search, best first (the lowest spectrum q-value, then the highest score), whatever its q-value (those above 1% faded). Each row gives the run's sample (in its condition's colour; its file on hover), the scan, charge, retention time, precursor mass error, score and spectrum q-value, and for a quantified search whether the quantification used it (**Quant**, see [below](#what-the-quantification-used)). A crosslink's list holds the CSMs of the same two peptides linked at the same residues, whichever peptide came first, as `crosslinks_unique.csv` counts them; a loop-link's, its own. Quantified rows that name a peptide or a residue pair have the same list. **CSV** saves it.

**Best spectrum**, or a click on a row, opens the spectrum window: the list on the left, and on the right the match in its raw data, as the [raw-data viewer](raw-data-viewer.md) draws it:

- the **MS2, annotated** with the fragment ions of the match (a crosslink's two peptides apart), and how many peaks and how much of the intensity they explain;
- the **precursor** in its MS1 scan (timsTOF: its frame, within its ion mobility peak), with the isotope envelope expected for its mass and the isolation window;
- the **chromatogram of its isotopes**, with the MS2 of this precursor and the other spectra of the same match in that run marked;
- for timsTOF runs, the **mobilogram** with the Gaussian fitted to its ion mobility peak.

↑ and ↓ (or the buttons) step through the list; Esc closes the window.


## Chromatograms across runs

**Across runs** (beside **Best spectrum**, and in the spectrum window) traces the best match's precursor (its charge and m/z; timsTOF: within 0.05 1/K0 of its ion mobility) in every run over one window of retention time: its first three isotopes, ± 15 ppm. A tile per run, in the design's order, marks where the run identified it (▼) and, for a label-free search, the peak the quantification took (shaded, its apex dashed), with **MS2** when the run identified it and **MBR** when the peak was matched between runs (from `lfq_long.tsv`). A table gives each run's intensity, apex, matches and peak q-value. A peak in a run that did not identify it, or a matched-between-runs value without a peak, is where label-free quantification is checked. A tile with matches opens its best spectrum. The first time, XNova opens each run (a second or two each: 12 Thermo runs in 8 s).

<p align="center">
  <a href="images/explorer-runs.png?raw=true"><img src="images/explorer-runs.png" alt="The spectrum window across runs for a GAPDH peptide of the walkthrough's experiment: a chromatogram tile per run with its quantified peak, MS2 or MBR, and a table of the runs' intensities"></a>
</p> The ion types (CID/HCD, EThcD, ETD, EAD) and the isotopes' m/z window can be changed, every panel saves as SVG, PDF or PNG, and **Open in the raw-data viewer** shows the match in the whole viewer (its run's heat maps, spectra and results table).

### What the quantification used

**Quant** marks, in a spectra list, the matches the quantification used (✓), or says why not:

- **Label-free**: a PSM counts when its spectrum and peptide q-values are within the quantification's cut-off (`peptide_q_value`, 1% by default); a CSM, when its crosslink q-value is. In each run, the precursor's peak is traced at the median retention time (and, for timsTOF, ion mobility) of that run's counted PSMs, so no single PSM is "the" one: all the ✓ ones of a run placed its peak.
- **TMT**: TMT-Integrator's verdict on the PSM (`tmt_psms.tsv`): used, or why not (not the best PSM of its peptide in the run, purity, low intensity, excluded protein, probability).

The **Peptides** page's **Quant** marks a peptide counted in a protein's quantity: label-free, a peptide with an intensity in `combined_peptide.tsv`, for its razor protein, its unique protein, or every protein it maps to, as the search's protein uniqueness setting says; TMT, a peptide with a PSM TMT-Integrator used. A protein's own peptide list marks the peptides counted for that protein (a shared peptide counts for its razor protein only, by default), and the **Crosslinks** page's **Quantified** column how many samples quantified its residue pair.

XNova reads the search's matches when the first list is asked for (a few seconds for a large search: 2 s for the 660,445 PSMs of the walkthrough's experiment), and each run where the search read it. A run moved since is marked ⚠; **Locate runs…** in the spectrum window asks for the folder that holds the runs now. The raw-data viewer reads Thermo `.raw` files and timsTOF `.d` folders, not mzML.

## The design: changing conditions and leaving samples out

The Experiment page's **Design** holds every sample with its condition, replicate and batch, as the search had them. Change them there and every statistic, figure and QC check follows at once:

- **Conditions**: rename one by clicking its name (a name already in use merges the two), recolour it (every figure uses its colour), drag to reorder, or add one. A sample's condition is a menu in its row.
- **Use**: switch a sample off to leave it out of the statistics. Runs flagged on the QC page and samples clicked in the PCA can be left out from there too.
- **Several at once**: click rows (Shift-click for a range) or select the ones a filter shows, then set their condition, use them or leave them out, or number their replicates.
- **Assign from names**: each sample's condition from a part of its name or its file's name (the part between separators, counted from either end), or from a regular expression's first group, with a preview.
- **Import a sample sheet**: a CSV or TSV file with a sample or file column and a condition column (replicate and batch columns too, if it has them).
- **Export design.tsv**: the design as XNova's `design.tsv`, samples left out as excluded runs (TMT: empty channels). Load it on the [Design](design.md) tab to search or quantify with it.
- **Reset** goes back to the search's design.

The changes are kept in the browser, for this results folder, and come back when the page is opened again. The quantities are the search's: leaving a sample out takes it out of the statistics, not out of the quantification (MaxLFQ, normalization and match-between-runs used it); to quantify without it, search again with the exported design.

## Sequence view

A protein's details show its sequence with every peptide, modification site and crosslink mapped onto it: a strip of the whole protein (crosslinks as arcs between their residues, or ticks to other proteins), the residues in blocks of ten, numbered as UniProt numbers them (each line's first residue at its start, every tenth residue's number above it), and the peptides in lanes under them. Colour the residues by:

| Colour by | What it shows |
|---|---|
| Coverage | how many peptides cover each residue |
| Abundance | the summed intensity of the peptides covering it (log scale) |
| Unique or shared | residues covered only by peptides unique to the protein, only by shared ones, or both |
| Confidence | the best q-value of a peptide covering it |
| PTM localization | each modified site by its localization probability (from `sites.tsv`, or from `lfq_sites.tsv`), with the mass shift and the best score |
| Crosslinks | each crosslinked residue by its number of crosslinks and their best q-value; the crosslinked peptides in lanes of their own |

Hover a residue, site or peptide for its values; click a peptide or a crosslink to open it. **Full width** shows the sequence across the window, and the view downloads as SVG. A crosslink's details open its proteins' sequence views coloured by crosslinks.

Each modification has a colour of its own: a line under the residues it is on, and a ring where it sits on a peptide's lane. The **Modifications** legend under the view names the protein's modifications (by their usual names, such as Oxidation (M), Acetyl (Protein N-term) or Carbamidomethyl (C), else by the name or mass the search gave them), says which are fixed or labels, and on how many residues each is. Click one to draw it or not, or **draw all** / **none**. At first the variable modifications are drawn, and the fixed ones and labels are not. The choice holds for every protein (the ticks of the coverage bar above the view too) while the browser tab is open, and the SVG download draws the same modifications and names them under the sequence.

## Comparisons

Pick the conditions on each side (several on one side are pooled), and for each comparison:

| Setting | Choices |
|---|---|
| Quantities | each matrix the results have: label-free proteins (MaxLFQ and summed intensities) and modified peptides, TMT proteins and genes, SILAC ratios, crosslink residue pairs and protein pairs |
| Test | Welch's t-test (default), Student's t-test, limma's moderated t-test, a paired t-test or limma's moderated paired t-test (samples paired by replicate number), Mann-Whitney U |
| Correction | Benjamini-Hochberg (FDR, default), Bonferroni, none |
| Values per side | how many measured values each side needs for a row to be tested (default 2) |
| Missing values | none (default: only the values measured are tested), half the row's minimum, drawn from a down-shifted normal distribution (Perseus: 1.8 SD down, 0.3 SD wide), MinProb (imputeLCMD: each sample's 1% quantile, the rows' median SD), or k nearest neighbours (impute: the mean of the 10 rows nearest over the samples measured; rows missing in more than half the samples take each sample's mean) |
| Normalization | as quantified (default), each sample's median moved to the samples' mean median, quantile normalization (preprocessCore), or variance-stabilizing normalization (vsn, intensities only) |
| Cut-offs | the smallest absolute log2 fold change and the largest q-value (or p-value) of a change |

The fold change is the difference of the two sides' mean log2 values (the ratio of their geometric means). **Each against...** adds a comparison of every condition against one; **All pairs** adds every pair.

The statistics are the published methods, written in the page and checked against R on the walkthrough's experiment (PRIDE PXD014415, MaxLFQ proteins, HY vs H):

| Method | As | Checked against | Largest difference |
|---|---|---|---|
| Moderated t-test | limma's lmFit and eBayes (Smyth 2004; the prior's fitFDist, as limma 3.58), fitted to the two sides | limma 3.58.1 | prior d0 2.8529 and s0² 0.006734 alike; p-values within 0.03% (3,645 proteins) |
| Moderated paired t-test | limma on the replicates' differences | limma 3.58.1 | p-values within 0.02% (3,578 proteins) |
| Variance-stabilizing normalization | vsn's vsn2 and justvsn (Huber et al. 2002): its start, trimming (90% of five slices, all of the lowest) and stopping | vsn 3.70.0 | 0.0002 log2 (45,379 values) |
| Quantile normalization | preprocessCore's normalize.quantiles | preprocessCore 1.64 | identical but for 100 of 36,840 values that tie in the page's precision (they share their targets' mean; up to 0.006 log2) |
| Multidimensional scaling | limma's plotMDS (the 500 largest log2 differences of each pair, cmdscale) | limma 3.58.1 | coordinates within 0.00005 |

The page keeps values in 32-bit precision, hence the small differences. A row with missing values is fitted on the values it has, as limma does (with its own residual degrees of freedom).

**Derived…** (beside the quantities) makes quantities from others, kept with the page's changes: peptides or modification sites **summed into proteins or genes** (the sum of their intensities, or the median of their log2 values), or peptides or sites **relative to their protein** (each sample's log2 difference: a site's change apart from its protein's). A label-free search's modification sites (`lfq_sites.tsv`) are quantities of their own.

## Pathway enrichment

**Pathways** tests a comparison's genes against gene sets, offline:

- **Over-representation**: the genes up, down or changed (the comparison's cut-offs) among the tested genes that the sets name (the background): each set's hypergeometric p (one-sided), Benjamini-Hochberg q and odds ratio.
- **Ranked (1D)**: every tested gene ranked by its log2 fold change; each set's members against the other genes by Mann-Whitney U (normal approximation with ties) and the score s = 2 (mean rank in the set - mean rank outside) / n, from -1 to 1 (the 1D annotation enrichment of Cox & Mann, BMC Bioinformatics 2012, as in Perseus).

A gene is its protein's gene name (the FASTA's `GN=`), the row with its lowest p; with the Gene Ontology, its protein is also found by its accession (below). A dot plot shows the 25 sets with the lowest p, and a table every set tested; click a set for its genes, their fold changes and their proteins. Set sizes outside a range (5 to 500 by default) are left out. Checked against R's `phyper` (p-values alike to 12 digits) and `wilcox.test`.

**Gene sets** offers, when XNova serves the page, the [Gene Ontology](#gene-ontology-biological-process-molecular-function-cellular-component) of 25 organisms, which XNova brings with it, and first the one of the organism most of the search's proteins are of. Other gene sets come as **GMT files** (a set per line: name, description, gene symbols, tab-separated), as Enrichr, MSigDB and the Gene Ontology's tools make them: **Import GMT…** keeps one in this browser, and the GMT files in the `genesets` folder beside sage-gui are offered too. Mind each collection's licence (the Gene Ontology's is CC BY 4.0; MSigDB's and KEGG's restrict use).

### Gene Ontology: biological process, molecular function, cellular component

GO's three aspects are tested apart: each against the tested genes that it annotates (its own background), with its own Benjamini-Hochberg q-values. **GO aspect** shows one of them, or all three (the dot plot then shows the 8 lowest p of each, and the table an Aspect column).

**XNova brings the Gene Ontology with it**, in the `genesets/go` folder beside sage-gui: the ontology and the annotation files of the GO Consortium's release of 2026-08-05 ([doi:10.5281/zenodo.21844811](https://doi.org/10.5281/zenodo.21844811)) for the 25 organisms with at least 100 public datasets in [PRIDE](https://www.ebi.ac.uk/pride/) that GO publishes annotations for:

| | |
|---|---|
| Animals | human, mouse, rat, cattle, pig, dog, horse, chicken, African clawed frog, zebrafish, fruit fly, nematode (*C. elegans*) |
| Plants and algae | *Arabidopsis thaliana*, rice, wheat, maize, soybean, *Chlamydomonas reinhardtii* |
| Fungi | baker's yeast (*S. cerevisiae*), *Candida albicans* |
| Bacteria and parasites | *E. coli* K-12, *Staphylococcus aureus*, *Mycobacterium tuberculosis*, *Plasmodium falciparum*, *Trypanosoma brucei* |

They are listed as **GO · Human (Homo sapiens)** and so on, and the page starts with the organism most of the search's proteins are of: their UniProt species code (the entry name's `_HUMAN`) or their `OS=` name (human's when they name none). Only that organism's proteins are tested; in a mix of organisms (a human-yeast benchmark, say), the others are left out, as the page's note says, and the other organism's GO tests its own. Each protein is found by its UniProt accession (an isoform by its entry), else by its gene name, and the note says how many were found which way. With the GO of an organism none of the proteins is of, the genes are matched by gene name alone, and the note says so.

XNova reads the files once (again when they change), climbs each annotation up the ontology's is_a and part_of edges (a gene annotated to a term belongs to every term above it), leaves out annotations qualified NOT and the three root terms, and gives the page the terms that hold any of its genes. The files are GO's, trimmed to what XNova reads (21 MB instead of 141): the folder's `README.md` says what was left out, and the term sets are the same as from GO's own files (checked for all 25 organisms: every term, gene for gene). For a newer release or another organism, put GO's own files in the `genesets` folder (or in `genesets/go`): `go-basic.obo` from [GO's downloads](https://current.geneontology.org/products/pages/downloads.html) and the organism's annotation file (GAF 2.x, plain or gzipped, such as `MOUSE-uniprot.gaf.gz`, or UniProt-GOA's `goa_mouse.gaf.gz`). An annotation file without an ontology beside it is read with the one in `genesets/go`. The note under the menus names the release (2026-08-05, the one to cite) and the version of the ontology it carries (2026-07-26); GO's own files name only the ontology's version, and the note says so.

GO's data are made available under the terms of the [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) licence. When you publish results that use GO, cite it, and name the release (2026-08-05), as [GO asks](https://geneontology.org/docs/go-citation-policy/):

- Ashburner, M. et al. Gene Ontology: tool for the unification of biology. *Nat. Genet.* 2000, 25 (1), 25–29. [doi:10.1038/75556](https://doi.org/10.1038/75556)
- The Gene Ontology Consortium. The Gene Ontology knowledgebase in 2026. *Nucleic Acids Res.* 2026, 54 (D1), D1779–D1792. [doi:10.1093/nar/gkaf1292](https://doi.org/10.1093/nar/gkaf1292)

GO sets from a **GMT file** keep their aspect when MSigDB's set names say it (`GOBP_`, `GOMF_`, `GOCC_`), or the file's name (Enrichr's `GO_Biological_Process_2023`, MSigDB's `c5.go.bp…`, g:Profiler's `…GO:BP…`).

A GO term's details link to it at QuickGO. Checked: XNova's term sets alike, gene for gene, to an independent reading of GO's files (human: 21,099 terms, 1.9 million gene-term pairs; yeast: 8,198 terms).

## Search diagnostics

At the end of the QC page, from the search's match table (`results.sage.tsv`, or `crosslinks.sage.tsv`), worked out when the page is written:

- **The search's steps** and their times, from its log in the results folder (sage-gui's `xnova_log_*.txt`, or `search.log`).
- **Scores** of the rank-1 targets and decoys (Sage's discriminant score after rescoring, else the hyperscore).
- **Precursor mass error** of the targets at 1% FDR, its median ± MAD per run (precursor and fragments), and against m/z (log density); the recalibration's per-run shifts when the search recalibrated.
- **Identifications in RT × m/z** (log density, every run).
- **Charges, lengths and missed cleavages** of the targets at 1%.

PXD014415: 504,143 rank-1 target and 156,301 decoy PSMs, 337,460 targets at 1% (the PSMs the page counts), read in 0.8 s.

<p align="center">
  <a href="images/explorer-diagnostics.png?raw=true"><img src="images/explorer-diagnostics.png" alt="The QC page's search diagnostics: the search's steps, target and decoy scores, the precursor mass error, the mass error per run and against m/z"></a>
</p>

## Trace

When XNova opens the page, **Trace** (with the results) traces any peptide in every run: write it in ProForma with every modification, fixed ones too (`[Acetyl]-SAC[+57.0215]DEK`), with its charge. A tile per run shows the chromatogram of its first three isotopes (± ppm) over the whole run, its apex, and the MS2 spectra that isolated its m/z (▼; the one nearest the apex green); the nearest is shown annotated below, and the others are a click away. LVINGNPITIFQER (2+) in the walkthrough's 12 runs: 11 s the first time, apexes from 63.9 to 65.4 min, and in most runs the spectrum nearest the apex is the one the search identified.

<p align="center">
  <a href="images/explorer-trace.png?raw=true"><img src="images/explorer-trace.png" alt="The Trace page: a peptide traced by hand in the twelve runs, each run's chromatogram and the MS2 spectra that isolated it, and the one nearest the apex annotated"></a>
</p>

**Diagnostic ions in a run** reads every MS2 spectrum of a run as the search read it and reports each ion's most intense peak within ± ppm: oxonium ions of glycopeptides (HexNAc 204.0867, 186.0761, 168.0655, 138.0545, 126.0550), reporter ions, immonium ions; a plot over retention time and a table (86,863 spectra of a 90-min Lumos run in 6 s).

## The view as a file, and printing

**Save view…** (at the foot of the side panel) saves the page's changes as a file: the design, comparisons, derived quantities, figure settings and title. **Open view…** applies one saved from the same experiment's page: give it to a colleague with the page, or keep versions of an analysis. **Print / PDF** prints the page shown (or saves it as a PDF), in the light theme, without the side panel and controls. A figure's pop-out button shows it in a window of its own, as large as the window.

## QC checks

- **A run unlike its condition**: its value more than 3.5 robust standard deviations from its condition's median (all runs' median where a condition has fewer than three), the spread estimated from all runs' distances to their medians (1.4826 x MAD), with a floor per metric (5% of the median for counts, 0.5 ppm for precursor mass errors, 0.3 min for retention-time shifts, 1 s for peak widths).
- **Drift**: a metric that rises or falls over the acquisition sequence (Spearman's rank correlation with the acquisition time, p < 0.01 and |ρ| of 0.5 or more).
- **An outlier within a condition**: Dixon's Q test for 3 to 10 samples (Rorabacher's critical values at 95%), Grubbs' test beyond.

The QC chart's band is the runs' median plus and minus 2 robust standard deviations (change it in the figure editor), with a rolling median over 5 runs (over more with hundreds of runs, about one run in a hundred; set it in the figure editor).

## Figures for publication

Every figure has an edit button in the bar above it: its title and axis labels, font and font size, point size, opacity, line width, height, grid lines, legend, its own settings (labels on a volcano plot, which components a PCA shows, its colouring) and colours (a condition's colour changes it in every figure). **Download** makes an SVG (vector, for editing in Illustrator or Inkscape), a PNG at 2x or 4x, or the figure's data as CSV, at a size you set or a journal's column width (89 or 183 mm), on white with dark text, transparent, or as shown. Changes are kept with the page's other changes.

A figure larger than its card (a heat map of 500 rows, a bar for each of hundreds of samples) scrolls inside the card, with its column labels and row labels kept in view; the download is the whole figure.

## The tables as Parquet (Delta Lake)

The `explorer` folder holds the explorer's tables as Parquet files, each a [Delta Lake](https://delta.io) table (its `part-00000.parquet` and a `_delta_log`), and `manifest.json`, which lists them with the experiment, the search settings and each quantity matrix's samples:

| Table | One row per |
|---|---|
| `runs` | spectrum file: its path, acquisition time, instrument, serial number, software, method, sample id, vial, injection volume, MS1 and MS2 spectra, last retention time, MS1 TIC, injection times, FAIMS voltages and each QC metric (`metric_psms`, `metric_precursor_ppm` and the others) |
| `tic` | point of a run's MS1 TIC trace: run (its row in `runs`, from 0), minutes, TIC |
| `samples` | sample: condition, replicate, batch, type, plex, channel, role, fraction, and its runs |
| `proteins`, `peptides`, `crosslinks`, `sites` | identification, as the explorer's tables show them (with the [computed columns](#what-the-protein-and-peptide-tables-compute): a protein group's `mw`, `pi` and `theoretical_peptides`, a peptide's `length`, `variable_mods` and `fixed_mods`) |
| `protein_info` | protein: gene, description, organism, length, sequence |
| `datasets/<id>` | row of a quantity matrix (proteins, peptides, crosslinks...): its id and protein, then one column per sample |

Read them with pandas, polars or pyarrow (`pd.read_parquet("explorer/datasets/lfq_proteins")`), R's arrow, DuckDB (`SELECT * FROM delta_scan('explorer/runs')`, or `read_parquet`), Spark or Databricks. Column names are made safe for Delta Lake (spaces and `,;{}()=` become `_`). The text tables are gzip-compressed; the quantity matrices are not, so that the page reads them quickly.

## Large experiments

An experiment of more than 12 million quantities (rows x samples, summed over its matrices; for instance 3,000 samples of 4,000 proteins) is too large to hold in a page. Its `explorer.html` then holds the page alone and reads the tables in `explorer/`:

- **sage-gui** opens it through XNova (Open results explorer): keep XNova open while you use it.
- **Double-clicked**, the page asks for its `explorer` folder: choose it, or drop it on the page. Nothing leaves the computer.
- **Shared**: send the page with its `explorer` folder; a web server serving the results folder works too.

Tried on 13,000 synthetic samples of 2,000 proteins (26 million quantities): sage.exe wrote the explorer in 7 s, and the page showed the overview 3.5 s after opening; the Comparisons, Multivariate and Distributions pages drew in 1 to 2 s the first time (their statistics are kept after that), and leaving a sample out took 0.1 s.

## Limits

- The Gene Ontology is read only when XNova serves the page (an `explorer.html` opened on its own offers the GMT files imported into the browser). XNova brings GO's release of 2026-08-05; it does not update it: put a newer release's files in `genesets` (above). Other organisms' GO, and other gene sets (Reactome, KEGG, MSigDB), are yours to add.
- Spectra need XNova (the page served by it) and the runs; a search whose match tables would take more than half of the computer's memory to read (about three times their size) shows none.
- A page holds up to 12 million quantities, and reads more from its `explorer` folder; a matrix of more than 150 million values (rows x samples) is left out, and the log of the search says so. Each run's TIC trace is kept for up to 1,000 runs. Beyond 2,000 samples, the PCA's components are fitted on 2,000 samples chosen at random (the same each time) and every sample is placed on them, as the PCA's note says; the sample-by-sample correlation matrix stops at 600 samples.
- Thermo `.raw` files give the acquisition time, instrument, scans, injection times, TIC and the LC and MS methods; Bruker `.d` folders the time, instrument, serial number, software, method name, scans and TIC; mzML files the time and instrument. Operator and computer names are not read.
- The LC gradient is read from Chromeleon / Dionex methods (UltiMate, RSLC); other LC systems' methods are shown as text.

<!-- pager -->
← [Raw-data viewer](raw-data-viewer.md) · [Guide](README.md) · [What XNova does](features.md) →
<!-- /pager -->
