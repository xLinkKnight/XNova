<!-- nav -->
[Guide](README.md) · [Walkthrough](walkthrough.md) · [Files](files.md) · [Database & enzyme](database.md) · [Modifications](modifications.md) · [Tolerances & spectra](spectra.md) · [Scoring & output](scoring.md) · [Crosslinking](crosslinking.md) · [Quantification](quantification.md) · [Design](design.md) · [Progress](progress.md) · [Annotated spectra](annotated-spectra.md) · [Raw-data viewer](raw-data-viewer.md) · **Results explorer** · [What XNova does](features.md) · [Benchmarks](benchmark.md)
<!-- /nav -->

# Results explorer

`explorer.html` in the results folder: one page that holds the search's results and opens in any recent web browser (Chrome or Edge 80, Firefox 113, Safari 16.4 or later), offline and without XNova. Every search writes it; it takes a second or a few. Send the file to someone and they see what you see: it holds the results' tables, not the spectra.

Beside it, the `explorer` folder holds the same tables as [Parquet files](#the-tables-as-parquet-delta-lake), for Python, R, DuckDB or Spark. A very large experiment's page reads its quantities from there instead of holding them (see [Large experiments](#large-experiments)).

<p align="center">
  <a href="images/explorer-overview.png?raw=true"><img src="images/explorer-overview.png" alt="The results explorer's Overview for the label-free example of the walkthrough: the runs, identifications and quantities, PSMs per run over acquisition time, what needs attention, a volcano plot and the samples' PCA"></a>
</p>

The [walkthrough](walkthrough.md) uses it step by step on a label-free experiment, from the search to its statistics.

## Opening it

- **sage-gui**: **Open results explorer**, under the results on the Progress tab and in the bar at the bottom of the window. For a folder searched before the explorer existed, or searched again since, XNova writes it first.
- **The file**: double-click `explorer.html` in the results folder.
- **The command line**: `sage --explorer <results folder>` writes it for a folder searched before, from its `results.json` and tables. `--no-explorer`, or `"write_explorer": false` in the settings, leaves it out of a search.

## Pages

| Page | What it shows |
|---|---|
| Overview | the experiment at a glance: runs, identifications, quantities, the runs over acquisition time, what needs attention, the first comparison's volcano plot and the samples' PCA |
| Experiment | when and on what the runs were measured, the **LC method** (system, gradient as a chart, flow, column oven) and the **MS method** (resolutions, AGC targets, injection times, scan ranges, isolation windows, collision energies, top N, dynamic exclusion) read from the Thermo files, the search settings, and the **design** |
| QC over time | one metric at a time over each run's acquisition time (identifications, identification rate, MS1 and MS2 spectra, TIC, injection times, mass errors, retention-time shift, peak width, quantified precursors, match-between-runs, missed cleavages, charges), each run's MS1 TIC, a heat map of every metric for every run, and a table of the runs |
| Proteins, Peptides, Crosslinks | the identifications at 1% FDR with search and filters; a row opens its details: each sample's value by condition, its comparisons, and a protein's [sequence view](#sequence-view) |
| Comparisons | the comparisons you choose: a volcano plot, the results table, the ratios' distribution (by organism when there are several) and one-way ANOVA or Kruskal-Wallis across conditions |
| Multivariate | PCA (scores with 95% ellipses per condition, loadings, variance), the samples' correlation (Pearson or Spearman, clustered) and a clustered heat map of the most variable or most changed rows |
| Distributions | each sample's values (violins or boxes; for hundreds of samples, each condition pooled and each sample's median and quartiles), the coefficient of variation per condition, how many rows each sample measured, and the overlap between conditions (Venn diagram, or UpSet plot beyond three) |

Every figure follows the mouse: hover for values, click a point for its details, and on the volcano plot drag a rectangle to pick several (the table below then shows them). Search everything from the box at the top (press `/`): proteins, genes, peptides, crosslinks, runs, samples and conditions.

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

A protein's details show its sequence with every peptide, modification site and crosslink mapped onto it: a strip of the whole protein (crosslinks as arcs between their residues, or ticks to other proteins), the residues in lines of ten, and the peptides in lanes under them. Colour the residues by:

| Colour by | What it shows |
|---|---|
| Coverage | how many peptides cover each residue |
| Abundance | the summed intensity of the peptides covering it (log scale) |
| Unique or shared | residues covered only by peptides unique to the protein, only by shared ones, or both |
| Confidence | the best q-value of a peptide covering it |
| PTM localization | each modified site by its localization probability (from `sites.tsv`, or from `lfq_sites.tsv`), with the mass shift and the best score |
| Crosslinks | each crosslinked residue by its number of crosslinks and their best q-value; the crosslinked peptides in lanes of their own |

Hover a residue, site or peptide for its values; click a peptide or a crosslink to open it. **Full width** shows the sequence across the window, and the view downloads as SVG. A crosslink's details open its proteins' sequence views coloured by crosslinks.

## Comparisons

Pick the conditions on each side (several on one side are pooled), and for each comparison:

| Setting | Choices |
|---|---|
| Quantities | each matrix the results have: label-free proteins (MaxLFQ and summed intensities) and modified peptides, TMT proteins and genes, SILAC ratios, crosslink residue pairs and protein pairs |
| Test | Welch's t-test (default), Student's t-test, a paired t-test (samples paired by replicate number), Mann-Whitney U |
| Correction | Benjamini-Hochberg (FDR, default), Bonferroni, none |
| Values per side | how many measured values each side needs for a row to be tested (default 2) |
| Missing values | none (default: only the values measured are tested), half the row's minimum, or drawn from a down-shifted normal distribution (Perseus: 1.8 SD down, 0.3 SD wide) |
| Normalization | as quantified (default), or each sample's median moved to the samples' mean median |
| Cut-offs | the smallest absolute log2 fold change and the largest q-value (or p-value) of a change |

The fold change is the difference of the two sides' mean log2 values (the ratio of their geometric means). **Each against...** adds a comparison of every condition against one; **All pairs** adds every pair.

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
| `proteins`, `peptides`, `crosslinks`, `sites` | identification, as the explorer's tables show them |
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

- A page holds up to 12 million quantities, and reads more from its `explorer` folder; a matrix of more than 150 million values (rows x samples) is left out, and the log of the search says so. Each run's TIC trace is kept for up to 1,000 runs. Beyond 2,000 samples, the PCA's components are fitted on 2,000 samples chosen at random (the same each time) and every sample is placed on them, as the PCA's note says; the sample-by-sample correlation matrix stops at 600 samples.
- Thermo `.raw` files give the acquisition time, instrument, scans, injection times, TIC and the LC and MS methods; Bruker `.d` folders the time, instrument, serial number, software, method name, scans and TIC; mzML files the time and instrument. Operator and computer names are not read.
- The LC gradient is read from Chromeleon / Dionex methods (UltiMate, RSLC); other LC systems' methods are shown as text.

<!-- pager -->
← [Raw-data viewer](raw-data-viewer.md) · [Guide](README.md) · [What XNova does](features.md) →
<!-- /pager -->
