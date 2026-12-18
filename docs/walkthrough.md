<!-- nav -->
[Guide](README.md) · **Walkthrough** · [Files](files.md) · [Database & enzyme](database.md) · [Modifications](modifications.md) · [Tolerances & spectra](spectra.md) · [Scoring & output](scoring.md) · [Crosslinking](crosslinking.md) · [Quantification](quantification.md) · [Design](design.md) · [Progress](progress.md) · [Annotated spectra](annotated-spectra.md) · [Raw-data viewer](raw-data-viewer.md) · [Results explorer](explorer.md) · [What XNova does](features.md) · [Benchmarks](benchmark.md)
<!-- /nav -->

# Walkthrough: from a search to its results

This page follows one experiment from its raw files to its answers: setting up the search in `sage-gui`, running it, opening its **results explorer**, and the analyses you can do there. Each step links to the page that explains its options in full.

**The example** is a label-free experiment from PRIDE [PXD014415](https://www.ebi.ac.uk/pride/archive/projects/PXD014415): 6 human-only runs (**H**) and 6 runs of the same human digest with yeast spiked in (**HY**), 90 minutes each on an Orbitrap Fusion Lumos. Human proteins should come out unchanged between H and HY, and yeast proteins only in HY, which makes it a good test of what a search and its statistics find. The pictures come from this search; the numbers on this page are what XNova found in it.

## 1. Set up the search

Start `sage-gui.exe` (see [Getting started](README.md#getting-started) to install it). The tabs along the top hold the search's settings; the defaults suit most searches, so for a first search you mostly choose files.

1. **[Files](files.md):** choose the **FASTA file** (here the human and yeast proteomes in one file; XNova makes its own decoys), add the spectrum files with **Add files…** (Thermo `.raw`, mzML, MGF) or **Add Bruker .d folder…** (timsTOF), or drop them onto the window, and choose the **Output folder**, where the results will go: one folder per search, whose name becomes the experiment's name in the results explorer (here `PXD014415`; you can rename the experiment there too).
2. **[Database & enzyme](database.md):** the enzyme (trypsin by default), missed cleavages and peptide lengths. The example: trypsin, 1 missed cleavage, peptides of 7 to 50 residues.
3. **[Modifications](modifications.md):** fixed and variable modifications. The example: carbamidomethyl C fixed, oxidised M and protein N-terminal acetylation variable.
4. **[Tolerances & spectra](spectra.md):** the precursor and fragment mass tolerances and charges. The example: 20 ppm both, charges 2 to 4.
5. **[Quantification](quantification.md):** set **Mode** to label-free (LFQ) to measure each peptide's and protein's intensity in every run; **Match between runs** is on by default. For TMT or SILAC, set them here instead.
6. **[Design](design.md):** which runs belong to which condition. Select the six human-only runs, type `H` as their condition and press **Set**; then the six others, `HY`. Each run becomes a replicate of its condition. The design is optional (without it every run is a sample of its own), and you can still change it in the results explorer after the search.
7. **Save settings…** keeps the settings as a file for later or for `sage.exe` (below).

The Files tab, here with the guide's other example (a [crosslink search](README.md#the-example) of one Thermo run):

<p align="center">
  <a href="images/window.png?raw=true"><img src="images/window.png" alt="The sage-gui window on the Files tab, in the dark theme, with the crosslink example's FASTA file, Thermo raw file and results folder"></a>
</p>

## 2. Run the search

Press **▶ Run search** at the bottom of the window. XNova checks the settings, writes them to `sage_search.json` in the output folder and starts the search; the [Progress](progress.md) tab follows it step by step, with its log. **■ Cancel** stops it.

When it ends, the Progress tab shows a report: what was found at 1% FDR, the run time and quality checks (the picture shows the crosslink example's). The example took 2 minutes on a 16-thread desktop and found 43,016 peptides and 5,028 protein groups at 1% FDR, and quantified 4,296 proteins with MaxLFQ.

<p align="center">
  <a href="images/tab-progress.png?raw=true"><img src="images/tab-progress.png" alt="The Progress tab at the end of the crosslink example's search: its steps, the report, the log, and the buttons that open the results at the bottom"></a>
</p>

## 3. Open the results explorer

Every search writes `explorer.html` into its output folder: one page that holds the results and opens in your web browser, offline. To open it:

- **Right after a search:** press **Open results explorer** in the bar at the bottom of the window (the Progress tab has the same button).
- **Later, from XNova:** choose the results folder as the **Output folder** on the [Files](files.md) tab, then press **Open results explorer**. For a folder searched with an older XNova, or searched again since, XNova writes the explorer first, which takes a few seconds.
- **Without XNova:** double-click `explorer.html` in the results folder, or send it to someone: it opens in any recent browser (Chrome or Edge 80, Firefox 113, Safari 16.4 or later) and holds everything it shows but the spectra, which XNova reads from the runs when it opens the page (step 6).
- **From the command line:** `sage.exe --explorer <results folder>` writes it for a folder searched before.

A very large experiment's page reads its tables from the `explorer` folder beside it instead of holding them; XNova opens it through its own local server (keep XNova open while you use it), and a double-clicked page asks you to choose that folder. See [large experiments](explorer.md#large-experiments).

The page opens on the **Overview**: the runs, what was identified and quantified, the runs over acquisition time, what needs attention, the first comparison's volcano plot and the samples' PCA. The menu on the left leads to the other pages; the box at the top searches proteins, genes, peptides, crosslinks, runs and samples (press `/` to jump to it); the moon button switches between dark and light.

<p align="center">
  <a href="images/explorer-overview.png?raw=true"><img src="images/explorer-overview.png" alt="The results explorer's Overview for the example: 12 runs, the identifications at 1% FDR, PSMs per run over acquisition time, two drifts that need attention, the HY vs H volcano plot and the samples' PCA"></a>
</p>

Whatever you change on the page (the design, comparisons, figures) is kept in your browser for this results folder and comes back when you open the page again. Each browser keeps its own changes, and so do the page XNova opens and the double-clicked file; to give someone your design, export it (step 4).

## 4. Check the experiment and its design

**Experiment** (or **Design and methods** on the Overview) shows what was measured and how: each run's acquisition time and instrument, the LC gradient and MS settings read from Thermo raw files, the search's settings, and the **design**. Every statistic in the explorer follows the design, and you can change it here without searching again:

<p align="center">
  <a href="images/explorer-design.png?raw=true"><img src="images/explorer-design.png" alt="The design of the example: conditions H and HY with six samples each, and a row per sample with its Use switch, condition, replicate, batch, run, acquisition time and PSMs"></a>
</p>

- **Rename a condition:** click its name in the row of conditions and type the new one. Typing the name of another condition merges the two.
- **Move samples to another condition:** pick it from the sample's **Condition** menu. For several samples, click their rows (Shift-click for a range), or type in the filter box and press **Select the samples shown**, then set their condition in the bar that appears.
- **Leave a sample out:** switch off its **Use** switch. It leaves every statistic, figure and QC check, and comes back when you switch it on.
- **Add a condition:** **+ Condition**; drag the conditions to reorder them (the figures follow that order); click a condition's colour dot to change its colour in every figure.
- **Conditions from the file names:** **Assign from names** takes each sample's condition from a part of its name or its file's name, or from a regular expression, with a preview.
- **A sample sheet:** **Import a sample sheet** reads a CSV or TSV file with a sample or file column and a condition column.
- **Keep it:** **Export design.tsv** saves the design for the [Design](design.md) tab of a new search; **Reset** goes back to the search's design.

Leaving a sample out takes it out of the statistics, not out of the quantification: to quantify without it, load the exported `design.tsv` on the Design tab and search again.

## 5. Check the runs' quality

**QC over time** plots one metric at a time for every run by when it was measured: identifications, spectra, TIC, injection times, mass errors, retention-time shifts, peak widths and others (the menu at the top). The band is the runs' median plus and minus two robust standard deviations. **What stands out** lists runs unlike their condition, metrics that drift over the sequence and outliers within a condition, each with **Show** (its details) and **Leave out**.

<p align="center">
  <a href="images/explorer-qc.png?raw=true"><img src="images/explorer-qc.png" alt="QC over acquisition time for the example: PSMs at 1% FDR per run, the median band and a rolling median, and the list of what stands out"></a>
</p>

In the example, the HY runs identify more peptides than the H runs (the yeast proteins add to them), and the retention times and peak widths drift over the three days of measurement: worth knowing, though not a reason to leave runs out. A run that failed (a fraction of its condition's identifications, a large mass error) stands out at once; leave it out with one click and look at the statistics again.

## 6. Find proteins, peptides and crosslinks

**Proteins**, **Peptides** and (for crosslink searches) **Crosslinks** list the identifications at 1% FDR. Type in the filter, sort by any column (drag a title to move its column, its edge to resize it, right-click the titles to show or hide columns), and click a row for its details, in a panel at the bottom of the window: its values in every sample by condition, its comparisons and, for a protein, its **sequence view**. Drag the panel's top edge to make it taller.

**Check the evidence.** When XNova opened the page, a peptide's details end with its **Spectra**: its PSMs in every run, best first. **Best spectrum**, or a click on one, opens it in its raw data: the annotated MS2, the precursor in its MS1 scan with the isolation window, and the chromatogram of its isotopes (for timsTOF runs also its ion mobility peak). ↑ and ↓ step through the PSMs, so a peptide can be checked run by run; Esc closes the window. **Quant** marks the PSMs the label-free quantification used. A crosslink's details list its CSMs the same way. **Across runs** shows the peptide's chromatogram in all twelve runs, with the peak the quantification took in each and whether that run identified it or the value was matched between runs (here HY_4's). See [spectra](explorer.md#spectra) and [chromatograms across runs](explorer.md#chromatograms-across-runs).

<p align="center">
  <a href="images/explorer-spectra.png?raw=true"><img src="images/explorer-spectra.png" alt="The spectrum window of the explorer for a GAPDH peptide of the example: its PSMs in the twelve runs on the left, and the best one's annotated MS2, precursor and isotope chromatogram on the right"></a>
</p>

The sequence view maps the protein's peptides, modification sites and crosslinks onto its sequence. Colour it by coverage depth, abundance, shared or unique peptides, confidence (the best q-value), PTM localization or crosslink sites; hover a residue or peptide for its values, and click a peptide to open it. Each modification has its own colour, and the **Modifications** legend under the view names them: click one to draw it or not (at first the variable ones are drawn, Carbamidomethyl (C) and the other fixed ones are not). **Full width** shows it across the window, and **SVG** saves it.

<p align="center">
  <a href="images/explorer-sequence.png?raw=true"><img src="images/explorer-sequence.png" alt="The sequence view of the yeast enolase ENO2 at full width, coloured by abundance: the protein's strip, its residues in lines with the covered ones coloured, localized sites marked, its peptides in lanes under the sequence, and the legend of its modifications (Oxidation (M) drawn, Carbamidomethyl (C) not)"></a>
</p>

## 7. Analyse

### Compare two conditions

**Comparisons** (or **Compare conditions** on the Overview) holds the comparisons you choose; XNova starts with one for each condition against the first.

1. Press **+ Comparison**, or pick a condition in **Each against...** to compare every other condition with it, or press **All pairs**.
2. Under **This comparison**, click conditions to put them on each side: **Numerator (A)** and **Denominator (B)**. Several conditions on one side are pooled.
3. Choose the **Test** (Welch's t-test by default, Student's, a paired t-test by replicate, or Mann-Whitney U), the **Correction** (Benjamini-Hochberg by default, Bonferroni or none), how many **Values per side** a protein needs, the cut-offs (**|log2 FC| at least**, **q-value at most**), and what to do with **Missing values** and **Normalization**.
4. Read the volcano plot: each dot a protein, its fold change across and its p-value up. Hover a dot for its values, click it for its details, or drag a rectangle to pick several: the **Results** table below then shows them. The table filters to **Changed**, **Up** or **Down** and saves as CSV.

<p align="center">
  <a href="images/explorer-compare.png?raw=true"><img src="images/explorer-compare.png" alt="The comparison HY vs H with Missing values set to Down-shifted normal: its settings, and the volcano plot with 415 proteins up (the yeast proteins, at the right) and the human proteins around zero"></a>
</p>

In the example, HY vs H finds only 2 proteins changed at first: the yeast proteins are missing from every H sample, so they cannot be tested. With **Missing values** set to **Down-shifted normal (Perseus)**, the gaps are filled with low values drawn from each sample's distribution, and 415 proteins come out up in HY (the yeast proteins, at the right) while the human proteins stay around zero, as they should. Fill gaps only when they mean "below detection", as here.

**Ratios**, below the results table, shows the distribution of the fold changes, by organism when the database has several: here the human proteins centred on zero and the yeast proteins far to the right.

**Which test.** limma's moderated t-test (the **Test** setting) borrows strength from every protein's variance, which helps with few replicates; vsn or quantile normalization and MinProb or k-nearest-neighbour imputation are under **Normalization** and **Missing values**. With the yeast proteins absent from H, MinProb imputation lets them be tested: 420 up of 4,296 with limma. **Derived…** sums the modified peptides into proteins, or makes modification sites relative to their protein. See [comparisons](explorer.md#comparisons).

**Pathways** then tests the changed genes against the Gene Ontology's biological processes, molecular functions and cellular components, each aspect apart: XNova brings GO for 25 organisms and starts with the search's own (human here). Gene sets of your own (GMT files) work too: see [pathway enrichment](explorer.md#pathway-enrichment).

### Compare several conditions

**Across conditions**, on the same page, tests every protein over three or more conditions at once (one-way ANOVA or Kruskal-Wallis, Benjamini-Hochberg corrected) and draws the strongest as a heat map. Click conditions to include or leave them out of the test.

### See how the samples group

**Multivariate** shows how the samples relate. The **PCA** places each sample by its proteins, with an ellipse per condition and the proteins that drive each component; **Sample correlation** gives every pair of samples' correlation (Pearson or Spearman, clustered); the **clustered heat map** shows the most variable or the most changed proteins (25 to 500 of them) across the samples or the conditions' means. In the example, the two conditions separate along the first component.

<p align="center">
  <a href="images/explorer-pca.png?raw=true"><img src="images/explorer-pca.png" alt="The example's PCA: the six H samples and the six HY samples apart along the first component, each condition with its ellipse, and the proteins that weigh most in the first component"></a>
</p>

**Multidimensional scaling**, beside the PCA, places the samples as limma's plotMDS does.

### Check reproducibility and completeness

**Distributions** shows each sample's values (violins or boxes), the coefficient of variation per condition, how many proteins each sample measured, and the overlap between conditions (a Venn diagram, or an UpSet plot beyond three conditions).

### Make figures for a paper

Every figure has a pencil button above it: its title, axis labels, fonts, sizes, colours and its own settings (labels on a volcano plot, which components a PCA shows). The download button saves it as SVG (for Illustrator or Inkscape), as PNG, or its data as CSV, at a size you set or a journal's column width, on white or transparent.

### Take the results further

- **Tables:** every table's **CSV** button saves what it shows.
- **Parquet:** the `explorer` folder beside `explorer.html` holds the explorer's tables as Parquet files (Delta Lake tables) for Python, R, DuckDB or Spark; see [the tables as Parquet](explorer.md#the-tables-as-parquet-delta-lake).
- **The search's own tables** are in the results folder: see [Scoring & output](scoring.md) and [Quantification](quantification.md) for what each holds, including MSstats and FragPipe-Analyst inputs.

## The same from the command line

`sage.exe` runs the same searches without the window: save the settings with **Save settings…**, then

```
sage.exe settings.json
```

writes the results, `explorer.html` among them; open it from the results folder. `sage.exe --explorer <results folder>` writes the explorer for a folder searched before, and `--no-explorer` (or `"write_explorer": false` in the settings) leaves it out of a search.

<!-- pager -->
← [Guide](README.md) · [Files](files.md) →
<!-- /pager -->
