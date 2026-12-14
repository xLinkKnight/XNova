<!-- nav -->
**Guide** · [Walkthrough](walkthrough.md) · [Files](files.md) · [Database & enzyme](database.md) · [Modifications](modifications.md) · [Tolerances & spectra](spectra.md) · [Scoring & output](scoring.md) · [Crosslinking](crosslinking.md) · [Quantification](quantification.md) · [Design](design.md) · [Progress](progress.md) · [Annotated spectra](annotated-spectra.md) · [Raw-data viewer](raw-data-viewer.md) · [Results explorer](explorer.md) · [What XNova does](features.md) · [Benchmarks](benchmark.md)
<!-- /nav -->

# XNova user guide

A tour of `sage-gui`, XNova's desktop app, page by page: what each tab is for, a picture of it with real data and, for the settings tabs, every option with the tooltip the app shows for it. The pictures come from the app itself (dark theme; xiVIEW keeps its own light colours), from [one example search](#the-example) and, for the raw-data viewer, a timsTOF run too; click one to see it at full size.

<p align="center">
  <a href="images/window.png?raw=true"><img src="images/window.png" alt="The sage-gui window on the Files tab, in the dark theme: the toolbar, the tabs, the example's files and the Run search bar"></a>
</p>

## Pages

| Page | What it covers |
|---|---|
| [Walkthrough](walkthrough.md) | one label-free experiment from its raw files to its results, step by step: setting up and running the search, opening its results explorer, checking the design and the runs' quality, and the analyses you can do there (comparisons, PCA, distributions, figures) |
| [Files](files.md) | the FASTA and spectrum files, the results folder, the programs XNova uses, new versions and usage statistics, and the computer's threads, memory and GPU |
| [Database & enzyme](database.md) | the digestion, peptide lengths and masses, decoys and the database's size |
| [Modifications](modifications.md) | fixed and variable modifications, Unimod, and modifications saved for later |
| [Tolerances & spectra](spectra.md) | mass tolerances, charges, isotope errors and how spectra are read |
| [Scoring & output](scoring.md) | scoring, rescoring and FDR, the files written, spectral libraries and quality control |
| [Crosslinking](crosslinking.md) | the crosslinker, its linked residues, stubs and diagnostic ions, and the crosslink search and its FDR |
| [Quantification](quantification.md) | label-free, SILAC and dimethyl, and TMT quantification, and how MS1 peaks are traced |
| [Design](design.md) | the experiment design: conditions, replicates and run types for hundreds of runs at once, and the plexes' channels |
| [Progress](progress.md) | a search as it runs: its steps, its log and its report |
| [Annotated spectra](annotated-spectra.md) | every match's annotated spectrum, the crosslink plot, the protein network, the FDR figures and xiVIEW |
| [Raw-data viewer](raw-data-viewer.md) | timsTOF and Thermo runs in your web browser, with every match on its raw data |
| [Results explorer](explorer.md) | every search's `explorer.html`: the experiment, its LC and MS methods and design (change conditions, leave samples out), QC over acquisition time, proteins, peptides and crosslinks, and comparisons, PCA and heat maps with figures for publication |

Also: [what XNova does](features.md), its [benchmarks](benchmark.md), [CROSSLINKING.md](../CROSSLINKING.md) (every crosslink option and output, in detail) and [SILAC.md](../SILAC.md).

Every page starts with links to all the others, and ends with links to the pages before and after it, so the guide can be read straight through. On GitHub, the **Outline** button (the list icon at the top right of a page) lists the page's sections, which helps on the long ones such as [what XNova does](features.md).

## Getting started

1. Download `XNova-vX.Y.Z-windows-x64.zip` from the [latest release](https://github.com/xLinkKnight/XNova/releases/latest).
2. Unzip it, keep `sage.exe`, `sage-gui.exe` and the `xiview` and `unimod` folders together, and run `sage-gui.exe`. The programs are not signed, so Windows may ask first (**More info**, then **Run anyway**).
3. The first start asks whether XNova may look for new versions ([Files](files.md#programs)).
4. Choose a FASTA file and spectrum files on the Files tab, set the search on the other tabs (the defaults suit most searches), and press **▶ Run search**. The [Progress](progress.md) tab follows the search, the [Annotated spectra](annotated-spectra.md) tab opens its results, and **Open results explorer** opens its [results explorer](explorer.md) in your web browser.
5. The [walkthrough](walkthrough.md) goes through all of this with a label-free experiment, step by step, and shows what you can analyse in the results explorer.

`sage.exe` runs the same searches from the command line: **Save settings…** writes the configuration, and `sage.exe settings.json` runs it.

## The example

The pictures show one search, the first replicate of the DSSO-crosslinked ribosome library of Matzinger et al. ([Nat. Commun. 13, 3975 (2022)](https://doi.org/10.1038/s41467-022-31701-w)), which the [benchmark](benchmark.md) uses too. Its files are in PRIDE [PXD029252](https://www.ebi.ac.uk/pride/archive/projects/PXD029252):

- **Spectra:** `20210203_QExHFX3_RSLC10_DSSO_mainlib_rep1.raw` (Q Exactive HF-X, 1.1 GB), read directly.
- **Database:** the 171 *E. coli* proteins of the paper's database: the `sg|` entries of `Ribosome_EColi_SG_AND_human_abundant500excl-ribosomal_671sequences.fasta`, saved as `ribosome_171.fasta`.
- **Settings:** XNova's defaults, with the paper's: DSSO on lysines, trypsin with 3 missed cleavages, carbamidomethyl C and oxidised M, 5 ppm precursor and 10 ppm fragment tolerance, and charges 2 to 6.

On a 16-thread desktop the search took 6 seconds and found 4,079 crosslink-spectrum matches and 771 unique crosslinks at 1% FDR: 653 between proteins, 51 within a protein and 67 of one peptide with itself.

The [raw-data viewer](raw-data-viewer.md#timstof-runs-d) page also shows a timsTOF run: five proteins crosslinked with PhoX, from PRIDE [PXD018189](https://www.ebi.ac.uk/pride/archive/projects/PXD018189).

## Keeping the guide up to date

The pictures and the option tables are drawn by `sage-gui`'s own tests from the example (see `crates/sage-gui/src/guide.rs`), so a new version's guide is one run away. The tables are the tooltips of the settings, so the guide says what the app says.

<!-- pager -->
[Walkthrough](walkthrough.md) →
<!-- /pager -->
