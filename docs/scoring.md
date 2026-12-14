<!-- nav -->
[Guide](README.md) · [Walkthrough](walkthrough.md) · [Files](files.md) · [Database & enzyme](database.md) · [Modifications](modifications.md) · [Tolerances & spectra](spectra.md) · **Scoring & output** · [Crosslinking](crosslinking.md) · [Quantification](quantification.md) · [Design](design.md) · [Progress](progress.md) · [Annotated spectra](annotated-spectra.md) · [Raw-data viewer](raw-data-viewer.md) · [Results explorer](explorer.md) · [What XNova does](features.md) · [Benchmarks](benchmark.md)
<!-- /nav -->

# Scoring & output

How matches are scored and their FDR estimated, the extra files XNova can write, spectral libraries for DIA, and quality control. Quantification has a tab of its own: [Quantification](quantification.md).

<p align="center">
  <a href="images/tab-scoring.png?raw=true"><img src="images/tab-scoring.png" alt="The Scoring and output tab in the dark theme"></a>
</p>

In the example: XNova's defaults. See also [spectral libraries for DIA](features.md#spectral-libraries-for-dia-dia-nn-spectronaut-peaks) and [peptide searches](features.md#peptide-searches-quality-control-fdr-modifications-and-localization) (quality control, picked FDR, localization).

## Every option

<!-- options:scoring -->
#### Scoring & FDR

| Option | What it does |
|---|---|
| **Score function** | Sage hyperscore (default) or the OpenMS hyperscore variant. |
| **PSMs per spectrum** | Number of peptide matches reported per spectrum. Default 1; use e.g. 5 when rescoring with Percolator or mokapot. In crosslink searches only each spectrum's best match takes part in the FDR; the others get q-values of 1. |
| **Predict retention time** | Fit a retention time model and use the RT error as a feature for rescoring (recommended). Required for LFQ: sage.exe switches it on when LFQ is on. How the runs' retention times are aligned is set on the Quantification tab. |
| **Protein grouping** | Group proteins that share the same peptide evidence (parsimony). |
| **Grouping peptide FDR** | Peptide q-value cutoff used when building protein groups. Default 0.01 (1%). |

#### Extra output

| Option | What it does |
|---|---|
| **Percolator input** | Also write results.sage.pin for rescoring with Percolator or mokapot. |
| **HTML report** | Write an HTML summary report with plots. |
| **Annotate matches** | Write matched_fragments.sage.tsv listing every matched fragment ion (useful for plotting annotated spectra; large file). |
| **Annotator app files** | Only for the separate Annotator app (github.com/snijderlab/annotator); XNova's "Annotated spectra" tab needs nothing extra.<br>Writes results.annotator.csv (linear matches) and crosslinks.annotator.csv: target matches at 1% FDR as ProForma (a crosslink is PEPK[XLMOD:02126#XL1]R//AK[#XL1]R) with each spectrum's position in its file. Open them in Annotator together with the spectrum files. |

#### Spectral libraries

| Option | What it does |
|---|---|
| **Spectral libraries** | Write library.tsv and library.spectronaut.xls (and, with crosslinks, xlibrary.tsv and xlibrary.spectronaut.xls) next to the results. The search keeps the matched fragments of every PSM for them. |
| **Retention time** | iRT: calibrate the library's retention times to Biognosys' iRT kit peptides found by the search (4 of the 11 needed; spike the kit into the runs). Otherwise, and when too few are found, the aligned runs' times on a 0-100 scale, which DIA-NN, Spectronaut and PEAKS recalibrate to their runs. |
| **Shared peptides** | By default only peptides of a single protein (proteotypic) go into the library, as EasyPQP does. Tick to also include peptides shared by several proteins (marked as not proteotypic). |

#### Quality control

| Option | What it does |
|---|---|
| **Diagnostic ions** | Search every MS2 spectrum, before peak processing, for low-mass ions that mark a modification: glycan oxonium ions (HexNAc 204.0867, its fragment 138.055, Hex 163.0601, NeuAc 292.1027), the acetyl-lysine immonium ion (126.0913) and the phosphotyrosine immonium ion (216.0426), at 20 ppm. Writes diagnostic_ions.tsv (file, scan, ion, m/z, relative intensity) and each ion's share of MS2 spectra per file. A configuration file may list its own ions instead. |
| **Entrapment proteins** | Estimate how many false discoveries the reported FDR lets through. Add proteins that cannot be in the sample (another species' proteome, or shuffled sequences) to the FASTA with this tag in their accession (e.g. >ENTRAP_sp\|P12345\|...). Every discovery that maps only to them is false: entrapment.tsv gives, at 1% and 5% FDR, for PSMs, peptides, proteins and crosslink-spectrum matches, a lower bound and the combined estimate of Wen et al. 2025 (the database ratio is taken from the search). Leave empty for a normal search. |
| **Site localization** | Localize variable modifications (phospho, acetyl, ...) on the best PSM of every spectrum: each modification is moved over the residues that could carry it, and over decoy residues that cannot, and every arrangement is rescored. results.sage.tsv gets localized_peptide (ProForma 2.0 with localization scores where a site is uncertain, e.g. S[UNIMOD:21#g1(0.90)]T[#g1(0.10)]), localization_probability and localization_q (false localization rate from arrangements won by a decoy residue, for each modification on its own). sites.tsv lists the sites on proteins with a site-level q-value. Decoy residues: residues none of the modifications can sit on (default A). |
<!-- /options:scoring -->

<!-- pager -->
← [Tolerances & spectra](spectra.md) · [Guide](README.md) · [Crosslinking](crosslinking.md) →
<!-- /pager -->
