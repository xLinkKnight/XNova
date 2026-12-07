<!-- nav -->
[Guide](README.md) · [Files](files.md) · [Database & enzyme](database.md) · [Modifications](modifications.md) · [Tolerances & spectra](spectra.md) · **Scoring & output** · [Crosslinking](crosslinking.md) · [Progress](progress.md) · [Annotated spectra](annotated-spectra.md) · [Raw-data viewer](raw-data-viewer.md) · [What XNova does](features.md) · [Benchmarks](benchmark.md)
<!-- /nav -->

# Scoring & output

How matches are scored and their FDR estimated, label-free and isobaric (TMT) quantification, the extra files XNova can write, spectral libraries for DIA, and quality control.

<p align="center">
  <a href="images/tab-scoring.png?raw=true"><img src="images/tab-scoring.png" alt="The Scoring and output tab in the dark theme"></a>
</p>

In the example: XNova's defaults. See also [quantification](features.md#label-free-and-isobaric-quantification), [spectral libraries for DIA](features.md#spectral-libraries-for-dia-dia-nn-spectronaut-peaks) and [peptide searches](features.md#peptide-searches-quality-control-fdr-modifications-and-localization) (quality control, picked FDR, localization).

## Every option

<!-- options:scoring -->
#### Scoring & FDR

| Option | What it does |
|---|---|
| **Score function** | Sage hyperscore (default) or the OpenMS hyperscore variant. |
| **PSMs per spectrum** | Number of peptide matches reported per spectrum. Default 1; use e.g. 5 when rescoring with Percolator or mokapot. In crosslink searches only each spectrum's best match takes part in the FDR; the others get q-values of 1. |
| **Predict retention time** | Fit a retention time model and use the RT error as a feature for rescoring (recommended). Required for LFQ. |
| **Protein grouping** | Group proteins that share the same peptide evidence (parsimony). |
| **Grouping peptide FDR** | Peptide q-value cutoff used when building protein groups. Default 0.01 (1%). |

#### Quantification

| Option | What it does |
|---|---|
| **Label-free (LFQ)** | Extract MS1 peak areas across all runs. Needs MS1 spectra in the files.<br>• Linear search: per peptide, in lfq.tsv<br>• Crosslink search: per crosslinked peptide pair (link-site isomers can't be told apart in MS1), in crosslinks.lfq.tsv. Runs are aligned on crosslinks identified in several runs. |
| **Retention-time alignment** | How the runs' retention times are put on one scale (LFQ, SILAC and             crosslink quantification trace each peptide around its aligned time; the aligned time is also a             rescoring feature):<br>• nonlinear (default): the median time of each peptide shared by several runs; landmarks that disagree             are rejected by a robust fit, then a smooth monotone warp follows local gradient changes. Runs with             fewer than 16 shared peptides keep the robust straight line.<br>• linear: one straight line per run, as XNova 1.2 and earlier and upstream Sage. |
| **LFQ q-value cutoff** | Only peptides (or crosslinks, by crosslink q-value) at or below this q-value are quantified, by LFQ and SILAC. Default 0.01 (1% FDR). |
| **MS1 tolerance** | Mass tolerance for tracing precursor isotopes in MS1, in ppm. Default 5; 10 for older or lower-resolution instruments. |
| **Min spectral angle** | Minimum agreement (0 to 1) between the observed and theoretical isotope envelope for a peak to be integrated. Default 0.7. |
| **Charge states** | On: sum all charge states into one intensity per peptide / crosslink (default). Off: report each charge state separately. |
| **Long-form table** | lfq_long.tsv, next to lfq.tsv: one row per peptide and run, with the run's intensity, whether that run identified the peptide by MS2 itself (ms2_confirmed; otherwise the intensity was found by matching between runs), the peak's apex, integration bounds and FWHM in the run's own retention times, its isotope spectral angle, and a row-level extraction q-value from a decoy traced the same way in the same run (a diagnostic of each run's extraction, not a calibrated match-between-runs FDR). Default on; switch off for very large studies (peptides × runs rows). |
| **TMT** | Isobaric labelling kit used. Reporter ions are integrated into tmt.tsv (crosslink searches: columns tmt_1 … of crosslinks.sage.tsv).<br>Add the matching TMT modifications on the Modifications tab: Fixed on the peptide N-terminus (^). On K: Fixed for linear searches, but Variable for crosslink searches, since a crosslinked lysine carries no label and a fixed label would block every lysine link. |
| **TMT MS level** | MS level of the reporter ions: 2 for MS2 methods, 3 for SPS-MS3 (default 3). |
| **Signal-to-noise** | Report reporter signal-to-noise instead of intensity. Needs mzML files with noise arrays: convert Thermo .raw files first with ThermoRawFileParser (Files > Programs > Thermo .raw files: convert to mzML first), as .raw files read directly have no noise data. |
| **SILAC / dimethyl** | Stable isotope labels in cell culture. Every peptide is searched light and in each labelled channel, with all of its K and R labelled (no mixed states), so the search takes 2 or 3 times as long. A labelled lysine still crosslinks.<br>Dimethyl labelling (Boersema et al. 2009): light +28.0313 (CH2O), medium +32.0564 (CD2O) and heavy +36.0757 (13CD2O with NaBD3CN) on every K and peptide N-terminus. The light label is added as a fixed modification (leave it out of the Modifications tab); an acetylated protein N-terminus stays unlabelled. A dimethylated lysine does not crosslink.<br>Each identified peptide (and crosslinked species) is traced in MS1 in every channel at once, over one shared peak, with the MS1 tolerance and spectral angle above: silac.sage.tsv (intensities and ratios to light per run), silac_proteins.sage.tsv (median ratio of each protein's unique peptides) and crosslinks.silac.tsv. results.sage.tsv and crosslinks.sage.tsv get a silac_channel column. |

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
| **Entrapment proteins** | Estimate how many false discoveries the reported FDR lets through. Add             proteins that cannot be in the sample (another species' proteome, or shuffled sequences) to the FASTA             with this tag in their accession (e.g. >ENTRAP_sp\|P12345\|...). Every discovery that maps only to them is             false: entrapment.tsv gives, at 1% and 5% FDR, for PSMs, peptides, proteins and crosslink-spectrum             matches, a lower bound and the combined estimate of Wen et al. 2025 (the database ratio is taken from             the search). Leave empty for a normal search. |
| **Site localization** | Localize variable modifications (phospho, acetyl, ...) on the best PSM of every spectrum: each modification is moved over the residues that could carry it, and over decoy residues that cannot, and every arrangement is rescored. results.sage.tsv gets localized_peptide (ProForma 2.0 with localization scores where a site is uncertain, e.g. S[UNIMOD:21#g1(0.90)]T[#g1(0.10)]), localization_probability and localization_q (false localization rate from arrangements won by a decoy residue, for each modification on its own). sites.tsv lists the sites on proteins with a site-level q-value. Decoy residues: residues none of the modifications can sit on (default A). |
<!-- /options:scoring -->

<!-- pager -->
← [Tolerances & spectra](spectra.md) · [Guide](README.md) · [Crosslinking](crosslinking.md) →
<!-- /pager -->
