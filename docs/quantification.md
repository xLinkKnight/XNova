<!-- nav -->
[Guide](README.md) · [Files](files.md) · [Database & enzyme](database.md) · [Modifications](modifications.md) · [Tolerances & spectra](spectra.md) · [Scoring & output](scoring.md) · [Crosslinking](crosslinking.md) · **Quantification** · [Progress](progress.md) · [Annotated spectra](annotated-spectra.md) · [Raw-data viewer](raw-data-viewer.md) · [What XNova does](features.md) · [Benchmarks](benchmark.md)
<!-- /nav -->

# Quantification

Label-free (LFQ), SILAC and dimethyl, and isobaric (TMT) quantification, of peptides and of crosslinks, and how their MS1 peaks are traced.

<p align="center">
  <a href="images/tab-quantification.png?raw=true"><img src="images/tab-quantification.png" alt="The Quantification tab in the dark theme"></a>
</p>

In the picture: the example's settings with label-free quantification switched on. The example search itself quantifies nothing. See also [quantification](features.md#label-free-and-isobaric-quantification) in what XNova does, and [SILAC.md](../SILAC.md).

What each kind of quantification writes:

| | Linear search | Crosslink search |
|---|---|---|
| Label-free | `lfq.tsv`: each peptide's intensity in every run; `lfq_long.tsv`: one row per peptide and run | `crosslinks.lfq.tsv`: each crosslinked peptide pair's intensity in every run |
| SILAC / dimethyl | `silac.sage.tsv`: intensities and ratios to light per run; `silac_proteins.sage.tsv`: each protein's median ratio | `crosslinks.silac.tsv` |
| TMT | `tmt.tsv`: the reporter ions of every MS2 (or MS3) scan | columns `tmt_1` ... of `crosslinks.sage.tsv` |

A crosslink search with **Linear search** on (Crosslinking tab, on by default) writes the linear search's tables too.

## Every option

<!-- options:quantification -->
#### MS1 quantification

| Option | What it does |
|---|---|
| **Label-free (LFQ)** | Extract MS1 peak areas across all runs. Needs MS1 spectra in the files.<br>• Linear search: per peptide, in lfq.tsv<br>• Crosslink search: per crosslinked peptide pair (link-site isomers can't be told apart in MS1), in crosslinks.lfq.tsv. Runs are aligned on crosslinks identified in several runs.<br>LFQ needs Predict retention time (Scoring & output tab): sage.exe switches it on. |
| **Long-form table** | lfq_long.tsv, next to lfq.tsv: one row per peptide and run, with the run's intensity, whether that run identified the peptide by MS2 itself (ms2_confirmed; otherwise the intensity was found by matching between runs), the peak's apex, integration bounds and FWHM in the run's own retention times, its isotope spectral angle, and a row-level extraction q-value from a decoy traced the same way in the same run (a diagnostic of each run's extraction, not a calibrated match-between-runs FDR). Default on; switch off for very large studies (peptides × runs rows). |
| **SILAC / dimethyl** | Stable isotope labels in cell culture. Every peptide is searched light and in each labelled channel, with all of its K and R labelled (no mixed states), so the search takes 2 or 3 times as long. A labelled lysine still crosslinks.<br>Dimethyl labelling (Boersema et al. 2009): light +28.0313 (CH2O), medium +32.0564 (CD2O) and heavy +36.0757 (13CD2O with NaBD3CN) on every K and peptide N-terminus. The light label is added as a fixed modification (leave it out of the Modifications tab); an acetylated protein N-terminus stays unlabelled. A dimethylated lysine does not crosslink.<br>Each identified peptide (and crosslinked species) is traced in MS1 in every channel at once, over one shared peak, with the MS1 peak tracing settings below: silac.sage.tsv (intensities and ratios to light per run), silac_proteins.sage.tsv (median ratio of each protein's unique peptides) and crosslinks.silac.tsv. results.sage.tsv and crosslinks.sage.tsv get a silac_channel column. |
| **Dimethyl labels** | Dimethyl (UNIMOD:36), Dimethyl:2H(4) (UNIMOD:199) and Dimethyl:2H(6)13C(2) (UNIMOD:330). |
| **Medium labels** | Label masses of the medium channel on K and R (Da); 0: not labelled. |
| **Heavy labels** | Label masses of the heavy channel on K and R (Da); 0: not labelled. |
| **Mixed crosslinks** | Off (default): a crosslink joins peptides of one channel, since they come from the same cells. On: also light-heavy crosslinks, e.g. when lysates were mixed before crosslinking. |

#### MS1 peak tracing

| Option | What it does |
|---|---|
| **Retention-time alignment** | How the runs' retention times are put on one scale. LFQ, SILAC and crosslink quantification trace each peptide around its aligned time, and the aligned time is also a rescoring feature (Predict retention time, Scoring & output tab).<br>• nonlinear (default): the median time of each peptide shared by several runs; landmarks that disagree are rejected by a robust fit, then a smooth monotone warp follows local gradient changes. Runs with fewer than 16 shared peptides keep the robust straight line.<br>• linear: one straight line per run, as XNova 1.2 and earlier and upstream Sage. |
| **LFQ q-value cutoff** | Only peptides (or crosslinks, by crosslink q-value) at or below this q-value are quantified, by LFQ and SILAC. Default 0.01 (1% FDR). |
| **MS1 tolerance** | Mass tolerance for tracing precursor isotopes in MS1, in ppm. Default 5; 10 for older or lower-resolution instruments. |
| **Ion mobility tolerance** | Runs with ion mobility (timsTOF) only: how far along ion mobility each precursor's MS1 signal is traced, in percent of its 1/K0, for LFQ, SILAC and crosslink quantification. Default 1%; sage.exe warns below 0.05% and above 4%. |
| **Min spectral angle** | Minimum agreement (0 to 1) between the observed and theoretical isotope envelope for a peak to be integrated. Default 0.7. |
| **Peak scoring** | Which peak of a precursor's MS1 trace is integrated, for LFQ, SILAC and crosslink quantification. The runs' traces are time-warped onto each other, and every point of the window around the expected retention time is scored over all runs together. The best point whose isotope envelope passes the min spectral angle is the apex; the peak extends to either side while the score stays above half the apex's (at most a fifth of the window each way).<br>• hybrid (default): spectral angle cubed × closeness to the expected time × square root of the relative intensity<br>• retention time: the point closest to the expected time<br>• spectral angle: the best agreement with the theoretical isotope envelope<br>• intensity: the most intense point |
| **Integration** | How each run's intensity is taken from the chosen peak, for LFQ, SILAC and crosslink quantification.<br>• sum over the peak (default): the run's trace summed between the peak's bounds, an area<br>• apex: the run's trace at the peak's apex |
| **Charge states** | On: sum all charge states into one intensity per peptide / crosslink (default). Off: report each charge state separately. |

#### Isobaric labels (TMT)

| Option | What it does |
|---|---|
| **TMT** | Isobaric labelling kit used. Reporter ions are integrated into tmt.tsv (crosslink searches: columns tmt_1 … of crosslinks.sage.tsv).<br>Add the matching TMT modifications on the Modifications tab: Fixed on the peptide N-terminus (^). On K: Fixed for linear searches, but Variable for crosslink searches, since a crosslinked lysine carries no label and a fixed label would block every lysine link. |
| **TMT MS level** | MS level of the reporter ions: 2 for MS2 methods, 3 for SPS-MS3 (default 3). |
| **Signal-to-noise** | Report reporter signal-to-noise instead of intensity. Needs mzML files with noise arrays: convert Thermo .raw files first with ThermoRawFileParser (Files > Programs > Thermo .raw files: convert to mzML first), as .raw files read directly have no noise data. |
<!-- /options:quantification -->

<!-- pager -->
← [Crosslinking](crosslinking.md) · [Guide](README.md) · [Progress](progress.md) →
<!-- /pager -->
