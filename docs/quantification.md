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
| Label-free | `lfq.tsv`: each peptide's intensity in every run; `lfq_long.tsv`: one row per peptide and run. With each run's own peaks (the default) also `lfq_proteins.tsv` (each protein group's intensity, MaxLFQ intensity and spectral count per sample), FragPipe's `combined_ion.tsv`, `combined_modified_peptide.tsv`, `combined_peptide.tsv`, `combined_protein.tsv` and `experiment_annotation.tsv` (for FragPipe-Analyst), with MSstats on `MSstats.csv`, and `lfq_sites.tsv` (each modification site's intensity per sample) | `crosslinks.lfq.tsv`: each crosslinked peptide pair's intensity in every run. With each run's own peaks also `crosslinks_lfq_residue_pairs.tsv` and `crosslinks_lfq_protein_pairs.tsv` (normalized and MaxLFQ intensities per sample) |
| SILAC / dimethyl | `silac.sage.tsv`: intensities and ratios to light per run; `silac_proteins.sage.tsv`: each protein's median ratio | `crosslinks.silac.tsv` |
| TMT | `tmt.tsv`: the reporter ions of every MS2 (or MS3) scan | columns `tmt_1` ... of `crosslinks.sage.tsv` |

A crosslink search with **Linear search** on (Crosslinking tab, on by default) writes the linear search's tables too.

### Label-free quantification with each run's own peaks

The default **Peak detection** follows IonQuant (Yu et al., Mol Cell Proteomics 2020 and 2021; reimplemented from the papers, no IonQuant code):

1. **Each run's own peak** of every ion (a peptide or crosslinked pair at one charge) the run identified, placed at the median time and 1/K0 of its PSMs there: the peak that holds that time (or ends just before it: an MS2 scan is often on a peak's tail), its apex within **RT tolerance**, at least **Min scans** MS1 scans and **Min isotopes** isotopes, the intensity as apex or area.
2. **Match-between-runs** for the runs that did not identify it: each run takes as donors the runs that agree with it best; a donor's ion is looked for at its time shifted by the ions around it; every transfer has an m/z-shifted decoy; an LDA score trained on the run's own identifications, and a mixture model, give each transfer a probability and an FDR (**MBR ion FDR**).
3. **Normalization** across runs, then peptide and protein intensities (**MaxLFQ**, or the sum of the top ions), per sample of the **Experiment design**.

**timsTOF runs** are read for quantification straight from their raw MS1 frames (**timsTOF MS1**: raw ion events, the default), as IonQuant reads them: every ion event of the frames (the search keeps at most 10,000 merged MS1 peaks per frame, of the 200,000 to 300,000 events a timsTOF Pro frame holds), within **timsTOF m/z tolerance** (10 ppm, as IonQuant's; single events scatter more than merged peaks: on a 2025 timsTOF SCP run 87% of an ion's events lie within 10 ppm and 98% within 15), and within the ion's own peak along 1/K0, traced inside the **IM tolerance** around it: summing the whole window would add the other ions at the same m/z and another mobility.

Checked on PRIDE PXD014415 (6 human-only and 6 human+yeast Orbitrap Fusion Lumos runs; yeast peptides in the human-only runs are false): 2.0% of the yeast peptides that could have been transferred into a human-only run were (XNova 2.5's tracing: 85%), and human proteins came out at the expected ratio after normalization (median log2 ratio 0.001, IQR 0.10, 3,348 proteins). With **MaxLFQ min ions** at 2 (the default), 15 of the 480 yeast proteins got an intensity in a human-only sample; at 1, FragPipe's value, 156.

Checked on PRIDE PXD014777 (HYE124 samples A and B, one 120-min run each on a 2018 timsTOF Pro; log2 A/B expected 0 for human, 1 for yeast, -2 for E. coli proteins): read from the raw frames, 107,422 of 109,358 identifications got a peak and 19,117 ions were matched between the runs; MaxLFQ gave E. coli -1.98, yeast +0.79 and human -0.04 (IQR 0.19), for 426, 1,709 and 4,145 proteins (at a **timsTOF m/z tolerance** of 15 ppm: E. coli -1.88 and yeast +0.75, with the same counts). From merged peaks: 99,023 identifications with a peak and 6,094 matched, E. coli -2.06, yeast +0.87 and human -0.06 (IQR 0.26), for 232, 1,124 and 3,565 proteins. (These runs use TDF compression type 1, which XNova decodes with a fix to timsrust's reader: before it, an ion's MS1 events scattered over hundreds of ppm.) On 21 fractions of RNA polymerase II crosslinked with DSSO (2025 timsTOF SCP), 10,508 of 10,791 linear identifications got a peak (9,020 from merged peaks) and 1,699 of 1,753 crosslinked ones (1,386); reading the raw frames took 308 s of the search's 1,249 s (847 s with merged peaks). A recent timsTOF benchmark with known ratios is still to be measured.

**Isotope envelopes.** A peak's isotopes are checked against the envelope of the ion's elemental formula: its residues, its modifications and, for a crosslink, the linker, with every element's isotopes (carbon, hydrogen, nitrogen, oxygen, sulfur and the rest). Each modification takes the formula closest to its mass, within 0.01 Da: from **Formula** (IonQuant's notation, `C(2)H(2)O;HO(3)P;2H(4)C(2)`), from Unimod for modifications picked there, or from XNova's common modifications (carbamidomethyl, oxidation, phospho, acetyl, TMT, SILAC and dimethyl labels and more); any other is taken as averagine of its mass. The search log says which. Labelled atoms (13C, 15N, 2H, 18O) add mass but no isotope peaks.

**Site table.** `lfq_sites.tsv` (**Site table**, on by default) gives each modification site's intensity per sample, as IonQuant's site reports do; IonQuant does not publish its columns, so these are XNova's own, keyed like `sites.tsv`: protein, gene, position, residue, modification, mass, a 15-residue sequence window, the best localization probability and localization q-value, the number of peptides, and per sample the intensity (summed as the protein table sums ions), MaxLFQ intensity (with **MaxLFQ min ions**, so a site seen through a single ion has none) and spectral count. A peptide counts for a site where its best PSM localizes the modification there with at least **Min site probability** (0.75). With **Site localization** (Scoring & output tab) off, only the sites a peptide leaves no choice about count. Peptides that localize to the same sites are counted once per charge (the most intense), so that positional isomers traced onto one MS1 peak are not counted twice. Terminal and fixed modifications have no sites, and **Excluded mods** does not apply. Checked on PXD014415 (methionine oxidation, its only localizable modification): 1,589 sites from 1,348 peptides with localization, 1,283 from 1,024 without. A phosphoproteome is still to be tried.

**XNova 2.5 tracing** keeps the earlier method: every identified precursor is traced in every run over one shared peak, with no per-run FDR (an absent peptide still gets the noise in its window).

## Every option

<!-- options:quantification -->
#### MS1 quantification

| Option | What it does |
|---|---|
| **Label-free (LFQ)** | Extract MS1 peak areas across all runs. Needs MS1 spectra in the files.<br>• Linear search: per peptide, in lfq.tsv<br>• Crosslink search: per crosslinked peptide pair (link-site isomers can't be told apart in MS1), in crosslinks.lfq.tsv. Runs are aligned on crosslinks identified in several runs.<br>LFQ needs Predict retention time (Scoring & output tab): sage.exe switches it on. |
| **Peak detection** | How each run's MS1 peaks are found.<br>• each run's own peaks (default; IonQuant's approach, Yu et al. 2020, 2021): every identified ion's peak in the runs that identified it (min scans, min isotopes, apex or area), then match-between-runs with a controlled FDR for the runs that did not, then normalization; peptide and protein intensities (MaxLFQ) and FragPipe's tables. Settings below.<br>• XNova 2.5 tracing: every identified precursor traced in every run over one shared peak, as XNova 2.5 and upstream Sage (no per-run FDR: an absent peptide still gets the noise in its window). Kept for comparison; MS1 peak tracing settings below. |
| **Presets** | LFQ-MBR: FragPipe 24's LFQ-MBR workflow (IonQuant's defaults, m/z tolerance 10 ppm, MaxLFQ min ions 1). Defaults: XNova's label-free defaults. Neither changes the experiment design. |
| **Long-form table** | lfq_long.tsv, next to lfq.tsv: one row per peptide and run, with the run's intensity, whether that run identified the peptide by MS2 itself (ms2_confirmed; otherwise the intensity was found by matching between runs), the peak's apex, integration bounds and FWHM in the run's own retention times, its isotope spectral angle, and a row-level extraction q-value from a decoy traced the same way in the same run (a diagnostic of each run's extraction, not a calibrated match-between-runs FDR). Default on; switch off for very large studies (peptides × runs rows). |
| **SILAC / dimethyl** | Stable isotope labels in cell culture. Every peptide is searched light and in each labelled channel, with all of its K and R labelled (no mixed states), so the search takes 2 or 3 times as long. A labelled lysine still crosslinks.<br>Dimethyl labelling (Boersema et al. 2009): light +28.0313 (CH2O), medium +32.0564 (CD2O) and heavy +36.0757 (13CD2O with NaBD3CN) on every K and peptide N-terminus. The light label is added as a fixed modification (leave it out of the Modifications tab); an acetylated protein N-terminus stays unlabelled. A dimethylated lysine does not crosslink.<br>Each identified peptide (and crosslinked species) is traced in MS1 in every channel at once, over one shared peak, with the MS1 peak tracing settings below: silac.sage.tsv (intensities and ratios to light per run), silac_proteins.sage.tsv (median ratio of each protein's unique peptides) and crosslinks.silac.tsv. results.sage.tsv and crosslinks.sage.tsv get a silac_channel column. |
| **Dimethyl labels** | Dimethyl (UNIMOD:36), Dimethyl:2H(4) (UNIMOD:199) and Dimethyl:2H(6)13C(2) (UNIMOD:330). |
| **Medium labels** | Label masses of the medium channel on K and R (Da); 0: not labelled. |
| **Heavy labels** | Label masses of the heavy channel on K and R (Da); 0: not labelled. |
| **Mixed crosslinks** | Off (default): a crosslink joins peptides of one channel, since they come from the same cells. On: also light-heavy crosslinks, e.g. when lysates were mixed before crosslinking. |

#### Match between runs

| Option | What it does |
|---|---|
| **Match between runs** | Quantify an ion in the runs that did not identify it, from the runs that did (IonQuant's method, Yu et al. 2021): each run takes as donors the runs that agree with it best (apex times, intensities and 1/K0 of the ions both detect); a donor's ion is looked for at its time shifted by the median shift of the ions around it; every transfer has an m/z-shifted decoy; an LDA score, trained on the run's own identifications, and a mixture model give each transfer a probability and an FDR. Off: only the runs that identified an ion get its intensity. |
| **MBR ion FDR** | Transfers are accepted up to this ion-level FDR. Default 0.01 (1%). |
| **MBR peptide FDR** | Transfers grouped by peptide sequence in each run, each group judged by its best transfer. Default 1 (not filtered). Only stricter than the ion FDR when that is set looser. |
| **MBR protein FDR** | Transfers grouped by protein in each run, each group judged by its best transfer. Default 1 (not filtered). Only stricter than the ion FDR when that is set looser. |
| **MBR RT tolerance** | The ions both runs detect within this many minutes of a transfer align it locally; its window is twice their spread. Default 1 min. |
| **MBR IM tolerance** | Runs with ion mobility (timsTOF): the ions within this 1/K0 of a transfer place it in ion mobility. Default 0.05. |
| **MBR top runs** | Donor runs per run. Default 10. |
| **MBR min correlation** | Minimum agreement between a donor and the run (0 to 1). Default 0. |

#### Peak detection

| Option | What it does |
|---|---|
| **RT tolerance** | An identified ion's peak must have its apex within this many minutes of the identification. Default 0.4 min. |
| **IM tolerance** | Runs with ion mobility (timsTOF): the ion is looked for within this 1/K0 of its identification. With raw ion events, its own peak along 1/K0 is traced inside this window (as IonQuant does) and only that peak is summed; with merged peaks, the whole window is summed. Default 0.05. |
| **timsTOF MS1** | Where timsTOF runs' MS1 signal is read from:<br>• raw ion events (default): every ion event of the run's MS1 frames, read again for quantification, within each ion's own peak along 1/K0<br>• merged peaks: the merged MS1 peaks the search reads, at most 10,000 per frame (a 2018 timsTOF Pro frame holds about 290,000 events); XNova 2.5's choice<br>On the HYE benchmark (PXD014777, 2018 timsTOF Pro) raw ion events gave 98% of the identifications a peak (merged peaks 91%), three times as many matches between runs and 28% more proteins with a ratio, with tighter ratios; merged peaks came a little closer to the expected yeast ratio (+0.87 against +0.79). |
| **timsTOF m/z tolerance** | m/z tolerance of raw timsTOF ion events. Default 10 ppm, as IonQuant's: on PXD014777 it gave ratios closer to the expected ones than 15 ppm (E. coli -1.98 against -1.88, expected -2) with the same counts. Single events scatter more than merged peaks: on a 2025 timsTOF SCP run 87% of an ion's events lie within 10 ppm and 98% within 15. |
| **Min scans** | MS1 scans in the peak that must carry the monoisotopic peak. Default 3. |
| **Min isotopes** | Isotope peaks (monoisotopic first, each following its trace) a peak needs. Default 2. |
| **Intensity** | How an ion's intensity is taken from its peak:<br>• auto (default): area when the runs sample their peaks well (a median of 6 or more MS1 scans above half height), apex otherwise; chosen once for all runs, so that ratios compare like with like<br>• apex: the summed isotopes at the apex<br>• area: the summed isotopes integrated over the peak |
| **Formula** | Elemental formulas of modifications, for the isotope envelopes peaks are checked against (IonQuant's Formula): separated by ;, with counts in parentheses, e.g. C(2)H(2)O;HO(3)P;2H(4)C(2). Each modification takes the formula closest to its mass (within 0.01 Da). Modifications picked from Unimod bring their own, and common ones (carbamidomethyl, oxidation, phospho, acetyl, TMT, SILAC labels and more) are known; any other is taken as averagine of its mass. The search log says which. |

#### Normalization and proteins

| Option | What it does |
|---|---|
| **Normalize across runs** | IonQuant's normalization: the run with the most ions is the reference; every other run is shifted by the median log-ratio of the ions it shares with it, in ten bins by intensity (the ions' mean intensity in the two runs). The peptide and protein tables are normalized; lfq.tsv keeps the extracted intensities. |
| **MaxLFQ** | MaxLFQ intensities (Cox et al. 2014) for peptides and proteins: the ratios of every pair of samples from the ions they share, combined by least squares. |
| **MaxLFQ min ions** | Ions two samples must share for their ratio. Default 2, as in IonQuant's paper and MaxQuant: it keeps a protein seen through a single ion, often a false one, out of a sample (on PXD014415, yeast proteins in human-only samples: 15 instead of 156). FragPipe's workflows, and the LFQ-MBR preset, use 1. |
| **Peptide-protein uniqueness** | Which peptides count for a protein group's intensity:<br>• unique+razor (default): its unique peptides, and each shared peptide for the group with the most peptides<br>• unique: its unique peptides only<br>• all: every peptide it has |
| **Top N ions** | A protein's intensity: the sum of its N ions found most often (0: all). Default 0. |
| **Min freq** | Share of samples (0 to 1) an ion must be found in to count for its protein's intensity. Default 0. |
| **Min experiments** | Experiments an ion must be found in to count for its protein's intensity. Default 1. |
| **iBAQ** | Experimental, as IonQuant's: each protein's intensity over its length. |
| **Excluded mods** | Modifications left out of peptide and protein intensities, as IonQuant writes them: residues and mass, separated by ; (e.g. M15.9949;STY79.96633; n for the N-terminus). |

#### Tables

| Option | What it does |
|---|---|
| **FragPipe tables** | Also write FragPipe's combined_ion.tsv, combined_modified_peptide.tsv, combined_peptide.tsv, combined_protein.tsv and experiment_annotation.tsv, with FragPipe's columns, so that FragPipe-Analyst reads XNova's results. lfq_proteins.tsv (XNova's protein table) is always written. |
| **MSstats** | Also write MSstats.csv: every ion in every run, for MSstats. |
| **Site table** | Also write lfq_sites.tsv: each modification site's intensity per sample, as IonQuant's site reports give them (the columns are XNova's own, keyed like sites.tsv). A peptide counts for a site where its best PSM localizes the modification there. With Site localization (Scoring & output tab) on, sites take their localization probabilities; with it off, only the sites a peptide leaves no choice about count. |
| **Min site probability** | Localization probability (0 to 1) a peptide's best PSM must give a site for the peptide's intensity to count there. Default 0.75, as FragPipe's. |

#### Experiment design

| Option | What it does |
|---|---|
| **Samples** | Each run's experiment (condition) and replicate. Runs with the same experiment and replicate are fractions of one sample, summed; a run left empty is a sample of its own, named by its file. The peptide and protein tables have one column per sample; experiment_annotation.tsv lists them for FragPipe-Analyst. |

#### MS1 peak tracing

| Option | What it does |
|---|---|
| **Retention-time alignment** | How the runs' retention times are put on one scale. LFQ, SILAC and crosslink quantification trace each peptide around its aligned time, and the aligned time is also a rescoring feature (Predict retention time, Scoring & output tab).<br>• nonlinear (default): the median time of each peptide shared by several runs; landmarks that disagree are rejected by a robust fit, then a smooth monotone warp follows local gradient changes. Runs with fewer than 16 shared peptides keep the robust straight line.<br>• linear: one straight line per run, as XNova 1.2 and earlier and upstream Sage. |
| **LFQ q-value cutoff** | Only peptides (or crosslinks, by crosslink q-value) at or below this q-value are quantified, by LFQ and SILAC. Default 0.01 (1% FDR). |
| **MS1 tolerance** | Mass tolerance for tracing precursor isotopes in MS1, in ppm. Default 5; 10 for older or lower-resolution instruments. |
| **Ion mobility tolerance** | Runs with ion mobility (timsTOF) only: how far along ion mobility each precursor's MS1 signal is traced, in percent of its 1/K0, for SILAC and the XNova 2.5 tracing. Default 1%; sage.exe warns below 0.05% and above 4%. |
| **Min spectral angle** | Minimum agreement (0 to 1) between the observed and theoretical isotope envelope for a peak to be integrated. Default 0.7. |
| **Peak scoring** | Which peak of a precursor's MS1 trace is integrated, for SILAC and the XNova 2.5 tracing. The runs' traces are time-warped onto each other, and every point of the window around the expected retention time is scored over all runs together. The best point whose isotope envelope passes the min spectral angle is the apex; the peak extends to either side while the score stays above half the apex's (at most a fifth of the window each way).<br>• hybrid (default): spectral angle cubed × closeness to the expected time × square root of the relative intensity<br>• retention time: the point closest to the expected time<br>• spectral angle: the best agreement with the theoretical isotope envelope<br>• intensity: the most intense point |
| **Integration** | How each run's intensity is taken from the chosen peak, for SILAC and the XNova 2.5 tracing.<br>• sum over the peak (default): the run's trace summed between the peak's bounds, an area<br>• apex: the run's trace at the peak's apex |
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
