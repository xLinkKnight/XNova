<!-- nav -->
[Guide](README.md) · [Files](files.md) · [Database & enzyme](database.md) · [Modifications](modifications.md) · [Tolerances & spectra](spectra.md) · [Scoring & output](scoring.md) · [Crosslinking](crosslinking.md) · **Quantification** · [Design](design.md) · [Progress](progress.md) · [Annotated spectra](annotated-spectra.md) · [Raw-data viewer](raw-data-viewer.md) · [What XNova does](features.md) · [Benchmarks](benchmark.md)
<!-- /nav -->

# Quantification

Label-free (LFQ), labeling (SILAC, dimethyl and other MS1 labels), and isobaric (TMT, iTRAQ, DiLeu) quantification, of peptides and of crosslinks, and how their MS1 peaks are traced.

<p align="center">
  <a href="images/tab-quantification.png?raw=true"><img src="images/tab-quantification.png" alt="The Quantification tab in the dark theme"></a>
</p>

In the picture: the example's settings with label-free quantification switched on. The example search itself quantifies nothing. See also [quantification](features.md#label-free-and-isobaric-quantification) in what XNova does, and [SILAC.md](../SILAC.md).

What each kind of quantification writes:

| | Linear search | Crosslink search |
|---|---|---|
| Label-free | `lfq.tsv`: each peptide's intensity in every run; `lfq_long.tsv`: one row per peptide and run. With each run's own peaks (the default) also `lfq_proteins.tsv` (each protein group's intensity, MaxLFQ intensity and spectral count per sample), FragPipe's `combined_ion.tsv`, `combined_modified_peptide.tsv`, `combined_peptide.tsv`, `combined_protein.tsv` and `experiment_annotation.tsv` (for FragPipe-Analyst), with MSstats on `MSstats.csv`, and `lfq_sites.tsv` (each modification site's intensity per sample) | `crosslinks.lfq.tsv`: each crosslinked peptide pair's intensity in every run. With each run's own peaks also `crosslinks_lfq_residue_pairs.tsv` and `crosslinks_lfq_protein_pairs.tsv` (normalized and MaxLFQ intensities per sample) |
| Labeling (SILAC, dimethyl) | `silac.sage.tsv`: intensities and ratios to light per run; `silac_proteins.sage.tsv`: each protein's median ratio; FragPipe's `ion_label_quant.tsv`, `peptide_label_quant.tsv` and `protein_label_quant.tsv` per sample (several samples: a folder each) | `crosslinks.silac.tsv`: per crosslinked species; `crosslinks_silac_residue_pairs.tsv` and `crosslinks_silac_protein_pairs.tsv`: per linked residue pair and protein pair, per sample |
| Isobaric (TMT) | `tmt.tsv`: the reporter ions of every MS2 (or MS3, or ZOOM-HR) scan. With **TMT-Integrator** (on by default): `tmt_psms.tsv` (every PSM with reporter ions, what the filters made of it, its purity and precursor intensity) and, in `tmt-report/`, TMT-Integrator's reports with FragPipe's names and columns, `ratio_<level>_<normalization>.tsv` and `abundance_<level>_<normalization>.tsv` (levels gene, protein, peptide, modified-peptide; with a mod tag multi-site and single-site), `experiment_annotation.tsv` (for FragPipe-Analyst) and with **MSstatsTMT** `msstats_tmt.csv` | columns `tmt_1` ... of `crosslinks.sage.tsv`; in `tmt-report/` the crosslinks' reports per crosslinked species, residue pair and protein pair (`abundance_crosslink-species_MD.tsv`, `abundance_crosslink-residue-pair_MD.tsv`, `abundance_crosslink-protein-pair_MD.tsv`, and their ratios) |

A crosslink search with **Linear search** on (Crosslinking tab, on by default) writes the linear search's tables too.

### Label-free quantification with each run's own peaks

The default **Peak detection** follows IonQuant (Yu et al., Mol Cell Proteomics 2020 and 2021; reimplemented from the papers, no IonQuant code):

1. **Each run's own peak** of every ion (a peptide or crosslinked pair at one charge) the run identified, placed at the median time and 1/K0 of its PSMs there (on FAIMS runs at each PSM's time, below): the peak that holds that time (or ends just before it: an MS2 scan is often on a peak's tail), its apex within **RT tolerance**, at least **Min scans** MS1 scans and **Min isotopes** isotopes, the intensity as apex or area.
2. **Match-between-runs** for the runs that did not identify it: each run takes as donors the runs that agree with it best; a donor's ion is looked for at its time shifted by the ions around it; every transfer has an m/z-shifted decoy; an LDA score trained on the run's own identifications, and a mixture model, give each transfer a probability and an FDR (**MBR ion FDR**).
3. **Normalization** across runs, then peptide and protein intensities (**MaxLFQ**, or the sum of the top ions), per sample of the experiment design ([Design](design.md) tab).

**timsTOF runs** are read for quantification straight from their raw MS1 frames (**timsTOF MS1**: raw ion events, the default), as IonQuant reads them: every ion event of the frames (the search keeps at most 10,000 merged MS1 peaks per frame, of the 200,000 to 300,000 events a timsTOF Pro frame holds), within **timsTOF m/z tolerance** (10 ppm, as IonQuant's; single events scatter more than merged peaks: on a 2025 timsTOF SCP run 87% of an ion's events lie within 10 ppm and 98% within 15), and within the ion's own peak along 1/K0, traced inside the **IM tolerance** around it: summing the whole window would add the other ions at the same m/z and another mobility.

**FAIMS runs** are traced one compensation voltage at a time, as IonQuant does. A FAIMS method cycles its MS1 scans through the voltages, each of which passes other ions, so an ion traced across all MS1 scans falls to nothing in the other voltages' scans and its peak is mostly lost (on PXD054559, below, 19% of the identified ions got one that way). XNova reads each scan's voltage (Thermo .raw files: the scan's FAIMS CV while its voltage is on; mzML: the cvParam *FAIMS compensation voltage*, else the `cv=` of the filter string), gives each identification the voltage of its MS2 scans (recorded with each scan as the files are read: the MS1 scan just before an MS2 scan can be another voltage's, as on an Orbitrap Fusion Lumos, which takes the next voltage's MS1 scan before the MS2 scans of the voltage before it), looks for its peak in the MS1 scans of that voltage only, and matches ions between runs within a voltage. An ion identified at several voltages of a run gets their peaks summed there, as the fractions of a sample are. On FAIMS runs an identification's peak is looked for around each of its PSMs, and the most intense one kept, where runs without FAIMS take the median time of their PSMs: an ion picked for MS2 again far down its tail put the median off its peak (on PRIDE PXD019926, eight proteins crosslinked and run at three voltages on a Fusion Lumos, a BSA peptide came out 800 times below its replicate that way; ratios between replicates more than 10-fold off their median went from 19 to 6 of 355). The log names the voltages. On PXD054559's 12 fractions (FAIMS at -40, -60 and -80 V; a TMT plex, quantified here label-free as a test), 75,881 of 87,037 identifications got a peak (16,772 with the voltages traced together) and 8,766 of 9,104 proteins an intensity (5,219). Labels (SILAC, dimethyl) are traced the same way on FAIMS runs: each species at the voltages it was identified at. **XNova 2.5 tracing** still reads all MS1 scans together; the log warns.

Checked on PRIDE PXD014415 (6 human-only and 6 human+yeast Orbitrap Fusion Lumos runs; yeast peptides in the human-only runs are false): 2.0% of the yeast peptides that could have been transferred into a human-only run were (XNova 2.5's tracing: 85%), and human proteins came out at the expected ratio after normalization (median log2 ratio 0.001, IQR 0.10, 3,348 proteins). With **MaxLFQ min ions** at 2 (the default), 15 of the 480 yeast proteins got an intensity in a human-only sample; at 1, FragPipe's value, 156.

Checked on PRIDE PXD014777 (HYE124 samples A and B, one 120-min run each on a 2018 timsTOF Pro; log2 A/B expected 0 for human, 1 for yeast, -2 for E. coli proteins): read from the raw frames, 107,422 of 109,358 identifications got a peak and 19,117 ions were matched between the runs; MaxLFQ gave E. coli -1.98, yeast +0.79 and human -0.04 (IQR 0.19), for 426, 1,709 and 4,145 proteins (at a **timsTOF m/z tolerance** of 15 ppm: E. coli -1.88 and yeast +0.75, with the same counts). From merged peaks: 99,023 identifications with a peak and 6,094 matched, E. coli -2.06, yeast +0.87 and human -0.06 (IQR 0.26), for 232, 1,124 and 3,565 proteins. (These runs use TDF compression type 1, which XNova decodes with a fix to timsrust's reader: before it, an ion's MS1 events scattered over hundreds of ppm.) On 21 fractions of RNA polymerase II crosslinked with DSSO (2025 timsTOF SCP), 10,508 of 10,791 linear identifications got a peak (9,020 from merged peaks) and 1,699 of 1,753 crosslinked ones (1,386); reading the raw frames took 308 s of the search's 1,249 s (847 s with merged peaks). A recent timsTOF benchmark with known ratios is still to be measured.

**Isotope envelopes.** A peak's isotopes are checked against the envelope of the ion's elemental formula: its residues, its modifications and, for a crosslink, the linker, with every element's isotopes (carbon, hydrogen, nitrogen, oxygen, sulfur and the rest). Each modification takes the formula closest to its mass, within 0.01 Da: from **Formula** (IonQuant's notation, `C(2)H(2)O;HO(3)P;2H(4)C(2)`), from Unimod for modifications picked there, or from XNova's common modifications (carbamidomethyl, oxidation, phospho, acetyl, TMT, SILAC and dimethyl labels and more); any other is taken as averagine of its mass. The search log says which. Labelled atoms (13C, 15N, 2H, 18O) add mass but no isotope peaks.

**Site table.** `lfq_sites.tsv` (**Site table**, on by default) gives each modification site's intensity per sample, as IonQuant's site reports do; IonQuant does not publish its columns, so these are XNova's own, keyed like `sites.tsv`: protein, gene, position, residue, modification, mass, a 15-residue sequence window, the best localization probability and localization q-value, the number of peptides, and per sample the intensity (summed as the protein table sums ions), MaxLFQ intensity (with **MaxLFQ min ions**, so a site seen through a single ion has none) and spectral count. A peptide counts for a site where its best PSM localizes the modification there with at least **Min site probability** (0.75). With **Site localization** (Scoring & output tab) off, only the sites a peptide leaves no choice about count. Peptides that localize to the same sites are counted once per charge (the most intense), so that positional isomers traced onto one MS1 peak are not counted twice. Terminal and fixed modifications have no sites, and **Excluded mods** does not apply. Checked on PXD014415 (methionine oxidation, its only localizable modification): 1,589 sites from 1,348 peptides with localization, 1,283 from 1,024 without. A phosphoproteome is still to be tried.

**XNova 2.5 tracing** keeps the earlier method: every identified precursor is traced in every run over one shared peak, with no per-run FDR (an absent peptide still gets the noise in its window).

### Labeling: SILAC, dimethyl and other MS1 labels

<p align="center">
  <a href="images/tab-quantification-labeling.png?raw=true"><img src="images/tab-quantification-labeling.png" alt="The Quantification tab's labeling section in the dark theme"></a>
</p>

In the picture: the example crosslink search with **Mode** labeling and SILAC triplex labels (FragPipe's SILAC3 workflow).

**Labels** are written as IonQuant and FragPipe write them (reimplemented from FragPipe's documentation and IonQuant's README and changelog, no IonQuant code): for **Light**, **Medium** and **Heavy**, the labelled sites, then the label's mass, the items separated by `;`. Sites are residues (A-Z), `n` (the peptide N-terminus), `c` (the C-terminus) and `*` (any residue; a residue named on its own takes its own mass): `K8.014199;R10.008269` for Lys8 and Arg10, `Kn28.0313` for light dimethyl, `c4.008491` for 18O. A site at mass 0 carries no label (`K0;R0`, light SILAC), and a channel left empty is not searched. A light label of its own (dimethyl) is added as a fixed modification. The **Label presets** set SILAC duplex, SILAC triplex (FragPipe's SILAC3 workflow), dimethyl duplex and triplex. Every peptide is searched light and in each channel, with all of its labelled sites labelled; see [SILAC.md](../SILAC.md).

**Tracing.** Each identified peptide (and crosslinked species) is traced in MS1 in every channel at once, around the aligned time of its best identification, in every run, and all channels are integrated over one shared peak (MS1 peak tracing, below); a run's channels, which co-elute, share one time warp. A run's most intense channel keeps its area; each other channel takes that area times its ratio to it, the median of the ratios of their matching isotope peaks in each scan of the peak, weighted by intensity (as MaxQuant takes a SILAC ratio): interference on one isotope or in a few scans moves it much less than a sum. A channel is quantified in a run only where its own peak is one (**Min scans**, **Min isotopes**, **Min spectral angle**, below) and where its trace follows the most intense channel's: their Pearson correlation over the peak at least **Min channel correlation** (default 0; -1 turns the check off), since labels co-elute and a trace that does not follow is another ion or noise. A channel whose monoisotopic peak lies one to five isotope spacings above another channel's, within twice the MS1 tolerance (Lys4 over light, a d4-labelled linker), sits on that channel's isotope peak: its monoisotopic peak is left out of the ratio. On FAIMS runs a species is traced at the compensation voltages it was identified at (above). **Re-quantify** (on by default, as IonQuant's) quantifies every channel, also those without an identification of their own; off, a channel keeps its intensity only in the runs that identified it.

**FragPipe's label tables** (**FragPipe tables**, on by default), one set per sample of the experiment design ([Design](design.md) tab; one sample: in the results folder; several: a folder each, as FragPipe writes one per experiment), with the columns FragPipe's documentation gives them:

* `ion_label_quant.tsv`: one row per peptide ion (light form and charge) the sample identified in any channel: its label count (labelled sites), each channel's modified peptide (blank where that channel was not identified), intensity, traced MS1 scans, isotopes, apex retention time (seconds, as FragPipe's), log10 Kullback-Leibler divergence of its isotope envelope from the theoretical one, and best PSM probability (1 - PEP); the log2 ratios ML, HL and HM; the Pearson correlations LM, LH and MH of the channels' traces over the peak;
* `peptide_label_quant.tsv`: per modified peptide, the log2 ratios of its ions' summed intensities, over the ions that have both channels of the ratio (one charge state's light is not paired with another's heavy), the best correlations and probabilities;
* `protein_label_quant.tsv`: per protein group, how many ion ratios it has and their median, its peptides picked by **Peptide-protein uniqueness** (unique+razor by default, unique or all: the label-free tables' protein groups and razor assignment).

In these tables, as in XNova's own, a channel keeps its intensity in a run only where its own peak is one: at least **Min scans** MS1 scans with its monoisotopic peak, **Min isotopes** isotopes (IonQuant's feature criteria) and an isotope envelope at the **Min spectral angle**; otherwise it is missing, and so is its ratio. With **Normalize ratios** (on by default, as IonQuant's normalization) each level's log2 ratios are centred on the median of those within 1.5-fold, which corrects unequal mixing: switch it off for samples mixed at known ratios other than 1:1. FragPipe also writes `combined_*_label_quant.tsv` tables across experiments, whose columns it does not document; XNova leaves them out (`silac.sage.tsv` has every run).

**XNova's own tables** keep their columns: `silac.sage.tsv` (every channel's intensity over the shared peak and its ratio to light, per run), `silac_proteins.sage.tsv` (each protein group's median ratio per run, its peptides picked by Peptide-protein uniqueness) and `crosslinks.silac.tsv`; their channels pass the same criteria as the label tables'. Crosslink searches also write `crosslinks_silac_residue_pairs.tsv` and `crosslinks_silac_protein_pairs.tsv`: per pair of linked residues and of proteins (named as the label-free pair tables name them) and per sample, each channel's intensity summed over the pair's species and the median ratio of its species to light. Crosslinks between channels (**Mixed crosslinks**) are identified, not quantified; the log counts them.

**Isotope-labelled crosslinkers** (Crosslinking tab, **Isotope-labelled linker**: BS3-d0/d4, DSS-d0/d12): the linker's light and heavy forms are searched and then quantified as two channels with the same tracing and settings, the heavy form at the retention-time offset the deuterium gives it, into `crosslinks.linker_labels.tsv`, `crosslinks_linker_labels_residue_pairs.tsv` and `crosslinks_linker_labels_protein_pairs.tsv`. See [CROSSLINKING.md](../CROSSLINKING.md#quantification); on PRIDE PXD004107 (HSA, BS3-d0/d4 mixed 1:1, 1:2, 1:4) the residue pairs' median log2 heavy/light came out at -0.31, +0.88 and +1.86 (the paper's manual quantitation: -0.27, 0.99, 1.96).

**Checked on PRIDE PXD022659** (Pino et al., J Proteome Res 2021): HeLa cells labelled with Lys8 and Arg10, heavy and light lysates mixed at known shares, one DDA run of each mix (Q Exactive HF-X), all eight runs in one search, each its own sample, **Normalize ratios** off. The SILAC benchmark of Mol Cell Proteomics 2025 (24:100980, Fig. 3) ran FragPipe 20 (IonQuant 1.9.8, re-quantify on), MaxQuant and Proteome Discoverer on the same series; its numbers are read here from the figure, to about ±0.1. Median log2 heavy/light of the peptides (`peptide_label_quant.tsv`), and how many:

| Heavy share | 70% | 50% | 30% | 10% | 1% | 0.1% |
|---|---|---|---|---|---|---|
| Designed | +1.22 | 0 | -1.22 | -3.17 | -6.63 | -9.96 |
| XNova, re-quantify on | +1.18 (14,505) | -0.14 (14,495) | -1.42 (14,576) | -3.44 (9,438) | -6.84 (1,720) | -2.76 (668) |
| XNova, re-quantify off | +1.18 (7,420) | -0.14 (9,109) | -1.43 (6,991) | -3.52 (2,887) | -7.32 (180) | (none) |
| XNova 2.6.5, re-quantify on | +1.20 (15,283) | -0.15 (15,147) | -1.46 (15,478) | -3.50 (10,484) | -4.92 (2,640) | -2.46 (1,488) |
| FragPipe | +1.19 (15,633) | -0.17 (15,786) | -1.58 (15,245) | -3.66 (9,114) | -3.96 (1,907) | -1.8 (1,156) |
| MaxQuant | +1.0 (12,459) | -0.26 (11,960) | -1.33 (12,854) | -2.88 (13,017) | -3.27 (9,712) | -3.12 (8,956) |

From 70% to 30% heavy, XNova's peptide ratios lie within 0.46 to 0.54 (root mean square) of the designed ratio, with a mean absolute deviation of 0.26 to 0.30 (FragPipe's, from the figure: about 0.5 and 0.22; MaxQuant's mean absolute deviation about 0.16); its proteins (`protein_label_quant.tsv`, unique+razor) within 0.41 to 0.43, IQR 0.21 to 0.26, for 2,178 to 2,264 proteins. At 10% heavy the peptides lie within 0.86 (FragPipe about 1.1), and the 1% heavy mix is measured at -6.84 (1,720 peptides; designed -6.63), where FragPipe's re-quantified heavy channels gave -3.96 and XNova 2.6.5's -4.92: the channel correlation check leaves out a heavy channel whose trace does not follow the light one, mostly another ion at its m/z. At 0.1% heavy that no longer suffices (668 peptides, median -2.76), and in the run without heavy 576 peptides still got a heavy channel (2.6.5: 1,345). Against 2.6.5 the robust ratios and the correlation check cost 5% of the peptides from 70 to 30% heavy and took their ratios' root mean square deviation from 0.61-0.73 to 0.46-0.54. With **Re-quantify** off a ratio needs both channels identified in the run: half as many peptides, closer to the designed ratio (peptides within 0.35 to 0.42, mean absolute deviation 0.20 to 0.22; proteins within 0.27 to 0.41, IQR 0.18 to 0.23), and the 1% heavy mix measured at -7.32 (180 peptides, 53 proteins), which none of the benchmark's DDA tools measured (its DIA tools did); at 0.1% heavy none. The offset of about -0.15 at 50% heavy is the sample's (incorporation or mixing): FragPipe, MaxQuant and Proteome Discoverer show it too. Each search took about 2.5 minutes on 16 threads; the label tables add about 20 s.


### Isobaric quantification at TMT-Integrator's level

<p align="center">
  <a href="images/tab-quantification-isobaric.png?raw=true"><img src="images/tab-quantification-isobaric.png" alt="The Quantification tab's isobaric sections in the dark theme"></a>
</p>

In the picture: a linear search with TMT-16, MS2 reporters and TMT-Integrator's defaults.

**Reporter ions.** Every label type FragPipe offers: TMT-0, TMT-2, TMT-6, TMT-10, TMT-11, TMT-16, TMT-18, TMT-35, iodoTMT-6, iTRAQ-4, iTRAQ-8, sCLIP-6, IBT-16, DiLeu-12, DiLeu-1, DeAla-13, Trp-2, and custom masses. Reporter m/z come from the reagents' isotope compositions: TMT and TMTpro as Thermo Fisher lists them; TMT-35's deuterated TMTproD channels (127D ... 135CD) each 2.922 mDa above the TMTpro channel with one 13C in place of the 2H (127D 127.1340, as Thermo Fisher gives it); iTRAQ from C6H13N2+; DiLeu from C7H16N+ with 13C, 15N and 2H (Frost et al. 2015's 117c and 118b agree). sCLIP-6, IBT-16, DeAla-13 and Trp-2 have no masses built in (their papers' tables could not be checked): **Reporter m/z** gives them. Each reporter is the most intense centroid within the **Mass tolerance** of its m/z, read from every centroid of the scan (before the search keeps a spectrum's 150 most intense peaks, which could leave out a weak channel); a reporter's window is at most half the distance to its nearest neighbour, so that no peak counts for two channels (TMT-35's deuterated channels are 23 ppm from their partners: 11.5 ppm windows). **Quant level** MS2 reads the identification's scan, MS3 its SPS-MS3 scan, ZOOM-HR the high-resolution quantification scan the Orbitrap Astral Zoom's TMT HR mode takes of the same precursor (the scan of the pair with the narrower m/z range; untested, as there is no public data yet). With **Signal-to-noise**, a Thermo .raw file read directly gives each reporter's noise (and resolution) from its centroids' label data (sage-plus-raw), as ThermoRawFileParser's noise arrays give them in an mzML.

**TMT-Integrator's seven steps** (Chang et al., Nat Commun 2026; reimplemented from the paper, with TMT-Integrator's Apache-2.0 source for what the paper leaves out):

1. **Filters.** The PSMs are the linear search's at 1% PSM and peptide FDR whose protein group is at 1% (crosslinks: at 1% CSM and crosslink FDR); probability is 1 - PEP (crosslinks: 1 - their q-value). A PSM is left out below **Min PSM probability**, **Min purity** (the precursor's share of the MS1 intensity in its isolation window: its isotopes within 10 ppm in the MS1 scan before the MS2 scan, at its compensation voltage on a FAIMS run; not computed for timsTOF runs), in the lowest **Min intensity (percent)** of its plex by summed reporter intensity, without the label (unless **Allow unlabeled**) or with it on S (unless **Allow overlabel**), of a contaminant (`contam_`) or an **Exclude proteins** accession, against the **Peptide-gene** and **Peptide-protein uniqueness**, below **Min NTT**, with a reference of 0 (no reporter signal), or, for Thermo .raw files, failing **Min resolution** or **Min SNR**. Then **Best PSM**: of one peptide ion's PSMs in one run, the one with the highest summed reporter intensity. `tmt_psms.tsv` lists every PSM and what step 1 made of it.
2. **Ratios** to the reference, log2: a **reference sample** (the channel whose sample name holds the **Ref sample tag**) or a virtual one (the mean of the PSM's channels above 0, the default; or their sum or median); none aggregates the intensities themselves. TMT-35's TMTpro and TMTproD channels are two sub-plexes, each with its own reference (**Ref D sample tag**). **PSM norm** then centres each channel's ratios in 10 retention-time bins.
3. **Groups**: gene (FASTA `GN=`), protein (the PSM's razor protein group), peptide, modified peptide, and with a **Mod tag** the multi-site and single-site forms of that modification (sites localized at **Min site probability** by XNova's localization, or as the search placed them at 0; not yet tried on a phosphoproteome).
4. **Outliers**: per group, plex and channel, ratios outside Q1 - 1.5 IQR and Q3 + 1.5 IQR (groups of 4 PSMs or more).
5. **Aggregation**: the median of the PSMs' ratios, or their median weighted by precursor intensity.
6. **Normalization**: MD (each sample's median ratio taken off), GN (MD, then scaled to the median MAD), SL+IRS (sample loading and internal reference scaling, Plubell et al. 2017, on abundances; TMT-Integrator's own SL+IRS differs), or none; **All** writes None, MD and GN.
7. **Abundance** = ratio + log2 of the entry's reference intensity: the mean over plexes (as TMT-Integrator's code; its paper says median) of the summed intensity of its 3 most intense PSMs, each its precursor's MS1 peak (its ion's own peak in its run, as IonQuant gives it) weighted by the reference's share of the reporter intensity, or with **MS2** the reference's reporter intensity; a plex without the entry counts at the smallest found. A report lists an entry whose best PSM reaches **Min best peptide probability**.

**Plexes and channels** are on the [Design](design.md) tab: each run's plex (the runs, fractions, of one plex share it; without one, all runs are one plex, `plex1`), and each plex's channels, in rainbow colours: their sample names (default `<plex>_<channel>`), conditions and replicates, the bridge (the reference sample, marked as such or found by the reference tag in its name) and the empty or carrier channels (left out, as `NA`), typed in, imported from a FragPipe annotation file (`<experiment>_annotation.txt`), or laid out by its planner. sage.exe takes them as `quant.tmt_settings.plexes` (a list of `{"plex", "channels": [{"channel", "sample", "condition", "replicate", "role"}]}` or `{"plex", "annotation": "<file>"}`). The sample names are the reports' columns.

**Hyperplexing** (SILAC on top of the isobaric labels: Mode labeling and a label type both set): each MS1 label gets the plex's channels as sub-plexes of its own, which only its PSMs fill, as TMT-Integrator's `light_subplex` and `heavy_subplex` do: a light PSM's reporters are the light samples', a heavy one's the heavy samples'. The reports get a column per channel and label (`<sample>_light`, `<sample>_heavy`), `tmt_psms.tsv` a `label` column, and a peptide's light and heavy forms are one entry. With Normalization None and the MS1 reference intensities, a channel's light and heavy abundances share its sample, so their split follows the labelling, as in dynamic SILAC. Checked on PRIDE PXD004725 (Welle et al., Mol Cell Proteomics 2016, doi:10.1074/mcp.M116.063230: human fibroblasts pulsed with 13C6 Lys and Arg, ten time points in TMT10, eight Q Exactive Plus fractions; and five of the time points run alone): the proteins' median heavy fraction rose through the channels from 0.21 (0 h) to 0.72 (8 days), against 0.04 to 0.79 in the single runs, the compression MS2 reporters show (the paper also took SPS-MS3); for the 418 to 431 proteins with 20 PSMs or more, the hyperplexed heavy fractions followed the single runs' with Pearson r 0.54, 0.71 and 0.65 at 12 h, 36 h and 3 days (0.28 at 8 days, when most proteins are nearly all heavy).

**Crosslinks** go through the same steps at three levels of their own: the crosslinked species (the peptide pair with its modifications), the residue pair (a unique crosslink) and the protein pair. With MD or GN each channel's median (and MAD) comes from the linear search's proteins of the same plexes when it quantified 100 or more (**Normalize with linear peptides**): crosslinks are too few to centre on themselves.

**Checked on PRIDE PXD005486** (D'Angelo et al. 2017; Orbitrap Fusion, TMT-10: E. coli lysate with 12 human proteins spiked in at known amounts, giving designed ratios of 1 to 40 between channels; all 13 MS2-quantified and all 13 SPS-MS3-quantified fractions, re-runs included), as the TMT-Integrator paper measured it: each spike-in protein's ratio between two channels from the protein-level abundances (MD), for the 336 channel pairs of its Supplementary Data 1, against the designed ratio. Median observed ratio for designed ratios of 1, 2, 4, 5, 10, 20 and 40, and the median |log2(observed / designed)|, against FragPipe's, MaxQuant's and Proteome Discoverer's from the same table:

| | 1 | 2 | 4 | 5 | 10 | 20 | 40 | median \|log2 error\| |
|---|---|---|---|---|---|---|---|---|
| MS2, median: XNova | 1.01 | 1.73 | 2.58 | 4.38 | 8.01 | 13.70 | 22.23 | 0.369 |
| MS2, median: FragPipe | 1.03 | 1.64 | 2.19 | 4.02 | 7.53 | 10.40 | 19.50 | 0.478 (MaxQuant 0.477, PD 0.557) |
| MS2, weighted: XNova | 1.05 | 1.87 | 3.27 | 5.12 | 9.63 | 17.53 | 32.42 | 0.247 |
| MS2, weighted: FragPipe | 1.01 | 1.82 | 3.17 | 5.05 | 9.57 | 17.16 | 30.93 | 0.259 (MaxQuant 0.318) |
| MS3, median: XNova | 1.05 | 1.91 | 3.43 | 5.11 | 9.85 | 18.23 | 39.93 | 0.236 |
| MS3, median: FragPipe | 1.04 | 1.87 | 3.48 | 5.12 | 9.89 | 18.11 | 38.61 | 0.245 (MaxQuant 0.235, PD 0.295) |
| MS3, weighted: XNova | 1.06 | 1.93 | 3.62 | 5.64 | 10.97 | 19.73 | 40.74 | 0.259 |
| MS3, weighted: FragPipe | 1.07 | 1.92 | 3.49 | 5.61 | 10.83 | 20.24 | 40.42 | 0.264 |

The E. coli proteins, equal in every channel, came out at a median log2 ratio of +0.001 (IQR 0.15 in MS2, 0.18 in MS3) for 2,278 proteins in MS2 and 2,124 in MS3 (FragPipe 2,413 and 2,230; MaxQuant 2,221 and 2,026; PD 2,313 and 2,181); 32,882 of 50,235 PSMs (MS2) and 30,100 of 39,728 (MS3) passed step 1. Each search took 10 to 15 s on 16 threads.

**Checked on PRIDE PXD054559** (Zuniga et al. 2024; TMTpro 35-plex, Orbitrap Exploris 480 with FAIMS, 12 fractions: 8 HEK293T and 8 HCT116 samples in each of the TMTpro and the deuterated TMTproD sub-plexes, and bridges): 97,123 PSMs at 1% FDR, 73,838 used, 8,308 proteins; every channel, the deuterated ones too, had its reporter in more than 99% of the used PSMs. The HEK293T / HCT116 log2 ratios of the 8,293 genes from the TMTpro channels and from the TMTproD channels agree with R² 0.951 (slope 1.00; the TMT-Integrator paper: 0.94), with a median CV of 5.1 to 5.4% within each cell line and sub-plex. These runs used FAIMS (-40, -60 and -80 V), traced per compensation voltage: 75,717 of the 86,779 identified ions got a precursor intensity in their runs, and 91% of the used PSMs (with the voltages traced together: 16,713 ions and 20%, and the abundances took the MS2 reference intensity), so the abundances take the MS1 reference intensity; the genes' reference intensities rank as those from the reporters do (Spearman 0.93). With the weighted median, whose weights are the precursor intensities, the two sub-plexes agree with R² 0.949 (0.941 with the voltages traced together) and the median CV is 6.5 to 6.8% (7.2 to 7.6%). A plex where fewer than half of the used PSMs have a precursor intensity still takes the MS2 reference intensity (the log says so).

The crosslink levels ran on the guide's DSSO ribosome example with immonium ions as stand-in reporters (that data has no isobaric labels): 653 of 4,079 crosslink-spectrum matches used, 478 species, 415 residue pairs and 238 protein pairs. They are untested on isobaric-labelled crosslinks, as are ZOOM-HR, SL+IRS on data with several plexes, and the PTM site reports.

## Every option

<!-- options:quantification -->
#### MS1 quantification

| Option | What it does |
|---|---|
| **Mode** | Which MS1 quantification:<br>• off<br>• label-free (LFQ): MS1 peak areas across all runs. Linear search: per peptide, in lfq.tsv. Crosslink search: per crosslinked peptide pair (link-site isomers can't be told apart in MS1), in crosslinks.lfq.tsv; runs are aligned on crosslinks identified in several runs. LFQ needs Predict retention time (Scoring & output tab): sage.exe switches it on.<br>• labeling: SILAC, dimethyl or other MS1 labels (Labeling, below): every peptide is searched light and in each labelled channel, and each channel's intensity and ratio to light are written per peptide, protein and crosslink.<br>Both need MS1 spectra in the files. Isobaric labels (TMT) are set below, apart. |
| **Peak detection** | How each run's MS1 peaks are found.<br>• each run's own peaks (default; IonQuant's approach, Yu et al. 2020, 2021): every identified ion's peak in the runs that identified it (min scans, min isotopes, apex or area), then match-between-runs with a controlled FDR for the runs that did not, then normalization; peptide and protein intensities (MaxLFQ) and FragPipe's tables. Settings below.<br>• XNova 2.5 tracing: every identified precursor traced in every run over one shared peak, as XNova 2.5 and upstream Sage (no per-run FDR: an absent peptide still gets the noise in its window). Kept for comparison; MS1 peak tracing settings below. |
| **Presets** | LFQ-MBR: FragPipe 24's LFQ-MBR workflow (IonQuant's defaults, m/z tolerance 10 ppm, MaxLFQ min ions 1). Defaults: XNova's label-free defaults. Neither changes the experiment design. |
| **Long-form table** | lfq_long.tsv, next to lfq.tsv: one row per peptide and run, with the run's intensity, whether that run identified the peptide by MS2 itself (ms2_confirmed; otherwise the intensity was found by matching between runs), the peak's apex, integration bounds and FWHM in the run's own retention times, its isotope spectral angle, and a row-level extraction q-value from a decoy traced the same way in the same run (a diagnostic of each run's extraction, not a calibrated match-between-runs FDR). Default on; switch off for very large studies (peptides × runs rows). |

#### Labeling

| Option | What it does |
|---|---|
| **Label presets** | Sets Light, Medium and Heavy:<br>• SILAC duplex: Lys8 (13C6 15N2) and Arg10 (13C6 15N4) heavy<br>• SILAC triplex, FragPipe's SILAC3 workflow: Lys4 (2H4) and Arg6 (13C6) medium, Lys8 and Arg10 heavy<br>• dimethyl duplex and triplex (Boersema et al. 2009): light +28.0313 (CH2O), medium +32.0564 (CD2O), heavy +36.0757 (13CD2O with NaBD3CN) on every K and peptide N-terminus. The light label is added as a fixed modification (leave it out of the Modifications tab); an acetylated protein N-terminus stays unlabelled. A dimethylated lysine does not crosslink.<br>custom: labels typed below. |
| **Light** | The light channel's labels, in IonQuant's notation (FragPipe's Light): the labelled sites, then the label's mass, each such item separated by ;. Sites are residues (A-Z), n (the peptide N-terminus), c (the C-terminus) and * (any residue; a residue named on its own takes its own mass). SILAC: K0;R0 (light is unlabelled; 0 names a site without a label). Chemical labels: Kn28.0313 (dimethyl), added as fixed modifications. |
| **Medium** | The medium channel's labels, in the same notation, as full masses: K4.025107;R6.020129 (Lys4, Arg6) for SILAC triplex, Kn32.056407 for dimethyl. Empty: no medium channel. |
| **Heavy** | The heavy channel's labels: K8.014199;R10.008269 (Lys8, Arg10) for SILAC, Kn36.07567 for dimethyl. Empty: no heavy channel. Usual SILAC labels: Lys4 4.025107 (2H4), Lys6 and Arg6 6.020129 (13C6), Lys8 8.014199 (13C6 15N2), Arg10 10.008269 (13C6 15N4); C-terminal 18O labelling c4.008491.<br>Every peptide is searched light and in each channel, with all of its labelled sites labelled (no mixed states), so the search takes 2 or 3 times as long. A SILAC-labelled lysine still crosslinks. results.sage.tsv and crosslinks.sage.tsv get a silac_channel column. |
| **Re-quantify** | On (default, as IonQuant's): every channel of an identified peptide (or crosslinked species) is quantified, also those without an identification of their own, over the same MS1 peak. Off: a channel is quantified only in the runs where it was identified itself, so a ratio needs both channels identified. |
| **Min channel correlation** | A channel other than a run's most intense one is quantified there only when its MS1 trace over the shared peak follows the most intense channel's: their Pearson correlation is at least this (-1 to 1). Labels co-elute, so a trace that does not follow is another ion, or noise. Default 0; -1 turns the check off. On a SILAC dilution series (PRIDE PXD022659, re-quantify on) the check kept 95% of the peptides from 70 to 30% heavy and took their ratios from within 0.57-0.67 to within 0.50-0.58 of the design (root mean square), and it measured the 1% heavy mix at log2 -6.8 (designed -6.6), where re-quantified heavy channels of other ions otherwise gave -4.7. Higher values keep fewer peptides with ratios a little closer (0.5: 86% of them, within 0.48 to 0.55). |
| **Min scans** | Labeling (FragPipe's label tables and XNova's own): a channel keeps its intensity in a run only where its own peak has at least this many MS1 scans with its monoisotopic peak, and at least Min isotopes isotopes, and its isotope envelope reaches the Min spectral angle (MS1 peak tracing, below); otherwise it counts as missing (IonQuant's feature criteria). On a SILAC dilution series (PRIDE PXD022659) they cut the 1:1 peptide ratios off by more than 2-fold from 12.5% to 7.3%. Default 3; the same setting as Min scans of label-free quantification. |
| **Min isotopes** | Labeling: the isotope peaks (of the first three) a channel's peak needs in a run. Default 2; the same setting as Min isotopes of label-free quantification. |
| **Mixed crosslinks** | Off (default): a crosslink joins peptides of one channel, since they come from the same cells. On: also crosslinks between channels (light-heavy), e.g. when lysates were mixed before crosslinking; they are identified (crosslinks.sage.tsv, silac_channel mixed) but not quantified. |
| **Peptide-protein uniqueness** | Which peptides count for a protein's ratios (protein_label_quant.tsv, silac_proteins.sage.tsv), as in label-free quantification:<br>• unique+razor (default): its unique peptides, and each shared peptide for the protein group with the most peptides<br>• unique: its unique peptides only<br>• all: every peptide it has |
| **Normalize ratios** | The label tables' log2 ratios (ion, peptide and protein) centred on the median of the ratios within 1.5-fold, as IonQuant normalizes them (its changelog, 1.5.5), which corrects unequal mixing. Switch it off for samples mixed at known ratios other than 1:1. silac.sage.tsv and silac_proteins.sage.tsv are never normalized. The same setting as Normalize across runs of label-free quantification. |
| **FragPipe tables** | Also write FragPipe's label tables, ion_label_quant.tsv, peptide_label_quant.tsv and protein_label_quant.tsv, with FragPipe's columns: each channel's intensity, the log2 ratios ML, HL and HM, the Pearson correlations of the channels' traces, traced MS1 scans, isotopes, apex retention time, isotope-envelope divergence (log10 KL) and best PSM probability. One set per sample of the experiment design (several samples: a folder each). silac.sage.tsv and silac_proteins.sage.tsv are always written. The same setting as FragPipe tables of label-free quantification. |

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
| **Experiment design** | Each run's condition, biological and technical replicate, fraction, batch, plex and type: on the Design tab. Runs with the same condition, replicate and technical replicate are one sample's fractions, summed; technical replicates are columns of their own; runs only identified, or excluded, are no sample's. Without a design, each run is a sample of its own. experiment_annotation.tsv and design.tsv list them. |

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

#### Isobaric labels (TMT, iTRAQ, DiLeu)

| Option | What it does |
|---|---|
| **Label type** | The isobaric labelling kit (FragPipe's label types). Reporter ions are read into tmt.tsv, one row per scan (crosslink searches: columns tmt_1 … of crosslinks.sage.tsv), and with TMT-Integrator below into its reports. Reporter m/z come from the reagents' isotope compositions: TMT and TMTpro as Thermo Fisher lists them, TMT-35's deuterated channels 2.9 mDa above their partners, iTRAQ and DiLeu from their reporters' formulas. sCLIP-6, IBT-16, DeAla-13 and Trp-2 have no masses built in: give them below, as for custom masses.<br>Add the label's modifications on the Modifications tab: Fixed on the peptide N-terminus (^). On K: Fixed for linear searches, but Variable for crosslink searches, since a crosslinked lysine carries no label and a fixed label would block every lysine link. |
| **Reporter m/z** | The reporter ions' m/z, one per channel in the label type's order, separated by commas (custom masses: as many channels as m/z). |
| **Quant level** | Where the reporter ions are read:<br>• MS2: the identification's MS2 scan<br>• MS3: its SPS-MS3 scan (default, as XNova 2.6 and earlier)<br>• ZOOM-HR: the high-resolution quantification scan the Orbitrap Astral Zoom's TMT HR mode takes of the same precursor (the scan of the pair with the narrower m/z range). Untested: no public data yet.<br>Reporters are read from every centroid of the scan, before the search keeps its most intense peaks. |
| **Mass tolerance** | Reporter ion tolerance: the most intense peak within it is taken. Default 20 ppm (FragPipe's; 10 in its Astral workflow). |
| **Signal-to-noise** | Reporter signal-to-noise instead of intensity: Thermo .raw files read directly take each reporter's noise from the file's centroid data (as do TMT-Integrator's min resolution and min SNR); mzML files need noise arrays (ThermoRawFileParser -N). |
| **TMT-Integrator** | Integrate the reporter ions into reports at the gene, protein, peptide and site levels with TMT-Integrator's seven steps (Chang et al., Nat Commun 2026): PSM filters, ratios to a reference, grouping, outlier removal, aggregation, normalization and abundances. Reports go to tmt-report/ with FragPipe's file names and columns (ratio_<level>_<normalization>.tsv, abundance_<level>_<normalization>.tsv, experiment_annotation.tsv), with tmt_psms.tsv listing every PSM and what the filters made of it. Off: tmt.tsv only. |
| **Presets** | FragPipe 24's TMT workflows: label type, quant level and TMT-Integrator's settings (TMT10, TMT10-MS3, TMT10-bridge, TMT10-phospho, TMT16, TMT16-MS3, TMT18-Astral, TMT35, iTRAQ4). Defaults: sage.exe's, FragPipe's TMT10 workflow values. Neither changes the plexes' channels. |
| **Define reference** | What each PSM's ratios are taken to (TMT-Integrator's step 2):<br>• reference sample: one channel of each plex, the sample whose name holds the ref sample tag (a pooled bridge sample)<br>• virtual (default, FragPipe's workflows): the mean of the PSM's channels above 0<br>• virtual sum, virtual median: their sum, their median (TMT-Integrator's config-only choices)<br>• none: no ratios, the reporter intensities themselves are aggregated (TMT-Integrator's raw abundance, add_Ref -2; Analysis type abundance)<br>TMT-35's deuterated and non-deuterated channels are two sub-plexes, each with its own reference. |
| **Ref sample tag** | Part of the reference sample's name, found in exactly one channel of each plex. Default Bridge. |
| **Ref D sample tag (TMT-35)** | The same for TMT-35's deuterated sub-plex. Default Pool. |
| **Group by** | The levels reports are written at (step 3): all (default; gene, protein, peptide and modified peptide, with a mod tag also multi-site and single-site), or one. Genes come from the FASTA headers (GN=); a protein without one counts under its accession. |
| **Normalization** | Step 6, at each level:<br>• None<br>• MD (default): each sample's median ratio taken off<br>• GN: MD, then each sample scaled to the median MAD of all<br>• SL+IRS: sample loading, then internal reference scaling (Plubell et al. 2017), on abundances; an abundance report only<br>• All: None, MD and GN, a report each |
| **Log2 transform** | Ratios and abundances on the log2 scale (default on). |
| **MSstatsTMT** | Also write tmt-report/msstats_tmt.csv: the PSMs step 1 kept, each channel's reporter intensity, in MSstatsTMT's input format (ProteinName, PeptideSequence, Charge, PSM, Mixture, TechRepMixture, Run, Fraction, Channel, Condition, BioReplicate, Intensity). A reference sample is its condition Norm. |

#### Plexes and channels

| Option | What it does |
|---|---|
| **Plexes** | Each run's plex (the runs, fractions, of one plex share it) and each plex's channels: their samples, conditions and replicates, the bridge (the pooled reference of Define reference: Reference sample) and the empty or carrier channels. All on the Design tab, with FragPipe annotation files importable and a planner for a balanced layout. With no plex given, all runs are one plex, plex1. |

#### PTM reports

| Option | What it does |
|---|---|
| **Mod tag** | The modification of PTM reports, as residue(mass) separated by commas: S(79.9663),T(79.9663),Y(79.9663) for phospho, K(114.0429) for ubiquitin; none (default) for global reports. With a tag, only PSMs carrying it count, and the multi-site and single-site reports are added. |
| **Min site probability** | A site is localized at this localization probability or more (Site localization, Scoring & output tab): -1 global reports (default); 0 sites as the search placed them; above 0 (e.g. 0.75) XNova's localization probability. Multi-site and single-site reports are untested on data. |

#### Filtering and aggregation

| Option | What it does |
|---|---|
| **Peptide-gene uniqueness** | Step 1:<br>• keep all PSMs (default)<br>• no PSMs mapping to multiple genes in the dataset (another gene the PSMs show)<br>• no PSMs mapping to multiple genes in the FASTA |
| **Peptide-protein uniqueness** | Step 1: unique+razor (default; a shared peptide counts for the protein group with the most peptides) or unique only. |
| **Min PSM probability** | Step 1: PSMs below this probability (1 - posterior error probability; crosslinks: 1 - their q-value) are left out, on top of the 1% FDR. Default 0.9. |
| **Min purity** | Step 1: the precursor's share of the MS1 intensity in its isolation window (the MS1 scan before the MS2 scan, at its compensation voltage on a FAIMS run; its isotopes within 10 ppm). PSMs below are left out. Default 0.5. Not computed for timsTOF runs, whose PSMs are kept. |
| **Min intensity (percent)** | Step 1: the share of each plex's PSMs with the lowest summed reporter intensity left out. Default 0.05 (5%; FragPipe's phospho workflows 0.025). |
| **Min resolution** | Step 1, Thermo .raw files: a PSM is left out if a channel with S/N 1 or more has a lower resolution. Default 0 (FragPipe's Astral workflow 45,000). |
| **Min SNR** | Step 1, Thermo .raw files: a PSM is left out if its channels' summed S/N is lower. Default 0 (FragPipe's Astral workflow 1,000). |
| **Min best peptide probability** | A report lists an entry only if its best PSM's probability reaches this. Default 0.9 (FragPipe's workflows; its tab shows 0). |
| **Min NTT** | Step 1: the enzymatic termini a peptide needs (2 for a fully enzymatic one, 1 for a semi-enzymatic one). Default 0. |
| **Aggregation method** | Step 5: each group's ratio per channel is the median of its PSMs' (default), or their median weighted by precursor intensity (better for large fold changes in MS2 data, Chang et al. 2026). |
| **Best PSM** | Step 1: of the PSMs of one peptide ion (sequence, charge and mass) in one run, only the one with the highest summed reporter intensity counts (default on). |
| **PSM norm** | Step 2: each channel's ratios normalized by retention time, in 10 bins per plex (default off). |
| **Allow overlabel** | Step 1: keep PSMs labelled on S (when the search allowed it; default on). |
| **Allow unlabeled** | Step 1: keep PSMs without the label (default off). DiLeu, DeAla and custom masses have no tag mass to check: every PSM counts as labelled. |
| **Outlier removal** | Step 4: per group, plex and channel, ratios outside Q1 - 1.5 IQR and Q3 + 1.5 IQR left out (groups of 4 PSMs or more; default on). |
| **Exclude proteins** | Step 1: PSMs of proteins whose accession holds one of these, separated by commas (e.g. sp\|,tr\|); none (default). Contaminants (contam_) are always left out. |

#### Ratio to abundance

| Option | What it does |
|---|---|
| **Reference intensity** | Step 7: abundance = ratio + log2 of each entry's reference intensity, the mean over plexes of the summed intensity of its 3 most intense PSMs, each:<br>• MS1 (default): its precursor's MS1 peak (its ion's own peak in its run), weighted by the reference's share of the reporter intensity<br>• MS2: the reference's reporter intensity |
| **Print reference intensity** | Add each plex's reference intensity (RefInt_<plex>) to the reports. |
| **Analysis type** | TMT-Integrator's config-only abn_type: ratio (default) takes every PSM's ratios to the reference; abundance aggregates the reporter intensities themselves (no ratios; normalization None or SL+IRS; raw2abundance_ reports). |

#### Isobaric crosslinks

| Option | What it does |
|---|---|
| **Crosslink levels** | Reports of the crosslinks (their CSMs at 1% CSM and crosslink FDR, through the same steps): per crosslinked species (the peptide pair with its modifications), per residue pair (a unique crosslink) and per protein pair (abundance_crosslink-species_MD.tsv, abundance_crosslink-residue-pair_MD.tsv, abundance_crosslink-protein-pair_MD.tsv). |
| **Normalize with linear peptides** | MD and GN take each channel's median (and MAD) from the linear search's proteins of the same plexes when it quantified 100 or more (crosslinks are few); otherwise the crosslinks' own. |
<!-- /options:quantification -->

<!-- pager -->
← [Crosslinking](crosslinking.md) · [Guide](README.md) · [Design](design.md) →
<!-- /pager -->
