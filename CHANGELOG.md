# Changelog
All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

### Added
- **Spectra in the results explorer**: when XNova opens the explorer, a peptide's details (and a quantified peptide's) end with its PSMs in every run, and a crosslink's (and a residue pair's) with its CSMs (the same two peptides and link sites, either way round), best first, at any q-value, with each run's sample, scan, charge, retention time, mass error, score and q-value. **Best spectrum**, or a click on one, opens a spectrum window: the list beside the raw-data viewer's panels of the match (the annotated MS2 first, the precursor in its MS1 scan or frame with the isolation window, the chromatogram of its isotopes, and for timsTOF runs the mobilogram with its fitted peak), stepped with the arrow keys, saved as SVG, PDF or PNG, or opened in the whole raw-data viewer. Runs moved since the search are marked and can be located from the window. XNova reads the search's matches once, when the first list is asked for (PRIDE PXD014415: 660,445 PSMs in 2 s).

- **Chromatograms across runs**: a peptide's or crosslink's precursor in every run over one retention-time window (its first three isotopes), with where each run identified it, the label-free peak taken (from `lfq_long.tsv`) and whether that run identified it or the peak was matched between runs, its intensity and apex; from the Spectra section and the spectrum window (PXD014415: 12 Thermo runs traced in 8 s).
- **What if…** under a linear match's annotated MS2 (raw-data viewer and explorer): the same spectrum annotated with an edited peptide (a modification moved by clicking residues, or any ProForma, another charge), mirrored under the match's, with the peaks and intensity each explains.
- **Statistics**: limma's moderated t-test and moderated paired t-test (Smyth 2004, fitFDist prior; p-values within 0.03% of limma 3.58.1 on PXD014415), vsn (as vsn 3.70's justvsn, within 0.0002 log2) and quantile normalization (preprocessCore), MinProb and k-nearest-neighbour imputation, multidimensional scaling as limma's plotMDS; label-free modification sites as quantities (`lfq_sites.tsv`); derived quantities (peptides or sites summed into proteins or genes, or relative to their protein); profiles of up to 20 rows across the samples.
- **Pathways** page: over-representation (hypergeometric, Benjamini-Hochberg, odds ratio) and 1D annotation enrichment (Cox & Mann 2012: Mann-Whitney U, score) of a comparison's genes against GMT gene sets, imported into the browser or from a `genesets` folder beside sage-gui; dot plot, table, each set's genes.
- **Search diagnostics** on the QC page: the search's steps from its log, target and decoy scores, precursor and fragment mass errors (overall, per run, against m/z), identifications in RT x m/z, charges, lengths and missed cleavages.
- **Trace** page (when XNova serves the page): any ProForma peptide traced in every run (isotope XICs over the whole runs, apex, the MS2 spectra that isolated it, the nearest annotated), and diagnostic ions in every MS2 spectrum of a run (86,863 spectra in 6 s).
- Help (**?**) on the cards; **Save view… / Open view…** (the page's changes as a file); **Print / PDF** in the light theme; a pop-out window for every figure.

### Changed
- sage-gui opens every results explorer through its local server (before: only very large experiments'), on port 47913 (another free port if that one is taken), so that the page keeps its address, and the changes the browser keeps for it, from one session to the next. Changes made in a double-clicked `explorer.html` stay with the file's page. The raw-data viewer's page may be framed by this server's own pages only.

## [v2.8.1] - 2026-12-17

### Fixed
- sage.exe's log counts the target PSMs at 1% FDR as `results.sage.tsv` holds them ("discovered N target peptide-spectrum matches at 1% FDR"). Up to 2.8.0 it also counted the decoys at q <= 1% (PRIDE PXD014415: 340,833 logged, 337,460 target PSMs in the table and the results explorer). The count was only logged: no result file changes.

## [v2.8.0] - 2026-12-13

### Added
- **Results explorer** (`explorer.html` in every results folder; guide page `docs/explorer.md`): one page that opens in any recent web browser, offline, and can be shared. An overview (runs, identifications, quantities, what needs attention, a volcano plot and the samples' PCA); the experiment with each run's acquisition time and instrument and the **LC and MS methods read from Thermo raw files** (LC system, gradient drawn as a chart, flow, column oven; resolutions, AGC targets, injection times, scan ranges, isolation windows, collision energies, top N, dynamic exclusion); the search settings; **QC over acquisition time** (identifications, identification rate, spectra, TIC, injection times, mass errors, retention-time shift, peak width, match-between-runs, missed cleavages and charges per run, each run's MS1 TIC, a heat map of every metric), with runs unlike their condition (robust z), drifts over the sequence (Spearman's ρ) and outliers within a condition (Dixon's Q, Grubbs) named; the proteins, peptides and crosslinks at 1% FDR with search, filters and each one's details (values by condition, comparisons, a protein's peptides along it); **comparisons the user chooses** (any conditions on each side; Welch's, Student's or a paired t-test or Mann-Whitney U; Benjamini-Hochberg, Bonferroni or none; values needed per side; imputation; normalization; cut-offs) with volcano plots, results tables, the ratios' distribution by organism and ANOVA or Kruskal-Wallis across conditions; PCA, sample correlation and clustered heat maps; distributions, CVs, completeness and overlaps (Venn, UpSet). **The design can be changed on the page**: conditions renamed, merged, recoloured, reordered and assigned (by hand, from names, from a sample sheet), samples left out, replicates and batches set; every statistic follows, the changes are kept in the browser and export as `design.tsv` for the Design tab. A protein's **sequence view** maps its peptides, modification sites and crosslinks onto its sequence (a strip of the whole protein with crosslink arcs, the residues in lines of ten, the peptides in lanes), coloured by coverage, abundance, unique or shared peptides, confidence, PTM localization probability or crosslinks. Every figure can be edited (text, font, sizes, colours, journal widths) and downloaded as SVG, PNG or CSV; figures larger than their card (heat maps of hundreds of rows) scroll inside it with their labels kept in view. Light and dark themes over red blood cells drifting in the background (still for people who ask their system for reduced motion). Checked on label-free (PRIDE PXD014415), TMT (PXD005486), SILAC (PXD022659) and crosslink (PXD029252) results, and on 13,000 synthetic samples.
- **The explorer's tables as Parquet** (`explorer/` beside `explorer.html`): runs with their QC metrics, TIC traces, samples, proteins, peptides, crosslinks, sites, protein sequences and each quantity matrix, each a Delta Lake table (Parquet file and `_delta_log`), with `manifest.json`; for pandas, polars, R, DuckDB or Spark. An experiment of more than 12 million quantities gets a page that reads these tables instead of holding them: sage-gui opens it through its local server, and a double-clicked page asks for the folder. 13,000 samples of 2,000 proteins: written in 7 s, the overview shown 3.5 s after opening.
- **A walkthrough in the guide** (`docs/walkthrough.md`): one label-free experiment (PRIDE PXD014415) from its raw files to its results, step by step: setting up and running the search in sage-gui, opening the results explorer (after the search, later, without XNova, from the command line), checking the design and the runs' quality, finding proteins, and the analyses: comparisons with their settings, several conditions, PCA, distributions, figures for a paper, and the tables as CSV or Parquet. With pictures of the explorer.
- `sage --explorer <results folder>` writes the explorer for a folder searched before; `--no-explorer` or `"write_explorer": false` leaves it out of a search. sage-gui: **Open results explorer** on the Progress tab and in the bottom bar (writing it first for an older folder).

### Fixed
- sage-gui's bar at the bottom of the window wraps its buttons and messages to a second row when they do not fit, instead of running them under the usage meters of the Progress tab (with the new Open results explorer button, the search's status reached the meters at 1400 points wide). The search's status now sits at the right of the bar, beside the meters.

## [v2.7.0] - 2026-12-13

### Added
- **Design tab** (after Quantification): the experiment design of the Files tab's runs in a table made for hundreds of them. Select runs by click, drag, Shift+click, Ctrl+click or Ctrl+A (with a filter and "only runs not assigned yet"), then set their condition, biological replicate (numbered on as runs join a condition; fractions that follow each other stay one sample), technical replicate, fraction, batch, plex or type; double-click a cell to type; right-click for a run's menu. Undo (Ctrl+Z), redo (Ctrl+Y) and reset cover every change. **Parse file names**: click a token of a run's name to pick that position in every selected run (delimiters `_`, `-`, space, `.` and others; letters and digits apart; counted from the end; the folder's name), with suggestions of what each position holds (a date, a condition, replicates, fractions, plexes, run numbers) and regular expressions with named groups. Conditions can be renamed and merged. Sample sheets come in from CSV or TSV files, the clipboard, FragPipe manifests and MSstats or MSstatsTMT annotations (each column's meaning chosen before it is applied), and go out as `design.tsv`, a FragPipe manifest or an MSstats or MSstatsTMT annotation. The guide has a page for it (`docs/design.md`).
- **Isobaric plexes on the Design tab**: each plex's channels in a grid in rainbow colours (red to violet, as the kits' vial labels); select cells by click, rectangle drag, Ctrl or Shift, a channel or a plex, then give them a condition (replicates numbered on over the plexes), mark the **bridge** or an **empty** (or carrier) channel, name them, or copy the first plex's layout to every plex. Checks say when a plex lacks its bridge, when channels without a sample would be reported (and counted in a virtual reference), and when conditions confounded with plexes would be hidden by a virtual reference or removed by SL+IRS without a bridge. A **planner** lays out conditions and their numbers of samples over as few plexes as they need, each condition spread evenly and moved between channels from plex to plex, the bridge in one channel of every plex.
- **Run types** (`quant.experiments[].type`): `linear` (a crosslink search's linear control: searched for linear peptides only, the linear search switched on for it, left out of the crosslink tables), `identify` (searched, no quantification's sample: a library or QC run) and `exclude` (not searched).
- **Technical replicates** (`tech_rep`): a column of their own in the tables (`<condition>_<rep>_TR<n>`), one biological replicate in `MSstats.csv`; `msstats_tmt.csv` takes them as TechRepMixture.
- `quant.experiments` also takes each run's `fraction` (isobaric reports and MSstatsTMT number a plex's fractions with it), `batch` and `plex` (the isobaric plex; a run's experiment still is its plex when no run has one).
- Channel roles in `quant.tmt_settings.plexes` (`"role": "bridge"` or `"empty"`): the bridge is the reference sample whatever its name holds; an empty channel is left out, as sample `NA`. MSstatsTMT's input calls a bridge `Norm`.
- `design.tsv` in the results: the design the search used, one row per run (an isobaric search: per run and channel) with its type, plex, fraction, technical replicate, batch, channel, role, sample, condition and biological replicate, for statistics after the search.

- **Fractionated samples** (SEC, SCX, high-pH fractions of one sample): label-free normalization no longer compares a sample's fractions with each other. With several samples, each run's factor is fitted so that the ions' intensities summed over each sample's fractions change least from sample to sample (MaxLFQ's delayed normalization, fitted with Huber then Tukey weights), and each sample's level is the trimmed median of its ions' log ratios to the sample with the most ions; a single fractionated sample keeps its fractions as they are; designs without fractions are normalized run against run as before. The log names the runs with the lowest and highest factor. On PRIDE PXD016470 (Millikin et al. 2020; K562 with E. coli at 1x and 2x, 6 fractions, 3 injections each, 36 runs), proteins in all six samples: E. coli at median log2 2x/1x +1.005 (IQR 0.214; 94.5% within 0.5 of +1) and human at -0.018 (IQR 0.183; 96.3% within 0.5 of 0), where the run-to-run normalization gave +0.958 (IQR 0.643; 69%) and -0.219 (IQR 0.517; 69%). On PRIDE PXD014415, its human and human+yeast runs regrouped as four samples of three fractions: human at +0.0002.
- Match-between-runs keeps to the same or adjacent fractions when the runs have fraction numbers, as MaxQuant does.
- Design tab: **Fractions of one sample** gives the selected runs one condition and replicate and numbers their fractions; setting a condition on runs whose names hold fractions but have no fraction numbers says that each became a sample of its own; the Conditions list counts samples and their fractions.
- **A sample per SILAC label** (hyperplexing; `quant.tmt_settings.plexes[].label`; Design tab: a column per plex and label, a lane): each label's channels take samples and conditions of their own, reported under their own names, with their own conditions in `experiment_annotation.tsv` and `msstats_tmt.csv`. Switching it on copies the plex's samples into the lanes as they were reported (`<sample>_<label>`), so nothing changes until they are edited. Each lane is checked on its own (its bridge, its conditions), as each label's channels are normalized apart.
- **sage.exe checks the isobaric layout** and says in its log what the Design tab says under the grid: channels without a sample where others have names, one condition per plex (or per label's lane) with a virtual reference (with SL+IRS, which removes the differences between them) or with bridges, bridges marked under a virtual reference, and channels annotated for a SILAC label the search does not have.
- **Label swaps** (`quant.experiments[].labels`, `quant.reference_condition`; Design tab: Labels, under the runs): the condition each MS1 label (SILAC, dimethyl, or an isotope-labelled linker's light and heavy forms) carries in each run. XNova's label tables (`silac.sage.tsv`, `silac_proteins.sage.tsv`, `crosslinks.silac.tsv` or `crosslinks.linker_labels.tsv`, and the crosslinks' residue-pair and protein-pair tables) then add each condition over the reference condition whichever label carries it, per sample and as the median over the samples (with how many samples, and the log2 spread between them, which shows replicates that disagree), so that a label-swapped replicate points the same way as the others. Checked on PRIDE PXD001675 (C3 vs C3b, BS3-d0/d4 mixed both ways): the species quantified in both mixtures agree once oriented (r +0.85, raw heavy/light -0.85). The Design tab sets them for the selected runs, swaps light and heavy, picks the reference and says which samples are swapped; the log says the same.
- **Channel check after the search** (`tmt-report/channel_qc.tsv`; crosslink searches also `channel_qc_crosslinks.tsv`): each channel's summed reporters (its loading) against the median of its plex's sample channels'; a sample channel under 10% (empty, or the wrong label type), one over 5 times (a carrier channel left in) and a channel marked empty that holds over 30% are named in the log. On PRIDE PXD005486 (TMT-10) the channels lay between 0.91 and 1.12 of the plex's median; 127N marked empty (96%), or a search as TMT-11 (131C, 2%), each flagged its one channel.

### Changed
- **The guide and the hover hints explain with examples:** the Modifications table column by column (targets and their termini, masses, names, neutral losses, how a modification is searched), the motif syntax with six motifs (N-glycosylation sequon, proline-directed, basophilic, acidic, SUMO, RGG), common setups (phospho, TMT, N-glycosites, ubiquitin remnants, protein N-terminal acetyl, pyro-Glu); the Design tab's common designs step by step, regular expressions and sample sheets; enzymes and custom enzyme rules; your own crosslinker.
- The experiment design and the plexes' channels moved from the Quantification tab to the Design tab; the Quantification tab says what the design holds, with a button to open it.
- FragPipe-Analyst's `experiment_annotation.tsv` needs one replicate number per column: with technical replicates the columns of a condition are numbered 1, 2, ... there (`MSstats.csv` and `design.tsv` keep them technical replicates).

### Fixed
- Two channels of one plex given the same sample name shared one report column name (`<sample>_<plex>`); each now takes its channel after the name.

## [v2.6.6] - 2026-12-12

### Added
- **Isotope-labelled crosslinkers** (quantitative crosslinking; `crosslink.heavy_linker`, the heavy form's extra mass: BS3-d4 and BS2G-d4 4.025107, DSS-d12 12.075321; sage-gui: Crosslinking tab, **Isotope-labelled linker**, d4 and d12 buttons; non-cleavable linkers; quantification phase 5). Every spectrum is searched with both forms (each link one linker molecule, a multivalent species all light or all heavy), their matches competing for it; `crosslinks.sage.tsv` gets a `linker_label` column, and xiVIEW's CSV, the mzid (a donor `xl_donor_heavy`), ProXL and the Annotated spectra viewer carry each match's own linker mass. Both forms of each identified species are then quantified as SILAC channels are, into `crosslinks.linker_labels.tsv`, `crosslinks_linker_labels_residue_pairs.tsv` and `crosslinks_linker_labels_protein_pairs.tsv`. A deuterated form elutes earlier: it is traced at the offset with the most species quantified in both forms, searched from 0 towards the time between the two forms' identifications, which runs ahead of the peaks. On PRIDE PXD004107 (human serum albumin, BS3-d0/d4 mixed 1:1, 1:2 and 1:4, three LTQ Orbitrap Velos runs each, Fischer et al. 2013): 1,686 crosslink-spectrum matches and 184 unique crosslinks at 1% FDR, 48 to 95 crosslinked species with a ratio per run; the heavy form traced 8 s earlier (its identifications 22 s); median log2 heavy/light of the species -0.27, +0.88 and +1.91, of the residue pairs -0.31, +0.88 and +1.86 (median absolute deviation 0.39 to 0.49), where the paper's manual quantitation gave -0.27, 0.99 and 1.96 and its XiQ -0.36, 0.75 and 1.81.
- **Hyperplexing** (SILAC on top of isobaric labels, TMT-Integrator's `light_subplex` / `heavy_subplex`): with SILAC labels and a label type both set, each MS1 label gets the plex's channels as sub-plexes of its own, which only its PSMs fill; the reports get a column per channel and label (`<sample>_light`, `<sample>_heavy`), `tmt_psms.tsv` a `label` column, `experiment_annotation.tsv` and the MSstatsTMT input a sample per channel and label, and a peptide's light and heavy forms are one entry. On PRIDE PXD004725 (Welle et al., Mol Cell Proteomics 2016: dynamic SILAC with 13C6 Lys/Arg, ten time points in TMT10, eight Q Exactive Plus fractions, and five time points run alone): the proteins' median heavy fraction rose through the channels from 0.21 (0 h) to 0.72 (8 days), against 0.04 to 0.79 in the single runs (MS2 reporter compression); for proteins with 20 PSMs or more, Pearson r 0.54, 0.71 and 0.65 with the single runs at 12 h, 36 h and 3 days.
- **Min channel correlation** (`lfq_settings.min_channel_correlation`, sage-gui: Quantification tab, Labeling): a SILAC or dimethyl channel other than a run's most intense one is quantified there only when its MS1 trace over the shared peak follows the most intense channel's, with a Pearson correlation of at least this (default 0; -1 turns the check off). Labels co-elute, so a trace that does not follow is another ion or noise.

### Changed
- Labeling: a channel whose monoisotopic peak lies one to five isotope spacings above another channel's, within twice the MS1 tolerance (Lys4 over light; a d4 linker), sits on that channel's isotope peak: its monoisotopic peak is left out of the ratio, as XiQ does. Lys8 / Arg10 duplexes are not affected.
- **SILAC and dimethyl ratios are measured robustly.** A run's most intense channel keeps its area; each other channel takes that area times its ratio to it, the median of the ratios of their matching isotope peaks in each scan of the peak, weighted by intensity (as MaxQuant takes a SILAC ratio), where it was each channel's own area over the peak. Interference on one isotope or in a few scans moves the median much less than the sum. With the channel correlation check, on PRIDE PXD022659 (HeLa Lys8/Arg10, heavy and light mixed at known shares, one DDA run each; re-quantify on): peptide ratios within 0.46 to 0.54 of the design (root mean square) from 70 to 30% heavy, where they were within 0.61 to 0.73 (FragPipe on the same series: about 0.5), for 5% fewer peptides (14,505 to 14,576); mean absolute deviation 0.26 to 0.30 (0.31 to 0.37); proteins (`protein_label_quant.tsv`) within 0.41 to 0.43 (0.51 to 0.57); at 10% heavy within 0.86 (1.24; FragPipe about 1.1); the 1% heavy mix measured at log2 -6.84 (designed -6.63), where re-quantified heavy channels of other ions gave -4.92 (FragPipe -3.96). With re-quantify off, peptides within 0.35 to 0.42 (0.56 to 0.64), mean absolute deviation 0.20 to 0.22.
- **XNova's own SILAC tables** (`silac.sage.tsv`, `silac_proteins.sage.tsv`, `crosslinks.silac.tsv`) apply the per-channel criteria of the label tables (min scans, min isotopes, min spectral angle): on PXD022659 `silac_proteins.sage.tsv` lies within 0.60 to 0.71 of the design from 70 to 30% heavy, where it was within 1.9 to 2.0, for 3,103 to 3,248 proteins (4,336 to 4,348).
- `peptide_label_quant.tsv` takes each ratio from the summed intensities of the peptide's ions that have both channels, where it took each channel's highest ion intensity (which could pair one charge state's light with another's heavy).

### Fixed
- **FAIMS runs: SILAC and dimethyl quantification traces each species at the compensation voltages it was identified at** (its MS2 scans' own), as label-free quantification does, where it read the MS1 scans of all voltages together: a FAIMS run's other voltages pass other ions. On PRIDE PXD019926 (unlabelled DSSO crosslinks, Orbitrap Fusion Lumos, three voltages per run, searched as a duplex) all 256 crosslinked species were traced at their voltages; light intensities came closer between replicates (mean absolute log2 deviation 0.88 and 0.82, against 0.96 and 0.85), and the absent heavy channel got a value (noise) for 37 to 45 species instead of 124 to 141. No public FAIMS SILAC data with known ratios was found to check ratios on.

## [v2.6.5] - 2026-12-12

### Added
- **Isobaric quantification at TMT-Integrator's level** (`quant.tmt_settings`; reimplemented from Chang et al., Nat Commun 2026, with TMT-Integrator's Apache-2.0 source for what the paper leaves out; `licenses/README.md`):
  - **label types**: every one FragPipe offers, TMT-0, TMT-2, TMT-6, TMT-10, TMT-11, TMT-16, TMT-18, TMT-35, iodoTMT-6, iTRAQ-4, iTRAQ-8, sCLIP-6, IBT-16, DiLeu-12, DiLeu-1, DeAla-13 and Trp-2 (`quant.tmt`: `"Tmt35"`, `"Itraq8"`, ... or FragPipe's names, `"TMT-35"`), and custom masses (`{"User": [...]}`). Reporter m/z from the reagents' isotope compositions (TMT-35's deuterated channels 2.922 mDa above their partners, 127D 127.1340 as Thermo Fisher gives it; DiLeu as Frost et al. 2015); sCLIP-6, IBT-16, DeAla-13 and Trp-2 take theirs from `reporter_mz` (no masses built in: their papers' tables could not be checked).
  - **reporters**: read from every centroid of the scan, where they were taken from the 150 peaks the search keeps (a weak channel could be missing); `quant_level` MS2, MS3 or ZOOM-HR (the Orbitrap Astral Zoom's TMT HR scans of the same precursor; untested, no public data); `tolerance` (20 ppm), each window at most half the distance to the nearest other reporter (TMT-35: 11.5 ppm). **Signal-to-noise from Thermo .raw files read directly**: each reporter's noise and resolution from its centroid's label data (sage-plus-raw's `read_scan_labels`), where S/N needed mzML files converted with noise arrays.
  - **TMT-Integrator's seven steps** (`integrator`, on by default): PSMs at 1% PSM and peptide FDR whose protein group is at 1%, filtered by `min_probability` (1 - PEP; crosslinks 1 - q-value), `min_purity` (the precursor's share of the MS1 isolation window, from the MS1 scan before the MS2 scan), `min_percent`, `min_resolution` and `min_snr` (Thermo .raw files), `min_ntt`, `unique_gene`, `unique_peptides`, `allow_overlabel`, `allow_unlabeled`, `exclude_proteins` and contaminants, then `best_psm`; ratios to a `reference` (`sample` with `ref_tag`/`ref_d_tag`, virtual `average`, `sum` or `median`, or `none`), `psm_norm`; grouping (`group_by`: gene, protein, peptide, modified peptide, with a `mod_tag` multi-site and single-site at `min_site_probability`), `outlier_removal`, `aggregation` median or weighted; `normalization` None, MD, GN, SL+IRS or all; abundances from the MS1 (`ms1_intensity`) or MS2 reference intensity, `log2`, `print_ref_intensity`, `analysis` ratio or abundance. FragPipe 24's workflow values by default.
  - **plexes**: the experiment design's experiments (all runs one plex without one); each plex's channels (`plexes`: sample, `NA` to leave a channel out, condition, replicate) listed or read from a FragPipe annotation file.
  - **reports** in `tmt-report/` with FragPipe's names and columns: `ratio_<level>_<normalization>.tsv`, `abundance_<level>_<normalization>.tsv` (`raw2abundance_` without ratios), `experiment_annotation.tsv` for FragPipe-Analyst, `msstats_tmt.csv` for MSstatsTMT (`msstats`); `tmt_psms.tsv`: every PSM, what step 1 made of it, its purity, precursor intensity and reporters. `tmt.tsv` keeps its columns.
  - **crosslinks** at three levels of their own, crosslinked species, residue pair and protein pair (`crosslink_levels`), from their CSMs at 1% CSM and crosslink FDR; MD and GN by the linear search's protein medians of the same plexes when it has 100 or more (`crosslink_linear_normalization`).
  - sage-gui: the Quantification tab's isobaric sections (label type, quant level, tolerance, S/N, TMT-Integrator and its options, presets of FragPipe's TMT workflows, each plex's channels with FragPipe annotation files importable, PTM reports, the crosslink levels); user guide `docs/quantification.md`.
  - **Checked on PRIDE PXD005486** (E. coli + 12 human spike-ins, TMT-10, 13 MS2 and 13 SPS-MS3 fractions), against the TMT-Integrator paper's table of the 336 spike-in channel pairs: median |log2(observed / designed)| at the protein level (MD) 0.369 with the median and 0.247 with the weighted median in MS2 (FragPipe 0.478 and 0.259, MaxQuant 0.477 and 0.318, Proteome Discoverer 0.557), 0.236 and 0.259 in MS3 (FragPipe 0.245 and 0.264, MaxQuant 0.235, PD 0.295); designed 40-fold ratios came out at 22.2 (median) and 32.4 (weighted) in MS2 (FragPipe 19.5 and 30.9) and 39.9 in MS3 (38.6). E. coli proteins at log2 +0.001 (IQR 0.15 MS2, 0.18 MS3); 2,278 E. coli proteins in MS2 (FragPipe 2,413) and 2,124 in MS3 (2,230). **PXD054559** (TMTpro 35-plex, 12 FAIMS fractions): 8,308 proteins; the HEK293T / HCT116 ratios of the TMTpro and the deuterated channels agree with R² 0.951 (paper: 0.94); every channel's reporter in over 99% of the used PSMs. A plex where fewer than half of the used PSMs have a precursor intensity takes the MS2 reference intensity for its abundances (the log says so); PXD054559's FAIMS runs, traced per compensation voltage (next item), have one for 91%.
- **FAIMS runs: label-free and isobaric quantification follow the compensation voltages.** A FAIMS method cycles its MS1 scans through the voltages, each passing other ions, so an ion traced across all MS1 scans fell to nothing in the other voltages' scans: on PRIDE PXD054559 (Orbitrap Exploris 480, FAIMS at -40, -60 and -80 V) 19% of the identified ions got an MS1 peak and match-between-runs transferred none. Each scan now carries its voltage (`faims_cv` of `RawSpectrum` and `ProcessedSpectrum`: from Thermo .raw files read directly, the scan's FAIMS CV while its voltage is on; from mzML, the cvParam MS:1001581 at spectrum or scan level, else the `cv=` of the filter string), and `peak_detection: "features"` traces a run one voltage at a time, as IonQuant does: an identification takes the voltage of its MS2 scans (each scan's own, recorded as the files are read: on an Orbitrap Fusion Lumos the MS1 scan just before an MS2 scan is the next voltage's, as the method acquires the next voltage's MS1 scan before the MS2 scans of the voltage before it; on PRIDE PXD019926 none of 7,913 MS2 scans had the voltage of the MS1 scan before them), its peak is looked for in that voltage's MS1 scans only, match-between-runs transfers within a voltage, and an ion identified at several voltages of a run gets their peaks summed there, as the fractions of a sample are. The log names the voltages. On PXD054559: 75,717 of 86,779 identified ions get a precursor intensity (16,713 before) and 91% of the used PSMs (20%), so the plex's abundances take the MS1 reference intensity again (the genes' reference intensities rank as the reporters' do, Spearman 0.93); with the weighted median (TMT-Integrator weights each PSM by its precursor intensity) the HEK293T / HCT116 ratios of the TMTpro and TMTproD channels agree with R² 0.949 (0.941 before) and vary less within each cell line (median CV 6.5 to 6.8%; 7.2 to 7.6%); label-free, 75,881 of 87,037 identifications get a peak (16,772) and 8,766 of 9,104 proteins an intensity (5,219). On PXD019926 (Fusion Lumos, three voltages per run; eight proteins crosslinked with DSSO or DSS), taking each MS2 scan's own voltage instead of that of the MS1 scan before it gave a peak to 484 of 950 DSSO crosslink identifications (206), 286 of 366 DSS ones (121) and 363 of 525 linear peptide identifications (136). The TMT purity filter (`min_purity`) reads the MS1 scan before the MS2 scan at the MS2 scan's voltage. Runs without FAIMS are unchanged: PXD005486 (TMT, MS2 and MS3), PXD014415 (label-free) and a DSSO crosslink run give the same tables as before. XNova 2.5 tracing and SILAC still read all voltages together (the log warns).
- **FAIMS runs: an identification's MS1 peak is looked for around each of its PSMs, and the most intense one kept** (`peak_detection: "features"`, label-free and the precursor intensities of isobaric quantification), where it was looked for around their median time only. Data-dependent acquisition picks an ion again far down its tail, and the median then fell off the peak: on PRIDE PXD019926 (Fusion Lumos, three voltages per run; eight proteins crosslinked with DSSO or DSS, two replicates per set of voltages) a BSA peptide with PSMs at 32.5, 33.1 and 34.3 min was placed at 33.1 min, 0.6 min past its apex and outside the apex window, and came out 800 times below its replicate. Over the eight pairs of replicates, on the entries both builds quantify in both replicates (355), ratios more than 10-fold from their pair's median went from 19 to 6 and more than 4-fold from 39 to 15; Pearson r of the linear peptides' log2 intensities from 0.66-0.97 to 0.94-0.97, of the DSSO crosslinks' from 0.69 to 0.89 at -40, -55 and -70 V (0.82 to 0.80 at -50, -60 and -75 V, the spread of the log2 ratios down from 0.48 to 0.39). Identifications with a peak: linear peptides 397 of 525 (363), DSSO crosslinks 522 of 950 (484), DSS crosslinks 289 of 366 (286). Placing the trace at the best-scoring PSM (for that peptide the one at 34.3 min) or at the densest group of PSMs helped the crosslinks but not the linear peptides (r 0.88 to 0.60 in one pair); also tracing each run at every voltage another run identified the ion at added little (more entries quantified, which agreed less). On PRIDE PXD054559 (Orbitrap Exploris 480, FAIMS, TMT, 12 fractions): 77,143 of 86,779 identified ions get a precursor intensity (75,717), the weighted median's HEK293T / HCT116 ratios of the TMTpro and TMTproD channels agree with R-squared 0.951 (0.949), the median's unchanged (0.951); label-free, 77,315 of 87,037 identifications get a peak (75,881) and 257 ions are matched between runs (135). Runs without FAIMS keep the median time and give the same tables as before (PXD005486, PXD014415, the DSSO example run); on PXD014415 tracing each PSM would change little (0.3% more identifications with a peak, 2.03% false yeast transfers instead of 2.01%, human protein IQR 0.104 instead of 0.105).
- **Labeling at IonQuant's level** (SILAC, dimethyl and other MS1 labels; quantification phase 4, reimplemented from FragPipe's documentation and IonQuant's README and changelog, no IonQuant code):
  - **labels in IonQuant's notation** (FragPipe's Light, Medium and Heavy): `database.silac` takes `"light"`, `"medium"` and `"heavy"` as `K8.014199;R10.008269` or `Kn28.0313`: residues `A`-`Z`, `n` (the peptide N-terminus), `c` (the C-terminus, new: 18O labelling, `c4.008491`, UNIMOD:193) and `*` (any residue; a residue named on its own takes its own mass); a site at mass 0 is no label (`K0;R0`), an empty channel is not searched. XNova's earlier form (`channels`, `light` as a map) still reads; sage.exe writes it into `results.json`.
  - **re-quantify** (`lfq_settings.requantify`, on by default as IonQuant's `--requantify`): every channel of an identified species is quantified, as before; off, a channel keeps its intensity only in the runs that identified it.
  - **FragPipe's label tables** (`fragpipe_tables`, on by default), one set per sample of the experiment design (several samples: a folder each): `ion_label_quant.tsv`, `peptide_label_quant.tsv` and `protein_label_quant.tsv`, with the columns FragPipe's documentation gives them: each channel's modified peptide, intensity, traced MS1 scans, isotopes, apex retention time (seconds), log10 Kullback-Leibler divergence of its isotope envelope and best PSM probability; the log2 ratios ML, HL, HM; the Pearson correlations LM, LH, MH of the channels' traces; per protein the number of ion ratios and their median. In them a channel counts in a run only where its own peak has `min_scans` (3) MS1 scans with its monoisotopic peak, `min_isotopes` (2) isotopes and the `spectral_angle` (IonQuant's feature criteria). With `normalize` (on by default) each level's log2 ratios are centred on the median of those within 1.5-fold, as IonQuant normalizes them.
  - **protein ratios with Peptide-protein uniqueness** (`lfq_settings.proteins.uniqueness`: unique+razor by default, unique, all; the label-free tables' protein groups and razor assignment), in `protein_label_quant.tsv` and `silac_proteins.sage.tsv`.
  - **crosslinks**: `crosslinks_silac_residue_pairs.tsv` and `crosslinks_silac_protein_pairs.tsv`, per pair of linked residues and of proteins and per sample: each channel's intensity summed over the pair's species, and the median ratio of its species to light. Crosslinks between channels (`mixed_crosslinks`) are searched and identified as before, not quantified; the log counts them.
  - sage-gui: the Quantification tab's **Mode** (off, label-free, labeling) and a **Labeling** section: presets (SILAC duplex, SILAC triplex as FragPipe's SILAC3 workflow, dimethyl duplex and triplex), Light, Medium and Heavy checked as typed, Re-quantify, Min scans, Min isotopes, Mixed crosslinks, Peptide-protein uniqueness, Normalize ratios, FragPipe tables, and the experiment design. Configurations written by earlier versions read back as label strings.
  - **Checked on PRIDE PXD022659** (Pino et al., J Proteome Res 2021: HeLa Lys8/Arg10, heavy and light lysates mixed at 70, 50, 30, 10, 1 and 0.1% heavy, one DDA run each), against the designed ratios and FragPipe's on the same series (Mol Cell Proteomics 2025, Fig. 3, read from the figure): with re-quantify on, peptide medians of log2 H/L +1.20, -0.15, -1.46 and -3.50 at 70 to 10% heavy (designed +1.22, 0, -1.22, -3.17; FragPipe +1.19, -0.17, -1.58, -3.66), 15,147 to 15,478 peptides at 70 to 30% (FragPipe 15,245 to 15,786), within 0.61 to 0.73 of the design (RMSE) with a mean absolute deviation of 0.31 to 0.37 (FragPipe about 0.5 and 0.22); below 10-fold a re-quantified heavy channel is mostly another ion, as FragPipe's is. With re-quantify off: 7,230 to 9,415 peptides at 70 to 30%, within 0.56 to 0.64, mean absolute deviation 0.27 to 0.30, and 1% heavy measured at -7.36 (188 peptides; designed -6.63). The per-channel criteria took the 1:1 sample's peptide ratios off by more than 2-fold from 12.5% to 7.3%, and with the shared warp (below) to 5.4%.

### Changed
- sage-gui no longer warns about TMT with Thermo .raw files read directly, or asks to convert them for signal-to-noise.
- `silac_proteins.sage.tsv` takes each protein group's peptides as Peptide-protein uniqueness picks them (unique+razor by default), where it took the unique peptides of each protein; `unique` gives nearly the old table (groups of indistinguishable proteins now count as one).
- SILAC tracing: a run's channels share one time warp, found on their summed trace, where each channel's trace was warped on its own (by up to three quarters of the window), so that a weak or interfered channel could be shifted onto another peak. On PXD022659 (below) it took the 1:1 sample's protein ratios from an RMSE of 0.66 to 0.51 and the 10% heavy sample's protein IQR from 1.69 to 0.67 (label tables, re-quantify on); in `silac_proteins.sage.tsv` the IQR at 70, 50, 30 and 10% heavy went from 0.68, 0.49, 0.65 and 1.64 to 0.56, 0.48, 0.58 and 1.04.

### Fixed
- **FAIMS runs: the MS1 precursor finder of crosslink searches merges each MS2 scan's MS1 scan with the next one at the same compensation voltage** (`crosslink.precursors: "ms1"`, the default). It took the next MS1 scan of the file, on a FAIMS run another voltage's, which passes other ions. On PRIDE PXD019926 (Schnirch et al. 2020; Orbitrap Fusion Lumos; eight proteins prepared one by one, then their digests mixed; per crosslinker four 60-min runs at three voltages each), crosslink-spectrum matches at 1% FDR went from 1,419 to 1,464 with DSSO and from 499 to 507 with DSS, those explained by a precursor the finder added from 164 to 215 and from 44 to 54; unique residue pairs at 1% from 191 to 193 (DSSO) and from 108 to 102 (DSS: six pairs of one CSM each moved from q 0.008 to 0.012-0.025); neither build reported a link between two different proteins other than hemoglobin's alpha and beta chains. On PRIDE PXD054559 (Orbitrap Exploris 480, FAIMS at -40, -60 and -80 V; a TMT sample, 12 runs, 390,652 MS2 scans), each precursor the finder adds was checked against the ions the linear search identified at 1% FDR in the same run (same charge, mass within 10 ppm, a PSM within 0.5 min): 141,297 precursors for 117,568 spectra instead of 177,859 for 139,849; 6,266 of them are ions identified by MS2 scans at the spectrum's voltage (3,892 before) and 1,274 ions identified only at other voltages (8,670 before). Linear searches never ran the finder: PXD054559's TMT-35 search gives the same 97,123 PSMs, 69,347 peptides and 8,594 proteins at 1% and the same ratios. Runs without FAIMS are unchanged (PXD005486, PXD014415 and the DSSO example run).

## [v2.6.0] - 2026-12-11

### Changed
- **Quantification tab** in sage-gui, after Crosslinking: label-free (LFQ), SILAC / dimethyl and TMT quantification moved there from the Scoring & output tab, in three sections: MS1 quantification, MS1 peak tracing and Isobaric labels (TMT). The settings, the configuration files sage-gui writes and the results are unchanged. User guide: `docs/quantification.md`.

### Added
- **Label-free quantification at IonQuant's level** (`lfq_settings.peak_detection: "features"`, the new default; reimplemented from Yu et al., Mol Cell Proteomics 2020 and 2021, no IonQuant code):
  - each run's own peak of every identified ion, placed at the median time and 1/K0 of its PSMs in the run (a single PSM's 1/K0 can be another ion's: on PXD014777 the best one lay more than 0.01 from its ion's median in 32% of cases): the peak that holds that time or ends within a tenth of the window before it (MS2 scans are often on a peak's tail), else the highest one weighted by its distance, its apex within `rt_tolerance` (0.4 min), at least `min_scans` (3) MS1 scans and `min_isotopes` (2) isotopes (their traces compared smoothed), ion mobility within `mobility_tolerance` (0.05 1/K0), the intensity as `apex`, `area` or `auto` (`intensity_mode`);
  - match-between-runs with a controlled FDR (`mbr`: `ion_fdr` 0.01, `peptide_fdr`, `protein_fdr`, `rt_tolerance`, `mobility_tolerance`, `top_runs` 10, `min_correlation`): donor runs ranked by agreement, a local alignment around each transfer, m/z-shifted decoys, an LDA score trained on each run's own identifications and a mixture model;
  - normalization across runs (`normalize`; bins by the ions' mean intensity in the two runs, since binning by one run's noisy intensity gave equal ions a slope of -0.44 to +0.35 log2), and per sample of the experiment design (`quant.experiments`: each run's experiment and replicate; fractions summed) peptide and protein intensities: MaxLFQ (`proteins.maxlfq`; `min_ions` 2, as IonQuant's paper and MaxQuant, where FragPipe's workflows use 1), the top ions (`top_n`, `min_freq`, `min_experiments`), unique, razor or all peptides (`uniqueness`), iBAQ (experimental); `exclude_mods`;
  - new tables: `lfq_proteins.tsv`; FragPipe's `combined_ion.tsv`, `combined_modified_peptide.tsv`, `combined_peptide.tsv`, `combined_protein.tsv` and `experiment_annotation.tsv` (`fragpipe_tables`, on by default), for FragPipe-Analyst (their columns checked against its reader's code, not run in it); `MSstats.csv` (`msstats`); for crosslink searches `crosslinks_lfq_residue_pairs.tsv` and `crosslinks_lfq_protein_pairs.tsv`, the crosslinks normalized with the linear peptides of the same runs. `lfq.tsv`, `lfq_long.tsv` and `crosslinks.lfq.tsv` keep their columns.
  - Checked on PRIDE PXD014415 (6 human-only and 6 human+yeast Lumos runs): 2.0% of the yeast peptides that could have been transferred into a human-only run were (XNova 2.5's tracing: 85%); human proteins at the expected ratio after normalization (median log2 0.001, IQR 0.10, 3,348 proteins); with MaxLFQ needing 2 shared ions, 15 of 480 yeast proteins got an intensity in a human-only sample (156 with 1).
  - **timsTOF runs read from their raw MS1 frames** (`lfq_settings.timstof_ms1`: `"raw"`, the default, or `"merged"`; `timstof_ppm_tolerance`, 10 ppm as IonQuant's): every ion event, where the search keeps at most 10,000 merged MS1 peaks per frame of the 200,000 to 300,000 events a frame holds, within each ion's own peak along 1/K0, traced inside `mobility_tolerance` as IonQuant does (summing the whole window adds the other ions at the same m/z). On PXD014777 (HYE124 A/B, 2018 timsTOF Pro; with the TDF type-1 decoding fix): 107,422 of 109,358 identifications with a peak (99,023 from merged peaks), 19,117 transfers (6,094); MaxLFQ log2 A/B E. coli -1.98, yeast +0.79, human -0.04 with IQR 0.19 (expected -2, +1 and 0; merged peaks -2.06, +0.87 and -0.06 with IQR 0.26; at 15 ppm -1.88 and +0.75 with the same counts), for 6,280 proteins (4,921). A 2025 run (type 2) keeps 87% of an ion's events within 10 ppm and 98% within 15. RNA Pol II (21 timsTOF SCP fractions, DSSO): 10,508 of 10,791 linear identifications with a peak (9,020 from merged peaks) and 1,699 of 1,753 crosslinked ones (1,386), 771 crosslinked ions matched between runs; the search took 1,249 s (847 s), 308 s of it reading the raw frames, peak memory 13.5 GB (each run's frames are opened only while it is traced: held open together, the 21 runs' mapped files counted as 44 GB). PXD014415 (Orbitrap) unchanged: 95.5% of identifications with a peak (92.3%), 2.1% false yeast transfers, human proteins median 0.001, IQR 0.11.
  - **isotope envelopes from elemental formulas** (`sage_core::formula`): a peak's isotopes are checked against the envelope of the ion's formula (its residues and modifications, and for a crosslink the linker) with every element's isotopes, where carbon and sulfur alone were counted. A modification takes the formula closest to its mass, within 0.01 Da: `lfq_settings.formula` (IonQuant's Formula, `C(2)H(2)O;HO(3)P;2H(4)C(2)`; Unimod's notation and bricks are read too), the Unimod formulas sage-gui writes for the search's modifications (`unimod_formulas`), XNova's 36 common modifications, or else averagine of its mass; the log says which. Labelled atoms (13C, 15N, 2H, 18O) add mass but no isotope peaks. On PXD014415: 2.0% of the possible yeast transfers into human-only runs (2.1% before), 1.7% fewer yeast and 1.0% fewer human transfers into the mixed runs, human proteins IQR 0.105.
  - **`lfq_sites.tsv`** (`site_reports`, on by default; `min_site_probability`, 0.75): each modification site's intensity per sample, as IonQuant's site reports give them, in XNova's own columns (IonQuant's are not published) keyed like `sites.tsv`: a 15-residue sequence window, the localization probability and q-value, the number of peptides, and per sample the intensity, MaxLFQ intensity and spectral count. A peptide counts for a site where its best PSM localizes the modification there with at least the minimum probability; with localization off, only the sites a peptide leaves no choice about count. Positional isomers localized to the same sites count once per charge. PXD014415 (methionine oxidation): 1,589 sites from 1,348 peptides with localization, 1,283 from 1,024 without.
  - `peak_detection: "xnova25"` keeps XNova 2.5's tracing. sage-gui: Quantification tab, Peak detection, with the new settings in sections of their own, the experiment design and an LFQ-MBR preset; Formula, Site table and Min site probability.
- **Mass recalibration** (`mass_calibration`; by default for Bruker timsTOF `.d` files, `true` for every file, `false` for none). A first linear search of up to 50,000 spectra of each file (at twice the fragment tolerance, matches at 1% FDR) measures its precursor and fragment mass errors, which are then taken off its spectra before the searches: the precursors and MS1 peaks by the precursor error, the MS2 peaks by the fragment error at their m/z (up to eight m/z ranges, linear between them). Each file's errors are in the log, the summary and `results.json` (`qc.mass_calibration`); the spectrum viewers apply them too. A timsTOF's mass scale drifts after its calibration: the 2018 PXD014777 runs measured precursors -5 to -6 ppm and fragments -6 to -7 ppm off (-10 ppm below m/z 300), a 2025 timsTOF SCP fragments -8 ppm below m/z 300 and +6 ppm above 1200.
  - **PXD014777** (two 120-min HYE runs, 20/20 ppm, 1% FDR): 3,435 PSMs, 2,876 peptides and 1,512 proteins before; 80,088, 34,158 and 6,703 with the calibrated m/z; 134,472, 51,821 and 7,587 with the recalibration too. Precursor error -5.7 to +0.1 ppm.
  - **Crosslinks** (entrapment searches at 1% / 5% FDR, against 2.5.2): PhoX protein mix (PXD018189, timsTOF Pro 2019) 1,430 CSMs (1,300) and 557 unique crosslinks (482) at 1%; PhoX HeLa 3,355 CSMs (3,367), 3,426 at 5% (3,491); RNA Pol II DSSO (21 timsTOF SCP runs) 1,254 (1,255) and 2,762 at 5% (2,773), 45,679 linear PSMs (45,524), its precursor error +3.3 to +0.2 ppm.
- sage-gui shows three settings of the MS1 peak tracing that were in the configuration file only. They apply to LFQ, SILAC and crosslink quantification, and are written to the configuration only when changed:
  - **Peak scoring** (`quant.lfq_settings.peak_scoring`): which peak of a precursor's trace is integrated: hybrid (default), retention time, spectral angle or intensity.
  - **Integration** (`integration`): each run's trace summed over the peak (default) or taken at its apex.
  - **Ion mobility tolerance** (`mobility_pct_tolerance`, timsTOF): in percent of 1/K0, default 1%.

### Fixed
- Three sage-gui tooltips (Retention-time alignment, Entrapment proteins and timsTOF ion mobility) showed long runs of spaces in mid-sentence, in the window and in the user guide's tables.
- **timsTOF m/z on the instrument's calibration.** timsrust converted TOF indices to m/z on a straight line in sqrt(m/z) between the acquisition limits and never read the run's `MzCalibration`. On older runs that was far off: on 2018 timsTOF Pro runs (otofControl 5.1, PRIDE PXD014777: TOF axis from m/z 94.76, a calibration with second-order terms) every MS1 and MS2 m/z was +1,780 ppm off at m/z 150, +355 ppm at 700 and -40 ppm at 1700, and XNova identified 3% of their spectra. MS1 frames, MS2 spectra, the ion mobility peaks and the raw-data viewer now use each frame's `MzCalibration` at the frame's temperatures, as Bruker's software does (`t = C0 + 1e6 sqrt(M/C1) + C2 M`, `M = m/z + C4`, scaled by `dC1`/`dC2` per kelvin). It reproduces the calibrant masses each `analysis.tdf` stores to 0.002 ppm, and Bruker DataAnalysis's own MGF of a 2018 run to 0.00 ppm. `bruker_config.mz_scale: "linear"` gives the old scale (identical results). On recent runs the two scales differ by a few ppm (a 2025 timsTOF SCP run: +9.5 to -6 ppm).
- **timsTOF files with TDF compression type 1** (for example timsTOF Pro runs acquired with otofControl 5.1 in 2018) are now decoded as Bruker's software decodes them. In each scan of a frame, timsrust 0.6.7 read a run of zeros as the distance to the next ion event, but it is the number of empty TOF bins before it. So every event after a scan's first landed one TOF bin too low for each event before it. In MS2 scans that is a few bins, so fragment m/z came out scattered and low, their errors drifting from -13 to -31 ppm with m/z. In MS1 scans it is hundreds of bins: an ion's events spread over hundreds of ppm. XNova now builds timsrust's TDF crate from `vendor/timsrust-tdf` with the decoding fixed (Apache-2.0, `licenses/timsrust`). Bruker DataAnalysis 5.1's own MGF of a 2018 run was the check: the peaks it took from single ion events sit on the decoded TOF indices (+0.02 bins, IQR 0.01; with timsrust 0.6.7: +1.0 bins, IQR 3.0). On PXD014777 (two 2018 HYE runs, 20/20 ppm, 1% FDR): 178,221 PSMs, 59,500 peptides and 7,901 proteins (before: 134,472, 51,821 and 7,587); 11 matched fragments per PSM (8); the fragment error IQR falls with intensity from 14 to 5 ppm, where it was 16 to 17 ppm at every intensity; ion mobility peaks measured for 61% of the precursors (1.4%); label-free quantification as in the raw-frame item above (107,422 of 109,358 identifications with a peak). Files with compression type 2 (timsControl) are read as before.

## [v2.5.2] - 2026-12-10

### Added
- **Disulfide bonds** (`"reagent": "disulfide"`; sage-gui: **Disulfide bond (S-S, -2.016 Da, cysteine to cysteine)** in the Reagent menu). A bond between two cysteines, -2.01565 Da with no linker atoms: always cysteine to cysteine and never a terminus, whatever `residues` and `protein_nterm` say; a cysteine may end a peptide (a disulfide blocks no protease); loop-links (CxxC), and two bonds between two copies of one peptide (an antibody hinge) with the multivalent search. Searched as non-cleavable: HCD and CID seldom break the bond. Only peptides with a cysteine that can link take part in the seed search. The peptides a broken bond releases are its diagnostic ions (`P`, `P-2H`, `P+S`, `P-H2S`, `P-H`; shown, not scored). sage.exe warns about a fixed modification on C (block free cysteines with NEM or IAA, searched as a variable modification) and sets `peptide_min_mass` to 200 Da when it is not set (NISTmAb's CH2 bond is often to `CK`, 249 Da); sage-gui's note gives the sample preparation and the search settings that found the most. ProXL names it `disulfide`, mzIdentML as an unknown modification, ProForma `Formula:H-2`. CROSSLINKING.md, Disulfide bonds.
  - **Tested on NISTmAb** (PRIDE PXD023358, Dong et al. 2021; NIST's FASTA with ten shuffled twins of each protein as entrapment): three Orbitrap Fusion Lumos runs (NEM, 184,857 MS2 spectra) gave 3,353 crosslink-spectrum matches at 1% FDR, none on a twin; three Q Exactive runs (IAA, 104,223 spectra) 503, one on a twin. On the scans NIST annotated too, the same peptides on 99.4% and 98.5%. Found the VH, CH2, CH3 and CL bonds, and on the Q Exactive runs the hinge's two; missed CH1 (a 7.9 kDa species) and the heavy-light bond.
- **Ions of a broken disulfide** (`cleaved_disulfide_ions`, sage-gui **Broken-bond ions**, off by default): each peptide's fragments whose cysteine lost its partner and kept a thiol, thioaldehyde, persulfide or dehydroalanine (pLink-SS's pb and py ions), matched with its other ions. They are fragments of one peptide, matched at their monoisotopic peak. Off by default: on NISTmAb they cost 6% of the crosslink matches at 1% FDR on the Lumos runs and 24% on the Q Exactive runs (13% and 18% when also matched at their isotope peaks), though on the Lumos runs they found the CH1 bond (20 matches), which the default misses; scoring the released peptides instead was worse too.
- **ETD/EThcD disulfide search** (`disulfide_etd`, sage-gui **ETD / EThcD spectra**, off by default; **for ETD or EThcD spectra only**). ETD breaks the S-S bond first and releases both peptides, one with a thiol, the other with a thiyl radical; each pair is found from a released peptide's peak, its partner's mass following from the precursor, as SlinkS does (Liu, van Breukelen & Heck 2014), and scored on its fragments with the cysteine carrying the partner or a form the broken bond leaves. The partner's released peak is counted (`stub_peaks`), the share of intensity in the two released peptides reported (`stub_intensity`), and no linked ions are needed. sage.exe says in its log that the mode is for ETD and EThcD spectra, and sage-gui shows a warning while it is ticked. Unit-tested on built spectra; not yet tested on real ETD data.
- **Heavy fragments at their isotope peaks** (`fragment_isotopes`, sage-gui **Heavy fragments**): a fragment ion is also matched at the isotope peaks its averagine envelope makes about as tall as its monoisotopic peak, or taller (one more from 0.9 kDa, two from 2.8 kDa, three from 4.6 kDa); each ion counts once, and the annotated spectra label the peak matched. A linked fragment carries the whole other peptide, and in spectra with few peaks its monoisotopic peak is often missing; Sage's deisotoping, which joins an isotope peak to the next lighter one only when that one is taller, cannot recover it. On NISTmAb it found 2.3 times as many disulfide matches at 1% FDR on the Lumos runs (1,438 to 3,353) and 10.5 times as many on the Q Exactive runs (48 to 503), with no more entrapment matches. On for disulfides unless set to `false`; off for other reagents unless set to `true` (not yet measured on their data).
- **User guide** (`docs/`): a page for each tab of sage-gui (Files, Database & enzyme, Modifications, Tolerances & spectra, Scoring & output, Crosslinking, Progress, Annotated spectra) and for the raw-data viewer, each with a picture of it (dark theme) and, for the settings tabs, a table of every option with the tooltip the app shows for it. The pictures show one example search of public data (replicate 1 of the DSSO ribosome library of PXD029252, with the paper's settings), also in xiVIEW; the raw-data viewer is also shown on a timsTOF run (five proteins crosslinked with PhoX, PXD018189), with its m/z x 1/K0 map and a match's mobilogram.
  - **Navigation:** every page starts with a line linking every page of the guide, with its own in bold, and ends with links to the pages before and after it; pictures are centered, as wide as the page, and a click opens the picture itself at full size.
  - The pictures and the option tables are made by sage-gui's own tests (`guide.rs`): `guide_example_config` writes the example's configuration, `log_end_to_end` runs it, `guide_pictures` draws the tabs and fills the tables between `<!-- options:<tab> -->` markers (the tables are each settings row's tooltip, recorded while the tab is drawn) and the navigation lines, and `guide_rawview_server` serves the raw-data viewer for a browser's pictures. `every_guide_page_has_its_navigation` checks the navigation lines.
  - Tests no longer read or add to the raw-data viewer's list of recent runs and results (`%APPDATA%\sage-gui\rawview.json`).

### Fixed
- sage-gui's CPU reading could come out a hair over 100% on a fully busy computer (f32 rounding).

### Changed
- **The README is shorter** (426 lines to 138): the window, how to start, the guide's pages, a list of what XNova does and a summary of the benchmark. Its long sections moved unchanged into the guide: `docs/features.md` (the introduction, every feature, and the features from Sage) and `docs/benchmark.md` (the true-FDR benchmark and the head-to-head with Sage and Sage Plus).

## [v2.5.1] - 2026-12-06

### Added
- **New-version check** (sage-gui), if you agree. When sage-gui starts, at most once a day (a failed attempt counts too), it asks GitHub for XNova's latest release and shows a newer one next to the version number at the right end of the toolbar; a click shows the first paragraph of its release notes, a button that opens its release page in your web browser, and the choice.
  - **Asked first:** the first start of each version shows a dialog with two radio buttons, **Check for new versions** and **Don't check for new versions while I use XNova x.y.z**; nothing is sent before its OK (closed another way, it asks again at the next start). A "don't" holds for the version it was chosen in: the next version asks again, with "don't" preselected. A "check" carries over. The same choice is on the Files tab, under Programs.
  - **The one request:** `GET https://api.github.com/repos/xLinkKnight/XNova/releases/latest` over HTTPS, with `User-Agent: XNova/x.y.z (sage-gui)` and `Accept: application/vnd.github+json` (plus `Host` and `Accept-Encoding: gzip`), a 10 s timeout and no redirects, through a proxy only if `HTTPS_PROXY`, `HTTP_PROXY` or `ALL_PROXY` names one. Nothing about searches or files is sent; nothing is downloaded or installed. Drafts, pre-releases and tags that are not a version (`v2.6.0`, compared as numbers: 2.1.10 after 2.1.9) are never shown, and the release page's address is built from the version, not taken from the answer.
  - **Kept** in `%APPDATA%\sage-gui\update-check.json` (the choice, the versions it is "don't" for, the last attempt, the latest release seen and why the last attempt failed), apart from `state.json`, which every sage-gui window rewrites when a search starts and when it closes. The check runs on a thread of its own: sage-gui never waits for it, and without a network it says nothing. `sage.exe` never checks.

### Changed
- **Usage statistics for Sage's developers are off by default.** sage.exe sends its anonymous report only with the new `--send-usage-statistics` flag, which sage-gui passes when **send anonymous usage statistics to the Sage developers** (Files tab, under Programs) is ticked. The report is one JSON POST to `https://telemetry.lazear.org/sage` after each search that succeeds: the version, the database size (peptides and fragments), the numbers of files and MS2 spectra, the run time, whether LFQ, TMT or Parquet output is used, and the operating system, memory and logical CPU count; no file names, sequences, results or other settings. Up to 2.5.0 it was sent unless switched off, and sage-gui saved the box whether it was changed or not, so that setting is not carried over: the box starts unticked, also for earlier users (tick it again to keep sending). `--disable-telemetry-i-dont-want-to-improve-sage` is still accepted (hidden; it wins over `--send-usage-statistics`). The box's tooltip now lists what is sent.

## [v2.5.0] - 2026-12-06

### Added
- **Raw-data viewer** (sage-gui: **Raw data viewer…** at the top of the window; **Open in raw data viewer** next to Open in xiVIEW; **Show in raw data** on the Annotated spectra tab). A page in your web browser, served by sage-gui on this computer like xiVIEW, laid out like GNPS2's Bruker timsTOF Viewer and coloured like XNova (light and dark). Runs and results folders are opened with the Windows folder picker (or a pasted path) and read where they are: timsTOF runs (`.d`, TDF) and Thermo runs (`.raw`).
  - **Raw data:** the run's acquisition details and TIC; heat maps of RT x m/z, RT x 1/K0 or m/z x 1/K0 for MS1, MS2 or both, binned by XNova from the raw ion events, one cell per screen pixel (the brightest event in it), with box zoom (rebinned from the raw data), Back, colour maps and contrast, and a range on the axis each map sums over (1/K0 for RT x m/z, m/z for RT x 1/K0, RT for m/z x 1/K0; typed, or with one slider whose two dots cannot cross, and for m/z x 1/K0 also by dragging on the TIC), which the identifications drawn and the traces follow; and a noise floor, in detector counts (typed, or a one-dot slider on a log scale), below which ion events are left out of the map and the traces (on two RNA Pol II runs, 58% and 65% of the MS1 ion events are under 100 counts); spectra (MS1 frames summed over mobility, MS2 as the search reads them) stepped with the arrow keys; and for any m/z (a click on the map picks the ion), its XIC, its RT x 1/K0 map and its mobilogram, gated to a 1/K0 range if wanted. On RNA Pol II (timsTOF SCP, 1 h), a full-run map bins all 634 million MS1 ion events in 3.4 s, a 10-minute window in about 1 s; maps already seen are kept.
  - **Results on the raw data:** the identifications of a results folder drawn over the maps by what they are at 1% (as in the mobiligram); runs that moved since the search are found again with **Locate runs…**. Each match (a click on the map, a table row, a spectrum) opens its panels: the precursor in its parent MS1 frame within its 1/K0 peak, with the isolation window and the averagine envelope; the XIC of its isotopes gated to its 1/K0 peak, marking its MS2 events, the other spectra of the same match in the run and the predicted RT; its mobilogram with the Gaussian behind `ion_mobility_start`, `_end` and `_fwhm`; its MS2 annotated as on the Annotated spectra tab; and every other spectrum of the same peptide(s).
  - **Results table:** every column of `crosslinks_FDRfiltered.sage.tsv`, `crosslinks.sage.tsv`, `crosslinks_unique.csv`, `crosslinks_CSMs.csv`, `results.sage.tsv`, `peptides.sage.tsv` and `proteins.sage.tsv`, typed as numbers, text or a choice of a few values, with a filter under each header (`<=0.01`, `2..5`; text, lists `a;b;c`, `/regex/`; ticked choices), a search, sorting, presets (targets, rank 1, q <= 1%, XNova's 1% report: the rows of `crosslinks_FDRfiltered.sage.tsv`), a distribution of any column and export of the rows shown as TSV. XNova filters and sorts; the page only loads the rows in view (Pol II `crosslinks.sage.tsv`: 186,682 rows x 59 columns).
  - **Figures of every panel:** SVG, PDF and PNG (300 dpi) buttons outside each panel's bottom-right edge save the whole panel (its titles, details, graphs and notes as on screen, without the controls) or one of its graphs: the TIC, the heat map, the XIC, RT x 1/K0 map and mobilogram, the spectrum, each match graph, the table's distribution. SVG and PDF are vector (text, axes, lines, and every peak of spectra up to 20,000 peaks), with heat maps embedded as images; the PDF uses the standard Helvetica font. Figures are always in the light colours, for print, also from the dark theme.
  - **Wide screens:** on 16:9 and 16:10 monitors (1380 px and wider) the page spans up to 1900 px in two columns: acquisition, results and spectrum on the left, the heat map (taller) and the selection on the right; the match's four graphs sit two by two. Narrower windows keep one column.
  - **Thermo runs:** `.raw` files (**Open a .raw file**, a pasted path, or a results folder's runs) are read with the reader XNova's search uses (sage-plus-raw), each scan's centroids: the acquisition details, TIC and base peak, RT x m/z heat maps of MS1 (over the survey scans' m/z range), MS2 or both, the spectra, XICs and the noise floor (in intensity), and the match panels without their ion-mobility parts. Results name Thermo spectra by native id; the viewer finds them by scan number. On a 140-min Q Exactive HF-X run (57,775 scans) the run opens in 0.3 s, the full MS1 map (8,320 scans, 10.5 million peaks) bins in under 0.4 s, all MS2 scans (17 million peaks) in 0.8 s, and a match's panels take 0.2-0.6 s.
  - **DIA windows:** dia-PASEF runs (Bruker's `DiaFrameMsMsWindows` table) and Thermo DIA runs (a few isolation windows used again and again) show their isolation windows in light blue: m/z bands on RT x m/z, 1/K0 bands on RT x 1/K0, boxes on m/z x 1/K0 (those reaching into the range a map sums over), every window on MS1 spectra and a DIA spectrum's own window, and, for a selected m/z, the windows that isolate it on its RT x 1/K0 map and mobilogram. One **DIA windows** checkbox shows or hides them all (remembered). MS2 maps and fragment XICs can be limited to one window group, and each dia-PASEF frame is stepped window by window (a window's scans as one spectrum); **Prev/Next MS2** step through DIA spectra too. Tested on timsrust's simulated dia-PASEF run (`tests/dia_test.d`: 2 window groups of 2 windows): its windows and their 1/K0 ranges, MS2 maps of one group (each group's events add up to the map of all), DIA spectra and fragment XICs within a group. Thermo DIA runs are not yet tested on a real run.
  - **Only this page gets in.** The server listens on 127.0.0.1 only; its API answers only requests with this session's random token and a `Host`/`Origin` of its own, so other web pages open in the same browser cannot use it.

## [v2.1.10] - 2026-12-04

### Added
- **Ion mobility in the result files (timsTOF).** They gave each match's 1/K0 (`ion_mobility`, the apex the instrument recorded); now they also give its collision cross section and the width of its precursor's peak along 1/K0, which the instrument does not record (its PASEF isolation window has one width for every precursor of a run: 24 scans on a timsTOF SCP, 25 on a timsTOF Pro).
  - **`ccs`:** the CCS in A^2 from the 1/K0, `exp_mz` and `charge`: the Mason-Schamp equation with nitrogen at 305 K, as Bruker's software converts timsTOF mobilities.
  - **`ion_mobility_start`, `ion_mobility_end` and `ion_mobility_fwhm`:** a Gaussian fitted to the precursor's ions in its parent MS1 frame (its first four isotope peaks, within 15 ppm, summed per scan). `start` and `end` are the Gaussian's centre -/+ 2 sigma (95% of its ions), the FWHM 2.355 sigma. A peak with fewer than 20 ion hits is left empty. Neighbouring MS1 frames are not added: a precursor's peak moved by 3.6 scans (median) from frame to frame on Pol II, and a sum of 7 frames was 1.6 times as wide as the parent frame alone.
  - **`crosslinks.sage.tsv` and `crosslinks_FDRfiltered.sage.tsv`:** the four columns after `ion_mobility`. **`results.sage.tsv`** and **`results.sage.parquet`** (NaN where unknown): after `delta_mobility`. They are new columns in the middle of the TSVs: scripts that read them by column position need to know.
  - **`crosslinks_CSMs.csv`:** `CCS [A^2]`, `Ion mobility start [1/K0]`, `Ion mobility end [1/K0]` and `Ion mobility FWHM [1/K0]` after `Ion mobility [1/K0]`.
  - **`crosslinks_unique.csv`,** which had no ion mobility: `Ion mobility [1/K0]` and `CCS [A^2]` at each of `Charges` (the median of the crosslink's CSMs at each charge), and its best CSM's 1/K0, CCS, start, end and FWHM.
  - **`bruker_config.mobility_peaks`** (on by default; sage-gui: Tolerances & spectra > timsTOF ion mobility peaks) turns the measurement off. It decodes each run's MS1 frames: 3 to 8 s per run on RNA Pol II (21 runs: 8 min 00 s -> 9 min 57 s). The peak memory use the log reports rose from 3.1 to 4.8 GB: the run's file is memory-mapped, and its MS1 frames are read too.
  - **Only for spectra with ion mobility.** A search without any (Thermo `.raw` files, Orbitrap mzML) has no ion mobility columns at all: besides the new ones, `ion_mobility` of `crosslinks.sage.tsv` and `crosslinks_FDRfiltered.sage.tsv`, `ion_mobility`, `predicted_mobility` and `delta_mobility` of `results.sage.tsv` and `results.sage.parquet`, and `Ion mobility [1/K0]` of `crosslinks_CSMs.csv`, which were 0 or empty for such searches, are left out. A search with timsTOF data has them, empty in the rows of other runs.
  - Checked on RNA Pol II (timsTOF SCP, DSSO, 21 runs) against 2.1.9: every other value of every row unchanged; `ccs` as the Mason-Schamp equation gives it in every row; 1,208 of the 1,255 CSMs at 1% (96%) and 39,915 of the 45,524 linear PSMs at 1% (88%) have a peak; FWHM median 0.012 1/K0 (1/K0 / FWHM 72); the recorded apex lies between start and end for 97.7% of the rows. The reports agree with the TSV in every row, and each crosslink's per-charge values with the medians of its CSMs. On a Thermo run (a ribosome-library replicate), every table has the columns of 2.1.9 less the ion mobility ones (one each in the crosslink TSVs and the CSM report, three in `results.sage.tsv`), with the same values, and no header names ion mobility, 1/K0 or CCS.

### Added
- **m/z values in the result files,** which gave each match's charge and neutral masses but not its m/z. Each is the m/z of a neutral mass at the match's charge, (mass + charge x 1.0072764) / charge, with 5 decimals; empty when unknown.
  - **`crosslinks.sage.tsv` and `crosslinks_FDRfiltered.sage.tsv`,** after `charge`: `exp_mz`, the m/z of the precursor the match was made against (XNova's corrected one when `precursor` is 1 or more: found in the MS1 scans or listed by a precursor list); `calc_mz`, the crosslink's calculated m/z; `instrument_mz`, the m/z the spectrum's file records for its precursor. In a ribosome-library replicate, 2,225 of the 4,079 CSMs at 1% (55%) were made against a corrected precursor: for 907 the instrument had recorded a heavier isotope peak (1 to 6 neutrons up), for 1,222 XNova found another ion in the isolation window. Checked on that run and on RNA Pol II (timsTOF): every value agrees with the masses, the reports, `crosslinks_xiView.csv` and `crosslinks.mzid`.
  - **`crosslinks_CSMs.csv`:** `Calculated m/z` and `Instrument m/z` after `Precursor m/z`.
  - **`crosslinks_unique.csv`:** `Calculated mass [Da]` and `Calculated m/z` (at each of `Charges`) after `Charges`; after `Best CSM scan`, the best CSM's charge, precursor m/z, calculated m/z, instrument m/z and mass error.
  - **Linear tables:** `exp_mz` and `calc_mz` after `charge` in `results.sage.tsv` and `results.sage.parquet`; `calc_mz` at each charge in `peptides.sage.tsv`, and at its charge in `crosslinks.lfq.tsv`.
  - The new TSV columns are in the middle of the files: scripts that read them by column position need to know.

### Changed
- **One m/z in every file.** The m/z of `crosslinks.mzid`, `crosslinks_xiView.csv`, `crosslinks_proXL.xml` and `Precursor m/z` of `crosslinks_CSMs.csv` are worked out in f64 as the new columns. They were f32 sums, which could differ in the last digit.

## [v2.1.8] - 2026-12-02

### Added
- **FDR figures, as crosslink papers show them.** sage-gui draws them after every crosslink search into the results folder's `fdr` folder (SVG, PDF and PNG at 300 dpi, the numbers as TSV); **FDR figures** on the Annotated spectra tab draws them for opened results, and `sage-gui --fdr <results folder>` without a window.
  - **`fdr_scores`:** in each FDR group, histograms of the targets, target-decoy and decoy-decoy matches by the score the FDR ranks them by, on a log count axis, with the lowest target at 1% CSM FDR. One panel per group, since XNova counts each group apart (inter-protein, intra-protein, homomeric, loop-links, multivalent; guessed charges apart).
  - **`fdr_crosslinks`:** the unique target crosslinks accepted (both q-values) as the FDR goes from 0 to 10%, a line per kind; at 1%, the High rows of `crosslinks_unique.csv`.
  - **`fdr_entrapment`,** with entrapment proteins: the false share they estimate, and its lower bound, against the reported CSM FDR.
- **`charge_guessed` in `crosslinks.sage.tsv`:** `true` for a precursor without a recorded charge, whose matches have FDR groups of their own. A new column after `rt_error`, before `abs_pos_a`: scripts that read the file by column position need to know.
- **What each crosslink output holds, at the end of the log:** a table with a row per file and its counts by the reports' crosslink type (inter, intra, homomeric, loop, multivalent) and decoys, so the files can be compared. Rows: `crosslinks.sage.tsv` (every match), `crosslinks_FDRfiltered.sage.tsv`, the High and Medium rows of `crosslinks_CSMs.csv` and `crosslinks_unique.csv`, `crosslinks_xiView.csv`, what Open in xiVIEW serves, `crosslinks_proXL.xml` at its default filter, what passes in `crosslinks.mzid` (and the decoys it holds) and `crosslinks.annotator.csv`. `-` marks a kind a format cannot hold. `results.json` has the rows as `qc.crosslink_files`. Recounted from the files on two searches, every row agreed.
- **sage-gui's log says what the crosslink plot shows** after a search: its crosslinks (pairs of residues) by kind, its CSMs, proteins and dashed links. `sage-gui --circos` prints the same line.

### Changed
- **README:** a section on the FDR figures; the crosslink plot's loops and dashes; what xiVIEW, the xiVIEW and PRIDE files and ProXL's default filter hold.
- **The log's FDR table says what it counts:** matches at 1% CSM FDR by group, before the crosslink q-value, so its targets can be more than the files hold.
- **The crosslink plot (Circos) and the protein network draw each crosslink once and count each spectrum once.** On four searches the legend's CSMs now equal the matches of `crosslinks_FDRfiltered.sage.tsv`.
  - **One link per pair of residues,** whichever kinds of match saw it, drawn as the first of two peptides, loop-link, multivalent. RNA Pol II drew 2 pairs twice, a crosslink and a multivalent species' link on top of each other.
  - **CSMs counted once:** the legend's total, each link's, the sites track's and the network's nodes and edges count spectra. A multivalent species with two links counted twice.
  - **Two copies of a protein linked at one residue are drawn:** a small loop into the circle at that residue, with a row in the legend. They were left out without a word: 718 of 4,079 CSMs (53 links) in a ribosome-library replicate, 791 of 4,523 at 20,334 proteins.
  - **Shared peptides:** a peptide found in several proteins is drawn once, in the protein the search's other evidence points to: its accepted peptides (crosslinked or linear) found only there, then all found there; a canonical entry before its isoforms, then Sage's order. Two peptides Sage found in one protein (`intra_protein`), and loop-links, go to one protein holding both, so the plot's links between proteins are the reports' inter-protein crosslinks. A link is dashed when its peptides are in different entries or twice in one. Shared peptides went to the first protein Sage listed, often an isoform (`P14618-2` sorts before `P14618`), each peptide of a pair on its own. PhoX HeLa: 702 -> 626 proteins in the plot, 85 -> 0 links between proteins (the reports: 0 inter-protein crosslinks), 114 of 1,482 links dashed.
- **ProXL's default filter and `crosslinks.annotator.csv` use both q-values.** ProXL's default filter adds PSM q-value <= 0.01 to crosslink q-value <= 0.01. The Annotator file holds the rows of `crosslinks_FDRfiltered.sage.tsv`; it took the CSM q-value alone (PhoX HeLa: 3,415 rows instead of 3,367, 48 with a crosslink q-value above 1%).

### Removed
- **"peptides of several proteins: in each"** (crosslink plot) and **"shared peptides in every protein"** (protein network), which drew a shared peptide in every protein holding it: 13,382 curves for PhoX HeLa's 1,481 crosslinks. Styles and templates saved with them still load.

### Fixed
- **xiVIEW gets the crosslinks the reports accept, and no decoys.** Every xiVIEW path now uses the reports' rule: target-target, the best match of each spectrum, both the CSM and the crosslink q-value within the level.
  - **Open in xiVIEW** (sage-gui, `sage-gui --xiview`) served the target matches whose crosslink q-value was within the chosen FDR, whatever their own q-value. On four searches that was 1-69% more matches than `crosslinks_FDRfiltered.sage.tsv`, and up to 10 crosslinks found in no 1% report. At 1% it now serves exactly that file's rows (a multivalent species as one match per link, as before).
  - **`crosslinks_xiView.csv`** held every two-peptide match: decoys flagged, `PassThreshold` at crosslink q <= 0.01, so 7-22 decoy matches per search passed. It now holds only the accepted matches: no decoys, one match per spectrum, every row passing.
  - **`crosslinks.mzid`** keeps its decoys (flagged `isDecoy`, for repositories), but only the accepted matches pass (`passThreshold`), never a decoy; its `<Threshold>` names both q-values.

## [v2.1.7] - 2026-12-02

### Added
- **A retention-time check of every two-peptide match** (`retention_time`, on by default; sage-gui: Crosslinking tab, "Retention time check").
  - **What:** after the FDR, XNova learns how a crosslinked pair's retention time follows from the residues of its two peptides, and gives every pair its predicted retention time and its error in robust standard deviations: the new `rt_predicted` and `rt_error` columns of `crosslinks.sage.tsv`, after `partner_bonus`.
    - **The model:** a ridge regression per run, from the pairs accepted at 1%, cross-validated so no pair is predicted by a model it trained.
    - **Then a curve:** a monotone curve of the retention time on that prediction, because the longest pairs elute earlier than their residues add up to (a pair of two long peptides of the ribosome library came at 81 min where the sum said 101). Each pair pulls the curve by at most 3 robust standard deviations.
  - **The check:** a match more than 5 off keeps its row with q = 1. The other q-values stay as they were, so it can only take matches out of the lists at 1%, never make their FDR estimate optimistic. The log says what it learned and took out.
  - **Gain, at 1%:**
    - Twelve library searches with a known answer (the ribosome library of Matzinger 2022, the Cas9 library of Beveridge 2020) lost 38 of their 152 false crosslinks (25%), nearly all inter-protein, and 3 of 6,887 correct ones. Without the curve they lost 17 correct ones, most of them intra-protein pairs of two long peptides.
    - RNA Pol II lost its one twin crosslink.
    - The HEK293T BS3 entrapment search lost 5 crosslinks, its entrapment share going from 0.53% to 0.40%; two PhoX searches lost 1-4 each, their share of twins unchanged.
  - **Not a score term:** in the rank score the retention time made the target-decoy estimate optimistic (false pairs near the threshold fit it twice as often as decoys do), up to twice the true FDR at 1% in one library search (XNova-NN-rescoring-assessment).
  - **Scripts** that read `crosslinks.sage.tsv` by column position need to know.

### Changed
- **README benchmark** redone with XNova 2.1.7 (the same 17 searches). The three replicates keep 675 unique crosslinks at each tool's 1% FDR, 1.7% truly false, the lowest of the seven tools (2.1.6: 679, 2.2%); 645 after a score cutoff to a true 1%, as before. The library mixed 1:5 with HEK peptides is 0.7%, 0.4%, 2.0% and 1.9% false at 171, 671, 5,171 and 20,334 proteins (1.4%, 0.8%, 2.6%, 1.9%), and after SEC 1.3%, 1.1%, 2.8% and 2.2% (2.4%, 1.9%, 3.4%, 2.4%), with 3 correct crosslinks fewer over the eleven searches.

## [v2.1.6] - 2026-12-01

### Added
- **The partner's evidence in `crosslinks.sage.tsv`**: six new columns between `diagnostic_bonus` and `abs_pos_a` (XNova-ground-truth-proposals 4 and 5).
  - **Why:** in a search against a whole proteome, most false matches are a right peptide with a wrong partner.
  - **What they look at:** every candidate pair scored for the spectrum.
  - **The columns:**
    - `partners`: how many partner peptides of `peptide_a` (the better-supported one) were scored;
    - `partner_margin`: `score_b` minus the best other partner's score;
    - `partner_mean`, `partner_sd`: the other partners' scores;
    - `stub_intensity` (MS-cleavable linkers): the stub-peptide peaks' share of the spectrum's intensity;
    - `partner_bonus`: what the partner's evidence added to the pair's FDR score (below; 0 when the search did not rank by it).
  - **Scripts:** those that read the file by column position need to know.

### Fixed
- **Crosslink FDR on many runs of one sample.**
  - **The problem:** since v2.1.0 two different peptides rank by their best CSM's score plus 6 ln(their CSMs). Across many runs, decoy crosslinks of species seen run after run (one peptide right, a decoy partner) gather weak CSMs too, and the term lifted them above true crosslinks. On 21 timsTOF runs of RNA Pol II (DSSO, a shuffled twin of every protein), the unique crosslinks at 1% fell from 372 (v2.0.0) to 216.
  - **The fix:** each search now counts a crosslink's CSMs both ways, all of them or only those at 1% CSM FDR. It takes the second when it passes at least 10% more unique crosslinks at 1%; a smaller lead is within the noise of the estimate. The log names the count it used.
  - **Pol II:** 370 unique crosslinks at 1%.
  - **Unchanged, none of them switched:**
    - the 17 searches of the README benchmark;
    - the Cas9 library of Beveridge et al. 2020;
    - the HEK293T BS3 entrapment;
    - two PhoX searches.

### Changed
- **Large searches rank their pairs with the partner's evidence** (XNova-ground-truth-proposal 4).
  - **What:** a pair's FDR score adds its `partner_margin`, at most 20 (20 with no other partner), and 3 per stub peak of the partner (MS-cleavable linkers). The `Score` of the CSM and unique-crosslink reports includes it.
  - **When:** each search runs the FDR both ways and keeps the evidence only when it accepts at least 10% more unique two-peptide crosslinks at 1% (both q-values). The log names the ranking it used.
  - **The ribosome library mixed 1:5 with HEK peptides** (Matzinger 2022, true FDR known), unique residue pairs at 1%:
    - 20,334 proteins: 316 (1.3% false) -> 428 (1.9%);
    - 5,171 proteins: 420 (3.6%) -> 491 (2.6%);
    - its SEC fractions, 20,334 proteins: 577 (2.3%) -> 637 (2.4%);
    - its SEC fractions, 5,171 proteins: 649 (2.2%) -> 710 (3.4%).
  - **Unchanged, the twelve other searches of 16:** the library alone and against 171 or 671 proteins, the Cas9 library, the PhoX mix and HeLa lysate, RNA Pol II and the HEK293T BS3 entrapment. There the evidence would have cost crosslinks (HeLa -46%, Pol II -25%) or made the estimate optimistic (Cas9: 4.8% true FDR rather than 1.6%).
- **PhoX and TBDSPP: IM-NH3 carries a bonus of 4**, as for DSS/BS3.
  - **Evidence:** two PhoX searches of PXD018189, each with a shuffled twin of every protein. IM-NH3 was in 42-59% of the accepted CSMs and 5-6% of the decoy matches.
  - **Five-protein mix:** the bonus took it from 456 to 505 unique crosslinks at 1%.
  - **HeLa lysate:** from 549 to 618 two-peptide crosslinks, none on a twin.
  - **Saved crosslinkers:** a PhoX or TBDSPP crosslinker that v2.1.5's sage-gui saved with its ions as they came gets the new ones; edited ions stay as saved.
- **README benchmark** redone with XNova 2.1.6 (the same 17 searches); each figure now names the XNova version that searched. The library alone and the searches against 171 or 671 proteins give v2.1.5's numbers (679 unique crosslinks at each tool's 1% FDR, 2.2% truly false; 645 after a score cutoff to a true 1%). Against 5,171 and 20,334 proteins the mix keeps 491 and 428 unique crosslinks, 2.6% and 1.9% false (v2.1.5: 420 and 316), and the SEC fractions 710 and 637, 3.4% and 2.4% (649 and 577).

## [v2.1.5] - 2026-11-30

### Added
- **Diagnostic ions of each crosslinker** (`crosslink.diagnostic_ions`, the "Diagnostic ions" table of sage-gui's Crosslinking tab; GitHub issue #3). Peaks a linked lysine leaves besides the backbone ions (Steigenberger et al., Int J Mass Spectrom 2019): for DSS/BS3, DSG/BS2G and PhoX, M1 to M3 at fixed m/z and three ions of the pair (the lysine immonium of one peptide still linked to the whole other one, its NH3 loss, and the other peptide with the whole linker); for DSSO, DSBU, DSAU, DSPU and cliXlink, the lysine immonium with each stub and its NH3 loss.
  - Each ion has a name, a mass, a kind (a fixed m/z, or the other peptide plus a mass), a bonus and a description. The reagents come with theirs; any can be added, and saved crosslinkers keep their own.
  - XNova finds them in every reported match: the new `diagnostic_ions` and `diagnostic_bonus` columns of `crosslinks.sage.tsv`, `Diagnostic ions` in `crosslinks_CSMs.csv`, and violet peaks in the annotated spectra (named in the legend, with their description). A spectrum without them keeps its match.
  - Ions at a fixed m/z are looked up in the raw peaks, before deisotoping and the `max_peaks` cut, which keeps only a quarter of them in BS3 crosslink spectra.
  - `diagnostic_scoring` (on unless set to `false`) adds each found ion's bonus to the match's FDR score, alike for targets and decoys. Only two ions have a bonus by default, where it was measured to help, about 1% each:
    - IM-NH3 of DSS/BS3/DSG/BS2G (4): on the HEK293T BS3 entrapment searches, 3,362 -> 3,394 CSMs at 1% (0.24% -> 0.23% false) with `min_linked_peaks` 0, and 1,453 -> 1,467 (0.41%) with 2. A bonus for M1-M3 raised the false share (to 0.41% and 0.68%), so they are shown only.
    - K+thiol-NH3 of DSSO and cliXlink (3): on seven ribosome-library searches, 3,940 -> 3,985 unique residue pairs at 1% (2.23% -> 2.16% true FDR), most of it at proteome scale.
  - With `"diagnostic_scoring": false` the results are v2.1.0's, row for row (checked on eight searches).
- **TG2 (transglutaminase 2)** preset (`"reagent": "tg2"`): the enzyme's ε-(γ-glutamyl)lysine isopeptide bond, a lysine (`site1`) to a glutamine (`site2`), with NH3 released (-17.026549 Da; ProForma `Formula:H-3N-1`). Its diagnostic ions: the K-Q isopeptide immonium ion at m/z 212.1394 (C10H18N3O2+) and its NH3 loss at 195.1128, and the two peptides the isopeptide bond releases when it breaks (the lysine peptide whole, the glutamine peptide less NH3). The lysine immonium - NH3 (84.0808) and protonated pipecolic acid (130.0863) are not among them: they come from any lysine (130.0863 was in 51-77% of all MS2 spectra of two crosslinked lysates).

### Changed
- **README benchmark** redone with XNova 2.1.5 (the same 17 searches): 679 unique crosslinks at each tool's 1% FDR, 2.2% truly false, as low as MaxLynx (2.1.0: 681 at 2.3%); 645 after a score cutoff to a true 1% (649); with all 20,334 human proteins 316 and 577 (310 and 565), 1.3% and 2.3% false.

## [v2.1.0] - 2026-11-30

### Added
- **README: a benchmark against six crosslink search engines** on the synthetic ribosome library of Matzinger et al. 2022, where every true crosslink is known: XNova next to MeroX, MS Annika, XlinkX, pLink 2, MaxLynx and xiSEARCH, with the true FDR, in three figures (light and dark).

### Changed
- **Crosslink FDR: a crosslink's CSMs count, and pairs of one peptide twice can pass.** Measured on two data sets:
  - the synthetic ribosome library of Matzinger et al. 2022 (PXD029252), whose true FDR is known, as 11 runs: three replicates, and the library mixed 1:5 with HEK peptides, directly and after SEC, with 171 to 20,334 proteins;
  - the HEK293T BS3 entrapment of Cao et al. 2026 (a shuffled twin of every protein).

  The changes:
  - **A crosslink's CSMs count:** at the crosslink level, two different peptides rank by their best CSM's score plus 6 ln(CSMs). False crosslinks usually rest on one CSM, true ones on several.
  - **Pairs of one peptide twice** keep their own FDR group, with two changes:
    - the pairs' estimate `max(TD, DD) / TT` instead of `(decoys + 1) / targets`;
    - their crosslinks need two or more CSMs (`crosslink_q` 1 otherwise).

    With the `+ 1`, none passed at 1% in the library, where 100 such crosslinks can form and are true. Now 41-70 per run do, 3 of 618 false. In the BS3 entrapment, 13-26 per run pass at 1%, none false.

  Together, the unique residue pairs at 1%:
  - the 11 library runs: 5,298 -> 6,478 (+22%), at 2.10% true FDR against 2.00%;
  - the three DSSO replicates: 600 -> 681 on average (2.2% -> 2.3% false); after a score cutoff to a true 1%, 571 -> 649;
  - with all 20,334 human proteins: 209 -> 310 (the 1:5 mix) and 340 -> 565 (its SEC fractions);
  - the BS3 entrapment runs: 10-24 more each, at the same or a lower false share.
- **Only each spectrum's best match takes part in the crosslink FDR.** With `report_psms` above 1, the other matches get `spectrum_q` and `crosslink_q` of 1. Before, they counted as targets and decoys: on the ribosome library, 10 matches per spectrum took the unique crosslinks at 1% from 651 to 445.

### Fixed
- **`delta_next` of crosslink matches** is now the lead over the next candidate that is another crosslink, from all of a spectrum's candidates. It was taken after the cut to `report_psms`, so with the default of one match per spectrum it was the hyperscore itself.

## [v2.0.0] - 2026-11-29

### Added
- **Precursors re-determined from MS1 for crosslink searches** (`crosslink.precursors`, **Precursors** on sage-gui's Crosslinking tab). The instrument records one precursor per MS2 scan, picked while it acquires; for heavy, highly charged crosslinked peptides that pick is often another isotope peak, another charge, or one of several ions isolated together. On two HEK293T BS3 runs (Cao et al. 2026, PXD071417), 30% of pLink 3's crosslink-spectrum matches used such a precursor. Three choices:
  - `ms1`, the new default: XNova's own precursor finder. For each MS2 scan it takes the MS1 peaks inside the isolation window, in the MS1 scan the instrument names merged with the next one, follows isotope envelopes there at charges 2 to 8, fits each to the averagine pattern of its mass to place its monoisotopic peak (also where that peak is too small to see), and searches up to three of the strongest besides the instrument's own. Thermo `.raw` and mzML files. On the two HEK293T BS3 runs (`min_linked_peaks` 0, residues K), pLink's CSMs found at 1% FDR went from 37.5% to 46.3%, and the true CSMs at 1% (from an entrapment of shuffled twin proteins) from 3,294 to 4,111, at 0.34% false; on the two synthetic DSSO libraries of the FDR tests, the CSMs at 1% doubled (Cas9 695 to 1,455, ribosome 1,587 to 3,141) at a lower true FDR. The crosslink search takes about 2.7 times as long.
  - `instrument`: the instrument's precursor only, as up to v1.9.12. The fastest.
  - `file`: the instrument's and those other programs list, in `precursor_lists` (files or folders): PepPre's `<run>.precursor.tsv`, Crux Bullseye's `bullseye.pid.ms2`, or a table with the columns `file`, `scan`, `mz` and `charge`. A list belongs to the spectrum file its name starts with, or else to the one its folder is named after. With PepPre's lists, 47.1% of pLink's CSMs at 1%.
  - Every search path (cpu, reflect and gpu backends, the MS-cleavable doublet search, multivalent species) searches every precursor of a spectrum and keeps its best match. `crosslinks.sage.tsv` and `crosslinks_FDRfiltered.sage.tsv` have a `precursor` column: 0 the instrument's, 1 and up those found or listed. The readers keep each MS2 scan's isolation target (Thermo, mzML, Bruker).
  - The log says what was added (`- precursors from MS1 scans: 141,271 more for 76,227 of 113,956 MS2 spectra`), and the run summary lists the setting.
- **Bruker `.d` files:** a precursor without a monoisotopic m/z or a charge (3-11% of them in timsTOF SCP runs) is searched only at the charges its ion mobility allows, from the run's own mobility bands per charge (median and spread of 1/K0 per 50 Th, from the precursors with a charge), with `precursors` `ms1` or `file`. On 21 Pol II DSSO runs it gave the same matches at 1% and 5% as before, spectrum for spectrum, a little faster.
- **Link sites: a K over an S, T or Y on equal scores** (`crosslink.favor_lysine`, on by default; **Favor K** on the Crosslinking tab, saved with each crosslinker). When a K (or the free protein N-terminus) and an S, T or Y explain a spectrum equally well, the K gets the link: NHS esters react mostly with amines, and a spectrum without ions between the two residues cannot tell them apart. Before, the residue nearer the peptide's N-terminus won the tie. Only ties change, no score does, and only at linker ends that react with K and with S, T or Y and nothing else. On the HEK293T BS3 runs searched with KSTY and `min_linked_peaks` 0, a fifth of the CSMs at 1% had such a tie, and pLink's CSMs found at its sites went from 26.5% to 32.6%.
- **`crosslinks_unique.csv`**, the unique-crosslink report: one row per unique crosslink (peptide pair, loop-link or multivalent species with its link sites), for every crosslink with a target CSM accepted at 5% FDR: its confidence, crosslink and best CSM q-values, how many CSMs it has at 1% and 5%, its type, topology, sequences and links in its proteins, best scores, charges, how many runs show it, its best CSM (id, file, scan), and each peptide's columns. Its High rows are the unique crosslinks the log and sage-gui count at 1% FDR.
- **The log and sage-gui give the unique crosslinks at 1% FDR by kind:** two-peptide crosslinks, of them inter-protein, loop-links, and multivalent species (with `multivalent`), below their total. In lysates most unique crosslinks can be loop-links (77% in a 40-run HEK293T BS3 search).

### Changed
- **The CSM count in the log and sage-gui is the rows of `crosslinks_FDRfiltered.sage.tsv`:** target CSMs with the CSM and the crosslink q-value both at 1%. It was the CSMs at 1% CSM q-value alone, 4% more than the file held in a 40-run HEK293T BS3 search (19,211 against 18,465). The unique crosslinks are counted from the same CSMs.
- **`crosslinks_CSMs.csv`: the confidence takes both q-values.** `High`: the CSM and crosslink q-values both at most 1% (the rows of `crosslinks_FDRfiltered.sage.tsv`), `Medium`: both at most 5%. Rows whose crosslink is above 5% are left out (they were rows when the CSM was at 5%), and High rows come first.
- The crosslink results have one more part, the unique-crosslink report, after the CSM report (`crosslink results 6 of 10: crosslinks_unique.csv` in a search with a spectral library).
- Bruker `.d` files keep Bruker's precursor with `precursors` `ms1`: the finder does not run on them. Tested at each precursor's ion mobility (MS1 peaks within 2.5% of its 1/K0, envelopes of its own ion), on 21 Pol II DSSO runs (timsTOF SCP) it gave 13% more crosslink CSMs at 1% but 5% fewer unique crosslinks; with PhoX, a non-cleavable crosslinker (PXD018189, a five-protein mix and a HeLa lysate on a timsTOF Pro), 13-20% more CSMs at 1% at the same false share but unique crosslinks within 3% of the instrument search's, for 1.7-2.8 times the time and about twice the memory.

### Fixed
- **sage-gui's crosslink figure and the report's rows did not agree.** The Progress tab gave the unique crosslinks at 1% FDR while `crosslinks_CSMs.csv` had many times as many rows, for four reasons: each row is a spectrum and a crosslink is seen in about three; the report also held the Medium (5%) rows; its High rows took the CSM q-value alone, so they were not the 1% file's rows; and the unique crosslinks counted loop-links with the two-peptide crosslinks. The counts and both reports now follow one rule (both q-values), each figure on the screen is a number of rows of a file (`crosslinks_FDRfiltered.sage.tsv` for the CSMs, the High rows of the new `crosslinks_unique.csv` for the unique crosslinks), and the unique crosslinks are given by kind. CROSSLINKING.md explains the files' rows.
- A search of Bruker `.d` files only no longer logs `- precursors from MS1 scans: 0 more for 0 of ... MS2 spectra`; with Thermo or mzML files beside them, the count is that of their spectra.

## [v1.9.12] - 2026-11-27

### Fixed
- Crosslink FDR of pairs of one peptide twice (two copies of one sequence, I = L, modified alike or not): they have an FDR group of their own, with the loop-link estimate `(decoys + 1) / targets`, instead of being intra-protein links. A chance match of such a pair is a single wrong peptide, two targets or two decoys, with a weaker chain as good as its stronger, so chance pairs of one peptide twice outrank chance pairs of two peptides; among the intra-protein links their decoy-decoy pairs set the threshold for all, while their targets passed on the strength of the others. Checked on two HEK293T BS3 runs of Cao et al. 2026 (PXD071417), searched against the human proteome and a shuffled twin of every protein (an entrapment, where every match to a twin is false): 25-35% of these pairs at 5% FDR were false in four settings, against at most 0.2% of the other intra-protein links. In their own group, with `min_linked_peaks` 0 and `residues` `K`, the matches at 1% went from 2,897 (0.41% false) to 3,302 (0.24%), as the other intra-protein links no longer wait for those decoys; the pairs of one peptide twice at 1% from 100 (10% false) to none, since as for loop-links that takes 100 of them above the first decoy; at 5%, 82 of them with 2.4% false. With KSTY and `min_linked_peaks` 2, the matches at 1% went from 858 to 1,362 (0.46% and 0.29% false), and no pair of one peptide twice passed at 5% either (43 had at 1%, none of them twins). Without the `+ 1`, 59-70 of them passed at 1% with K only, about 3% false, and 11-15% were false at 5%. The log's table of matches at 1% by group has a row for them (`identical peptides`) when any are at 1%, and the CSM report's `Homomeric` crosslink type now means these pairs (it was the pairs of one peptide with the same modifications).

### Added
- `crosslinks.sage.tsv` and `crosslinks_FDRfiltered.sage.tsv`: an `overlap` column, after `topology_peaks`. `identical` for a pair of one sequence twice (above), `nested` when one peptide lies inside the other, as when they are a missed cleavage apart, and empty otherwise. Nested pairs share fragments as copies of one peptide do, but decoy pairs seldom nest, so the decoys cannot tell how many of them are false; on the entrapment above there were 13 at 5% FDR (`min_linked_peaks` 0, K only), with an estimated 31% false but too few twins to be sure.

## [v1.9.11] - 2026-11-26

### Fixed
- The Progress tab's Output files list showed 0 B for every file sage.exe wrote when the results folder's path had a space in it (`HEK293 BS3 and DSSO Data\BS3 Search`): `results.json` lists the files as `file:///` URLs, which write a space as `%20`, and only the `file:///` was taken off. The URLs are now read as URLs (network shares too).
- sage-gui over Remote Desktop and in virtual machines: the window is drawn with Direct3D 12 (wgpu) instead of OpenGL, which such sessions often lack (`egui_glow requires opengl 2.0+`). With no graphics card to draw with, it uses Windows' own software renderer (WARP), which every Remote Desktop session has; on a computer with several cards, the one driving the display. OpenGL stays available with `XNOVA_RENDERER=opengl` (`software` forces the software renderer). When the window cannot open, sage-gui starts again with the next way of drawing (Direct3D 12, then the software renderer, then OpenGL), and when none works it says why in a message box instead of closing without a word.
- A window that closes unexpectedly now says why: a panic is recorded in `%APPDATA%\sage-gui\crash.log` (with where it happened), and one that ends the window is also shown in a message box. The window that closed when numbers were typed into CPU threads or Max RAM in a Remote Desktop session using OpenGL could not be reproduced here; typing into those fields, as an input method commits text, is now tested, and the window no longer uses OpenGL there.
- More than 64 CPU threads: Windows puts at most 64 logical processors in a processor group, and sage.exe and sage-gui counted only one group (64 of an AMD EPYC 9754's 256 threads). Both now count every group: sage.exe's default `--threads` and its log (`256 logical CPUs in 4 processor groups`), sage-gui's CPU threads field and its usage meters. With several groups, sage.exe places its worker threads evenly over them, since Windows before Windows 11 and Windows Server 2022 keeps a program's threads in one group unless told otherwise.
- Files > Resources lists each graphics card once: Windows listed a T400 twice in a Remote Desktop session on a server with a T400 and an RTX 5000 Ada (the same adapter id; two cards of one model keep both lines). The list of cards no longer runs into the GPU support row below it.

### Changed
- The Progress tab's file counters count each file as its last spectrum is searched, in the linear and in the crosslink search, instead of a whole batch at once (32 files in a 64-thread search): sage.exe logs `- D7_BS3_DDA.raw: searched for crosslinks (7 of 40 files done)`, and searches the spectra of each batch in file order, the first file first. The results are the same: four searches of three files in two batches (linear, linear and crosslink together, linear first, crosslinks only) wrote files identical to v1.9.10's, apart from the order of exactly tied rows in `crosslinks_CSMs.csv`, which differs between two runs of v1.9.10 too.
- The Progress tab: the "to come" mark is ten separate dots (twelve dashes ran together into a ring), the progress bar has no spinner of its own, and the action bar's buttons sit in the middle of the bar (as much space above them, under the ribbon, as below). The window is titled XNova.

## [v1.9.10] - 2026-11-25

### Changed
- sage.exe and sage-gui.exe carry Microsoft's C runtime inside them (linked statically, set in `.cargo/config.toml` for Windows builds), so they start on a computer without the Visual C++ Redistributable: they import only DLLs that are part of Windows (no `VCRUNTIME140.dll`, `VCRUNTIME140_1.dll` or `api-ms-win-crt-*`). Each program is about 0.2 MB larger. All tests pass, and the output files of five searches (cpu and gpu backends, Thermo .raw and timsTOF .d files) were identical to v1.9.9's.

## [v1.9.9] - 2026-11-23

### Changed
- The `gpu` crosslink backend is about a third faster on large databases, with identical results. Each fragment window is looked up in the spectrum's peaks from a table of where each half dalton's peaks begin (built on the GPU for each spectrum of a batch) instead of a binary search over all of them; the window's exact edges still decide which peaks count, and a bin never decreases as the mass grows, so the first peak found is the binary search's. The CPU also ranks a batch's survivors while the GPU works on the next. Crosslink search step on an RTX 3080 Ti, Cas9 library with human entrapment proteins: 19.4 s to 15.2 s (393,059 peptides), 1 min 41 s to 1 min 11 s (1.9 million), 6 min 26 s to 4 min 15 s (7.3 million); 1.2 s to 0.92 s against 24,038 peptides; the Pol II timsTOF run unchanged (10.6 s). Every output file was identical to the previous searches'. The `cpu` backend is still the faster for a whole proteome (2 min 33 s at 7.3 million peptides), so `auto` keeps its 250,000-peptide limit.
- sage-gui's Progress tab draws each step's mark at one size, centred in one column: a green disc with a check (done), a turning amber ring (under way), a grey dashed circle (to come), and a red disc with a cross (failed) or a grey one with a square (cancelled). The same marks lead the tab's status line and the status bar, in place of the text symbols and egui's spinner, which differed in size and height.
- sage-gui's usage meters (bottom right of the Progress tab) show what XNova uses, not the whole computer: sage-gui and the programs it started (sage.exe, the RAW converters). CPU as a share of the computer's logical CPUs, RAM as the processes' working sets, GPU as their busiest engine type and vRAM as their dedicated video memory (from their own "GPU Engine" and "GPU Process Memory" counters), like Task Manager's per-process columns. The tooltips add the whole computer's figures, and a figure turns red when the whole computer's is at 90% or more. The log's notes every minute give both (`XNova: CPU 85%, RAM 12.3 GB; computer: CPU 100%, RAM 33.6 of 63.9 GB in use`).

## [v1.9.8] - 2026-11-23

### Added
- Choosing the GPU of non-cleavable crosslink searches (`gpu` / `auto` backends) on a computer with more than one: `sage --gpu "RTX 5000"` (a name as `--gpu-info` lists it, part of one, or `#n`), and in sage-gui Files > Resources > GPU to search on, kept with sage-gui's settings (not the search's) and passed as `--gpu`. Without it, the driver's choice; the log then names the GPU used and lists the others. A name the computer lacks is an error with `gpu` and a warning with `auto`.
- The log says where the GPU's time went at the end of a GPU search: on the device (work and copies back), ranking the survivors on the CPU, and setting up.

### Changed
- The `auto` crosslink backend takes the GPU only for databases of up to 250,000 peptides (targets and decoys), and the `cpu` backend above, with a log line saying so; an explicit `"backend": "gpu"` still searches on the GPU, with a note in the log. On the Cas9 library with 1,000 to 20,000 human entrapment proteins (CROSSLINKING.md, "Whole proteomes: cpu or gpu?") the `cpu` backend was the faster from about 250,000 peptides (2 min 33 s against 6 min 26 s at 7.3 million) and let no false match through at 1% FDR, where 9 of the GPU's 181 were false.
- The `gpu` crosslink backend (non-cleavable linkers) takes the spectra in batches instead of one at a time: one round trip to the GPU scores every peptide against up to 2,048 spectrum-and-precursor-hypothesis queries, the GPU keeps each query's best peptides (a score histogram finds its `chain_survivors`-th best score; the CPU then keeps exactly the best, as before), and the CPU pairs and rescores one batch while the GPU works on the next. Crosslink search step on an RTX 3080 Ti: 18.1 s to 0.25 s (Cas9 library, 3,222 peptides), 20.2 s to 1.2 s (24,038 peptides), 1 min 13 s to 10.6 s (Pol II run, 147,104 peptides), every output file identical. The `cpu` backend took 10.5 s, 9.1 s and 3.9 s.

## [v1.9.7] - 2026-11-22

### Added
- `crosslink.skip_linear_spectra` (sage-gui: Crosslinking > Spectra for crosslinks): the linear search runs on every spectrum file first, and the crosslink search then leaves out every MS2 spectrum whose best linear match is a target peptide at 1% FDR (`linear_spectrum_fdr`): a spectrum a linear peptide explains is taken not to be a crosslink. On its own or with `linear_proteins`. The log says how many spectra are left out, overall and per batch of files; the Progress tab gives the number. On four Pol II timsTOF runs it left out 2.5% of the MS2 spectra (those with a linear match at 1% FDR) and the crosslink search was not measurably faster; 3 of the 1,193 crosslink matches at 1% FDR of the full search were on those spectra (their linear matches scored far lower), costing one crosslink near the cutoff. It pays where the linear search identifies many of the spectra.

## [v1.9.6] - 2026-11-22

### Added
- `crosslink.linear_proteins` (sage-gui: Crosslinking > Proteins for crosslinks): the linear search runs on every spectrum file first, and the crosslink search then searches only the proteins with a target peptide at 1% FDR in it (`linear_protein_fdr`, PSM and peptide level; a shared peptide brings all its proteins) instead of the whole FASTA. For whole-organism proteomes: far fewer peptide pairs to try. The proteins are written to `LinearProteins.fasta` with their FASTA records as they were, each once (a protein repeated in the FASTA or in both crosslink databases is written and searched once). Each spectrum file is read twice. The Progress tab has the two stages it adds.
- `abs_pos_a` and `abs_pos_b` in `crosslinks.sage.tsv` and `crosslinks_FDRfiltered.sage.tsv`: the link residues' positions in their proteins' own numbering (one per protein, `;`-separated, in the order of `proteins_a` / `proteins_b`); multivalent searches add `abs_pos_c`, ... for the peptides of each species.
- The crosslink results are made in numbered parts, each announced in the log and then given its time and rate (`- crosslinks.mzid for xiVIEW and PRIDE: 1.3 s, 80,815 matches/s`); a part running longer than 15 s writes `progress:` lines with its matches done, rate and time left. sage-gui's Progress tab shows the part under way ("Results, part 8 of 10: crosslinks.mzid for xiVIEW and PRIDE, 40%") and moves its bar.

### Changed
- The crosslink results are much faster: 31 s to 4 s on our 21-file DSSO search of RNA polymerase II, identical files. Writing `crosslinks.mzid` looked up each spectrum's retention time and each peptide evidence's number by going through everything written before (28 s to 1.3 s); each peptide is now placed in its proteins once for all the reports; the Annotator exports read each spectrum file's index once per search (the linear and crosslink exports shared none) and several files at a time.
- The Progress tab's bar follows the crosslink search of a batch of files by the share of its spectra searched (from sage.exe's progress lines), instead of counting a batch half done when it starts.

## [v1.9.5] - 2026-11-19

### Added
- Five crosslinkers to choose from. PhoX (DSPP, 209.97181 Da) and TBDSPP (tBu-PhoX, the same crosslink once TFA has removed its tert-butyl groups): non-cleavable, IMAC-enrichable. DSAU (140.02219 Da) and DSPU (168.05349 Da): DSBU's MS-cleavable urea with C2 and C3 arms, stubs 57.02146 / 83.00073 and 71.03711 / 97.01638 Da (an amine and an isocyanate, 25.979 Da apart, as DSBU's). SDA and sulfo-SDA (82.04186 Da): a photo-crosslinker whose NHS ester takes K, S, T, Y and protein N-termini and whose diazirine any residue. The exports name them (mzIdentML: XLMOD:02258 PhoX, XLMOD:02134 SDA, UNIMOD:2058 for TBDSPP; DSAU and DSPU have no term), and the spectrum viewer names the urea stubs Ac/AcUr and Pr/PrUr.
- sage-gui's Modifications tab has Add crosslinker monolink...: a row per crosslinker (DSS/BS3, DSG/BS2G, DSSO, DSBU, DSAU, DSPU, cliXlink, PhoX/TBDSPP; the one chosen on the Crosslinking tab first) with +H2O, +NH3 and +Tris, which add its monolink quenched by water (hydrolyzed), ammonia (amidated) or Tris as a variable modification on K, with Unimod's name where Unimod has it. Unimod's ammonia-quenched DSPP (UNIMOD:2061, 225.9905 Da) is one hydrogen short of PhoX + NH3 (226.9984 Da); the preset uses 226.9984 Da and reports it by its mass. Zero-length reagents and SDA have none.
- sage.exe ends a search with a summary for people instead of the settings as JSON: the settings as a list under headings (database, spectra and matching, proteins, quantification, crosslinker, Bruker timsTOF, spectral libraries, and any other setting under its own name), the spectrum and output files by name under their folder, and the quality-control tables (digestion per file, MS1 polymers, diagnostic ions, entrapment) with aligned columns. results.json still has everything as JSON.

### Changed
- sage-gui's log detail is Verbose by default, also for those who used v1.9.4 (which saved Normal whether or not it was chosen); choosing Normal is remembered.
- The run header names both ends of a two-site reagent (EDC: "K and protein N-termini to DE and protein C-termini").
- Two messages of the timsTOF MS1 reader, written once per frame, are now trace messages, so a verbose log of a timsTOF search is not flooded by them.
- The fixed-modification warning leaves out an end that takes any residue (SDA's carbene), which would flag carbamidomethyl C in every search.
- sage-gui's menus may open taller (up to 760 px instead of egui's 400 px), so the Reagent menu shows all 15 reagents without scrolling.

## [v1.9.4] - 2026-11-19

### Added
- A log that says what a search is doing, at every moment. sage.exe begins with the computer (operating system, processor, memory), the database, the spectrum files (how many of each kind, their size), the settings that decide the matches, the crosslinker and the order of the work; writes a line for each spectrum file it reads (how long it took, how many spectra); writes a `progress:` line every 15 s on any step that runs longer (the files read or spectra searched of the total, the rate, the time left, the file being read); gives the crosslink FDR's matches at 1% by group (targets, target-decoy and decoy-decoy matches; inter- and intra-protein, loop-links, multivalent; recorded and guessed charges); and ends with where the time went (reading the spectra, the linear search, the crosslink search, everything else). On our DSSO search of RNA polymerase II with PRP40 (21 timsTOF runs) the log is never quiet for more than about 15 s; in v1.9.2 it went quiet for up to 16 minutes.
- sage-gui's log (Progress tab) shows each line with the local time it arrived, written the way Windows is set to write times and dates (Settings > Time & language > Language & region: 1:32:22 PM in the US, 13:32:22 in the UK, a 24-hour clock if chosen there), a line with the date where a day begins, and sage.exe's messages without its own UTC timestamp and module name. Before each line: the time of day, the date and time, the time since the start, or nothing. It counts the warnings and errors, saves the log (Save log...) and saves it next to the results when a search ends (`xnova_log_<date>_<time>.txt`). While a search runs, sage-gui notes the computer's CPU and memory use every minute, and says so when sage.exe has written nothing for 2 minutes. Files > Resources > Log detail > Verbose adds sage.exe's detail messages, such as each spectrum file with its size.

### Changed
- The program icon (both exe files, sage-gui's window and taskbar) is the XNova icon in fuchsia to orange, and so is the logo in `assets/xnova-logo.png`.

### Fixed
- A warning of the retention-time alignment (few landmark peptides) had a run of spaces in the middle.

## [v1.9.3] - 2026-11-19

### Changed
- sage-gui takes its colours from the fuchsia XNova logo. The accent (section titles, links, the selected tab and list row, the Run button) is the logo's fuchsia instead of orange, darkened to #da0078 on the light theme and lightened to #ee57aa on the dark one so that text in it reads at 4.5:1 or more. The toolbar and the action bar are tinted with the logo's gradient, fuchsia to orange, and edged with a ribbon of it at full strength in place of their separator lines. Greys lean rose instead of tan.
- Crosslink searches with the linear peptide search read each spectrum file once: both searches run on each batch of files while it is in memory, where each used to read every file. Reading Bruker timsTOF files is most of such a search: our DSSO search of RNA polymerase II with PRP40 (21 timsTOF runs, 16 threads) took 25 minutes instead of 43 (1,502 s against 2,605 s, run back to back on the same computer), with the same peak memory (3.45 GB). Its results are the same: every file is identical to those of an earlier run of the previous version, apart from `psm_id`. (A second run of the previous version differed slightly from both in the linear search's rescoring, which varied from run to run; see Fixed.) The linear results (FDR, proteins, `results.sage.*`) are now made once both searches are done, followed by the crosslinks'. sage-gui's Progress tab follows: "Search spectrum files" covers both searches, then "Linear peptide results (results.sage.tsv)" and the crosslink FDR.
- sage.exe uses mimalloc as its memory allocator: `--allocator mimalloc`, the default, or `--allocator system` for the operating system's (in sage-gui: Files > Resources > Memory allocator). On Windows, reading Bruker timsTOF files on many threads slowed down in the system's allocator the longer a search ran: one 1.9 GB file, searched eight times in a row on 16 threads, read in 3.2 s the first time and 16.6 s the eighth, and in 2.7 to 3.0 s every time with mimalloc. Our DSSO search of RNA polymerase II with PRP40 (21 timsTOF runs, 16 threads) takes 6 minutes instead of 25 (370 s against 1,502 s, and 43 minutes before each file was read once), reading its files in 84 s instead of about 20 minutes, and uses less memory at its peak (2.93 GB against 3.45 GB). The results are the same: identical crosslink results, and the same PSMs with the same scores and the same numbers at 1% FDR in the linear search (whose rescoring varied a little from run to run with either allocator; see Fixed); on three DSSO searches of the Cas9 library (Thermo), every file is identical. mimalloc 3.3.2 (MIT, Microsoft) is built in from the libmimalloc-sys crate; its license is in `licenses/mimalloc`. A block of memory is always given back to the allocator it came from, so the choice can be made on the command line.

### Fixed
- The linear search's rescoring gives the same results on every run. Two runs of the same search differed slightly: on our DSSO search of RNA polymerase II with PRP40 (21 timsTOF runs), `sage_discriminant_score` by up to 0.02, `posterior_error` by up to 0.13 and `spectrum_q` by up to 0.0014, with the same PSMs and the same numbers at 1% FDR, and with them `peptides.sage.tsv`, `proteins.sage.tsv`, the spectral libraries and the order of the rows. Its sums were computed in parallel in an order that depended on how the threads shared the work: the kernel density estimates behind the precursor mass-error feature and `posterior_error`, and the fits of the retention-time and ion-mobility models. The retention-time alignment also took its peptides in the order a concurrent map happened to hold them. Sums now run in fixed blocks, added up in order, and the alignment takes its peptides in order, at the same speed. Every file of a search is identical from run to run, apart from `psm_id` and the HTML report's time and plot ids. The values change once, by about as much as two runs used to differ (on the Pol II search, up to 0.02 in the discriminant score), with the same PSMs and the same numbers at 1% FDR.
- Text in sage-gui that read below 4.5:1 against its background (the WCAG AA level for body text) meets it now, in both themes: the accent on white (3.3:1, now 4.9:1), the selected tab (2.7:1) and the Run button's label (3.0:1), now 5.3:1 or more; warnings (2.8:1 on white) and success messages such as "Finished" (3.4:1 on white), errors on the dark panel (3.5:1), the Cancel button's label on the light theme (4.0:1), the two-database badge on the dark theme (2.1:1), and hints and notes (egui's weak text: 2.9:1 on white and 4.1:1 on the dark panel, now 5.1:1 on both). The status colours, written out in 35 places, now come from the theme, and a test checks every text colour against what it is drawn on, including every point of the bars' tint. Disabled buttons fade towards grey, so they now show a light grey fill.

## [v1.9.2] - 2026-11-19

### Fixed
- Crosslink FDR of loop-links: their q-values are `(decoys + 1) / targets` instead of `decoys / targets`. Loop-links have an FDR group of their own, which is small, and the targets ranked above every decoy loop-link got a q-value of 0 however few they were. Now a loop-link passes at 1% only when at least 100 target loop-links rank above the first decoy (the knockoff+ estimate of Barber & Candès 2015). Checked on the two synthetic DSSO libraries of issue #1, Cas9 (Beveridge et al. 2020, PXD014337) and ribosomal (Matzinger et al. 2022, PXD029252), whose peptides have a single linkable lysine each, so that every loop-link is false. Scored against the papers' peptide groups (a found peptide counts as the library peptide that contains it or that it contains: trypsin trims some at an internal R), with the sage-gui default settings and `"crosslink": {"reagent": "dsso"}`, the 10 and 5 loop-links at 1% were all false with q 0, and none pass now: the matches at 1% go from 882 to 872 (Cas9) and from 2,011 to 2,005 (ribosomal) with the same true ones, their true FDR from 2.2% to 1.0% and from 1.7% to 1.5%, and that of their unique crosslinks from 6.4% to 2.2% and from 3.5% to 2.5%. With `isotope_errors: [-1, 3]`, the matches' true FDR goes from 2.7% to 2.1% and from 1.7% to 1.2%. Where loop-links are many, the `+ 1` costs little: on our DSSO search of RNA polymerase II with PRP40 (21 timsTOF runs), loop-link matches at 1% go from 897 to 868 and unique loop-links from 168 to 165, with the pairs unchanged (1,417 matches, 406 crosslinks). Pairs keep their estimate (`TD / TT`, at least `DD / TT`), which held on both libraries.
- The log's count of unique crosslinks at 1% FDR counted a crosslink once per FDR group it passed in, so one matched at both a recorded and a guessed precursor charge (timsTOF data) counted twice: on the RNA polymerase II search the log gave 587 unique crosslinks and the line after it, for `crosslinks_FDRfiltered.sage.tsv`, 577. Each now counts once, as in the file.

## [v1.9.1] - 2026-11-14

### Changed
- mzML files are read about twice as fast: their binary data arrays (base64, zlib) are decoded in parallel, in batches of 32 MB of base64 kept in file order, with one reused inflater per thread rather than a decoder per array. Two 730 MB mzML files of PXD028735 (136,000 spectra each) read in 8.6-9.9 s instead of 16.9-18.2 s on 16 threads, with the same results. Suggested by Patrick Garrett from Sage Plus (issue #1).
- The Thermo RAW reader, sage-plus-raw, is at 0.2.0: it no longer keeps the scan records in memory after opening a file. None of the calls XNova makes changed; its spectra still match ProteoWizard's.

### Fixed
- An MS2 scan with no precursor (neither a selected ion nor an isolation window target) no longer stops the search with a panic: it is skipped, and the log says how many such scans each file had (as in lazear/sage#248).
- mzML arrays in an MS-Numpress encoding are refused with an error naming the encoding. They used to be read as plain floats (wrong m/z values) or dropped, depending on the order of their parameters.
- Crosslink FDR: `crosslinks_FDRfiltered.sage.tsv` kept target-target matches by their CSM q-value alone (`spectrum_q` <= 0.01), so the unique crosslinks counted from it were not at 1% FDR: on two synthetic DSSO libraries the maintainer of Sage Plus measured them at 12.3% and 5.3% true FDR, against 4.1% and 2.1% with `crosslink_q` <= 0.01 as well (issue #1). It now requires both, and its log line gives its unique crosslinks. The crosslinked-protein FASTA files (`xlinkProtein_*pctFDR.fasta`), which took a match when either q-value passed, require both too, as the crosslink plot and the spectral library already did.

## [v1.9.0] - 2026-11-14

### Added
- Annotated spectra: the spectrum and the peptide map are linked, both ways, by hovering (or clicking, to keep it; again, elsewhere or Esc to let go). A peak: the residues its ions hold are framed in the map and in bold, their hooks or triangles drawn thicker and the other glyphs faded; a b/y ion holding a link residue with the linker intact carries the whole partner (as Annotator's engine computes its mass), so both peptides are framed; internal ions frame their stretch. A hook, nested stub hook or stub triangle (pairs and multivalent species): all its peaks are picked out in the spectrum, every charge and neutral loss, with a band behind each, a wider bar and every interpretation in bold (stacked where they would overlap), the other peaks faded. A line above the map names the ions with their m/z, mass error and residues.
- Export figure: **picked ions** picks out the peak or glyph clicked in the figure too.

### Fixed
- Annotated spectra: internal ions were labelled at the wrong masses. Annotator's engine (mzannotate 0.2.0) builds an internal fragment from its stretch's formula combined with itself, so every internal ion came out the stretch's mass too heavy (IST of FISTLQVKLYGR at m/z 603.33 instead of 302.17): peaks were labelled with internal ions they are not, and the real ones were missed, which also counted towards the peaks and intensity annotated. XNova now takes the excess off each internal ion, measured per stretch against the engine's own b and y ions (so a fixed engine needs no change), and matches them itself. Internal ions spanning a link residue are left out.

## [v1.8.7] - 2026-11-14

### Added
- Annotated spectra: the Up and Down arrow keys step through the match list from the match picked, scrolling it into view (not while typing in a text box).
- Annotated spectra: the matches listed are picked by kind in any combination, with check boxes for linear peptides, crosslinks, loop-links and multivalent species (before: linear and crosslinks, with loop-links and multivalent species counted as crosslinks). A kind not in the results is greyed out.

### Fixed
- Modifications tab: the motif box of the Site rule column was squeezed to its smallest width, so its hint showed only "mot" (of "motif, e.g. N-{P}-[ST]"), and the Neutral loss box was cut to the width of its heading ("Da, e.g. 97.9"). Both are now 150 points wide, in the table and in the Saved modifications editor: the motif hint shows in full, and two neutral losses fit. A text box in a table took at most the width of its column on the previous frame, which started at the heading's.
- At start-up sage-gui grows its window to fit the widest tab, as it already did for the tallest (within the screen), so the wider Modifications table shows whole.

## [v1.8.6] - 2026-11-14

### Fixed
- sage-gui always uses the sage.exe next to sage-gui.exe when it starts, whatever sage.exe it used before. It used to keep the sage.exe it remembered from an earlier run (`%APPDATA%\sage-gui\state.json`) as long as that file existed, so after an upgrade it could run an older sage.exe from another folder, which stopped at the new settings it did not know (e.g. `unknown field precursor_window`).
- sage-gui asks sage.exe its version, and says so under Files > Programs, in the messages at start-up and when Run is pressed: an error (the search does not start) when sage.exe is missing or of another version than sage-gui, a warning when there is no sage.exe next to sage-gui.exe or another one is set, or when it does not report its version. Another sage.exe set under Files > Programs is used until sage-gui closes.

## [v1.8.5] - 2026-11-14

### Added
- CSM report, `crosslinks_CSMs.csv`, written by every crosslink search: the target crosslink-spectrum matches at 5% FDR as a table to read, in the manner of MS Annika's and xiSEARCH's CSM tables, best first, with their confidence (High: CSM q-value at most 1%, Medium: at most 5%), crosslink type (inter-protein, intra-protein, homomeric, loop-link, multivalent), topology, each crosslink in its proteins (`RPAB5_YEAST:K59-RPB2_YEAST:K813`), scores, the spectrum (file, scan, RT, ion mobility, charge, m/z, masses, mass error) and each peptide in columns of its own (sequence, modified sequence, link sites, proteins, start and link sites in each protein, its own score and matched ions): A and B for a pair, A for a loop-link, and A, B, C, ... for every peptide of a multivalent species, as many as the largest species in the file has. In `crosslinks.sage.tsv` a species keeps one row whose peptide, protein and score columns hold its first link only, with the whole species in `species`.
- Multivalent species keep each peptide's own score (shown in the CSM report).

## [v1.8.0] - 2026-11-14

### Changed
- Crosslink FDR ranks a peptide pair by its weaker peptide's score (the smaller of `score_a` and `score_b`, then the joint hyperscore) instead of the joint hyperscore, which let one long, well-matched peptide carry a partner matched by chance past true pairs. Loop-links and multivalent species keep their hyperscore; `crosslinks.sage.tsv` stays sorted by hyperscore.
- Crosslink FDR counts each target-decoy pair as one false target pair (`TD / TT`, never fewer than the decoy-decoy pairs) instead of `(TD - DD) / TT`, which is a lower bound and was too optimistic once pairs are ranked by their weaker peptide (about three times the nominal 1% on a DSSO dataset, by the precursor mass errors of the accepted matches).
- Matches of precursors without a recorded charge get their FDR among themselves. Such precursors are searched at every charge of `precursor_charge`; the higher charges match long peptides by chance with high scores, and with a wide range (e.g. 2-8) those matches set the score threshold for every crosslink.
- MS-cleavable linkers: a peptide's doublet may be its short stub with the alternative stub as well as with the long one (DSSO: alkene + thiol, 31.97 apart, beside alkene + sulfenic acid), and the partner peptide no longer has to show a stub peak: its mass follows from the precursor, in a window sized from the precursor tolerance (it was the fragment tolerance of the partner's own mass, too tight for a small partner of a large precursor), and the pair must fit the precursor tolerance. The partner's stub peaks are counted in `stub_peaks` (now up to 5: short, long and alternative), at the peptide's exact mass. `require_complete_doublets` asks for two of them; asymmetric linkers (cliXlink) still need one of the partner's own arm.

### Added
- `crosslink.precursor_window` (on by default; sage-gui: Crosslinking > Precursor mass window): each run's precursor mass error is learned from the confident matches of a first pass (median +- 2.58 robust standard deviations, the central 99%), and the q-values are assigned among the matches within it; matches outside keep their row with q = 1. Random matches spread over the whole precursor tolerance, true ones do not, and an uncalibrated run is centred off zero. The log gives each run's window.

### Fixed
- The log no longer says "MS-cleavable crosslinker: loop-links are not searched": they are.

## [v1.7.5] - 2026-11-12

### Added
- Protein interaction networks: Annotated spectra tab > **Protein network...** draws a crosslink search's proteins as a network, a node per protein (sized by crosslinks, CSMs or partners) and an edge per pair of proteins crosslinked to each other (wider for more crosslinks or CSMs, optionally numbered), with loops for crosslinks within a protein, at the crosslink plot's thresholds. **Look up in UniProt and STRING** fetches, by accession, each protein's name, gene, organism, function, subcellular locations, GO terms, Complex Portal complexes, Reactome pathways and keywords (UniProt REST API) and the interactions between the proteins with their evidence (STRING API), sending only the accessions; kept in `network/protein_info.json` in the results folder with the UniProt release, STRING version and date, so the network is drawn again offline. Nodes are grouped and coloured by complex, pathway, GO process, function or component, location, keyword, the network's Louvain modules (with the modularity) or the user's own groups (a table of protein, group and colour): the term shared by the most proteins first, with groups left out, terms preferred, labels and colours of one's own and group names in the figure. Edges are coloured as known to STRING (experiments, curated databases, either, or the combined score, at a chosen score) or new, by the complex or pathway both proteins share, within a group, or one colour. Layouts: force-directed (Fruchterman-Reingold), clusters by group, or a circle, with another layout at a click and proteins dragged in the preview; labels, sizes, colours, legend (right, left or below) with the numbers, title, fonts and text styles. Hovering over a protein shows what was looked up. Exports: SVG, PDF, PNG and TIFF; Cytoscape (`.cyjs`, with the layout and every annotation), GraphML, and tables of the proteins and crosslinked pairs (residue pairs, STRING scores, shared complexes and pathways); **All to results folder** writes them all to `network/`, and `sage-gui --network <results folder> [style.json] [--look-up]` without a window.
- Crosslinked proteins as FASTA files: every crosslink search writes `xlinkProtein_1pctFDR.fasta`, `xlinkProtein_5pctFDR.fasta` and `xlinkProtein_10pctFDR.fasta`, the proteins of its crosslinks at 1%, 5% and 10% FDR, each copied from the search's FASTA file(s) as it was (header line and sequence lines), in the file's order. A match counts at a level when it is target-target and its CSM q-value (`spectrum_q`) or crosslink q-value (`crosslink_q`) is within it, so that no protein is missing whichever FDR the results are used at (`crosslinks_FDRfiltered.sage.tsv`, or sage-gui's FDR setting for xiVIEW and the crosslink plot). Both peptides of a pair, loop-links and every peptide of a multivalent species count, with every protein a peptide is found in. A level without crosslinks writes no file.

## [v1.7.0] - 2026-11-11

### Added
- Crosslink plots (Circos): `sage-gui` draws a crosslink search's crosslinks as a circular plot in the style of Circos (https://circos.ca, Martin Krzywinski), with its own renderer (no Circos, Perl or internet connection). Proteins are arcs scaled to their length with residue ticks; each crosslink at the q-value threshold (CSM and crosslink q-value, 0.01 by default; at least N CSMs) is a curve between its residues, coloured by kind (between proteins, within a protein, loop-link, multivalent), protein, score, q-value or CSMs, or one colour, and wider for more CSMs. Tracks show the crosslinked sites, the linear search's coverage, the linker's reactive residues and the user's own regions (a tab-separated file of protein, start, end, label and colour). Annotated spectra tab > **Crosslink plot...** opens it with a live preview and every setting: proteins shown, order, labels and colours (Tableau 20, Okabe-Ito or grey palettes), ring, gaps, start angle, ticks, label placement, tracks, link colours, width, opacity and curvature, canvas size, background, title and legend; the text: a font picked from those installed (or a CSS font list), and the size, bold and italic of the title, protein labels, tick numbers, legend and annotation labels each (also in the Circos files, in Circos' fonts); built-in styles (default, monochrome, dark, review); export as SVG, PDF, PNG or TIFF (72-1200 dpi). After every crosslink search, `circos/` in the results holds the plot as SVG, PDF and PNG, its style (`circos_style.json`), a protein-by-protein table for Circos' table viewer (https://mk.bcgsc.ca/tableviewer/) and, in `circos_input/`, the plot as Circos input files (karyotype, links, tracks and `circos.conf`). `sage-gui --circos <results folder> [style.json | template name]` writes them without a window.
- Crosslink plot highlights: crosslinks picked out in colours of their own, wider and on top (Highlights section): one crosslink (from a searchable list of every crosslink), a protein's crosslinks, those between two proteins, a kind (between proteins, within a protein, loop-links, multivalent), or those in a stretch of a protein. The first highlight that picks a crosslink colours it; **dim the others** greys the rest. Legend rows with their counts; the same colours, widths and drawing order (`z`) in the Circos files.
- The crosslink plot's legend goes in a corner of the user's choice, and the circle keeps clear of it: moved away and, only if need be, drawn smaller, so that labels and legend never overlap (a larger legend ran into the protein labels).
- Crosslink plot templates: a plot's style saved under a name (**Templates > Save as**) and applied to other results (**Apply**) to give their plot the same look; **Update**, **Rename** and **Delete** (each asking first). A template keeps the crosslinks drawn, ring, labels, ticks, tracks, link colours and widths, canvas, background, font and each text's size, bold and italic; **with these proteins** also keeps the proteins shown, their order, labels and colours (palette colours frozen as saved), the annotation file and the title, matched by accession. The **default** template is used when the window opens, for the plot written after each search and by `sage-gui --circos`. Templates are kept in `%APPDATA%\sage-gui\library.json` with the saved crosslinkers and modifications; templates a version cannot read are kept as they are.

## [v1.6.0] - 2026-11-10

### Added
- Spectral libraries for DIA searches in DIA-NN, Spectronaut and PEAKS (`spectral_library: {}`; `sage-gui`: Scoring & output > Spectral libraries). The confident PSMs become a library the way EasyPQP (`easypqp convertsage` + `easypqp library`, at its defaults; https://github.com/grosenberger/easypqp, George Rosenberger, BSD-3-Clause) makes one, reimplemented natively in `sage.exe` (no EasyPQP code, no Python): target PSMs at 1% PSM, peptide and protein FDR (`psm_fdr`, `peptide_fdr`, `protein_fdr`; a database of a few proteins, which cannot reach 1% protein FDR, is filtered at PSM and peptide level only), proteotypic peptides only (`proteotypic`), each precursor's best PSM in every run, retention times on one scale across the runs (the runs' alignment, 0-100; with `irt`, calibrated to Biognosys' iRT kit peptides found by the search) and, from timsTOF runs, ion mobility (1/K0) calibrated to the run with the most precursors; then the median of the runs and each fragment's median intensity (`consensus`), every PSM's matched fragments scaled to 10,000, the 20 most intense kept and precursors with fewer than 3 left out (`max_fragments`, `min_fragments`). Two layouts (`formats`): `library.tsv`, EasyPQP's OpenSWATH columns with its DIA-NN fragment columns (DIA-NN reads it as it reads FragPipe's libraries; PEAKS Studio's Library Viewer as an OpenMS library; OpenSWATH through TargetedFileConverter), modifications as `(UniMod:N)`; and `library.spectronaut.xls`, the columns of a Spectronaut library export (Spectronaut; DIA-NN and PEAKS read Spectronaut libraries too), modifications by Spectronaut's names (`[Oxidation (M)]`), others as `[+mass]` for Spectronaut to map. The search keeps every PSM's matched fragments for them, as with `annotate_matches`.
- Crosslink libraries: a crosslink search with `spectral_library` also writes `xlibrary.tsv` and `xlibrary.spectronaut.xls`. Each crosslink at 1% CSM and unique-crosslink FDR (`crosslink_fdr`; pairs and loop-links, not multivalent species) is one precursor, written as Rappsilber Laboratory's xiDIA-library writes crosslinks for Spectronaut: the two peptides in alphabetical order joined by `_`, the crosslinker on each linked residue (`FVK[DSSO]VR_MILTHVDLIEK[DSSO]FLR`), the crosslink's own precursor m/z and fragment m/z, which peptide each fragment comes from (`FragmentPepId`) and whether it carries the linker (`CLContainingFragment`). The fragments are those the crosslink search matches: both peptides' backbone ions, those containing the link site with the partner peptide and the linker or, for MS-cleavable linkers, a stub, at their most intense peak. Runs, retention times and ion mobilities are combined like the linear library's, on its scale. DIA-NN uses a library's decoys instead of making its own (which would be meaningless for a pair), so `xlibrary.tsv` has one decoy per crosslink (`crosslink_decoys`): both peptides reversed as the search's decoys are (rotated where reversing changes nothing), fragment masses recalculated, intensities kept; a decoy peptide never has the sequence of a target peptide of the search (I and L alike): it is rotated instead, and a crosslink whose peptides cannot be made into such decoys gets none. The form is that of xiDIA-library (https://github.com/Rappsilber-Laboratory/xiDIA-library, Apache-2.0; Müller et al., Mol Cell Proteomics 2019, doi:10.1074/mcp.TIR118.001276), reimplemented. On two timsTOF runs of a DSSO-crosslinked Pol II complex: 718 linear precursors with ion mobility, and 92 crosslink precursors (81 crosslinks, 42 loop-links) from 179 CSMs at 1% FDR.

### Changed
- Decoys whose sequence is a target's with I and L alike are no longer searched. Sage already left out a decoy with exactly a target's sequence; I and L are isobaric, so a decoy that differs from a target only by I and L has the target's precursor and fragment masses and would score the target's true hits as decoys. Applied to every database, including peptides merged from the prefilter's chunks (which could also miss exact matches between chunks). On the four PXD028735 HYE runs (human, yeast and E. coli) this drops 1,709 of 2.85 million decoy forms; before, 300 decoy PSMs had a target's sequence, 135 of them scoring within 1% FDR (true hits taken as decoys), and now none: 248,003 target PSMs and 57,440 peptides at 1% FDR instead of 247,021 and 57,067 (protein groups 6,891 instead of 6,913).

## [v1.5.0] - 2026-11-10

### Added
- Thermo `.raw` files are read directly by `sage.exe`, with no converter or Thermo software: `"mzml_paths": ["run1.raw"]`. A built-in pure-Rust reader (sage-plus-raw, Apache-2.0, from Sage Plus, a fork of OpenTFRaw) decodes each scan's centroid peaks, with Thermo's monoisotopic precursor m/z (else the isolation target), charge and isolation window, and the native spectrum ids msconvert writes (`controllerType=0 controllerNumber=1 scan=N`), so results read as those of a converted mzML. Scans are decoded in parallel; MS1 scans only when LFQ or SILAC needs them; a scan that cannot be decoded is skipped with a warning. On ProteoWizard's Thermo test files (BSA HCD and ETD scans) the spectra equal ProteoWizard's centroid mzML (precursor, charge, isolation window, retention time, every peak), and a search gives the same PSM, score and matched peaks from the `.raw` file as from the mzML.
- `sage-gui`: Files > Programs > Thermo .raw files: **read directly** (default) or **convert to mzML first** with msconvert or ThermoRawFileParser, as before. TMT with `.raw` files read directly shows a warning (reporter intensities are the instrument's centroid intensities, as in a converted mzML); TMT signal-to-noise needs the noise arrays of a converted mzML, so it stops the run with `.raw` files read directly, and ThermoRawFileParser is then run with its noise data (`-N`, into `converted_mzML_noise`). `sage.exe` refuses `quant.tmt_settings.sn` with `.raw` files read directly.
- The Annotated spectra viewer and xiVIEW read `.raw` files scan by scan, without decoding the whole file. mzIdentML exports name the format "Thermo RAW format" with "Thermo nativeID format" ids.
- Initiator methionine clipping (`database.clip_n_term_met`, default off; `sage-gui`: Database & enzyme > Initiator methionine). A protein whose initiator Met methionine aminopeptidase removes (second residue G, A, S, T, C, P or V) is also digested without it: the peptides starting at residue 2 are added as protein N-terminal, so protein N-terminal modifications (e.g. acetylation) and crosslinks to the protein N-terminus (`[` sites) apply to them. The unclipped peptides stay; decoys are made the same way; a peptide that already started at residue 2 becomes protein N-terminal instead of internal. Enzymatic digests only (no digestion included); a non-specific digest is unchanged.
- Quality control on every search (adapted from Sage Plus, MIT): `digestion.tsv`, one row per file and a total, with the peptides at 1% FDR that have 0, 1 or 2+ missed cleavages, a ragged N- or C-terminus or neither end made by the enzyme (each peptide located in its protein and judged by the enzyme's own cleavage sites; decoys subtracted per class); a polymer check of MS1 spectra (PEG, PPG and polysiloxane ladders of 4+ members at charges 1-3 with H+, Na+ or NH4+, 10 ppm; a warning when one carries more than 5% of a file's MS1 signal); and, with `diagnostic_ions` (`true` for glycan oxonium, acetyl-lysine and phosphotyrosine immonium ions, or a list), `diagnostic_ions.tsv` from the raw MS2 peaks. Summaries go to the log, the `qc` section of `results.json` and `sage-gui`'s Progress tab; `sage-gui` has the diagnostic-ion option under Scoring & output > Quality control. Thermo `.raw` files read directly now include their MS1 scans for the polymer check.
- Memory: `sage.exe` reports its peak memory use at the end of a search, and with `max_memory_gb` (or `--max-memory <GB>`) stops the search with a message and exit code 137 when it reaches that much, sampled every 250 ms. `sage.exe <config> --estimate` prints the size of the database the search would build (peptide forms, decoys, fragments, memory) and the spectrum files, without searching: each peptide's forms are generated and counted one at a time with the search's own code, so modifications, limits, SILAC channels and labelled proteins are counted as searched. `sage-gui`: Files > Resources > Database size > **Estimate**; Max RAM is also passed to sage.exe as `--max-memory`; the Progress tab shows the peak memory.
- timsTOF ion mobility from the instrument's calibration (adapted from Sage Plus, MIT): 1/K0 now comes from each frame's `TimsCalibration` model in `analysis.tdf` (ModelType 2, as Bruker's software reports it) instead of a straight line between the acquisition limits: precursors at their fractional scan number in their parent frame, MS1 traces per frame (LFQ, SILAC), and the Annotated spectra viewer alike. On the timsTOF runs tested the linear scale read 1/K0 up to 0.018 too low (1.3%, at high 1/K0). `bruker_config.ion_mobility_scale: "linear"` (sage-gui: Spectra > timsTOF ion mobility) restores the previous scale; a file without a usable calibration falls back to it with a warning.
- Nonlinear retention-time alignment across runs (`retention_time_alignment`, default `nonlinear`; adapted from Sage Plus, MIT): the consensus time of each peptide shared by several runs is its median; a robust affine fit (least median of squares) rejects inconsistent landmarks, and a monotone piecewise-linear warp through binned medians (isotonic regression) follows local gradient changes, refitted once with the landmarks that follow it. Runs with fewer than 16 shared landmarks, or spanning less than a quarter of the run, keep the robust straight line. Used by LFQ, SILAC and crosslink quantification and the aligned-time rescoring feature. `"linear"` restores the previous least-squares line. `sage-gui`: Scoring & output > Quantification > Retention-time alignment.
- Entrapment report (`entrapment: {"tag": "ENTRAP_"}`; `sage-gui`: Quality control > Entrapment proteins): add proteins that cannot be in the sample (another species' proteome, or shuffled sequences) to the FASTA with a tag in their accession, and every discovery that maps only to them is a known false one. `entrapment.tsv` (and the `qc` section of `results.json`, and the log) give, at a reported 1% and 5% FDR, for PSMs, peptides, proteins and crosslink-spectrum matches, the lower bound `N_e / (N_t + N_e)` and the combined estimate `N_e (1 + 1/r) / (N_t + N_e)` of the false discovery proportion (Wen et al. 2025, Nature Methods), with the entrapment-to-original ratio `r` taken from the search's own database. A discovery shared by an original and an entrapment protein counts as original; for crosslinks, the ratio is that of random peptide pairs, `(1 + r)^2 - 1` (an approximation).
- `lfq_long.tsv` (adapted from Sage Plus, MIT): label-free quantification in long form next to `lfq.tsv`, one row per precursor and run, with the run's intensity, `ms2_confirmed` (the run identified the precursor itself at 1% FDR; otherwise the intensity was found by matching between runs), the peak's apex, integration bounds and FWHM in the run's own retention times, its isotope spectral angle, and `extraction_q`, a row-level q-value from the paired decoy traced the same way in the same run (a diagnostic of each run's extraction, not a calibrated match-between-runs FDR; an extraction without signal gets 1). `quant.lfq_settings.long_form` (default on); `sage-gui`: Scoring & output > Quantification > Long-form table.
- Dimethyl labelling (Boersema et al. 2009): `database.silac` labels the peptide N-terminus too (`"^"`), and `silac.light` gives the light channel a label of its own, added as a fixed modification; channel labels are the channels' full masses. Light +28.0313 (UNIMOD:36), medium +32.0564 (UNIMOD:199) and heavy +36.0757 (UNIMOD:330) on K and the N-terminus, with SILAC's tracing, ratios and tables; an acetylated protein N-terminus stays unlabelled. `sage-gui`: Scoring & output > Quantification > SILAC / dimethyl: Dimethyl duplex (light, medium) or triplex.
- Named modifications (adapted from Sage Plus, MIT): a modification may carry a `position` (`not_n_term`, `not_c_term`, e.g. GlyGly or acetyl on a lysine that blocks trypsin, or `internal`) and a PROSITE-style `motif` matched against the protein around the site, so it may reach past the peptide (`N-{P}-[ST]`, `[ST]-P`, `R-x-x-[ST]*`), and `neutral_losses`: fragments containing the modified residue are also matched less the loss (phospho on S/T: 97.976896). Keys may name the site (`first_residue:Q`, `protein_last:K`, `peptide_n_term`, `internal_residue:K`, `motif:N-{P}-[ST]`) next to the symbols, so upstream configurations load as before. Decoys keep their target's sites. `sage-gui`: Modifications > Site rule and Neutral loss columns, also in saved modifications; the phospho S and T presets carry the H3PO4 loss.
- Site localization (`localization: {}`; adapted from Sage Plus, MIT): the variable modifications of each spectrum's best PSM are moved over every residue that could carry them and over decoy residues that cannot (`decoy_residues`, default A), and each arrangement is rescored. `results.sage.tsv` gets `localized_peptide` (ProForma 2.0, with localization scores where a site is uncertain: `S[UNIMOD:21#g1(0.90)]T[#g1(0.10)]`), `localization_probability` and `localization_q`, the false localization rate from arrangements a decoy residue wins, estimated for each modification on its own (Ramsbottom et al. 2022's decoy amino acids, per PTM); a PSM's is that of its least certain modification, so a modification often misplaced on a decoy residue (Met oxidation next to alanine) does not raise the q-values of the others. On PXD007058 phospho (Met-ox and STY variable, max_variable_mods 1), 6,972 of 10,051 phospho PSMs at 1% FDR are localized at 1% FLR (Sage Plus: 6,014 of 10,044). `sites.tsv` lists the sites on proteins, with a site-level target-decoy q-value. `sage-gui`: Scoring & output > Quality control > Site localization.
- Mass-offset modifications (`"search_mode": "mass_offset"` on a variable modification; adapted from Sage Plus, MIT): the modification is not expanded into the fragment index. Every spectrum is also searched at its precursor mass less the offset, with fragments matched both as indexed and shifted by the offset, and each candidate is scored with the offset on every site it may take (its key, `position` and `neutral_losses` apply; a motif does not). At most one offset goes on a peptide, on a residue or terminus without another modification, next to the indexed modifications; it does not count towards `max_variable_mods`. The placed peptides are ordinary PSMs for FDR, quantification, localization and the outputs. For large or rare modifications that would grow the index, such as a crosslinker's monolinks searched without a crosslink search (DSSO hydrolysed, 176.01433 on K and the protein N-terminus, with losses 122.00377, 90.0317 and 72.021135). Linear searches only, and not with SILAC or labelled proteins. On two DSSO-crosslinked Pol II timsTOF runs, the hydrolysed monolink as a mass offset kept the index at 3,873 peptides (6,821 when indexed) and gave 1,264 monolink PSMs at 1% FDR (1,236 indexed); of the spectra both searches identified, 99.7% got the same peptide, the rest equal-scoring monolink positions. `sage-gui`: Modifications > Search: mass offset.
- Site libraries (`database.site_library: {"path": "sites.tsv"}` and `"site_mode": "library"` on a variable modification; adapted from Sage Plus, MIT): the modification is searched only at the protein sites a table lists for it (columns protein, position, residue, modification by name or mass), such as the `sites.tsv` of an earlier search with `localization`; with a `site_q` column, only the sites at or below `max_q` (default 0.01). A site is found on a peptide in each protein it belongs to, and decoys keep their targets' sites; site localization still considers every residue. On the same runs, the 85 monolink sites at 1% site FDR from an indexed search's `sites.tsv` cut the index from 6,821 to 4,871 peptides, with 1,265 monolink PSMs, all at library sites (a demonstration: the library came from the same runs). `sage-gui`: Modifications > Search: library sites, and Site library.
- Streamed prefilter: with `database.prefilter` and more spectrum files than `--batch-size`, each batch of files is read once and searched against every database chunk, instead of every file being read again for every chunk.
- Retention-time alignment warns about a run whose alignment rests on few or inconsistent landmark peptides (a sparse fraction): its aligned times and MS1 quantification may be unreliable.
- README: a head-to-head comparison with upstream Sage v0.15.0-beta.2 and Sage Plus on the three peptide-search tests of the Sage Plus benchmark: DDA of a human/yeast/E. coli mixture with LFQ (PXD028735), dual HCD/ETD (PXD018176) and phospho with localization and mass offsets (PXD007058). XNova's identifications are within 0.1% of upstream Sage's on all three.

### Changed
- Picked FDR at the peptide, protein and protein group levels (adapted from Sage Plus, MIT): each target now competes with its own decoy and only the winner of each pair is ranked (a tie goes to the decoy), with q = `(decoys + 1) / targets` at each complete group of tied scores, made monotone; the loser of each pair gets q = 1. Upstream Sage ranked both members of every pair and counted decoys as a sum of KDE posterior error probabilities, which could let a target beaten by its own decoy pass. `peptide_q`, `protein_q` and `protein_group_q` are now the textbook picked target-decoy estimate, so counts at 1% FDR can differ slightly from earlier versions; PSM-level q-values (`spectrum_q`) and LFQ peak q-values are unchanged.

## [v1.2.0] - 2026-11-09

### Added
- `sage-gui`: saved crosslinkers. On the Crosslinking tab, the crosslinker set up (a preset or a custom one: linker mass, MS-cleavable or not, stub masses, reactive residues or Site 1 / Site 2) can be saved under a name, and is listed under Saved crosslinkers and in the Reagent menu for later searches. **Use** sets a saved crosslinker up; **Edit** sets it up to change it with the usual controls, then **Save changes** or **Cancel**; **Delete** asks first.
- `sage-gui`: saved modifications. On the Modifications tab, **Save...** on a row saves that modification under a name (suggested from its Unimod record), with its type, target, mass shift, maximum per peptide and ProForma name. Saved modifications are listed under Saved modifications and in an *Add saved modification...* menu. **Add** puts one in the search; **Edit** changes it in place; **Delete** asks first.
- Both lists are kept in `%APPDATA%\sage-gui\library.json`, apart from the search settings, and written as soon as something is saved, edited or deleted. A file that cannot be read is kept as `library.json.bak` before it is replaced. See CROSSLINKING.md, "Saved crosslinkers and modifications".

## [v1.0.2] - 2026-11-09

### Changed
- `sage-gui`: Unimod is bundled. The Unimod accession lookup on the Modifications tab reads a copy of Unimod's XML export compiled into `sage-gui` (Unimod of 17 February 2026, 1,560 modifications), so it needs no internet connection and no longer downloads Unimod from unimod.org on first use, or again for every accession it could not find. unimod.org is contacted only when you click **Check unimod.org** for an accession that is not in the bundled copy, at most once a day; that download is kept and used while it is newer than the bundled copy. The tests no longer download Unimod either.
- Unimod is credited and cited: README (Citation, Acknowledgments), CITATION.cff (Creasy & Cottrell, *Proteomics* 2004), and a notice under the lookup. Unimod's data is a public domain database under the Design Science License; XNova redistributes the XML unchanged, with its copyright notice and the license (`crates/sage-gui/assets/unimod`; release downloads carry it as a `unimod` folder).

### Fixed
- CI: the Rust workflow runs its test searches with `cargo run --bin sage`. A bare `cargo run` had failed on every push since `sage-gui` joined the workspace, as Cargo could not choose between the two programs.

### Removed
- The Docker image workflow (`.github/workflows/docker.yml`). It never published an image (the workflow token cannot write packages) and failed on every release; XNova releases are Windows zips.

## [v1.0.1] - 2026-11-06

### Added
- `sage.exe` carries the XNova icon too (Explorer, shortcuts), like `sage-gui.exe`.

### Changed
- XNova branding: the application icon (window, taskbar and `sage-gui.exe`) is the XNova icon, and the README shows the XNova logo, with a new title, introduction and list of major features.
- Renamed from garlic to XNova throughout: links point to https://github.com/xLinkKnight/XNova; the development variables are `XNOVA_XIVIEW_DIR`, `XNOVA_XIVIEW_RESULTS` and `XNOVA_XIVIEW_MINUTES` (were `GARLIC_…`); xiVIEW shows the scores as `XNova:hyperscore` and `XNova:q-value`. The `xiview` folder is rebuilt to match (it loads multivalent link metadata from `get_xnova_link_metadata`), so use it with this sage-gui, not an older one.
- `sage-gui`: the theme's blue accents are now the orange of the XNova logo: section titles, links, selected tabs, the Run search button, hover and selection tints, the text cursor and the running status. Orange (#e8650a) on the light theme and orange-gold (#f59e1f) on the dark one; borders and greys are warmer to match. Data colours (ion series, linker stubs, mobiligram classes) are unchanged.

## [v1.0.0] - 2026-11-05

### Added
- `sage-gui`: xiVIEW on this computer. **Open in xiVIEW** (bottom bar, Progress tab, Annotated spectra tab) and `sage-gui --xiview <results folder>` show a crosslink search's results in [xiVIEW](https://github.com/Rappsilber-Laboratory/xiview) in the web browser, with nothing uploaded and no database: sage-gui serves the xiVIEW web app (the `xiview` folder next to sage-gui.exe) on 127.0.0.1 and answers xiVIEW's data API (the PRIDE crosslinking API's `get_xiview_*` endpoints) from the results folder. Crosslinks within XNova's crosslink FDR (1%, 5% or 10%; xiVIEW's own decoy FDR is not used); proteins by gene name. Multivalent crosslinks: each link a crosslink, drawn dash-dotted in the network and circle views, with link metadata (`Multivalent`, `Multivalent species`; colour by species), and the whole species in the spectrum viewer (every peptide and link; fragments named by the peptides they carry, `b14+2P`). Annotated spectra for xiVIEW's spectrum viewer (xiSPEC) from Annotator's engine and XNova's MS-cleavable stub ions, converted to xiSPEC's format; xiSPEC's settings re-annotate locally. Spectra read as Sage read them (timsTOF runs kept open: a spectrum opens in a fraction of a second); a spectrum that cannot be fetched (sage-gui closed) or annotated says so. xiVIEW, xiNET and xiSPEC are the work of the Rappsilber Laboratory: README (Citation, Acknowledgments) and CITATION.cff cite them (Combe et al. 2024, Kolbowski et al. 2018, Combe et al. 2015), the repositories (xiview, xiview-server, crosslinking-api and mzidentml-reader with the PRIDE team at EMBL-EBI, xiAnnotator) and PRIDE (Perez-Riverol et al. 2025). `xiview/build_xiview.py` builds xiVIEW (GPL-3.0) from source at a pinned commit with the changes in `xiview/source_fixes.py` (multivalent display; the spectrum settings' request id; loop-link spectra, which did not open). See CROSSLINKING.md.

## [v0.23.0] - 2026-11-04

### Added
- Two-database crosslink searches, for complex crosslink searches (`database.crosslink_databases` with `database_1` and `database_2`, replacing `fasta`; `sage-gui`: Files tab → Two-database crosslink search, which greys out the FASTA field). Linear peptides are searched in both files as one database; crosslinks only between a Database 1 and a Database 2 protein (cpu, reflect, gpu and MS-cleavable searches), so pairs within one database are never scored or counted in the FDR. Loop-links are not searched; a multivalent species needs at least one link between the databases. A peptide of proteins in both files counts as either; decoys follow their target. `crosslinks.sage.tsv` gets `database_a` / `database_b` columns (`1`, `2`, `1+2`). The viewer, exports and labelled-protein list read both files. See CROSSLINKING.md.
- Uniformly isotope-labelled proteins (`database.labelled_proteins`; `sage-gui`: Database & enzyme tab → Isotope-labelled proteins: the chosen proteins, and a searchable list of the FASTA's proteins, closed at first): chosen proteins, expressed in ¹⁵N, ¹³C or ¹³C¹⁵N media, are searched labelled in linear and crosslink searches. Every residue carries its carbon and/or nitrogen atoms' mass shift, added after the fixed and variable modifications, so labels do not count towards `max_variable_mods` and a residue keeps its modifications (a modification's own atoms stay light; deamidation and pyro-Glu from Q lose a ¹⁵N). `include_unlabelled` (default on) also searches them unlabelled. Peptides shared with other proteins are searched both ways, each credited to its proteins. A labelled residue still crosslinks, and crosslinks between labelled and unlabelled proteins are found. `results.sage.tsv` gets an `isotope_label` column, `crosslinks.sage.tsv` `isotope_label_a` / `isotope_label_b`. Combines with SILAC.

## [v0.22.0] - 2026-11-04

### Added
- SILAC, duplex or triplex, in linear and crosslink searches (`database.silac`: labelled channels with a label mass per residue; `sage-gui`: Scoring & output tab → Quantification → SILAC, with Lys4/Lys6/Lys8/Arg6/Arg10 presets). Every peptide is searched light and in each channel with all its labelled residues labelled (no mixed states; 2–3× the search). Labels are modifications (`UNIMOD:259` Lys8, `UNIMOD:267` Arg10, `UNIMOD:188` Lys6/Arg6, `UNIMOD:481` Lys4), so fragments, exports and the viewer carry them; a label on a modified residue is one combined modification. Crosslinks: a labelled lysine still links, and a crosslink (or multivalent species) joins peptides of one channel unless `mixed_crosslinks` is set, in every backend. Quantification: each identified peptide and crosslinked species is traced in MS1 in all channels at once and integrated over one shared peak (identified in one channel, quantified in all): `silac.sage.tsv` (intensities and ratios to light per run), `silac_proteins.sage.tsv` (median ratio of unique peptides) and `crosslinks.silac.tsv`; `results.sage.tsv` and `crosslinks.sage.tsv` get a `silac_channel` column. Tested on synthetic data and on an unlabelled run as a negative control; not yet on a real SILAC sample. See SILAC.md.

## [v0.21.0] - 2026-11-04

### Added
- `sage-gui`: in the Annotated spectra peptide map, each crosslinked peptide's label names its protein and where it is linked: `peptide 1 · RPO21` (the gene, else the UniProt entry name), the protein's name, and the link residues' positions in the protein (`K1246`; `T3, K12` for a peptide with two links; both residues of a loop-link). Read from the search's FASTA (UniProt headers: name up to `OS=`, gene `GN=`). A peptide in more than one protein shows `+ n`; hover the label for every protein, the residues the peptide spans and its links there. Decoys show their target's positions. Multivalent species' peptides that are not in the protein columns are looked up in the FASTA.

### Changed
- `sage-gui`: a peptide map wider than the window (long peptides, protein labels) scrolls sideways instead of being cut off.

## [v0.20.1] - 2026-11-04

### Changed
- `sage-gui`: the Annotated spectra tab opens the timsTOF runs of the shown matches in the background when a results folder is loaded (two at a time, the best match's run first; about a second each, and 30 MB each while open), so the first match picked from a run no longer waits for its run to open. The tab shows "opening runs 5 of 21" meanwhile; a run picked before its turn is opened right away.

### Fixed
- `sage-gui`: in the Annotated spectra tab, some matches stayed on "Reading the spectrum…" (in v0.20.0, e.g. multivalent species of another timsTOF run than the first one shown). Rows in view are read ahead only from runs already open, and a match whose row had been in view was then never asked for when picked, so its run was not opened. A picked match is now always read first, opening its run (about a second the first time). Annotator's ontologies also load in the background when a results folder is opened, instead of on the first match shown.

## [v0.20.0] - 2026-11-04

### Added
- `sage-gui`: the GitHub mark with the program's version (e.g. v0.20.0) next to the light/dark switch, a link to the project on GitHub (https://github.com/xLinkKnight/XNova); it takes the theme's text colour.
- `sage-gui`: the Annotated spectra map of multivalent crosslinks shows every link: each peptide as a row with its link residues shaded, a bridge per link labelled `XL1`, `XL2`, … as in the ProForma (linked peptides stacked next to each other where possible; a link skipping a row runs along a lane). MS-cleavable linkers (DSSO, DSBU, cliXlink): the stub ions of the cleaved species as the search scores them: each peptide's peptide + stubs peaks (doublets; `P+A+S` triplets with two links), fragment ions with one stub per link residue held (`y17+A+S²+`, hooks in each stub's colour), and the parts held together when only one linker broke (`{2,3}+A`), as triangles on that linker's bridge. Also in exported figures.

### Changed
- `sage-gui`: the Annotated spectra tab no longer waits for whole runs. It used to read every spectrum of every searched file, one file after another, before showing any (about 7.5 s per timsTOF run, minutes for a 21-run search). Spectra are now read in the background as needed, the picked match first: timsTOF spectra one by one by their id (0.4 ms each, after about a second to open a run; identical peaks to the whole-run read), mzML / MGF files whole once each. Results load in the background as well.
- `sage-gui`: the mobiligrams of a finished search are written in the background (the report shows at once, the files are listed when ready), several at a time, with the system fonts loaded once instead of for every PDF.

## [v0.19.0] - 2026-11-03

### Added
- Crosslinking: multivalent crosslinks (`"multivalent": 2`–`4`, non-cleavable and MS-cleavable linkers): species held together by two up to that many linkers, with several links between two peptides (`a2b`, `a2a`), chains (`a1b1c`, `a1a1b`) and branches (`a1b,b1c,b1d`) of up to five peptides. Non-cleavable: each peptide is scored with the groups hanging off its residues (fragments tied through a group are not counted) and needs its own linker-carrying ions. MS-cleavable (DSSO, DSBU, cliXlink): every linker breaks, each peptide keeps a stub per link residue and needs its peptide + stubs peaks (doublets, triplets); the arrangement is told by parts freed when a single linker breaks (`b1c` + stub), reported as `topology_peaks`; multivalent species have their own FDR group (each species with a decoy peptide counts as 1 / (2^n − 1) false targets, n = distinct peptides; (TD + DD) / 3 for pairs). `crosslinks.sage.tsv`: `link_type` `multivalent` and new `topology`, `species` and `topology_peaks` columns. The Annotator CSV and the viewer include them (ProForma with `#XL1`, `#XL2`, …); xiVIEW, ProXL, mzIdentML and crosslink LFQ leave them out. `sage-gui`: "search multivalent crosslinks" with the number of linkers, and a warning that the search space is large and meant for small protein sets.
- `sage-gui`: multivalent crosslinks in the mobiligram, in green (#6FB120).
- `sage-gui`: a finished search on timsTOF (Bruker `.d`) data writes mobiligrams into a `Mobiligrams` folder inside the results folder, as SVG and PDF (all precursors, white background, titled): one per MS file, named after it with `_MG` (`Bruker.d` → `Bruker_MG.svg`), and, when two or more MS files were searched, `Combined_Mobiligram` with all of them together (a single MS file gets only its `_MG` figure). They are listed with the outputs in the Progress tab, and the viewer's Save… suggests the same names. MS files without ion mobility get none.

### Changed
- `sage-gui`: number fields are typed in, or stepped with stacked + / − buttons to their right; dragging no longer changes them (the pointer shows a text cursor). Values keep their decimals when stepped (15.9949 + 1 = 16.9949) and show without trailing zeros.
- `sage-gui`: titles (tabs, section headings, column headers, the viewer heading and match title) are bold (Segoe UI Bold on Windows).
- `sage-gui`: in the Annotated spectra tab the border between the match list and the spectrum can be dragged to give either side more room (double-click resets it); the list keeps at least 220 px and the spectrum 420 px. Matches stay on one line, long ones ending in "…", shown whole on hover.
- GPU support is built into `sage` by default (the `gpu` feature of `sage-cli` is a default feature): a plain `cargo build --release -p sage-cli` includes it, and test or other builds no longer replace `sage.exe` with one without it. `--no-default-features` builds without it. Searches still run on the CPU unless the crosslink backend is `gpu` or `auto`.

## [v0.18.0] - 2026-11-03

### Added
- Peptide- and protein-level reports from every linear search: `peptides.sage.tsv` (one row per target peptide at 1% peptide FDR: proteins and groups, charges, PSM count per file, best spectrum/peptide/protein/group q-values and scores, summed MS2 intensity and, with LFQ, MS1 intensity per file) and `proteins.sage.tsv` (one row per target protein group with a unique peptide in `peptides.sage.tsv`: its group q-value, unique and shared peptides, PSM count per file and, with LFQ, the summed intensity of its unique peptides per file), next to `results.sage.tsv`. Protein groups are listed with their q-value rather than cut at 1%: Sage's picked group FDR cannot go below 1 / (number of protein groups), about 0.08 for a 13-protein complex, so filter on `protein_group_q` for proteome-wide databases.
- `sage-gui`: mobiligram of timsTOF (Bruker `.d`) runs ("Mobiligram…" in the Annotated spectra tab): every searched precursor by m/z and ion mobility (1/K0), marker shape by charge state (1+ to 6+ and up), colour by identification at 1% FDR (crosslinks between proteins red #FF523B, within a protein orange #FF9D35, loop-links pink; linear peptides blue at 50% transparency; unidentified grey), with a legend of colours (with counts) and charge shapes. Interactive in the viewer; exported as SVG or PDF, white or transparent background.
- `sage-gui`: PDF (vector, fonts embedded) as an export format for annotated spectra too.
- `crosslinks.sage.tsv`: `ion_mobility` column (precursor 1/K0, timsTOF data; 0 otherwise), after `rt`.
- Crosslinking: loop-links of MS-cleavable linkers (DSSO, DSBU, cliXlink). The opened ring shows as fragment ions that carry the stub of one linked residue (ring ions); peptides whose mass plus the linker matches the precursor are scored with these ions, the ions spanning both residues (both stubs) and the plain ones outside, and need `min_linked_peaks` matched ring ions. On the DSSO Pol II run: 154 loop-link CSMs at 1% FDR (1 decoy), with 12.4 ring ions on average against 4.2 for decoys; spectra of a PRP40 loop-link that had been the best-scoring decoy crosslinks are now explained, and intra-protein crosslinks at 1% FDR rose from 74 to 148. `sage-gui` marks the ring ions as stub hooks in the peptide map and labels them (`b4+A`).
- `sage-gui`: the mobiligram legend always lists every class, with n = 0 when none was found.

### Changed
- Crosslinking: the linear peptide search (`linear_search`) is on by default, so crosslink searches also give the usual bottom-up results (`results.sage.tsv`, `peptides.sage.tsv`, `proteins.sage.tsv`). Set `"linear_search": false` (or untick it in `sage-gui`) to skip it.
- `sage-gui`: the HTML report (`results.sage.report.html`) is on by default for new settings.

## [v0.17.0] - 2026-11-03

### Added
- `sage-gui`: built-in annotated spectrum viewer, the "Annotated spectra" tab, using [Annotator](https://github.com/snijderlab/annotator)'s engine (`mzcore` / `mzannotate`) with no separate program. Lists the linear and crosslink matches of a results folder (filters for kind, targets, spectrum q-value, text search); for the one picked, draws its spectrum with ion-coloured, labelled peaks (zoom, hover for m/z, error and every interpretation), the backbone coverage of each peptide, and a table of matched fragments. Crosslinks and loop-links are ProForma 2.0 crosslinked peptidoforms; MS-cleavable linkers show their stub ions. Spectra are read with Sage's own reader by Sage's spectrum ids (mzML, MGF, Bruker `.d`: the precursor's merged spectrum, as searched). "View spectra" buttons (bottom bar, Progress tab) and `sage-gui --view <results folder>` open it. Crosslinked pairs are drawn joined by a bridge between their linked residues (loop-links by a bracket); for MS-cleavable linkers, ions carrying a stub are found per peptide and shown in the stub's colour: peptide + stub doublets as triangles on the bridge pointing at their peptide, stub-carrying fragment ions as hooks with the N-/C-terminal directionality of the plain series, and `+A` / `+S` / `+T` in the peak labels. The header shows retention time, mass error and, for timsTOF data, the precursor ion mobility (1/K0). Publication figures: "Export figure" saves the annotated spectrum (current zoom), peptide map with bridge and stubs, legend and an optional title (with RT and ion mobility) as SVG (vector) or PNG / TIFF at 300, 600 or 1200 dpi, 7 in wide, on a white or transparent background.
- Files for the separate Annotator app: `"write_annotator": true` (or `--write-annotator`) writes `results.annotator.csv` (linear PSMs) and `crosslinks.annotator.csv` (crosslink-spectrum matches) at 1% FDR in Annotator's basic CSV format, with ProForma 2.0 crosslinks (`A[XLMOD:02126#XL1]..//B[#XL1]..`) and spectrum positions for mzML, MGF and Bruker `.d` (DDA-PASEF, from `analysis.tdf`). Off by default. See `CROSSLINKING.md`.
- `sage-core`: `CrosslinkSettings::proforma_linker` and `Modification::proforma_label`, the ProForma of a crosslinker and a modification (shared by the export and the viewer).
- Citation and acknowledgments for Annotator (Schulte et al., *Anal. Chem.* 2025, doi:10.1021/acs.analchem.5c02832) and its `mzcore` / `mzannotate` libraries in `README.md` and `CITATION.cff`.

### Changed
- The Windows release `sage.exe` is built with `--features gpu`, so the crosslink `gpu` backend works out of the box (DirectX 12).

### Fixed
- `write_pin`, `write_report` and `annotate_matches` in the configuration file were ignored: the command-line flags, absent, overrode them with `false`. A flag now only turns its output on. This also made the corresponding `sage-gui` checkboxes ineffective.

## [v0.16.0] - 2026-11-02

### Added
- Crosslinking: asymmetric MS-cleavable linkers. A cleavable linker can give its second arm its own stubs with `"cleavable": {..., "other": {"short": .., "long": .., "alt": [..]}}`; the doublet search then tries each peptide pair both ways round. New `clixlink` preset (cliXlink, 267.05653 Da; arm 1 54.01056 / 103.99320 / 85.98264, alkyne-tagged arm 163.06333 / 213.04596 / 195.03540).
- Crosslinking: `crosslinks_FDRfiltered.sage.tsv`, the accepted results only (target-target matches with `spectrum_q` <= 0.01, the CSM count in the log), next to the full `crosslinks.sage.tsv`.
- Crosslinking: `"linear_search": true` also runs a linear peptide search on the same spectra first and writes `results.sage.tsv`.
- Crosslinking: `min_linked_peaks` (default 2), the matched fragment ions that carry the linker required on each chain of a non-cleavable match, reported in the new `linked_a` / `linked_b` columns.
- Crosslinking: exports for viewers: `crosslinks_xiView.csv` (xiVIEW), `crosslinks_proXL.xml` (ProXL) and `crosslinks.mzid` (mzIdentML 1.3 with the crosslinking extension, for xiVIEW and PRIDE), with references to the spectrum files.
- Crosslinking: the `gpu` backend can be built on Windows (`--features gpu`, DirectX 12).
- `sage-gui`: precursor charge range (Database & enzyme tab); editable stub masses of cleavable linkers with their doublet spacing and mass balance, including a second arm for asymmetric linkers and the cliXlink preset; "also run a linear peptide search" and "min linked ions per chain" options.
- `sage-gui`: UniMod accession lookup on the Modifications tab (fills in name, mass and sites from unimod.org).
- `sage-gui`: Resources section (CPU threads, RAM limit, GPU name, VRAM and backend support).
- `sage-gui`: Progress tab while a search runs: status colour that pulses while running, step list, log with a draggable border, two-column report and an explanation of common failures; CPU, RAM, GPU and VRAM usage next to Run search.
- `sage-gui`: New folder button when choosing the results folder; new theme, window sized to fit the tabs, and an app icon.
- Crosslinking (XL-MS) search: enable with a `crosslink` config block; writes `crosslinks.sage.tsv`. Supports non-cleavable (DSS/BS3/DSG/BS2G, incl. loop-links) and MS-cleavable (DSSO/DSBU, doublet-based) linkers. See `CROSSLINKING.md`.
- Crosslinking: heterobifunctional chemistry with `site1` / `site2` (a link always joins a site1 group to a site2 group), and the zero-length reagents `edc` and `dmtmm` (amine to carboxyl, -18.010565 Da).
- Multiple enzymes (co-digestion): `"enzyme": {"enzymes": ["trypsin", "asp-n"]}` cleaves wherever any listed enzyme does. Named proteases: trypsin, trypsin/p, lys-c, lys-n, arg-c, asp-n, glu-c, chymotrypsin, chymotrypsin-high, proalanase; custom rules `{"cleave_at": "DE", "restrict": "P", "c_terminal": true}` can be mixed in.
- Crosslinking: quantification. `quant.tmt` adds reporter-ion columns to `crosslinks.sage.tsv` (MS2 or SPS-MS3); `quant.lfq` writes `crosslinks.lfq.tsv` with MS1 intensities per crosslinked peptide pair across runs (alignment on shared crosslinks, decoy-based peak q-values). Sage warns when a static modification (e.g. TMT on K) blocks crosslink-reactive residues.
- `sage-gui`: a desktop window for editing search settings (with hover help on every field), choosing FASTA/mzML/MGF/Bruker `.d`/Thermo `.raw` files (RAW converted with msconvert or ThermoRawFileParser) and running searches.

### Changed
- `sage-gui`: modification sites are always shown (the "show hidden sites" switch is gone).

### Fixed
- Crosslinking: non-cleavable searches reported false crosslinks when the wrong linker was searched. A loop-link was accepted on the unmodified ions outside its ring alone, so a correct peptide carrying any modification of about the linker's mass passed; a strong peptide paired with a barely matched partner passed as a crosslink. Each chain now needs matched linker-carrying ions (`min_linked_peaks`). On a DSSO-crosslinked Pol II run searched as DSS, CSMs at 1% FDR fell from 55 to 13 (4 with isotope error 0, against 155 for the correct DSSO search).
- Crosslinking: DSSO stub names were swapped in the documentation and the GUI: 103.99320 Da is the sulfenic acid, 85.98264 Da the thiol.
- Crosslinking: the BS2G preset used 114.03170 Da (the hydrolysed mono-link); the crosslink adds 96.02113 Da, like DSG.

## [v0.15.0]
### Added
- Support for named modifications using `{"mass": 15.9949, "name": "UniMod:35"}`
- Radical z ions for ETD/ECD: set `database.ion_kinds` to `["c", "z_radical"]`. The existing `"z"` option retains the non-radical ion type.
- IDPicker-based protein grouping with picked group FDR control (`protein_grouping` setting, enabled by default). Proteins are grouped using a bipartite graph greedy set cover approach, and protein group-level q-values are reported via target-decoy competition. New output columns: `protein_groups`, `num_protein_groups`, `protein_group_q`.
- `protein_grouping_peptide_fdr` parameter to control the peptide FDR threshold used for confident peptides during protein grouping (default: 0.01)
- Initial support for LFQ on data with ion mobility.
- Speedup on the generation of databases when large number of peptides are redundant.
- Database splitting and prefiltering to reduce memory usage (`database.prefilter`, `database.prefilter_chunk_size`, and `database.prefilter_low_memory` settings)
- Per-modification occurrence limits using `{"mass": <mass>, "max_count": <limit>}` entries in `database.variable_mods`; existing bare-mass entries remain supported.
- `database.max_combinations` to cap the number of peptide variants (including the unmodified form) generated from variable modifications, preferring variants with fewer modifications.
- Initial support for searching diaPASEF data
- `override_precursor_charge` setting that forces multiple charge states to be searched
- Cross-cloud storage support: Replaced AWS SDK with the `object_store` crate. Sage now natively supports reading/writing from Amazon S3, Google Cloud Storage, and Azure Blob Storage using `s3://`, `gs://`, and `az://` URL schemes.
- HTML QC report generation (`--write-report`)
- `lfq_settings.peptide_q_value` parameter for controlling which peptides are quantified
- Stack size configuration for Rayon threads
- Allow zero or multiple amino-acids as cleavage restrictions
- CITATION.cff file

### Fixed
- Use neutral NH3 mass in c, x, and non-radical z fragment calculations.
- Handle negative mass errors for .pin files
- Extract precursor m/z from 'isolation window target m/z' if missing
- Selected ion m/z of 0.0 was overwriting precursor.mz
- C/N-term mixup in modification handling
- Bruker `.tdf` filename handling (use parent directory name)
- Performance optimizations on prefiltering
- Picked protein FDR now correctly uses only proteotypic peptides for competition
- Fixed bug in MS1 picked-precursor FDR where target and decoy q-values were not distinguished when assigning them to peaks
- Fixed bug in candidate score ordering that could retain lower-scoring peptide matches during prefiltering
- Track charges on deisotoped ions to correctly report fragment charges and m/z in matched fragment annotations

### Breaking Changes
- Variable modifications must be specified as lists (e.g. `[15.9949]`), rather than single values (e.g. `15.9949`)
- `precursor_ppm` field reports the non-absoluted average mass error, rather than the absoluted average mass error.
- Don't deisotope reporter ion regions if MS2-based TMT/iTRAQ is used
- Removed `fragment_min_mz` and `fragment_max_mz` parameters. These were decreasing the accuracy of preliminary scoring estimation when attempting to annotate multiply-charged, high-m/z ions.
- `sage-cloudpath` no longer exposes the `CloudPath` type. All paths are represented as URLs (`url::Url`). Local paths are converted to `file://` URLs internally.

## [v0.14.7]
### Added
- Added columns missing from parquet output: `semi_enzymatic` and `missed_cleavages`
### Changed
- Fixed ion mobility parsing from some mzMLs
- MGF paths were being lowercased prior to parsing

## [v0.14.6]
### Added
- Support for MGF files
- Support for writing ion mobility measurements to output files: `ion_mobility`, `predicted_mobility`, `delta_mobility` added to primary tsv and parquet reports. Ion mobility is predicted in a similar manner to RT, using a linear model trained on the data from the search.

## [v0.14.5]
### Added
- Support for semi-enzymatic digests (`database.enzyme.semi_enzymatic` parameter)
- Ability to directly export matched fragment ions (e.g. for spectral library or rescoring) with the `--annotate-matches` CLI option. This is compatible with the `--parquet` CLI option as well. Annotations will be written to `matched_fragments.sage.tsv` or `matched_fragments.sage.parquet`
- Sage sends basic telemetry data (version of Sage, run time, OS, # of CPU cores, # of peptides in database, whether LFQ is used) to a remote server. No information about your actual data is sent - e.g. identifications, quantities, organism, or modifications are NOT tracked or reported.  This data will be used to help focus efforts on improving Sage and figuring which features are most used. Please take a look at `crates/sage-cli/src/telemetry.rs` to see exactly what is sent! You can disable sending telemetry data  by using the `--disable-telemetry-i-dont-want-to-improve-sage` CLI flag.
### Changed
- Modified visibility on some crate internals to support the [sagepy project](https://github.com/theGreatHerrLebert/sagepy)
- Added `psm_id` field to various output files to match the new `--annotate-matches` option.
### Removed
- Removed the `ms1_intensity` field from CSV output, since it is essentially useless


## [v0.14.4]
### Added
- **Unstable feature**: Preliminary support for reading Bruker .d folders (ddaPASEF; no MS1/LFQ support yet)
### Changed
- Retention times are converted to minutes
### Fixed
- Fixed bug where charge state 1 would never be searched

## [v0.14.3]
### Fixed
- Hotfix for bug in parquet LFQ writer

## [v0.14.2]
### Added
- `quant.lfq_settings.combine_charge_state` boolean option. By default this is set to `true`, and LFQ is performed on the peptide-level, where all charge states are treated as the same precursor. Setting this to `false` performs LFQ on the peptide-charge-level, where each charge state will be treated separately.
### Changed
- Percolator output format now contains the integer-valued charge state encoded in the `z=other` column, if the charge state is outside the range 2-6 (e.g. a value of 7 will appear in the `z=other` column, rather than it being one-hot encoded)
- LFQ uses the the charge state range from the `precursor_charge` configuration option for tracing MS1 peaks

## [v0.14.1]
### Added
- Added additional output showing search progress if `SAGE_LOG=trace` environment variable is set
- Added additional warnings about precursor tolerances
- Added configuration option `precursor_charge` to make it explicit what charge states are being searched in the case where the mzML does not contain charge state information, or where `wide_window` is turned on.
### Changed
- Added a warning message if variable modifications are specified as single values (e.g. `15.9949`) instead of lists of values (e.g. `[15.9949]`). By v0.15 this will become a hard error and will not parse, to simply some of the internal logic.

## [v0.14.0]
### Added
- Support for parquet file format output. Search results and reporter ion quantification will be written to one file (`results.sage.parquet`) and label-free quant will be written to another (`lfq.parquet`). Parquet files tend to be significantly smaller than TSV files, faster to parse, and are compatible with a variety of distributed SQL engines.
### Changed
- Implement heapselect algorithm for faster sorting of candidate matches (#80). This is a backwards-incompatible change with respect to output - small changes in PSM ranks will be present between v0.13.4 and v0.14.0

## [v0.13.4]
### Fixed
- Bug in mzML parser, where some older specification-compliant mzMLs would not parse. If your mzMLs previously parsed, then there will be no change in behavior. Added a test case

## [v0.13.3]
### Fixed
- Bug in `database.enzyme.restrict` parameter, where `null` values were being overriden with "P" (causing Trypsin/P to behave like Trypsin)

## [v0.13.2]
### Changed
- Subtle change to TMT integration tolerance, and selection of which ion to quantify (most intense). As a result, TMT integration should be more in agreement (if not 100% so) with ProteomeDiscover/FragPipe/etc
- Remove `delta_mass` (precursor ppm) LDA feature - instead, build a delta mass (or ppm) profile using KDE/posterior error calculation code, and use the P(decoy) as a feature for LDA.

## [v0.13.1]
### Changed
- Internal performance and stability improvements for RT prediction & LDA

## [v0.13.0]
### Added
- Better error reporting thanks to @Elendol
- Added support for multiple variable mods for the same amino acid
- Added support for N/C-terminal modifications specific to an individual amino acid

New syntax:
```json
"variable_mods": {
    "M": [15.9949],
    "^Q": -17.026549,
    "^E": -18.010565,
    "[": 42.010565
}
```

Either a single floating point number (-18.0) or a list of floating point numbers ([-18.0, -15.2]) can be supplied as modifications. Support for single values may eventually be phased out to simplify the parser.

### Changed
- Changed "_fdr" columns to "_q" (e.g. "spectrum_q") in "results.sage.tsv" file
- Changed internal data representation of `Peptide` struct to allow for sharing of sequences (using `Arc`) among modified peptides
- Fragment index creation should now be faster

## [0.12.0]
### Added
- Add `wide_window` option to configuration file. This option turns off `precursor_tol`, instead using the isolation window written in the mzML file.
### Changed
- Changed internal calculation of precursor tolerances when searching with `isotope_errors`. The new version should be more accurate. This change also enables a significant boost to search speed for open searches.

## [0.11.2]
### Added
- Add rank & charge features to LDA
### Changed
- One-hot encode charge state information for percolator `.pin` files
- Change PSMId -> SpecId for Mokapot compatibility with `.pin` files

## [0.11.1]
### Added
- Support for additional fragment ion types, via the "database.ion_kinds" configuration option. Valid values are "a", "b", "c", "x", "y", "z"
### Changed
- Sort protein names alphanumerically for each peptide entry. This should enhance stability across runs, and fixes a bug with picked-protein group FDR
- Fix another bug where picked-FDR approaches assume internal decoy generation

### Changed
- Modify order of operations during deisotoping. Deisotoped peaks can contribute intensity to only 1 parent peak now, rather than potentially multiple parent peaks

## [0.11.0]
### Added
- Support for percolator output files (`--write-pin` CLI flag)
- Support for modifying file batch size (`--batch-size N` CLI flag)
- Add `delta_best` feature, which reports the delta hyperscore from the best match to current ranked PSM
- Add Sage version to `results.json` files

### Changed
- Breaking changes to `quant` section of the configuration file format
- Rename `delta_hyperscore` to `delta_next`
- Altered internal scoring algorithm. Rather than consider all MS2 peaks within a m/z tolerance window to be matches to a theoretical spectrum, consider only the closest peak. This should increase the accuracy of # of matched peaks, and subsequent scores
- Overhaul of chimeric scoring, `report_psms` can now be used to search for multiple chimeric spectra
- Completely overhauled the LFQ algorithm: added match-between runs, peak scoring using normalized spectral angle relative to theoretical isotopic envelope, target decoy scoring of MS1 integration
- Fixed bug in picked-peptide FDR that could lead to liberal FDR
- Fixed bug in picked-protein FDR that could lead to conservative FDR
- Fixed bug where using variable protein terminal (e.g. protein N-terminal acetylation) modifications could cause some determinism. This also improves the accuracy of peptide => protein assignment. Unfortunately this fix has performance implications, causing creation of the fragment index to take up to ~2x as long.

### Removed
- Remove `no-parallel` CLI flag, and `parallel` configuration file entry

## [0.10.0]
### Added
- Retention times are now globally aligned across files
- RT prediction is then performed on all files at once (on aligned RTs), rather than one file at a time - previously, there were many instances where some files in a search could not have RTs predicted, decreasing the effectiveness of delta_rt as a feature for LDA.

### Changed
- Peptide sequences within a protein are now deduplicated - previously, repeated peptides would be called multiple times for the same protein (e.g. num_proteins > 1 even if the peptide was unique)

## [0.9.4]
### Changed
- Fix issues with RT prediction (and occasionally LDA) that arise from 0's being present on the diagonals of the covariance matrix (small amount of regularization added)

## [0.9.3]
### Added
- Allow users to set minimum number of matched b+y ions for reporting PSMs (`min_matched_peaks`)

### Changed
- Internal code for calculating factorials

## [0.9.2]
### Added
- Added option for TMT signal/noise quantification, if noise values are present in mzML

## [0.9.1]
### Changed
- FASTA file path, JSON configuration file can now be specified as "s3://" paths, allowing Sage to run completely disk-free

## [0.9.0]
### Added
- Support for non-specific digests, N-terminal enzymatic digestion

## [0.8.1]
### Added
- `quant.tmt_level` configuration option to enable MS2 (or MSn) isobaric quantification

## [0.8.0]
### Added
- Support for protein N-terminal ('['), C-terminal (']') as well as peptide C-terminal ('$') modifications
- Support for k-combinations of variable modifications. This can be specified with the `database.max_variable_mods` parameter

## [0.7.1] - 2022-11-04
### Changed
- Fix bug with in silico digest: Logic around overwriting decoys with target sequences was incorrect peptides shared between targets/decoys were being annotated as decoy peptides but assigned to non-decoy proteins. We now make sure that they are assigned to non-decoy proteins and also annotated as target sequences.

## [0.7.0] - 2022-11-03
### Added
- Add support for user-specified enzymes to JSON file.  `database.enzyme.sites` and `database.enzyme.restrict` are limited to valid amino acids
- Sage can now search MS2 spectra without annotated precursor charge states. Default behavior is to search with z=2, z=3, z=4, and then merge the PSMs for scoring

### Changed
- Configuration file schema changed. `peptide_min_len`, `peptide_max_len`, `missed_cleavages` are now specified under `database.enzyme` in the JSON file
- Internal behavior of Sage was changed to enable deterministic searching
- Docker file changed from Alpine to Debian


## [0.6.0] - 2022-11-01
### Added
- Changelog
- `rank` column added to output file
- `database.generate_decoys` parameter, which turns off internal decoy generation. This enables the use of FASTA databases for SearchGUI/PeptideShaker

### Changed
- Base ProForma v2 notation is used for peptide modifications, i.e. "\[+304.2071\]-PEPTIDEM\[+15.9949\]AAC\[+57.0214\]H"
- `scannr` column now contains the full nativeID/spectrum title from the mzML file, i.e. "controllerType=0 controllerNumber=1 scan=30069"
- `discriminant_score` column renamed to `sage_discriminant_score` for PeptideShaker recognition
- `database.decoy_prefix` JSON option changed to `database.decoy_tag`. This allows decoy tagging to occur anywhere within the accession: "sp|P01234_REVERSED|HUMAN"
- Output file renamed:  `results.pin` to `results.sage.tsv`
- Output file renamed: `quant.csv` to `quant.tsv`
- Rename `pin_paths` to `output_paths` in results.json file


## [0.5.1] - 2022-10-31
### Added
- Support for selenocysteine and pyrrolysine amino acids

## [0.5.0] - 2022-10-28
### Added
- Ability to directly read/write files from AWS S3

### Changed
- Processing files in parallel processes them in batches of `num_cpus / 2` to avoid memory issues
- Fixed bug where `protein_fdr` was erroneously assigned to `peptide_fdr` output field
- Additional parallelization for assignment of PEP, FDR, writing output files

## [0.4.0] - 2022-10-18
### Added
- Label free quantification can be enabled by turning on `quant.lfq` JSON parameter 
- Commmand line arguments can be used to override configuration file

## [0.3.1] - 2022-10-06
### Added
- Workflow contributions from [@wfondrie](https://github.com/wfondrie).

### Changed
- Don't parse empty MS2 spectra

## [0.3.0] - 2015-09-15
### Added
- Retention time prediction
- Ability to filter low-number b/y-ions for faster preliminary scoring (`database.min_ion_index` option)
- Ability to toggle retention time prediction (`predict_rt`)
