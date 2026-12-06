<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="assets/xnova-logo-wave-dark.gif">
    <img src="assets/xnova-logo-wave-light.gif" alt="XNova" width="300">
  </picture>
</p>

# XNova: Ultra-Fast Crosslinking Search Engine, Powered by Sage

[![Rust](https://github.com/lazear/sage/actions/workflows/rust.yml/badge.svg)](https://github.com/lazear/sage/actions/workflows/rust.yml)

XNova is a search engine for crosslinking mass spectrometry (XL-MS), built on [Sage](https://github.com/lazear/sage) by Michael Lazear. It keeps everything Sage does for ordinary (linear) peptides and adds crosslink searches for non-cleavable, MS-cleavable and zero-length reagents, from purified complexes to whole proteomes. It runs as the `sage` command-line program and as `sage-gui`, a desktop app for setting up searches, following them and exploring the results. From the linear and crosslink results it also builds [spectral libraries](#spectral-libraries-for-dia-dia-nn-spectronaut-peaks) for DIA searches in DIA-NN, Spectronaut and PEAKS.

How it compares: [true FDR against six crosslink search engines](#benchmark-true-fdr-against-six-crosslink-search-engines), on a synthetic library with a known answer.

Documentation: [CROSSLINKING.md](CROSSLINKING.md) (crosslink searches, backends, outputs and viewers), [SILAC.md](SILAC.md) (SILAC and isotope-labelled proteins), the [changelog](CHANGELOG.md), and [Sage's online documentation](https://sage-docs.vercel.app/docs) for the core search engine and its configuration file.

## Introduction

### Searching whole proteomes with a non-cleavable crosslinker

A non-cleavable crosslinker such as DSS, BS3, DSG or BS2G stays intact in the mass spectrometer. The MS2 spectrum of a crosslink therefore holds the fragments of two peptides at once, and nothing in it says which two. Three difficulties follow, and all of them grow with the size of the database:

* **The search space is quadratic.** A linear search compares each spectrum with the peptides of matching mass. A crosslink search must consider every *pair* of peptides whose masses, plus the linker, add up to the precursor mass, and every pair of reactive residues in them. A human proteome digested with trypsin and two missed cleavages gives millions of peptides, and so trillions of possible pairs. Doubling the database doubles a linear search but quadruples the pairs.
* **The linked fragment ions move.** Every fragment that contains the linked residue carries the whole partner peptide plus the linker, so its mass depends on a partner that is not yet known. These ions cannot be precomputed in a fragment index the way a linear peptide's ions are. Only the fragments that do not contain the link site look like those of an ordinary peptide.
* **Chance matches grow with the search space.** The more pairs are tried, the more random pairs score well. A well-matched peptide can carry a barely matched partner, and a peptide with an unrelated modification of about the linker's mass can pass as a loop-link. Inter-protein crosslinks, whose candidate space grows fastest, are affected most, so careful scoring and a separate FDR for each kind of link matter as much as speed.

MS-cleavable linkers (DSSO, DSBU) sidestep much of this: they break in the collision cell, and each peptide's mass shows up as a stub doublet. With a non-cleavable reagent, the pairing has to be solved by the search engine.

### How Sage and Rust make it fast

Sage is written in [Rust](https://www.rust-lang.org/), a compiled language that runs as native machine code, with no garbage collector or interpreter in the way. Rust's ownership rules let Sage search spectra on all CPU cores in parallel (with [rayon](https://github.com/rayon-rs/rayon)) without data races.

Sage's central data structure is a fragment-ion index: the theoretical fragments of every peptide, sorted by m/z in buckets, each bucket sorted by precursor mass. Every peak of a spectrum is looked up in the index by binary search, so a spectrum is compared with every candidate peptide at once, and the cost follows the number of peaks rather than the number of peptides. The same index makes very wide precursor windows (open searches over more than 500 Da) cheap. That is the property XNova builds on to search crosslinks: see [the Sage algorithm, adapted to crosslinks](#the-sage-algorithm-adapted-to-crosslinks).

## Major features

### The Sage algorithm, adapted to crosslinks

The non-cleavable search reuses Sage's index instead of enumerating peptide pairs:

1. **Seed search.** The fragments of each chain that do not contain the link site are ordinary, unshifted b/y ions. XNova searches the spectrum against Sage's fragment index with a very wide precursor window, so the partner plus linker behaves like a large unknown modification, and keeps the best-matching peptides as seeds (30 per spectrum by default).
2. **Partner lookup.** For a seed `A`, the precursor fixes the partner's mass: `m(B) = M − m(A) − linker`. Peptides are sorted by mass, so the partners are found by binary search.
3. **Crosslink scoring.** Each pair, and each pair of reactive residues, is scored with a crosslink fragment model (fragments that contain the link site carry the partner and the linker) as a joint hyperscore. Each chain needs its own matched ions (`min_chain_peaks`) and its own linker-carrying ions (`min_linked_peaks`), which rejects strong-peptide-plus-weak-partner matches and look-alike loop-links.
4. **FDR.** Target–decoy. Pairs are ranked by their weaker peptide's score (a pair is only as good as its weaker half), plus the partner's lead over the spectrum's other candidate partners where that accepts at least 10% more crosslinks (against whole proteomes, where most false pairs are a right peptide with a wrong partner), with each target-decoy pair counted as one false target pair. Computed separately for loop-links, intra-protein and inter-protein links and pairs of one peptide twice, and apart for precursors whose charge had to be guessed; per spectrum (`spectrum_q`) and per unique crosslink (`crosslink_q`, which ranks a crosslink by its best CSM and how many CSMs it has; a crosslink of one peptide twice needs two). Each run's precursor mass error is learned from a first pass, and matches outside it are left out. So are pairs whose retention time is more than 5 robust standard deviations from what a model learned from the confident pairs predicts for their residues.

**Precursors.** The instrument picks one precursor per MS2 scan while it acquires, and for heavy, highly charged crosslinked peptides that pick is often another isotope peak, another charge, or one of several ions isolated together. XNova's MS1 precursor finder (`precursors` `ms1`, the default) follows the isotope envelopes inside each isolation window of the MS1 scans, fits them to the averagine pattern to place the monoisotopic peak, and searches up to three of them besides the instrument's own; each spectrum keeps its best match, and the `precursor` column says which it explains. On two HEK293T BS3 runs it found 25% more true crosslink-spectrum matches at 1% FDR (entrapment-checked), for 2.7 times the crosslink search time. Lists from PepPre or Crux Bullseye can be searched instead (`precursors` `file`). Bruker `.d` files keep Bruker's precursor (the finder gave more spectra there, not more crosslinks), and a precursor without a charge is tried only at the charges its ion mobility allows. When a K and an S, T or Y explain a spectrum equally well, the K gets the link (`favor_lysine`, on by default). See [CROSSLINKING.md](CROSSLINKING.md#precursors).

A pair search thus costs one fragment-index search and a few binary searches per seed. Every crosslink search also runs Sage's linear search on the same spectra first (on by default), so one run gives the crosslinks and the usual peptide (`results.sage.tsv`, `peptides.sage.tsv`) and protein (`proteins.sage.tsv`) results. Several enzymes can be combined for co-digestion (e.g. trypsin + Asp-N).

### Thermo and Bruker data, with ion mobility

* **Thermo:** `.raw` files, mzML (also gzipped) and MGF files are read directly. Thermo `.raw` files need no converter or Thermo software: `sage.exe` reads each scan's centroid peaks with a built-in pure-Rust reader ([sage-plus-raw](https://github.com/pgarrett-scripps/sage-plus-raw)), with Thermo's monoisotopic precursor m/z and the native spectrum ids msconvert writes. In `sage-gui` they can instead be converted to mzML with ProteoWizard msconvert or ThermoRawFileParser first (Files > Programs), which TMT signal-to-noise needs. Isobaric reporter ions are read from MS2 or SPS-MS3 scans, optionally as signal-to-noise for Thermo files with noise data.
* **Bruker timsTOF:** `.d` folders are read directly, each precursor's spectrum merged over all its frames. The precursor's ion mobility (1/K0), from each frame's TimsCalibration model as Bruker's software reports it (`bruker_config.ion_mobility_scale: "linear"` for the straight line of XNova 1.2 and upstream Sage), is reported for every crosslink match (`ion_mobility`), used to trace crosslinks and SILAC channels in MS1 (`mobility_pct_tolerance`), and shown in the spectrum viewer and its figures.
* **Fast reading on many threads:** `sage.exe` uses [mimalloc](https://github.com/microsoft/mimalloc) as its memory allocator, which keeps reading timsTOF files fast all through a search (in Windows' own allocator, chosen with `--allocator system`, reading slows down as many threads decompress frames), and a crosslink search reads each file once for both its linear and its crosslink search. A DSSO search of 21 timsTOF runs takes 6 minutes where it took 43.
* **Mobiligrams:** for timsTOF runs, `sage-gui` draws every searched precursor by m/z and 1/K0, shaped by charge and coloured by identification (inter-protein, intra-protein, loop-link, multivalent, linear, unidentified). A search run from `sage-gui` writes them per run and combined, as SVG and PDF.

### CPU, reflect and GPU backends

Non-cleavable searches can run on three interchangeable backends, chosen with `"backend"`:

| backend | what it does | use it for |
|---|---|---|
| `cpu` (default) | seed search and partner lookup (above) | the validated default; the faster for whole proteomes |
| `reflect` | chain reflection on the CPU | a reference for the GPU algorithm, to check it |
| `gpu` | chain reflection, with the per-peptide scoring on a GPU | complexes and small databases, 10-40x faster than `cpu` |
| `auto` | `gpu` for databases up to 250,000 peptides if a real GPU is present, else `cpu` | convenience |

**Chain reflection** takes the partner out of the first step. For a crosslink `A–B`, every fragment of `A` that contains the link site is shifted by `M − m(A)`, which depends only on `A` and the precursor, not on `B`. Every peptide in the database can therefore be scored on its own, with its link-site ions shifted, which suits a GPU: the work per spectrum grows with the number of peptides, not the number of pairs. The best peptides (`chain_survivors`, 20,000 by default) are paired by mass, and the best pairs are rescored exactly on the CPU, with the same scoring and FDR as the `cpu` backend.

The GPU code uses [wgpu](https://wgpu.rs), so it runs on DirectX 12 (Windows), Vulkan (Linux) and Metal (macOS) with NVIDIA, AMD, Intel or Apple GPUs, with no CUDA dependency. The peptide ion table is uploaded once (about 1 GB for a human proteome with two missed cleavages) and split into chunks when it exceeds the device's limits. The GPU takes the spectra in batches of up to 2,048 spectrum-and-precursor-hypothesis queries, one round trip each, and copies back only each query's best peptides. On an RTX 3080 Ti the crosslink search step of a Cas9 library (36,563 spectra) took 0.25 s against 3,222 peptides and 0.92 s against 24,038 (`cpu`: 10.5 s and 9.1 s); a Pol II run against 147,104 peptides took 10.6 s (`cpu`: 3.9 s, with fewer candidates). Against a whole human proteome (7.3 million peptides) the `cpu` backend was 1.7x faster and let no false match through at 1% FDR in an entrapment test, where 5% of the GPU's 1% list was false. See [CROSSLINKING.md](CROSSLINKING.md#choosing-a-backend). The GPU kernel is tested against the CPU reference on every adapter of a machine, `sage --gpu-info` lists the adapters, and `sage-gui` shows the GPU, its memory and whether the GPU backend can use it. MS-cleavable searches always use the doublet search on the CPU, which is already cheap.

### Label-free and isobaric quantification

Sage's quantification works on crosslinks too, and the linear search quantifies peptides and proteins as usual:

* **Label-free (MS1):** `crosslinks.lfq.tsv` gives each crosslinked species (peptide pair or loop-linked peptide) its intensity in every run. Species are traced in MS1 at every charge state over their first three isotopes, using the isotope envelope of both peptides plus the linker (and ion mobility on timsTOF data). Runs are aligned on shared crosslinks, peaks are integrated as in Sage's linear LFQ, decoy traces give each MS1 peak a q-value, and species identified in one run are quantified in the others (match-between-runs).
* **Isobaric (TMT):** reporter ions are read from each crosslink match's MS2 spectrum, or from the SPS-MS3 scan that names it as precursor, and added to `crosslinks.sage.tsv`. Labelling usually follows crosslinking, so a linked lysine carries no label: set TMT on lysine as a variable modification, and XNova links only the unlabelled form (it warns when a static modification blocks the reactive residues).
* **SILAC:** see [Isotope-incorporation searches](#isotope-incorporation-searches).

### Peptide searches: quality control, FDR, modifications and localization

The linear search (on its own, or the first stage of every crosslink search) adds to Sage's:

* **Quality control on every search:** `digestion.tsv` (missed-cleavage, semi- and non-enzymatic rates at 1% FDR, decoy-corrected), a check of the MS1 signal for polymer contamination (PEG, PPG, polysiloxane), and optional diagnostic ions (glycan oxonium, acetyl-lysine and phosphotyrosine immonium ions) in `diagnostic_ions.tsv`. With entrapment proteins in the FASTA (`entrapment: {"tag": "ENTRAP_"}`), `entrapment.tsv` estimates how many false discoveries the reported FDR really lets through, for PSMs, peptides, proteins and crosslinks (Wen et al. 2025).
* **Picked FDR** at the peptide, protein and protein-group levels: each target competes with its own decoy, and only the winner of each pair is ranked.
* **Named modifications:** a modification may be limited to a position on the peptide (`not_c_term`, e.g. GlyGly or acetyl on a lysine that blocks trypsin) or to a PROSITE-style motif matched against the protein (`N-{P}-[ST]`), and may carry neutral losses that its fragments are also matched with (phospho on S/T: 97.977 Da). Keys may name the site (`first_residue:Q`, `protein_last:K`, `motif:[ST]-P`), next to Sage's symbols. A variable modification may be searched as a **mass offset** (`"search_mode": "mass_offset"`): tried on every candidate at search time instead of being indexed, for large or rare modifications such as a crosslinker's monolinks; or only at the sites of a **site library** (`"site_mode": "library"` with `database.site_library`), such as the `sites.tsv` of an earlier search. Initiator methionine clipping (`clip_n_term_met`) searches proteins whose initiator Met was removed.
* **Site localization** (`localization: {}`): each variable modification is moved over every residue that could carry it, and over decoy residues that cannot, and every arrangement is rescored. `results.sage.tsv` gets `localized_peptide` in ProForma 2.0 with localization scores (`S[UNIMOD:21#g1(0.90)]T[#g1(0.10)]`), a localization probability and a false-localization-rate q-value from the decoy residues; `sites.tsv` lists the sites on proteins with a site-level q-value.
* **Retention-time alignment** across runs is nonlinear by default (a robust affine fit, then a monotone warp), for LFQ, SILAC and crosslink quantification; **`lfq_long.tsv`** gives each peptide's intensity per run with whether that run identified it by MS2, its apex, bounds and FWHM, and a row-level extraction q-value. **Dimethyl labelling** (light, medium, heavy on K and N-termini) works like SILAC.
* **Memory:** `sage.exe --estimate` reports the database size and memory a search will need before running it, `max_memory_gb` (`--max-memory`) stops a search that would use more, and the database prefilter streams spectrum files when they do not fit in memory at once.

These are adapted from [Sage Plus](https://github.com/pgarrett-scripps/sage-plus) (MIT); see [CHANGELOG.md](CHANGELOG.md) for details.

### Spectral libraries for DIA (DIA-NN, Spectronaut, PEAKS)

A DDA search can feed the DIA analysis of the same samples. With `"spectral_library": {}` (in `sage-gui`: Scoring & output > Spectral libraries), XNova writes its confident results as spectral libraries for DIA-NN, Spectronaut and PEAKS, from linear and crosslink searches alike. They are built in `sage.exe` itself, without Python or a separate tool, following the method of [EasyPQP](https://github.com/grosenberger/easypqp), the library generator of OpenSWATH and FragPipe:

1. **Confident PSMs.** Target PSMs at 1% PSM, peptide and protein FDR, from proteotypic peptides (those of a single protein). A database of a few proteins, such as a purified complex, cannot reach 1% protein FDR; the library is then filtered at PSM and peptide level only.
2. **The best spectrum of each run.** For each precursor (modified peptide and charge), the best PSM of every run, with its matched fragment ions scaled to an intensity of 10,000.
3. **One scale across runs.** Retention times from XNova's alignment of the runs, on a 0-100 scale, or in iRT (`"irt": true`), calibrated with the Biognosys iRT kit peptides the search finds (at least 4 of the 11). From timsTOF `.d` runs, the precursor's ion mobility (1/K0, V·s/cm²), calibrated across runs onto the run with the most precursors.
4. **Consensus.** Each precursor's median retention time, ion mobility and fragment intensities over its runs, with its 20 most intense fragments; a precursor with fewer than 3 matched fragments is left out.

| File | Layout | Use it in |
|---|---|---|
| `library.tsv` | OpenSWATH: EasyPQP's columns with its DIA-NN fragment columns, modifications as `(UniMod:N)` | DIA-NN; PEAKS Studio (Library Viewer, as an OpenMS library); OpenSWATH |
| `library.spectronaut.xls` | Spectronaut's library export columns, modifications by Spectronaut's names (`[Oxidation (M)]`) | Spectronaut; DIA-NN and PEAKS Studio read it too |
| `xlibrary.tsv` | OpenSWATH: the crosslinks, with one decoy each | DIA-NN |
| `xlibrary.spectronaut.xls` | Spectronaut: the crosslinks | Spectronaut; PEAKS Studio |

* **Crosslink libraries.** A crosslink search adds the `xlibrary` files. No DIA tool knows crosslinks, so each crosslink at 1% FDR (pairs and loop-links) is written as one precursor, the way the Rappsilber Laboratory's [xiDIA-library](https://github.com/Rappsilber-Laboratory/xiDIA-library) writes crosslinks for Spectronaut: the two peptides in alphabetical order joined by `_`, the crosslinker on each linked residue (`FVK[DSSO]VR_MILTHVDLIEK[DSSO]FLR`), and the crosslink's own precursor and fragment m/z, which the DIA tool then searches by. The fragments are the ions the crosslink search matched: both peptides' backbone ions, those containing the link site with the partner peptide and the linker or, for MS-cleavable linkers, a stub. `FragmentPepId` says which peptide each comes from and `CLContainingFragment` whether it carries the linker. Multivalent species are not included. See [CROSSLINKING.md](CROSSLINKING.md#spectral-libraries-for-dia).
* **Decoys.** The linear libraries have none: DIA-NN, Spectronaut and PEAKS make their own. DIA-NN would make meaningless decoys for a crosslinked pair, and it uses a library's own decoys when there are some, so `xlibrary.tsv` has one decoy per crosslink, both peptides reversed. As in the search itself, no decoy peptide has the sequence of a target peptide (I and L alike), so that no true hit is taken for a decoy.
* **Options** (`spectral_library`, all optional): `formats` (`["openswath", "spectronaut"]`), `psm_fdr`, `peptide_fdr`, `protein_fdr` and `crosslink_fdr` (0.01 each), `proteotypic` (true), `consensus` (true; false takes the single best PSM of all runs), `min_fragments` (3), `max_fragments` (20), `irt` (false) and `crosslink_decoys` (true). For example, `"spectral_library": {"irt": true, "max_fragments": 12}`.

On four Orbitrap runs of a human/yeast/E. coli mixture, XNova builds a library of 62,312 precursors from 217,043 PSMs, with iRT calibrated from 10 kit peptides (r² 0.999). On two timsTOF runs of a DSSO-crosslinked Pol II complex, it builds 718 linear precursors, all with ion mobility, and 92 crosslink precursors (42 of them loop-links). The layouts follow the Spectronaut 20 and PEAKS Studio 12 manuals and DIA-NN's documentation; please report any problem importing them.

### Database vs. database searches

To study the interface between two complexes, or a bait against its candidate partners, give two FASTA files (`database_1`, `database_2`) instead of one. Crosslinks are searched only between a Database 1 protein and a Database 2 protein: pairs within one database are never scored, so the search is smaller and faster, and they do not dilute the FDR. Decoys come from the same database as their targets, so the target–decoy competition is restricted the same way. Linear peptides are searched in both files as one database, with LFQ, TMT, SILAC and labelled proteins as usual. It works with every backend and with MS-cleavable linkers; a multivalent species needs at least one link between the databases, and `database_a` / `database_b` columns say which database each peptide comes from.

### Isotope-incorporation searches

* **SILAC**, duplex or triplex (Lys4, Lys6, Lys8, Arg6, Arg10 or any mass), in linear and crosslink searches. Every peptide is searched light and in each labelled channel. A labelled lysine still links, and a crosslink joins peptides of one channel unless `mixed_crosslinks` is set (for lysates mixed before crosslinking). Each identified peptide and crosslinked species is traced in MS1 in all channels at once over one shared peak, giving intensities and ratios to light per run (`silac.sage.tsv`, `silac_proteins.sage.tsv`, `crosslinks.silac.tsv`).
* **Uniformly ¹⁵N-, ¹³C- or ¹³C¹⁵N-labelled proteins**, chosen from the FASTA, are searched labelled (and optionally unlabelled) next to the rest. Each residue carries the mass shift of its own carbon and nitrogen atoms, on top of its modifications. Labelled residues still crosslink, and crosslinks between labelled and unlabelled proteins are found (`isotope_label_a` / `isotope_label_b`). It combines with SILAC.

### Non-cleavable and MS-cleavable crosslinkers, with asymmetric handling

| kind | presets | how XNova searches them |
|---|---|---|
| non-cleavable | `dss`, `bs3`, `dsg`, `bs2g`, `phox`, `tbdspp`, or any mass | seed search and partner lookup, or chain reflection (CPU or GPU) |
| MS-cleavable | `dsso`, `dsbu`, `dsau`, `dspu`, `clixlink`, or custom stubs | stub-doublet search |
| zero-length / heterobifunctional | `edc`, `dmtmm`, `sda`, `tg2` (transglutaminase 2), or custom `site1` / `site2` | as non-cleavable, each link joining a `site1` group to a `site2` group |

* **MS-cleavable linkers** break in the collision cell and leave a stub on each peptide. The two stubs of a reagent differ by a fixed mass, so each peptide appears as a doublet. XNova finds peak pairs at the doublet spacing, which gives both peptide masses, and looks each one up directly in a narrow mass window: no pairwise enumeration, and a cost that grows roughly with the size of the database rather than its square, which makes proteome-scale searches practical. Loop-links of cleavable linkers are found through the ring ions of the opened linker.
* **Asymmetric cleavable linkers** have two different arms that leave different stubs, so one peptide carries one arm's short stub and its partner the other arm's long stub. cliXlink is built in, any other can be described with a second arm (`"other"`), and every pair is tried both ways round, keeping the better orientation.
* **Heterobifunctional and zero-length reagents** react with different groups at each end: EDC and DMTMM join an amine (K, protein N-terminus) to a carboxyl (D, E, protein C-terminus), at −18.0106 Da; the photo-crosslinker SDA an amine (or S, T, Y) to any residue, at 82.0419 Da; and the enzyme transglutaminase 2 (TG2) a lysine to a glutamine, an isopeptide bond that releases NH3 (−17.0265 Da). Every reported link joins a `site1` group to a `site2` group (never K–K or D–E), in every backend and for loop-links, and the exports name the donor and acceptor ends accordingly.
* **Diagnostic ions** of each crosslinker (Steigenberger et al. 2019): the lysine immonium ion carrying the linker or one of its stubs (M1 to M3 of DSS/BS3; DSSO's and DSBU's lysine immonium + stub ions) and, for non-cleavable linkers, ions of the pair (the lysine immonium of one peptide still linked to the whole other one). XNova looks for them in every match's spectrum, writes them to `diagnostic_ions` and draws them in violet in the annotated spectra; each can add a bonus to its match's FDR score but is never needed for a match. By default the two that help carry one (IM-NH3 of DSS/BS3, K+thiol-NH3 of DSSO), for about 1% more crosslinks at the same false share. The lists, with a description of each mass, are edited in sage-gui and saved with each crosslinker. See [CROSSLINKING.md](CROSSLINKING.md#diagnostic-ions).
* **Whole-organism proteomes** can be narrowed to the sample (`"linear_proteins": true`): the linear search runs on every file first, and the crosslink search then searches only the proteins with a peptide at 1% FDR in it, written to `LinearProteins.fasta` (each protein once). On four Pol II runs against the 13 Pol II proteins plus 117 contaminant proteins, it kept 36 proteins and cut the crosslink search from 7 min 10 s to 2 min 25 s, finding 303 of the 308 crosslinks of the whole search (the other 5 were links to contaminants) and 18 more.

### Multivalent crosslinks

With `"multivalent": 2` to `4`, XNova also searches species held together by more than one linker: several links between two peptides (`a2b`, `a2a`), chains of three or more peptides (`a1b1c`, `a1b1c1d`) and branches (`a1b,b1c,b1d`), up to five peptides. Each peptide's fragments are modelled with the groups hanging off its link residues. For MS-cleavable linkers every linker breaks, leaving one stub per link residue (doublets and triplets), and the parts freed when only one linker breaks show which peptides were linked to which (`topology_peaks`). Multivalent species have their own FDR group, with a decoy model for any number of peptides. The search space grows steeply, so this is meant for a complex of a few dozen proteins rather than a proteome.

### Annotated spectra

`sage-gui` has the engine of [Annotator](https://github.com/snijderlab/annotator) built in. For any linear or crosslink match it draws the spectrum with each peak coloured and labelled by ion series; a peptide map with the two peptides joined by a bridge at their linked residues (loop-links as a bracket, multivalent species as one row per peptide), naming each peptide's protein and link positions; and, for MS-cleavable linkers, every stub ion in its stub's colour. Spectra are read exactly as searched (mzML, MGF and timsTOF `.d`, with the precursor's 1/K0) and open in a fraction of a second. The list of matches is filtered by kind (linear peptides, crosslinks, loop-links and multivalent species, in any combination), by q-value and by peptide, protein or scan, and the Up and Down arrow keys step through it. The spectrum and the map are linked: hover over or click a peak and the residues its ions hold are framed in the map (both peptides for an ion that holds the intact linker), or a hook or stub triangle in the map and all its peaks are picked out in the spectrum. **Export figure** saves publication figures as SVG or PDF (vector), or PNG and TIFF at 300 to 1200 dpi. Matches can also be written for the separate Annotator app (`write_annotator`), with ProForma 2.0 crosslinks.

### Crosslink plots (Circos), drawn on your computer

Every crosslink search ends with a circular plot of its crosslinks in the style of [Circos](https://circos.ca) (Martin Krzywinski), drawn by `sage-gui` itself: no Circos, Perl, web service or internet connection is needed. Each protein is an arc of the circle, scaled to its length, with residue ticks. Each crosslink at 1% FDR is a curve between its two linked residues, coloured by kind (between proteins, within a protein, loop-link, multivalent) and wider the more CSMs it has; a residue linked to itself (two copies of a protein) is a small loop, and a peptide found in several proteins is drawn once, dashed, where the search's other evidence points. Tracks inside the ring show the crosslinked sites, the linear search's sequence coverage, the linker's reactive residues and your own annotations (domains or subunits, from a table of protein, start, end, label and colour).

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="assets/circos-polii-dsso-dark.svg">
    <img src="assets/circos-polii-dsso.svg" alt="Circular crosslink plot of RNA polymerase II and PRP40: each protein is an arc of the circle, and each crosslink a curve between its two residues, coloured by kind" width="720">
  </picture>
  <br>
  <em>RNA polymerase II with PRP40, crosslinked with DSSO (21 timsTOF runs): 416 crosslinks from 2,162 CSMs at 1% FDR, drawn by <code>sage-gui</code> after the search.</em>
</p>

* **After each search:** `crosslinks_circos.svg`, `.pdf` and `.png` (300 dpi) in the `circos` folder of the results, with the style used (`circos_style.json`), a protein-by-protein table for Circos' [table viewer](https://mk.bcgsc.ca/tableviewer/) (`crosslink_table.txt`) and, in `circos_input`, the plot as input files for Circos itself (karyotype, links, tracks and a `circos.conf` in the same colours).
* **Every choice is yours:** **Crosslink plot...** on the Annotated spectra tab opens the plot with a live preview. Set the q-value and CSM thresholds and the kinds of crosslink drawn; which proteins appear, their order, labels and colours (Tableau 20, colour-blind-safe Okabe-Ito, grey, or your own); ring size, gaps, start angle, tick spacing and label placement; each track; link colours (by kind, protein, score, q-value or CSMs, or one colour), width, opacity and curvature; canvas size, background, title and legend; and the text: any font installed on your computer, with its own size, bold and italic for the title, protein labels, tick numbers, legend and annotation labels. Export as SVG, PDF, PNG or TIFF (72 to 1200 dpi).
* **Highlights:** pick out crosslinks in colours of their own, drawn wider and on top: one crosslink (found by protein or residue), all of a protein's, those between two proteins, a kind (e.g. multivalent), or those in a stretch of a protein, optionally with the rest dimmed to grey. Each has its row in the legend, which goes in the corner you choose; the circle moves away from it, so labels and legend never overlap.
* **Templates:** save a plot's style under a name and apply it to any other results to give their plot the same look, to match your other figures, reports and papers. A template holds all of the above. Tick **with these proteins** to also keep the proteins' order, labels and colours (matched by accession), for the same complex across experiments. Mark one as the **default** and new plots start from it: the window, the plot written after each search, and `sage-gui --circos`. Templates are kept on your computer with the saved crosslinkers; **Save style...** writes a style to a JSON file to share.
* **Command line:** `sage-gui --circos <results folder> [style.json | template name]` writes the plots without opening a window.

See [CROSSLINKING.md](CROSSLINKING.md#crosslink-plots-circos) for the details.

### Protein interaction networks, with what is known about each protein

**Protein network...** on the Annotated spectra tab draws a crosslink search's proteins as an interaction network: a node per protein, sized by its crosslinks, and an edge per pair of proteins crosslinked to each other, wider the more crosslinks join them. Crosslinks within a protein are loops on its node.

* **What is known about each protein:** **Look up in UniProt and STRING** fetches, by accession, each protein's name, gene, organism, function, subcellular location, GO terms, complexes ([Complex Portal](https://www.ebi.ac.uk/complexportal)), pathways ([Reactome](https://reactome.org)) and keywords from [UniProt](https://www.uniprot.org), and the known and predicted interactions between the proteins from [STRING](https://string-db.org), with the evidence for each. Only the accessions are sent. The answers are kept in the results folder (`network/protein_info.json`), so the network can be drawn again offline. Hover over a protein in the preview to read them.
* **Nodes coloured by group:** complex, pathway, GO biological process, molecular function or cellular component, subcellular location, UniProt keyword, the network's own modules (Louvain, with their modularity), or your own groups from a table. Each protein joins the group shared by the most proteins, then the next. Leave out a group that is too general, prefer the term a group is named by, rename and recolour groups, and show their names next to them.
* **Edges coloured by what is known:** known to STRING (by experiments, curated databases, either, or the combined score, at the score you choose) or new; within a complex or pathway both proteins share; within a group; or one colour. Edge width follows the crosslinks or CSMs, and each edge can carry its number of crosslinks.
* **Layout:** force-directed, clusters by group, or a circle; another layout at a click; drag any protein in the preview to move it. Labels by gene, entry name or accession (or your own), beside, below or on the node; node sizes, colours, legend (right, left or below, with the numbers), title, fonts and text styles as in the crosslink plot.
* **Exports:** SVG, PDF, PNG or TIFF; Cytoscape (`.cyjs`, with the layout and every annotation as attributes); GraphML (Cytoscape, Gephi, yEd, igraph, NetworkX); and tables of the proteins and of the crosslinked pairs (with their residue pairs and STRING scores). **All to results folder** writes them all to `network`, and `sage-gui --network <results folder> [style.json] [--look-up]` writes them without a window.

See [CROSSLINKING.md](CROSSLINKING.md#protein-networks) for the details.

### FDR figures, as crosslink papers show them

After every crosslink search, `sage-gui` draws the target-decoy FDR into the results' `fdr` folder (SVG, PDF and PNG, with the numbers as TSV): in each FDR group, the scores of the targets, target-decoy and decoy-decoy matches and where 1% falls; the unique crosslinks accepted as the FDR goes from 0 to 10%, by kind; and, with entrapment proteins, the false share they estimate against the reported FDR. **FDR figures** on the Annotated spectra tab draws them for opened results, and `sage-gui --fdr <results folder>` without a window. The end of the log adds a table of what each crosslink output holds, by kind, so the files can be compared. See [CROSSLINKING.md](CROSSLINKING.md#fdr-figures) for the details.

### Raw-data viewer: timsTOF and Thermo runs, and every match in its raw data

**Raw data viewer…** at the top of `sage-gui` opens XNova's raw-data viewer in your web browser, served by `sage-gui` on this computer (nothing is uploaded). Its layout follows GNPS2's [Bruker timsTOF Viewer](https://apps.gnps2.org/bruker_tims_viewer), in XNova's colours. Open a timsTOF run (`.d`) with the Windows folder picker, or a Thermo run (`.raw`) with the file picker, and browse it: its acquisition details and TIC; heat maps of RT × m/z, RT × 1/K0 or m/z × 1/K0 (Thermo: RT × m/z) binned from the raw ion events (all 634 million MS1 events of a 1 h timsTOF run in about 3 s; a 140-min Thermo run's MS1 scans in under 0.4 s), with zoom, colour maps and contrast; DIA isolation windows (dia-PASEF and Thermo DIA) in light blue, which a checkbox shows or hides; its spectra, stepped with the arrow keys; and the XIC, RT × 1/K0 map and mobilogram of any ion you click. Open a results folder (**Open in raw data viewer**, or **Show in raw data** for the match picked on the Annotated spectra tab) and its identifications are drawn on the maps; each match shows its precursor in its MS1 frame with the isolation window and isotope envelope, the XIC of its isotopes, its mobilogram with the fitted ion mobility peak, its annotated MS2 and the other spectra of the same peptides. The **Results table** shows every column of every result table, with a filter under each column, sorting, presets (such as XNova's 1% report), distributions and export.

### xiVIEW on your computer, and exports for ProXL, xiVIEW and PRIDE

* **xiVIEW on this computer:** **Open in xiVIEW** in `sage-gui` (or `sage-gui --xiview <results folder>`) shows a search's crosslinks in the Rappsilber Laboratory's [xiVIEW](https://github.com/Rappsilber-Laboratory/xiview) in your web browser, with nothing uploaded and no database or Python to install. `sage-gui` serves xiVIEW locally and answers its data requests from the results folder, in the form of the PRIDE crosslinking API. All of xiVIEW works (network, matrix, circular and 3D structure views, filters, and annotated spectra in xiSPEC) at XNova's FDR of 1%, 5% or 10%, with the matches the reports accept there (target-target, both q-values; no decoys). Multivalent species are drawn dash-dotted and can be coloured by species, and timsTOF spectra are shown too.
* **ProXL:** `crosslinks_proXL.xml`, valid against the ProXL XML schema, with XNova's crosslink q-value, PSM q-value, hyperscore and delta-next score as filterable annotations (by default both q-values at 1%), the linker (mass, stubs, reactive ends), modifications, protein sequences, and scan numbers as ProXL's reader counts them. Upload it to [ProXL](https://proxl-ms.org/) with the FASTA and the mzML files.
* **CSM report:** `crosslinks_CSMs.csv`, the crosslink-spectrum matches accepted at 5% FDR as a table to read, like MS Annika's and xiSEARCH's: confidence (High: CSM and crosslink q-values both at 1%, Medium: at 5%), each crosslink in its proteins (`RPAB5_YEAST:K59-RPB2_YEAST:K813`), the spectrum (with the precursor's m/z, the calculated m/z and the m/z the file records; for timsTOF, its 1/K0, CCS and the start, end and FWHM of its ion mobility peak), and each peptide in columns of its own, `A`, `B` and, for multivalent species, `C` and on. See [CROSSLINKING.md](CROSSLINKING.md#csm-report).
* **Unique-crosslink report:** `crosslinks_unique.csv`, one row per unique crosslink, with how many CSMs it has at 1% and 5% FDR, its charges and runs, its calculated mass and m/z at each charge (and, for timsTOF, its 1/K0 and CCS at each charge), and its best CSM. Its High rows are the unique crosslinks the log and `sage-gui` count at 1% FDR; the CSM count is the rows of `crosslinks_FDRfiltered.sage.tsv`, and both are also given by kind (two-peptide crosslinks, inter-protein among them, loop-links, multivalent species). See [CROSSLINKING.md](CROSSLINKING.md#unique-crosslink-report).
* **Crosslinked proteins:** `xlinkProtein_1pctFDR.fasta`, `xlinkProtein_5pctFDR.fasta` and `xlinkProtein_10pctFDR.fasta`, the proteins of the crosslinks at 1%, 5% and 10% FDR, copied whole from the search's FASTA: a database of only the crosslinked proteins, at whichever FDR you use the results. See [CROSSLINKING.md](CROSSLINKING.md#crosslinked-proteins-as-fasta-files).
* **xiVIEW servers and PRIDE:** `crosslinks.mzid` (mzIdentML 1.3 with the PSI crosslinking extension, as PRIDE expects for crosslinking submissions; the accepted matches pass, the decoys are flagged) and `crosslinks_xiView.csv` (the accepted two-peptide matches, no decoys).

See [CROSSLINKING.md](CROSSLINKING.md) for every option and output, and its [Limitations](CROSSLINKING.md#limitations) section for what has been validated so far.

### New versions and usage statistics, if you agree

When `sage-gui` starts, at most once a day, it can look for a new XNova version and show it next to the version number at the right end of the toolbar; a click shows the first paragraph of its release notes and opens its release page. It asks only if you agree: the first start of each version asks you to choose between **Check for new versions** and **Don't check for new versions while I use XNova x.y.z** (nothing is sent before you press OK). A "don't" holds for that version, and the next version you install asks again; you can change the choice on the Files tab, under Programs. The check is one HTTPS request, `GET https://api.github.com/repos/xLinkKnight/XNova/releases/latest`, carrying XNova's version number (`User-Agent: XNova/x.y.z (sage-gui)`) and nothing about your searches or files, through a proxy only if the `HTTPS_PROXY`, `HTTP_PROXY` or `ALL_PROXY` environment variable names one. Nothing is downloaded or installed. The choice and the last check are kept in `%APPDATA%\sage-gui\update-check.json`. `sage.exe` never checks.

Sage's anonymous usage statistics are off unless you tick **send anonymous usage statistics to the Sage developers** (Files tab, under Programs), or run `sage.exe --send-usage-statistics`. Then, after each search, `sage.exe` sends Sage's developers one report (JSON, to `https://telemetry.lazear.org/sage`): the version, the database size (peptides and fragments), the numbers of files and spectra, the run time, whether LFQ, TMT or Parquet output is used, and the operating system, memory and CPU count. No file names, sequences, results or other settings are sent. Up to XNova 2.5.0 the report was sent unless switched off.

## Benchmark: true FDR against six crosslink search engines

Matzinger et al. built a synthetic crosslink library with a known answer ([Nat. Commun. 13, 3975 (2022)](https://doi.org/10.1038/s41467-022-31701-w), PRIDE [PXD029252](https://www.ebi.ac.uk/pride/archive/projects/PXD029252)):
- 100 peptides of 38 *E. coli* ribosomal proteins, each with exactly one linkable lysine;
- crosslinked in separate groups, then pooled.

A crosslink between peptides of two different groups is therefore known to be false, so the **true** false-discovery rate of a search can be counted instead of estimated. The paper compared six search engines on this library: MeroX, MS Annika, XlinkX, pLink 2, MaxLynx and xiSEARCH. **Every XNova result here is from XNova 2.1.7**, run on the same raw files with the paper's search settings and scored with the same truth and unit (unique residue pairs). The other engines' numbers are the paper's own (its Source Data).

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="assets/benchmark-engines-dark.svg">
  <img src="assets/benchmark-engines.svg" alt="Bar charts of unique crosslinks per search engine on the DSSO ribosome library, mean of three replicates. At each tool's own 1% FDR, XNova 2.1.7 finds 675 unique crosslinks with a true FDR of 1.7%, the most of the seven tools and the cleanest (MaxLynx 635, 2.2%); MeroX 658 (5.7%), MS Annika 632 (2.7%), XlinkX 526 (4.4%), pLink 2 456 (4.0%), xiSEARCH 603 (3.3%). After a score cutoff to a true FDR of 1% or less, XNova keeps 645, the most of the seven: MeroX 529, MS Annika 491, XlinkX 426, pLink 2 114, MaxLynx 481, xiSEARCH 439." width="900">
</picture>

- **At each tool's own 1% FDR**, XNova finds the most unique crosslinks, 675, at the lowest true FDR, 1.7%; the others range from 2.2% (MaxLynx, 635 crosslinks) to 5.7%. Every tool's estimate is optimistic: none is at 1%.
- **At a true FDR of 1% or less** (each tool's score raised until its list is that clean), XNova keeps the most unique crosslinks: 645, against 529 for the next (MeroX) and 439-491 for MS Annika, MaxLynx and xiSEARCH.
  - XNova's own 1% list loses the least to that cut: 4% (675 to 645).
  - The others lose 19-27%, and pLink 2 75%.
- Three parts of XNova add to this:
  - its default MS1 precursor finder: with the instrument's precursors only, XNova finds 576 crosslinks at 1.8% true FDR;
  - its crosslink FDR, which since v2.1.0 counts each crosslink's spectra and lets links of a peptide with itself pass. XNova 2.0.0 found 600 crosslinks here (2.2% false), 571 after the cut;
  - its retention-time check, new in 2.1.7 (below): XNova 2.1.6 found 679 crosslinks here, at 2.2% false.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="assets/benchmark-groups-dark.svg">
  <img src="assets/benchmark-groups.svg" alt="Bar charts of inter- and intra-protein crosslinks per search engine with their true FDR, and of unique crosslinks by the length of the shorter peptide for XNova 2.1.7 and MS Annika." width="900">
</picture>

- **Inter-protein crosslinks**, most of the library, are where most tools err (XlinkX 18.5%, MeroX 6.6% false). XNova has the lowest FDR there of the seven tools, 1.6%.
- **Intra-protein crosslinks:** XNova reports the most, 107, at 2.2% false; MeroX and MaxLynx report 103 and 101, at 1.0%.
  - About 60 of XNova's are links of a peptide with itself (53-70 per replicate). 100 such links can form in this library, and all are true.
  - XNova 2.0.0 reported none of them, and 49 intra-protein crosslinks in all. These pairs have an FDR group of their own (since v1.9.12, because in lysates a quarter of them were false), and the `+ 1` of its estimate let them pass at 1% only when 100 of them ranked above the first decoy. Since v2.1.0 the group takes the estimate of the other pairs, and each such crosslink needs two CSMs.
- **Short peptides are where errors gather**, as the paper found: every crosslink with a peptide of 5 residues is false (the library has none), and 6-residue peptides carry the highest FDR.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="assets/benchmark-database-dark.svg">
  <img src="assets/benchmark-database.svg" alt="Small bar charts per search engine of unique crosslinks and their true FDR as the database grows from 171 to 20,334 proteins, for the library mixed 1:5 with HEK peptides and after SEC enrichment. XNova 2.1.7's true FDR is 0.7%, 0.4%, 2.0% and 1.9% in the mix and 1.3%, 1.1%, 2.8% and 2.2% after SEC; at 20,334 proteins the other tools shown are 5.1% to 26.4% false. XNova keeps 428 and 636 crosslinks there (420 and 622 correct), more than MS Annika (265, 470) and MaxLynx (245, 560)." width="900">
</picture>

- **At the paper's own database (171 proteins)**, XNova finds 557 crosslinks in the 1:5 mix at 0.7% false.
  - MS Annika finds 416 (1.7% false) and MaxLynx 444 (0.5%); MeroX finds 566, at 9.2%.
  - After SEC, XNova finds 749 (1.3%) and MaxLynx 793 (3.3%).
- **Up to the whole human proteome, XNova's lists stay clean.** With 20,334 proteins they are 1.9% false in the mix and 2.2% after SEC, the only ones under 5% in this figure; the others reach 5.1-26.4%. XNova's highest is 2.8%, at 5,171 proteins after SEC.
- **They also hold the most correct crosslinks in three of the four large searches.**
  - In the mix, XNova keeps 488 crosslinks at 5,171 proteins (478 correct) and 428 at 20,334 (420 correct). MeroX reports more, 588 and 510, but only 435 and 390 of them are correct. MS Annika keeps 267 and 265, MaxLynx 234 and 245.
  - After SEC, XNova keeps 706 at 5,171 proteins (686 correct; MeroX 650 of 768) and 636 at 20,334 (622 correct). There MeroX keeps more correct ones, 641, in a list of 871 that is 26.4% false; XlinkX keeps 549 of 683.
  - xiSEARCH, which the paper's Source Data has no numbers for in this figure, kept 445 in the mix at 3.6% false after the paper's score cutoff (its Supplementary Fig. 2).
- **New in 2.1.7:** XNova checks each crosslink's retention time against a model learned from the search's own confident pairs, and sets aside the pairs that elute far from where their residues put them ([CROSSLINKING.md](CROSSLINKING.md)). Over the eleven searches of these figures it took out 38 false crosslinks and 3 correct ones.
  - The replicates: 679 crosslinks at 2.2% false with XNova 2.1.6, 675 at 1.7% now.
  - In the mix, at 171, 671, 5,171 and 20,334 proteins: 1.4%, 0.8%, 2.6% and 1.9% false then, 0.7%, 0.4%, 2.0% and 1.9% now.
  - After SEC: 2.4%, 1.9%, 3.4% and 2.4% then, 1.3%, 1.1%, 2.8% and 2.2% now.

<details>
<summary>How this was measured</summary>

- **Data:** PRIDE PXD029252.
  - Figures 1 and 2: the DSSO main library, three replicates measured on different days on two Q Exactive HF-X instruments (stepped HCD).
  - Figure 3: the library mixed 1:5 (w/w) with linear tryptic HEK peptides, measured directly and after SEC enrichment (five fractions searched together).
- **XNova 2.1.7, with the paper's search settings** (its Supplementary Data 3):
  - 5 ppm precursor, 10 ppm fragments;
  - trypsin with 3 missed cleavages;
  - DSSO on K to K;
  - carbamidomethyl C and oxidised M;
  - peptides of 6 or more residues;
  - the 171 *E. coli* ribosomal proteins of the paper's database, plus 500, 5,000 or 20,163 human proteins in Figure 3.
  - Everything else at XNova's defaults, including the MS1 precursor finder and the retention-time check. Each replicate was searched on its own.
  - The four searches against 5,171 and 20,334 proteins ranked their pairs with the partner's evidence, the others by the weaker peptide: XNova chooses for each search, and its log says which.
- **Unit and truth, as the paper's IMP-X-FDR:**
  - Unique residue pairs (protein and position of both linked lysines) among the target CSMs XNova accepts at 1% (CSM and crosslink q-values both at 1%; two-peptide crosslinks).
  - A crosslink is correct when its two peptides are library peptides of a shared group.
  - Peptides that trypsin trimmed at an internal arginine are matched to their library peptide.
  - Scored this way, xiSEARCH's own result file for replicate 1 on PRIDE gives 2.9% false, against the paper's 2.7%.
- **Score cutoff:** the lowest score at which the crosslinks at or above it are at most 1% false; a crosslink's score is the weaker peptide's score of its best CSM.
- **Lower bound:** the library's 100 peptides are in 20 groups of about 10, and each peptide is in two of them. A false link between two library peptides therefore lands in a shared group 18.5% of the time and counts as correct, so true FDRs here are somewhat underestimated, for every tool alike.
- **The other engines** are the paper's settings and numbers (MeroX 2.0.1.4, MS Annika and XlinkX in Proteome Discoverer 2.5, pLink 2.3.9, xiSEARCH 1.7.6.5 with xiFDR 2.1.5.5, MaxLynx in MaxQuant 2.0.2.0), as published in 2022; current versions may do better.
- **Speed:** a replicate searches in 4-15 s on a 16-thread desktop.

</details>

## Head-to-head with Sage and Sage Plus

XNova was run on the three peptide-search tests of Sage Plus's head-to-head benchmark ([HEADTOHEAD-2026-10](https://github.com/pgarrett-scripps/sage-plus/blob/main/benchmarks/HEADTOHEAD-2026-10.md)), with the same search settings and the same ID definitions: PSMs are target PSMs at 1% spectrum FDR, peptides distinct peptides at 1% peptide FDR, protein groups distinct groups of those PSMs at 1% group FDR. The rows for upstream Sage v0.15.0-beta.2 and Sage Plus (main 9483f1c) are the benchmark's published numbers, measured on a loaded Linux i7-10700K (8 cores, 16 threads) from mzML. XNova's were measured in November 2026 on a Windows Ryzen 7 3700X (8 cores, 16 threads), reading the Thermo `.raw` files directly. Identifications compare directly; wall time and memory, from different machines, only roughly.

**DDA, human/yeast/E. coli mixture** (PXD028735, 4 Orbitrap files, LFQ on, 3 repeats each; identical IDs in every repeat)

| Engine | PSMs | Peptides | Protein groups | Wall time (median) | Peak memory |
|---|---|---|---|---|---|
| Sage v0.15.0-beta.2 | 247,102 | 57,009 | 6,916 | 107.6 s | 7.57 GiB |
| Sage Plus | 250,060 | 57,700 | 7,028 | 113.7 s | 6.19 GiB |
| XNova | 247,021 | 57,067 | 6,913 | 191.3 s | 5.79 GiB |

LFQ ratios, log2 A/B of the precursors at 1% quantified in all 4 files, as n / median / IQR (expected: human 0, yeast +1, E. coli -2):

| Engine | Human | Yeast | E. coli |
|---|---|---|---|
| Sage v0.15.0-beta.2 | 26,077 / +0.009 / 0.367 | 7,427 / +1.117 / 0.448 | 1,370 / -2.219 / 0.866 |
| Sage Plus | 26,676 / +0.017 / 0.351 | 7,585 / +1.114 / 0.413 | 1,400 / -2.215 / 0.849 |
| XNova | 25,922 / +0.017 / 0.350 | 7,380 / +1.111 / 0.409 | 1,351 / -2.213 / 0.836 |

Of XNova's 191 s, reading the 14.4 GB of `.raw` files took 56 s and the search 80 s. The XNova rows were measured with v1.5.0. Since v1.6.0, decoys with a target's sequence (I and L alike) are no longer searched, which recovers true hits that such decoys took: on these runs XNova then finds 248,003 PSMs, 57,440 peptides and 6,891 protein groups.

**ETD, dual HCD/ETD acquisition** (PXD018176, 3 repeats each)

| Engine, ion types | PSMs | from ETD scans | Peptides | Protein groups | Wall time (median) | Peak memory |
|---|---|---|---|---|---|---|
| Sage v0.15.0-beta.2, `b,y,c,z` | 14,395 | 4,515 | 7,495 | 711 | 7.50 s | 1.27 GiB |
| Sage Plus, `b,y,c,z` | 14,686 | 4,674 | 7,588 | 719 | 6.15 s | 0.81 GiB |
| Sage Plus, `b,y,c,z_dot` | 16,818 | 6,799 | 7,631 | 725 | 6.31 s | 0.82 GiB |
| XNova, `b,y,c,z` | 14,374 | 4,509 | 7,491 | 709 | 7.70 s | 1.05 GiB |
| XNova, `b,y,c,z_radical` | 16,437 | 6,594 | 7,503 | 708 | 7.83 s | 1.04 GiB |

XNova's `z_radical` is Sage Plus's `z_dot` (the z+1 radical ion).

**Phospho** (PXD007058, 2 files, phospho on S/T/Y and Met oxidation, `max_variable_mods` 1, one run each)

| Engine | PSMs | Peptides | Protein groups | Phospho PSMs | Phospho peptides | Wall time | Peak memory |
|---|---|---|---|---|---|---|---|
| Sage v0.15.0-beta.2 | 14,825 | 6,583 | 2,467 | 10,044 | 4,845 | 26.6 s | 8.06 GiB |
| Sage Plus | 14,838 | 6,226 | 2,491 | 10,044 | 4,484 | 44.3 s | 4.75 GiB |
| Sage Plus, phospho as a mass offset | 15,227 | 6,405 | 2,506 | 10,433 | 4,664 | 29.0 s | 1.83 GiB |
| XNova | 14,832 | 6,596 | 2,451 | 10,051 | 4,854 | 32.3 s | 5.62 GiB |
| XNova, phospho as a mass offset | 15,124 | 6,565 | 2,485 | 10,373 | 4,831 | 26.4 s | 2.01 GiB |

Site localization (upstream Sage has none):

| | Sage Plus | XNova |
|---|---|---|
| Localized PSMs | 10,346 | 10,354 |
| Phospho PSMs at 1% false localization rate | 6,014 | 6,972 |
| Phospho protein sites at 1% site FDR | 2,930 | 3,212 |

The two engines estimate localization error rates differently, so these rows compare their outputs rather than one statistic. The benchmark's FASTA files are not published; XNova's were rebuilt from UniProt release 2026_04 (reviewed human, yeast and E. coli K-12, within 0.2% of the benchmark's protein counts). The benchmark does not list isotope errors for the phospho test; -1 to 3, as in its other two tests, reproduces upstream Sage's index (11.78 million peptides) and identifications.

## Citation

If you use Sage in a scientific publication, please cite the following paper:

[Sage: An Open-Source Tool for Fast Proteomics Searching and Quantification at Scale](https://doi.org/10.1021/acs.jproteome.3c00486)

If you use the annotated spectrum viewer or its exported figures (`sage-gui`, "Annotated spectra" tab), please also cite Annotator, whose engine draws them:

Schulte, D.; Leuvenink, R. W.; Jager, S.; Heck, A. J. R.; Snijder, J. [A Universal Spectrum Annotator for Complex Peptidoforms in Mass Spectrometry-Based Proteomics](https://doi.org/10.1021/acs.analchem.5c02832). *Anal. Chem.* **2025**, 97 (42), 23120–23130. doi:10.1021/acs.analchem.5c02832

If you use xiVIEW from `sage-gui` ("Open in xiVIEW"), please cite xiVIEW, and xiSPEC (its spectrum viewer) and xiNET (its network view) when you use them, all from the [Rappsilber Laboratory](https://www.rappsilberlab.org/):

Combe, C. W.; Graham, M.; Kolbowski, L.; Fischer, L.; Rappsilber, J. [xiVIEW: Visualisation of Crosslinking Mass Spectrometry Data](https://doi.org/10.1016/j.jmb.2024.168656). *J. Mol. Biol.* **2024**, 436 (17), 168656. doi:10.1016/j.jmb.2024.168656

Kolbowski, L.; Combe, C.; Rappsilber, J. [xiSPEC: web-based visualization, analysis and sharing of proteomics data](https://doi.org/10.1093/nar/gky353). *Nucleic Acids Res.* **2018**, 46 (W1), W473–W478. doi:10.1093/nar/gky353

Combe, C. W.; Fischer, L.; Rappsilber, J. [xiNET: Cross-link Network Maps With Residue Resolution](https://doi.org/10.1074/mcp.O114.042259). *Mol. Cell. Proteomics* **2015**, 14 (4), 1137–1147. doi:10.1074/mcp.O114.042259

XNova serves xiVIEW the data model of the PRIDE Crosslinking Resource's API; for the PRIDE database:

Perez-Riverol, Y.; Bandla, C.; Kundu, D. J.; Kamatchinathan, S.; Bai, J.; Hewapathirana, S.; John, N. S.; Prakash, A.; Walzer, M.; Wang, S.; Vizcaíno, J. A. [The PRIDE database at 20 years: 2025 update](https://doi.org/10.1093/nar/gkae1011). *Nucleic Acids Res.* **2025**, 53 (D1), D543–D553. doi:10.1093/nar/gkae1011

If you use the spectral libraries, please credit [EasyPQP](https://github.com/grosenberger/easypqp), whose method they follow, and for crosslink libraries the paper that introduced their form:

Müller, F.; Kolbowski, L.; Bernhardt, O. M.; Reiter, L.; Rappsilber, J. [Data-independent Acquisition Improves Quantitative Cross-linking Mass Spectrometry](https://doi.org/10.1074/mcp.TIR118.001276). *Mol. Cell. Proteomics* **2019**, 18 (4), 786–795. doi:10.1074/mcp.TIR118.001276

If you use the crosslink plots (`sage-gui`, "Crosslink plot"), please cite Circos, in whose style they are drawn:

Krzywinski, M.; Schein, J.; Birol, I.; Connors, J.; Gascoyne, R.; Horsman, D.; Jones, S. J.; Marra, M. A. [Circos: An Information Aesthetic for Comparative Genomics](https://doi.org/10.1101/gr.092759.109). *Genome Res.* **2009**, 19 (9), 1639–1645. doi:10.1101/gr.092759.109

If you use the protein networks (`sage-gui`, "Protein network") with what was looked up about their proteins, please cite UniProt and, for known interactions, STRING:

The UniProt Consortium. [UniProt: the Universal Protein Knowledgebase in 2025](https://doi.org/10.1093/nar/gkae1010). *Nucleic Acids Res.* **2025**, 53 (D1), D609–D617. doi:10.1093/nar/gkae1010

Szklarczyk, D.; Nastou, K.; Koutrouli, M.; Kirsch, R.; Mehryary, F.; Hachilif, R.; Hu, D.; Peluso, M. E.; Huang, Q.; Fang, T.; Doncheva, N. T.; Pyysalo, S.; Bork, P.; Jensen, L. J.; von Mering, C. [The STRING database in 2025: protein networks with directionality of regulation](https://doi.org/10.1093/nar/gkae1113). *Nucleic Acids Res.* **2025**, 53 (D1), D730–D737. doi:10.1093/nar/gkae1113

and, for groups by complex, pathway or GO term, Complex Portal, Reactome or the Gene Ontology:

Meldal, B. H. M.; Perfetto, L.; Combe, C.; Lubiana, T.; Ferreira Cavalcante, J. V.; Bye-A-Jee, H.; Waagmeester, A.; del-Toro, N.; Shrivastava, A.; Barrera, E.; Wong, E.; Mlecnik, B.; Bindea, G.; Panneerselvam, K.; Willighagen, E.; Rappsilber, J.; Porras, P.; Hermjakob, H.; Orchard, S. [Complex Portal 2022: new curation frontiers](https://doi.org/10.1093/nar/gkab991). *Nucleic Acids Res.* **2022**, 50 (D1), D578–D586. doi:10.1093/nar/gkab991

Milacic, M.; Beavers, D.; Conley, P.; Gong, C.; Gillespie, M.; Griss, J.; Haw, R.; Jassal, B.; Matthews, L.; May, B.; Petryszak, R.; Ragueneau, E.; Rothfels, K.; Sevilla, C.; Shamovsky, V.; Stephan, R.; Tiwari, K.; Varusai, T.; Weiser, J.; Wright, A.; Wu, G.; Stein, L.; Hermjakob, H.; D'Eustachio, P. [The Reactome Pathway Knowledgebase 2024](https://doi.org/10.1093/nar/gkad1025). *Nucleic Acids Res.* **2024**, 52 (D1), D672–D678. doi:10.1093/nar/gkad1025

The Gene Ontology Consortium. [The Gene Ontology knowledgebase in 2023](https://doi.org/10.1093/genetics/iyad031). *Genetics* **2023**, 224 (1), iyad031. doi:10.1093/genetics/iyad031

If you add modifications from [Unimod](https://www.unimod.org) (`sage-gui`, Modifications tab, "Unimod accession #"), please cite Unimod:

Creasy, D. M.; Cottrell, J. S. [Unimod: Protein modifications for mass spectrometry](https://doi.org/10.1002/pmic.200300744). *Proteomics* **2004**, 4 (6), 1534–1536. doi:10.1002/pmic.200300744

## Acknowledgments

The spectrum annotation in `sage-gui` (ProForma 2.0 peptidoforms including crosslinks, theoretical fragmentation and peak matching) uses the [`mzcore`](https://crates.io/crates/mzcore), [`mzannotate`](https://crates.io/crates/mzannotate) and [`mzident`](https://crates.io/crates/mzident) libraries by Douwe Schulte, Ralf Gabriels, Auke Heerdink and contributors ([rusteomics/mzcore](https://github.com/rusteomics/mzcore)), the engine of [Annotator](https://github.com/snijderlab/annotator) from the Snijder lab at Utrecht University. They are used under the MIT license (they are dual-licensed MIT OR Apache-2.0). Spectra in the viewer are read with [`mzdata`](https://github.com/mobiusklein/mzdata) by Joshua Klein, and figures are rendered with [`resvg`](https://github.com/linebender/resvg).

xiVIEW in `sage-gui` ("Open in xiVIEW") is the work of the [Rappsilber Laboratory](https://www.rappsilberlab.org/) (Technische Universität Berlin and the University of Edinburgh; Colin Combe, Martin Graham, Lars Kolbowski, Lutz Fischer, Juri Rappsilber and contributors; funded by the Wellcome Trust). XNova builds it from their repositories, with only the changes listed in [xiview/source_fixes.py](xiview/source_fixes.py):
- [Rappsilber-Laboratory/xiview](https://github.com/Rappsilber-Laboratory/xiview) (GPL-3.0-or-later): the xiVIEW web app, with xiNET, xiSPEC and its other views; it grew out of [CLMS-UI](https://github.com/colin-combe/CLMS-UI) by Colin Combe and Martin Graham. Shipped as a separate program (the `xiview` folder next to sage-gui.exe), with its license and source references.
- [Rappsilber-Laboratory/xiview-server](https://github.com/Rappsilber-Laboratory/xiview-server) (Apache-2.0): the page shells, styles, GO terms and help pages.
- [PRIDE-Archive/crosslinking-api](https://github.com/PRIDE-Archive/crosslinking-api) and its [Rappsilber-Laboratory fork](https://github.com/Rappsilber-Laboratory/crosslinking-api) (Apache-2.0), by the PRIDE team at EMBL-EBI and the Rappsilber Laboratory: the data API of the [PRIDE Crosslinking Resource](https://www.ebi.ac.uk/pride/markdownpage/crosslinking), which XNova's local server answers in the same form; its data model comes from [mzidentml-reader](https://github.com/PRIDE-Archive/mzidentml-reader) ([Rappsilber-Laboratory/mzidentml-reader](https://github.com/Rappsilber-Laboratory/mzidentml-reader)).
- [xiAnnotator](https://github.com/Rappsilber-Laboratory/xiAnnotator) and [xi2annotator](https://github.com/Rappsilber-Laboratory/xi2annotator) (Rappsilber Laboratory): the annotation format xiSPEC reads, which XNova writes from Annotator's engine.

Quality control, timsTOF calibration, nonlinear retention-time alignment, picked FDR, the long-form LFQ table, named modifications, mass offsets, site localization, site libraries and the streamed prefilter are adapted from [Sage Plus](https://github.com/pgarrett-scripps/sage-plus) by pgarrett-scripps (MIT; `licenses/sage-plus/`).

Thermo `.raw` files are read with [sage-plus-raw](https://github.com/pgarrett-scripps/sage-plus-raw), a pure-Rust reader of the Thermo RAW format from [Sage Plus](https://github.com/pgarrett-scripps/sage-plus) (pgarrett-scripps), forked from [OpenTFRaw](https://github.com/Sigilweaver/OpenTFRaw) by Nathan Riley and contributors (Sigilweaver Holdings LLC), under the Apache-2.0 license; its license and notice are in [licenses/sage-plus-raw](licenses/sage-plus-raw). XNova's reader module (`crates/sage-cloudpath/src/thermoraw.rs`) is adapted from Sage Plus's (MIT). Thermo Fisher Scientific is not affiliated with either project.

Spectral libraries (`spectral_library`) follow the method of [EasyPQP](https://github.com/grosenberger/easypqp) by George Rosenberger and contributors (BSD-3-Clause), the library generator of OpenSWATH and FragPipe: its filters (PSM, peptide and protein FDR, proteotypic peptides), the best PSM of each precursor in every run, retention times scaled 0-100 and ion mobilities calibrated to a reference run, the consensus of the runs with fragment intensities scaled to 10,000, its OpenSWATH library columns with their DIA-NN fragment columns, and its reading of Sage results (accessions and entry names from `db|ACC|ENTRY`, modifications as UniMod accessions). XNova reimplements these in Rust; no EasyPQP code is included. Crosslink libraries are written in the form of the Rappsilber Laboratory's [xiDIA-library](https://github.com/Rappsilber-Laboratory/xiDIA-library) (Apache-2.0) for Spectronaut, described in Muller et al. 2019 (see Citation); again no code of it is included.

The raw-data viewer of `sage-gui` is laid out like the [Bruker timsTOF Viewer](https://apps.gnps2.org/bruker_tims_viewer) of [GNPS2](https://gnps2.org) by the Wang Bioinformatics Lab (Mingxun Wang, UC Riverside), whose heat maps it follows (one cell per screen pixel holding the brightest ion event, colour on a log scale with a percentile contrast floor); its code is not published, and XNova's viewer is its own code in XNova's colours. Its traces follow the selection model of [AlphaTims](https://github.com/MannLabs/alphatims) (Willems et al., Mol. Cell. Proteomics 2021, doi:10.1016/j.mcpro.2021.100149; Apache-2.0): every plot is a projection of one selection of RT, 1/K0, precursor, m/z and intensity. timsTOF frames are decoded with [timsrust](https://github.com/MannLabs/timsrust) (Mann lab, Apache-2.0), as XNova's search decodes them, and Thermo scans are read with [sage-plus-raw](https://github.com/pgarrett-scripps/sage-plus-raw) (Apache-2.0), as XNova's search reads them. Colour-map samples: see [licenses/README.md](licenses/README.md).

The crosslink plots of `sage-gui` are drawn in the style of [Circos](https://circos.ca) by Martin Krzywinski (Canada's Michael Smith Genome Sciences Centre; Krzywinski et al. 2009, Genome Research 19:1639-1645, doi:10.1101/gr.092759.109), and their table is written for Circos' [table viewer](https://mk.bcgsc.ca/tableviewer/). XNova draws them with its own code; no Circos code is included, and the Circos input files it writes are for use with Circos itself.

The protein networks of `sage-gui` look proteins up, when asked, in [UniProt](https://www.uniprot.org) (the UniProt Consortium: EMBL-EBI, SIB Swiss Institute of Bioinformatics and PIR) through its REST API, and their interactions in [STRING](https://string-db.org) (Szklarczyk, von Mering, Jensen, Bork and colleagues) through its API, which XNova calls as `XNova` and one request at a time, as STRING asks. UniProt carries the [Complex Portal](https://www.ebi.ac.uk/complexportal), [Reactome](https://reactome.org) and [Gene Ontology](https://geneontology.org) annotations used to group proteins. Nothing of these databases is bundled; what is looked up is kept only in the results folder it was looked up for. Modules are found with the Louvain method (Blondel et al. 2008, J. Stat. Mech. P10008, doi:10.1088/1742-5468/2008/10/P10008) and networks laid out after Fruchterman and Reingold (1991, Softw. Pract. Exp. 21:1129-1164, doi:10.1002/spe.4380211102), both in XNova's own code. The `.cyjs` export is in the JSON format of [Cytoscape](https://cytoscape.org) and Cytoscape.js.

Modification names, masses and sites in `sage-gui` come from [Unimod](https://www.unimod.org), the protein modification database for mass spectrometry started by David Creasy and John Cottrell at Matrix Science. Unimod is a public domain database, distributed under a copyleft licence, the [Design Science License](crates/sage-gui/assets/unimod/LICENSE-unimod.txt): "Copyright (C) 2002-2006 Unimod; this information may be copied, distributed and/or modified under certain conditions, but it comes WITHOUT ANY WARRANTY; see the accompanying Design Science License for more details." XNova bundles Unimod's XML export unchanged, with that notice and license ([crates/sage-gui/assets/unimod](crates/sage-gui/assets/unimod), and the `unimod` folder of each release download), and compiles it into `sage-gui`. Looking up a modification therefore needs no internet connection and sends no traffic to unimod.org. The Design Science License covers the Unimod data only; it does not extend to XNova's own code. `mzcore`, Annotator's engine, also carries its own compiled copy of Unimod.


## Features from Sage

- Incredible performance out of the box
- [Effortlessly cross-platform](https://sage-docs.vercel.app/docs/started#download-the-latest-binary-release) (Linux/MacOS/Windows), effortlessly parallel (uses all of your CPU cores)
- [Fragment indexing strategy](https://sage-docs.vercel.app/docs/how_it_works) allows for blazing fast narrow and open searches (> 500 Da precursor tolerance)
- [Isobaric quantification](https://sage-docs.vercel.app/docs/how_it_works#tmt-based) (MS2/MS3-TMT, or custom reporter ions)
- [Label-free quantification](https://sage-docs.vercel.app/docs/how_it_works#label-free): consider all charge states & isotopologues *a la* FlashLFQ
- Capable of searching for [chimeric/co-fragmenting spectra](https://sage-docs.vercel.app/docs/configuration/additional)
- Wide-window (dynamic precursor tolerance) search mode - [enables WWA/PRM/DIA searches](https://sage-docs.vercel.app/docs/configuration/tolerance#wide-window-mode)
- Retention time prediction models fit to each LC/MS run
- [PSM rescoring](https://sage-docs.vercel.app/docs/how_it_works#machine-learning-for-psm-rescoring) using built-in linear discriminant analysis (LDA)
- PEP calculation using a non-parametric model (KDE)
- FDR calculation using target-decoy competition and picked-peptide & picked-protein approaches
- Percolator/Mokapot [compatible output](https://sage-docs.vercel.app/docs/configuration#env)
- Configuration by [JSON file](https://sage-docs.vercel.app/docs/configuration#file)
- Built-in support for reading gzipped-mzML files
