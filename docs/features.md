<!-- nav -->
[Guide](README.md) · [Files](files.md) · [Database & enzyme](database.md) · [Modifications](modifications.md) · [Tolerances & spectra](spectra.md) · [Scoring & output](scoring.md) · [Crosslinking](crosslinking.md) · [Progress](progress.md) · [Annotated spectra](annotated-spectra.md) · [Raw-data viewer](raw-data-viewer.md) · **What XNova does** · [Benchmarks](benchmark.md)
<!-- /nav -->

# What XNova does

Everything XNova adds to Sage, and what it keeps from it. For each page of `sage-gui`, see the [guide](README.md).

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

**Precursors.** The instrument picks one precursor per MS2 scan while it acquires, and for heavy, highly charged crosslinked peptides that pick is often another isotope peak, another charge, or one of several ions isolated together. XNova's MS1 precursor finder (`precursors` `ms1`, the default) follows the isotope envelopes inside each isolation window of the MS1 scans, fits them to the averagine pattern to place the monoisotopic peak, and searches up to three of them besides the instrument's own; each spectrum keeps its best match, and the `precursor` column says which it explains. On two HEK293T BS3 runs it found 25% more true crosslink-spectrum matches at 1% FDR (entrapment-checked), for 2.7 times the crosslink search time. Lists from PepPre or Crux Bullseye can be searched instead (`precursors` `file`). Bruker `.d` files keep Bruker's precursor (the finder gave more spectra there, not more crosslinks), and a precursor without a charge is tried only at the charges its ion mobility allows. When a K and an S, T or Y explain a spectrum equally well, the K gets the link (`favor_lysine`, on by default). See [CROSSLINKING.md](../CROSSLINKING.md#precursors).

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

The GPU code uses [wgpu](https://wgpu.rs), so it runs on DirectX 12 (Windows), Vulkan (Linux) and Metal (macOS) with NVIDIA, AMD, Intel or Apple GPUs, with no CUDA dependency. The peptide ion table is uploaded once (about 1 GB for a human proteome with two missed cleavages) and split into chunks when it exceeds the device's limits. The GPU takes the spectra in batches of up to 2,048 spectrum-and-precursor-hypothesis queries, one round trip each, and copies back only each query's best peptides. On an RTX 3080 Ti the crosslink search step of a Cas9 library (36,563 spectra) took 0.25 s against 3,222 peptides and 0.92 s against 24,038 (`cpu`: 10.5 s and 9.1 s); a Pol II run against 147,104 peptides took 10.6 s (`cpu`: 3.9 s, with fewer candidates). Against a whole human proteome (7.3 million peptides) the `cpu` backend was 1.7x faster and let no false match through at 1% FDR in an entrapment test, where 5% of the GPU's 1% list was false. See [CROSSLINKING.md](../CROSSLINKING.md#choosing-a-backend). The GPU kernel is tested against the CPU reference on every adapter of a machine, `sage --gpu-info` lists the adapters, and `sage-gui` shows the GPU, its memory and whether the GPU backend can use it. MS-cleavable searches always use the doublet search on the CPU, which is already cheap.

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

These are adapted from [Sage Plus](https://github.com/pgarrett-scripps/sage-plus) (MIT); see [CHANGELOG.md](../CHANGELOG.md) for details.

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

* **Crosslink libraries.** A crosslink search adds the `xlibrary` files. No DIA tool knows crosslinks, so each crosslink at 1% FDR (pairs and loop-links) is written as one precursor, the way the Rappsilber Laboratory's [xiDIA-library](https://github.com/Rappsilber-Laboratory/xiDIA-library) writes crosslinks for Spectronaut: the two peptides in alphabetical order joined by `_`, the crosslinker on each linked residue (`FVK[DSSO]VR_MILTHVDLIEK[DSSO]FLR`), and the crosslink's own precursor and fragment m/z, which the DIA tool then searches by. The fragments are the ions the crosslink search matched: both peptides' backbone ions, those containing the link site with the partner peptide and the linker or, for MS-cleavable linkers, a stub. `FragmentPepId` says which peptide each comes from and `CLContainingFragment` whether it carries the linker. Multivalent species are not included. See [CROSSLINKING.md](../CROSSLINKING.md#spectral-libraries-for-dia).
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
* **Diagnostic ions** of each crosslinker (Steigenberger et al. 2019): the lysine immonium ion carrying the linker or one of its stubs (M1 to M3 of DSS/BS3; DSSO's and DSBU's lysine immonium + stub ions) and, for non-cleavable linkers, ions of the pair (the lysine immonium of one peptide still linked to the whole other one). XNova looks for them in every match's spectrum, writes them to `diagnostic_ions` and draws them in violet in the annotated spectra; each can add a bonus to its match's FDR score but is never needed for a match. By default the two that help carry one (IM-NH3 of DSS/BS3, K+thiol-NH3 of DSSO), for about 1% more crosslinks at the same false share. The lists, with a description of each mass, are edited in sage-gui and saved with each crosslinker. See [CROSSLINKING.md](../CROSSLINKING.md#diagnostic-ions).
* **Whole-organism proteomes** can be narrowed to the sample (`"linear_proteins": true`): the linear search runs on every file first, and the crosslink search then searches only the proteins with a peptide at 1% FDR in it, written to `LinearProteins.fasta` (each protein once). On four Pol II runs against the 13 Pol II proteins plus 117 contaminant proteins, it kept 36 proteins and cut the crosslink search from 7 min 10 s to 2 min 25 s, finding 303 of the 308 crosslinks of the whole search (the other 5 were links to contaminants) and 18 more.

### Multivalent crosslinks

With `"multivalent": 2` to `4`, XNova also searches species held together by more than one linker: several links between two peptides (`a2b`, `a2a`), chains of three or more peptides (`a1b1c`, `a1b1c1d`) and branches (`a1b,b1c,b1d`), up to five peptides. Each peptide's fragments are modelled with the groups hanging off its link residues. For MS-cleavable linkers every linker breaks, leaving one stub per link residue (doublets and triplets), and the parts freed when only one linker breaks show which peptides were linked to which (`topology_peaks`). Multivalent species have their own FDR group, with a decoy model for any number of peptides. The search space grows steeply, so this is meant for a complex of a few dozen proteins rather than a proteome.

### Annotated spectra

`sage-gui` has the engine of [Annotator](https://github.com/snijderlab/annotator) built in. For any linear or crosslink match it draws the spectrum with each peak coloured and labelled by ion series; a peptide map with the two peptides joined by a bridge at their linked residues (loop-links as a bracket, multivalent species as one row per peptide), naming each peptide's protein and link positions; and, for MS-cleavable linkers, every stub ion in its stub's colour. Spectra are read exactly as searched (mzML, MGF and timsTOF `.d`, with the precursor's 1/K0) and open in a fraction of a second. The list of matches is filtered by kind (linear peptides, crosslinks, loop-links and multivalent species, in any combination), by q-value and by peptide, protein or scan, and the Up and Down arrow keys step through it. The spectrum and the map are linked: hover over or click a peak and the residues its ions hold are framed in the map (both peptides for an ion that holds the intact linker), or a hook or stub triangle in the map and all its peaks are picked out in the spectrum. **Export figure** saves publication figures as SVG or PDF (vector), or PNG and TIFF at 300 to 1200 dpi. Matches can also be written for the separate Annotator app (`write_annotator`), with ProForma 2.0 crosslinks.

### Crosslink plots (Circos), drawn on your computer

Every crosslink search ends with a circular plot of its crosslinks in the style of [Circos](https://circos.ca) (Martin Krzywinski), drawn by `sage-gui` itself: no Circos, Perl, web service or internet connection is needed. Each protein is an arc of the circle, scaled to its length, with residue ticks. Each crosslink at 1% FDR is a curve between its two linked residues, coloured by kind (between proteins, within a protein, loop-link, multivalent) and wider the more CSMs it has; a residue linked to itself (two copies of a protein) is a small loop, and a peptide found in several proteins is drawn once, dashed, where the search's other evidence points. Tracks inside the ring show the crosslinked sites, the linear search's sequence coverage, the linker's reactive residues and your own annotations (domains or subunits, from a table of protein, start, end, label and colour).

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="../assets/circos-polii-dsso-dark.svg">
    <img src="../assets/circos-polii-dsso.svg" alt="Circular crosslink plot of RNA polymerase II and PRP40: each protein is an arc of the circle, and each crosslink a curve between its two residues, coloured by kind" width="720">
  </picture>
  <br>
  <em>RNA polymerase II with PRP40, crosslinked with DSSO (21 timsTOF runs): 416 crosslinks from 2,162 CSMs at 1% FDR, drawn by <code>sage-gui</code> after the search.</em>
</p>

* **After each search:** `crosslinks_circos.svg`, `.pdf` and `.png` (300 dpi) in the `circos` folder of the results, with the style used (`circos_style.json`), a protein-by-protein table for Circos' [table viewer](https://mk.bcgsc.ca/tableviewer/) (`crosslink_table.txt`) and, in `circos_input`, the plot as input files for Circos itself (karyotype, links, tracks and a `circos.conf` in the same colours).
* **Every choice is yours:** **Crosslink plot...** on the Annotated spectra tab opens the plot with a live preview. Set the q-value and CSM thresholds and the kinds of crosslink drawn; which proteins appear, their order, labels and colours (Tableau 20, colour-blind-safe Okabe-Ito, grey, or your own); ring size, gaps, start angle, tick spacing and label placement; each track; link colours (by kind, protein, score, q-value or CSMs, or one colour), width, opacity and curvature; canvas size, background, title and legend; and the text: any font installed on your computer, with its own size, bold and italic for the title, protein labels, tick numbers, legend and annotation labels. Export as SVG, PDF, PNG or TIFF (72 to 1200 dpi).
* **Highlights:** pick out crosslinks in colours of their own, drawn wider and on top: one crosslink (found by protein or residue), all of a protein's, those between two proteins, a kind (e.g. multivalent), or those in a stretch of a protein, optionally with the rest dimmed to grey. Each has its row in the legend, which goes in the corner you choose; the circle moves away from it, so labels and legend never overlap.
* **Templates:** save a plot's style under a name and apply it to any other results to give their plot the same look, to match your other figures, reports and papers. A template holds all of the above. Tick **with these proteins** to also keep the proteins' order, labels and colours (matched by accession), for the same complex across experiments. Mark one as the **default** and new plots start from it: the window, the plot written after each search, and `sage-gui --circos`. Templates are kept on your computer with the saved crosslinkers; **Save style...** writes a style to a JSON file to share.
* **Command line:** `sage-gui --circos <results folder> [style.json | template name]` writes the plots without opening a window.

See [CROSSLINKING.md](../CROSSLINKING.md#crosslink-plots-circos) for the details.

### Protein interaction networks, with what is known about each protein

**Protein network...** on the Annotated spectra tab draws a crosslink search's proteins as an interaction network: a node per protein, sized by its crosslinks, and an edge per pair of proteins crosslinked to each other, wider the more crosslinks join them. Crosslinks within a protein are loops on its node.

* **What is known about each protein:** **Look up in UniProt and STRING** fetches, by accession, each protein's name, gene, organism, function, subcellular location, GO terms, complexes ([Complex Portal](https://www.ebi.ac.uk/complexportal)), pathways ([Reactome](https://reactome.org)) and keywords from [UniProt](https://www.uniprot.org), and the known and predicted interactions between the proteins from [STRING](https://string-db.org), with the evidence for each. Only the accessions are sent. The answers are kept in the results folder (`network/protein_info.json`), so the network can be drawn again offline. Hover over a protein in the preview to read them.
* **Nodes coloured by group:** complex, pathway, GO biological process, molecular function or cellular component, subcellular location, UniProt keyword, the network's own modules (Louvain, with their modularity), or your own groups from a table. Each protein joins the group shared by the most proteins, then the next. Leave out a group that is too general, prefer the term a group is named by, rename and recolour groups, and show their names next to them.
* **Edges coloured by what is known:** known to STRING (by experiments, curated databases, either, or the combined score, at the score you choose) or new; within a complex or pathway both proteins share; within a group; or one colour. Edge width follows the crosslinks or CSMs, and each edge can carry its number of crosslinks.
* **Layout:** force-directed, clusters by group, or a circle; another layout at a click; drag any protein in the preview to move it. Labels by gene, entry name or accession (or your own), beside, below or on the node; node sizes, colours, legend (right, left or below, with the numbers), title, fonts and text styles as in the crosslink plot.
* **Exports:** SVG, PDF, PNG or TIFF; Cytoscape (`.cyjs`, with the layout and every annotation as attributes); GraphML (Cytoscape, Gephi, yEd, igraph, NetworkX); and tables of the proteins and of the crosslinked pairs (with their residue pairs and STRING scores). **All to results folder** writes them all to `network`, and `sage-gui --network <results folder> [style.json] [--look-up]` writes them without a window.

See [CROSSLINKING.md](../CROSSLINKING.md#protein-networks) for the details.

### FDR figures, as crosslink papers show them

After every crosslink search, `sage-gui` draws the target-decoy FDR into the results' `fdr` folder (SVG, PDF and PNG, with the numbers as TSV): in each FDR group, the scores of the targets, target-decoy and decoy-decoy matches and where 1% falls; the unique crosslinks accepted as the FDR goes from 0 to 10%, by kind; and, with entrapment proteins, the false share they estimate against the reported FDR. **FDR figures** on the Annotated spectra tab draws them for opened results, and `sage-gui --fdr <results folder>` without a window. The end of the log adds a table of what each crosslink output holds, by kind, so the files can be compared. See [CROSSLINKING.md](../CROSSLINKING.md#fdr-figures) for the details.

### Raw-data viewer: timsTOF and Thermo runs, and every match in its raw data

**Raw data viewer…** at the top of `sage-gui` opens XNova's raw-data viewer in your web browser, served by `sage-gui` on this computer (nothing is uploaded). Its layout follows GNPS2's [Bruker timsTOF Viewer](https://apps.gnps2.org/bruker_tims_viewer), in XNova's colours. Open a timsTOF run (`.d`) with the Windows folder picker, or a Thermo run (`.raw`) with the file picker, and browse it: its acquisition details and TIC; heat maps of RT × m/z, RT × 1/K0 or m/z × 1/K0 (Thermo: RT × m/z) binned from the raw ion events (all 634 million MS1 events of a 1 h timsTOF run in about 3 s; a 140-min Thermo run's MS1 scans in under 0.4 s), with zoom, colour maps and contrast; DIA isolation windows (dia-PASEF and Thermo DIA) in light blue, which a checkbox shows or hides; its spectra, stepped with the arrow keys; and the XIC, RT × 1/K0 map and mobilogram of any ion you click. Open a results folder (**Open in raw data viewer**, or **Show in raw data** for the match picked on the Annotated spectra tab) and its identifications are drawn on the maps; each match shows its precursor in its MS1 frame with the isolation window and isotope envelope, the XIC of its isotopes, its mobilogram with the fitted ion mobility peak, its annotated MS2 and the other spectra of the same peptides. The **Results table** shows every column of every result table, with a filter under each column, sorting, presets (such as XNova's 1% report), distributions and export.

### xiVIEW on your computer, and exports for ProXL, xiVIEW and PRIDE

* **xiVIEW on this computer:** **Open in xiVIEW** in `sage-gui` (or `sage-gui --xiview <results folder>`) shows a search's crosslinks in the Rappsilber Laboratory's [xiVIEW](https://github.com/Rappsilber-Laboratory/xiview) in your web browser, with nothing uploaded and no database or Python to install. `sage-gui` serves xiVIEW locally and answers its data requests from the results folder, in the form of the PRIDE crosslinking API. All of xiVIEW works (network, matrix, circular and 3D structure views, filters, and annotated spectra in xiSPEC) at XNova's FDR of 1%, 5% or 10%, with the matches the reports accept there (target-target, both q-values; no decoys). Multivalent species are drawn dash-dotted and can be coloured by species, and timsTOF spectra are shown too.
* **ProXL:** `crosslinks_proXL.xml`, valid against the ProXL XML schema, with XNova's crosslink q-value, PSM q-value, hyperscore and delta-next score as filterable annotations (by default both q-values at 1%), the linker (mass, stubs, reactive ends), modifications, protein sequences, and scan numbers as ProXL's reader counts them. Upload it to [ProXL](https://proxl-ms.org/) with the FASTA and the mzML files.
* **CSM report:** `crosslinks_CSMs.csv`, the crosslink-spectrum matches accepted at 5% FDR as a table to read, like MS Annika's and xiSEARCH's: confidence (High: CSM and crosslink q-values both at 1%, Medium: at 5%), each crosslink in its proteins (`RPAB5_YEAST:K59-RPB2_YEAST:K813`), the spectrum (with the precursor's m/z, the calculated m/z and the m/z the file records; for timsTOF, its 1/K0, CCS and the start, end and FWHM of its ion mobility peak), and each peptide in columns of its own, `A`, `B` and, for multivalent species, `C` and on. See [CROSSLINKING.md](../CROSSLINKING.md#csm-report).
* **Unique-crosslink report:** `crosslinks_unique.csv`, one row per unique crosslink, with how many CSMs it has at 1% and 5% FDR, its charges and runs, its calculated mass and m/z at each charge (and, for timsTOF, its 1/K0 and CCS at each charge), and its best CSM. Its High rows are the unique crosslinks the log and `sage-gui` count at 1% FDR; the CSM count is the rows of `crosslinks_FDRfiltered.sage.tsv`, and both are also given by kind (two-peptide crosslinks, inter-protein among them, loop-links, multivalent species). See [CROSSLINKING.md](../CROSSLINKING.md#unique-crosslink-report).
* **Crosslinked proteins:** `xlinkProtein_1pctFDR.fasta`, `xlinkProtein_5pctFDR.fasta` and `xlinkProtein_10pctFDR.fasta`, the proteins of the crosslinks at 1%, 5% and 10% FDR, copied whole from the search's FASTA: a database of only the crosslinked proteins, at whichever FDR you use the results. See [CROSSLINKING.md](../CROSSLINKING.md#crosslinked-proteins-as-fasta-files).
* **xiVIEW servers and PRIDE:** `crosslinks.mzid` (mzIdentML 1.3 with the PSI crosslinking extension, as PRIDE expects for crosslinking submissions; the accepted matches pass, the decoys are flagged) and `crosslinks_xiView.csv` (the accepted two-peptide matches, no decoys).

See [CROSSLINKING.md](../CROSSLINKING.md) for every option and output, and its [Limitations](../CROSSLINKING.md#limitations) section for what has been validated so far.

### New versions and usage statistics, if you agree

When `sage-gui` starts, at most once a day, it can look for a new XNova version and show it next to the version number at the right end of the toolbar; a click shows the first paragraph of its release notes and opens its release page. It asks only if you agree: the first start of each version asks you to choose between **Check for new versions** and **Don't check for new versions while I use XNova x.y.z** (nothing is sent before you press OK). A "don't" holds for that version, and the next version you install asks again; you can change the choice on the Files tab, under Programs. The check is one HTTPS request, `GET https://api.github.com/repos/xLinkKnight/XNova/releases/latest`, carrying XNova's version number (`User-Agent: XNova/x.y.z (sage-gui)`) and nothing about your searches or files, through a proxy only if the `HTTPS_PROXY`, `HTTP_PROXY` or `ALL_PROXY` environment variable names one. Nothing is downloaded or installed. The choice and the last check are kept in `%APPDATA%\sage-gui\update-check.json`. `sage.exe` never checks.

Sage's anonymous usage statistics are off unless you tick **send anonymous usage statistics to the Sage developers** (Files tab, under Programs), or run `sage.exe --send-usage-statistics`. Then, after each search, `sage.exe` sends Sage's developers one report (JSON, to `https://telemetry.lazear.org/sage`): the version, the database size (peptides and fragments), the numbers of files and spectra, the run time, whether LFQ, TMT or Parquet output is used, and the operating system, memory and CPU count. No file names, sequences, results or other settings are sent. Up to XNova 2.5.0 the report was sent unless switched off.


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

<!-- pager -->
← [Raw-data viewer](raw-data-viewer.md) · [Guide](README.md) · [Benchmarks](benchmark.md) →
<!-- /pager -->
