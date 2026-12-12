# Crosslinking (XL-MS) searches

Sage can search for chemically crosslinked peptides. Add a `crosslink` block to
the usual JSON configuration to enable it; omit it and Sage behaves exactly as
before. Two strategies are used, chosen by the reagent:

* **MS-cleavable** reagents (**DSSO**, **DSBU**, **DSAU**, **DSPU**, **cliXlink**): `"crosslink": {"reagent": "dsso"}`.
  Recommended for proteome-scale work - see [Cleavable linkers](#ms-cleavable-linkers-dsso-dsbu-dsau-dspu-clixlink).
* **Non-cleavable** reagents (DSS, BS3, DSG, BS2G, PhoX, TBDSPP, custom): the default.
* **Zero-length / heterobifunctional** reagents (**EDC**, **DMTMM**, **SDA**, the
  enzyme **TG2**, custom `site1`/`site2`): ends that react with different groups - see
  [Heterobifunctional and zero-length reagents](#heterobifunctional-and-zero-length-reagents-edc-dmtmm-sda-tg2).
* **Disulfide bonds** (`"reagent": "disulfide"`): cysteine to cysteine, searched as
  non-cleavable with the ions of a broken bond, or from the peptides ETD releases - see
  [Disulfide bonds](#disulfide-bonds).

```json
{
  "database": {
    "fasta": "proteins.fasta",
    "enzyme": { "missed_cleavages": 2, "min_len": 6, "max_len": 40 },
    "generate_decoys": true
  },
  "precursor_tol": { "ppm": [-10, 10] },
  "fragment_tol":  { "ppm": [-10, 10] },
  "precursor_charge": [3, 6],
  "deisotope": true,
  "crosslink": {}
}
```

`"crosslink": {}` means DSS/BS3 on lysine and protein N-termini. All options:

| key | default | meaning |
|---|---|---|
| `reagent` | none | preset: `dss`, `bs3`, `dsg`, `bs2g`, `dsso`, `dsbu`, `dsau`, `dspu`, `clixlink`, `phox`, `tbdspp`, `edc`, `dmtmm`, `sda`, `tg2`, `disulfide`. Sets the linker mass (and stub masses for cleavable reagents, sites for EDC/DMTMM/SDA/TG2, cysteines for a disulfide, and the diagnostic ions) |
| `mass` | `138.06808` | custom reagents only (not with `reagent`): mass added to the *pair* of peptides; may be negative down to -20 for zero-length couplings (-18.010565) |
| `cleavable` | none | MS-cleavable stub masses: `{"short": .., "long": .., "alt": [..]}`; `short + long` must equal the linker mass. An asymmetric linker adds its second arm as `"other": {"short": .., "long": .., "alt": [..]}`; then each arm's short stub + the other arm's long stub must equal the linker mass. Required for custom cleavable reagents; with a cleavable preset it replaces the preset stubs |
| `backend` | `"cpu"` | non-cleavable search algorithm / hardware: `cpu`, `reflect`, `gpu`, `auto` - see [Choosing a backend](#choosing-a-backend) |
| `chain_survivors` | `20000` | `reflect`/`gpu` only: peptides kept per spectrum after the per-chain filter (best by chain score) |
| `min_linked_peaks` | `2` | matched fragment ions that carry the linker required on *each* chain, reported as `linked_a` / `linked_b`. Non-cleavable: ions that contain the link site (loop-links: both sites). Cleavable loop-links: stub-carrying ions inside the opened ring. They are the only direct evidence of the link; without them a correct peptide with any modification of about the linker's mass passes as a loop-link, and a strong peptide with a barely matched partner as a crosslink. `0` turns the check off |
| `linear_search` | `true` | also run an ordinary linear peptide search first, written to `results.sage.tsv`, `peptides.sage.tsv` and `proteins.sage.tsv` (plus the usual LFQ/TMT tables, `.pin` and HTML report when enabled). It uses the crosslink search's database settings, e.g. `peptide_min_mass` 350 Da. `false` skips it |
| `linear_proteins` | `false` | with `linear_search`: search for crosslinks only among the proteins the linear search finds, see [Narrowing a proteome to the linear search's proteins](#narrowing-a-proteome-to-the-linear-searchs-proteins) |
| `linear_protein_fdr` | `0.01` | `linear_proteins`: the PSM and peptide q-value a peptide needs to bring its proteins |
| `skip_linear_spectra` | `false` | with `linear_search`: search for crosslinks only the spectra the linear search does not explain, see [Leaving out the spectra a linear peptide explains](#leaving-out-the-spectra-a-linear-peptide-explains) |
| `linear_spectrum_fdr` | `0.01` | `skip_linear_spectra`: the PSM q-value at which a linear match explains its spectrum |
| `diagnostic_ions` | the reagent's | the crosslinker's diagnostic ions, each `{"name": .., "mass": .., "kind": "ion" or "partner", "bonus": .., "description": ..}`; `[]` for none. See [Diagnostic ions](#diagnostic-ions) |
| `diagnostic_scoring` | `true` | add the `bonus` of each diagnostic ion found to its match's FDR score (by default only IM-NH3 of DSS/BS3/DSG/BS2G, 4, and K+thiol-NH3 of DSSO/cliXlink, 3, have one) |
| `require_complete_doublets` | `false` | cleavable only: require a doublet (two stub peaks) of *both* peptides. Default: a doublet of one peptide; the partner's mass follows from the precursor, and its stub peaks are counted in `stub_peaks` but not required (asymmetric linkers: one stub peak of the partner's own arm is) |
| `precursor_window` | `true` | learn each run's precursor mass error from the confident matches of a first pass and accept only matches within the central 99% of it, see [FDR](#fdr-of-crosslink-searches). `false`: one pass, the whole precursor tolerance |
| `retention_time` | `true` | after the FDR, check each two-peptide match's retention time against a model of the pair's retention time learned from the confident pairs; a match more than 5 robust standard deviations off keeps its row with q = 1, see [FDR](#fdr-of-crosslink-searches). `false`: no check |
| `precursors` | `"ms1"` | the precursors each MS2 spectrum is searched at, see [Precursors](#precursors): `ms1` the instrument's and those XNova finds in the MS1 scans; `instrument` the instrument's only; `file` the instrument's and those of `precursor_lists` |
| `precursor_lists` | none | `precursors` `"file"`: another program's lists (PepPre, Crux Bullseye, or a table), as files or folders |
| `residues` | `"K"` | residues the linker reacts with (e.g. `"KST"`); a `disulfide` always links C |
| `protein_nterm` | `true` | allow linking the protein N-terminal amine (never a `disulfide`) |
| `site1`, `site2` | none | heterobifunctional chemistry, set both: what each end reacts with, as residue letters plus `[` (protein N-terminus) and `]` (protein C-terminus). Replaces `residues` / `protein_nterm`; overrides a reagent's sites |
| `allow_cterm_residue` | `false` | allow linking a peptide's C-terminal residue when it is not the protein C-terminus (a `disulfide` always may: it blocks no protease) |
| `cleaved_disulfide_ions` | `true` | `disulfide`: also match each peptide's fragments whose cysteine lost its partner (a thiol, thioaldehyde, persulfide or dehydroalanine; pLink-SS's pb and py ions), see [Disulfide bonds](#disulfide-bonds) |
| `disulfide_etd` | `false` | `disulfide`, **ETD or EThcD spectra only**: find each pair from the two peptides ETD releases when it breaks the bond, see [ETD and EThcD](#etd-and-ethcd-the-released-peptides) |
| `fragment_isotopes` | on for `disulfide`, else off | also match a heavy fragment at the isotope peaks its envelope makes about as tall as its monoisotopic peak, or taller, see [Heavy fragments](#heavy-fragments-their-isotope-peaks) |
| `favor_lysine` | `true` | when a K (or the free protein N-terminus) and an S, T or Y explain a spectrum equally well, link the K, see [Ties between link sites](#ties-between-link-sites). `false`: the residue nearer the peptide's N-terminus |
| `loop_links` | `true` | also search loop-links (both ends of the linker on one peptide) |
| `multivalent` | off | also search species held together by 2 up to this many linkers (`2`–`4`), see [Multivalent crosslinks](#multivalent-crosslinks). Non-cleavable and MS-cleavable linkers; the search space grows steeply, so use it with small protein sets |
| `candidates` | `30` | linear "seed" peptides per spectrum used to find partners |
| `min_chain_peaks` | `3` | minimum matched fragments required on *each* peptide |

Output: `crosslinks.sage.tsv` (+ `results.json`): every candidate match, one per
spectrum, targets and decoys, with their q-values (decoys are needed to estimate
the FDR, and for viewers that filter themselves). `crosslinks_FDRfiltered.sage.tsv`
has the same columns but only the accepted results: target-target matches with
both `spectrum_q` <= 0.01 and `crosslink_q` <= 0.01, so that the unique
crosslinks counted from it are at 1% FDR too (see
[FDR of crosslink searches](#fdr-of-crosslink-searches)); the log and sage-gui
give its CSMs (its rows) and unique crosslinks, split into two-peptide
crosslinks (of them inter-protein), loop-links and multivalent species.
`crosslinks_CSMs.csv` is a report to read: the target matches accepted at 5%
FDR, one row per CSM, each peptide in columns of its own (see
[CSM report](#csm-report)); `crosslinks_unique.csv` has one row per unique
crosslink (see [Unique-crosslink report](#unique-crosslink-report)). Their
`High` rows are the matches and crosslinks the log counts at 1%. A linear peptide search of the same
spectra also runs first (`"linear_search"`, on unless set to `false`) and writes the usual bottom-up
results: `results.sage.tsv` (PSMs), `peptides.sage.tsv` (peptides at 1% FDR) and `proteins.sage.tsv`
(their protein groups, each with its `protein_group_q`), plus the LFQ/TMT tables and HTML report when
enabled. Protein groups are not cut at 1%: Sage's picked protein FDR cannot go below 1 / (number of
protein groups), about 0.08 for a 13-protein complex. Run as normal: `sage config.json`.

### Narrowing a proteome to the linear search's proteins

```json
"crosslink": { "reagent": "dsso", "linear_proteins": true }
```

A crosslink search tries pairs of peptides, so its cost grows far faster than
the database. Against a whole-organism proteome, most proteins in the FASTA
are not in the sample. With `"linear_proteins": true` (sage-gui: Crosslinking >
Proteins for crosslinks), the linear search runs on every spectrum file
first and its results are written as usual; then every protein with a target
peptide at 1% FDR (`linear_protein_fdr`, PSM and peptide q-value) makes the
crosslink search's database, and the crosslink search runs on every file in
it. A peptide shared by several proteins brings them all.

* `LinearProteins.fasta` holds those proteins, their FASTA records copied as
  they were (headers included), each once: a protein repeated in the FASTA, or
  in both crosslink databases, is written and searched once.
* Decoys are made from the narrowed proteins as usual; with decoys from the
  FASTA, each kept protein keeps its decoy.
* The log gives how many proteins were kept, of how many, and the size of the
  new database; the crosslink FDR is over that database.
* Each spectrum file is read twice (once per search): the crosslink database
  is known only once every file has been searched linearly.
* A crosslink of a protein that shows no linear peptide at the cutoff is not
  found. If the linear search finds no peptide at all, the whole database is
  searched and the log says so.
* It works with two crosslink databases (each kept protein keeps its database).

### Leaving out the spectra a linear peptide explains

```json
"crosslink": { "reagent": "dsso", "skip_linear_spectra": true }
```

With `"skip_linear_spectra": true` (sage-gui: Crosslinking > Spectra for
crosslinks), the linear search runs on every spectrum file first, and the
crosslink search then leaves out every MS2 spectrum whose best linear match
(rank 1) is a target peptide at 1% FDR (`linear_spectrum_fdr`): a spectrum a
linear peptide explains is taken not to be a crosslink. It works on its own or
with `linear_proteins`; each spectrum file is read twice.

* The log says how many spectra are left out, and each batch's crosslink search
  line how many of its spectra (`40 with a linear match left out`).
* How much faster the crosslink search gets depends on the share of spectra the
  linear search identifies, and on how long those spectra take to search.
* A crosslink spectrum that a linear peptide also explains is not searched for
  crosslinks: one of the linear search's false matches at 1% FDR, or a
  chimeric spectrum of a linear peptide and a crosslink. A stricter
  `linear_spectrum_fdr` (e.g. 0.001) leaves fewer of them out.

On four Pol II timsTOF runs (searched against 131 proteins), 17,284 of the
697,599 MS2 spectra (2.5%) had a linear match at 1% FDR. Leaving them out did
not make the crosslink search measurably faster; 3 of the 1,193 crosslink-spectrum
matches at 1% FDR of the full search were among them (each crosslink scored far
above its spectrum's linear match: hyperscore 155, 140 and 75 against 23, 22
and 17), which cost one crosslink near the 1% cutoff. The filter pays where the
linear search identifies a large share of the spectra.

## Saved crosslinkers and modifications (sage-gui)

In `sage-gui`, crosslinkers and modifications can be saved under a name and
used again in later searches.

* **Crosslinking tab, Saved crosslinkers.** Set the reagent up as usual: a
  preset, or *Custom mass* with its linker mass, MS-cleavable or not, stub
  masses, and reactive residues or Site 1 / Site 2. Then type a name next to
  *Save the current crosslinker as* and click **Save**. Saved crosslinkers are
  listed in a table and at the end of the **Reagent** menu, which shows the
  name while that crosslinker is set up.
  * **Use** sets it up for the search. The search settings (backend, peaks,
    loop-links, ...) stay as they are. **Favor K** (see
    [Ties between link sites](#ties-between-link-sites)) is saved with each
    crosslinker, so one chemistry can be kept both ways under two names.
  * **Edit** sets it up above, so you can change it with the usual controls
    and rename it. **Save changes** replaces the saved crosslinker; **Cancel**
    keeps it as it was and restores the reagent from before.
  * **Delete** asks once more before removing it.
* **Modifications tab, Saved modifications.** **Save...** on a row of the
  modifications table saves it under a name. The name is suggested from its
  Unimod record, e.g. `Oxidation (M)`. The saved entry keeps the type,
  target, mass shift, maximum per peptide and ProForma name.
  * **Add**, or the *Add saved modification...* menu, adds it to the search.
  * **Edit** changes it in place, then **Save** or **Cancel**.
  * **Delete** asks once more before removing it.

Both lists are kept on this computer in `%APPDATA%\sage-gui\library.json`,
apart from the search settings. The file is written as soon as something is
saved, edited or deleted, and can be copied to another computer. A saved
crosslinker is written like the `crosslink` settings above (`mass`, `cleavable`,
`residues` / `protein_nterm` or `site1` / `site2`, and `favor_lysine` when it
is off), with a `name`. The name is
not part of the search settings: Sage runs a saved crosslinker as a custom
reagent with its mass, stubs and sites, and the exports call it `custom`.

## Ties between link sites

A peptide with a K and an S, T or Y near it can often be linked at either: when
the spectrum has no fragment ion between the two residues, both sites explain it
exactly as well, with the same score. NHS esters (DSS, BS3, DSSO, DSBU, PhoX,
...) react mostly with amines, the K's and the protein N-terminus, and only
weakly with the hydroxyls of S, T and Y. So by default (`favor_lysine`, **Favor
K** in sage-gui) such a tie goes to the K. Without it, the residue nearer the
peptide's N-terminus is taken, often an S, T or Y before the K.

- Only ties change. No score does, and a site whose ions explain the spectrum
  better is kept, S, T and Y included. So every spectrum keeps its peptides,
  score and spectrum q-value. The crosslink q-value can move a little: it is
  counted per peptide pair and sites, and site variants of one pair now merge.
- It applies to every search: two peptides, loop-links, MS-cleavable linkers and
  multivalent species. It acts at linker ends that react with K and with S, T or
  Y (`residues` `"KSTY"`, or a site like SDA's `KSTY[`), and nowhere else: K-only
  residues have nothing to choose between, EDC's and DMTMM's amine end neither,
  and SDA's carbene end, which takes any residue, has no preference.
- On two HEK293T BS3 runs of Cao et al. 2026 (PXD071417) searched with `KSTY`
  and `min_linked_peaks` 0, a fifth of the CSMs at 1% FDR had such a tie. With
  the ties settled on the K, XNova placed 6 points more of pLink 3's CSMs
  (pLink searched K only) at pLink's sites: 26.5% to 32.6% at 1%. The same
  CSMs passed, and the share with an S, T or Y end fell from 29% to 11%. With
  `min_linked_peaks` 2 a tenth of the CSMs had a tie.
- Turn it off to see the sites exactly as the search order gives them, or for a
  linker whose S, T or Y reactions should count as equal.

## Precursors

The instrument records one precursor per MS2 scan, picked while it acquires.
For heavy, highly charged crosslinked peptides that pick is often off: the
monoisotopic peak is small and it takes the second or third isotope peak, the
charge is wrong, or another ion was isolated with the chosen one and is what
fragmented. On two HEK293T BS3 runs, 30% of pLink 3's crosslink-spectrum matches
used such a precursor, found by its pParse. So XNova searches more precursors
per spectrum (`precursors`, **Precursors** on sage-gui's Crosslinking tab). Each
spectrum keeps its best match, and the `precursor` column of
`crosslinks.sage.tsv` says which precursor that explains (0 = the instrument's).

- **`ms1`** (the default): XNova's own finder.
  - For each MS2 scan it takes the MS1 peaks inside the isolation window, in
    the MS1 scan the instrument names and the next one, and follows isotope
    envelopes there at charges 2 to 8. On FAIMS runs the next one is the next
    MS1 scan at the same compensation voltage: the scans in between are the
    other voltages', which pass other ions.
  - It fits each envelope to the averagine pattern of its mass to place its
    monoisotopic peak, and searches up to 3 of the strongest besides the
    instrument's own.
  - Thermo `.raw` and mzML files. Bruker `.d` files keep the instrument's
    precursor (below), and MGF files, which have no MS1 scans, too.
  - Bruker `.d` files: on the Pol II DSSO runs, the finder at each precursor's
    ion mobility (MS1 peaks within 2.5% of its 1/K0, envelopes of its own ion
    only) gave 1,367 crosslink-spectrum matches at 1% instead of 1,206 (no
    entrapment twin among them), but 271 unique crosslinks instead of 285 (the
    20 lost had crosslink q 1-2%). It took 45% more time and three times the
    memory, to read the MS1 frames. Taking every envelope in the window
    instead, 78% of them other ions, raised the FDR thresholds so far that the
    crosslinks at 1% fell to 361. With PhoX, a non-cleavable crosslinker
    (PXD018189: a five-protein mix and a HeLa lysate on a timsTOF Pro), every
    envelope did not break the search, but the finder added no unique
    crosslinks either: 13-20% more crosslink-spectrum matches at 1% at the same
    false share, unique crosslinks within 3% of the instrument search's, for
    1.7-2.8 times the time. So it is off for `.d` files.
  - Bruker `.d` files, precursors without a monoisotopic m/z or charge (3-11%
    in the Pol II runs): they are searched at the charges their ion mobility
    allows. A charge is left out where the run's precursors of that charge form
    a mobility band at that m/z (median and robust spread of 1/K0 per 50 Th)
    and this one lies more than three spreads from it. The log counts them,
    for example
    `- precursors without a charge (Bruker .d): 5,264 of 155,268 MS2 spectra; ...`.
    This also applies with `file`.
  - The log counts them, for example
    `- precursors from MS1 scans: 141,271 more for 76,227 of 113,956 MS2 spectra (194 ms)`.
- **`instrument`**: the instrument's precursor only. The fastest.
- **`file`**: the instrument's and those another program lists, in
  `precursor_lists` (files, or folders: every `.tsv`, `.csv` and `.ms2` file in
  them and their subfolders).
  - PepPre: `PepPreIsolated -f tsv` writes one `<run>.precursor.tsv` per
    spectrum file. Give `precursor_lists` its output folder.
  - Crux Bullseye: `bullseye.pid.ms2` (its `.no-pid.ms2` is left out). Put each
    in a folder named after its run (`E5_BS3_DDA\bullseye.pid.ms2`), or rename
    it `E5_BS3_DDA.pid.ms2`.
  - Any table with a header and the columns `file`, `scan`, `mz` and `charge`
    (tab- or comma-separated), or `scan`, `mz` and `z` for one run, named
    after it.
  - A list without a `file` column belongs to the spectrum file its own name
    starts with, or else to the one its folder is named after. Scans are
    matched by scan number (Thermo `.raw` and mzML). Files in a folder that are
    not lists, or match no spectrum file, are left out with a line in the log.

On the two HEK293T BS3 runs of Cao et al. 2026 (PXD071417), with
`min_linked_peaks` 0 and residues K, against pLink 3's crosslink-spectrum
matches (CSMs) and an entrapment of shuffled twin proteins for the false share:

| `precursors` | pLink's CSMs found at 1% FDR | true CSMs at 1% (false share) | crosslink search |
|---|---|---|---|
| `instrument` | 37.5% | 3,294 (0.24%) | 10 min |
| `ms1` | 46.3% | 4,111 (0.34%) | 26 min |
| `file`, PepPre's lists | 47.1% | 4,157 (0.29%) | 29 min, and PepPre's own 6 min per file |
| `file`, Bullseye's lists | 41.0% | 3,635 (0.16%) | 14 min, and Bullseye's own |
| pLink's own precursors, for reference | 48.6% | | |

The MS-cleavable search (DSSO, DSBU, ...) searches the added precursors the
same way. On the two synthetic DSSO libraries of the FDR tests (Beveridge et
al. 2020, PXD014337; Matzinger et al. 2022, PXD029252), where every true
crosslink is known, `ms1` against `instrument` at 1% (CSM and crosslink q):

| library | CSMs | true FDR (strict / lenient) | unique links (false) |
|---|---|---|---|
| Cas9, `instrument` | 695 | 1.29% / 0.86% | 140 (6) |
| Cas9, `ms1` | 1,455 | 0.89% / 0.62% | 163 (6) |
| ribosome, `instrument` | 1,587 | 8.32% / 0.95% | 509 (44) |
| ribosome, `ms1` | 3,141 | 7.90% / 0.76% | 538 (49) |

(The ribosome library's strict count includes its one-residue-off peptides,
the same with and without the finder.)

## Required database settings

* **`enzyme.missed_cleavages` must be >= 1 (typically 2).** A crosslinked lysine
  blocks trypsin, so linked peptides contain an *internal* K. Sage's default
  enzyme allows 0 missed cleavages; Sage warns if you leave it that way.
* `database.prefilter` is rejected (partners rarely identify as linear peptides).
* `peptide_min_mass` defaults to 350 Da in crosslink mode (500 Da otherwise) so
  small partner peptides are kept.
* Several enzymes can be combined (co-digestion, e.g. trypsin + Asp-N, common in
  XL-MS): `"enzyme": {"missed_cleavages": 2, "enzymes": ["trypsin", "asp-n"]}`.
  Peptides are cut wherever any listed enzyme cleaves. Names: `trypsin`,
  `trypsin/p`, `lys-c`, `lys-n`, `arg-c`, `asp-n`, `glu-c`, `chymotrypsin`,
  `chymotrypsin-high`, `proalanase`; a custom rule
  `{"cleave_at": "DE", "restrict": "P", "c_terminal": true}` may be listed too.
  The C-terminal-residue rule (`allow_cterm_residue`) assumes enzymes that cut
  *after* the linked residue; with only N-terminal cutters (Asp-N, Lys-N) consider
  setting `allow_cterm_residue: true`.

## Two databases: crosslinks only between them

For complex crosslink searches, e.g. the interface between two complexes or a
bait and its candidate partners, give two FASTA files instead of `fasta`:

```json
"database": {
  "crosslink_databases": {
    "database_1": "C:/db/complex1.fasta",
    "database_2": "C:/db/complex2.fasta"
  }
}
```

* **Linear peptides** are searched in both files as one database (identical
  proteins once), as with one FASTA, including LFQ, TMT, SILAC and labelled
  proteins.
* **Crosslinks** are searched only between a peptide of a Database 1 protein and
  a peptide of a Database 2 protein. Pairs within one database are never scored,
  so they take no part in the FDR, and the search is faster. A peptide of
  proteins in both files counts as either side (so it can also link to itself).
* **Loop-links** (both ends on one peptide) are not searched.
* **Multivalent crosslinks:** a species is searched if at least one of its links
  joins Database 1 to Database 2; its other links may stay within one database
  (e.g. two subunits of complex 1 linked to each other, one of them also to
  complex 2).
* Decoys come from the same database as their target, so the target-decoy
  competition is restricted in the same way.
* `crosslinks.sage.tsv` gets `database_a` / `database_b` columns: `1`, `2` or
  `1+2`.
* With `crosslink_databases` set, `fasta` is ignored (a warning is logged when
  both are given). In `sage-gui`: Files tab → Two-database crosslink search;
  setting either file greys out the FASTA field.

## Heterobifunctional and zero-length reagents (EDC, DMTMM, SDA, TG2)

```json
"crosslink": { "reagent": "edc" }
```

EDC and DMTMM couple a primary amine to a carboxyl directly, forming an amide
bond and releasing one water: the linker mass is **-18.010565 Da** and nothing
of the reagent remains. The two ends react with different groups:

| | reacts with | spec |
|---|---|---|
| `site1` | Lys, protein N-terminus (amines) | `"K["` |
| `site2` | Asp, Glu, protein C-terminus (carboxyls) | `"DE]"` |

Every reported link joins a `site1` group to a `site2` group (K-D, K-E,
N-term-E, ...); K-K or D-E pairs are never formed. The same holds for loop-links
and for every backend. The protein C-terminal carboxyl is modelled on the last
residue (every y-ion contains it), as the N-terminal amine is on the first.

Any other two-group chemistry is a custom reagent with both sites, e.g. a
hypothetical amine-to-sulfhydryl linker:

```json
"crosslink": { "mass": 96.02113, "site1": "K[", "site2": "C" }
```

Explicit `site1`/`site2` may also be combined with `"reagent": "edc"` to narrow
or extend its chemistry (e.g. `"site1": "KST["`).

**SDA** (succinimidyl 4,4'-azipentanoate, and sulfo-SDA) is a photo-crosslinker:
its NHS ester takes an amine first, then UV light turns its diazirine into a
carbene that reacts with any residue nearby. The linker mass is **82.04186 Da**
(C5H6O; XLMOD:02134), not MS-cleavable, and its two ends are

| | reacts with | spec |
|---|---|---|
| `site1` | Lys, Ser, Thr, Tyr, protein N-terminus (NHS ester) | `"KSTY["` |
| `site2` | any residue (carbene) | `"ACDEFGHIKLMNPQRSTVWY"` |

Every residue of a peptide is then a candidate link site, so an SDA search tries
far more placements than an NHS-ester one and takes longer. A residue with a
static modification (carbamidomethyl C) is not linked; there is no warning for
it on the carbene end.

**TG2** (`"reagent": "tg2"`, transglutaminase 2 or tissue transglutaminase) is
an enzyme: it joins a lysine's side-chain amine to a glutamine's side-chain
amide, an ε-(γ-glutamyl)lysine isopeptide bond, and releases ammonia. The
"linker" mass is **-17.026549 Da** (NH3); nothing is added, so ProForma writes
it as `Formula:H-3N-1`. Every link is a lysine (`site1`, `"K"`) to a glutamine
(`site2`, `"Q"`). Transglutaminases also deamidate glutamine to glutamic acid
(+0.984 Da) where water takes the place of the amine; add deamidation of Q as a
variable modification to see those peptides. Its diagnostic ions (see
[Diagnostic ions](#diagnostic-ions)) are the immonium ion of the linked
residue pair, C10H18N3O2+ at m/z 212.1394, and its NH3 loss at 195.1128; and,
as the isopeptide bond can break in the collision cell, the lysine peptide
whole and the glutamine peptide less NH3 (Schopfer, Onder & Lockridge, PLoS
ONE 2021, doi:10.1371/journal.pone.0254450).

## Non-cleavable phosphonate linkers (PhoX, TBDSPP)

```json
"crosslink": { "reagent": "phox" }
```

**PhoX** (DSPP, disuccinimidyl phenyl phosphonic acid; XLMOD:02258) is an NHS
ester at each end of a phenyl ring that carries a phosphonic acid, so
crosslinked peptides can be enriched by IMAC (Steigenberger et al., ACS Central
Science 2019). **TBDSPP** (tert-butyl disuccinimidyl phenyl phosphonate,
tBu-PhoX) is PhoX with its phosphonate masked by tert-butyl groups so that it
enters cells (Jiang et al., Angew. Chem. 2022, doi:10.1002/anie.202113937). The
TFA step before IMAC removes them and leaves PhoX's crosslink, so both presets add
**209.97181 Da** (C8H3O5P; Unimod's "Xlink:DSPP[210]", UNIMOD:2058). Neither is
MS-cleavable.

## Disulfide bonds

```json
"crosslink": { "reagent": "disulfide" }
```

A disulfide bond joins two cysteines by their sulfur atoms and loses two
hydrogens: **-2.01565 Da** (H-2), with no linker atoms (ProForma
`Formula:H-2`). The preset always links a cysteine to a cysteine, whatever
`residues` and `protein_nterm` say, and never a terminus; a cysteine may be a
peptide's last residue, as a disulfide blocks no protease. Loop-links are
bonds within one peptide (CxxC motifs), and the multivalent search finds two or
three peptides joined by two bonds, such as an antibody's hinge: two copies of
one peptide joined twice (`"multivalent": 2`).

Only peptides with a cysteine that can link take part in the seed search (most
peptides have none, and would take the seats of those that do), and heavy
fragments are matched at their isotope peaks too (see
[Heavy fragments](#heavy-fragments-their-isotope-peaks)).

**Sample preparation** (Lu et al., Nat Methods 2015, pLink-SS; Liu et al., Mol
Cell Proteomics 2014, SlinkS; Dong et al., J Proteome Res 2021, NISTmAb):
- Do not reduce. Block the free cysteines (N-ethylmaleimide, or iodoacetamide)
  and search the block as a **variable** modification on C. A fixed
  modification on C leaves no cysteine to link; sage.exe warns about it.
- Digest at pH 6.5 or below, or with pepsin at low pH, so that the bonds do
  not reshuffle; disulfide-rich proteins digest better with a second protease
  (Glu-C, Asp-N).

**Search settings.** Disulfide-linked species are often large: NIST's native
NISTmAb species range from a 19-residue peptide bonded to `CK` to a 61-residue,
6.4 kDa peptide bonded to a 14-residue one (7.9 kDa), at charges 3 to 8. On
NISTmAb these settings found the most (see the results below):
- peptides of 2 to 80 residues, 200 to 8,000 Da, up to 3 missed cleavages
  (sage.exe sets `peptide_min_mass` to 200 Da for disulfides when it is not set,
  350 Da for other reagents);
- precursor charges 2 to 8 and isotope errors -1 to 1: the instrument often
  records a heavier isotope of these species, and XNova's MS1 finder often puts
  their monoisotopic peak one too low;
- fragment charges up to 4 (`max_fragment_charge`): some precursors were
  recorded at charges up to 14, and fragments tried at every charge below
  that let long random pairs match nearly every peak.

### HCD and CID: non-cleavable

HCD and CID seldom break a disulfide. Most fragments keep the bond and carry
the other peptide (71% of the product-ion intensity in NIST's spectra), and
that is how the search finds a pair, as for any non-cleavable linker. When the
bond does break, it leaves its two cysteines as

| bond broken | one cysteine | the other |
|---|---|---|
| S-S | thiol (+0) | thioaldehyde (-2.01565 Da) |
| C-S | persulfide (+31.97207 Da) | dehydroalanine (-33.98772 Da) |

The peptides released whole in these forms (pLink-SS's p ions) are the preset's
diagnostic ions `P`, `P-2H`, `P+S` and `P-H2S`, shown in the `diagnostic_ions`
column and the annotated spectra, and not scored. No low-mass ion is known to
mark a disulfide.

`cleaved_disulfide_ions` also matches each peptide's fragments that hold its
cysteine in one of these forms, without the partner (pLink-SS's pb and py
ions), at their monoisotopic peak, counted with its other matched ions; a
loop-link's ring, once open, gives fragments that hold one cysteine. None is
required, and the linked ions (`min_linked_peaks`) are still the intact ones.
**It is off by default**: these ions are weak (1-5% of the product-ion intensity
in NIST's spectra), and on NISTmAb they cost crosslink matches (below; 13% and
18% more when they were also matched at their isotope peaks). On the Lumos runs
they did find one bond the default misses, CH1 (20 matches): its 7.9 kDa species
links a 14-residue peptide to a 6.4 kDa one, whose intact fragments are too
heavy to match well, while the short peptide's own fragments are light. Scoring
the released peptides instead, with a bonus of 3 each, was worse too (450
against 503 matches on the Q Exactive runs, and 3 entrapment matches against 1).

### Results on NISTmAb

PRIDE PXD023358 (Dong et al. 2021): non-reduced NISTmAb, one run of each tryptic
digestion time (15 minutes, 2 hours, 18 hours) on two instruments.
- **Orbitrap Fusion Lumos** (2018; free cysteines blocked with NEM; HCD 24, MS2
  at 30,000 resolution): 184,857 MS2 spectra.
- **Q Exactive** (2014; IAA without reduction; HCD 24, MS2 at 17,500 resolution
  and often only 20 to 100 centroids): 104,223 MS2 spectra.

The FASTA held NIST's heavy chain, light chain and porcine trypsin, and ten
shuffled twins of each (entrapment: a match to a twin is false). Settings as
above; the cysteine block and Met oxidation variable. Crosslink-spectrum
matches at 1% FDR (CSM and crosslink q-values):

| | Lumos | Q Exactive |
|---|---|---|
| without isotope peaks (`"fragment_isotopes": false`) | 1,438 | 48 |
| heavy fragments at their isotope peaks (the default) | **3,353** | **503** |
| ... and `cleaved_disulfide_ions` | 3,163 | 382 |
| entrapment matches, default | 0 | 1 |
| scans NIST annotated too, and on which it gave the same peptides | 1,799, 99.4% | 273, 98.5% |

- **Native bonds found:** on the Lumos runs four of the five NIST annotated
  there (VH, CH2, CH3, CL); on the Q Exactive runs the same four and the hinge,
  as two copies of its peptide joined twice (C229-C229' and C232-C232'). Also
  found, on both, bonds between other cysteines that NIST reports as reshuffled
  in these samples (55 matches on the older Q Exactive runs, 5 on the Lumos
  runs).
- **Missed:** CH1, whose species weighs 7.9 kDa (83 of NIST's scans of the
  Lumos runs; with `cleaved_disulfide_ions`, 20 matches), and the bond between
  the heavy and the light chain (2).
- **Time:** the crosslink search took 456 s for the three Lumos runs and 103 s
  for the three Q Exactive runs on 16 threads (without isotope peaks: 462 s and
  58 s).

### ETD and EThcD: the released peptides

```json
"crosslink": { "reagent": "disulfide", "disulfide_etd": true }
```

**For ETD or EThcD spectra only.** Electron transfer breaks the S-S bond before
the backbone and releases both peptides, charge-reduced and usually among the
most intense peaks: one with a thiol, the other with a thiyl radical (1.00783
Da lighter); together they hold one hydrogen more than the bond (the electron
and a proton). With `disulfide_etd` each pair is found from them, as SlinkS
does (Liu, van Breukelen & Heck, Mol Cell Proteomics 2014):

1. Every peak, at every charge below the precursor's, is tried as a released
   peptide in either form (a heavy one also as one of its isotope peaks); its
   mass gives peptide A, and the precursor that of its partner,
   `m(B) = M - m(A) + 2.01565`, in a window as wide as the precursor tolerance
   plus A's peak.
2. The partner's own released peak counts as evidence (`stub_peaks`: 1, or 2
   with it) and is not required: a 2+ precursor releases only one charged
   peptide.
3. Each pair is scored on its fragments: a fragment holding a cysteine carries
   the partner, or the thiol or the thiyl radical (and, with
   `cleaved_disulfide_ions`, the forms HCD leaves, for EThcD's supplemental
   activation). It needs no linked ions: the released peptides are its
   evidence of the link. `stub_intensity` is the share of the spectrum's
   intensity in the two released peptides, and the diagnostic ions `P` and
   `P-H` mark them in the annotated spectra.

Set the fragment ions to c and z for ETD, or b, y, c and z for EThcD. Loop-links
release nothing: they are searched as in HCD, and the opened ring's fragments
(one cysteine with a thiol or a thiyl radical; both, a hydrogen more than the
bond) count as their linked ions. The ETD search always runs on the CPU;
`backend` does not apply. sage.exe says in its log that the mode is for ETD and
EThcD spectra, and sage-gui shows a warning while it is ticked: in HCD or CID
spectra the bond seldom breaks, the released peptides are weak, and most
disulfides would be missed.

**Not yet tested on real ETD or EThcD data**; its unit tests build such spectra.

## Heavy fragments: their isotope peaks

```json
"crosslink": { "fragment_isotopes": true }
```

A linked fragment carries the whole other peptide and often weighs several kDa.
The monoisotopic peak of such an ion is not its tallest (from about 1.8 kDa the
next isotope peak is taller), and in spectra with few centroids, or centroided
at modest resolution, it is often missing. Deisotoping cannot recover it: Sage
joins an isotope peak to the next lighter one only when that one is taller.
On a NISTmAb Q Exactive scan of the CH2 bond (5+), the true pair's
monoisotopic ions held 18% of the spectrum's intensity, and with their first
three isotope peaks, 73%.

With `fragment_isotopes` an ion of neutral mass `m` is also matched at the
isotope peaks its averagine envelope makes about as tall as its monoisotopic
peak, or taller: up to `round(5.4138e-4 x m)` of them (none below 924 Da, one
to 2,770 Da, two to 4,617 Da, three to 6,465 Da, at most five). Each ion still
counts once, with its most intense peak, and the annotated spectra label the
peak matched. The released peptides of the ETD search and the partner-carrying
diagnostic ions are matched so too. A disulfide's broken-bond forms are
fragments of one peptide, light, and are matched at their monoisotopic peak
only.

Absent, it is on for `disulfide` (where it found 2.3 and 10.5 times as many
matches on NISTmAb, above) and off for other reagents: not yet measured on
their data.

## MS-cleavable linkers (DSSO, DSBU, DSAU, DSPU, cliXlink)

```json
"crosslink": { "reagent": "dsso" }
```

A cleavable linker breaks in the collision cell, so each peptide appears in the
MS2 spectrum on its own carrying a small remnant (a *stub*). The two stubs of one
reagent differ by a fixed mass, so every peptide shows up as a **doublet**:

| reagent | linker | stubs | doublet spacing |
|---|---|---|---|
| DSSO | 158.00376 | 54.01056 (alkene), 103.99320 (sulfenic acid); also 85.98264 (thiol) | 49.98264 |
| DSBU | 196.08479 | 85.05276 (Bu, amine), 111.03203 (BuUr, isocyanate) | 25.97927 |
| DSAU | 140.02219 | 57.02146 (Ac, amine), 83.00073 (AcUr, isocyanate) | 25.97927 |
| DSPU | 168.05349 | 71.03711 (Pr, amine), 97.01638 (PrUr, isocyanate) | 25.97927 |
| cliXlink | 267.05653 | arm 1: 54.01056, 103.99320; also 85.98264 / arm 2 (alkyne tag): 163.06333, 213.04596; also 195.03540 | 49.98264 (both arms) |

DSAU (disuccinimidyl diacetic urea) and DSPU (disuccinimidyl dipropionic urea)
are DSBU with shorter arms (C2 and C3 instead of C4): the urea breaks on either
side, leaving an amine on one peptide and an isocyanate on the other. Their
stubs are DSBU's less one CH2 (DSPU) or two (DSAU), and their doublets are
25.97927 Da apart, as DSBU's.

cliXlink is **asymmetric**: its two arms are different, so a cleavage leaves one
arm's short stub on one peptide and the *other* arm's long stub on its partner.
Its preset is the same as

```json
"crosslink": { "mass": 267.05653, "cleavable": {
  "short": 54.01056, "long": 103.9932, "alt": [85.98264],
  "other": { "short": 163.06333, "long": 213.04596, "alt": [195.0354] } } }
```

and any other asymmetric linker can be described the same way. Each peptide pair
is tried both ways round (A on arm 1 and B on arm 2, and vice versa) and the
better-scoring orientation is kept.

The search exploits this:

1. Find a doublet: two peaks a stub difference apart, `a = m(A) + short` and either
   `m(A) + long` or `m(A) + alt`. For DSSO the sulfenic acid stub readily loses
   water to the thiol, so in many spectra alkene + thiol (31.97208 apart) is the
   only doublet there is; both forms count. (Thiol + sulfenic acid are a water
   apart, like every fragment and its water loss, and are not used.)
2. The doublet gives `m(A)`, and the precursor mass `M` then gives the partner:
   `m(B) = M - m(A) - linker`. That mass is only as exact as the precursor, whose
   error in Da is large against a small B, so B is looked up in a window sized
   from the precursor tolerance (plus the fragment tolerance of A's peak), and the
   pair must fit the precursor tolerance. **No pairwise enumeration and no wide
   seed search.**
3. B's own stub peaks (`m(B)` + short, long, alt, at fragment accuracy) are
   counted as evidence in `stub_peaks` (2 for A's doublet, up to 3 more for B)
   but not required: often only one of the two peptides shows any.
   `require_complete_doublets` asks for two of B's as well. An asymmetric linker's
   second arm shows only in its own stubs, so there B must show one.
4. Each peptide is scored independently as a linear peptide with a stub on one
   residue (any of the stubs may be on fragment ions that contain the link), and
   needs `min_chain_peaks` matched ions. The pair's `hyperscore` is the joint
   score; its FDR ranks it by the weaker of `score_a` and `score_b`.

Because candidates come from narrow mass windows, cost grows roughly with database
size rather than quadratically, which is what makes proteome-scale searching practical.

Recommended: `deisotope: true` (assigns charges to the stub-peptide ions; without
it the search tries every charge up to precursor-1 for each peak) and a
generous `max_peaks` (defaults to 300 in cleavable mode, since doublets are
often weak). Loop-links are searched too (`loop_links`), see below.

### Loop-links of MS-cleavable linkers

A loop-link joins two residues of one peptide, so cleaving the linker does not
split the peptide and gives no stub-peptide doublets. It opens the ring
instead, and that shows in the fragment ions:

* ions that contain **one** linked residue (cleaved inside the former ring) carry
  one stub of that residue's arm (DSSO: alkene +54.011, sulfenic acid +103.993 or
  thiol +85.983). A closed ring never gives these ions, which makes them the
  evidence of an opened loop-link;
* ions that contain **both** linked residues carry both stubs: one arm's alkene
  and the other's sulfenic acid (= the linker mass, as when intact) or thiol;
* ions that contain neither are ordinary linear ions.

Peptides whose mass plus the linker matches the precursor are scored with
these ions for every pair of reactive residues (both arm orientations for
cliXlink), and at least `min_linked_peaks` ring ions must match: without them a
linear peptide with any modification of about the linker's mass would pass.
Loop-links get their own FDR group (`(decoys + 1) / targets`, see
[FDR](#fdr-of-crosslink-searches)), as in non-cleavable mode; `linked_a`
reports the matched ring ions.

## Diagnostic ions

A linked lysine leaves peaks of its own in HCD spectra besides the peptides'
backbone ions (Steigenberger, Schiller, Pieters & Scheltema, Int J Mass
Spectrom 2019, doi:10.1016/j.ijms.2019.116184). XNova looks for a crosslinker's
diagnostic ions in the spectrum of every match it reports, writes the ones it
finds to the `diagnostic_ions` column of `crosslinks.sage.tsv` (and the
`Diagnostic ions` column of `crosslinks_CSMs.csv`), and shows them as violet
peaks in the annotated spectra. They never decide whether a match is made: a
spectrum without them keeps its match.

Each crosslinker has a list (`crosslink.diagnostic_ions`; in sage-gui the
"Diagnostic ions" table of the Crosslinking tab, saved with each saved
crosslinker), and each ion has:

* `name`: shown in the outputs and on the peaks (`M3`, `IM-NH3`);
* `mass` and `kind`: `ion`, a singly charged ion at the m/z `mass`, or
  `partner`, a peak of the other peptide of the pair plus `mass` (neutral), at
  charges 1 to the precursor's minus one;
* `bonus`: added to the match's FDR score when the ion is found, with
  `diagnostic_scoring` on (0: shown only; see **Scoring** below);
* `description`: what the mass is.

The reagents come with these (at most 32 ions; `[]` for none; a custom linker
mass has none until you add them):

| Reagent | At a fixed m/z | The pair's (partner + mass) |
|---|---|---|
| DSS, BS3 | M1 222.1489 (lysine immonium + linker - NH3), M2 239.1754 (lysine immonium + linker), M3 305.2224 (M1 + tetrahydropyridine) | IM + 238.1681 (the lysine immonium of one peptide, linked to the whole other peptide), **IM-NH3 + 221.1416 (bonus 4)**, LC + 138.0681 (the other peptide with the whole linker) |
| DSG, BS2G | M1 180.1019, M2 197.1285, M3 263.1754 | IM + 196.1212, **IM-NH3 + 179.0946 (bonus 4)**, LC + 96.0211 |
| PhoX, TBDSPP | M1 294.0526, M2 311.0791, M3 377.1261 (the same chemistry) | IM + 310.0719, **IM-NH3 + 293.0453 (bonus 4)**, LC + 209.9718 |
| DSSO | the lysine immonium with each stub and its NH3 loss: K+alkene 155.1179 / 138.0913, K+thiol 187.0900 / **K+thiol-NH3 170.0634 (bonus 3)**, K+sulfenic acid 205.1005 / 188.0740 | (the stub doublets, which the search scores already) |
| DSBU | K+Bu 186.1601 / 169.1335, K+BuUr 212.1394 / 195.1128 | |
| DSAU, DSPU | K+amine 158.1288 / 141.1022 and K+isocyanate 184.1081 / 167.0815 (DSAU); 172.1444 / 155.1179 and 198.1237 / 181.0972 (DSPU) | |
| cliXlink | DSSO's (K+thiol-NH3 with its bonus of 3), and those of the alkyne-tagged arm | |
| TG2 | KQ 212.1394 (the K-Q isopeptide immonium ion, C10H18N3O2+), KQ-NH3 195.1128 | P + 0 (a peptide the isopeptide bond releases whole: the lysine peptide), P-NH3 - 17.0265 (the glutamine peptide) |
| EDC, DMTMM, SDA | none | |

The m/z values are of the cations: the sum of the atoms' masses minus one
electron (0.000549 Da); a sum of neutral atoms (169.1341 for K+Bu-NH3) is
3 ppm too high. Ions at a fixed m/z are looked up in each spectrum's raw peaks,
before deisotoping and the cut to the `max_peaks` most intense: in BS3
crosslink spectra of a HEK293T lysate, M1 to M3 were among the 150 most intense
peaks only 28% of the times they were there. The pair's ions are looked up
among the peaks the scoring keeps.

**What they tell.** In a crosslinked lysate the ions at a fixed m/z are in most
spectra, crosslink or not: chimeric spectra and monolinked peptides carry them.
On two HEK293T BS3 runs (Cao et al. 2026, PXD071417; XNova's own finds) M1 and
M2 were in as many decoy matches as accepted crosslinks (42% and 38%), M3 in 44%
of the accepted crosslinks and 24% of the decoy matches. The pair's ions are
specific: IM-NH3 was in 70% of the accepted crosslinks and 4% of the decoy
matches. They test the masses of the two peptides, not their sequences: a
partner with the right mass but the wrong sequence (a reversed decoy of the
true partner, an entrapment twin) carries them too.

**Scoring** (`diagnostic_scoring`, on unless set to `false`). The bonus of each
ion found is added to the match's FDR score (the weaker peptide's score, see
[FDR](#fdr-of-crosslink-searches)), for targets and decoys alike, so the FDR
stays an FDR. Only two ions carry a bonus by default, where it was measured to
help; the rest are shown only:

* **IM-NH3 of DSS, BS3, DSG, BS2G, PhoX and TBDSPP: 4.** On the HEK293T BS3 entrapment
  searches (a shuffled twin of every protein; residues K, the instrument's
  precursors) the CSMs at 1% went from 3,362 to 3,394 (`min_linked_peaks` 0,
  0.24% then 0.23% false) and from 1,453 to 1,467 (`min_linked_peaks` 2, 0.41%
  false both), the unique crosslinks from 1,478 to 1,489 and from 824 to 829 at
  the same false share. A bonus for M1 to M3 raised the CSMs' false share to
  0.41% and 0.68%.
  - **PhoX** (since v2.1.6): on two timsTOF runs of PXD018189 (Steigenberger et al. 2020), searched with a shuffled twin of every protein, IM-NH3 was in 42% and 59% of the accepted CSMs and in 6% and 5% of the decoy matches.
  - **Five-protein mix:** the bonus took its unique crosslinks at 1% from 456 to 505.
  - **HeLa lysate:** it took the two-peptide crosslinks from 549 to 618, still with none on a twin. M1 to M3 again raised the false share.
* **K+thiol-NH3 of DSSO (and cliXlink's DSSO-like arm): 3.** On seven searches
  of the ribosome library of Matzinger et al. (three replicates; the library
  mixed 1:5 with HEK peptides against 171, 5,171 and 20,334 proteins, and its SEC
  fractions against 5,171), the unique residue pairs at 1% went from 3,940
  (2.23% false) to 3,985 (2.16%), and the most a score cutoff keeps at a true 1%
  from 3,436 to 3,467. The gain is at proteome scale (403 to 420 crosslinks at
  5,171 proteins, 4.5% to 3.6% false); a replicate moved by up to 8 either way.

For BS3 and DSSO these are small gains, about 1%; for PhoX, 11-13%. With
`"diagnostic_scoring": false` no ion counts in the FDR score, as before v2.1.5,
and the ions are found and written all the same.

## Multivalent crosslinks

With `"multivalent": n` (2–4; in `sage-gui`, "search multivalent crosslinks"
on the Crosslinking tab) the search also looks for species held together by
two up to `n` linkers, next to the ordinary pairs and loop-links:

* several links between two peptides: `a2b`, and between two copies of one
  peptide, `a2a`;
* chains of three or more peptides: `a1b1c`, `a2b1c`, `a1b1c1d`, copies
  included (`a1a1b`, `a1b1b`);
* branches: one peptide linked to several others, written as its links,
  `a1b,b1c,b1d`.

Letters are distinct peptide sequences, numbers the links between neighbours.
`n` counts the linkers of a species, so a species has at most `n + 1`
peptides. A residue carries one linker; loop-links stay in the main search.

**Search.** The precursor is `M = sum of the peptides + k × linker` for `k`
linkers. The best seeds of the ordinary search (the 10 linear peptides that
explain the most peaks) are combined, with repetition, into every set of
`p - 1` peptides; the last peptide's mass is then fixed and looked up in the
mass-sorted database. Every connected arrangement of the `k` links on the `p`
peptides is scored (3 for three peptides and two links, 16 trees for four
peptides and three links, 125 for five peptides and four links), and for
heterobifunctional reagents each link both ways round.

**Fragment ions.** Take one peptide away from the species: the rest falls into
groups, each hanging on one or more of its residues. A backbone fragment
carries every group whose residues it holds all of, with that group's peptides
and linkers. A fragment that holds only some of a group's residues stays tied
to the rest through the group (as inside a loop-link) and is not observed.
Every peptide needs `min_chain_peaks` matched ions, `min_linked_peaks` of them
carrying a linker; the score is the hyperscore over all peptides.

**MS-cleavable linkers (DSSO, DSBU, cliXlink).** In the collision cell every
linker of the species can break, which frees each peptide with one stub on
each of its link residues (DSSO: alkene, sulfenic acid or thiol). Each
peptide is scored that way: an ion carries one stub (any of its arm's) for
every link residue it holds. The free peptide with its stubs gives a doublet,
or with two links a triplet (`P+A+A`, `P+A+S`, `P+S+S`, spaced 49.98 Da), as in
the pair search: every peptide needs at least one such peak, and one peptide
two. Once every linker has broken, the fragments no longer show which peptides
were linked to which, only how many links each carries. Pieces where only one
linker broke do: in `a1b1c`, breaking the a–b linker frees `b1c` with a stub,
and breaking b–c frees `a1b` with one. Those peaks are counted per arrangement
as `topology_peaks`, and among equally scoring arrangements the one with most
is reported. A `topology_peaks` of 0 means the arrangement is not shown by the
spectrum (always so for `a2b`, where no single broken linker frees anything).
cliXlink's two arms leave different stubs, so each link is tried both ways
round. On the DSSO Pol II run (2 or 3 linkers) 16 spectra were best explained
by a multivalent species and one passed 1% FDR: an RPB2 `a2b`,
SAGNIVQVFKKAAPSPISHVAEIR (K10, K11) with DGKLAKPR (K3, K6), 29 and 13 matched
ions and 6 doublet / triplet peaks, on a spectrum the pair search had left
unexplained; pairs and loop-links were unchanged.

**FDR.** Multivalent species are their own FDR group. A species with any decoy
peptide is a decoy. A random species of `n` distinct peptides is all-target
with chance `1 / 2^n`, so each decoy species stands for `1 / (2^n − 1)` false
targets: `(TD + DD) / 3` for two peptides, which the usual `TD − DD` also
estimates. Copies of one peptide count once (`a2a` has one distinct peptide, so
a decoy `a2a` counts fully, like a decoy loop-link). Unlike an
inclusion–exclusion estimate (`N1 − N2 + …`) this never turns negative when
all-decoy species are common, as they are with copies. The species compete
with pairs and loop-links for each spectrum.

**Output.** `crosslinks.sage.tsv` lists them with `link_type` `multivalent`, one
row per species: `peptide_a` / `peptide_b`, `link_a` / `link_b`, `proteins_a` /
`proteins_b` and `score_a` / `score_b` hold the first link only, and two columns
describe the whole species (the [CSM report](#csm-report) gives every peptide
columns of its own, with its proteins and score):

* `topology`: `a2b`, `a1b1c`, … (`a1b` or `a1a` for ordinary crosslinks, `loop`
  for loop-links);
* `species`: the peptides, numbered, and each link by peptide and residue,
  `[1] GLEKVSTAAMQR [2] AEFGHDSTWKLMNPQSTVKGYEDFAR [3] TDYHFPNEWKLIR | 1:K4-2:K10; 2:K19-3:K10`;
* `topology_peaks`: MS-cleavable linkers, the peaks of parts freed by one broken
  linker that support the arrangement (above). `stub_peaks` holds the free
  peptides' doublet and triplet peaks.

The Annotator CSV writes them as ProForma with one label per link (`#XL1`,
`#XL2`, …), and the viewer annotates them with every peptide and link in the
map, and the stub ions of cleaved linkers (see Annotated spectra). They
are left out of the xiVIEW, ProXL and mzIdentML files, which describe pairs
only, and out of crosslink LFQ. The mobiligram shows them in green (#6FB120).

**Search space.** Each extra peptide multiplies the candidates by about the
number of seeds, and each extra linker adds arrangements, so a search with
`n = 3` or `4` takes far longer than an ordinary one. Use a FASTA of the
complex under study (a few dozen proteins), not a proteome; `sage-gui` warns
while the option is on.

## Choosing a backend

Non-cleavable reagents can be searched with three interchangeable strategies,
selected with `"backend"`. MS-cleavable reagents always use the doublet search on
the CPU (it is already cheap and has nothing worth offloading); the setting is
ignored for them, with a log message.

| backend | what it does | when to use it |
|---|---|---|
| `cpu` (default) | seed search + partner lookup (below) | the validated default; the faster for whole proteomes (above about 250,000 peptides), with the more reliable FDR there (below) |
| `reflect` | chain reflection (below) on the CPU | a slow *reference* of the GPU algorithm; use it to check the GPU, not for large databases |
| `gpu` | chain reflection with the per-peptide scoring on a GPU | complexes and small databases, where it is 10-40x faster than `cpu` (below). Errors if no GPU backend is available |
| `auto` | `gpu` for databases of up to 250,000 peptides (targets and decoys) if a real GPU is available, else `cpu` | convenience. Software adapters (llvmpipe, WARP) are never chosen by `auto`, since they are slower than `cpu`; backends can give slightly different results |

**How fast is the GPU backend?** The GPU takes the spectra in batches: each
precursor hypothesis of a spectrum (a charge and an isotope error) is one query,
and one round trip to the GPU scores every peptide against every query of a
batch (up to 2,048 queries; fewer for large databases, whose scores take more
device memory). The GPU also keeps only each query's best peptides: a histogram
of its scores finds the score of its `chain_survivors`-th best, and only the
peptides at about that score or better are copied back, where the CPU keeps
exactly the `chain_survivors` best. Each fragment window is looked up in the
spectrum's peaks from a table of where each half dalton's peaks begin, instead
of a binary search over all of them; the window's exact edges still decide
which peaks count, so the scores are the same. While the GPU works on a batch,
the CPU ranks the batch before's survivors and pairs and rescores the spectra
before. Measured on an NVIDIA RTX 3080 Ti (DirectX 12), crosslink search step
only:

| search | `cpu` | `reflect` (16 CPU threads) | `gpu`, one spectrum at a time (v1.9.7) | `gpu` |
|---|---|---|---|---|
| Cas9 library, 36,563 spectra, 3,222 peptides | 10.5 s | 8.1 s | 18.1 s | 0.25 s |
| Cas9 library, 36,563 spectra, 24,038 peptides | 9.1 s | 49.4 s | 20.2 s | 0.92 s |
| one Pol II timsTOF run, 71,747 spectra, 147,104 peptides | 3.9 s | - | 1 min 13 s | 10.6 s |

(DSSO data searched as a non-cleavable linker of DSSO's mass.) Every output file
of the batched `gpu` searches was identical to the one-spectrum-at-a-time
searches. Up to v1.9.7 each spectrum and hypothesis was a round trip of its own
(0.36-0.48 ms, mostly the round trip's fixed cost), and every peptide's score
came back. Now the GPU's time is its work: about 0.1 ms per query at 147,104
peptides, so with a large database the `cpu` backend's seed search is still
faster. The `gpu` backend's chain reflection is exhaustive where `cpu` takes
seeds, so it proposes more candidates (318 against 7 on the Pol II run, 65
against 41 on the Cas9 library, where both found 38 CSMs at 1% FDR). The log
ends a GPU search with where its time went (below).

**Whole proteomes: `cpu` or `gpu`?** To see how the backends scale and how
their FDR holds as the database grows, the Cas9 library run (36,563 spectra,
the settings above) was searched against its own database plus 1,000 to 20,000
random human proteins (UniProt UP000005640, canonical). The library's peptides
are known, so every match to a human peptide is false, and the true FDR of each
1% list can be counted. Crosslink search step, Ryzen 7 3700X (16 threads) and
RTX 3080 Ti; target CSMs at 1% FDR, the false ones in brackets:

| human proteins added | peptides | `cpu` | `gpu` | `cpu` CSMs (false) | `gpu` CSMs (false) |
|---|---|---|---|---|---|
| none | 3,222 | 10.5 s | 0.25 s | 38 (0) | 38 (0) |
| 1,000 | 393,059 | 12.9 s | 15.2 s | 33 (0) | 44 (6) |
| 2,500 | 962,137 | 18.6 s | 37.1 s | 31 (0) | 33 (1) |
| 5,000 | 1,948,125 | 32.0 s | 1 min 11 s | 27 (0) | 36 (0) |
| 10,000 | 3,722,348 | 1 min 10 s | 2 min 08 s | 26 (0) | 31 (0) |
| 20,000 | 7,295,838 | 2 min 33 s | 4 min 15 s | 23 (0) | 37 (2) |

* **Time.** Both grow with peptides x spectra. The GPU took about 35 s per
  million peptides here (52 s before its peak table) and the `cpu` backend
  about 21 s, so `cpu` was the faster from about 300,000 peptides (some 700
  proteins with these digest settings); `auto` takes `cpu` above 250,000, as
  the `cpu` backend's FDR also held better on large databases (below). The
  GPU scores every ion of every peptide against every spectrum; `cpu` looks up
  only the fragments that match a peak. As a guide, 2 million spectra (39
  HEK293 runs) against a whole human proteome would take about 2.4 h with
  `cpu` and 4 h with `gpu` on this computer, more with more link residues,
  precursor charges or a wider precursor tolerance; `linear_proteins` narrows
  the database first.
* **More GPU memory does not help.** The batches' scores take at most 256 MB
  of GPU memory; 2 GB (batches eight times larger) changed the time by 2%,
  with the GPU 84-91% busy either way: its arithmetic is the limit.
* **Memory** was not the limit: at 20,000 proteins 5.3 GB of RAM (`cpu`), 7.2 GB
  of RAM and 2 GB of GPU memory (`gpu`). A 2 GB card would be nearly full.
* **FDR.** `cpu` let no false match through at 1% at any size (0 of 140), and
  its 5% lists were its 1% lists. `gpu` kept more of the true CSMs (35 of 37 at
  20,000 proteins against 23), as its search is exhaustive, but 9 of the 181
  CSMs it accepted at 1% were false (5%), and 9 of its 70 unique crosslinks. The
  false ones are random human pairs, most a peptide linked to a copy of itself,
  that outranked every decoy of a small FDR group: with some 40 true CSMs a 1%
  estimate cannot resolve one false match (one in 40 is 2.5%), and the GPU
  proposes about 16 times as many candidates, so lucky ones are far more
  common. Counting one more false match than the decoys show (the `+ 1` of the
  loop-links) would leave nothing at 1% at this size. A large dataset, with
  thousands of CSMs per group, gives a much steadier estimate; with few true
  crosslinks in a large database, prefer `cpu`.

### Building with GPU support

GPU support is built into `sage` by default:

```
cargo build --release -p sage-cli
```

(`--no-default-features` builds without it.) This uses [wgpu](https://wgpu.rs),
so it runs on DirectX 12 (Windows), Vulkan (Linux) and Metal (macOS) with NVIDIA,
AMD, Intel or Apple GPUs; there is no CUDA dependency. Windows uses DirectX 12
only: some Windows Vulkan drivers (Intel UHD 31.0.101.2145) crash when a device
is opened. `sage --gpu-info` lists the adapters a build can use. It needs Rust
1.87 or newer. In a build without GPU support, `"backend": "gpu"` is an error and
`"auto"` falls back to `cpu`. Searches run on the CPU unless the backend is set
to `gpu` or `auto`, so the GPU support costs nothing when it is not used.

The peptide ion table is uploaded once and stays resident; for a human proteome at
2 missed cleavages expect on the order of 1 GB of device memory (Sage reports the
table size at start-up). Tables larger than the device's buffer limits are split
into chunks automatically.

### Choosing the GPU

On a computer with more than one GPU, the `gpu` and `auto` backends take the
one the graphics driver ranks fastest, which need not be the fastest card: next
to a small display card (an NVIDIA T400, say) the driver may rank it first. The
log names the GPU used and lists the others. Choose one with `--gpu`:

```
sage config.json --gpu "RTX 5000"
```

`--gpu` takes a name as `sage --gpu-info` lists it, any part of one that names a
single GPU (case is ignored), or `#n` for the n-th GPU `--gpu-info` lists (for
identical cards). A name this computer lacks is an error with `gpu` (the message
lists its GPUs) and a warning with `auto`, which then takes the driver's choice.
The choice is not part of the configuration file, since it belongs to the
computer: in sage-gui it is Files > Resources > GPU to search on, kept with sage-gui's other
settings and passed as `--gpu`.

The log ends the search with where the GPU's time went, for example:

```
gpu chain filter on NVIDIA GeForce RTX 3080 Ti: 36563 queries (spectra x precursor hypotheses) x 24038 peptides in 36 batches of up to 1395; 1.0 s on the device (work and copies back), 0.1 s ranking the survivors on the CPU, 0.0 s setting up: 0.0319 ms per query
```

### Checking the GPU on your machine

The GPU kernel is tested against the CPU reference on every adapter of the machine
(hardware and software). Run this on the machine with the GPU; it prints each
adapter and fails if any survivor differs (peptide set, link site, matched ions, or
score beyond 1e-3), including for peaks placed exactly on tolerance-window edges
and on the edges of the GPU's peak-table bins (every half dalton, and one float
step to either side). It also checks that batches of many queries keep exactly
the survivors each query gets on its own, in small batches, with a copy-back
buffer that has to grow, and with batches that have to be halved:

```
cargo test -p sage-core --features gpu gpu_ -- --nocapture
```

`XNOVA_TEST_GPU=<part of a name>` tests only the adapters so named (for
example `XNOVA_TEST_GPU="RTX 5000"`). The GPU tests take turns: on Windows, a
hardware GPU and the software renderer (WARP) busy at once in one process
crashed the test process now and then, in the drivers; a search uses one GPU.

Window edges are computed so that every device rounds them identically: charges
enter as reciprocals rounded once on the CPU (GPU division is not correctly
rounded), and edges are `center * (1 + rel) + abs`, which a fused multiply-add
cannot change (`abs` is 0 for ppm, the factor is 1 for Da). Only the survivor
score passes through the GPU's `log`, hence the 1e-3 allowance. The final scores
are always recomputed exactly on the CPU.

### How chain reflection works

For a pair `A-B` with precursor mass `M = m(A) + m(B) + linker`, every fragment of
`A` containing the linked residue carries the other chain plus the linker, a shift
of `M - m(A)`. That depends only on `A` and the precursor, not on `B`, so:

1. **Chain filter (the GPU part).** Every peptide is scored independently, with
   its link-residue ions shifted by `M - m(A)`; the best link site is kept. The
   `chain_survivors` best peptides go on.
2. **Join on mass.** Survivors are paired where `m(B) = M - linker - m(A)`.
3. **Exact rescoring.** The best `candidates` pairs are rescored with the real
   partner mass, using the same scoring (and FDR) as the `cpu` backend.
4. **Loop-links** need no partner: peptides with `m(A) + linker = M` are looked up
   directly.

The shift uses the *observed* precursor mass, so shifted ions carry the precursor
error; their windows are widened by it. The filter score is therefore a coarse
surrogate (always the Sage hyperscore formula); only the final score is exact.

The top-`chain_survivors` cut makes the join a heuristic, not exact: a true chain
that scores below the cut is lost. True chains usually score far above random
peptides, but raise `chain_survivors` if you suspect misses.

## How the non-cleavable `cpu` search works

1. **Seed search** - the spectrum is searched against the fragment index with a
   very wide precursor window. Each chain of a crosslinked pair still yields many
   ordinary, unshifted b/y ions, so the best-matching linear peptides are seeds.
2. **Partner lookup** - for seed `A`, the partner mass is fixed by the precursor:
   `m(B) = M - m(A) - linker`. Peptides are mass-sorted, so partners are found by
   binary search; each pair, and each pair of reactive residues, is scored.
3. **Fragment model** - for chain `A` linked at residue `i`, every fragment that
   *contains* residue `i` carries the whole other chain plus the linker.
4. **Score** - joint hyperscore over both chains, requiring `min_chain_peaks`
   matched ions on each. `alpha` is the better-supported chain.
5. **FDR** - see [FDR of crosslink searches](#fdr-of-crosslink-searches).

## The crosslink results in the log

After the crosslink search, sage.exe makes the crosslink results in numbered
parts, each announced and then timed:

```
crosslink results 3 of 11: crosslinks.sage.tsv and crosslinks_FDRfiltered.sage.tsv (110,854 matches)
wrote crosslinks_FDRfiltered.sage.tsv (2161 target crosslink-spectrum matches of 577 unique crosslinks, both at 1% FDR)
- crosslinks.sage.tsv and crosslinks_FDRfiltered.sage.tsv: 488 ms, 226,919 matches/s
```

The first part, the crosslink FDR, ends with the counts at 1% FDR that
sage-gui shows, as the files hold them (CSM and crosslink q-values both at 1%):

```
discovered 2161 target crosslink-spectrum matches at 1% FDR
discovered 577 unique target crosslinks at 1% FDR
discovered 412 unique target two-peptide crosslinks at 1% FDR
discovered 9 unique target inter-protein crosslinks at 1% FDR
discovered 165 unique target loop-links at 1% FDR
```

Before them, with the retention-time check on, a line says what the check
learned and took out:

```
retention time: each pair's predicted from its residues by a model of 4094 confident pairs (1 of 1 runs with a model of their own; robust sd 3.61 min, r 0.967); 15 target matches at 1% more than 5 sd off keep q = 1 (1 unique crosslinks fewer)
```

The CSMs are the rows of `crosslinks_FDRfiltered.sage.tsv` (and the High rows
of `crosslinks_CSMs.csv`), the unique crosslinks the High rows of
`crosslinks_unique.csv`; the two-peptide crosslinks (inter-protein among them),
loop-links and multivalent species (with `multivalent`) add up to them. Up to
v1.9.12 the CSM count took the CSM q-value alone.

The parts are the crosslink FDR, the crosslink spectral library, the spectrum
positions the viewers need (MGF, mzML without scan numbers), the two TSV files,
the crosslinked proteins' FASTA files, the CSM report, the unique-crosslink
report, the xiVIEW, ProXL and
mzIdentML files, the Annotator file, LFQ, SILAC, and the quality control with
results.json, as the search has them. A part that runs longer than 15 s writes
`progress:` lines with the matches done, the rate and the time left. sage-gui's
Progress tab shows the part under way and moves its bar with them.

The FDR's own table, at the start of the crosslink results, counts the matches
by their CSM q-value alone, in each FDR group, with the decoys where the FDR
counted them (`crosslink FDR, matches at 1% CSM FDR by group (before the
crosslink q-value): targets / target-decoy / decoy-decoy`); its targets can be
more than the files hold, which need the crosslink q-value at 1% as well.

### What each output holds

The end of the log has a table of what each crosslink output holds, by the
reports' crosslink type, so the files can be compared (`results.json` has the
same rows, `qc.crosslink_files`). The RNA Pol II DSSO search (21 runs):

```
Crosslinks in each output, by the reports' crosslink type (inter: two peptides of different proteins, intra: two of one protein, homomeric: one peptide twice; -: not in that format)
  file                             counts                  total  inter  intra  homomeric   loop  multivalent  decoys
  -------------------------------------------------------------------------------------------------------------------
  crosslinks.sage.tsv              matches, any q-value   186682  22149   4362        116  46550          272  113233
  crosslinks_FDRfiltered.sage.tsv  CSMs at 1%               1255    209    994         38      0           14       -
  crosslinks_CSMs.csv High         CSMs at 1%               1255    209    994         38      0           14       -
  crosslinks_CSMs.csv Medium       more CSMs at 5%          1518    167    376          1    968            6       -
  crosslinks_unique.csv High       crosslinks at 1%          379     55    309          5      0           10       -
  crosslinks_unique.csv Medium     more crosslinks at 5%     326     50     89          0    182            5       -
  crosslinks_xiView.csv            CSMs at 1%               1241    209    994         38      -            -       -
  xiVIEW in sage-gui               matches at 1%            1269    209    994         38      0           28       -
  crosslinks_proXL.xml             CSMs, default filter     1241    209    994         38      0            -       -
  crosslinks.mzid                  CSMs passing             1241    209    994         38      0            -  112731
```

* **The 1% rows agree** wherever a format can hold a kind: the rows of
  `crosslinks_FDRfiltered.sage.tsv`, the High rows of the reports, the xiVIEW,
  ProXL and Annotator files and what passes in `crosslinks.mzid` are the same
  matches (target-target, both q-values at 1%).
* **`-`:** the format cannot hold that kind. xiVIEW's CSV holds two-peptide
  crosslinks only (1,241: the 1,255 less the 14 multivalent matches), the
  mzIdentML and ProXL files no multivalent species. The loop, homomeric,
  multivalent and decoy columns appear when a file has some.
* **xiVIEW in sage-gui** (Open in xiVIEW) serves a multivalent species once per
  link: 14 species of two links are 28 rows.
* **Decoys** are only in `crosslinks.sage.tsv` (every match) and
  `crosslinks.mzid` (flagged, none passing).
* **Medium** rows are the matches and crosslinks between 1% and 5%. Here 968
  loop-link CSMs: Pol II's loop-links have crosslink q-values just above 1%.

After a search, sage-gui adds what the crosslink plot shows to its log, and
`sage-gui --circos` prints the same line:

```
crosslink plot (circos\): 272 crosslinks (pairs of residues) at q ≤ 0.01: 36 inter-protein, 220 intra-protein (16 of one residue to itself), 0 loop-links, 16 multivalent; 1255 CSMs; 11 proteins
```

The plot counts pairs of residues, so it has fewer crosslinks than the
unique-crosslink report (one pair seen with different peptides or
modifications is one); its CSMs are the 1% file's matches.

## FDR of crosslink searches

`spectrum_q` is per CSM; `crosslink_q` is per unique crosslink (peptide pair +
sites), from its best CSM and, for two different peptides, how many CSMs it
has. Both are computed separately for loop-links, intra-protein links,
inter-protein links, pairs of one peptide twice and multivalent species, from
the best match of each spectrum. With `report_psms` above 1 the other matches
get q-values of 1. Up to v2.0.0 they counted as targets and decoys too: on a
synthetic DSSO library, 10 matches per spectrum took the unique crosslinks at
1% from 651 to 445.

**Count crosslinks with `crosslink_q`.** A CSM q-value controls CSMs, not
crosslinks: false matches spread over many crosslinks of one CSM each, while
true ones gather on fewer crosslinks with many CSMs, so the unique crosslinks
of the CSMs at 1% hold several times more than 1% false ones (on two synthetic
DSSO libraries, 12.3% and 5.3% true FDR, against 4.1% and 2.1% with
`crosslink_q` <= 0.01 as well, as measured by the maintainer of Sage Plus).
`crosslinks_FDRfiltered.sage.tsv`, the counts in the log and sage-gui, the
confidence of the CSM and unique-crosslink reports, the crosslinked-protein
FASTA files, the crosslink plot, the protein network, the spectral library,
xiVIEW on this computer, `crosslinks_xiView.csv`, `passThreshold` in
`crosslinks.mzid`, ProXL's default filter and `crosslinks.annotator.csv`
require both q-values within the level (up to v2.1.7 the xiVIEW ones and
ProXL's went by `crosslink_q` alone, the Annotator file by `spectrum_q`
alone). The CSM report (`crosslinks_CSMs.csv`) is per CSM, with both q-values
in its columns.

* **Pairs are ranked by their weaker peptide:** the smaller of `score_a` and
  `score_b`, then the joint `hyperscore`. A pair is only as good as its weaker
  half; ranked by the joint score, one long, well-matched peptide carries a
  partner matched by chance past true pairs. (MS Annika, pLink and Kojak rank
  the same way.) Loop-links and multivalent species are ranked by their
  hyperscore. The rows of `crosslinks.sage.tsv` stay sorted by hyperscore. In
  large searches the partner's evidence can be added (below).
* **A crosslink's CSMs count.** At the crosslink level, two different peptides
  rank by their best CSM's score plus 6 ln(n), `n` being the crosslink's CSMs
  in its group: a crosslink in 2 spectra gains 4.2, in 10 spectra 13.8.
  - **Why:** a false crosslink usually rests on one CSM, a true one on several, and decoy crosslinks seldom have two.
  - **Data:** the ribosome library of Matzinger 2022 (PXD029252), searched as 11 runs with the answer known: three replicates, and the library mixed 1:5 with HEK peptides, directly and after SEC, with 171 to 20,334 proteins.
  - **Before:** of the crosslinks accepted at 1%, those with a single CSM were 4-30% false, the others 0-1.4%.
  - **With the CSMs counted:**
    - the unique residue pairs at 1% went from 5,913 to 6,478, at 2.10% true FDR against 1.84%;
    - with all 20,334 proteins, from 250 to 310 (the 1:5 mix) and from 408 to 565 (its SEC fractions);
    - on the HEK293T BS3 entrapment (below), they stayed within 4 crosslinks of what they were, at the same false share.
  - **Which CSMs count is chosen by the data** (since v2.1.6). Each search counts a crosslink's CSMs both ways:
    - all of them;
    - only those at 1% CSM FDR (at least one).

    It counts only the CSMs at 1% when that passes at least 10% more unique crosslinks at 1%, and all of them otherwise. The log names the count it used.
    - **Single runs:** weak extra CSMs are evidence, since decoy crosslinks seldom have two.
    - **Many runs of one sample:** they need not be. In 21 timsTOF runs of RNA Pol II (DSSO, a shuffled twin of every protein), decoys of species seen run after run (one peptide right, a decoy partner) gathered up to 18 weak CSMs each. Counting them all, as v2.1.0 to v2.1.5 did, cut the unique crosslinks at 1% from 367 to 206; counting the CSMs at 1% gives 370.
    - **Why not always the CSMs at 1%:** in single runs that gives back part of the gain (the 11 ribosome runs: 6,542 rather than 6,337).
    - **Why the 10% margin:** taking the larger of two near-equal counts takes the noise of the estimate with it.
      - On the ribosome library's replicates searched with the instrument's precursors, the CSMs at 1% passed 1-3% more. Taking them would have moved the unique crosslinks from 579 at a true FDR of 2.25% to 593 at 2.70%.
      - On Pol II they passed 75% more.
    - **Of 23 searches with a known answer or shuffled twins, only Pol II switched.** The others give what v2.1.5 gave:
      - the 17 of the README benchmark;
      - the Cas9 library (Beveridge 2020, PXD014337);
      - two BS3 entrapment searches;
      - two PhoX searches (a five-protein mix and a HeLa lysate).

  The CSM level is unchanged.
* **The partner's evidence counts where it helps** (since v2.1.6). In a search
  against a whole proteome, most false matches have one right peptide and a
  wrong partner. A wrong partner seldom leads the spectrum's other candidate
  partners of that peptide by much, and seldom shows stub peaks of its own.
  Each search runs the whole FDR twice, ranking its pairs:
  - by the weaker peptide, as above;
  - with the partner's evidence added (`partner_bonus`): the `partner_margin`, at most 20 (20 when the spectrum holds no other partner), plus 3 for each stub peak of the partner (MS-cleavable linkers: `stub_peaks` beyond the doublet's two).

  It keeps the partner's evidence when that accepts at least 10% more unique
  two-peptide crosslinks at 1% (both q-values, the count of the log), and the
  weaker peptide alone otherwise. The log names the ranking it used.
  - **Where it helps:** the ribosome library mixed 1:5 with HEK peptides, true FDR known:
    - against 20,334 proteins, 428 unique residue pairs at 1% (1.9% false) rather than 316 (1.3%); a cutoff that knows the answer keeps 359 at a true 1% rather than 247;
    - against 5,171 proteins, 491 (2.6%) rather than 420 (3.6%);
    - its SEC fractions against 20,334 proteins, 637 (2.4%) rather than 577 (2.3%);
    - its SEC fractions against 5,171 proteins, 710 (3.4%) rather than 649 (2.2%): 51 more correct, 10 more false.
  - **Where it does not:**
    - in small searches the evidence separates as well, but the target-decoy estimate turns optimistic: the Cas9 library (Beveridge 2020) would get 209 at 4.8% true FDR rather than 193 at 1.6%;
    - a HeLa PhoX lysate would lose 46% of its two-peptide crosslinks, and RNA Pol II 25%.
  - **Of 16 searches with a known answer or shuffled twins,** the four against 5,171 or 20,334 proteins switched, with 13-38% more. The other twelve kept the weaker peptide: -1.1% to +3.3% for the small library searches and BS3, +7.6% for Cas9, +7.3% for the PhoX mix, and far fewer for the HeLa lysate and Pol II (above).
  - **Why both q-values:** the evidence changes the CSM level as much as the crosslink level. By the crosslink q-value alone, the two searches against 5,171 proteins gained 9.6% and 10.0% and Cas9 7.9%, too close for any threshold.
* **Each target-decoy pair counts as one false target pair:** `TD / TT`, and
  never fewer than the decoy-decoy pairs. The classic `(TD - DD) / TT`
  (Walzthoeni 2012) assumes the two peptides of a false pair are wrong
  independently. Ranked by the weaker peptide they are not: two peptides that
  share fragments (overlapping ones, or one twice) match by chance together and
  are both targets or both decoys. `TD - DD` is then a lower bound and
  `TD + DD` an upper one. Measured against the precursor mass errors of a DSSO
  dataset, `TD - DD` let through about three times the nominal 1%, `TD` about
  1%.
* **Loop-links: `(decoys + 1) / targets`.** A loop-link is one peptide, so one
  decoy loop-link stands for one false target. The group is small, and with
  `decoys / targets` the targets ranked above every decoy got a q-value of 0
  however few they were. With the `+ 1` (the knockoff+ estimate of Barber &
  Candès 2015, which bounds the FDR) a loop-link passes at 1% only when at
  least 100 target loop-links rank above the first decoy, and at 5% when 20
  do. On two synthetic DSSO libraries, Cas9 (Beveridge 2020, PXD014337) and
  ribosomal (Matzinger 2022, PXD029252), each library peptide has a single
  linkable lysine, so every loop-link is false; `decoys / targets` let 10 and 5
  of them through at 1%, all with q 0, which made up half and a seventh of the
  false matches there. Pairs keep `TD / TT`: their groups are large and that
  estimate held on both libraries.
* **Pairs of one peptide twice: a group of their own, and two CSMs per
  crosslink.** Two copies of one sequence (`overlap` `identical`: I = L,
  modified alike or not, such as `IMKAQALR` with `IM[UNIMOD:35]KAQALR`) are one
  peptide to the FDR. A chance match of one is a single wrong peptide, so the
  pair is two targets or two decoys, and its weaker chain is as good as its
  stronger, which ranks such chance pairs above chance pairs of two peptides.
  Up to v1.9.11 they were intra-protein links, where their decoy-decoy pairs
  set the threshold for every intra-protein link while their own targets
  passed on the strength of the others. On two HEK293T BS3 runs of Cao et al.
  2026 (PXD071417), searched against the human proteome and a shuffled twin of
  every protein (an entrapment: a match to a twin is false), 25-35% of these
  pairs at 5% FDR were false in four settings, against at most 0.2% of the
  other intra-protein links.
  - **v1.9.12 to v2.0.0:** their own group, with `(decoys + 1) / targets`.
    - With `min_linked_peaks` 0 and `residues` `K`: 82 at 5%, 2.4% false. None at 1% (where 100 had passed, 10% false): as for loop-links, that takes 100 of them above the first decoy.
    - The matches at 1% went from 2,897 (0.41% false) to 3,302 (0.24%).
    - With KSTY and `min_linked_peaks` 2: from 858 to 1,362 matches at 1%, and no pair of one peptide twice passed at 5% either.
    - Without the `+ 1` (`decoys / targets`), 59-70 of them passed at 1% with K only, about 3% of them false, and 11-15% at 5%: the group is too small for its decoys alone.
  - **The `+ 1` was too strict for libraries:** in the ribosome library above, where 100 such crosslinks can form and are true, none passed either.
  - **Now:** the pairs' estimate (`max(TD, DD) / TT`), and a crosslink of one peptide twice passes only with two or more CSMs (otherwise its `crosslink_q` is 1).
    - Ribosome library: 41-70 pass per run, 3 of 618 false.
    - BS3 runs: 13-26 per run at 1%, none false. The false ones there had a single CSM.
    - At 5% a few false ones get through: in one setting 26 at about 15% false (4 crosslinks), against 32 at 6% before.
* **Guessed charges apart.** A precursor without a recorded charge is searched
  at every charge of `precursor_charge` and keeps its best match. Higher charges
  mean larger masses, longer peptides and higher scores by chance, so these
  matches get their FDR among themselves (in the same five groups) and cannot
  set the threshold for the precursors whose charge the instrument recorded.
* **Precursor mass window** (`precursor_window`, on by default). Random matches
  spread over the whole precursor tolerance; true ones cluster, and in an
  uncalibrated run not around zero. A first pass assigns q-values; each run's
  confident pairs and loop-links (1% FDR, recorded charge, at least 50, else
  those of all runs together) give the centre (median) and spread (1.4826 x the
  median absolute deviation, at least 1 ppm) of its precursor error; the second
  pass assigns the q-values among the matches within centre +- 2.58 spreads
  (the central 99%). Matches outside keep their row with `spectrum_q` and
  `crosslink_q` of 1. The log gives each run's window.
* **Retention-time check** (`retention_time`, on by default). After the
  q-values are assigned, XNova learns how a crosslinked pair's retention time
  follows from the residues of its two peptides, and sets aside the matches
  that are far off.
  - **The model:** a ridge regression of the retention time on the counts of the
    20 residues of both peptides (oxidised methionine apart), learned per run
    from the target pairs accepted at 1% (both q-values). A run with fewer than
    60 of them uses the model of all runs together; with fewer than 100 in all,
    nothing is checked. Each confident pair is predicted by a model learned from
    the other half of them (halves by spectrum), so none is predicted by a model
    it trained.
  - **Then a curve:** the residues do not add up linearly over the whole
    gradient; the longest pairs elute earlier than their sum says (in the
    ribosome library, a pair of two long peptides at 81 min where the sum
    said 101). A monotone curve (isotonic regression) of the retention time on
    the regression's prediction corrects it. The curve that predicts a half is
    learned from the other half, and each pair pulls it by at most 3 robust
    standard deviations of the regression's errors, so one pair far off cannot
    bend it for its neighbours.
  - **Every two-peptide match**, targets and decoys, gets `rt_predicted` and
    `rt_error`: its distance from the prediction in robust standard deviations
    of the run's confident pairs (1.4826 x the median absolute deviation).
  - **A match more than 5 off** keeps its row with `spectrum_q` and
    `crosslink_q` of 1. The other matches' q-values stay as they were, so the
    check can only take matches out of the lists, never make their FDR estimate
    optimistic. The log says how many target matches at 1% it took out, and how
    many unique crosslinks went with them.
  - **On data with a known answer**, at 1%:
    - twelve searches of the ribosome library (Matzinger 2022) and the Cas9
      library (Beveridge 2020): 38 of 152 false crosslinks went (25%), and 3 of
      6,887 correct ones; for example 757 crosslinks at 2.38% true FDR -> 749 at
      1.34% (SEC fractions, 171 proteins), none of them correct;
    - nearly all that went are inter-protein crosslinks, where most false ones
      are (35 of them), and none of those was correct;
    - without the curve it took 17 correct crosslinks, 14 of them of two long
      peptides, most of them intra-protein;
    - RNA Pol II (21 timsTOF runs, shuffled twins): 370 -> 369, and its one twin
      crosslink went;
    - the HEK293T BS3 entrapment: 1,489 -> 1,484, entrapment share 0.53% ->
      0.40%; two PhoX searches (shuffled twins): 1-4 fewer, share of twins
      unchanged.
  - **Why only a check:** as a term of the rank score, the retention time also
    separated true from false pairs (the most a cutoff that knows the answer
    keeps at a true 1% rose 5%), but it made the target-decoy estimate
    optimistic: false pairs near the threshold fit their predicted retention time
    about twice as often as decoys do, being often half right, so they lost less
    to it than the decoys that estimate them. One library search went from 1.7%
    to 3.3% truly false at 1%.
  - Loop-links and multivalent species are not checked.

### FDR figures

After every crosslink search, sage-gui draws the FDR as crosslink papers show
it, into the results folder's `fdr` folder: each figure as SVG, PDF and PNG
(300 dpi), with its numbers as a TSV. **FDR figures** on the Annotated spectra
tab draws them for results opened there, and
`sage-gui --fdr <results folder>` without a window.

* **`fdr_scores`:** in each FDR group, the rank-1 matches by the score the FDR
  ranks them by (a pair's weaker peptide score plus the partner's evidence, a
  loop-link's or species' hyperscore, plus the diagnostic-ion bonus):
  histograms of the targets, target-decoy and decoy-decoy matches, on a log
  count axis, and a dashed line at the lowest target at 1% CSM FDR. One panel
  per group, since the FDR counts each group apart: inter-protein pairs sit
  among far more decoys than intra-protein ones and need a higher score.
  Matches of a guessed charge (`charge_guessed`) are groups of their own.
* **`fdr_crosslinks`:** the unique target crosslinks accepted (CSM and crosslink
  q-value) as the FDR goes from 0 to 10%, a line per kind (inter-protein,
  intra-protein, homomeric, loop-links, multivalent); at 1%, the High rows of
  `crosslinks_unique.csv`. It shows what a looser FDR would add: in the RNA
  Pol II search, the loop-links' crosslink q-values lie just above 1%.
* **`fdr_entrapment`**, for a search with entrapment proteins (`entrapment`):
  the false share the entrapment proteins estimate (and its lower bound)
  against the reported CSM FDR, with the line where they agree; at 1% and 5%
  the log's entrapment table.

The TSVs hold the histograms' bins (`group`, `from`, `to`, and the targets,
target-decoy and decoy-decoy matches), the crosslinks at each FDR, and the
entrapment counts and estimates at each FDR.

## CSM report

`crosslinks_CSMs.csv` lists the accepted crosslink-spectrum matches as a table
to read, in the manner of MS Annika's and xiSEARCH's CSM tables (it opens in
Excel). Every target CSM accepted at 5% FDR or better (its CSM and crosslink
q-values both at most 5%) is a row, High first, then best first: pairs,
loop-links and multivalent species alike. Decoys are left out; they and every
other candidate stay in `crosslinks.sage.tsv`.

* **The match:** `CSM ID` (`psm_id` of `crosslinks.sage.tsv`), `Confidence`
  (`High`: CSM and crosslink q-values both at most 1%, the rows of
  `crosslinks_FDRfiltered.sage.tsv` and the CSMs the log and sage-gui count at
  1% FDR; `Medium`: both at most 5%; up to v1.9.12 the CSM q-value alone
  decided), `CSM q-value`,
  `Crosslink q-value`, `Crosslink type` (`Inter-protein`, `Intra-protein`,
  `Homomeric` for two copies of one peptide sequence, modified alike or not,
  as `overlap` `identical` in `crosslinks.sage.tsv`, `Loop-link`, `Multivalent`),
  `Topology` (`a1b`, `a1a`, `loop`, `a2b`, `a1b1c`, ...), `Peptides` (how
  many), `Sequence` (the peptides, `-` between them) and `Crosslinks`: each
  link in its proteins, `RPAB5_YEAST:K59-RPB2_YEAST:K813` (UniProt entry names;
  the first protein of a peptide found in several), `;` between the links of
  a species.
* **Scores:** `Score` (what the FDR ranks: a pair's weaker peptide, a
  loop-link's or species' hyperscore, each with its `diagnostic_bonus` and a
  pair with its `partner_bonus`), `Hyperscore` (the joint score), `Stub
  peaks` and `Topology peaks` (MS-cleavable linkers), `Crosslinker`.
* **The spectrum:** `Spectrum file`, `Scan`, `RT [min]`, `Ion mobility
  [1/K0]`, `CCS [A^2]`, `Ion mobility start [1/K0]`, `Ion mobility end
  [1/K0]` and `Ion mobility FWHM [1/K0]` (timsTOF: see
  [Ion mobility](#ion-mobility)), `Charge`, `Precursor m/z` (of the precursor the match
  was made against: the instrument's, or one XNova found in the MS1 scans or
  a precursor list gave, `exp_mz` of `crosslinks.sage.tsv`), `Calculated m/z`
  (the crosslink's at that charge), `Instrument m/z` (what the spectrum's file
  records for its precursor), `Experimental mass [Da]`, `Calculated mass
  [Da]` (neutral masses) and `Mass error [ppm]`. See
  [Output columns](#output-columns) for the m/z values.
* **Each peptide**, in columns of its own: `A` and `B` for a pair, `A` for a
  loop-link, and `A`, `B`, `C`, ... for the peptides of a multivalent species
  in its order (copies of one peptide each have their own), as many as the
  largest species in the file has: `Peptide`, `Modified peptide` (as in
  `crosslinks.sage.tsv`), `Link sites` (residue and 1-based position in the
  peptide; two or more for a loop-link or a peptide with several links),
  `Proteins`, `Peptide start` (1-based, in each protein), `Protein link sites`
  (in each protein, `;` between proteins), `Score` (the peptide's own) and
  `Matched ions`.

## Unique-crosslink report

`crosslinks_unique.csv` has one row per unique crosslink: a peptide pair, a
loop-link or a multivalent species, with its link sites (modified forms of a
peptide apart, as the crosslink q-value counts them), for every crosslink with
a target CSM accepted at 5% FDR. Its `High` rows (a CSM accepted at 1%) are
the unique crosslinks the log and sage-gui count at 1% FDR, so the figure on
the screen is a number of rows of this file. High rows come first, then by the
crosslink q-value and the best CSM.

* `Confidence`, `Crosslink q-value`, `Best CSM q-value`, `CSMs at 1% FDR` and
  `CSMs at 5% FDR` (how many spectra show it), then `Crosslink type`,
  `Topology`, `Peptides`, `Sequence` and `Crosslinks` as in the CSM report.
* `Best score` and `Best hyperscore`, `Charges` (of its CSMs, `;` between
  them), `Calculated mass [Da]` (one per crosslink: its peptides and links),
  `Calculated m/z` (at each of `Charges`, in that order), `Ion mobility
  [1/K0]` and `CCS [A^2]` (timsTOF: at each of `Charges`, the median of its
  CSMs at that charge; an empty slot for a charge without one), `Spectrum
  files` (how many have a CSM of it), `Crosslinker`, and its best CSM: `Best
  CSM ID` (`psm_id`, also the `CSM ID` of the CSM report), `Best CSM spectrum
  file`, `Best CSM scan`, `Best CSM charge`, `Best CSM precursor m/z`, `Best
  CSM calculated m/z`, `Best CSM instrument m/z`, `Best CSM mass error [ppm]`,
  `Best CSM ion mobility [1/K0]`, `Best CSM CCS [A^2]` and `Best CSM ion
  mobility start`, `end` and `FWHM [1/K0]` (as the CSM report's columns of
  those names).
* Each peptide's columns as in the CSM report, without its score: `Peptide`,
  `Modified peptide`, `Link sites`, `Proteins`, `Peptide start` and `Protein
  link sites`.

**Why the files hold more rows than the crosslinks counted.** One crosslink is
usually seen in several spectra (charge states, repeated MS2 scans, several
runs), and each spectrum is a row of `crosslinks_CSMs.csv` and
`crosslinks_FDRfiltered.sage.tsv`; on two HEK293T BS3 runs there were about
three CSMs per crosslink. `crosslinks_CSMs.csv` also holds the Medium (5%)
rows, and `crosslinks.sage.tsv` every candidate match, decoys and matches far
above 1% included. And the unique crosslinks count loop-links too, which in
lysates can be most of them: the log and sage-gui give them apart (two-peptide
crosslinks, of them inter-protein, loop-links, multivalent species).

## Output columns

`link_a` / `link_b` are 1-based residue positions *within* `peptide_a` /
`peptide_b`. For a loop-link, both are positions on `peptide_a`. `label` is 1 for
target-target, -1 otherwise; `class` is `TT`/`TD`/`DD` (loop-links: `TT`/`DD`).
`matched_a` / `matched_b` count all matched fragment ions of each peptide;
`linked_a` / `linked_b` count those that carry the linker (non-cleavable linkers
only, see `min_linked_peaks`). With two crosslink databases, `database_a` /
`database_b` say which one each peptide is from (`1`, `2` or `1+2`).
`precursor` says which of its spectrum's precursors the match explains: 0 the
instrument's, 1 and up those found in its MS1 scans or listed for it (see
[Precursors](#precursors)); `expmass`, `charge` and `precursor_ppm` are that
precursor's.

**m/z values**, after `charge`:

* `exp_mz`: the m/z of that precursor, `expmass` / `charge` + the proton
  mass. For `precursor` 1 and up it is XNova's corrected value.
* `calc_mz`: the crosslink's calculated (exact) m/z at `charge`, from
  `calcmass`.
* `instrument_mz`: the m/z the spectrum's file records for its precursor (the
  instrument's, precursor 0), whichever precursor the match was made against.
  For `precursor` 0 it is `exp_mz`, to the f32 precision the masses are held
  in (about 0.0001); for 1 and up it shows what XNova changed.

With an `isotope_error` (in Da), the monoisotopic m/z that `precursor_ppm`
compares with `calc_mz` is `exp_mz` - `isotope_error` / `charge`. The values
have 5 decimals and are empty when unknown. The CSM and unique-crosslink
reports give them too (`Precursor m/z`, `Calculated m/z`, `Instrument m/z`),
and the linear tables: `results.sage.tsv` (and `results.sage.parquet`) has
`exp_mz` and `calc_mz` after `charge` (the linear search uses the instrument's
precursor, so `exp_mz` is its m/z), `peptides.sage.tsv` `calc_mz` at each of
its `charges`, and `crosslinks.lfq.tsv` `calc_mz` at its `charge` (empty when
the charge is -1).

### Ion mobility

**Ion mobility values** (timsTOF), after `ion_mobility`:

* `ion_mobility`: the precursor's 1/K0 (V·s/cm²), the apex the instrument
  recorded for it (`Precursors.ScanNumber`), on the instrument's calibrated
  scale (`bruker_config.ion_mobility_scale`).
* `ccs`: its collision cross section in Å², from `ion_mobility`, `exp_mz` and
  `charge`: the Mason-Schamp equation with nitrogen as the drift gas at
  305 K, as Bruker's software converts timsTOF mobilities. 2 decimals.
* `ion_mobility_start`, `ion_mobility_end` and `ion_mobility_fwhm`: the
  precursor's peak along 1/K0, a Gaussian fitted to its ions in its parent
  MS1 frame (the frame the instrument picked it from). `start` and `end` are
  the Gaussian's centre -/+ 2 sigma (95% of its ions, `start` the lower 1/K0)
  and `fwhm` its full width at half maximum (2.355 sigma). 5 decimals.

A timsTOF does not record how wide a precursor's peak is: its PASEF isolation
window has the same width for every precursor of a run (24 scans on a timsTOF
SCP, 25 on a timsTOF Pro), centred on the recorded apex. So XNova measures it:

* it sums the parent frame's ions within 15 ppm of the precursor's first four
  isotope peaks (its largest peak when it has no charge) at each scan, within
  0.05 1/K0 of the apex, on the frame's own m/z calibration, after moving the
  m/z windows (by up to 25 ppm) onto the precursor's own peaks;
* it smooths the profile a little (sigma 0.001 1/K0), climbs from the recorded
  apex to the top of the peak that holds it, and fits a Gaussian to that peak
  (down to a tenth of its height, or to the valley before a neighbouring
  peak), taking the smoothing back out of its width;
* a peak with fewer than 20 ion hits between its start and end is too thin to
  measure, and its columns are left empty.

The Gaussian's centre is midway between `start` and `end`; it need not be
the recorded apex exactly. Neighbouring MS1 frames are not added: the peak of
one precursor moves from frame to frame, so a sum of several frames is wider
than any of them. On RNA Pol II (timsTOF SCP, 21 runs), 96% of the CSMs at 1%
got a peak, with a median FWHM of 0.012 1/K0 (1/K0 / FWHM 72), and the
recorded apex lay between `start` and `end` for 97.7% of all rows. On 2018
timsTOF Pro runs (PXD014777), whose MS1 frames hold far fewer ion events (each
ten to twenty times as intense), 1.6% of the precursors reach 20 hits. Measuring takes a few seconds per run (it decodes the MS1
frames, which hold most of a run's data); `bruker_config.mobility_peaks:
false` (sage-gui: Tolerances & spectra > timsTOF ion mobility peaks) turns it
off.

**Only for spectra with ion mobility.** Thermo instruments have no ion
mobility, so a search of Thermo `.raw` files (or of any spectra without it,
Orbitrap mzML or MGF) has none of these columns: the crosslink TSVs, both
reports, `results.sage.tsv` and `results.sage.parquet` leave every ion
mobility column out, `ion_mobility` and the CSM report's `Ion mobility [1/K0]`
included. A search with timsTOF data has them, empty in the rows of any other
runs. timsTOF data read from mzML gets `ccs` but no peak (there are no MS1
frames to measure, nor for DIA-PASEF runs, which have no DDA precursors). The CSM
and unique-crosslink reports give them too (1/K0 to 4 decimals), and the
linear tables: `results.sage.tsv` (and `results.sage.parquet`, NaN where
unknown) has `ccs`, `ion_mobility_start`, `ion_mobility_end` and
`ion_mobility_fwhm` after `delta_mobility`.

`rank` orders a spectrum's matches by hyperscore (`report_psms` of them are
written). Only rank 1 takes part in the FDR.

`diagnostic_ions` names the crosslinker's diagnostic ions found in the
spectrum for this match, `;` between them (see [Diagnostic ions](#diagnostic-ions));
`diagnostic_bonus` is what they added to the match's FDR score (0 unless
`diagnostic_scoring` is on).

`delta_next` is the match's lead in hyperscore over the next candidate of its
spectrum that is another crosslink (other peptides or link sites). It counts
every candidate the search scored, whatever `report_psms` keeps; with none, it
is the hyperscore. Up to v2.0.0 it was the lead over the next reported match,
so with one match per spectrum it was the hyperscore itself.

**The partner's evidence.** These columns are for two-peptide matches (since
v2.1.6). `partner_margin` (with `stub_peaks`) counts in the FDR when the
search ranks its pairs by the partner's evidence, as `partner_bonus` (see
[FDR](#fdr-of-crosslink-searches)); the others are reported only.

In a search against a whole proteome, most false matches have one right
peptide and a wrong partner: of the ribosome library's spectra mixed with HEK
peptides and searched against 20,334 proteins, 71% of the wrong top matches
did.

The columns look at every candidate pair the search scored for the spectrum,
at any precursor charge or mass, whatever `report_psms` keeps. They describe the
partners of `peptide_a`, the better-supported peptide (`score_a` >= `score_b`).

* `partners`: how many partner peptides of `peptide_a` the candidates hold,
  this match's `peptide_b` included.
* `partner_margin`: `score_b` minus the best score of another partner of
  `peptide_a`. Empty when there is none.
* `partner_mean`, `partner_sd`: the mean and standard deviation of the other
  partners' scores, each partner by its best. Empty when there is none, the
  deviation with fewer than two.
* `stub_intensity` (MS-cleavable linkers): the share of the spectrum's peak
  intensity in the peaks of either peptide with a stub of the linker. These are
  the peaks `stub_peaks` counts, with every stub and at charges 1 to the
  precursor's minus one.
* `partner_bonus`: what the partner's evidence added to the pair's FDR score:
  `partner_margin` up to 20 (20 when it is empty), plus 3 per stub peak of the
  partner. 0 when the search ranked its pairs by the weaker peptide alone, and
  for other matches.

They are empty for loop-links and multivalent species, and `stub_intensity` for
non-cleavable linkers.

**Retention time.** For two-peptide matches, when the retention-time check ran
(see [FDR](#fdr-of-crosslink-searches)):

* `rt_predicted`: the retention time the run's model predicts for the pair from
  the residues of both peptides, in the units of `rt`.
* `rt_error`: `rt` minus `rt_predicted`, in robust standard deviations of the
  run's confident pairs. Beyond +-5 the match keeps its row with q = 1.

Both are empty for loop-links and multivalent species, and when the check was
off or had too few confident pairs to learn from.

`charge_guessed` is `true` for a precursor without a recorded charge, searched
at each charge of `precursor_charge`: its matches have FDR groups of their own
(see [FDR](#fdr-of-crosslink-searches)). It sits after `rt_error`, before the
`abs_pos_` columns.

`overlap` compares a pair's two sequences, with I and L alike and modifications
set aside: `identical` for one sequence twice (such pairs have an FDR group of
their own, see [FDR](#fdr-of-crosslink-searches)), `nested` when one peptide
lies inside the other, as when they are a missed cleavage apart, and empty
otherwise (and for loop-links and multivalent species). Nested pairs share
fragments as copies of one peptide do, but decoy pairs seldom nest, so the
decoys cannot tell how many of them are false: read them with care.

`abs_pos_a` / `abs_pos_b` give the link residues' positions in their proteins
(1-based, the protein sequence's own numbering): `abs_pos_a` is `link_a` in each
protein of `proteins_a`, `abs_pos_b` is `link_b` in each protein of `proteins_b`
(for a loop-link, both are in `proteins_a`). A peptide in several proteins has
one position per protein, separated by `;` in the order of its proteins. A
multivalent search adds `abs_pos_c`, `abs_pos_d`, ... (as many as the largest
species can have peptides); for a multivalent species, `abs_pos_a`, `abs_pos_b`,
`abs_pos_c`, ... are its peptides `[1]`, `[2]`, `[3]`, ... of the `species`
column, each with all its link residues separated by `,`. A decoy peptide is
placed where its target peptide is; `?` where a peptide is not found in its
protein's sequence. `crosslinks_CSMs.csv` gives the same as `Protein link sites A`,
`B`, ... (with the residue, e.g. `K1246`).

## Crosslinked proteins as FASTA files

Every crosslink search also writes the proteins of its crosslinks as FASTA
files, at three FDR levels:

| File | Proteins of the crosslinks at |
|---|---|
| `xlinkProtein_1pctFDR.fasta` | 1% FDR |
| `xlinkProtein_5pctFDR.fasta` | 5% FDR |
| `xlinkProtein_10pctFDR.fasta` | 10% FDR |

A smaller database of only the proteins found crosslinked, e.g. for a second
search or for structural modelling. Each protein is copied from the search's
FASTA file (or both crosslink databases) as it was there, header line and
all, in the file's order. Each level holds the proteins of the levels below
it.

* A crosslink-spectrum match counts at a level when it is target-target and
  **both** its CSM q-value (`spectrum_q`) and its crosslink q-value
  (`crosslink_q`) are at or below it, as in `crosslinks_FDRfiltered.sage.tsv`
  (at 1%) and the crosslink plot: the file holds the proteins of the
  crosslinks at that FDR. (Up to v1.9.0 either q-value was enough, which took
  in proteins of crosslinks well over the level; see
  [FDR of crosslink searches](#fdr-of-crosslink-searches).)
* Both peptides of a pair, the peptide of a loop-link and every peptide of a
  multivalent species count, each with every protein it is found in (a
  peptide shared by several proteins brings all of them).
* A level without crosslinks writes no file.

## Files for xiVIEW, ProXL and PRIDE

Every crosslink search also writes three files for viewers and repositories, next
to `crosslinks.sage.tsv`:

* **`crosslinks.mzid`**: the standard format, mzIdentML 1.3.0 following the PSI
  [crosslinking extension 1.0.0](https://github.com/HUPO-PSI/mzIdentML). This is
  what the current xiVIEW takes (including a local installation, whose loader
  reads mzIdentML only) and what PRIDE expects for crosslinking submissions.
  * Each crosslinked species is a donor/acceptor pair of `<Peptide>`s; the donor
    carries the linker mass and the reagent term (XLMOD; UNIMOD `Xlink:EDC` for
    EDC), the acceptor a zero mass. The donor is the end that reacts with the
    first site (EDC: the amine), otherwise the longer peptide.
  * A crosslink-spectrum match is two `<SpectrumIdentificationItem>`s sharing
    "crosslink spectrum identification item"; loop-links are included as
    "looplink spectrum identification item" on a peptide with both ends.
  * All matches and decoys are included (`isDecoy`), so a repository or reader
    can check the FDR. `passThreshold` is true for the matches accepted at 1%
    FDR (target-target, both the CSM and the crosslink q-value ≤ 0.01: the rows
    of `crosslinks_FDRfiltered.sage.tsv`), never for a decoy; `<Threshold>`
    names both q-values. Scores: `PSM-level q-value` (MS:1002354), and
    `Sage:crosslink q-value`, `Sage:hyperscore`, `Sage:delta next` as user
    parameters (PSI-MS has no Sage score terms).
  * Cleavable linkers carry "crosslinker cleavage characteristics" for their
    stubs (DSSO: `A:54.01056:ST`, `S:103.9932:A`, `T:85.98264:A`, as in the
    specification).
  * Fragment and precursor tolerances are written symmetric (the wider side):
    xiVIEW rejects unequal plus and minus values.
  * Modifications named `UNIMOD:n` for common entries get their UNIMOD term;
    others are "unknown modification" with the name or mass.
  * Spectra are referenced as in the table below (xiVIEW column); upload the
    mzML/MGF files and the FASTA with it. It is not written when there are no
    matches (mzIdentML needs at least one identification).
* **`crosslinks_xiView.csv`** for [xiVIEW](https://github.com/colin-combe/CLMS-UI)
  (to upload to a xiVIEW server; to view results on this computer, see
  [xiVIEW on this computer](#xiview-on-this-computer)),
  in the CSV layout its importer reads (`PepSeq1`, `PepPos1`, `LinkPos1`,
  `Protein1`, `Decoy1`, ... `PeakListFileName`, `ScanId`). Upload it with the
  FASTA (and, to see annotated spectra, the mzML files: `ScanId` is the mzML
  spectrum id). It holds the two-peptide matches accepted at 1% FDR:
  target-target, both the CSM and the crosslink q-value ≤ 0.01, the crosslinks
  of `crosslinks_FDRfiltered.sage.tsv` (the log says how many). No decoys and
  one match per spectrum, so every row has `PassThreshold` `True` and
  `Decoy1`/`Decoy2` `False`. Modifications follow their residue as a mass, e.g.
  `M(15.9949)`. Loop-links are left out: the CSV format cannot describe them
  (the log says how many; `crosslinks.mzid` has them).
* **`crosslinks_proXL.xml`** for [ProXL](https://proxl-ms.org/), valid against the
  ProXL XML schema. It holds rank-1 target-target crosslinks and loop-links grouped
  into reported peptides, with Sage's `crosslink q-value`, `PSM q-value`,
  `hyperscore` and `delta next` as filterable annotations (default filter:
  crosslink q-value and PSM q-value ≤ 0.01, the matches of
  `crosslinks_FDRfiltered.sage.tsv`), the linker (mass, cleaved stub masses, reactive
  ends), static and variable modifications, and the matched protein sequences.
  Upload it with the same FASTA and mzML files. It is not written when there are
  no target matches (ProXL rejects an empty file). The linker is named after the
  reagent (`dss`, `bs3`, `dsg`, `bs2g`, `dsso`, `dsbu`, `dsau`, `dspu`, `clixlink`, `phox`,
  `tbdspp`, `edc`, `dmtmm`, `sda`, `tg2`; a custom
  mass is `custom`) and always carries its mass and reactive ends.

Peptide positions in proteins come from the FASTA; a decoy peptide is placed
where its target peptide is.

### Viewing spectra alongside the crosslinks

Both viewers read the spectra from the files you searched; upload them together
with the export and the FASTA, **under the names written in the export**:

| Searched file | xiVIEW (`PeakListFileName`, `ScanId`) | ProXL (`scan_file_name`, `scan_number`) |
|---|---|---|
| `run.mzML` | `run.mzML`, the mzML spectrum id | `run.mzML`, the scan number (below) |
| `run.mzML.gz` | `run.mzML` (xiVIEW also accepts the `.gz`) | `run.mzML`: upload it **uncompressed** |
| `run.mgf` | `run.mgf`, `index=N` (position in the file) | none: ProXL does not read MGF |
| Bruker `.d` | neither viewer reads `.d`; convert to mzML for spectra | none |

ProXL numbers mzML scans like its reader (JRAP): the number after `scan=` (Thermo
ids) or `scanId=`, or the id itself if it is a number, otherwise the spectrum's
position in the file + 1. Where the ids alone are not enough (MGF; mzML ids such
as `spectrum=2442`), Sage reads the spectrum positions from the file again after
the search.

These references were checked against the viewers' own readers: pyteomics
`get_by_id` / MGF index lookup as xiVIEW's importer uses them, and JRAP's scan
numbering from ProXL's importer.

## xiVIEW on this computer

`sage-gui` runs [xiVIEW](https://github.com/Rappsilber-Laboratory/xiview) (the
Rappsilber lab's crosslink viewer) on this computer with XNova's results: **Open
in xiVIEW** (bottom bar, Progress tab, Annotated spectra tab) or
`sage-gui --xiview <results folder>` opens it in your web browser. Nothing is
uploaded and no database or Python is needed.

* sage-gui serves the xiVIEW web app (the `xiview` folder next to sage-gui.exe)
  on `127.0.0.1` while it is open, and answers xiVIEW's data requests itself from
  the results folder, in the form of the PRIDE crosslinking API that xiVIEW
  normally reads (matches, peptides, proteins, search settings).
* All of xiVIEW works: network (xiNET), matrix, circular, alignment, 3D structure
  (load a PDB file or fetch one), distance histograms, filters, selection
  tables, exports and the annotated spectra (xiSPEC), including **View Spectra
  Only**. UniProt features and PDB structures are downloaded when those views
  use them; the rest works offline.
* **FDR: XNova's.** xiVIEW gets the crosslink matches XNova's reports accept at
  the FDR chosen next to the button (1% by default, 5% or 10%): target-target,
  the best match of each spectrum, with both the CSM q-value and the crosslink
  q-value within it. At 1% these are the rows of
  `crosslinks_FDRfiltered.sage.tsv` (a multivalent species as one match per
  link, below). All are shown as passing ("Stored validation"). Decoys are not
  sent, so xiVIEW's own decoy-based "In-browser FDR" is not used. Scores:
  `XNova:hyperscore` (the default) and `XNova:q-value` (the crosslink
  q-value).
* xiVIEW counts crosslinks by residue pair: the peptide forms of one link
  (missed cleavages, modifications) are one crosslink there, so it shows fewer
  crosslinks than the unique-crosslink report holds at the same level.
* Loop-links are shown on their peptide (in the spectrum viewer, the link as a
  bracket).
* **Multivalent crosslinks:**
  * Network, circle (and matrix, 3D) views: each link of a species is a
    crosslink between its residues (a homodimer's same-residue links as
    homomultimer links), drawn **dash-dotted**. XNova loads link metadata with
    the data: `Multivalent` (the topology, `a2a`, `a1b1a`) and `Multivalent
    species` (the species by its links, e.g. `a1b1a: RPO21 K695–RPB3 K161 +
    RPO21 K695–RPB3 K165`, the same on every link of it). Both are link colour
    schemes: **colour by "Multivalent species"** to give each species its own
    colour (other links grey); they are also shown with the links and can be
    filtered on.
  * Spectrum viewer: every link of a species opens the whole species, every
    peptide a row (peptides 3 and 4 in gold and grey) lined up at its linked
    residues, every link a line (the link of the selected match first). Fragments
    are named by the peptides they carry through the links: `b4+P`, `b14+2P`
    (two more peptides), `P+P+A` (two peptides still joined after one linker
    broke, with the stub). The precursor counts one linker per link.
* Proteins are named by gene (from the FASTA) and looked up in UniProt by their
  accession; decoys are `DECOY_<accession>`.
* **Annotated spectra:** the fragments come from Annotator's engine as in
  XNova's Annotated spectra tab, and MS-cleavable linker stub ions (`P+A`,
  `y6+S`, `b26+T+S`) from XNova's own stub search; they are converted to the
  format xiSPEC reads, with the isotope peaks of each matched ion grouped. In a
  sample of 49 spectra from the Pol II DSSO runs (crosslinks, loop-links and
  multivalent species), every peak XNova's viewer explains (a/b/y, precursor
  and stub ions) was annotated in xiSPEC too (xiSPEC also marks their isotope
  peaks). Changing xiSPEC's settings
  (tolerance, ion types, modifications) re-annotates the spectrum locally.
* Spectra are read as Sage read them (timsTOF `.d` included, by spectrum id):
  timsTOF runs are opened in the background and kept open, mzML / MGF files read
  once, so a spectrum opens in a fraction of a second. **Keep sage-gui open**
  while you use xiVIEW: it serves the data and spectra; if it was closed, a
  spectrum click says so (open the results again with Open in xiVIEW).
* **Credit and citation.** xiVIEW, with xiNET and xiSPEC, is the work of the
  [Rappsilber Laboratory](https://www.rappsilberlab.org/) (Colin Combe, Martin
  Graham, Lars Kolbowski, Lutz Fischer, Juri Rappsilber): please cite xiVIEW
  (Combe et al., *J. Mol. Biol.* 2024, doi:10.1016/j.jmb.2024.168656), and
  xiSPEC (Kolbowski et al., *Nucleic Acids Res.* 2018, doi:10.1093/nar/gky353)
  and xiNET (Combe et al., *Mol. Cell. Proteomics* 2015,
  doi:10.1074/mcp.O114.042259) when you use them. Repositories:
  [xiview](https://github.com/Rappsilber-Laboratory/xiview) (GPL-3.0),
  [xiview-server](https://github.com/Rappsilber-Laboratory/xiview-server)
  (Apache-2.0); the data API XNova answers is the PRIDE Crosslinking
  Resource's, [crosslinking-api](https://github.com/PRIDE-Archive/crosslinking-api)
  (PRIDE team, EMBL-EBI, and the Rappsilber Laboratory; data model from
  [mzidentml-reader](https://github.com/PRIDE-Archive/mzidentml-reader)), and the
  annotation format xiSPEC reads is
  [xiAnnotator](https://github.com/Rappsilber-Laboratory/xiAnnotator)'s. See the
  README's Citation and Acknowledgments.
* xiVIEW (GPL-3.0) stays a separate program served to the browser; it is built
  from source at a pinned commit by `xiview/build_xiview.py`, with the changes
  listed in `xiview/source_fixes.py`: the spectrum viewer's settings (their
  re-annotation was dropped) and loop-links (their spectrum did not open), and
  the multivalent display above (any number of peptides and links in the
  spectrum viewer, XNova's link metadata, dash-dotted links). See the
  `SOURCE.md` in the `xiview` folder.

## Annotated spectra

`sage-gui` shows the annotated spectrum of any match on its **Annotated
spectra** tab, with the engine of [Annotator](https://github.com/snijderlab/annotator)
(Snijder lab) built in: `mzcore` parses the ProForma peptidoform, `mzannotate`
generates and matches its fragments. Nothing else needs to be installed.

* Open it with **View spectra** after a search (bottom bar or Progress tab), by
  loading any results folder on the tab, or with `sage-gui --view <folder>`.
* The list holds the matches of `results.sage.tsv` and `crosslinks.sage.tsv`,
  filtered by kind (linear, crosslinks, loop-links, multivalent, in any
  combination), targets, spectrum q-value and a text search (peptide, protein,
  scan), best score first. The Up and Down arrow keys step through it.
* For the match picked: its spectrum with each peak coloured by ion series and
  labelled (`y7`, `b5²+`, `y4-H2O`; in a crosslink `1:` / `2:` name the
  peptide), zoom and pan, hover for m/z, mass error and every interpretation; the
  backbone ions seen on each peptide; and a table of matched fragments. The
  fragmentation model (CID / HCD by default, with DSSO / DSBU stub ions; ETD,
  EThcD, EAD, All) and the search's fragment tolerance are Annotator's.
* Under the spectrum, each peptide's residues with the backbone ions seen: a hook
  over the right of a residue for an N-terminal (a/b/c) ion ending there, one
  under its left for a C-terminal (x/y/z) ion starting there (b blue, y red).
  A crosslinked pair is drawn as two rows with the linked residues aligned and
  joined by a **bridge** labelled with the linker; a loop-link as a bracket
  under its peptide.
  Left of each crosslinked peptide: `peptide 1 · RPO21` (the gene, else the
  UniProt entry name), the protein's name, and the link residues' positions in
  the protein (`K1246`), read from the search's FASTA. A peptide in more
  proteins shows `+ n`; hover for every protein and position. Decoys show
  their target's positions.
* The crosslinker's **diagnostic ions** (see [Diagnostic ions](#diagnostic-ions))
  are drawn in violet, a colour no ion series or stub has, with their name
  (`M3`, `IM-NH3²+`) in front of any other interpretation of the peak. The
  legend lists every diagnostic ion of the crosslinker, dimmed when it was not
  found; hover for its description, mass and the peaks it matched.
* MS-cleavable linkers: ions carrying a **stub** are found for each peptide
  (the peptide alone with the stub on its linked residue, fragmented by
  Annotator's engine) and shown in the stub's colour (DSSO: A alkene teal, T
  thiol amber, S sulfenic acid magenta; DSBU: Bu, BuUr; DSAU: Ac, AcUr; DSPU:
  Pr, PrUr; cliXlink's alkyne arm
  A', T', S'):
  * the whole peptide + stub (the doublet peaks, at every charge below the
    precursor's) as a triangle on the bridge pointing at that peptide;
  * fragment ions holding the linked residue + stub as hooks with the same
    directionality as the plain series, nested outside them, one per stub;
  * on the peaks as `y6+S`, `P+A²+`; hover the map for every stub ion with its
    observed m/z and error.

  On the DSSO Pol II run, both peptides showed peptide + stub ions in 39 of 40
  crosslink spectra (9 of 40 with the same peptidoforms on other spectra).
* Multivalent species: every peptide is a row, its link residues shaded, and
  each link a bridge labelled `XL1`, `XL2`, … as in the ProForma (rows are
  ordered so that linked peptides are neighbours where possible; a link that
  skips a row runs along a lane right of the rows). MS-cleavable linkers, as
  the search scores them: once every linker broke each peptide keeps one stub
  per link residue, so
  * a peptide with one link shows its peptide + stub peaks as triangles at its
    end of that bridge, and one with two or more links its peptide + stubs
    peaks (`P+A+S`, the triplets) after its row;
  * fragment ions carry one stub per link residue they hold (`y8+S`,
    `y17+A+S²+`), drawn as hooks in each stub's colour;
  * the parts still held together when only one linker broke (`{2,3}+A` from
    `a1b1c`), which show which peptides were linked to which, are triangles at
    that end of that bridge.

  Hover the map for every stub ion. With an asymmetric linker (cliXlink)
  either arm's stubs are looked for at every end, as the species does not
  record which way round each linker sits.
* **The spectrum and the map, linked.** Hover over a labelled peak, or click it
  to keep it, and the residues its ions hold are framed in the map and in
  bold, with their hooks or triangles drawn thicker and the other glyphs
  faded. A b/y ion that holds a link residue with the linker intact carries
  the whole partner (as Annotator's engine computes its mass), so both
  peptides are framed; a stub ion holds its own peptide only; an internal ion
  frames its stretch. The other way, hover over or click a hook, a nested stub
  hook or a stub triangle, and all its peaks are picked out in the spectrum
  (charges and neutral losses alike): a band behind each, a wider solid bar
  and every interpretation in bold, stacked where they would overlap, the
  other peaks faded. A line above the map names the ions with their observed
  m/z and mass error, and the residues they hold. Click again, elsewhere, or
  press Esc to let go.
* The header gives charge, scan, score, q-value, retention time, mass and mass
  error, the precursor m/z and, for timsTOF (Bruker `.d`) data, the precursor's
  ion mobility 1/K0 (V·s/cm²).
* **Export figure** saves the shown match as a publication figure: the spectrum
  (the current zoom, or the whole spectrum), labelled as in the viewer
  (internal fragments only with "label all matched peaks"), the peptide map with
  the bridge and stub glyphs, a legend, and optionally a title with the
  peptides, charge, scan, retention time and ion mobility, and (**picked
  ions**) the peak or glyph clicked picked out as on screen. Formats: SVG and PDF
  (vector, editable in Illustrator / Inkscape), PNG and TIFF at 300, 600 or
  1200 dpi; 7 inches wide (two-column width); white or transparent background
  (PNG and TIFF then carry an alpha channel; opaque figures have none).
* **Mobiligram…** (timsTOF data) opens the whole run as a mobiligram: every
  precursor Sage searched, by m/z and ion mobility 1/K0. The marker shape gives
  the charge (1+ plus, 2+ circle, 3+ triangle, 4+ square, 5+ diamond, 6+ and up
  downward triangle) and the colour the identification at 1% spectrum FDR:
  crosslinks between proteins (red, #FF523B), within a protein (orange, #FF9D35) and loop-links
  (pink) drawn on top with a dark outline, linear peptides (blue, 50%
  transparent) and precursors not identified (grey, can be hidden). One spectrum is one
  point: a crosslink beats a linear match of the same spectrum. Hover for m/z
  and 1/K0; click a legend entry to hide that class; with several runs, pick
  one or show all. **Save…** writes it as SVG or PDF (7 inches wide, white or
  transparent, optional title) with a legend of the colours (with counts) and
  the charge shapes. Needs `crosslinks.sage.tsv` from XNova 0.18 or later,
  which has an `ion_mobility` column. Precursors where Sage found no candidate
  peptide at all are not in Sage's result tables and so not shown.
  A search run from `sage-gui` on timsTOF data also writes mobiligrams by
  itself, into a `Mobiligrams` folder inside the results folder, as SVG and
  PDF (all precursors, white background, titled): one per MS file, named
  after it with `_MG` (`Bruker.d` → `Bruker_MG.svg`), and, when two or more
  MS files were searched, `Combined_Mobiligram.svg` / `.pdf` with all of them
  together (a single MS file gets only its `_MG` figure, which would show the
  same). Save… in the viewer suggests the same names. MS files without ion
  mobility (anything but timsTOF) get none.
* Spectra are read with Sage's own reader by Sage's spectrum ids, exactly as
  searched: mzML, MGF and, for Bruker `.d`, the precursor's spectrum merged over
  all its frames. The matches' peptidoforms are written as for the Annotator
  files below.
* Spectra are read in the background as they are needed: the match picked
  first, then the rows in view of runs already open. Bruker `.d` spectra are
  read one by one by their id, the same way the whole-run read gets each of
  them (identical peaks), so a spectrum shows within milliseconds. Opening a
  run takes about a second, so the runs of the shown matches are opened in
  the background when a results folder is loaded, two at a time, the best
  match's run first ("opening runs 5 of 21"); a run picked before its turn is
  opened right away. Each open run holds about 30 MB. mzML and MGF files have no
  index by spectrum id: each is read whole once, keeping the spectra of every
  match shown, the picked match's file first. The results folder itself is
  read in the background too.

On the DSSO Pol II timsTOF run, the annotated ions carry 31% of the intensity of
the matched spectra of linear PSMs and 18 to 22% for crosslinks, against 6 to 9%
when the same peptidoforms are put on other spectra.

### Files for the Annotator app

For the separate Annotator program, `"write_annotator": true` (or
`--write-annotator`; "write .annotator.csv files" in `sage-gui`) writes the
matches at 1% FDR (targets, rank 1):

* `results.annotator.csv`: linear PSMs at 1% spectrum FDR (also from
  `"linear_search": true`)
* `crosslinks.annotator.csv`: target-target crosslink-spectrum matches with
  both the CSM and the crosslink q-value at 1%, the rows of
  `crosslinks_FDRfiltered.sage.tsv` (up to v2.1.7: the CSM q-value alone)

Both are Annotator's "basic CSV" PSM format, `scan_index,sequence,raw_file,z,mode`:

```
scan_index,sequence,raw_file,z,mode
134649,FISTLQVK[XLMOD:02126#XL1]LYGR//K[#XL1]AAPSPISHVAEIR,C:\data\PolII.d,4,
```

* `sequence` is ProForma 2.0: a crosslink is `A[linker#XL1]...//B[#XL1]...`, a
  loop-link puts both ends on one peptide. The linker is its XLMOD term (DSS
  `XLMOD:02001`, BS3 `02000`, DSG `02006`, BS2G `02005`, DSSO `02126`, DSBU
  `02120`, DMTMM `02208`); EDC is `Formula:H-2O-1`, cliXlink and custom linkers
  their mass (Annotator's copy of XLMOD has no mass for cliXlink). A protein
  N-terminal link is written on the first residue: Annotator rejects crosslinks
  on a terminus, and every b ion contains both. Modifications keep their name
  when it is an ontology accession (`UNIMOD:35`), otherwise their mass.
* `scan_index` is the spectrum's 0-based position in its file as Annotator's
  reader (mzdata) numbers it: the mzML `index`, the MGF order, or for Bruker
  `.d` (DDA-PASEF) the position of the precursor's first PASEF window, computed
  from `analysis.tdf` (MS1 frames and every PASEF window count). Sage merges all
  frames of a precursor, so for a precursor fragmented in several frames
  Annotator shows the first frame's spectrum only.
* `mode` is empty: choose the fragmentation model in Annotator (its CID model
  includes DSSO / DSBU stub ions).

Open the spectrum files together with the CSV; Annotator matches each row's
`raw_file` against the open files by name:

```
annotator.exe run1.mzML run2.mzML results.annotator.csv crosslinks.annotator.csv
```

Annotator does not open Bruker `.d` folders from its command line: load the `.d`
with its raw file button, then the matches find their spectra.

Checked with Annotator's own libraries (mzident 0.2.1, mzcore, mzannotate,
mzdata 0.65): every row of a DSSO search of a timsTOF Pol II run (104 crosslinks,
9,618 PSMs) parses, its position holds the spectrum with Sage's precursor m/z,
and the expected fragments annotate (about twice the peaks of the neighbouring
spectrum); synthetic DSS, loop-link and EDC spectra from Sage's fragment model
annotate 98 to 100%.

## Crosslink plots (Circos)

`sage-gui` draws a search's crosslinks as a circular plot in the style of
[Circos](https://circos.ca) (Martin Krzywinski, Canada's Michael Smith Genome
Sciences Centre) with its own renderer: no Circos, Perl or internet connection
is needed, and the figure is the same in the window, in the exported files and
in the plots written after a search. Open it with **Crosslink plot...** on the
Annotated spectra tab.

* **Which crosslinks:** target CSMs of rank 1 in `crosslinks.sage.tsv` whose
  spectrum q-value and crosslink q-value are both at most the threshold (0.01
  by default): no decoys, and at 1% the matches of
  `crosslinks_FDRfiltered.sage.tsv`. Links between proteins, within a protein
  (two peptides of one protein), loop-links and the links of multivalent
  species can each be shown or left out.
* **One link per pair of residues:** every CSM of the same two residues makes
  one link, whichever kinds of match saw them. Its colour is the first of
  two peptides, loop-link, multivalent, so a pair seen both as a crosslink and
  in a multivalent species is drawn once, as the crosslink. **CSMs ≥** leaves
  out links seen fewer times. The CSM counts (each link's, the sites track's,
  the legend's) count each spectrum once: a multivalent species with two links
  is one CSM in the legend.
* **Two copies of a protein linked at one residue** (identical peptides at the
  same site, a homodimer's interface) are a small loop into the circle at that
  residue, in the link's colour, with a row of their own in the legend (**two
  copies, same residue**).
* **Shared peptides:** a peptide found in several proteins (or in several
  places of one) is drawn once, where the search's other evidence points: the
  protein with the most of the accepted peptides (crosslinked or linear)
  found in it and in no other protein, then the most found in it at all; when
  that is even, the canonical entry before an isoform (`P14618` before
  `P14618-2`), then Sage's order. A protein left out of the plot is used
  last, so its shared peptides move to another protein that holds them. Two
  peptides Sage found in one protein (`intra_protein`), and loop-links, are
  drawn in one protein holding both, so the plot's links between and within
  proteins are the reports' inter- and intra-protein crosslinks. The link is
  **dashed** when the peptide is in more than one entry (isoforms of one entry
  count as one protein; for two peptides of one protein, when more than one
  entry holds both) or twice in one protein, and stays solid if one of its
  CSMs has peptides of one protein only.
* **Proteins** are the arcs of the circle, scaled to their length, the protein
  with the most links first, clockwise from the start angle. Reorder them
  (⏶ ⏷), label them (the gene name by default), colour them, or leave them out.
* **Tracks**, inside the ring: the crosslinked residues (CSMs per site), the
  sequence coverage of the linear search (its target peptides at the same
  q-value), the linker's reactive residues (e.g. every K for DSSO; taken from
  the search's crosslinker unless given), and your own regions from a
  tab-separated annotation file:

  ```
  protein                 start   end    label        colour (optional)
  RPB1                    1       345    clamp core   #4e79a7
  sp|P08518|RPB2_YEAST    700     1000   lobe
  ```

  The protein may be named by accession, entry name, gene or label. A header
  line and lines starting with `#` are skipped; proteins not in the plot are
  listed under the annotation file's name.
* **Links** are coloured by kind (in the mobiligram's colours), by protein, by
  score, crosslink q-value or number of CSMs (a gradient between two colours of
  your choice), or in one colour; wider for more CSMs or not, with their
  opacity and curvature.
* **Highlights:** crosslinks picked out in a colour of their own, drawn wider
  (**width ×**) and on top of the others: one crosslink (picked from a list of
  every crosslink, most CSMs first, searched by protein or residue, e.g.
  `RPB2 K813`), every crosslink of a protein, those between two proteins (or
  within one), a kind of crosslink (between proteins, within a protein,
  loop-links, multivalent), or those with an end in a stretch of a protein.
  A crosslink takes the colour of the first highlight that picks it; reorder
  them with ⏶ ⏷, untick one to keep it without drawing it. **Dim the others**
  draws the crosslinks no highlight picks in grey (or a colour of your
  choice), fainter. Each highlight is a row of the legend, with the number of
  crosslinks it colours, under its own text or what it picks. The Circos
  files colour them the same (`hl1`, `hl2`, ... in `circos.conf`), wider and
  on top (`z`).
* **Legend:** in the corner of your choice. The circle keeps clear of it:
  it moves away from the legend and, only if that is not enough, is drawn
  smaller, so that labels, tick numbers and legend never overlap.
* **Text:** the font, picked from those installed on the computer (or typed
  as a list of fonts in order of preference, as in CSS), and for each kind of
  text (title, protein labels, tick numbers, legend, annotation labels) its
  size in points, bold and italic; **smaller** and **larger** change every
  size at once. PDF and PNG carry the font; an SVG names it, so whoever opens
  the SVG needs it installed, or gets the next font of the list. Italic and
  bold need the font's italic and bold faces. The Circos input files take the
  same sizes, bold and italic, in Circos' own fonts.
* **Export:** **Save figure...** as SVG or PDF (vector), or PNG or TIFF at 72
  to 1200 dpi. **Circos files...** writes the plot as input for Circos itself.
  **Table...** writes the number of crosslinks between each pair of proteins
  for Circos' [table viewer](https://mk.bcgsc.ca/tableviewer/). **All to
  results folder** writes all of them to `circos/`.

After every crosslink search, `sage-gui` writes these to the `circos` folder
of the results, in the default template's style (below) or the built-in one:

| File | Content |
|---|---|
| `crosslinks_circos.svg`, `.pdf`, `.png` | The plot (the PNG at 300 dpi) |
| `circos_style.json` | The style it was drawn in, to load again or share |
| `crosslink_table.txt` | Crosslinks between each pair of proteins, for the table viewer |
| `circos_input/` | `karyotype.txt`, `links.txt`, the track files and `circos.conf`: run `circos -conf circos.conf` in this folder |

`sage-gui --circos <results folder> [style.json | template name]` writes the
same without opening a window. The Circos input files follow Circos's
documented formats but have not yet been run through Circos itself; please
report any problem. Circos draws neither dashes nor loops: in `links.txt`,
`shared=1` marks a link of shared peptides and `same_residue=1` a residue
linked to itself (a link of zero length, which Circos leaves out).

### Templates

A plot's style can be saved under a name, **Templates > Save as** in the
**Crosslink plot** window, and applied to other results (**Apply**) to give
their plot the same look, so that a series of figures, or a paper's, match. A
template holds everything about the plot but its proteins: the crosslinks
drawn (thresholds and kinds), the ring, labels, ticks and tracks, link colours
and widths, the canvas size, background and legend, the font and each text's
size, bold and italic. Tick
**with these proteins** to also keep which proteins are shown, their order,
labels and colours (palette colours as they are when saved), the annotation
file and the title. They are matched by accession in other results: for the
same complex across experiments. A template without proteins leaves each
plot's own. Highlights follow the same rule: those of a kind of crosslink
belong to the style, those of proteins, residues or stretches to the
proteins.

* **Update** replaces a template with the plot's style now, and **Rename** and
  **Delete** change or remove it; each asks first.
* **default**: new plots start from this template (marked ★ in the menu): the
  window when it opens, the plot written after each search, and
  `sage-gui --circos` without a style.
* Templates are kept on this computer with the saved crosslinkers and
  modifications, in `%APPDATA%\sage-gui\library.json`, written as soon as one
  changes. To share one, **Save style...** writes the style as JSON;
  **Load style...** and then **Save as** make it a template on another
  computer. `sage-gui --circos <folder> <name>` uses a template by its name
  (in any case).

## Protein networks

**Protein network...** on the Annotated spectra tab draws the crosslinked
proteins as an interaction network, drawn by `sage-gui` itself: a node per
protein, an edge per pair of proteins crosslinked to each other. With what
UniProt and STRING know about the proteins, nodes are grouped and coloured by
complex, pathway, GO term or location, and edges by whether the interaction is
known. The figure is the same in the window and in the files written.

* **Which crosslinks:** as the crosslink plot: target CSMs of rank 1 whose
  spectrum and crosslink q-values are both at most the threshold (0.01 by
  default), and residue pairs seen in at least **CSMs** CSMs. Each residue
  pair between two proteins adds to their edge; each link of a multivalent
  species counts as one. Crosslinks within a protein (homomeric or not) and
  loop-links are a loop on its node. A protein crosslinked only within itself
  is a node without edges (or left out). A peptide found in several proteins
  counts once, in the protein the other evidence points to (as in the
  crosslink plot). CSMs count each spectrum once, also when a multivalent
  species puts it in several links of a node or an edge.
* **Nodes:** sized by crosslinks (residue pairs, within it too), CSMs or
  partners, or all the same; labelled by gene (UniProt's, else the FASTA
  header's `GN=`), entry name or accession, or a label of your own; beside,
  below or on the node. Untick a protein to leave it out with its edges.
* **Edges:** wider the more crosslinks (or CSMs) join the two proteins, from
  the thinnest to the widest width set, on a log scale; **the number of
  crosslinks on each edge** writes it on the edge.

### Looking proteins up

**Look up in UniProt and STRING** sends the proteins' accessions, and nothing
else, to two public services, and keeps what comes back in the results
folder, in `network/protein_info.json`, with the UniProt release, the STRING
version and the date. The network is then drawn from that file, offline and
the same each time; proteins new to the network (other settings or results)
are looked up when the button is pressed again, and **again** looks every
protein up anew.

* **UniProt** (`rest.uniprot.org`, 100 accessions per request): name, gene,
  organism, the "Function" text, subcellular locations, GO terms (biological
  process, molecular function, cellular component), complexes (Complex
  Portal), pathways (Reactome, UniProt's lowest-level ones) and keywords (but
  for technical ones such as `3D-structure`).
* **STRING** (`string-db.org`): each protein's STRING id, then every
  interaction STRING has between the proteins (its scores from 0.15 up, for
  each species with two proteins or more, at most 2000 proteins), with the
  combined score and those of experiments, curated databases, text mining and
  co-expression.
* Accessions are UniProt's: `sp|P04050|RPB1_YEAST` and `tr|…|…` headers, or
  bare accessions (`P04050`; an isoform `P04050-2` as its entry). Proteins
  with other accessions are not looked up; group them with a file of your own.
* Hover over a protein in the preview for what was found: name, organism,
  crosslinks, group, location, complexes, pathways, GO terms and function.

### Groups

**group by** colours the nodes by complex (Complex Portal), pathway
(Reactome), GO biological process, molecular function or cellular component,
subcellular location, UniProt keyword, the network's modules, your own groups,
or nothing. A protein can have many terms of a kind, but is drawn in one
colour, so the groups are chosen one at a time: the term shared by the most
proteins takes them, then the term most of the rest share, and so on (on a
tie, the more specific term, shared by fewer proteins in all), while a group
has at least **proteins** members and up to **groups** groups. The rest are
"other", in the colour for no group.

* **leave out** a group (e.g. `Nucleus`, or a GO term that is too general)
  for its proteins to join their next term. **Other terms** lists the terms
  not taken, with their proteins; **prefer** one to take it first: for
  instance, the Reactome pathway to name the Pol II subunits by, of the
  fifteen they all share.
* Each group's colour (from the palette, or your own) and label can be
  changed; **group names in the figure** writes each beside its proteins.
* **network module (Louvain):** communities of the network itself, found by
  the Louvain method (Blondel et al. 2008), weighing each edge by its
  crosslinks; their modularity (from -0.5 to 1) is in the window and in the
  legend.
* **your own groups (file):** a tab- or comma-separated file of a protein
  (accession, UniProt accession, gene or entry name, or label) and its group
  per line, optionally a `#rrggbb` colour; `#` lines and a `protein` header
  are skipped. Proteins need no lookup for these.

### Known and new interactions

**colour** colours the edges:

* **known (STRING) or new:** known where STRING's score of the chosen
  evidence is at least the threshold (0.4, STRING's medium confidence; 0.7
  high, 0.9 highest): **experiments** (physical interaction data, e.g. from
  BioGRID and IntAct), **curated databases** (complexes and pathways),
  **experiments or databases** (the default), or **any** (STRING's combined
  score, text mining and co-expression included). STRING's interactions are
  functional associations, not only direct contacts. Edges of proteins not
  looked up are "not looked up in STRING".
* **shared complex / shared pathway:** an edge between two proteins of the
  same complex (or pathway) takes its colour: the group's when grouping by
  the same, else colours of their own (after the groups'), the term most
  edges share first.
* **within a group:** the colour of the group both proteins are in; edges
  between groups grey.
* **one colour.**

The legend's numbers (with **with the numbers**) count the proteins, the
crosslinked pairs, those known to STRING, the crosslinks and CSMs.

### Layout

* **force-directed** (after Fruchterman and Reingold, 1991): edges pull, all
  proteins push apart, and a slight pull to the middle keeps unconnected
  proteins near; **groups gather** draws the proteins of a group together.
  **clusters by group** starts each group in its own place and keeps groups
  apart; **circle** puts the proteins on a circle, group by group. **spacing**
  widens or narrows it all, and **Another layout** starts it from elsewhere.
  The same settings give the same layout.
* The network fills the room the title, legend and labels leave, in its own
  proportions. **Drag a protein** in the preview to move it; only it moves,
  and it is kept in the style (by accession; **Put moved proteins back**
  undoes it).
* **Canvas:** width and height (inches), background, title, legend (right,
  left, or below in blocks side by side) and its numbers; **Text:** the font
  and each text's size, bold and italic, as in the crosslink plot.

### Files

* **Save figure...**: SVG, PDF, PNG or TIFF (72 to 1200 dpi).
* **Cytoscape...**: `crosslink_network.cyjs` (Cytoscape.js JSON; Cytoscape:
  File > Import > Network from File), with the layout as drawn and, for each
  protein, its label, gene, name, UniProt accession, entry, organism, group
  and colour, crosslinks, CSMs, partners, loops, locations, complexes,
  pathways, GO terms, keywords, function and STRING id; for each pair, its
  crosslinks, CSMs, best q-value and score, multivalent links, residue pairs
  (`123-456; …`, residue in the source protein first), whether known, the
  STRING scores, the complexes and pathways shared, colour and width.
* **GraphML...**: the same as `crosslink_network.graphml` (Cytoscape, Gephi,
  yEd, igraph, NetworkX), with the places as `x` and `y`.
* **Tables...**: `network_proteins.tsv` and `network_pairs.tsv`, the same
  columns.
* **All to results folder**: all of these, with the style
  (`network_style.json`), into `network` in the results folder.
* **Style files:** **Save style...** and **Load style...** a style as JSON (with
  proteins moved by hand); **Style of the results folder** loads the one
  written there.
* `sage-gui --network <results folder> [style.json] [--look-up]` writes the
  figures, files and style without a window, from what was looked up before
  (`--look-up`: looking new proteins up first).

The network is not drawn after each search, unlike the crosslink plot: its
lookups use the internet, and only when asked. The `.cyjs` follows the
Cytoscape.js JSON format and the GraphML is read back in XNova's tests, but
neither has yet been opened in Cytoscape itself; please report any problem.

## Quantification

The usual `quant` block works for crosslink searches:

```json
"quant": { "tmt": "Tmt16", "tmt_settings": { "level": 3 }, "lfq": true,
           "lfq_settings": { "peptide_q_value": 0.01, "ppm_tolerance": 5.0 } }
```

**Isobaric labels (TMT).** Reporter ions are read from each crosslink match's
spectrum (MS2, or with `"level": 3` the SPS-MS3 scan that names it as precursor)
and appended to `crosslinks.sage.tsv` as `ion_injection_time`, `tmt_1` ... (empty
when a spectrum has no reporter scan). `tmt_settings.sn` works as for linear
searches. Sum reporters per unique crosslink (or per protein pair) downstream.

Labelling usually follows crosslinking, so a **crosslinked lysine carries no
label**. A residue with a static modification can't be linked, so a static TMT on
K would block every lysine link (Sage warns). Instead:

```json
"static_mods":   { "^": 304.2071 },
"variable_mods": { "K": [304.2071] }
```

Sage then links only the unlabelled form of a lysine while the other lysines of
the peptide may carry the label.

**SILAC.** With SILAC channels (`database.silac`) a labelled lysine still links,
a crosslink joins peptides of one channel (unless `mixed_crosslinks`; crosslinks
between channels are identified, not quantified), and `crosslinks.silac.tsv`
gives each crosslinked species' intensity in every channel and its ratios to
light per run; `crosslinks_silac_residue_pairs.tsv` and
`crosslinks_silac_protein_pairs.tsv` give each pair of linked residues and of
proteins, per sample of the experiment design, each channel's summed intensity
and the median ratio of its species to light. See [SILAC.md](SILAC.md).

**Isotope-labelled crosslinkers** (quantitative crosslinking with a light
and a heavy, deuterated form of the linker, e.g. BS3-d0/d4: the two samples are
crosslinked with one form each and mixed):

```json
"crosslink": { "reagent": "bs3", "heavy_linker": 4.025107 }
```

`heavy_linker` is the heavy form's extra mass (Da): 4.025107 for BS3-d4 and
BS2G-d4, 12.075321 for DSS-d12 (sage-gui: Crosslinking tab, **Isotope-labelled
linker**, with d4 and d12 buttons). Non-cleavable linkers only.

- **Search.** Every spectrum is searched with each form, and the two forms'
  matches compete for it: each crosslink, loop-link and multivalent species
  is one linker molecule per link, all light or all heavy. The search takes
  twice as long. `crosslinks.sage.tsv` gets a `linker_label` column (light,
  heavy), and the exports carry each match's own linker mass: xiVIEW's
  `CrossLinkerModMass`, the mzid donor (a search modification `xl_donor_heavy`
  for the heavy form), ProXL's crosslink masses and linker mass, and the
  Annotated spectra viewer. Monolinks are linear peptides: add the heavy
  form's monolink masses as variable modifications too (BS3: hydrolysed
  +156.078644 and +160.103751) to identify them; they are not quantified as
  pairs.
- **Quantification.** Both forms of each identified species are traced in MS1,
  at its mass and at its mass plus `heavy_linker` per link, as SILAC channels
  are (`lfq_settings`: Re-quantify, Min channel correlation, Min scans, Min
  isotopes, the MS1 tolerance; [SILAC.md](SILAC.md)), into
  `crosslinks.linker_labels.tsv` (each species' light and heavy intensity and
  heavy/light ratio per run), `crosslinks_linker_labels_residue_pairs.tsv` and
  `crosslinks_linker_labels_protein_pairs.tsv`.
- **The deuterium effect.** A deuterated form elutes earlier, so the heavy form
  is traced at an offset: from 0 towards the time between the two forms'
  identifications (the median over the species identified in both forms in one
  run, which runs ahead of the peaks), in 2-s steps, the offset at which the
  most species have both forms quantified. The log gives it.
- **Overlapping isotopes.** The d4 form is 4.0251 Da heavier, 0.012 Da off four
  isotope spacings, so its monoisotopic peak sits on the light form's fourth
  isotope (a third of the monoisotopic peak at 3.5 kDa). Its monoisotopic peak
  is left out of the ratio, as XiQ leaves it out (Fischer et al., J Proteomics
  2013, doi:10.1016/j.jprot.2013.03.005).

Checked on PRIDE PXD004107 (human serum albumin cross-linked with BS3-d0 and
BS3-d4 mixed 1:1, 1:2 and 1:4, three runs each, LTQ Orbitrap Velos; Fischer et
al. 2013 and Chen et al., Mol Cell Proteomics 2016, doi:10.1074/mcp.M115.056481):
all nine runs in one search gave 1,686 crosslink-spectrum matches and 184 unique
crosslinks at 1% FDR, and 48 to 95 crosslinked species with a heavy/light ratio
per run (the heavy form traced 8 s earlier; its identifications ran 22 s ahead).
Median log2 heavy/light of the species, three runs pooled: -0.27, +0.88 and
+1.91 for 1:1, 1:2 and 1:4 (median absolute deviation 0.81, 0.66, 0.65); of the
residue pairs (35 to 53 per run): -0.31, +0.88 and +1.86 (0.43, 0.49, 0.39).
The paper's manual quantitation of five cross-links per run gave -0.27, 0.99
and 1.96, its XiQ -0.36, 0.75 and 1.81, MaxQuant -0.74, 0.15 and 1.19: the 1:1
sample's offset of about -0.27 is the sample's. Species with 30 CSMs or more lie
closer (median absolute deviation 0.38, 90% within 2-fold); loop-links scatter
more than crosslinks. A higher Min channel correlation (0.5) did not tighten
them.

**Isotope-labelled proteins.** Proteins expressed in ¹⁵N and/or ¹³C media
(`database.labelled_proteins`) are searched labelled; a labelled lysine still
links, and crosslinks between labelled and unlabelled proteins are found
(`isotope_label_a` / `_b` in `crosslinks.sage.tsv`). See [SILAC.md](SILAC.md#isotope-labelled-proteins-15n-13c).

**Label-free (MS1).** With `"lfq": true` Sage writes `crosslinks.lfq.tsv`, one
row per crosslinked *species* (peptide pair or loop-linked peptide; link-site
isomers have the same MS1 signal and are not separated) with its intensity in
every run.

With `lfq_settings.peak_detection: "features"` (the default since phase 2 of the
quantification rework) each species is quantified like a linear peptide (see
[docs/quantification.md](docs/quantification.md)): its own peak in each run
that identified it at `crosslink_q <= peptide_q_value`, match-between-runs
with a controlled FDR for the runs that did not, and normalization, with each
run's factor taken from the linear peptides of the same runs when the linear
search ran. `crosslinks.lfq.tsv` keeps its columns (`q_value` is then the
species' crosslink q-value; intensities before normalization), and two more
tables give normalized intensities per sample:
`crosslinks_lfq_residue_pairs.tsv` (each pair of linked residues, summed over
the species that link them) and `crosslinks_lfq_protein_pairs.tsv` (each pair
of proteins), each with its summed and MaxLFQ intensity.

With `"peak_detection": "xnova25"`, XNova 2.5's tracing:

1. Species with a target-target match at `crosslink_q <= lfq_settings.peptide_q_value`
   are traced in MS1 at every precursor charge and the first three isotopes,
   within `ppm_tolerance`, using the isotope envelope of both peptides plus the
   linker (`mobility_pct_tolerance` on ion-mobility data).
2. Runs are aligned with a linear retention-time fit on species identified in at
   least two runs (at least three such species per run; otherwise unaligned).
   Peaks are then smoothed, time-warped and integrated exactly as in linear LFQ
   (`peak_scoring`, `integration`, `spectral_angle`, `combine_charge_states`).
3. Each species also gets a decoy trace (shifted m/z, earlier retention time);
   `q_value` is the MS1 peak q-value from decoys / targets. Rows are named by the
   species' best match (`peptide_a`, `link_a`, ... as above); `charge` is -1 when
   charge states are combined.

`predict_rt` is not used: it needs linear PSMs.

## Spectral libraries for DIA

With `"spectral_library": {}` (sage-gui: Scoring & output > Spectral libraries)
a crosslink search writes, next to the linear search's `library.tsv` and
`library.spectronaut.xls`, two crosslink libraries for DIA searches of the same
samples:

* **`xlibrary.spectronaut.xls`** for Spectronaut, in the form of the Rappsilber
  Laboratory's [xiDIA-library](https://github.com/Rappsilber-Laboratory/xiDIA-library)
  (Müller et al., Mol Cell Proteomics 2019, "Data-independent acquisition
  improves quantitative cross-linking mass spectrometry"). Spectronaut has no
  crosslinks: each crosslink is a precursor of its own, `ModifiedPeptide`
  holding both peptides in alphabetical order joined by `_`, with the
  crosslinker on each linked residue (`FVK[DSSO]VR_MILTHVDLIEK[DSSO]FLR`; a
  loop-link is one peptide with two). `PrecursorMz` and `FragmentMz` are the
  crosslink's own, so Spectronaut searches it by those masses; it asks once
  how to map an unknown modification tag such as `[DSSO]`. Targets only:
  Spectronaut makes its decoys.
* **`xlibrary.tsv`** in the OpenSWATH layout, for DIA-NN: the same precursors and
  one decoy per crosslink (`Decoy` 1), both peptides reversed as the search's
  decoys are, with the fragment masses of the reversed peptides. A decoy
  peptide never has the sequence of a target peptide of the search (I and L
  alike), which would take that peptide's true hits: it is rotated instead,
  and a crosslink whose peptides cannot be made into such decoys gets none. DIA-NN uses
  the decoys of a library that has some instead of making its own, which for a
  pair would not be meaningful.

Each crosslink at 1% CSM and unique-crosslink FDR (`crosslink_fdr`) is in them,
pairs and loop-links; multivalent species are not. The fragments are the ones
the search matched: both peptides' backbone ions, those containing the link site
carrying the partner peptide and the linker or, for MS-cleavable linkers, a stub
(whichever form's peak is most intense), with two extra columns:
`FragmentPepId` (0 for the first peptide, 1 for the second) and
`CLContainingFragment`. The stub-peptide doublet peaks themselves are not
fragments of the peptide backbone, which DIA-NN requires, and are left out. As in
the linear library each crosslink's best CSM per run is taken, retention times
are on the linear library's scale (0-100 across the aligned runs, or iRT) and,
from timsTOF runs, ion mobility is calibrated across runs; a crosslink's
consensus is the median of its runs.

The library form is the one of xiDIA-library (Müller et al., Mol Cell
Proteomics 2019, doi:10.1074/mcp.TIR118.001276), and the way runs are combined
follows [EasyPQP](https://github.com/grosenberger/easypqp); XNova reimplements
both. These libraries carry what the crosslink search found; how well a DIA search
then controls the FDR of crosslinks depends on that tool, which treats each
crosslink as one peptide.

## Limitations

* `reflect`/`gpu`: results are close to, but not bit-identical with, the `cpu`
  backend (different candidate generation). Report which backend you used.
* Cleavable mode needs the stub doublets to be present in the MS2 spectrum
  (i.e. HCD/stepped-HCD data). It is not an MS2-MS3 workflow.
* Cleavable mode: peptides carrying a *mono-link* are not searched. Loop-links are
  found through the ring ions of the opened linker (see "Loop-links of
  MS-cleavable linkers"), so the two linked residues need sequence between them.
* **Mono-links** (hydrolyzed/amidated dead-ends) are not part of this search;
  search for them as an ordinary variable modification (`K: 156.0786`). sage-gui's
  Modifications tab adds every reagent's water-, ammonia- and Tris-quenched
  monolink on K (Add crosslinker monolink...: a row per reagent, +H2O, +NH3, +Tris).
* Loop-links are found through unshifted ions *outside* the ring, so the linked
  residues need flanking sequence.
* Link positions are reported within peptides, not protein coordinates.
* No machine-learning rescoring yet (Sage's LDA is tied to linear PSMs); FDR is
  on the hyperscore. Adjacent reactive residues (e.g. `KK`) can be ambiguous.
* `wide_window`/DIA, `chimera`, and parquet output are not supported in
  crosslink mode.
* Crosslink LFQ aligns runs only on crosslinks (a few per run in small studies);
  with few shared identifications runs stay unaligned and rely on the local time
  warping within the +/-0.5% retention-time window. Match-between-runs works for
  species identified in at least one run.
* **Validated on synthetic data only** (unit tests in `crosslink.rs`, plus an
  independent generator). On synthetic DSSO/DSBU data an entrapment test (spectra
  of peptides absent from the FASTA) gave an observed FDR close to the estimate,
  but with very few false hits. Real spectra have chimeric precursors, missing and
  mis-assigned peaks, and non-uniform fragmentation that synthetic data lack.
  Benchmark on real data before trusting the FDR.
