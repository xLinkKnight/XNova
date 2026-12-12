# SILAC

XNova searches and quantifies SILAC samples (stable isotope labelling by amino
acids in cell culture), dimethyl-labelled samples and other MS1 labels, duplex
or triplex, in linear and in crosslink searches.

## Configuration

Labelled channels go under `database`, in IonQuant's notation (FragPipe's
Light, Medium and Heavy fields):

```json
"database": {
  "silac": {
    "light": "K0;R0",
    "medium": "K4.025107;R6.020129",
    "heavy": "K8.014199;R10.008269",
    "mixed_crosslinks": false
  }
}
```

* `light`, `medium`, `heavy`: each channel's labels: the labelled sites, then the
  label's mass, the items separated by `;`. Sites are residues (`A`-`Z`), `n` (the
  peptide N-terminus), `c` (the C-terminus) and `*` (any residue; a residue named
  on its own takes its own mass): `K8.014199;R10.008269`, `Kn28.0313`,
  `c4.008491` (18O). A site at mass 0 carries no label (`K0;R0`: light SILAC). A
  channel left out or empty is not searched. Usual labels:

  | Label | Mass (Da) | Written as |
  |---|---|---|
  | Lys4 (²H₄) | 4.025107 | `UNIMOD:481` |
  | Lys6 / Arg6 (¹³C₆) | 6.020129 | `UNIMOD:188` |
  | Lys8 (¹³C₆ ¹⁵N₂) | 8.014199 | `UNIMOD:259` |
  | Arg10 (¹³C₆ ¹⁵N₄) | 10.008269 | `UNIMOD:267` |
  | ¹⁸O₂ / ¹⁸O (C-terminus) | 4.008491 / 2.004246 | `UNIMOD:193` / `UNIMOD:258` |

  Other masses are written as the mass (`K[+6.0138]`).
* Chemical labels label the light channel too. Dimethyl labelling:
  `"light": "Kn28.0313", "medium": "Kn32.056407", "heavy": "Kn36.07567"`. The
  light labels are added as fixed modifications (leave them out of the static
  modifications), and each channel gives its full masses on those sites.
* XNova's earlier form still reads, with up to four labelled channels named as
  you like: `"channels": [{"name": "heavy", "labels": {"K": 8.014199, "R":
  10.008269}}]`, and for chemical labels `"light": {"K": 28.0313, "^": 28.0313}`
  (`^` the N-terminus, `$` the C-terminus). sage.exe writes this form into
  `results.json`. Give the channels one way or the other, not both.
* `mixed_crosslinks` (crosslink searches): `false` (default) pairs only peptides
  of one channel; `true` also crosslinks between channels, e.g. when lysates
  were mixed before crosslinking. Crosslinks between channels are identified,
  not quantified.
* Quantification settings, under `quant.lfq_settings` (`"lfq": true` is not
  needed):
  * MS1 tracing: `ppm_tolerance`, `mobility_pct_tolerance`, `spectral_angle`,
    and `peptide_q_value` as the identification cutoff;
  * `requantify` (default `true`, IonQuant's `--requantify`): quantify every
    channel of an identified peptide, also those without an identification of
    their own; `false`: a channel only in the runs that identified it;
  * `proteins.uniqueness`: the peptides of a protein's ratios, `"unique_razor"`
    (default), `"unique"` or `"all"`;
  * `fragpipe_tables` (default `true`): FragPipe's label tables; `normalize`
    (default `true`): their log2 ratios centred as IonQuant's; `min_scans` (3)
    and `min_isotopes` (2): what a channel's own peak needs in them.

In `sage-gui`: Quantification tab → Mode *labeling*, then the Labeling section:
presets (SILAC duplex, SILAC triplex as FragPipe's SILAC3 workflow, dimethyl
duplex and triplex), the Light, Medium and Heavy labels, Re-quantify, Min scans
and Min isotopes, Mixed crosslinks, Peptide-protein uniqueness, Normalize ratios
and FragPipe tables.

## Search

* Every peptide is searched light and in each channel, with **all** of its
  labelled residues carrying that channel's label. A peptide comes from one
  population of cells, so mixed label states (one K heavy, another light) are
  not generated. The search space, and time, grows 2× (duplex) or 3× (triplex).
* Labels are registered modifications, so precursor and fragment masses, the
  exports (mzIdentML, xiVIEW, ProXL, Annotator CSV) and the Annotated spectra
  viewer all carry them: `PEPTIDEK[UNIMOD:259]`. A label on a residue that has
  another modification (acetyl-K, a static TMT) is one combined modification of
  both masses.
* A peptide without labelled residues (e.g. a protein C-terminal peptide with no
  K or R) looks the same in every channel; it has no channel and is not
  quantified.
* `results.sage.tsv` and `crosslinks.sage.tsv` get a `silac_channel` column
  (`light`, `heavy`, …; empty without labelled residues; `mixed` for a crosslink
  between channels).

### Crosslinks

* A SILAC label is an isotope substitution: a labelled lysine still reacts and is
  a link site (a *modified* lysine is not).
* A crosslink (and a multivalent species) joins peptides of one channel, unless
  `mixed_crosslinks` is on. All backends (cpu, reflect, gpu) and the cleavable
  and multivalent searches apply this.

## Quantification

Every identified peptide (target, rank 1, spectrum and peptide q-value at or
below `peptide_q_value`) and crosslinked species (target-target, crosslink
q-value at or below it) is traced in MS1 **in every channel at once**: its
first three isotopes at every precursor charge, around the aligned retention
time of its best identification, in every run. The traces are smoothed and
time-warped as in LFQ (a run's channels, which co-elute, by one warp), and all
channels and runs are integrated over **one shared peak**, so the ratios compare
like with like. A run's most intense channel keeps its area; each other channel
takes that area times its ratio to it, the median of the ratios of their
matching isotope peaks in each scan of the peak (weighted by intensity, as
MaxQuant takes a SILAC ratio), which interference on one isotope or one scan
moves much less than a sum. A channel is quantified in a run only where its own
peak is one (at least `min_scans` MS1 scans with its monoisotopic peak,
`min_isotopes` isotopes and an isotope envelope at the min spectral angle) and
where its trace follows the most intense channel's (Pearson correlation at least
`min_channel_correlation`, default 0; -1 turns it off): labels co-elute, so a
trace that does not follow is another ion or noise. A channel whose
monoisotopic peak lies one to five isotope spacings above another channel's,
within twice the MS1 tolerance (Lys4 above light: 4.0251 Da, 0.012 Da off four
spacings), sits on that channel's isotope peak, and its monoisotopic peak is
left out of the ratio. With `requantify` (default) a
species identified in one channel only is quantified in the others too; without
it, a channel keeps its intensity only in the runs that identified it. Runs are
aligned on species identified in several runs. FAIMS runs are traced at the
compensation voltages each species was identified at (its MS2 scans' own), as
label-free quantification traces them: a FAIMS run's other voltages pass other
ions.

Tables (needs MS1 spectra in the files):

* `silac.sage.tsv`: one row per peptide in its light form (labels removed, other
  modifications kept): `proteins`, `identified_in` (channels it was identified
  in), `psms`, `peak_score`, `spectral_angle`, then the intensity of each channel
  in each run (`<run> light`, `<run> heavy`) and each labelled channel's ratio to
  light per run (`<run> heavy/light`; empty when either is zero).
* `silac_proteins.sage.tsv`: per protein group, the median ratio of its peptides
  per run and channel, and how many peptides gave a ratio. The peptides are
  picked by `proteins.uniqueness`: unique+razor (default; each shared peptide
  counts for the group with the most peptides), unique, or all.
* FragPipe's label tables (`fragpipe_tables`), one set per sample of the
  experiment design (`quant.experiments`; several samples: a folder each), with
  the columns of FragPipe's documentation: `ion_label_quant.tsv` (per peptide
  ion: each channel's modified peptide, intensity, traced scans, isotopes, apex
  retention time in seconds, log10 KL and probability; log2 ratios ML, HL, HM;
  Pearson correlations LM, LH, MH), `peptide_label_quant.tsv` and
  `protein_label_quant.tsv` (ratio counts and median log2 ratios, by
  `proteins.uniqueness`). In them a channel keeps its intensity in a run only
  where its own peak has `min_scans` MS1 scans with its monoisotopic peak,
  `min_isotopes` isotopes and the `spectral_angle`; with `normalize` the log2
  ratios are centred on the median of those within 1.5-fold, as IonQuant's.
* `crosslinks.silac.tsv`: the same as `silac.sage.tsv` per crosslinked species
  (`link_type`, `peptides` and `proteins` of each peptide); link-site isomers
  have the same MS1 signal and share a row.
* `crosslinks_silac_residue_pairs.tsv` and `crosslinks_silac_protein_pairs.tsv`:
  per pair of linked residues and of proteins, per sample: each channel's
  intensity summed over the pair's species and the median ratio of its species
  to light (`<sample> heavy/light`, `<sample> heavy/light species`).

`silac.sage.tsv`, `silac_proteins.sage.tsv` and the crosslink tables are not
normalised: apply your own normalisation (e.g. median-centring on all peptides)
for unequal mixing.

## Checks and limitations

* **Checked on PRIDE PXD022659** (Pino et al., J Proteome Res 2021): HeLa
  Lys8/Arg10, heavy and light lysates mixed at 70, 50, 30, 10, 1 and 0.1% heavy,
  one DDA run each (Q Exactive HF-X). The label tables' peptide medians of log2
  H/L came out at +1.18, -0.14, -1.42, -3.44 and -6.84 from 70 to 1% heavy
  (designed +1.22, 0, -1.22, -3.17, -6.63; FragPipe on the same series +1.19,
  -0.17, -1.58, -3.66, -3.96), for about 14,500 peptides from 70 to 30% heavy
  (FragPipe about 15,500), within 0.46 to 0.54 of the design (root mean square;
  FragPipe about 0.5). With re-quantify off, half as many peptides, within 0.35
  to 0.42, and 1% heavy at -7.32 (180 peptides). Details: [the quantification
  guide](docs/quantification.md#labeling-silac-dimethyl-and-other-ms1-labels).
* Tested on synthetic data: label states and masses (residues, N- and C-terminal
  labels), the label notation, labelled lysines linking and same-channel pairing
  (cpu and reflect backends), a 1 : 2 light : heavy MS1 trace read as a ratio of
  2.0 with each channel's scans, isotopes, apex and correlation, and Annotator
  resolving the labels.
* Negative controls: the guide's DSSO ribosome run (Thermo) searched as a duplex
  gave 775 crosslinked species, 644 residue pairs and 294 protein pairs with heavy
  at the noise. One unlabelled Pol II DSSO run (timsTOF) searched as a duplex
  (XNova 2.x): crosslink matches at 1% were all light; heavy / light peptide
  ratios had a median of 0.014 (protein medians 0.001 to 0.10) and crosslinked
  species about 0.001, as they should without a heavy sample. 2.9% of the linear
  PSMs at 1% were called heavy; 44 of those 46 were long peptides whose light form
  was identified at the same time, typical of a precursor mass read whole
  isotopes off (their b ions are the same in both states). Expect such heavy
  calls in light-only data and check heavy identifications against their MS1
  ratio.
* FAIMS: tested on synthetic data (two voltages, another ion at the heavy m/z
  at the other voltage: the ratio read as at its own voltage) and on PRIDE
  PXD019926 (unlabelled DSSO crosslinks, Orbitrap Fusion Lumos, three voltages
  per run) searched as a duplex: all 256 crosslinked species traced at their
  voltages, light intensities closer between replicates (mean absolute log2
  deviation 0.88 and 0.82, against 0.96 and 0.85 over all voltages), and a heavy
  value (noise) for 37 to 45 species instead of 124 to 141. No FAIMS SILAC data
  with known ratios was found.
* Not tested: dimethyl and C-terminal (18O) labels on real data, labelled
  crosslinks (no public SILAC crosslink data was used), timsTOF SILAC data, and
  FragPipe-Analyst or other readers of the label tables.
* Arginine-to-proline conversion and incomplete labelling are not modelled.

# Isotope-labelled proteins (¹⁵N, ¹³C)

Proteins expressed in ¹⁵N and/or ¹³C media (every nitrogen and/or carbon atom
heavy) can be searched labelled, in linear and crosslink searches, next to the
other proteins of the FASTA:

```json
"database": {
  "labelled_proteins": {
    "proteins": { "sp|P08518|RPB2_YEAST": "15N", "P04050": "13C15N" },
    "include_unlabelled": true
  }
}
```

* `proteins`: protein → label, `15N`, `13C` or `13C15N`. A protein is named by
  its accession as Sage reads it (the header's first word) or by one of its
  `|`-separated parts (`P08518`, `RPB2_YEAST`).
* `include_unlabelled` (default `true`): also search the chosen proteins
  unlabelled; `false`: labelled only.
* In `sage-gui`: Database & enzyme tab → Isotope-labelled proteins: the chosen
  proteins and their labels, and *Choose proteins* (closed at first) to search
  the FASTA's proteins and pick a label for each.

How it is searched:

* Every residue of a chosen protein's peptides carries its own mass shift: its
  carbon atoms × 1.0033548 Da (¹³C) and/or nitrogen atoms × 0.9970349 Da (¹⁵N).
  A uniformly ¹³C¹⁵N lysine is Lys8 (+8.0142), arginine Arg10 (+10.0083).
* The labels are added after the fixed and variable modifications: they do not
  count towards `max_variable_mods`, and a residue keeps its fixed or variable
  modification. A modification's own atoms come from unlabelled reagents (e.g.
  the carbamidomethyl of a cysteine stays light); deamidation of N/Q and
  pyro-Glu from Q lose one of the residue's ¹⁵N atoms, which is accounted for.
* Labels are written per residue as their mass (¹⁵N:
  `M[+0.9970349]A[+0.9970349]…K[+1.9940698]`; a label and a modification on the
  same residue as one mass), so every output and the
  Annotated spectra viewer carry the right masses. `results.sage.tsv` gets an
  `isotope_label` column, `crosslinks.sage.tsv` `isotope_label_a` / `_b`.
* A peptide shared with an unlabelled protein is searched unlabelled for that
  protein and labelled for the chosen one, each credited to its proteins.
* Crosslinks: a labelled residue still reacts, and crosslinks between labelled
  and unlabelled proteins are searched (no pairing rule, unlike SILAC
  channels). SILAC labels can be combined with them.
* Incomplete incorporation (e.g. 98% ¹⁵N) is not modelled: the fully labelled
  mass is searched, and the isotope envelope shifts lighter, so the instrument
  may pick a peak one or two below. Allow isotope errors (`isotope_errors`,
  e.g. `[-1, 0]`) for such samples. LFQ / SILAC quantification uses natural
  isotope envelopes.
