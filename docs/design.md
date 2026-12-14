<!-- nav -->
[Guide](README.md) · [Walkthrough](walkthrough.md) · [Files](files.md) · [Database & enzyme](database.md) · [Modifications](modifications.md) · [Tolerances & spectra](spectra.md) · [Scoring & output](scoring.md) · [Crosslinking](crosslinking.md) · [Quantification](quantification.md) · **Design** · [Progress](progress.md) · [Annotated spectra](annotated-spectra.md) · [Raw-data viewer](raw-data-viewer.md) · [Results explorer](explorer.md) · [What XNova does](features.md) · [Benchmarks](benchmark.md)
<!-- /nav -->

# Design

The experiment design: which runs are which samples, their conditions and replicates, what each run is for, and with isobaric labels which sample each channel of each plex holds. It is optional: without a design each run is a sample of its own and every search works. The design feeds the tables' sample columns, `experiment_annotation.tsv` (FragPipe-Analyst), MSstats' and MSstatsTMT's inputs, and `design.tsv` in the results.

<p align="center">
  <a href="images/tab-design.png?raw=true"><img src="images/tab-design.png" alt="The Design tab in the dark theme: 18 timsTOF runs of three conditions on two days, the KO-A runs selected with their condition token picked, two library runs identified only and a QC run excluded"></a>
</p>

## What a run can be given

| Field | What it means |
|---|---|
| **Condition** | The sample group (Control, KO-A, ...). A run given a condition gets the condition's next free biological replicate number, in the order shown. |
| **Bio rep** | The biological replicate: the sample within its condition. Runs with the same condition, replicate and technical replicate are one sample's fractions, summed. |
| **Tech rep** | The technical replicate (injection). Each technical replicate is a column of its own in the tables (`<condition>_<rep>_TR<n>`) and the same biological replicate for MSstats, which models them as such. FragPipe-Analyst wants one replicate number per column, so `experiment_annotation.tsv` numbers the columns of a condition 1, 2, ... when there are technical replicates. |
| **Fraction** | The fraction. When a condition is set, a run whose fraction follows the previous run's joins its sample. Isobaric reports and MSstatsTMT number each plex's fractions with it (otherwise in file order). |
| **Batch** | The batch (acquisition day, column, ...), for the statistics: `design.tsv` has it. |
| **Plex** | With isobaric labels: the plex; the runs of one plex are its fractions. |
| **Type** | **sample** (in a crosslink search, **crosslinked**): searched and quantified. **linear control**: a crosslink search searches it for linear peptides only (no crosslinker; the linear search is switched on for it), and the crosslink tables leave it out. **identify only**: searched, but no quantification's sample (a library or QC run). **excluded**: not searched. |

The tab adapts to the search: with isobaric labels the runs have plexes rather than conditions (the channels hold the samples, below), and the line under the title names the quantification (label-free, MS1 labels, isobaric, crosslinking, isotope-labelled linker).

## Quick start: common designs

Select runs first (click, drag, Shift+click, Ctrl+A), then act on them; Ctrl+Z undoes any step.

1. **Label-free, the condition in the file names** (`20261212_timsTOF_KO-A_4584409.d`): Ctrl+A, then in **Parse file names** click the condition's token (`KO-A`), choose **Use as** Condition and **Apply**. Each run becomes a replicate of its condition, numbered 1, 2, ... in the order shown. Without such a token, select each condition's runs, type the condition and press **Set**.
2. **Fractionated samples** (`HeLa_Ctrl_R1_F01.raw` ... `HeLa_Ctrl_R1_F12.raw`): select one sample's fractions and press **Fractions of one sample**, or give every run its condition, replicate and fraction at once with a regular expression: `_(?<condition>[^_]+)_R(?<rep>\d+)_F(?<fraction>\d+)$`. See [Fractionated samples](#fractionated-samples).
3. **Injections of one sample**: select the repeated runs of one sample and press **Injections of one sample**: one biological replicate, technical replicates 1, 2, ..., each a column of its own.
4. **Library or QC runs** that should be searched but not quantified: **Type** identify only; runs to leave out of the search: **Type** excluded.
5. **Crosslinking with linear controls** (the same samples without crosslinker, for protein amounts): **Type** linear control. They are searched for linear peptides only and left out of the crosslink tables.
6. **TMT and other isobaric labels**: give the runs their plex (a token of their names, or **Plex** in the box above the table), then each plex's channels their samples in the grid below the table, or let **Plan a layout…** propose a balanced layout with bridges. See [Isobaric labels](#isobaric-labels-plexes-and-channels).
7. **SILAC with a label swap**: give the runs their conditions as usual, then, in **Labels** under the table, the condition each label carries: select the forward runs, type Control under light and Treated under heavy, **Set labels**; select the reverse runs, **Set labels** the same and **Swap light and heavy**. See [label swaps](#ms1-labels-label-swaps).

Without any of this, each run is a sample of its own.

## Fractionated samples

A sample separated off-line (SEC, SCX, high-pH reversed phase, ...) into fractions, each run on its own, is one sample: give its runs the same condition, biological replicate and technical replicate, and its fractions their numbers. Select a sample's runs and press **Fractions of one sample**: they take the condition typed in the box (else the first run's), the first run's replicate (else the condition's next one), and fractions 1, 2, ... in the order shown (unless they have numbers already); the **Conditions** list then says, for example, "2 sample(s) of up to 6 fractions". Setting a condition on runs whose names hold fractions (`F01`, `Fr2`) but have no fraction numbers makes each run a sample of its own, and the tab says so.

What XNova does with them:

- **Identifications**: every run is searched; the FDR is computed once over all of them, so a sample's peptides, proteins and crosslinks are the union over its fractions.
- **Intensities**: each ion's peak is traced in each run on its own; the sample's intensity is the sum over its fractions (a peptide that spills into the next fraction is counted in both), as are its spectral counts. SILAC, TMT and crosslink tables combine them the same way.
- **Normalization**: a sample's fractions are never normalized against each other (their contents differ by design). With several samples, each run gets the factor that makes the ions' intensities summed over each sample's fractions change least from sample to sample: MaxLFQ's delayed normalization ([Cox et al. 2014](https://doi.org/10.1074/mcp.M113.031591)), fitted with robust weights (Huber's, then Tukey's biweight) so that the ions that really change do not count; each sample's level is then the median of its ions' log ratios to the sample with the most ions, within one MAD of it, as the run-to-run normalization takes it. A weak injection is scaled up: the log names the runs with the lowest and the highest factor. A single fractionated sample keeps its fractions as they are. Designs without fractions keep the run-to-run normalization.
- **Match-between-runs**: when the runs have fraction numbers, a run takes transfers only from runs of the same or adjacent fractions, as MaxQuant does, so a peptide of fraction 3 is not looked for in fraction 10.

Checked on PRIDE PXD016470 (Millikin et al., J Proteome Res 2020, [doi:10.1021/acs.jproteome.9b00796](https://doi.org/10.1021/acs.jproteome.9b00796)): a K562 digest with E. coli spiked in at 1x and 2x, each mix in 6 fractions, each fraction injected 3 times on a Q Exactive (36 runs; condition 1x or 2x, the injection as the technical replicate, the fraction its number), E. coli expected at log2 2x/1x +1 and human at 0. Proteins quantified in all six samples (MaxLFQ):

| Normalization | E. coli median (IQR) | within 0.5 of +1 | human median (IQR) | within 0.5 of 0 |
|---|---|---|---|---|
| run against run (XNova 2.6 and the Design tab's first build) | +0.958 (0.643) | 69% | -0.219 (0.517) | 69% |
| fractions: delayed normalization | +1.005 (0.214) | 94.5% | -0.018 (0.183) | 96.3% |
| none | +1.012 (0.270) | 91.5% | -0.005 (0.209) | 94.9% |

The fractions gave 95,259 peptides at 1% FDR, 471 E. coli and 4,892 human proteins in all six samples; the single shot of each mix 33,502 peptides, 218 and 2,840 proteins. The injections varied (one fraction run at a third of its siblings' intensities, factor 3.9), which the delayed normalization takes out; run against run, each fraction was scaled to another fraction's spill-over.

## MS1 labels: label swaps

<p align="center">
  <a href="images/tab-design-labels.png?raw=true"><img src="images/tab-design-labels.png" alt="The Design tab with SILAC: four mixtures of two fractions each; the forward ones carry Control light and Treated heavy, the reverse ones the other way round, and the Labels panel says Treated over Control from four samples, two with the labels swapped"></a>
</p>

With MS1 labels (Labeling on the Quantification tab: SILAC, dimethyl) or an isotope-labelled linker (Crosslinking tab), each run holds a sample per label, and XNova's tables give each label's ratio to light. When replicates carry the conditions on different labels, as in a label swap (the forward mixture's treated sample heavy, the reverse mixture's light), those ratios point different ways, and a median over the replicates cancels the change. **Labels**, under the runs' table, says which condition each label carries in each run: type the conditions, **Set labels** for the selected runs, and **Swap light and heavy** for the reverse ones (the table's **Labels** column shows them: L light, M medium, H heavy). **Ratios over** picks the reference condition, by default the one light carries in the first run given labels; the line under it says what the search will compute, and which samples have the labels swapped. XNova's label tables then add, after their usual columns, each condition over the reference, whichever label carries it:

- `<sample> <condition>/<reference>` for each sample with both conditions: in `silac.sage.tsv` and `crosslinks.silac.tsv` (or `crosslinks.linker_labels.tsv`) from the sample's intensities summed over its runs; in `silac_proteins.sage.tsv` and the crosslinks' residue-pair and protein-pair tables the median of its peptides' or species' ratios, then their number;
- `<condition>/<reference>`, the median over the samples (the geometric mean of the middle two), `<condition>/<reference> samples`, how many gave one, and `<condition>/<reference> spread`, log2 of the highest sample's ratio over the lowest's. Replicates that disagree, label-swapped ones especially, show a quantification problem: Chen et al. (below) keep only the crosslinks quantified alike in both label-swap replicas.

Like those tables' other ratios they are not normalized. A sample is its runs' condition and replicate, as everywhere (a mixture's fractions give it one); its runs should give the same labels (the first run's are taken, and the log says so). A triplex names three conditions, each over the reference where both are in a sample (a super-SILAC reference in every run, say). FragPipe's label tables keep FragPipe's columns.

Checked on PRIDE PXD022659 (HeLa SILAC, Lys8 and Arg10, mixed at known heavy shares, one run per mix): mixes B (70% heavy) and C (50%) given Ctrl light and Treat heavy, and mix D (30% heavy), B's mirror image, the other way round, as a label swap. Every column the tables had stayed the same in every row (37,848 peptides, 4,499 proteins); B's and C's Treat/Ctrl equalled their heavy/light and D's was exactly its inverse. D's peptides' median log2 Treat/Ctrl was +1.42 where its heavy/light was -1.42, beside B's +1.18 (designed +1.22 for both). The same held for an isotope-labelled linker (PRIDE PXD004107, HSA with BS3-d0/d4: 155 crosslinked species, 77 residue pairs). On a real label swap, PRIDE PXD001675 (Chen, Fischer, Cox and Rappsilber, Mol Cell Proteomics 2016, [doi:10.1074/mcp.M115.056481](https://doi.org/10.1074/mcp.M115.056481): C3 and C3b crosslinked with BS3-d0 or BS3-d4 and mixed both ways, three runs each, each mixture one sample here), the log said that one sample had the labels swapped. The 20 crosslinked species quantified in both mixtures gave C3b/C3 that agreed between them (Pearson r +0.85 of the log2 ratios, 17 of 20 the same sign), where their heavy/light disagreed (r -0.85). Of the residue pairs the paper's search identified, the 9 found only in C3 had a C3b share of 0.00 in both mixtures, the 14 found only in C3b 0.99 and 1.00, and the 12 found in both 0.81 and 0.72, although C3 was the light form in one mixture and the heavy one in the other. Residue pairs agreed less (27 in both mixtures, r +0.41): a pair seen in one form only takes its ratio from the other form's noise, and on these LTQ-Orbitrap runs the doublets, which change little, differ by a median of 2-fold between the mixtures. The spread column marks them.

## Many runs at once

- **Select** runs: click; **drag** over runs (the table scrolls when the pointer leaves it); **Shift+click** to extend from the last click; **Ctrl+click** to add or remove one; **Ctrl+A** or **Select all** for every run shown, **Invert**, **None** or **Esc**. The filter shows the runs whose name, condition, batch, plex or type holds its text; **only runs not assigned yet** shows the rest.
- **Set** a field for the selected runs in the box above the table: a condition (**Set**, or Enter), the replicates (**Renumber replicates** numbers a condition's replicates 1, 2, ... in the order shown, closing gaps; runs that shared a number keep sharing one), **Injections of one sample** (the first run's condition and replicate, technical replicates 1, 2, ...), **Number fractions 1..n**, the batch, the plex, the type, or **Clear** them. Double-click a cell to type into it; right-click a run for its menu.
- **Undo** (Ctrl+Z), **Redo** (Ctrl+Y or Ctrl+Shift+Z) and **Reset** (click twice; Undo brings the design back) cover every change of the design and the plexes' channels.
- **Parse file names**: the first selected run's name is split into tokens at the delimiters ticked (`_`, `-`, space, `.`, and any typed under **other**). Click a token to pick its position in every selected run (Shift+click adds positions, joined), then **Use as** a field and **Apply**: for `20261212_timsTOF_Control_4584409.d` the date, the instrument, the condition or the run number. A `-` inside a condition (KO-A) splits it unless `-` is unticked. **letters | digits** splits `Ctrl3` into `Ctrl` and `3`; **count from the end** lines up names with different numbers of tokens; **folder name first** makes the folder token 1 (FragPipe's By parent directory). Numbers are taken from tokens such as `rep2` or `F03`.
- **Suggest from the names** says what each token position seems to hold: the same in every run, a date (a batch), a few values each repeated (a condition), replicate numbers, fractions (`F01`), plexes (`Plex1`, `TMT2`), different in every run (a run number), with a button to use it.
- **Regular expression**: matched against each file name without its extension; named groups fill fields: `condition`, `rep` (bio rep), `tech`, `fraction`, `batch` (or `date`), `plex`, `type`. The preview shows what the first runs give, and how many match. Without a replicate group, the runs of each condition are numbered as they join.
- **Conditions**: each condition's colour, runs and replicates; type a new name to rename it, or another condition's name to merge them (its replicates numbered on).
- **Import…** a sample sheet: CSV or TSV with a header row (a column naming each run's file, and any of condition, replicate, tech rep, fraction, batch, plex, type, channel, sample), a FragPipe manifest (`.fp-manifest`), or an MSstats or MSstatsTMT annotation. You choose what each column is before it is applied; rows are matched to runs by file name, then by name without its extension, then by the one run whose name holds it. **Paste a sheet…** takes rows copied from a spreadsheet (Ctrl+V with no field selected does it at once); one column without a header fills a field of the selected runs in order.
- **Export**: the design table (`design.tsv`), a FragPipe manifest, an MSstats or MSstatsTMT annotation, or the table on the clipboard (Ctrl+C copies the selected runs).

### Regular expressions: examples

A regular expression describes the parts of a name; each named group `(?<name>...)` fills the field of its name: `condition`, `rep`, `tech`, `fraction`, `batch` (or `date`), `plex` or `type`. It is matched against the name without its extension, and the preview under it shows what the first runs give.

| File name | Regular expression | Gives |
|---|---|---|
| `20261212_timsTOF_KO-A_4584409.d` | `^(?<date>\d{8})_[^_]+_(?<condition>[^_]+)_\d+$` | batch 20261212, condition KO-A |
| `HeLa_Ctrl_R2_F07.raw` | `_(?<condition>[^_]+)_R(?<rep>\d+)_F(?<fraction>\d+)$` | condition Ctrl, replicate 2, fraction 7 |
| `KO_2_inj3.raw` | `^(?<condition>[^_]+)_(?<rep>\d+)_inj(?<tech>\d+)$` | condition KO, replicate 2, technical replicate 3 |
| `Plex3_F05.raw` | `^Plex(?<plex>\d+)_F(?<fraction>\d+)` | plex 3, fraction 5 |
| `QC_HeLa_0412.raw` | `^(?<type>QC)_` | type identify only |

The building blocks: `\d` a digit, `\d+` one or more digits, `\d{8}` exactly eight, `[^_]+` everything up to the next `_`, `.*` anything, `^` and `$` the name's start and end, `(?<name>...)` a group that fills a field. A run whose name does not match keeps its fields.

### Sample sheets: examples

A sample sheet is a table with a header row and a row per run, from a spreadsheet saved as CSV or TSV, or copied and pasted (**Paste a sheet…**). Before it is applied, each column's meaning can be chosen, or the column left out; headers such as File, Condition, Replicate, Tech rep, Fraction, Batch, Plex and Type are recognized. A row finds its run by the file name, with or without its extension.

```
File,Condition,Replicate,Fraction,Type
HeLa_Ctrl_R1_F01.raw,Control,1,1,sample
HeLa_Ctrl_R1_F02.raw,Control,1,2,sample
HeLa_KO_R1_F01.raw,KO,1,1,sample
HeLa_KO_R1_F02.raw,KO,1,2,sample
QC_HeLa_0412.raw,,,,QC
```

The Type column takes sample (or crosslinked), linear (a linear control), identify (or QC, library) and exclude. With isobaric labels, a sheet can also give each plex's channels their samples, as an MSstatsTMT annotation does (its `Mixture`, `Channel`, `Condition` and `BioReplicate` columns). A single column of values without a header fills one field of the selected runs, in the order shown.

## Isobaric labels: plexes and channels

<p align="center">
  <a href="images/tab-design-isobaric.png?raw=true"><img src="images/tab-design-isobaric.png" alt="The Design tab with TMTpro-16: twelve runs in three plexes, and the plexes' channels in rainbow colours, each holding a condition and replicate, the bridge in 134N"></a>
</p>

Each channel is a row in its own colour, red (the first) to violet (the last), as the kits' vial labels; each plex a column. A cell shows its condition and replicate, **Bridge**, **empty** or **not set**.

- **Select** cells: click, drag a rectangle, Ctrl+click, Shift+click; a channel's name selects it in every plex, a plex's name its channels. Double-click a cell to put its sample name in the Sample box, to edit it there.
- **Condition** + **Set**: the cells' samples become `<condition>_<n>`, replicates numbered on over the plexes, plex by plex. **Bridge** marks the pooled reference sample (Define reference: Reference sample; MSstatsTMT's `Norm`). **Empty** marks an empty or carrier (boost) channel: left out of the normalization, the virtual reference and the reports, as a sample `NA` is. **Set name** names a sample; **Clear** goes back to `<plex>_<channel>`.
- **Copy P1's layout to every plex**: the same conditions in the same channels, replicates numbered on; the bridge and empty channels too.
- **FragPipe annotation into** a plex: a FragPipe annotation file (`channel sample` per line); `NA` channels become empty, the sample holding the Ref sample tag the bridge.
- **Plan a layout…**: give the conditions and their numbers of samples, a bridge channel and channels to keep empty. The planner takes as few plexes as the samples need, spreads each condition over the plexes as evenly as can be, moves it to other channels from plex to plex, and puts the bridge in the same channel of every plex; **Apply** writes the plexes (and, if ticked, sets Define reference to Reference sample). Then give the runs their plexes in the table.

### A sample per SILAC label (hyperplexing)

<p align="center">
  <a href="images/tab-design-hyperplex.png?raw=true"><img src="images/tab-design-hyperplex.png" alt="The Design tab with TMT-10 on SILAC duplex: two plexes of four fractions, each plex a light and a heavy column; the light channels hold WT and KO, the heavy ones WT+drug and KO+drug, a bridge in 131N of each"></a>
</p>

With MS1 labels (Labeling, on the Quantification tab) and an isobaric label type both set, the search is [hyperplexed](quantification.md#isobaric-quantification-at-tmt-integrators-level): each SILAC label's PSMs fill the plex's channels of their own, so every channel holds a sample per label. By default the labels share the plex's samples, reported as `<sample>_<label>` with the condition `<condition>_<label>`, as in dynamic SILAC, where a channel's light and heavy proteins are one sample's old and new ones. **A sample per SILAC label** gives each label a column of its own in the grid, a lane (**P1 light**, **P1 heavy**), whose channels take samples and conditions of their own, for labels that carry different samples. Switching it on copies each plex's samples into its lanes as they are reported, so nothing changes until you edit them; switching it off keeps the first label's. Everything above works on lanes as on plexes (copying a layout copies each lane to the same lane of every plex; the planner lays out the plexes, which each lane takes as `<sample>_<label>`). Each label's channels are normalized on their own, so the checks below look at each lane: with Define reference: Reference sample every lane needs its own bridge, and a lane holding one condition hides it as a plex would. A lane's samples are the reports' columns as named (a name another column has takes its label, then its plex, after it).

### Checks

**Conditions never change the numbers**: no normalization step reads them. On PRIDE PXD005486 (one TMT10 plex, 13 fractions), two designs that differed only in their channels' conditions gave the same reports at every level and normalization, number for number; marking the reference channel as the bridge gave the same numbers as naming it by the reference tag. What can make a layout fail, the checks under the grid say, and sage.exe says the same at the start of its isobaric quantification, in its log (a search set up without the GUI too):

| Check | Why it matters |
|---|---|
| A plex (with a sample per SILAC label: a lane) without exactly one bridge, with Define reference: Reference sample | The ratios are taken to the bridge: the search stops until each plex has one. Fix: mark it, or use a virtual reference (a button). |
| Channels without a sample in a plex whose other channels have sample names | They are reported as samples, and with a virtual reference their noise counts in each plex's average. Mark them Empty. (A plex with only empty channels or a bridge marked keeps its other channels as samples, unwarned.) |
| One condition per plex, a virtual reference and SL+IRS | SL+IRS without a bridge scales every plex to the same level (the plex's average is the internal reference), which removes the differences between conditions entirely. |
| One condition per plex, a virtual reference | Ratios to each plex's average cannot show the differences between conditions; the abundances keep them only through the MS1 reference intensity. |
| One condition per plex, with bridges | The bridge links the plexes, but plex and condition effects cannot be told apart. |
| Bridges marked, the reference virtual | The bridge channels are reported as samples. A button uses them as the reference. |
| Channels annotated for a SILAC label the search does not have | They are not used. |

**After the search, each channel's reporters are checked against its annotation**, as a mislabelled channel would otherwise go unnoticed into the statistics: per plex (and label), each channel's reporter intensities summed over the PSMs with reporters (its loading, as sample loading normalization takes it), against the median of the plex's sample channels' sums. Sums rather than medians, since sparse reporters (single-cell channels beside a carrier) have medians of 0. A sample channel under 10% of that looks empty (no sample in it, or the wrong label type: TMT-11 chosen for TMT-10 runs leaves 131C with noise only); a sample channel over 5 times looks like a carrier (boost) channel, which belongs out of the normalization; and a channel marked empty that holds over 30% holds a sample. The log names each such channel, and `tmt-report/channel_qc.tsv` lists every channel's numbers. On PXD005486 the ten channels lay between 0.91 and 1.12 of the plex's median; marked empty, 127N held 96% and was flagged, and searched as TMT-11, 131C held 2% and was flagged. On the dynamic-SILAC hyperplex PXD004725 ([quantification](quantification.md#isobaric-quantification-at-tmt-integrators-level)), where the heavy label grows with labelling time, the heavy channels rose from 0.20 to 2.36 of the label's median and the light ones fell to 0.38, none flagged.

## In the results

- `design.tsv`: one row per run (an isobaric search: per run and channel) with `file`, `type`, `plex`, `fraction`, `tech_rep`, `batch`, `channel`, `role` (sample, bridge, empty), `sample` (the tables' column), `condition` and `bio_rep`: the design the search used, for statistics after it. Written when the search quantifies or a design is given.
- The label-free and label tables have a column per sample; runs only identified are in none.
- `MSstats.csv`: each technical replicate's runs share their biological replicate.
- `tmt-report/msstats_tmt.csv`: `Fraction` and `TechRepMixture` from the design; a bridge's condition and replicate are `Norm`. With hyperplexing a channel is `<channel>_<label>`, and its condition the lane's own (a sample per SILAC label) or `<condition>_<label>`.
- `tmt-report/channel_qc.tsv`: per plex, label and channel its role, sample (its column in the reports), the PSMs with reporters, the share with this channel's, its median and summed reporters, the sum relative to the plex's sample channels' and a flag (`probably empty`, `a carrier?`, `left out, but holds reporters`). A crosslink search writes the crosslink-spectrum matches' as `channel_qc_crosslinks.tsv`.

## sage.exe's keys

The design is `quant.experiments`, a list of runs: `{"file", "experiment", "replicate", "tech_rep", "fraction", "batch", "plex", "type"}` (all but `file` optional; `type` is `sample`, `linear`, `identify` or `exclude`). With isobaric labels a run's plex is its `plex`, else its experiment (as XNova 2.6 had it). A plex's channels are `quant.tmt_settings.plexes`: `{"plex", "channels": [{"channel", "sample", "condition", "replicate", "role"}]}` (`role`: `bridge` or `empty`; unset, a sample, the bridge found by the reference tag in its name and `NA` left out) or `{"plex", "annotation": "<file>"}`. With hyperplexing an entry with `"label": "<SILAC label>"` (`light`, `medium`, `heavy`) holds that label's channels of the plex (a lane); a label without one takes the plex's entry. With MS1 labels a run's `"labels"` give the condition each label carries in it (`{"light": "Control", "heavy": "Treated"}`; an isotope-labelled linker's forms are `light` and `heavy`), and `quant.reference_condition` the condition the ratios between conditions are over.

<!-- pager -->
← [Quantification](quantification.md) · [Guide](README.md) · [Progress](progress.md) →
<!-- /pager -->
