<!-- nav -->
[Guide](README.md) · [Files](files.md) · [Database & enzyme](database.md) · [Modifications](modifications.md) · [Tolerances & spectra](spectra.md) · [Scoring & output](scoring.md) · [Crosslinking](crosslinking.md) · [Quantification](quantification.md) · **Design** · [Progress](progress.md) · [Annotated spectra](annotated-spectra.md) · [Raw-data viewer](raw-data-viewer.md) · [What XNova does](features.md) · [Benchmarks](benchmark.md)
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

**Conditions never change the numbers**: no normalization step reads them. On PRIDE PXD005486 (one TMT10 plex, 13 fractions), two designs that differed only in their channels' conditions gave the same reports at every level and normalization, number for number; marking the reference channel as the bridge gave the same numbers as naming it by the reference tag. What can make a layout fail, the checks under the grid say:

| Check | Why it matters |
|---|---|
| A plex without exactly one bridge, with Define reference: Reference sample | The ratios are taken to the bridge: the search stops until each plex has one. Fix: mark it, or use a virtual reference (a button). |
| Channels without a sample in a plex whose other channels have one | They are reported as samples, and with a virtual reference their noise counts in each plex's average. Mark them Empty. |
| One condition per plex, a virtual reference and SL+IRS | SL+IRS without a bridge scales every plex to the same level (the plex's average is the internal reference), which removes the differences between conditions entirely. |
| One condition per plex, a virtual reference | Ratios to each plex's average cannot show the differences between conditions; the abundances keep them only through the MS1 reference intensity. |
| One condition per plex, with bridges | The bridge links the plexes, but plex and condition effects cannot be told apart. |
| Bridges marked, the reference virtual | The bridge channels are reported as samples. A button uses them as the reference. |

## In the results

- `design.tsv`: one row per run (an isobaric search: per run and channel) with `file`, `type`, `plex`, `fraction`, `tech_rep`, `batch`, `channel`, `role` (sample, bridge, empty), `sample` (the tables' column), `condition` and `bio_rep`: the design the search used, for statistics after it. Written when the search quantifies or a design is given.
- The label-free and label tables have a column per sample; runs only identified are in none.
- `MSstats.csv`: each technical replicate's runs share their biological replicate.
- `tmt-report/msstats_tmt.csv`: `Fraction` and `TechRepMixture` from the design; a bridge's condition and replicate are `Norm`.

## sage.exe's keys

The design is `quant.experiments`, a list of runs: `{"file", "experiment", "replicate", "tech_rep", "fraction", "batch", "plex", "type"}` (all but `file` optional; `type` is `sample`, `linear`, `identify` or `exclude`). With isobaric labels a run's plex is its `plex`, else its experiment (as XNova 2.6 had it). A plex's channels are `quant.tmt_settings.plexes`: `{"plex", "channels": [{"channel", "sample", "condition", "replicate", "role"}]}` (`role`: `bridge` or `empty`; unset, a sample, the bridge found by the reference tag in its name and `NA` left out) or `{"plex", "annotation": "<file>"}`.

<!-- pager -->
← [Quantification](quantification.md) · [Guide](README.md) · [Progress](progress.md) →
<!-- /pager -->
