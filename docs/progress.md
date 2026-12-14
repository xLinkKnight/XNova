<!-- nav -->
[Guide](README.md) · [Walkthrough](walkthrough.md) · [Files](files.md) · [Database & enzyme](database.md) · [Modifications](modifications.md) · [Tolerances & spectra](spectra.md) · [Scoring & output](scoring.md) · [Crosslinking](crosslinking.md) · [Quantification](quantification.md) · [Design](design.md) · **Progress** · [Annotated spectra](annotated-spectra.md) · [Raw-data viewer](raw-data-viewer.md) · [Results explorer](explorer.md) · [What XNova does](features.md) · [Benchmarks](benchmark.md)
<!-- /nav -->

# Progress

What a search is doing while it runs, and what it found once it is done. **▶ Run search** checks the settings, writes them to `sage_search.json` in the results folder and starts `sage.exe`; this tab appears and follows it.

<p align="center">
  <a href="images/tab-progress.png?raw=true"><img src="images/tab-progress.png" alt="The Progress tab in the dark theme at the end of the example search: its steps, the report and the log"></a>
</p>

- **Search progress:** what is running, the time so far and a progress bar.
- **Steps:** each step of the search (starting `sage.exe`, building the fragment index, searching the spectrum files, the linear results, the FDR and the result files), with its progress over the files and how long it took.
- **Report:** once the search is done, the database's size, what was found at 1% FDR (matches, peptides, proteins and unique crosslinks, by kind), the run time, memory and spectra, and quality checks such as polymer signal in MS1 and missed cleavages, with hints when something looks wrong. Warnings from `sage.exe` are listed under it.
- **What went wrong:** when a search fails, the reason and what to change.
- **The log:** everything `sage.exe` reports, line by line with the date and time, with its warnings counted, **Copy log** and **Save log…**. It is saved next to the results (`xnova_log_<date>_<time>.txt`). **Log detail** on the [Files](files.md) tab sets how much it says, and the end of the log has a table of what each crosslink output holds.
- **The bar at the bottom** opens the results: **Open results folder**, **View spectra** (the [Annotated spectra](annotated-spectra.md) tab), **Open in xiVIEW**, **Open in raw data viewer** (the [raw-data viewer](raw-data-viewer.md)) and **Open results explorer** (the [results explorer](explorer.md), `explorer.html`). It also shows how much of the computer's CPU, memory and GPU XNova is using.

The picture shows the [example search](README.md#the-example) as it ended: 6 seconds on a 16-thread desktop, with 4,079 crosslink-spectrum matches and 771 unique crosslinks at 1% FDR.

**■ Cancel** stops a search; the settings stay as they were.

<!-- pager -->
← [Design](design.md) · [Guide](README.md) · [Annotated spectra](annotated-spectra.md) →
<!-- /pager -->
