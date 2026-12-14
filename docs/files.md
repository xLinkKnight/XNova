<!-- nav -->
[Guide](README.md) · [Walkthrough](walkthrough.md) · **Files** · [Database & enzyme](database.md) · [Modifications](modifications.md) · [Tolerances & spectra](spectra.md) · [Scoring & output](scoring.md) · [Crosslinking](crosslinking.md) · [Quantification](quantification.md) · [Design](design.md) · [Progress](progress.md) · [Annotated spectra](annotated-spectra.md) · [Raw-data viewer](raw-data-viewer.md) · [Results explorer](explorer.md) · [What XNova does](features.md) · [Benchmarks](benchmark.md)
<!-- /nav -->

# Files

What to search, where the results go, which programs XNova uses, and how much of the computer a search may take.

<p align="center">
  <a href="images/tab-files.png?raw=true"><img src="images/tab-files.png" alt="The Files tab in the dark theme, with the example's FASTA file, Thermo raw file and results folder"></a>
</p>

- **Protein database:** one FASTA file, or two for a [database vs. database](features.md#database-vs-database-searches) crosslink search (Database 1 and Database 2). Give a FASTA without decoys: XNova makes its own.
- **Spectrum files:** **Add files…** adds mzML (also gzipped), MGF and Thermo `.raw` files, **Add Bruker .d folder…** timsTOF runs, and **Clear list** empties the list. Files and `.d` folders can also be dropped onto the window.
- **Results:** the folder XNova writes into, made if it does not exist.
- **Programs:** the `sage.exe` that runs the search, how Thermo `.raw` files are read, and whether XNova may look for [new versions or send usage statistics](features.md#new-versions-and-usage-statistics-if-you-agree) (both only if you agree).
- **Resources:** CPU threads, a memory limit, the memory allocator, how much the log says, the database's size before a search (**Estimate**), and the GPU.

In the example: `ribosome_171.fasta`, one Thermo `.raw` file read directly, and the folder `results`.

## Every option

<!-- options:files -->
#### Protein database

| Option | What it does |
|---|---|
| **FASTA file** | Protein sequences to search against, e.g. C:\db\human_uniprot_2026.fasta.<br>Use a database WITHOUT decoys: Sage generates reversed decoys itself (Database tab > Generate decoys). |
| **Database 1** | Proteins on one side of the crosslinks (e.g. complex 1). A protein in both files links to either side. |
| **Database 2** | Proteins on the other side of the crosslinks (e.g. complex 2). |

#### Results

| Option | What it does |
|---|---|
| **Output folder** | Folder where Sage writes results.sage.tsv (PSMs), peptides.sage.tsv and proteins.sage.tsv (peptides at 1% FDR and their protein groups), results.json (the full settings used), quantification tables and, for crosslink searches, crosslinks.sage.tsv plus crosslinks_xiView.csv and crosslinks.mzid (for xiVIEW, PRIDE) and crosslinks_proXL.xml (for ProXL).<br>Created if it does not exist. Example: C:\results\2026-11-01_hela |
| **Parquet output** | Also write results as Apache Parquet (results.sage.parquet, lfq.parquet) for fast loading in Python/R. Not available for crosslink searches. |

#### Programs

| Option | What it does |
|---|---|
| **sage.exe** | The Sage search engine: the sage.exe released with this sage-gui. The one next to sage-gui.exe is always used when sage-gui starts (both are released in one folder, and built into target\release); another one set here is used until sage-gui closes. sage-gui asks it its version and says so when it is missing, elsewhere or of another version. |
| **Thermo .raw files** | How Thermo .raw files are searched.<br>• Read directly (default): sage.exe reads each scan's centroid peaks with a built-in reader (sage-plus-raw, pure Rust; no Thermo software or converter needed). Precursors are Thermo's monoisotopic m/z, spectrum ids are the native ids msconvert writes, and results read the same as those of a converted mzML.<br>• Convert to mzML first: msconvert or ThermoRawFileParser converts each file into <output>\converted_mzML before the search (converted files are reused). Needed for TMT signal-to-noise, which divides reporter intensities by the noise arrays ThermoRawFileParser writes; also a fallback for files the built-in reader cannot decode, or to match an existing mzML pipeline. |
| **Usage statistics** | When ticked, sage.exe sends Sage's developers (telemetry.lazear.org) an anonymous report after each search: the version, the database size, the numbers of files and spectra, the run time, whether LFQ, TMT or Parquet output is used, and the operating system, memory and CPU count. No file names, sequences, results or other settings. Off unless ticked (sage.exe --send-usage-statistics). |
| **New versions** | When sage-gui starts, at most once a day, it can ask GitHub (api.github.com/repos/xLinkKnight/XNova/releases/latest) for XNova's latest release, and show a newer one next to the version number at the right end of the toolbar. The request carries XNova's version number and nothing about your searches or files; nothing is downloaded. "Don't check" holds for this version: the next version you install asks again. |

#### Resources

| Option | What it does |
|---|---|
| **CPU threads** | Maximum CPU threads sage.exe may use (passed as --threads). This computer has 16. Fewer threads leave the computer responsive for other work; searches take longer. |
| **Max RAM** | Most memory sage.exe may use, in GB. 0 = no limit (all available). Installed: 63.9 GB.<br>Enforced by Windows: if the search needs more, sage.exe is stopped with a "ran out of memory" message instead of slowing the whole computer down. Large databases, many variable modifications, crosslink searches and many files at once need the most memory. |
| **Memory allocator** | How sage.exe takes and gives back memory (--allocator). mimalloc keeps reading Bruker timsTOF files fast all through a search: in Windows' own allocator, reading slows down as the search goes on when many CPU threads read at once (a 1.9 GB file read eight times: 3 s the first time, 17 s the eighth, against 3 s every time with mimalloc). The results are the same with either. |
| **Log detail** | How much sage.exe writes to the log (Progress tab). Normal: what it is doing and what it has found, with a progress line every 15 s on a long step. Verbose (the default): its detail messages too, e.g. each spectrum file with its size (SAGE_LOG=error,sage=debug). Takes effect at the next search. |
| **Database size** | Count the peptides and fragments the search would index, and the memory they take, without searching (sage.exe --estimate on the current settings). Variable modifications, missed cleavages, semi-enzymatic digestion, SILAC channels and the FASTA size decide it. The spectra and, for crosslink searches, the candidate pairs need memory on top. |
| **GPU support** | Whether this sage.exe can use a GPU. Only the gpu / auto backend of non-cleavable crosslink searches uses one (Crosslinking tab); everything else runs on the CPU.<br>It needs a sage.exe with GPU support (included by default: cargo build --release -p sage-cli), and a Vulkan or DirectX 12 graphics driver. |
| **GPU to search on** | The GPU of the gpu / auto backend of non-cleavable crosslink searches (Crosslinking tab), for a computer with more than one. Automatic: the one the graphics driver ranks fastest, which need not be the fastest card (with a small display card next to a large one, it may be the small one); the log names the GPU used. The choice belongs to this computer, not to the search settings: sage-gui keeps it and passes it to sage.exe as --gpu. |
<!-- /options:files -->

<!-- pager -->
← [Walkthrough](walkthrough.md) · [Guide](README.md) · [Database & enzyme](database.md) →
<!-- /pager -->
