<!-- nav -->
[Guide](README.md) · [Walkthrough](walkthrough.md) · **Files** · [Database & enzyme](database.md) · [Modifications](modifications.md) · [Tolerances & spectra](spectra.md) · [Scoring & output](scoring.md) · [Crosslinking](crosslinking.md) · [Quantification](quantification.md) · [Design](design.md) · [Progress](progress.md) · [Annotated spectra](annotated-spectra.md) · [Raw-data viewer](raw-data-viewer.md) · [Results explorer](explorer.md) · [What XNova does](features.md) · [Benchmarks](benchmark.md)
<!-- /nav -->

# Files

What to search, where the results go, which programs XNova uses, and how much of the computer a search may take.

<p align="center">
  <a href="images/tab-files.png?raw=true"><img src="images/tab-files.png" alt="The Files tab in the dark theme, with the example's FASTA file, Thermo raw file and results folder"></a>
</p>

- **Protein database:** one FASTA file, or two for a [database vs. database](features.md#database-vs-database-searches) crosslink search (Database 1 and Database 2). Give a FASTA without decoys: XNova makes its own. **Download…** gets one from UniProt ([below](#downloading-a-protein-database)).
- **Spectrum files:** **Add files…** adds mzML (also gzipped), MGF and Thermo `.raw` files, **Add Bruker .d folder…** timsTOF runs, and **Clear list** empties the list. Files and `.d` folders can also be dropped onto the window.
- **Results:** the folder XNova writes into, made if it does not exist.
- **Programs:** the `sage.exe` that runs the search, how Thermo `.raw` files are read, and whether XNova may look for [new versions or send usage statistics](features.md#new-versions-and-usage-statistics-if-you-agree) (both only if you agree).
- **Resources:** CPU threads, a memory limit, the memory allocator, how much the log says, the database's size before a search (**Estimate**), and the GPU.

In the example: `ribosome_171.fasta`, one Thermo `.raw` file read directly, and the folder `results`.

## Downloading a protein database

**Download…** beside each FASTA field (the FASTA file, Database 1 and Database 2) gets an organism's proteome from [UniProt](https://www.uniprot.org) into a FASTA file:

<p align="center">
  <a href="images/fasta-download.png?raw=true"><img src="images/fasta-download.png" alt="The Download window over the Files tab: the organisms most used in mass spectrometry with their UniProt reference proteomes, sequences and dates, and the options Reviewed, Isoforms, TrEMBL, iRT peptides and Common contaminants"></a>
</p>

- **The organisms:** 30 of those most studied by mass spectrometry, each with its UniProt reference proteome: common and scientific name, organism (taxon) ID, sequences and when UniProt last updated it. The ten with the most datasets in [PRIDE](https://www.ebi.ac.uk/pride/) come first (human, mouse, baker's yeast, *Arabidopsis*, rat, *E. coli*, cattle, fruit fly, pig, *C. elegans*), the others after them; a click on a column's title sorts each part by it (**The 10 most used in MS first** off: all together). Type in **Filter** to narrow the list, and use **Other organism** to find any other organism's reference proteome by its name or taxon ID.
- **What goes in the file:** **Reviewed** (Swiss-Prot's curated entries), their **Isoforms**, **TrEMBL** (the proteome's unreviewed entries, many more), the **iRT peptides** of the Biognosys kit (its 11 retention-time peptides as one entry; Escher et al., *Proteomics* 2012, [doi:10.1002/pmic.201100463](https://doi.org/10.1002/pmic.201100463)) and **Common contaminants**: the 115 proteins of the GPM's [cRAP](https://www.thegpm.org/crap/) list (enzymes, keratins, BSA, caseins, standards), their current sequences from UniProt, each header starting with `contam_`; those already in the proteome are left out.
- **Next** (or Enter) asks where the file goes: a name that says what it holds, such as `Human_UP000005640_reviewed_UniProt-2026_04.fasta`, in a `Databases` folder beside `sage.exe`; change either. **Download** writes the file, checks it (as many sequences as UniProt counts, every header UniProt's), and puts it in the field (unless you untick that). A `.json` file beside it records the UniProt release, the proteome, the query and the counts.

XNova asks UniProt (`rest.uniprot.org`) for the proteomes and their counts when the window opens, and for the sequences when you download; it sends organism and proteome IDs only. Without a connection the window shows the counts it last had. UniProt's data are under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/): cite UniProt (see the README).

## Every option

<!-- options:files -->
#### Protein database

| Option | What it does |
|---|---|
| **FASTA file** | Protein sequences to search against, e.g. C:\db\human_uniprot_2026.fasta.<br>Use a database WITHOUT decoys: Sage generates reversed decoys itself (Database tab > Generate decoys).<br>Download… gets an organism's proteome from UniProt. |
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
