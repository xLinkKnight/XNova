<!-- nav -->
[Guide](README.md) · [Walkthrough](walkthrough.md) · [Files](files.md) · **Database & enzyme** · [Modifications](modifications.md) · [Tolerances & spectra](spectra.md) · [Scoring & output](scoring.md) · [Crosslinking](crosslinking.md) · [Quantification](quantification.md) · [Design](design.md) · [Progress](progress.md) · [Annotated spectra](annotated-spectra.md) · [Raw-data viewer](raw-data-viewer.md) · [Results explorer](explorer.md) · [What XNova does](features.md) · [Benchmarks](benchmark.md)
<!-- /nav -->

# Database & enzyme

How the proteins are digested into the peptides XNova searches, which precursor charges are tried, which peptides and fragment ions go into the index, and the decoys.

<p align="center">
  <a href="images/tab-database.png?raw=true"><img src="images/tab-database.png" alt="The Database and enzyme tab in the dark theme, with trypsin, 3 missed cleavages, peptides of 6 to 50 residues and charges 2 to 6"></a>
</p>

In the example: trypsin with 3 missed cleavages, peptides of 6 to 50 residues and charges 2 to 6 (the paper's settings), and XNova's defaults for the rest. **Estimate** on the [Files](files.md) tab counts the peptides and fragments these settings make before a search is run.

## Enzymes

Tick one or more enzymes. Several are searched as a co-digestion: peptides are cut wherever any of them cleaves (trypsin and Lys-C, trypsin and Asp-N). Hover over an enzyme for its rule.

| Enzyme | Cuts | Not before |
|---|---|---|
| Trypsin | after K and R | P |
| Trypsin/P | after K and R | (cuts before P too) |
| Lys-C | after K | P |
| Lys-N | before K | |
| Arg-C | after R | P |
| Asp-N | before D | |
| Glu-C | after E | P |
| Chymotrypsin | after F, Y, W and L | P |
| Chymotrypsin (high specificity) | after F, Y and W | P |
| ProAlanase | after P and A | |

**Add custom enzyme rule** makes one that is not in the list: **Cleave at**, the residues it cuts at (one-letter codes); **Not before**, residues that stop it when they come next (empty for none); and the **Side**, after the residue (C-terminal, as trypsin cuts) or before it (N-terminal, as Asp-N cuts). Examples:

| Enzyme | Cleave at | Not before | Side |
|---|---|---|---|
| Glu-C in phosphate buffer (after D and E) | `DE` | `P` | after |
| Asp-N in ammonium bicarbonate (before D and E) | `DE` | | before |
| Pepsin, simplified (after F and L) | `FL` | | after |
| Thermolysin (before A, F, I, L, M and V) | `AFILMV` | | before |

**Non-specific search (no enzyme)** takes every peptide bond as a cleavage site, for immunopeptidomics or endogenous peptides: the database grows very large, so keep the peptide length range narrow (8 to 12, say). Missed cleavages then do not apply.

## Every option

<!-- options:database -->
#### Enzyme

| Option | What it does |
|---|---|
| **Missed cleavages** | Maximum number of internal cleavage sites a peptide may contain.<br>Typical: 2 for trypsin. Crosslink searches need at least 1 (a crosslinked lysine is not cleaved).<br>Sage's own default when the field is absent is 0. |
| **Peptide length** | Shortest and longest peptide (amino acids) to search. Typical: 7 to 50. |
| **Semi-enzymatic** | Also allow peptides with only one enzymatic end. Finds in-source fragments and degradation products, but the database grows ~10x and searches get slower. |
| **Initiator methionine** | Methionine aminopeptidase removes a protein's initiator Met when the second residue is small (G, A, S, T, C, P or V). With this on, each such protein is also digested without its Met: the peptides starting at residue 2 are added as protein N-terminal, so protein N-terminal modifications (e.g. acetylation) and crosslinks to the protein N-terminus apply to them. The unclipped peptides stay, as clipping is often incomplete. Decoys are made the same way. Recommended, especially with protein N-terminal acetylation searched. |

#### Precursor charge states

| Option | What it does |
|---|---|
| **Precursor charge** | Precursor charge states to try when the file does not report one (or always, with 'Override charge'). Default 2 to 4; crosslinked peptides are usually 3+ to 6+ (sometimes up to 8+). |
| **Override charge** | Ignore the charge state in the file and always try the range above. |

#### Peptides & fragments

| Option | What it does |
|---|---|
| **Minimum peptide mass** | Lightest peptide (monoisotopic, Da) to search.<br>Unset = Sage's choice: 500 Da, or 350 Da for crosslink searches so small partner peptides are kept. |
| **Maximum peptide mass** | Heaviest peptide (monoisotopic, Da) to search. Default 5000. |
| **Fragment ion types** | Ion series that are matched in MS2 spectra.<br>• CID/HCD: b and y (default)<br>• ETD/ECD: c and z (or z_radical)<br>• EThcD: b, y, c, z |
| **Minimum ion index** | Skip the first N ions of each series: 2 (default) ignores b1/y1, which are rarely observed and match noise easily. |

#### Decoys & indexing

| Option | What it does |
|---|---|
| **Generate decoys** | Add reversed decoy sequences for target-decoy FDR estimation. Turn off only if your FASTA already contains decoys (then set the decoy tag to match them). |
| **Decoy tag** | Prefix marking decoy protein accessions. Default rev_ (e.g. rev_sp\|P12345\|…). |
| **Bucket size** | Internal fragment-index tuning (rounded up to a power of two). Default 8192; larger values (e.g. 32768) can be faster for wide precursor windows / open searches. |
| **Prefilter database** | For very large databases (e.g. metaproteomics): first find peptides that match at all, then search only those. Lowers memory use. Not allowed for crosslink searches. |
<!-- /options:database -->

<!-- pager -->
← [Files](files.md) · [Guide](README.md) · [Modifications](modifications.md) →
<!-- /pager -->
