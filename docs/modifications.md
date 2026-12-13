<!-- nav -->
[Guide](README.md) · [Files](files.md) · [Database & enzyme](database.md) · **Modifications** · [Tolerances & spectra](spectra.md) · [Scoring & output](scoring.md) · [Crosslinking](crosslinking.md) · [Quantification](quantification.md) · [Design](design.md) · [Progress](progress.md) · [Annotated spectra](annotated-spectra.md) · [Raw-data viewer](raw-data-viewer.md) · [What XNova does](features.md) · [Benchmarks](benchmark.md)
<!-- /nav -->

# Modifications

The fixed and variable modifications searched, and how many may combine on one peptide.

<p align="center">
  <a href="images/tab-modifications.png?raw=true"><img src="images/tab-modifications.png" alt="The Modifications tab in the dark theme, with carbamidomethyl cysteine as a fixed and oxidised methionine as a variable modification"></a>
</p>

- **The table:** one row per modification, with its target (a residue, a peptide or protein terminus), its mass, whether it is fixed or variable, how often it may occur on a peptide and the name written to the results (such as `UNIMOD:35`). A row can also limit its modification to a position or a motif, give neutral losses that its fragments are matched with too, and choose how it is searched (indexed, as a mass offset, or only at the sites of a site library).
- **Adding a row:** pick a frequently used modification (its mass and Unimod name are filled in), look one up by its Unimod accession number in the copy of Unimod that comes with XNova (or download Unimod's current list from unimod.org, only when you ask), add the monolink of the crosslinker chosen on the [Crosslinking](crosslinking.md) tab, or add an empty row and type the target and mass yourself.
- **Saved modifications:** modifications saved under a name are kept on this computer, next to saved crosslinkers, for later searches.

In the example: carbamidomethyl cysteine (fixed) and oxidised methionine (variable, up to 2 on a peptide). See [peptide searches](features.md#peptide-searches-quality-control-fdr-modifications-and-localization) for motifs, neutral losses, mass offsets and site libraries.

## Every option

<!-- options:modifications -->
#### Limits

| Option | What it does |
|---|---|
| **Max variable mods** | Maximum variable modifications on one peptide (all kinds together). Default 2; 3 is common for phospho studies. Higher values grow the search space quickly. |
| **Max combinations** | Hard cap on modified forms generated per peptide (including the unmodified one). Unset = no cap. Useful against combinatorial explosion, e.g. 64. |

#### Site library

| Option | What it does |
|---|---|
| **Site library** | The table of sites (optional). Its modification column names a modification by its name (UNIMOD:21) or mass (+79.96633). Sites are found on a peptide in each protein it belongs to; decoys keep their targets' sites. |
| **Max site q-value** | With a site_q column (as sites.tsv has): use only the sites at or below this q-value. Default 0.01. A table without that column is used whole. |
<!-- /options:modifications -->

<!-- pager -->
← [Database & enzyme](database.md) · [Guide](README.md) · [Tolerances & spectra](spectra.md) →
<!-- /pager -->
