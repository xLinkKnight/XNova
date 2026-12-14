<!-- nav -->
[Guide](README.md) · [Walkthrough](walkthrough.md) · [Files](files.md) · [Database & enzyme](database.md) · **Modifications** · [Tolerances & spectra](spectra.md) · [Scoring & output](scoring.md) · [Crosslinking](crosslinking.md) · [Quantification](quantification.md) · [Design](design.md) · [Progress](progress.md) · [Annotated spectra](annotated-spectra.md) · [Raw-data viewer](raw-data-viewer.md) · [Results explorer](explorer.md) · [What XNova does](features.md) · [Benchmarks](benchmark.md)
<!-- /nav -->

# Modifications

The fixed and variable modifications searched, where each may sit, and how many may combine on one peptide.

<p align="center">
  <a href="images/tab-modifications.png?raw=true"><img src="images/tab-modifications.png" alt="The Modifications tab in the dark theme, with carbamidomethyl cysteine as a fixed and oxidised methionine as a variable modification"></a>
</p>

**Fixed** modifications are on every occurrence of their target (carbamidomethyl cysteine after iodoacetamide, TMT on lysines and peptide N-termini); **variable** ones are searched both with and without (oxidised methionine, phosphorylation). Every variable modification multiplies the peptides searched, so add only those you expect. In the example: carbamidomethyl cysteine (fixed) and oxidised methionine (variable, up to 2 on a peptide).

## Adding modifications

- **Add common modification…**: a menu of the usual ones (carbamidomethyl and propionamide on C, oxidation, phospho on S, T and Y, deamidation, pyro-Glu, GlyGly, methyl, dimethyl and acetyl, TMT and TMTpro, and crosslinker monolinks); the mass, the target and the Unimod name are filled in. Change the target or the type afterwards if you need to.
- **Add crosslinker monolink…**: one end of a crosslinker on a lysine, the other quenched by water, ammonia or Tris; the crosslinker chosen on the [Crosslinking](crosslinking.md) tab comes first. In a linear search, set its **Search** to mass offset (below).
- **Add custom modification**: an empty row; type the target and mass yourself.
- **Unimod accession #**: type a Unimod accession (the Accession # column of unimod.org's modification list), such as `35` or `UNIMOD:21`, and press Enter. XNova looks it up in the copy of Unimod that comes with it (no internet needed) and lists the modification's sites; **Add fixed** or **Add variable** puts it in the table at one of them. If the accession is newer than that copy, **Check unimod.org** downloads Unimod's current list once.
- **Add saved modification…**: **Save…** at the end of a row keeps that modification, with its site rule, loss and search, under a name on this computer (next to saved crosslinkers); this menu adds it to later searches.

## The table, column by column

Hover over a column's heading in the tab for the same help.

| Column | What it takes | Examples |
|---|---|---|
| **Type** | Fixed (always on the target) or Variable (searched with and without). | Fixed: C +57.021464 (carbamidomethyl). Variable: M +15.994915 (oxidation). |
| **Target** | One amino acid, or a terminus with at most one amino acid after it: `^` any peptide N-terminus, `$` any peptide C-terminus, `[` the protein N-terminus, `]` the protein C-terminus. One target per row: phospho on S, T and Y is three rows. | `C`; `^` (TMT, +229.162932); `^Q` (pyro-Glu from Q, -17.026549, only when the peptide starts with Q); `^E` (pyro-Glu from E, -18.010565); `[` (protein N-terminal acetyl, +42.010565); `[M` (only when the protein starts with M); `]` (protein C-terminal amidation, -0.984016) |
| **Mass shift** | The monoisotopic mass the modification adds, in Da; negative for a loss. | carbamidomethyl +57.021464, oxidation +15.994915, phospho +79.966331, acetyl +42.010565, deamidation +0.984016, methyl +14.015650, GlyGly (the ubiquitin remnant) +114.042927, TMT +229.162932, TMTpro +304.207146 |
| **Max per peptide** | Variable modifications only: how often this one may occur on a peptide. 0: no limit of its own, only **Max variable mods** (below) for all of them together. | 3 for phospho; 1 for a rare or large adduct |
| **Name** | The name written to the results (ProForma), usually the Unimod accession. Empty: the results give the mass instead, such as `M[+15.9949]`. | `UNIMOD:4` carbamidomethyl, `UNIMOD:35` oxidation, `UNIMOD:21` phospho, `UNIMOD:1` acetyl, `UNIMOD:7` deamidation, `UNIMOD:121` GlyGly |
| **Site rule** | Optional, for a single residue as the target: a **position** on the peptide and a **motif** in the protein (next section). | not C-term for GlyGly on K; `N-{P}-[ST]` for deamidated N-glycosites |
| **Neutral loss** | Masses (Da, separated by commas) that fragments holding the modified residue may also have lost: those fragments are matched both whole and less each loss. | `97.976896` (H3PO4) for phospho on S and T; `63.998285` (CH3SOH) for oxidised M; `97.976896, 79.966331` |
| **Search** | How a variable modification is searched: **indexed** (default: every modified form is a peptide of the index); **library sites** (indexed, but only at the protein sites the site library lists for it); **mass offset** (not indexed: every spectrum is also searched at its precursor mass less the modification, which is then placed on each residue it may take; at most one per peptide; linear searches only). | library sites: phospho only at the sites an earlier search localized (its `sites.tsv`); mass offset: DSSO hydrolysed on K (+176.014330), too large and rare to index |

## Site rules: positions and motifs

**Position** keeps a modification off the peptide's ends:

| Position | The modified residue may be |
|---|---|
| anywhere | anywhere on the peptide (default) |
| not N-term | anywhere but the peptide's first residue |
| not C-term | anywhere but its last residue: for modifications that stop trypsin cutting after them, such as GlyGly (+114.042927) or acetyl (+42.010565) on K |
| internal | neither the first nor the last residue |

A **motif** is a pattern of residues around the modified one, written as PROSITE writes them. It is matched against the protein, not only the peptide, so it can reach past the peptide's ends, up to 8 residues on each side of the site.

| Syntax | Means | Example |
|---|---|---|
| a residue | that residue | `N`, `P` |
| `x` | any residue | `R-x-x-S` |
| `[...]` | one of these residues | `[ST]`: S or T |
| `{...}` | any residue but these | `{P}`: not P |
| `-` | joins the elements, one per position | `N-{P}-[ST]` |
| `(n)` after an element | the element `n` times (1 to 16; one exact number, no ranges) | `x(3)` is `x-x-x` |
| `*` after an element | the modified residue (without a `*`, it is the first element) | `R-x-x-[ST]*` |

The row's target must be one of the residues the motif's site allows: `[ST]-P` needs a row with target S and another with target T. Letters may be lower case. A motif position that falls past the protein's end never matches, and decoys keep their targets' sites. A mass offset cannot have a motif (it is placed on the peptide alone).

Examples:

| Motif | Target | For |
|---|---|---|
| `N-{P}-[ST]` | N | the N-glycosylation sequon: deamidation (+0.984016) of glycosylated asparagines after PNGase F |
| `[ST]-P` | S, T | proline-directed phosphorylation (CDKs, MAP kinases) |
| `R-x-x-[ST]*` or `R-x(2)-[ST]*` | S, T | basophilic phosphorylation sites (PKA, Akt); the site is the last element |
| `[ST]-x(2)-[DE]` | S, T | acidic phosphorylation sites (CK2) |
| `[VILMF]-K*-x-[ED]` | K | the SUMO consensus motif |
| `R-G-G` | R | arginine methylation (+14.015650) in RGG motifs |

## Common setups

| Experiment | Rows |
|---|---|
| Iodoacetamide, the usual | C +57.021464 fixed (`UNIMOD:4`); M +15.994915 variable (`UNIMOD:35`) |
| Phosphoproteomics | add S, T and Y +79.966331 variable (`UNIMOD:21`), neutral loss 97.976896 on S and T; **Max variable mods** 3 |
| TMT | K and `^` +229.162932 fixed (TMTpro: +304.207146); the reporter ions are set on the [Quantification](quantification.md) tab |
| N-glycosites after PNGase F | N +0.984016 variable (`UNIMOD:7`) with the motif `N-{P}-[ST]` |
| Ubiquitination sites | K +114.042927 variable (`UNIMOD:121`), position not C-term |
| Protein N-terminal acetylation | `[` +42.010565 variable (`UNIMOD:1`), with **Initiator methionine** on ([Database & enzyme](database.md)) |
| Pyro-glutamate | `^Q` -17.026549 and `^E` -18.010565, variable |
| Crosslinker monolinks in a linear search | from **Add crosslinker monolink…**, with **Search** set to mass offset |

SILAC and dimethyl labels are not set here: the [Quantification](quantification.md) tab's Labeling section searches every peptide in each label. See [peptide searches](features.md#peptide-searches-quality-control-fdr-modifications-and-localization) for how motifs, neutral losses, mass offsets and site libraries work in the search.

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
