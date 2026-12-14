<!-- nav -->
[Guide](README.md) · [Walkthrough](walkthrough.md) · [Files](files.md) · [Database & enzyme](database.md) · [Modifications](modifications.md) · [Tolerances & spectra](spectra.md) · [Scoring & output](scoring.md) · [Crosslinking](crosslinking.md) · [Quantification](quantification.md) · [Design](design.md) · [Progress](progress.md) · [Annotated spectra](annotated-spectra.md) · [Raw-data viewer](raw-data-viewer.md) · [Results explorer](explorer.md) · [What XNova does](features.md) · **Benchmarks**
<!-- /nav -->

# Benchmarks

XNova against six crosslink search engines on a library with a known answer, and against Sage and Sage Plus on peptide searches. The [guide](README.md) uses the same library's first replicate as its example.

## Benchmark: true FDR against six crosslink search engines

Matzinger et al. built a synthetic crosslink library with a known answer ([Nat. Commun. 13, 3975 (2022)](https://doi.org/10.1038/s41467-022-31701-w), PRIDE [PXD029252](https://www.ebi.ac.uk/pride/archive/projects/PXD029252)):
- 100 peptides of 38 *E. coli* ribosomal proteins, each with exactly one linkable lysine;
- crosslinked in separate groups, then pooled.

A crosslink between peptides of two different groups is therefore known to be false, so the **true** false-discovery rate of a search can be counted instead of estimated. The paper compared six search engines on this library: MeroX, MS Annika, XlinkX, pLink 2, MaxLynx and xiSEARCH. **Every XNova result here is from XNova 2.1.7**, run on the same raw files with the paper's search settings and scored with the same truth and unit (unique residue pairs). The other engines' numbers are the paper's own (its Source Data).

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="../assets/benchmark-engines-dark.svg">
  <img src="../assets/benchmark-engines.svg" alt="Bar charts of unique crosslinks per search engine on the DSSO ribosome library, mean of three replicates. At each tool's own 1% FDR, XNova 2.1.7 finds 675 unique crosslinks with a true FDR of 1.7%, the most of the seven tools and the cleanest (MaxLynx 635, 2.2%); MeroX 658 (5.7%), MS Annika 632 (2.7%), XlinkX 526 (4.4%), pLink 2 456 (4.0%), xiSEARCH 603 (3.3%). After a score cutoff to a true FDR of 1% or less, XNova keeps 645, the most of the seven: MeroX 529, MS Annika 491, XlinkX 426, pLink 2 114, MaxLynx 481, xiSEARCH 439." width="900">
</picture>

- **At each tool's own 1% FDR**, XNova finds the most unique crosslinks, 675, at the lowest true FDR, 1.7%; the others range from 2.2% (MaxLynx, 635 crosslinks) to 5.7%. Every tool's estimate is optimistic: none is at 1%.
- **At a true FDR of 1% or less** (each tool's score raised until its list is that clean), XNova keeps the most unique crosslinks: 645, against 529 for the next (MeroX) and 439-491 for MS Annika, MaxLynx and xiSEARCH.
  - XNova's own 1% list loses the least to that cut: 4% (675 to 645).
  - The others lose 19-27%, and pLink 2 75%.
- Three parts of XNova add to this:
  - its default MS1 precursor finder: with the instrument's precursors only, XNova finds 576 crosslinks at 1.8% true FDR;
  - its crosslink FDR, which since v2.1.0 counts each crosslink's spectra and lets links of a peptide with itself pass. XNova 2.0.0 found 600 crosslinks here (2.2% false), 571 after the cut;
  - its retention-time check, new in 2.1.7 (below): XNova 2.1.6 found 679 crosslinks here, at 2.2% false.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="../assets/benchmark-groups-dark.svg">
  <img src="../assets/benchmark-groups.svg" alt="Bar charts of inter- and intra-protein crosslinks per search engine with their true FDR, and of unique crosslinks by the length of the shorter peptide for XNova 2.1.7 and MS Annika." width="900">
</picture>

- **Inter-protein crosslinks**, most of the library, are where most tools err (XlinkX 18.5%, MeroX 6.6% false). XNova has the lowest FDR there of the seven tools, 1.6%.
- **Intra-protein crosslinks:** XNova reports the most, 107, at 2.2% false; MeroX and MaxLynx report 103 and 101, at 1.0%.
  - About 60 of XNova's are links of a peptide with itself (53-70 per replicate). 100 such links can form in this library, and all are true.
  - XNova 2.0.0 reported none of them, and 49 intra-protein crosslinks in all. These pairs have an FDR group of their own (since v1.9.12, because in lysates a quarter of them were false), and the `+ 1` of its estimate let them pass at 1% only when 100 of them ranked above the first decoy. Since v2.1.0 the group takes the estimate of the other pairs, and each such crosslink needs two CSMs.
- **Short peptides are where errors gather**, as the paper found: every crosslink with a peptide of 5 residues is false (the library has none), and 6-residue peptides carry the highest FDR.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="../assets/benchmark-database-dark.svg">
  <img src="../assets/benchmark-database.svg" alt="Small bar charts per search engine of unique crosslinks and their true FDR as the database grows from 171 to 20,334 proteins, for the library mixed 1:5 with HEK peptides and after SEC enrichment. XNova 2.1.7's true FDR is 0.7%, 0.4%, 2.0% and 1.9% in the mix and 1.3%, 1.1%, 2.8% and 2.2% after SEC; at 20,334 proteins the other tools shown are 5.1% to 26.4% false. XNova keeps 428 and 636 crosslinks there (420 and 622 correct), more than MS Annika (265, 470) and MaxLynx (245, 560)." width="900">
</picture>

- **At the paper's own database (171 proteins)**, XNova finds 557 crosslinks in the 1:5 mix at 0.7% false.
  - MS Annika finds 416 (1.7% false) and MaxLynx 444 (0.5%); MeroX finds 566, at 9.2%.
  - After SEC, XNova finds 749 (1.3%) and MaxLynx 793 (3.3%).
- **Up to the whole human proteome, XNova's lists stay clean.** With 20,334 proteins they are 1.9% false in the mix and 2.2% after SEC, the only ones under 5% in this figure; the others reach 5.1-26.4%. XNova's highest is 2.8%, at 5,171 proteins after SEC.
- **They also hold the most correct crosslinks in three of the four large searches.**
  - In the mix, XNova keeps 488 crosslinks at 5,171 proteins (478 correct) and 428 at 20,334 (420 correct). MeroX reports more, 588 and 510, but only 435 and 390 of them are correct. MS Annika keeps 267 and 265, MaxLynx 234 and 245.
  - After SEC, XNova keeps 706 at 5,171 proteins (686 correct; MeroX 650 of 768) and 636 at 20,334 (622 correct). There MeroX keeps more correct ones, 641, in a list of 871 that is 26.4% false; XlinkX keeps 549 of 683.
  - xiSEARCH, which the paper's Source Data has no numbers for in this figure, kept 445 in the mix at 3.6% false after the paper's score cutoff (its Supplementary Fig. 2).
- **New in 2.1.7:** XNova checks each crosslink's retention time against a model learned from the search's own confident pairs, and sets aside the pairs that elute far from where their residues put them ([CROSSLINKING.md](../CROSSLINKING.md)). Over the eleven searches of these figures it took out 38 false crosslinks and 3 correct ones.
  - The replicates: 679 crosslinks at 2.2% false with XNova 2.1.6, 675 at 1.7% now.
  - In the mix, at 171, 671, 5,171 and 20,334 proteins: 1.4%, 0.8%, 2.6% and 1.9% false then, 0.7%, 0.4%, 2.0% and 1.9% now.
  - After SEC: 2.4%, 1.9%, 3.4% and 2.4% then, 1.3%, 1.1%, 2.8% and 2.2% now.

<details>
<summary>How this was measured</summary>

- **Data:** PRIDE PXD029252.
  - Figures 1 and 2: the DSSO main library, three replicates measured on different days on two Q Exactive HF-X instruments (stepped HCD).
  - Figure 3: the library mixed 1:5 (w/w) with linear tryptic HEK peptides, measured directly and after SEC enrichment (five fractions searched together).
- **XNova 2.1.7, with the paper's search settings** (its Supplementary Data 3):
  - 5 ppm precursor, 10 ppm fragments;
  - trypsin with 3 missed cleavages;
  - DSSO on K to K;
  - carbamidomethyl C and oxidised M;
  - peptides of 6 or more residues;
  - the 171 *E. coli* ribosomal proteins of the paper's database, plus 500, 5,000 or 20,163 human proteins in Figure 3.
  - Everything else at XNova's defaults, including the MS1 precursor finder and the retention-time check. Each replicate was searched on its own.
  - The four searches against 5,171 and 20,334 proteins ranked their pairs with the partner's evidence, the others by the weaker peptide: XNova chooses for each search, and its log says which.
- **Unit and truth, as the paper's IMP-X-FDR:**
  - Unique residue pairs (protein and position of both linked lysines) among the target CSMs XNova accepts at 1% (CSM and crosslink q-values both at 1%; two-peptide crosslinks).
  - A crosslink is correct when its two peptides are library peptides of a shared group.
  - Peptides that trypsin trimmed at an internal arginine are matched to their library peptide.
  - Scored this way, xiSEARCH's own result file for replicate 1 on PRIDE gives 2.9% false, against the paper's 2.7%.
- **Score cutoff:** the lowest score at which the crosslinks at or above it are at most 1% false; a crosslink's score is the weaker peptide's score of its best CSM.
- **Lower bound:** the library's 100 peptides are in 20 groups of about 10, and each peptide is in two of them. A false link between two library peptides therefore lands in a shared group 18.5% of the time and counts as correct, so true FDRs here are somewhat underestimated, for every tool alike.
- **The other engines** are the paper's settings and numbers (MeroX 2.0.1.4, MS Annika and XlinkX in Proteome Discoverer 2.5, pLink 2.3.9, xiSEARCH 1.7.6.5 with xiFDR 2.1.5.5, MaxLynx in MaxQuant 2.0.2.0), as published in 2022; current versions may do better.
- **Speed:** a replicate searches in 4-15 s on a 16-thread desktop.

</details>

## Head-to-head with Sage and Sage Plus

XNova was run on the three peptide-search tests of Sage Plus's head-to-head benchmark ([HEADTOHEAD-2026-10](https://github.com/pgarrett-scripps/sage-plus/blob/main/benchmarks/HEADTOHEAD-2026-10.md)), with the same search settings and the same ID definitions: PSMs are target PSMs at 1% spectrum FDR, peptides distinct peptides at 1% peptide FDR, protein groups distinct groups of those PSMs at 1% group FDR. The rows for upstream Sage v0.15.0-beta.2 and Sage Plus (main 9483f1c) are the benchmark's published numbers, measured on a loaded Linux i7-10700K (8 cores, 16 threads) from mzML. XNova's were measured in November 2026 on a Windows Ryzen 7 3700X (8 cores, 16 threads), reading the Thermo `.raw` files directly. Identifications compare directly; wall time and memory, from different machines, only roughly.

**DDA, human/yeast/E. coli mixture** (PXD028735, 4 Orbitrap files, LFQ on, 3 repeats each; identical IDs in every repeat)

| Engine | PSMs | Peptides | Protein groups | Wall time (median) | Peak memory |
|---|---|---|---|---|---|
| Sage v0.15.0-beta.2 | 247,102 | 57,009 | 6,916 | 107.6 s | 7.57 GiB |
| Sage Plus | 250,060 | 57,700 | 7,028 | 113.7 s | 6.19 GiB |
| XNova | 247,021 | 57,067 | 6,913 | 191.3 s | 5.79 GiB |

LFQ ratios, log2 A/B of the precursors at 1% quantified in all 4 files, as n / median / IQR (expected: human 0, yeast +1, E. coli -2):

| Engine | Human | Yeast | E. coli |
|---|---|---|---|
| Sage v0.15.0-beta.2 | 26,077 / +0.009 / 0.367 | 7,427 / +1.117 / 0.448 | 1,370 / -2.219 / 0.866 |
| Sage Plus | 26,676 / +0.017 / 0.351 | 7,585 / +1.114 / 0.413 | 1,400 / -2.215 / 0.849 |
| XNova | 25,922 / +0.017 / 0.350 | 7,380 / +1.111 / 0.409 | 1,351 / -2.213 / 0.836 |

Of XNova's 191 s, reading the 14.4 GB of `.raw` files took 56 s and the search 80 s. The XNova rows were measured with v1.5.0. Since v1.6.0, decoys with a target's sequence (I and L alike) are no longer searched, which recovers true hits that such decoys took: on these runs XNova then finds 248,003 PSMs, 57,440 peptides and 6,891 protein groups.

**ETD, dual HCD/ETD acquisition** (PXD018176, 3 repeats each)

| Engine, ion types | PSMs | from ETD scans | Peptides | Protein groups | Wall time (median) | Peak memory |
|---|---|---|---|---|---|---|
| Sage v0.15.0-beta.2, `b,y,c,z` | 14,395 | 4,515 | 7,495 | 711 | 7.50 s | 1.27 GiB |
| Sage Plus, `b,y,c,z` | 14,686 | 4,674 | 7,588 | 719 | 6.15 s | 0.81 GiB |
| Sage Plus, `b,y,c,z_dot` | 16,818 | 6,799 | 7,631 | 725 | 6.31 s | 0.82 GiB |
| XNova, `b,y,c,z` | 14,374 | 4,509 | 7,491 | 709 | 7.70 s | 1.05 GiB |
| XNova, `b,y,c,z_radical` | 16,437 | 6,594 | 7,503 | 708 | 7.83 s | 1.04 GiB |

XNova's `z_radical` is Sage Plus's `z_dot` (the z+1 radical ion).

**Phospho** (PXD007058, 2 files, phospho on S/T/Y and Met oxidation, `max_variable_mods` 1, one run each)

| Engine | PSMs | Peptides | Protein groups | Phospho PSMs | Phospho peptides | Wall time | Peak memory |
|---|---|---|---|---|---|---|---|
| Sage v0.15.0-beta.2 | 14,825 | 6,583 | 2,467 | 10,044 | 4,845 | 26.6 s | 8.06 GiB |
| Sage Plus | 14,838 | 6,226 | 2,491 | 10,044 | 4,484 | 44.3 s | 4.75 GiB |
| Sage Plus, phospho as a mass offset | 15,227 | 6,405 | 2,506 | 10,433 | 4,664 | 29.0 s | 1.83 GiB |
| XNova | 14,832 | 6,596 | 2,451 | 10,051 | 4,854 | 32.3 s | 5.62 GiB |
| XNova, phospho as a mass offset | 15,124 | 6,565 | 2,485 | 10,373 | 4,831 | 26.4 s | 2.01 GiB |

Site localization (upstream Sage has none):

| | Sage Plus | XNova |
|---|---|---|
| Localized PSMs | 10,346 | 10,354 |
| Phospho PSMs at 1% false localization rate | 6,014 | 6,972 |
| Phospho protein sites at 1% site FDR | 2,930 | 3,212 |

The two engines estimate localization error rates differently, so these rows compare their outputs rather than one statistic. The benchmark's FASTA files are not published; XNova's were rebuilt from UniProt release 2026_04 (reviewed human, yeast and E. coli K-12, within 0.2% of the benchmark's protein counts). The benchmark does not list isotope errors for the phospho test; -1 to 3, as in its other two tests, reproduces upstream Sage's index (11.78 million peptides) and identifications.

<!-- pager -->
← [What XNova does](features.md) · [Guide](README.md)
<!-- /pager -->
