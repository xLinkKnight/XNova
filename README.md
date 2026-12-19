<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="assets/xnova-logo-wave-dark.gif">
    <img src="assets/xnova-logo-wave-light.gif" alt="XNova" width="300">
  </picture>
</p>

# XNova: Ultra-Fast Crosslinking Search Engine, Powered by Sage

[![Rust](https://github.com/lazear/sage/actions/workflows/rust.yml/badge.svg)](https://github.com/lazear/sage/actions/workflows/rust.yml)

XNova is a search engine for crosslinking mass spectrometry (XL-MS), built on [Sage](https://github.com/lazear/sage) by Michael Lazear. It keeps everything Sage does for ordinary (linear) peptides and adds crosslink searches for non-cleavable, MS-cleavable and zero-length reagents, from purified complexes to whole proteomes. It runs as the `sage` command-line program and as `sage-gui`, a desktop app for setting up searches, following them and exploring the results. From the linear and crosslink results it also builds [spectral libraries](docs/features.md#spectral-libraries-for-dia-dia-nn-spectronaut-peaks) for DIA searches in DIA-NN, Spectronaut and PEAKS.

<p align="center">
  <a href="docs/images/window.png?raw=true"><img src="docs/images/window.png" alt="The sage-gui window on the Files tab, in the dark theme, set up for the example search of the user guide"></a>
</p>

## Get started

Download `XNova-vX.Y.Z-windows-x64.zip` from the [latest release](https://github.com/xLinkKnight/XNova/releases/latest), unzip it, keep the two programs and the `xiview`, `unimod` and `genesets` folders together, and run `sage-gui.exe`. The **[user guide](docs/README.md)** walks through every page of `sage-gui`, with a picture of each and every option on it, on an example search of public data (a crosslinked ribosome library from PRIDE). New to XNova? The **[walkthrough](docs/walkthrough.md)** takes one experiment from its raw files to its results: the search, the results explorer and the analyses you can do there.

| Page of the guide | What it covers |
|---|---|
| [Walkthrough](docs/walkthrough.md) | one label-free experiment step by step: setting up and running the search, opening its results explorer, checking the design and QC, and comparing conditions |
| [Files](docs/files.md) | the FASTA and spectrum files, the results folder, programs, new versions and usage statistics, threads, memory and GPU |
| [Database & enzyme](docs/database.md) | the digestion, peptides, charges and decoys |
| [Modifications](docs/modifications.md) | fixed and variable modifications, where they may sit (positions and motifs), Unimod and saved modifications |
| [Tolerances & spectra](docs/spectra.md) | mass tolerances and how spectra are read |
| [Scoring & output](docs/scoring.md) | scoring and FDR, output files, spectral libraries and quality control |
| [Crosslinking](docs/crosslinking.md) | the crosslinker, its stubs and diagnostic ions, and the crosslink search |
| [Quantification](docs/quantification.md) | label-free, SILAC, dimethyl and TMT quantification |
| [Design](docs/design.md) | the experiment design: conditions, replicates, fractions and run types, isobaric plexes and their channels, label swaps |
| [Progress](docs/progress.md) | a search as it runs, its log and its report |
| [Annotated spectra](docs/annotated-spectra.md) | annotated spectra, crosslink plots, protein networks, FDR figures and xiVIEW |
| [Raw-data viewer](docs/raw-data-viewer.md) | timsTOF and Thermo runs, with every match on its raw data |
| [Results explorer](docs/explorer.md) | `explorer.html`: the experiment, its methods and design, QC over acquisition time, statistics (limma, vsn) with figures for publication, pathway enrichment, the search's diagnostics, and each peptide's and crosslink's spectra and chromatograms in their raw data, in your web browser |

## What XNova does

- **Crosslink searches** with non-cleavable (DSS, BS3, DSG, BS2G, PhoX, TBDSPP), MS-cleavable (DSSO, DSBU, DSAU, DSPU, cliXlink) and zero-length or heterobifunctional reagents (EDC, DMTMM, SDA, TG2), and disulfide bonds, from purified complexes to whole proteomes: [how it searches](docs/features.md#the-sage-algorithm-adapted-to-crosslinks), [the crosslinkers](docs/features.md#non-cleavable-and-ms-cleavable-crosslinkers-with-asymmetric-handling), [multivalent crosslinks](docs/features.md#multivalent-crosslinks).
- **Thermo `.raw`, mzML, MGF and Bruker timsTOF `.d` files**, read directly, with ion mobility: [data](docs/features.md#thermo-and-bruker-data-with-ion-mobility).
- **CPU and GPU search backends:** [backends](docs/features.md#cpu-reflect-and-gpu-backends).
- **Quantification**, also of crosslinks: label-free, TMT and SILAC: [quantification](docs/features.md#label-free-and-isobaric-quantification), [isotope incorporation](docs/features.md#isotope-incorporation-searches).
- **Peptide searches** with quality control, picked FDR, named modifications and localization: [peptide searches](docs/features.md#peptide-searches-quality-control-fdr-modifications-and-localization).
- **Spectral libraries for DIA** (DIA-NN, Spectronaut, PEAKS), crosslinks included: [libraries](docs/features.md#spectral-libraries-for-dia-dia-nn-spectronaut-peaks).
- **Database vs. database searches** between two complexes, or a bait and its partners: [two databases](docs/features.md#database-vs-database-searches).
- **Protein databases from UniProt:** an organism's reference proteome, with isoforms, TrEMBL, iRT peptides and common contaminants if you like, downloaded from the Files tab: [downloading a protein database](docs/files.md#downloading-a-protein-database).
- **The results, on your computer:** annotated spectra, crosslink plots (Circos), protein networks with UniProt and STRING, FDR figures, xiVIEW, and a raw-data viewer for timsTOF and Thermo runs: [annotated spectra](docs/annotated-spectra.md), [raw-data viewer](docs/raw-data-viewer.md).
- **Exports** for xiVIEW, ProXL and PRIDE, and CSM and unique-crosslink reports: [exports](docs/features.md#xiview-on-your-computer-and-exports-for-proxl-xiview-and-pride).
- **Nothing leaves your computer unless you agree:** [new versions and usage statistics](docs/features.md#new-versions-and-usage-statistics-if-you-agree).

Why non-cleavable crosslinks are hard to search at proteome scale, and how Sage's design makes them fast: [introduction](docs/features.md#introduction). Everything XNova keeps from Sage: [features from Sage](docs/features.md#features-from-sage).

## Benchmark

Matzinger et al. built a synthetic DSSO crosslink library with a known answer ([Nat. Commun. 13, 3975 (2022)](https://doi.org/10.1038/s41467-022-31701-w), PRIDE [PXD029252](https://www.ebi.ac.uk/pride/archive/projects/PXD029252)) and compared six search engines on it. Run on the same files with the paper's settings, XNova 2.1.7 found the most unique crosslinks at each tool's own 1% FDR, 675, at the lowest true FDR, 1.7% (the others: 2.2% to 5.7%), and kept the most at a true FDR of 1% or less: 645, against 529 for the next.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="assets/benchmark-engines-dark.svg">
  <img src="assets/benchmark-engines.svg" alt="Bar charts of unique crosslinks per search engine on the DSSO ribosome library, mean of three replicates. At each tool's own 1% FDR, XNova 2.1.7 finds 675 unique crosslinks with a true FDR of 1.7%, the most of the seven tools and the cleanest (MaxLynx 635, 2.2%); MeroX 658 (5.7%), MS Annika 632 (2.7%), XlinkX 526 (4.4%), pLink 2 456 (4.0%), xiSEARCH 603 (3.3%). After a score cutoff to a true FDR of 1% or less, XNova keeps 645, the most of the seven: MeroX 529, MS Annika 491, XlinkX 426, pLink 2 114, MaxLynx 481, xiSEARCH 439." width="900">
</picture>

The [full benchmark](docs/benchmark.md) covers inter- and intra-protein crosslinks, short peptides, databases up to the whole human proteome (at 20,334 proteins, XNova's lists are 1.9% and 2.2% false, the other tools' 5.1-26.4%), how it was measured, and a head-to-head with Sage and Sage Plus on peptide searches.

## Documentation

- [User guide](docs/README.md): every page of `sage-gui`, with pictures and every option
- [What XNova does](docs/features.md) and its [benchmarks](docs/benchmark.md)
- [CROSSLINKING.md](CROSSLINKING.md): crosslink searches, backends, outputs and viewers, in detail
- [SILAC.md](SILAC.md): SILAC and isotope-labelled proteins
- [CHANGELOG.md](CHANGELOG.md), and [Sage's online documentation](https://sage-docs.vercel.app/docs) for the core search engine and its configuration file

## Citation

If you use Sage in a scientific publication, please cite the following paper:

[Sage: An Open-Source Tool for Fast Proteomics Searching and Quantification at Scale](https://doi.org/10.1021/acs.jproteome.3c00486)

If you use the annotated spectrum viewer or its exported figures (`sage-gui`, "Annotated spectra" tab), please also cite Annotator, whose engine draws them:

Schulte, D.; Leuvenink, R. W.; Jager, S.; Heck, A. J. R.; Snijder, J. [A Universal Spectrum Annotator for Complex Peptidoforms in Mass Spectrometry-Based Proteomics](https://doi.org/10.1021/acs.analchem.5c02832). *Anal. Chem.* **2025**, 97 (42), 23120–23130. doi:10.1021/acs.analchem.5c02832

If you use xiVIEW from `sage-gui` ("Open in xiVIEW"), please cite xiVIEW, and xiSPEC (its spectrum viewer) and xiNET (its network view) when you use them, all from the [Rappsilber Laboratory](https://www.rappsilberlab.org/):

Combe, C. W.; Graham, M.; Kolbowski, L.; Fischer, L.; Rappsilber, J. [xiVIEW: Visualisation of Crosslinking Mass Spectrometry Data](https://doi.org/10.1016/j.jmb.2024.168656). *J. Mol. Biol.* **2024**, 436 (17), 168656. doi:10.1016/j.jmb.2024.168656

Kolbowski, L.; Combe, C.; Rappsilber, J. [xiSPEC: web-based visualization, analysis and sharing of proteomics data](https://doi.org/10.1093/nar/gky353). *Nucleic Acids Res.* **2018**, 46 (W1), W473–W478. doi:10.1093/nar/gky353

Combe, C. W.; Fischer, L.; Rappsilber, J. [xiNET: Cross-link Network Maps With Residue Resolution](https://doi.org/10.1074/mcp.O114.042259). *Mol. Cell. Proteomics* **2015**, 14 (4), 1137–1147. doi:10.1074/mcp.O114.042259

XNova serves xiVIEW the data model of the PRIDE Crosslinking Resource's API; for the PRIDE database:

Perez-Riverol, Y.; Bandla, C.; Kundu, D. J.; Kamatchinathan, S.; Bai, J.; Hewapathirana, S.; John, N. S.; Prakash, A.; Walzer, M.; Wang, S.; Vizcaíno, J. A. [The PRIDE database at 20 years: 2025 update](https://doi.org/10.1093/nar/gkae1011). *Nucleic Acids Res.* **2025**, 53 (D1), D543–D553. doi:10.1093/nar/gkae1011

If you use the spectral libraries, please credit [EasyPQP](https://github.com/grosenberger/easypqp), whose method they follow, and for crosslink libraries the paper that introduced their form:

Müller, F.; Kolbowski, L.; Bernhardt, O. M.; Reiter, L.; Rappsilber, J. [Data-independent Acquisition Improves Quantitative Cross-linking Mass Spectrometry](https://doi.org/10.1074/mcp.TIR118.001276). *Mol. Cell. Proteomics* **2019**, 18 (4), 786–795. doi:10.1074/mcp.TIR118.001276

If you use the crosslink plots (`sage-gui`, "Crosslink plot"), please cite Circos, in whose style they are drawn:

Krzywinski, M.; Schein, J.; Birol, I.; Connors, J.; Gascoyne, R.; Horsman, D.; Jones, S. J.; Marra, M. A. [Circos: An Information Aesthetic for Comparative Genomics](https://doi.org/10.1101/gr.092759.109). *Genome Res.* **2009**, 19 (9), 1639–1645. doi:10.1101/gr.092759.109

If you search a protein database downloaded with `sage-gui` (Files, "Download…"), please cite UniProt; if you use the protein networks (`sage-gui`, "Protein network") with what was looked up about their proteins, please cite UniProt and, for known interactions, STRING:

The UniProt Consortium. [UniProt: the Universal Protein Knowledgebase in 2025](https://doi.org/10.1093/nar/gkae1010). *Nucleic Acids Res.* **2025**, 53 (D1), D609–D617. doi:10.1093/nar/gkae1010

Szklarczyk, D.; Nastou, K.; Koutrouli, M.; Kirsch, R.; Mehryary, F.; Hachilif, R.; Hu, D.; Peluso, M. E.; Huang, Q.; Fang, T.; Doncheva, N. T.; Pyysalo, S.; Bork, P.; Jensen, L. J.; von Mering, C. [The STRING database in 2025: protein networks with directionality of regulation](https://doi.org/10.1093/nar/gkae1113). *Nucleic Acids Res.* **2025**, 53 (D1), D730–D737. doi:10.1093/nar/gkae1113

and, for groups by complex, pathway or GO term, Complex Portal, Reactome or the Gene Ontology:

Meldal, B. H. M.; Perfetto, L.; Combe, C.; Lubiana, T.; Ferreira Cavalcante, J. V.; Bye-A-Jee, H.; Waagmeester, A.; del-Toro, N.; Shrivastava, A.; Barrera, E.; Wong, E.; Mlecnik, B.; Bindea, G.; Panneerselvam, K.; Willighagen, E.; Rappsilber, J.; Porras, P.; Hermjakob, H.; Orchard, S. [Complex Portal 2022: new curation frontiers](https://doi.org/10.1093/nar/gkab991). *Nucleic Acids Res.* **2022**, 50 (D1), D578–D586. doi:10.1093/nar/gkab991

Milacic, M.; Beavers, D.; Conley, P.; Gong, C.; Gillespie, M.; Griss, J.; Haw, R.; Jassal, B.; Matthews, L.; May, B.; Petryszak, R.; Ragueneau, E.; Rothfels, K.; Sevilla, C.; Shamovsky, V.; Stephan, R.; Tiwari, K.; Varusai, T.; Weiser, J.; Wright, A.; Wu, G.; Stein, L.; Hermjakob, H.; D'Eustachio, P. [The Reactome Pathway Knowledgebase 2024](https://doi.org/10.1093/nar/gkad1025). *Nucleic Acids Res.* **2024**, 52 (D1), D672–D678. doi:10.1093/nar/gkad1025

The Gene Ontology Consortium. [The Gene Ontology knowledgebase in 2026](https://doi.org/10.1093/nar/gkaf1292). *Nucleic Acids Res.* **2026**, 54 (D1), D1779–D1792. doi:10.1093/nar/gkaf1292

If you use the results explorer's Gene Ontology enrichment (Pathways page), please cite the Gene Ontology, and name its release (XNova ships GO's release of 2026-08-05, doi:10.5281/zenodo.21844811):

Ashburner, M.; Ball, C. A.; Blake, J. A.; Botstein, D.; Butler, H.; Cherry, J. M.; Davis, A. P.; Dolinski, K.; Dwight, S. S.; Eppig, J. T.; Harris, M. A.; Hill, D. P.; Issel-Tarver, L.; Kasarskis, A.; Lewis, S.; Matese, J. C.; Richardson, J. E.; Ringwald, M.; Rubin, G. M.; Sherlock, G. [Gene Ontology: tool for the unification of biology](https://doi.org/10.1038/75556). *Nat. Genet.* **2000**, 25 (1), 25–29. doi:10.1038/75556

The Gene Ontology Consortium. [The Gene Ontology knowledgebase in 2026](https://doi.org/10.1093/nar/gkaf1292). *Nucleic Acids Res.* **2026**, 54 (D1), D1779–D1792. doi:10.1093/nar/gkaf1292

If you add modifications from [Unimod](https://www.unimod.org) (`sage-gui`, Modifications tab, "Unimod accession #"), please cite Unimod:

Creasy, D. M.; Cottrell, J. S. [Unimod: Protein modifications for mass spectrometry](https://doi.org/10.1002/pmic.200300744). *Proteomics* **2004**, 4 (6), 1534–1536. doi:10.1002/pmic.200300744

## Acknowledgments

The spectrum annotation in `sage-gui` (ProForma 2.0 peptidoforms including crosslinks, theoretical fragmentation and peak matching) uses the [`mzcore`](https://crates.io/crates/mzcore), [`mzannotate`](https://crates.io/crates/mzannotate) and [`mzident`](https://crates.io/crates/mzident) libraries by Douwe Schulte, Ralf Gabriels, Auke Heerdink and contributors ([rusteomics/mzcore](https://github.com/rusteomics/mzcore)), the engine of [Annotator](https://github.com/snijderlab/annotator) from the Snijder lab at Utrecht University. They are used under the MIT license (they are dual-licensed MIT OR Apache-2.0). Spectra in the viewer are read with [`mzdata`](https://github.com/mobiusklein/mzdata) by Joshua Klein, and figures are rendered with [`resvg`](https://github.com/linebender/resvg).

xiVIEW in `sage-gui` ("Open in xiVIEW") is the work of the [Rappsilber Laboratory](https://www.rappsilberlab.org/) (Technische Universität Berlin and the University of Edinburgh; Colin Combe, Martin Graham, Lars Kolbowski, Lutz Fischer, Juri Rappsilber and contributors; funded by the Wellcome Trust). XNova builds it from their repositories, with only the changes listed in [xiview/source_fixes.py](xiview/source_fixes.py):
- [Rappsilber-Laboratory/xiview](https://github.com/Rappsilber-Laboratory/xiview) (GPL-3.0-or-later): the xiVIEW web app, with xiNET, xiSPEC and its other views; it grew out of [CLMS-UI](https://github.com/colin-combe/CLMS-UI) by Colin Combe and Martin Graham. Shipped as a separate program (the `xiview` folder next to sage-gui.exe), with its license and source references.
- [Rappsilber-Laboratory/xiview-server](https://github.com/Rappsilber-Laboratory/xiview-server) (Apache-2.0): the page shells, styles, GO terms and help pages.
- [PRIDE-Archive/crosslinking-api](https://github.com/PRIDE-Archive/crosslinking-api) and its [Rappsilber-Laboratory fork](https://github.com/Rappsilber-Laboratory/crosslinking-api) (Apache-2.0), by the PRIDE team at EMBL-EBI and the Rappsilber Laboratory: the data API of the [PRIDE Crosslinking Resource](https://www.ebi.ac.uk/pride/markdownpage/crosslinking), which XNova's local server answers in the same form; its data model comes from [mzidentml-reader](https://github.com/PRIDE-Archive/mzidentml-reader) ([Rappsilber-Laboratory/mzidentml-reader](https://github.com/Rappsilber-Laboratory/mzidentml-reader)).
- [xiAnnotator](https://github.com/Rappsilber-Laboratory/xiAnnotator) and [xi2annotator](https://github.com/Rappsilber-Laboratory/xi2annotator) (Rappsilber Laboratory): the annotation format xiSPEC reads, which XNova writes from Annotator's engine.

Quality control, timsTOF calibration, nonlinear retention-time alignment, picked FDR, the long-form LFQ table, named modifications, mass offsets, site localization, site libraries and the streamed prefilter are adapted from [Sage Plus](https://github.com/pgarrett-scripps/sage-plus) by pgarrett-scripps (MIT; `licenses/sage-plus/`).

Thermo `.raw` files are read with [sage-plus-raw](https://github.com/pgarrett-scripps/sage-plus-raw), a pure-Rust reader of the Thermo RAW format from [Sage Plus](https://github.com/pgarrett-scripps/sage-plus) (pgarrett-scripps), forked from [OpenTFRaw](https://github.com/Sigilweaver/OpenTFRaw) by Nathan Riley and contributors (Sigilweaver Holdings LLC), under the Apache-2.0 license; its license and notice are in [licenses/sage-plus-raw](licenses/sage-plus-raw). XNova's reader module (`crates/sage-cloudpath/src/thermoraw.rs`) is adapted from Sage Plus's (MIT). Thermo Fisher Scientific is not affiliated with either project.

Spectral libraries (`spectral_library`) follow the method of [EasyPQP](https://github.com/grosenberger/easypqp) by George Rosenberger and contributors (BSD-3-Clause), the library generator of OpenSWATH and FragPipe: its filters (PSM, peptide and protein FDR, proteotypic peptides), the best PSM of each precursor in every run, retention times scaled 0-100 and ion mobilities calibrated to a reference run, the consensus of the runs with fragment intensities scaled to 10,000, its OpenSWATH library columns with their DIA-NN fragment columns, and its reading of Sage results (accessions and entry names from `db|ACC|ENTRY`, modifications as UniMod accessions). XNova reimplements these in Rust; no EasyPQP code is included. Crosslink libraries are written in the form of the Rappsilber Laboratory's [xiDIA-library](https://github.com/Rappsilber-Laboratory/xiDIA-library) (Apache-2.0) for Spectronaut, described in Muller et al. 2019 (see Citation); again no code of it is included.

The raw-data viewer of `sage-gui` is laid out like the [Bruker timsTOF Viewer](https://apps.gnps2.org/bruker_tims_viewer) of [GNPS2](https://gnps2.org) by the Wang Bioinformatics Lab (Mingxun Wang, UC Riverside), whose heat maps it follows (one cell per screen pixel holding the brightest ion event, colour on a log scale with a percentile contrast floor); its code is not published, and XNova's viewer is its own code in XNova's colours. Its traces follow the selection model of [AlphaTims](https://github.com/MannLabs/alphatims) (Willems et al., Mol. Cell. Proteomics 2021, doi:10.1016/j.mcpro.2021.100149; Apache-2.0): every plot is a projection of one selection of RT, 1/K0, precursor, m/z and intensity. timsTOF frames are decoded with [timsrust](https://github.com/MannLabs/timsrust) (Mann lab, Apache-2.0), as XNova's search decodes them, and Thermo scans are read with [sage-plus-raw](https://github.com/pgarrett-scripps/sage-plus-raw) (Apache-2.0), as XNova's search reads them. Colour-map samples: see [licenses/README.md](licenses/README.md).

The results explorer (`explorer.html`) is XNova's own code, with no outside libraries. Its statistics follow the published methods: imputation from a down-shifted normal distribution as in [Perseus](https://doi.org/10.1038/nmeth.3901) (Tyanova et al., Nat. Methods 2016), Dixon's Q with Rorabacher's critical values (Anal. Chem. 1991, doi:10.1021/ac00002a010) and UpSet plots (Lex et al., IEEE TVCG 2014, doi:10.1109/TVCG.2014.2346248). Its tables are written as [Apache Parquet](https://parquet.apache.org) files with the [parquet](https://crates.io/crates/parquet) crate of Apache Arrow's Rust libraries (Apache-2.0; its license and notice are in [licenses/parquet](licenses/parquet)), with [Delta Lake](https://delta.io) transaction logs. Its pathway enrichment reads the [Gene Ontology](https://geneontology.org) that each release ships in its `genesets/go` folder: the ontology and the annotation files of 25 organisms from the GO Consortium's release of 2026-08-05 (doi:10.5281/zenodo.21844811), made available under the terms of the [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) licence and trimmed to what XNova reads (the folder's `README.md` says how).

The crosslink plots of `sage-gui` are drawn in the style of [Circos](https://circos.ca) by Martin Krzywinski (Canada's Michael Smith Genome Sciences Centre; Krzywinski et al. 2009, Genome Research 19:1639-1645, doi:10.1101/gr.092759.109), and their table is written for Circos' [table viewer](https://mk.bcgsc.ca/tableviewer/). XNova draws them with its own code; no Circos code is included, and the Circos input files it writes are for use with Circos itself.

The protein networks of `sage-gui` look proteins up, when asked, in [UniProt](https://www.uniprot.org) (the UniProt Consortium: EMBL-EBI, SIB Swiss Institute of Bioinformatics and PIR) through its REST API, and their interactions in [STRING](https://string-db.org) (Szklarczyk, von Mering, Jensen, Bork and colleagues) through its API, which XNova calls as `XNova` and one request at a time, as STRING asks. UniProt carries the [Complex Portal](https://www.ebi.ac.uk/complexportal), [Reactome](https://reactome.org) and [Gene Ontology](https://geneontology.org) annotations used to group proteins. What the networks look up is not bundled (the Gene Ontology in `genesets/go` serves the results explorer only); it is kept only in the results folder it was looked up for. Modules are found with the Louvain method (Blondel et al. 2008, J. Stat. Mech. P10008, doi:10.1088/1742-5468/2008/10/P10008) and networks laid out after Fruchterman and Reingold (1991, Softw. Pract. Exp. 21:1129-1164, doi:10.1002/spe.4380211102), both in XNova's own code. The `.cyjs` export is in the JSON format of [Cytoscape](https://cytoscape.org) and Cytoscape.js.

The FASTA download of `sage-gui` (Files, "Download…") asks [UniProt](https://www.uniprot.org) for its reference proteomes and their sequences through its REST API, sending organism and proteome IDs only; UniProt's data are under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Its common contaminants are the proteins of the [cRAP](https://www.thegpm.org/crap/) list (common Repository of Adventitious Proteins, version 2012.01.01) of The Global Proteome Machine Organization: XNova keeps only their accessions and downloads their current sequences from UniProt. Its iRT entry holds the 11 peptides of the Biognosys iRT kit as published by Escher et al. (Proteomics 2012, 12:1111-1121, doi:10.1002/pmic.201100463).

Modification names, masses and sites in `sage-gui` come from [Unimod](https://www.unimod.org), the protein modification database for mass spectrometry started by David Creasy and John Cottrell at Matrix Science. Unimod is a public domain database, distributed under a copyleft licence, the [Design Science License](crates/sage-gui/assets/unimod/LICENSE-unimod.txt): "Copyright (C) 2002-2006 Unimod; this information may be copied, distributed and/or modified under certain conditions, but it comes WITHOUT ANY WARRANTY; see the accompanying Design Science License for more details." XNova bundles Unimod's XML export unchanged, with that notice and license ([crates/sage-gui/assets/unimod](crates/sage-gui/assets/unimod), and the `unimod` folder of each release download), and compiles it into `sage-gui`. Looking up a modification therefore needs no internet connection and sends no traffic to unimod.org. The Design Science License covers the Unimod data only; it does not extend to XNova's own code. `mzcore`, Annotator's engine, also carries its own compiled copy of Unimod.
