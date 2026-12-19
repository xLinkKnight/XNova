# Third-party licenses

Libraries compiled into `sage.exe` and `sage-gui.exe` whose licenses ask for their text and notices to travel with the programs:

* `sage-plus-raw/`: [sage-plus-raw](https://github.com/pgarrett-scripps/sage-plus-raw) 0.2.0, the Thermo RAW reader (of the search and the raw-data viewer) (Apache-2.0; Sage Plus's fork of [OpenTFRaw](https://github.com/Sigilweaver/OpenTFRaw), Sigilweaver Holdings LLC). `LICENSE` and `NOTICE` are copied unchanged from the crate.

* `timsrust/`: [timsrust](https://github.com/MannLabs/timsrust) 0.6.7 (Apache-2.0, Mann lab), the Bruker timsTOF reader. Its `timsrust-tdf` crate is built from `vendor/timsrust-tdf` with one change for XNova: TDF compression type 1 is decoded as a run-length code of empty TOF bins (`src/frame_reader/compression1.rs`; `vendor/timsrust-tdf/XNOVA.md` says what changed and why). `LICENSE` is the text of the Apache License 2.0, which the crate names but does not include.

* `parquet/`: [parquet](https://crates.io/crates/parquet) 57.3.1 (Apache-2.0, The Apache Software Foundation; part of [Apache Arrow's Rust libraries](https://github.com/apache/arrow-rs)), which writes the results explorer's Parquet tables (`explorer/`). `LICENSE` and `NOTICE` are copied unchanged from the crate (`LICENSE.txt`, `NOTICE.txt`).

* `mimalloc/`: [mimalloc](https://github.com/microsoft/mimalloc) 3.3.2 (MIT, Microsoft Corporation and Daan Leijen), the memory allocator of `sage.exe` (`--allocator`), built from the [libmimalloc-sys](https://crates.io/crates/libmimalloc-sys) 0.1.49 crate (MIT, Octavian Oncescu), which bundles it. `LICENSE` (mimalloc's) and `LICENSE-libmimalloc-sys` are copied unchanged.

* `sage-plus/`: [Sage Plus](https://github.com/pgarrett-scripps/sage-plus) (MIT, the same license and copyright as Sage), from which XNova adapts its quality control, timsTOF calibration, nonlinear retention-time alignment, picked FDR, long-form LFQ table, named modifications, mass-offset modifications, site localization, site libraries and streamed prefilter. `LICENSE` is copied unchanged.

Methods and formats XNova reimplements without including their code:

* [EasyPQP](https://github.com/grosenberger/easypqp) (BSD-3-Clause, George Rosenberger and contributors): the method and columns of the spectral libraries (`spectral_library`).
* [TMT-Integrator](https://github.com/Nesvilab/TMT-Integrator) (Apache-2.0, The Regents of the University of Michigan; Chang et al., Nat. Commun. 2026): the seven steps of isobaric quantification (`quant.tmt_settings`), its settings and its report files and columns, reimplemented in Rust from the paper and its source; FragPipe's Quant (Isobaric) tab (Nesvizhskii lab): the label types' channel names and the TMT workflows' values (sage-gui's presets).
* [xiDIA-library](https://github.com/Rappsilber-Laboratory/xiDIA-library) (Apache-2.0, Rappsilber Laboratory): the form of the crosslink spectral libraries (`xlibrary.*`) for Spectronaut.
* [GNPS2 Bruker timsTOF Viewer](https://apps.gnps2.org/bruker_tims_viewer) (Wang Bioinformatics Lab, UC Riverside; its code is not published): the layout of the raw-data viewer and how its heat maps are binned and coloured (one cell per screen pixel, the brightest ion event in it; log intensity, a percentile contrast floor, the lowest values fading in from the background). Rebuilt with XNova's own code and colours.
* [AlphaTims](https://github.com/MannLabs/alphatims) (Apache-2.0, Mann lab; Willems et al., Mol. Cell. Proteomics 2021): in the raw-data viewer, every trace as a projection of one selection of RT, 1/K0, precursor, m/z and intensity (XIC, mobilogram, RT x 1/K0 map).
* sage-gui's FASTA download (**Download…**): the contaminants are the protein accessions of the GPM's [cRAP](https://www.thegpm.org/crap/) (common Repository of Adventitious Proteins, version 2012.01.01, The Global Proteome Machine Organization), two of them updated to UniProt's current accessions (P0C1U8 for P04188, P0DUB6 for P04745); their sequences, and the proteomes, are downloaded from [UniProt](https://www.uniprot.org) (CC BY 4.0) when asked. The iRT entry is the Biognosys iRT kit's 11 published peptides (Escher et al., Proteomics 2012, doi:10.1002/pmic.201100463).
* The raw-data viewer's colour maps are ten samples each of matplotlib's viridis, inferno, magma and plasma (CC0, Nathaniel Smith and Stéfan van der Walt), cividis (Jamie Nuñez, Christopher Anderton and Ryan Renslow, PLOS ONE 2018) and Google's Turbo (Apache-2.0, Anton Mikhailov), and the classic hot, jet and greys ramps.

Unimod's data and license are in `crates/sage-gui/assets/unimod/`; xiVIEW's are in the `xiview` folder of each release.

Data each release ships beside the programs:

* `genesets/go/`: the [Gene Ontology](https://geneontology.org) (CC BY 4.0, Gene Ontology Consortium) for the results explorer's enrichment: the ontology (`go-basic.obo`) and the annotation files of 25 organisms from the GO Consortium's release of 2026-08-05 ([doi:10.5281/zenodo.21844811](https://doi.org/10.5281/zenodo.21844811)), trimmed to what XNova reads. The folder's `README.md` names the files, says what was left out, and how to cite GO.
