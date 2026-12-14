<!-- nav -->
[Guide](README.md) · [Walkthrough](walkthrough.md) · [Files](files.md) · [Database & enzyme](database.md) · [Modifications](modifications.md) · [Tolerances & spectra](spectra.md) · [Scoring & output](scoring.md) · [Crosslinking](crosslinking.md) · [Quantification](quantification.md) · [Design](design.md) · [Progress](progress.md) · **Annotated spectra** · [Raw-data viewer](raw-data-viewer.md) · [Results explorer](explorer.md) · [What XNova does](features.md) · [Benchmarks](benchmark.md)
<!-- /nav -->

# Annotated spectra

Every match of a results folder with its annotated spectrum, and the views of a crosslink search as a whole: the crosslink plot, the protein network, the FDR figures and xiVIEW. **View spectra** after a search opens this tab on its results; any other results folder can be opened here too.

<p align="center">
  <a href="images/tab-annotated-spectra.png?raw=true"><img src="images/tab-annotated-spectra.png" alt="The Annotated spectra tab in the dark theme: the list of the example's matches, a DSSO crosslink's annotated spectrum and its peptide map"></a>
</p>

- **The list of matches:** filtered by kind (linear peptides, crosslinks, loop-links and multivalent species, in any combination), by q-value and by peptide, protein or scan. The Up and Down arrow keys step through it.
- **The spectrum:** each peak coloured and labelled by its ion series, drawn by the engine of [Annotator](https://github.com/snijderlab/annotator), with the stub ions of an MS-cleavable linker in their stub's colours and the linker's diagnostic ions in violet. Spectra are read as they were searched (mzML, MGF, Thermo `.raw` and timsTOF `.d`).
- **The peptide map:** the two peptides joined by a bridge at their linked residues (a loop-link as a bracket, a multivalent species as one row per peptide), with each peptide's protein and link positions. The spectrum and the map are linked: hover over or click a peak and the residues its ions hold are framed in the map, or a hook or stub triangle in the map and all its peaks are picked out in the spectrum.
- **Export figure:** the spectrum and map as SVG or PDF (vector), or PNG and TIFF at 300 to 1200 dpi.
- **Show in raw data** opens the match in the [raw-data viewer](raw-data-viewer.md), and **Open in xiVIEW** the whole search in xiVIEW (below).

In the example: the best DSSO crosslink of the ribosome library, with its stub doublets.

## Crosslink plot

**Crosslink plot…** draws the crosslinks at 1% FDR as a circular plot in the style of [Circos](https://circos.ca), with a live preview of every choice: which proteins and crosslinks, colours, tracks (crosslinked sites, sequence coverage, the linker's residues, your own domains), fonts, highlights and templates. Every crosslink search also writes it to the results' `circos` folder.

<p align="center">
  <a href="images/circos.png?raw=true"><img src="images/circos.png" alt="The crosslink plot window in the dark theme with the example's crosslinks between the ribosomal proteins"></a>
</p>

## Protein network

**Protein network…** draws the proteins as an interaction network: a node per protein, sized by its crosslinks, and an edge per crosslinked pair. **Look up in UniProt and STRING** adds what is known about each protein and which pairs STRING knows (only the accessions are sent), to colour nodes by complex, pathway or GO term and edges by what is known.

<p align="center">
  <a href="images/network.png?raw=true"><img src="images/network.png" alt="The protein network window in the dark theme with the example's ribosomal proteins"></a>
</p>

## xiVIEW

**Open in xiVIEW** shows the search in the Rappsilber Laboratory's [xiVIEW](https://github.com/Rappsilber-Laboratory/xiview) in your web browser, served by `sage-gui` on this computer (nothing is uploaded), at XNova's FDR of 1%, 5% or 10% (the menu next to the button). Its network view of the example's crosslinks at 1% FDR, between the 33 proteins they join (xiVIEW keeps its own light colours):

<p align="center">
  <a href="images/xiview.png?raw=true"><img src="images/xiview.png" alt="xiVIEW's network view of the example's crosslinks at 1% FDR: 33 proteins, 264 protein pairs, 545 links between proteins and 96 within them"></a>
</p>

xiVIEW also has matrix, circular and 3D structure views, filters, and each match's annotated spectrum in xiSPEC.

## FDR figures

**FDR figures** draws the target-decoy FDR of each FDR group and the crosslinks accepted as the FDR goes from 0 to 10%; every crosslink search also writes them to the results' `fdr` folder.

See [what XNova does](features.md#annotated-spectra) and [CROSSLINKING.md](../CROSSLINKING.md#crosslink-plots-circos) for every option of these views.

<!-- pager -->
← [Progress](progress.md) · [Guide](README.md) · [Raw-data viewer](raw-data-viewer.md) →
<!-- /pager -->
