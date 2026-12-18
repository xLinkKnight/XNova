<!-- nav -->
[Guide](README.md) · [Walkthrough](walkthrough.md) · [Files](files.md) · [Database & enzyme](database.md) · [Modifications](modifications.md) · [Tolerances & spectra](spectra.md) · [Scoring & output](scoring.md) · [Crosslinking](crosslinking.md) · [Quantification](quantification.md) · [Design](design.md) · [Progress](progress.md) · [Annotated spectra](annotated-spectra.md) · **Raw-data viewer** · [Results explorer](explorer.md) · [What XNova does](features.md) · [Benchmarks](benchmark.md)
<!-- /nav -->

# Raw-data viewer

**Raw data viewer…** at the top of `sage-gui` opens XNova's raw-data viewer in your web browser. It is served by `sage-gui` on this computer (nothing is uploaded; keep `sage-gui` open while you use it), and its layout follows GNPS2's [Bruker timsTOF Viewer](https://apps.gnps2.org/bruker_tims_viewer), in XNova's colours.

- **A run:** a timsTOF run (`.d`, with the Windows folder picker) or a Thermo run (`.raw`, with the file picker), with its acquisition details and TIC; heat maps of RT × m/z, RT × 1/K0 or m/z × 1/K0 (Thermo: RT × m/z), binned from the raw ion events, with zoom, colour maps and contrast; DIA isolation windows in light blue; its spectra, stepped with the arrow keys; and the XIC, RT × 1/K0 map and mobilogram of any ion you click.
- **A results folder** (**Open in raw data viewer**, or **Show in raw data** for the match picked on the [Annotated spectra](annotated-spectra.md) tab): its identifications drawn on the maps, coloured by kind.
- **A match:** its precursor in its MS1 scan with the isolation window and the isotope envelope expected for its mass, the XIC of its isotopes, its mobilogram with the fitted ion mobility peak (timsTOF), its annotated MS2, and the other spectra of the same peptides.
- **The results table:** every column of every result table, with a filter under each column, sorting, presets (such as XNova's 1% report), distributions and export.
- **Figures:** SVG, PDF and PNG of every panel, or of one of its graphs.

## Thermo runs (`.raw`)

The [example search](README.md#the-example)'s run (Q Exactive HF-X, DSSO ribosome library), with its acquisition details and its identifications drawn on the RT × m/z map:

<p align="center">
  <a href="images/rawview-run.png?raw=true"><img src="images/rawview-run.png" alt="The raw-data viewer in the dark theme on the example's Thermo run, with the identifications drawn on the RT by m/z heat map"></a>
</p>

The crosslink the [Annotated spectra](annotated-spectra.md) picture shows, in its raw data: its precursor in its MS1 scan, the XIC of its isotopes, its annotated MS2 and the other spectra of the same match.

<p align="center">
  <a href="images/rawview-match.png?raw=true"><img src="images/rawview-match.png" alt="The raw-data viewer in the dark theme on one crosslink of the example: its precursor, the XIC of its isotopes and its annotated MS2"></a>
</p>

## timsTOF runs (`.d`)

A timsTOF Pro run of five proteins crosslinked with PhoX (`ProteinMixPhoX70minlike60_Slot1-3_01_3671.d`, Steigenberger et al. 2020, PRIDE [PXD018189](https://www.ebi.ac.uk/pride/archive/projects/PXD018189)), searched against the five proteins (horse cytochrome c and myoglobin, yeast alcohol dehydrogenase 1, bovine glutamate dehydrogenase 1 and catalase) with XNova's defaults and PhoX on lysines and protein N-termini, trypsin with 2 missed cleavages, and 15 ppm precursor and 20 ppm fragment tolerance. On a 16-thread desktop it took 33 seconds and found 94 crosslink-spectrum matches and 74 unique crosslinks at 1% FDR.

The run on the m/z × 1/K0 map, where the ions of each charge fall in a band of their own, with its identifications:

<p align="center">
  <a href="images/rawview-timstof-run.png?raw=true"><img src="images/rawview-timstof-run.png" alt="The raw-data viewer in the dark theme on a timsTOF run, with the identifications drawn on the m/z by 1/K0 heat map"></a>
</p>

Its best crosslink in its raw data: the precursor in its MS1 frame within its ion mobility peak, the XIC of its isotopes, its mobilogram with the Gaussian fitted to that peak (behind the `ion_mobility_start`, `_end` and `_fwhm` columns), and its annotated MS2.

<p align="center">
  <a href="images/rawview-timstof-match.png?raw=true"><img src="images/rawview-timstof-match.png" alt="The raw-data viewer in the dark theme on one crosslink of the timsTOF run: its precursor, isotope XIC, mobilogram and annotated MS2"></a>
</p>

The [results explorer](explorer.md#spectra) shows the same match panels for a peptide's PSMs and a crosslink's CSMs, beside their list. Under a linear peptide's annotated MS2, **What if…** annotates the same spectrum with another peptide or modification site, mirrored under it.

See [what XNova does](features.md#raw-data-viewer-timstof-and-thermo-runs-and-every-match-in-its-raw-data) for more.

<!-- pager -->
← [Annotated spectra](annotated-spectra.md) · [Guide](README.md) · [Results explorer](explorer.md) →
<!-- /pager -->
