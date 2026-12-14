<!-- nav -->
[Guide](README.md) · [Walkthrough](walkthrough.md) · [Files](files.md) · [Database & enzyme](database.md) · [Modifications](modifications.md) · **Tolerances & spectra** · [Scoring & output](scoring.md) · [Crosslinking](crosslinking.md) · [Quantification](quantification.md) · [Design](design.md) · [Progress](progress.md) · [Annotated spectra](annotated-spectra.md) · [Raw-data viewer](raw-data-viewer.md) · [Results explorer](explorer.md) · [What XNova does](features.md) · [Benchmarks](benchmark.md)
<!-- /nav -->

# Tolerances & spectra

How closely precursor and fragment masses must match, which fragment charges are tried, and how the spectra are prepared before they are scored.

<p align="center">
  <a href="images/tab-spectra.png?raw=true"><img src="images/tab-spectra.png" alt="The Tolerances and spectra tab in the dark theme, with 5 ppm precursor and 10 ppm fragment tolerances"></a>
</p>

In the example: 5 ppm precursor and 10 ppm fragment tolerance (the paper's settings), and XNova's defaults for the rest.

## Every option

<!-- options:spectra -->
#### Mass tolerances

| Option | What it does |
|---|---|
| **Precursor tolerance** | Allowed difference between measured and calculated precursor mass.<br>• Orbitrap / timsTOF: -10 to 10 ppm (or -20 to 20)<br>• Open search for unknown modifications: -500 to 100 da (raise the bucket size too) |
| **Fragment tolerance** | Allowed difference for fragment ions.<br>• Orbitrap HCD (high resolution MS2): -10 to 10 ppm (or ±20 ppm)<br>• timsTOF: -20 to 20 ppm<br>• Ion trap (low resolution MS2): -0.5 to 0.5 da |
| **Isotope errors** | Also accept precursors picked on the wrong isotope peak (C13 errors).<br>Example: -1 to 3 tries M-1 … M+3. Default 0 to 0 (off). Increases search time. |

#### Fragment charge

| Option | What it does |
|---|---|
| **Max fragment charge** | Highest fragment ion charge to consider. Unset = precursor charge - 1. Example: 1 for low charge peptides, 2 for most HCD data. |

#### Spectrum processing

| Option | What it does |
|---|---|
| **Deisotope** | Collapse isotope peaks and assign charges to fragment peaks. Recommended for high-resolution MS2 (Orbitrap, timsTOF) and for crosslink searches. |
| **Chimeric spectra** | Search for a second co-fragmented peptide in each spectrum. Ignored in crosslink searches. |
| **Wide window (DIA)** | Data-independent acquisition mode: ignore the precursor mass and use the isolation window. Not supported for crosslink searches. |
| **Min peaks** | Skip spectra with fewer peaks than this. Default 15. |
| **Max peaks** | Keep only the N most intense peaks per spectrum. Unset = Sage's choice: 150, or 300 for MS-cleavable crosslinkers (their doublet peaks are often weak). |
| **Min matched peaks** | A PSM needs at least this many matched b/y (etc.) ions. Default 4. |
| **timsTOF ion mobility** | How scan numbers of Bruker timsTOF data become 1/K0 (precursor mobility, MS1 traces for LFQ and SILAC):<br>• calibrated (default): each frame's calibration in analysis.tdf (TimsCalibration), as Bruker's software reports it<br>• linear: a straight line between the acquisition limits, as XNova 1.2 and earlier and upstream Sage report it (off by up to about 0.02 1/K0) |
| **timsTOF ion mobility peaks** | Measure each DDA-PASEF precursor's peak along 1/K0: a Gaussian fitted to its ions in its parent MS1 frame. The results then give its start and end (the centre -/+ 2 sigma, 95% of its ions) and FWHM next to its 1/K0 and CCS. Peaks with fewer than 20 ion hits are left empty. It decodes each run's MS1 frames: a few seconds per run. |
<!-- /options:spectra -->

<!-- pager -->
← [Modifications](modifications.md) · [Guide](README.md) · [Scoring & output](scoring.md) →
<!-- /pager -->
