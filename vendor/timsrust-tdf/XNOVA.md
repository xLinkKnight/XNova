# timsrust-tdf 0.6.7, patched for XNova

The crates.io package `timsrust-tdf` 0.6.7 (part of
[timsrust](https://github.com/MannLabs/timsrust), Mann lab; git 430afcb, `crates/timsrust-tdf`),
Apache-2.0 (`licenses/timsrust/LICENSE`), used in place of the registry crate through
`[patch.crates-io]` in the workspace `Cargo.toml`.

## What was changed

Only `src/frame_reader/compression1.rs`, the reader of TDF files written with `TimsCompressionType` 1
(for example timsTOF Pro runs acquired with otofControl 5.1 in 2018; timsControl writes type 2,
which is untouched). The crate's own `Cargo.lock` was left out; everything else is as published.

- A scan's decompressed int32 values are a run-length code of its TOF bins from index 0: a value
  `v < 0` is a run of `-v` empty bins, a value `v >= 0` the intensity of the next bin
  (`decode_scan`). timsrust 0.6.7 read a gap as the distance from one event to the next (and an
  intensity right after an intensity as one bin further), as alphatims and alpharaw also do. Both
  readings agree on a scan's first event. After that, timsrust put each event one TOF bin too low
  for every event before it in the scan.
- A stored 0 takes its bin and gives no event (timsrust read it as a step back of one bin).
- The scan's end offset is checked against the blob, and three unit tests were added.

## Why: the evidence

PRIDE PXD014777, `20180809_120min_200ms_WEHI25_brute20k_timsON_100ng_HYE124A_Slot1-7_1_891.d`
(timsTOF Pro, otofControl 5.1, TDF 3.0). The folder holds the MGF that Bruker DataAnalysis 5.1
exported (`*_5.1.201.mgf`). Scripts and outputs are in
`sage-master\xnova-tools\analysis\timstof2018\type1`.

- Each of 300 MGF spectra was matched to its precursor (frames and scans from
  `PasefFrameMsMsInfo`), and every MGF peak was put on the TOF axis with the frame's
  `MzCalibration`. The share of MGF peaks with a decoded event within 0.1 TOF bins was 66.3% with
  the run-length reading and 14.0% with timsrust's (within 0.5 bins: 84.2% against 17.6%).
- DataAnalysis kept many peaks as single events (MGF intensity = event intensity + 0 or 1). For
  the 17,698 such lone events, the MGF peak sits +0.024 bins from the run-length reading's TOF
  index (IQR 0.011 bins, every one within 0.1 bins). Against timsrust's reading it sits +1.03 bins
  (IQR 3.0).
- With the run-length reading, the busiest MS1 scans of the run (up to 1,430 events) end at TOF
  index 397,885 to 397,887. The digitizer has 397,888 samples, so they reach its last one and
  never go past it. With timsrust's reading they end 290 to 650 bins short.
- libpappsomspp (PAPPSO's C++ library, `TimsFrameType1`) decodes type 1 the same way, as an
  independent reading of the format: each scan starts at TOF index 0, a negative value adds its
  absolute value, and an intensity takes the current index, which then moves on by one.
- An MS2 scan holds a few events, so fragments were scattered by a few bins: on 522,572
  fragments of 1% PSMs, the IQR of XNova's fragment errors was 16.7 ppm at every intensity,
  against 7.7 ppm for the MGF's peaks (4.5 ppm for the strongest fragments). An MS1 scan holds
  hundreds of events, so an ion's events spread over about +-250 ppm.

## Effect on XNova

PXD014777 (the two 2018 HYE124 runs, 20/20 ppm, `mass_calibration`, 1% FDR), before and after the
fix: 134,472 and 178,221 PSMs; 51,821 and 59,500 peptides; 7,587 and 7,901 proteins. Matched
fragments per PSM went from 8 to 11. Fragment errors by m/z went from -31..-14 ppm to -11..-6 ppm.
Ion mobility peaks were measured for 1.4% and then 61% of the precursors. Runs written with
compression type 2 do not reach this code: the PhoX (PXD018189) and RNA Pol II searches are
unchanged.

## Dropping the patch

Once timsrust decodes type 1 this way, delete `vendor/timsrust-tdf`, the `[patch.crates-io]`
section of the workspace `Cargo.toml` and `licenses/timsrust`, and remove its entry from
`licenses/README.md`.
