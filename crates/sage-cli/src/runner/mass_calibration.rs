//! Per-file mass recalibration (`mass_calibration`; by default for Bruker
//! timsTOF `.d` files only): each file's precursor and fragment mass errors,
//! measured on a first linear search of its spectra (at twice the fragment
//! tolerance; [`sage_core::mass_calibration`]), taken off its spectra before
//! they are searched. A file is measured once, when it is first read; the searches
//! that read it again (a crosslink search after `linear_proteins`) take the
//! same corrections.

use super::Runner;
use log::info;
use rayon::prelude::*;
use sage_core::mass::Tolerance;
use sage_core::mass_calibration::MassCalibration;
use sage_core::spectrum::ProcessedSpectrum;
use sage_cloudpath::FileFormat;
use serde::Serialize;
use std::collections::BTreeMap;
use std::time::Instant;

/// Spectra of one file searched in the first search at most
const SAMPLE: usize = 50_000;

/// One file's corrections, in `results.json`'s `qc` section
#[derive(Serialize, Clone, Debug)]
pub struct MassCalibrationRow {
    pub file: String,
    #[serde(flatten)]
    pub calibration: MassCalibration,
}

impl Runner {
    /// The spectra of a chunk of files for the searches: read and processed,
    /// then the files [`Runner::calibrates`] recalibrated
    pub(crate) fn read_search_spectra(
        &self,
        chunk: &[sage_cloudpath::Url],
        chunk_idx: usize,
        batch_size: usize,
    ) -> (Vec<ProcessedSpectrum>, Vec<ProcessedSpectrum>) {
        let (mut ms1, mut msn) = self.read_processed_spectra(chunk, chunk_idx, batch_size);
        let first = batch_size * chunk_idx;
        let files: Vec<usize> = (first..first + chunk.len()).filter(|&f| self.calibrates(f)).collect();
        if !files.is_empty() {
            self.calibrate_masses(&mut ms1, &mut msn, &files);
        }
        (ms1, msn)
    }

    /// Is file `file` recalibrated: `mass_calibration` `true` or `false`,
    /// else when it is a Bruker timsTOF `.d` file (whose TOF mass scale
    /// drifts with time from the instrument's last calibration)
    pub(crate) fn calibrates(&self, file: usize) -> bool {
        match self.parameters.mass_calibration {
            Some(on) => on,
            None => self.parameters.mzml_paths.get(file).is_some_and(|p| FileFormat::from(p.as_ref()) == FileFormat::TDF),
        }
    }

    /// Measure the errors of the files not measured yet (a first search of
    /// up to [`SAMPLE`] of each file's MS2 spectra, evenly spread), then take
    /// every file's errors off its spectra
    fn calibrate_masses(&self, ms1: &mut [ProcessedSpectrum], msn: &mut [ProcessedSpectrum], files: &[usize]) {
        let started = Instant::now();
        let known: Vec<usize> = match self.mass_calibrations.lock() {
            Ok(m) => m.keys().copied().collect(),
            Err(_) => return,
        };
        let todo: Vec<usize> = files.iter().copied().filter(|f| !known.contains(f)).collect();
        if !todo.is_empty() {
            let mut scorer = self.linear_scorer();
            scorer.annotate_matches = true;
            scorer.report_psms = 1;
            // twice the fragment tolerance: the errors are measured, not cut off
            scorer.fragment_tol = match scorer.fragment_tol {
                Tolerance::Ppm(lo, hi) => Tolerance::Ppm(2.0 * lo, 2.0 * hi),
                Tolerance::Pct(lo, hi) => Tolerance::Pct(2.0 * lo, 2.0 * hi),
                Tolerance::Da(lo, hi) => Tolerance::Da(2.0 * lo, 2.0 * hi),
            };
            let mut by_file: BTreeMap<usize, Vec<&ProcessedSpectrum>> = BTreeMap::new();
            for spectrum in msn.iter() {
                if spectrum.level == 2 && spectrum.masses.len() >= self.parameters.min_peaks && todo.contains(&spectrum.file_id) {
                    by_file.entry(spectrum.file_id).or_default().push(spectrum);
                }
            }
            let names = self.file_names(0..self.parameters.mzml_paths.len());
            let name = |file: usize| {
                names.iter().find(|(id, _)| *id == file).map(|(_, n)| n.clone()).unwrap_or_else(|| format!("file {}", file + 1))
            };
            let mut measured = BTreeMap::new();
            for &file in &todo {
                let spectra = by_file.remove(&file).unwrap_or_default();
                let step = spectra.len().div_ceil(SAMPLE).max(1);
                let sample: Vec<&ProcessedSpectrum> = spectra.iter().step_by(step).copied().collect();
                let mut features: Vec<_> = sample.par_iter().flat_map_iter(|s| scorer.score(s)).collect();
                // the search's own FDR: linear discriminant (else its fallback score), q-values
                if sage_core::ml::linear_discriminant::score_psms(&mut features, self.parameters.precursor_tol).is_none() {
                    features
                        .par_iter_mut()
                        .for_each(|f| f.discriminant_score = (-f.poisson as f32).ln_1p() + f.longest_y_pct / 3.0);
                }
                features.par_sort_unstable_by(|a, b| b.discriminant_score.total_cmp(&a.discriminant_score));
                sage_core::ml::qvalue::spectrum_q_value(&mut features);
                let calibration = MassCalibration::estimate(features.iter().filter(|f| MassCalibration::accepts(f)));
                match &calibration {
                    Some(c) => {
                        let fragments = match c.fragment_range() {
                            Some((lo, hi)) if (hi - lo).abs() >= 0.05 => format!("fragments {lo:+.1} to {hi:+.1} ppm (by m/z)"),
                            Some((lo, _)) => format!("fragments {lo:+.1} ppm"),
                            None => format!("fragments left as they are ({} matched, too few)", c.fragments),
                        };
                        info!(
                            "- mass calibration, {}: {} first-search matches at 1% FDR (of {} spectra): precursors {:+.1} ppm, {}; taken off",
                            name(file),
                            crate::progress::thousands(c.psms),
                            crate::progress::thousands(sample.len()),
                            c.precursor_ppm,
                            fragments
                        );
                    }
                    None => info!(
                        "- mass calibration, {}: too few first-search matches at 1% FDR (of {} spectra); left as it is",
                        name(file),
                        crate::progress::thousands(sample.len())
                    ),
                }
                measured.insert(file, calibration);
            }
            if let Ok(mut m) = self.mass_calibrations.lock() {
                m.extend(measured);
            }
        }
        let calibrations = match self.mass_calibrations.lock() {
            Ok(m) => m.clone(),
            Err(_) => return,
        };
        let apply = |spectrum: &mut ProcessedSpectrum| {
            if let Some(Some(c)) = calibrations.get(&spectrum.file_id) {
                c.apply(spectrum);
            }
        };
        msn.par_iter_mut().for_each(apply);
        ms1.par_iter_mut().for_each(apply);
        if let Ok(mut t) = self.timing.lock() {
            t.linear += started.elapsed();
        }
    }

    /// The corrections of every file, for `results.json`
    pub(crate) fn mass_calibration_rows(&self) -> Vec<MassCalibrationRow> {
        let names = self.file_names(0..self.parameters.mzml_paths.len());
        let calibrations = match self.mass_calibrations.lock() {
            Ok(m) => m.clone(),
            Err(_) => return vec![],
        };
        calibrations
            .into_iter()
            .filter_map(|(file, c)| {
                let file = names.iter().find(|(id, _)| *id == file).map(|(_, n)| n.clone()).unwrap_or_else(|| format!("file {}", file + 1));
                Some(MassCalibrationRow { file, calibration: c? })
            })
            .collect()
    }
}
