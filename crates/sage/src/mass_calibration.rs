//! Per-file mass recalibration, from a first search of the file's spectra.
//!
//! An instrument's mass scale drifts between its calibrations: a 2018 timsTOF
//! Pro (PRIDE PXD014777), read exactly as Bruker's software reads it, measured
//! its precursors -5.8 ppm and its fragments -9.8 ppm from the peptides' masses
//! three days after its calibration; a 2025 timsTOF SCP, calibrated with three
//! ions between m/z 622 and 1222, measured fragments from -8 ppm below m/z 300
//! to +6 ppm above 1200. A fixed tolerance window then cuts off one side of
//! the errors (on the 2018 runs, a 30/40 ppm search found 60% more PSMs than a
//! 20/20 ppm one), and MS1 quantification at 5 ppm finds nothing.
//!
//! So each file's errors are measured on the matches of a first search (the
//! linear search of its spectra, or of a sample of them, at the search's
//! precursor tolerance and twice its fragment tolerance, so that the window
//! does not cut off one side of the fragment errors), at 1% FDR (the
//! search's own linear discriminant and q-values). Each error is the centre of its
//! distribution: the median, then the median of the errors within
//! [`CENTRE_PPM`] of it, until it settles (random matches spread evenly over
//! the window and would pull a plain median towards its middle).
//!
//! - precursors: the centre of the ppm errors, taken off every precursor m/z
//!   and every MS1 peak of the file;
//! - fragments: the centre of the ppm errors in up to [`MAX_BINS`] m/z ranges
//!   with the same number of matched fragments, linear between their median
//!   m/z and constant beyond, taken off every MS2 peak.
//!
//! A file with fewer than [`MIN_PSMS`] such matches (or [`MIN_FRAGMENTS`]
//! matched fragments, for the fragment errors) is left as it is.

use crate::mass::PROTON;
use crate::scoring::Feature;
use crate::spectrum::ProcessedSpectrum;
use serde::{Deserialize, Serialize};

/// Matches at 1% FDR a file needs for its precursor errors
pub const MIN_PSMS: usize = 50;
/// Matched fragments (of those matches) a file needs for its fragment errors
pub const MIN_FRAGMENTS: usize = 500;
/// Matched fragments per m/z range at least
pub const FRAGMENTS_PER_BIN: usize = 500;
/// m/z ranges of the fragment errors at most
pub const MAX_BINS: usize = 8;
/// FDR of the matches the errors are measured on
pub const FDR: f32 = 0.01;
/// The errors within this many ppm of the centre settle it
pub const CENTRE_PPM: f32 = 10.0;

/// One file's mass errors, in ppm, taken off its m/z values
#[derive(Serialize, Deserialize, Clone, Debug, PartialEq)]
pub struct MassCalibration {
    /// precursors and MS1 peaks
    pub precursor_ppm: f32,
    /// fragments: (m/z, ppm), ascending in m/z; empty when too few were matched
    pub fragment_ppm: Vec<(f32, f32)>,
    /// matches at 1% FDR the errors are measured on
    pub psms: usize,
    /// fragments of those matches
    pub fragments: usize,
}

/// The centre of a distribution of errors on a flat background: the
/// median, then the median of the errors within [`CENTRE_PPM`] of it
fn centre(values: &mut [f32]) -> f32 {
    let mut c = median(values);
    for _ in 0..10 {
        let mut near: Vec<f32> = values.iter().copied().filter(|v| (v - c).abs() <= CENTRE_PPM).collect();
        if near.len() < 10 {
            break;
        }
        let next = median(&mut near);
        if (next - c).abs() < 0.01 {
            c = next;
            break;
        }
        c = next;
    }
    c
}

fn median(values: &mut [f32]) -> f32 {
    values.sort_by(|a, b| a.total_cmp(b));
    let n = values.len();
    if n % 2 == 1 {
        values[n / 2]
    } else {
        (values[n / 2 - 1] + values[n / 2]) / 2.0
    }
}

impl MassCalibration {
    /// Is a first-search match one the errors are measured on: a rank-1
    /// target at [`FDR`] (its `spectrum_q` set)
    pub fn accepts(feature: &Feature) -> bool {
        feature.label == 1 && feature.rank == 1 && feature.spectrum_q <= FDR
    }

    /// The errors of one file's first-search matches at 1% FDR (`accepted`,
    /// scored with `annotate_matches` for the fragments); `None` with too few
    pub fn estimate<'a>(accepted: impl IntoIterator<Item = &'a Feature>) -> Option<Self> {
        let accepted: Vec<&Feature> = accepted.into_iter().collect();
        if accepted.len() < MIN_PSMS {
            return None;
        }
        let mut precursor: Vec<f32> = accepted.iter().map(|f| f.delta_mass).filter(|p| p.is_finite()).collect();
        let precursor_ppm = centre(&mut precursor);

        let mut fragments: Vec<(f32, f32)> = accepted
            .iter()
            .filter_map(|f| f.fragments.as_ref())
            .flat_map(|fr| {
                fr.mz_calculated
                    .iter()
                    .zip(&fr.mz_experimental)
                    .map(|(&calc, &exp)| (calc, (exp - calc) / calc * 1e6))
            })
            .filter(|(mz, ppm)| mz.is_finite() && *mz > 0.0 && ppm.is_finite())
            .collect();
        let n = fragments.len();
        let mut fragment_ppm = Vec::new();
        if n >= MIN_FRAGMENTS {
            fragments.sort_by(|a, b| a.0.total_cmp(&b.0));
            let bins = (n / FRAGMENTS_PER_BIN).clamp(1, MAX_BINS);
            for b in 0..bins {
                let part = &fragments[b * n / bins..(b + 1) * n / bins];
                let mut mz: Vec<f32> = part.iter().map(|p| p.0).collect();
                let mut ppm: Vec<f32> = part.iter().map(|p| p.1).collect();
                fragment_ppm.push((median(&mut mz), centre(&mut ppm)));
            }
        }
        Some(MassCalibration { precursor_ppm, fragment_ppm, psms: accepted.len(), fragments: n })
    }

    /// The fragment error at `mz`, ppm
    pub fn fragment_error(&self, mz: f32) -> f32 {
        let knots = &self.fragment_ppm;
        match knots.len() {
            0 => 0.0,
            _ if mz <= knots[0].0 => knots[0].1,
            n if mz >= knots[n - 1].0 => knots[n - 1].1,
            _ => {
                let i = knots.partition_point(|k| k.0 <= mz);
                let (a, b) = (knots[i - 1], knots[i]);
                let t = if b.0 > a.0 { (mz - a.0) / (b.0 - a.0) } else { 0.0 };
                a.1 + t * (b.1 - a.1)
            }
        }
    }

    /// A measured fragment m/z with its error taken off
    pub fn fragment_mz(&self, mz: f64) -> f64 {
        if self.fragment_ppm.is_empty() {
            return mz;
        }
        mz * (1.0 - self.fragment_error(mz as f32) as f64 * 1e-6)
    }

    /// A measured precursor (or MS1 peak) m/z with its error taken off
    pub fn precursor_mz(&self, mz: f64) -> f64 {
        mz * (1.0 - self.precursor_ppm as f64 * 1e-6)
    }

    /// The lowest and highest fragment error, ppm
    pub fn fragment_range(&self) -> Option<(f32, f32)> {
        let lo = self.fragment_ppm.iter().map(|k| k.1).fold(f32::INFINITY, f32::min);
        let hi = self.fragment_ppm.iter().map(|k| k.1).fold(f32::NEG_INFINITY, f32::max);
        lo.is_finite().then_some((lo, hi))
    }

    /// Take the errors off one of the file's spectra: its precursors (and,
    /// for MS1, its peaks) by the precursor error, its MS2 peaks by the
    /// fragment error at their m/z
    pub fn apply(&self, spectrum: &mut ProcessedSpectrum) {
        let precursor = 1.0 - self.precursor_ppm * 1e-6;
        for p in &mut spectrum.precursors {
            p.mz *= precursor;
            if let Some(target) = p.isolation_target.as_mut() {
                *target *= precursor;
            }
        }
        if spectrum.level == 1 {
            // MS1 masses are m/z less a proton
            for mass in &mut spectrum.masses {
                *mass = (*mass + PROTON) * precursor - PROTON;
            }
            return;
        }
        if self.fragment_ppm.is_empty() {
            return;
        }
        for (mass, &charge) in spectrum.masses.iter_mut().zip(&spectrum.charges) {
            let z = charge.max(1) as f32;
            let mz = *mass / z + PROTON;
            let corrected = mz * (1.0 - self.fragment_error(mz) * 1e-6);
            *mass = (corrected - PROTON) * z;
        }
        // keep the peaks sorted by mass (peaks of different charges may swap)
        if !spectrum.masses.windows(2).all(|w| w[0] <= w[1]) {
            let mut order: Vec<usize> = (0..spectrum.masses.len()).collect();
            order.sort_by(|&a, &b| spectrum.masses[a].total_cmp(&spectrum.masses[b]));
            let take = |v: &Vec<f32>| order.iter().map(|&i| v[i]).collect::<Vec<f32>>();
            spectrum.masses = take(&spectrum.masses);
            spectrum.intensities = take(&spectrum.intensities);
            spectrum.charges = order.iter().map(|&i| spectrum.charges[i]).collect();
            if spectrum.mobilities.len() == order.len() {
                spectrum.mobilities = take(&spectrum.mobilities);
            }
        }
    }
}

#[cfg(test)]
mod test {
    use super::*;
    use crate::scoring::Fragments;
    use crate::spectrum::Precursor;

    fn feature(label: i32, spectrum_q: f32, delta_mass: f32, fragments: &[(f32, f32)]) -> Feature {
        Feature {
            label,
            rank: 1,
            spectrum_q,
            delta_mass,
            fragments: Some(Fragments {
                mz_calculated: fragments.iter().map(|f| f.0).collect(),
                mz_experimental: fragments.iter().map(|f| f.0 * (1.0 + f.1 * 1e-6)).collect(),
                ..Default::default()
            }),
            ..Default::default()
        }
    }

    /// 300 targets at 1% FDR at -6 ppm whose fragments are -10 ppm below
    /// m/z 600 and -4 ppm above, then decoys and targets above 1%
    fn first_search() -> Vec<Feature> {
        let mut features: Vec<Feature> = (0..300)
            .map(|i| {
                let fragments: Vec<(f32, f32)> =
                    (0..12).map(|k| (200.0 + 100.0 * k as f32, if k < 4 { -10.0 } else { -4.0 })).collect();
                feature(1, 0.001, -6.0 + (i % 3) as f32 * 0.5 - 0.5, &fragments)
            })
            .collect();
        // not measured: decoys, targets above 1%, lower ranks
        features.extend((0..50).map(|_| feature(-1, 0.002, 30.0, &[(500.0, 25.0)])));
        features.extend((0..50).map(|_| feature(1, 0.02, 30.0, &[(500.0, 25.0)])));
        features.extend((0..50).map(|_| Feature { rank: 2, ..feature(1, 0.001, 30.0, &[(500.0, 25.0)]) }));
        features
    }

    #[test]
    fn measures_precursor_and_fragment_errors() {
        let features = first_search();
        let cal = MassCalibration::estimate(features.iter().filter(|f| MassCalibration::accepts(f))).unwrap();
        assert_eq!(cal.psms, 300);
        assert_eq!(cal.fragments, 3600);
        assert!((cal.precursor_ppm + 6.0).abs() < 1e-4, "{}", cal.precursor_ppm);
        // 3600 fragments, 500 per m/z range
        assert_eq!(cal.fragment_ppm.len(), 7);
        // (f32 m/z: errors to about 0.06 ppm)
        assert!((cal.fragment_error(150.0) + 10.0).abs() < 0.1, "{}", cal.fragment_error(150.0));
        assert!((cal.fragment_error(1500.0) + 4.0).abs() < 0.1, "{}", cal.fragment_error(1500.0));
        let (lo, hi) = cal.fragment_range().unwrap();
        assert!((lo + 10.0).abs() < 0.1 && (hi + 4.0).abs() < 0.1, "{lo} {hi}");
        // too few matches
        assert!(MassCalibration::estimate(features[..40].iter()).is_none());
    }

    /// Matches at -13 ppm, cut off at -20 by the window, over random matches
    /// spread from -40 to +40: the centre is the matches'
    #[test]
    fn centre_ignores_a_flat_background() {
        let mut v: Vec<f32> = (0..2000).map(|i| -13.0 + ((i % 41) as f32 - 20.0) * 0.35).filter(|v| *v >= -20.0).collect();
        v.extend((0..1600).map(|i| -40.0 + (i as f32) * 0.05));
        let plain = median(&mut v.clone());
        let c = centre(&mut v);
        assert!((c + 13.0).abs() < 0.5, "{c}");
        assert!((plain + 13.0).abs() > 2.0 * (c + 13.0).abs(), "{plain} {c}");
    }

    #[test]
    fn interpolates_between_bins() {
        let cal = MassCalibration { precursor_ppm: 0.0, fragment_ppm: vec![(300.0, -8.0), (900.0, 4.0)], psms: 1, fragments: 1 };
        assert_eq!(cal.fragment_error(100.0), -8.0);
        assert_eq!(cal.fragment_error(600.0), -2.0);
        assert_eq!(cal.fragment_error(2000.0), 4.0);
        assert!((cal.fragment_mz(600.0) - 600.0 * (1.0 + 2e-6)).abs() < 1e-9);
        let none = MassCalibration { fragment_ppm: vec![], ..cal };
        assert_eq!(none.fragment_error(600.0), 0.0);
        assert_eq!(none.fragment_mz(600.0), 600.0);
        // results.json rows read back
        let row = serde_json::json!({"precursor_ppm": -5.5, "fragment_ppm": [[300.0, -14.6], [1299.0, -31.1]], "psms": 5132, "fragments": 59141, "file": "a.d"});
        let back: MassCalibration = serde_json::from_value(row).unwrap();
        assert_eq!(back.fragment_ppm, vec![(300.0, -14.6), (1299.0, -31.1)]);
        assert!((back.precursor_mz(1000.0) - 1000.0055).abs() < 1e-9);
    }

    #[test]
    fn takes_the_errors_off_spectra() {
        let cal = MassCalibration { precursor_ppm: -6.0, fragment_ppm: vec![(500.0, -10.0)], psms: 1, fragments: 1 };
        let measured = |mz: f32, ppm: f32| mz * (1.0 + ppm * 1e-6);
        let mut ms2 = ProcessedSpectrum {
            level: 2,
            precursors: vec![Precursor { mz: measured(800.0, -6.0), isolation_target: Some(measured(800.5, -6.0)), ..Default::default() }],
            masses: vec![(measured(400.0, -10.0) - PROTON) * 2.0, measured(900.0, -10.0) - PROTON],
            intensities: vec![1.0, 2.0],
            charges: vec![2, 1],
            ..Default::default()
        };
        cal.apply(&mut ms2);
        assert!((ms2.precursors[0].mz - 800.0).abs() < 1e-4);
        assert!((ms2.precursors[0].isolation_target.unwrap() - 800.5).abs() < 1e-4);
        assert!((ms2.masses[0] - (400.0 - PROTON) * 2.0).abs() < 2e-4, "{}", ms2.masses[0]);
        assert!((ms2.masses[1] - (900.0 - PROTON)).abs() < 2e-4);
        let mut ms1 = ProcessedSpectrum { level: 1, masses: vec![measured(650.0, -6.0) - PROTON], ..Default::default() };
        cal.apply(&mut ms1);
        assert!((ms1.masses[0] - (650.0 - PROTON)).abs() < 1e-4);
    }

    #[test]
    fn keeps_peaks_sorted() {
        // a 1+ and a 2+ peak of nearly the same mass, corrected by different errors
        let cal = MassCalibration { precursor_ppm: 0.0, fragment_ppm: vec![(400.0, -30.0), (800.0, 30.0)], psms: 1, fragments: 1 };
        let mut ms2 = ProcessedSpectrum {
            level: 2,
            masses: vec![798.99, 799.0],
            intensities: vec![1.0, 2.0],
            charges: vec![1, 2],
            ..Default::default()
        };
        cal.apply(&mut ms2);
        assert!(ms2.masses.windows(2).all(|w| w[0] <= w[1]), "{:?}", ms2.masses);
        assert_eq!(ms2.intensities.len(), 2);
        assert_eq!(ms2.charges.iter().zip(&ms2.intensities).find(|(_, &i)| i == 2.0).map(|(&c, _)| c), Some(2));
    }
}
