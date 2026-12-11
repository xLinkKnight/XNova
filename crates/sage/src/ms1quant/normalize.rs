//! Normalization of ion intensities across runs, after IonQuant (Yu et al.,
//! Mol Cell Proteomics 2020; reimplemented from the paper): the run with the
//! most quantified ions is the reference; every other run's ions shared with
//! it give log-ratios, split into ten equal-count bins by intensity; each
//! bin's shift is the median of the ratios within one median absolute
//! deviation of their median, and every ion of the run takes the shift
//! interpolated at its intensity. Intensity-dependent biases between runs are
//! corrected, not only loading.
//!
//! The bins are by each ion's mean log intensity in the two runs (an MA
//! plot's A), not by the run's own intensity: binned by one noisy side, the
//! ions whose noise raised that side gather in the top bins and those it
//! lowered in the bottom ones, so equal ions would come out with a slope
//! (on 2018 timsTOF data, -0.44 to +0.35 log2 from the lowest to the highest
//! quarter). An ion takes the shift at its own intensity moved half that
//! shift towards the reference (where its A would be).

use super::Ion;

/// Bins of shared ions per run
const BINS: usize = 10;
/// Shared ions needed per bin (fewer ions: fewer bins); below one bin's
/// worth the run is left as it is
const PER_BIN: usize = 20;

/// Set every ion's `normalized` intensity; returns the reference run
pub fn normalize(ions: &mut [Ion], n_files: usize) -> Option<usize> {
    let counts: Vec<usize> = (0..n_files)
        .map(|run| ions.iter().filter(|ion| ion.runs[run].as_ref().is_some_and(|f| f.intensity > 0.0)).count())
        .collect();
    let reference = (0..n_files).max_by_key(|&run| (counts[run], std::cmp::Reverse(run)))?;
    if counts[reference] == 0 {
        return None;
    }
    for run in 0..n_files {
        let shifts = if run == reference { Vec::new() } else { shifts(ions, run, reference) };
        for ion in ions.iter_mut() {
            if let Some(f) = ion.runs[run].as_mut() {
                f.normalized = if f.intensity > 0.0 {
                    let own = f.intensity.log2();
                    let a = own + interpolate(&shifts, own) / 2.0;
                    f.intensity * 2f64.powf(interpolate(&shifts, a))
                } else {
                    f.intensity
                };
            }
        }
    }
    Some(reference)
}

/// The shifts (log2) of one run against the reference, at the centres of the
/// shared ions' intensity bins: `(mean log2 intensity of the two runs, shift)`,
/// increasing in intensity
fn shifts(ions: &[Ion], run: usize, reference: usize) -> Vec<(f64, f64)> {
    let mut pairs: Vec<(f64, f64)> = ions
        .iter()
        .filter_map(|ion| match (&ion.runs[run], &ion.runs[reference]) {
            (Some(x), Some(r)) if x.intensity > 0.0 && r.intensity > 0.0 => {
                let (lx, lr) = (x.intensity.log2(), r.intensity.log2());
                Some(((lx + lr) / 2.0, lr - lx))
            }
            _ => None,
        })
        .collect();
    if pairs.len() < PER_BIN {
        return Vec::new();
    }
    pairs.sort_by(|a, b| a.0.total_cmp(&b.0));
    let bins = (pairs.len() / PER_BIN).clamp(1, BINS);
    (0..bins)
        .map(|b| {
            let lo = b * pairs.len() / bins;
            let hi = (b + 1) * pairs.len() / bins;
            let bin = &pairs[lo..hi];
            let mut x: Vec<f64> = bin.iter().map(|p| p.0).collect();
            let mut ratios: Vec<f64> = bin.iter().map(|p| p.1).collect();
            (median(&mut x), trimmed_median(&mut ratios))
        })
        .collect()
}

/// The shift at `x`: linear between bin centres, flat beyond them
fn interpolate(shifts: &[(f64, f64)], x: f64) -> f64 {
    match shifts {
        [] => 0.0,
        [only] => only.1,
        _ => {
            if x <= shifts[0].0 {
                return shifts[0].1;
            }
            let last = shifts[shifts.len() - 1];
            if x >= last.0 {
                return last.1;
            }
            let i = shifts.partition_point(|s| s.0 <= x);
            let (a, b) = (shifts[i - 1], shifts[i]);
            if b.0 - a.0 <= 1e-12 {
                a.1
            } else {
                a.1 + (x - a.0) * (b.1 - a.1) / (b.0 - a.0)
            }
        }
    }
}

/// The median of the values within one median absolute deviation of the median
fn trimmed_median(x: &mut [f64]) -> f64 {
    let m = median(x);
    let mut dev: Vec<f64> = x.iter().map(|v| (v - m).abs()).collect();
    let mad = median(&mut dev);
    let mut kept: Vec<f64> = x.iter().copied().filter(|v| (v - m).abs() <= mad).collect();
    if kept.is_empty() {
        m
    } else {
        median(&mut kept)
    }
}

fn median(x: &mut [f64]) -> f64 {
    if x.is_empty() {
        return 0.0;
    }
    x.sort_by(f64::total_cmp);
    let n = x.len();
    if n % 2 == 1 {
        x[n / 2]
    } else {
        (x[n / 2 - 1] + x[n / 2]) / 2.0
    }
}

#[cfg(test)]
mod tests {
    use super::super::trace::Detected;
    use super::super::{Origin, RunFeature};
    use super::*;

    fn ion(intensities: &[Option<f64>]) -> Ion {
        Ion {
            analyte: 0,
            charge: 2,
            runs: intensities
                .iter()
                .map(|x| {
                    x.map(|i| RunFeature {
                        origin: Origin::Ms2,
                        intensity: i,
                        normalized: i,
                        peak: Detected::default(),
                        probability: 1.0,
                        q: 0.0,
                    })
                })
                .collect(),
            identified: vec![true; intensities.len()],
        }
    }

    #[test]
    fn a_run_loaded_at_half_is_scaled_back() {
        // run 1 has every ion at half; run 0 has one more ion (the reference)
        let mut ions: Vec<Ion> = (0..300).map(|i| ion(&[Some(1e5 * (1.0 + i as f64)), Some(0.5e5 * (1.0 + i as f64))])).collect();
        ions.push(ion(&[Some(1e6), None]));
        let reference = normalize(&mut ions, 2);
        assert_eq!(reference, Some(0));
        for ion in &ions[..300] {
            let (a, b) = (ion.runs[0].as_ref().unwrap(), ion.runs[1].as_ref().unwrap());
            assert_eq!(a.normalized, a.intensity);
            assert!((b.normalized / a.normalized - 1.0).abs() < 1e-9, "{} {}", a.normalized, b.normalized);
        }
    }

    #[test]
    fn an_intensity_dependent_bias_is_corrected_bin_by_bin() {
        // run 1 compresses intensities: x^0.9 (low ones too high, high ones too low)
        let mut ions: Vec<Ion> = (0..400)
            .map(|i| {
                let x = 1e4 * 1.02f64.powi(i);
                ion(&[Some(x), Some(x.powf(0.9) * 2.0)])
            })
            .collect();
        ions.push(ion(&[Some(1.0), None]));
        normalize(&mut ions, 2);
        let errors: Vec<f64> = ions[..400]
            .iter()
            .map(|ion| (ion.runs[1].as_ref().unwrap().normalized / ion.runs[0].as_ref().unwrap().normalized).log2().abs())
            .collect();
        let mean = errors.iter().sum::<f64>() / errors.len() as f64;
        // a single factor would leave errors of up to ~0.7 log2 units at the ends
        assert!(mean < 0.12, "mean log2 error {mean}");
    }

    #[test]
    fn equal_ions_measured_with_noise_keep_no_slope() {
        // run 1 loaded 1.27x, each side with its own noise (sd 0.4 log2)
        let mut seed = 7u64;
        let mut noise = || {
            // a sum of uniforms: near-normal, sd 0.4
            (0..12)
                .map(|_| {
                    seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                    (seed >> 11) as f64 / (1u64 << 53) as f64
                })
                .sum::<f64>()
                * 0.4
                - 2.4
        };
        let mut ions: Vec<Ion> = (0..4000)
            .map(|i| {
                let x = 12.0 + 10.0 * (i as f64 / 4000.0);
                ion(&[Some(2f64.powf(x + noise())), Some(2f64.powf(x + 0.35 + noise()))])
            })
            .collect();
        ions.push(ion(&[Some(1.0), None]));
        normalize(&mut ions, 2);
        let mut by_mean: Vec<(f64, f64)> = ions[..4000]
            .iter()
            .map(|ion| {
                let (a, b) = (ion.runs[0].as_ref().unwrap().normalized, ion.runs[1].as_ref().unwrap().normalized);
                ((a * b).sqrt(), (b / a).log2())
            })
            .collect();
        by_mean.sort_by(|x, y| x.0.total_cmp(&y.0));
        let quarter = |k: usize| {
            let mut r: Vec<f64> = by_mean[k * 1000..(k + 1) * 1000].iter().map(|p| p.1).collect();
            median(&mut r)
        };
        let (low, high) = (quarter(0), quarter(3));
        assert!(low.abs() < 0.08 && high.abs() < 0.08, "lowest quarter {low:+.3}, highest {high:+.3}");
    }

    #[test]
    fn too_few_shared_ions_leave_a_run_as_it_is() {
        let mut ions: Vec<Ion> = (0..5).map(|i| ion(&[Some(10.0 + i as f64), Some(1.0)])).collect();
        ions.push(ion(&[Some(3.0), None]));
        normalize(&mut ions, 2);
        assert!(ions[..5].iter().all(|ion| ion.runs[1].as_ref().unwrap().normalized == 1.0));
        assert_eq!(trimmed_median(&mut [1.0, 2.0, 3.0, 100.0]), 2.5);
        assert_eq!(interpolate(&[(0.0, 1.0), (2.0, 3.0)], 1.0), 2.0);
    }
}
