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

use super::{Ion, RunGroups};
use std::collections::BTreeMap;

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

/// What delayed normalization did
#[derive(Clone, Debug, Default, PartialEq)]
pub struct DelayedSummary {
    /// The runs given a factor (a sample's fractions), and their samples
    pub runs: usize,
    pub samples: usize,
    /// Ions in two samples or more, the pairs of samples they compare
    pub ions: usize,
    pub pairs: usize,
    /// The smallest and the largest factor, and their runs
    pub min_factor: f64,
    pub max_factor: f64,
    pub min_run: Option<usize>,
    pub max_run: Option<usize>,
    pub iterations: usize,
}

/// Least-squares iterations at most
const MAX_ITERATIONS: usize = 60;

/// Normalization of fractionated samples, after MaxLFQ's delayed
/// normalization (Cox et al., Mol Cell Proteomics 2014; reimplemented from
/// the paper): each run (a fraction of a sample) gets a factor, and the
/// factors are the ones that make the ions' intensities summed over each
/// sample's fractions change least from sample to sample: the least squares
/// of the log ratios of every pair of samples an ion is in, robustly
/// weighted so that the ions that really change do not count (Huber weights
/// first, then Tukey's biweight from that fit). The fit sets the fractions
/// of each sample against each other; each sample's level is then the
/// median of its ions' log ratios to the sample with the most ions, within
/// one MAD of it (as the run-to-run normalization's), where the ions that
/// change can no longer pull it. The fractions of one sample are
/// never compared with each other: a sample alone keeps its fractions as
/// they are, and a run no sample has (identified only) is not normalized.
/// Each ion's `normalized` intensity in a run is its intensity times the
/// run's factor.
pub fn delayed(ions: &mut [Ion], groups: &RunGroups) -> DelayedSummary {
    let n_files = groups.sample.len();
    // the unknowns: a log2 factor per run with a sample
    let runs: Vec<usize> = (0..n_files).filter(|&r| groups.sample[r].is_some()).collect();
    let column: Vec<Option<usize>> = {
        let mut c = vec![None; n_files];
        for (i, &r) in runs.iter().enumerate() {
            c[r] = Some(i);
        }
        c
    };
    let k = runs.len();
    let samples: std::collections::BTreeSet<usize> = groups.sample.iter().flatten().copied().collect();
    // each ion in two samples or more: per sample, (column, intensity) of its runs
    let data: Vec<Vec<Vec<(usize, f64)>>> = ions
        .iter()
        .filter_map(|ion| {
            let mut by: BTreeMap<usize, Vec<(usize, f64)>> = BTreeMap::new();
            for (run, f) in ion.runs.iter().enumerate() {
                if let (Some(f), Some(c), Some(s)) = (f, column.get(run).copied().flatten(), groups.sample.get(run).copied().flatten()) {
                    if f.intensity > 0.0 && f.intensity.is_finite() {
                        by.entry(s).or_default().push((c, f.intensity));
                    }
                }
            }
            (by.len() >= 2).then(|| by.into_values().collect())
        })
        .collect();
    let pairs: usize = data.iter().map(|d| d.len() * (d.len() - 1) / 2).sum();
    let mut factor = vec![0.0f64; k];
    let mut iterations = 0;
    // Huber weights to converge, then Tukey's biweight from there
    for weigh in [huber as fn(&[f64]) -> Vec<f64>, tukey] {
        if pairs == 0 || k < 2 {
            break;
        }
        let mut lambda = 1e-3;
        for _ in 0..MAX_ITERATIONS {
            iterations += 1;
            // residuals, their weights, and the normal equations at the factors
            let (residuals, _) = pair_terms(&data, &factor, k, None);
            let weights = weigh(&residuals);
            let (a, g) = pair_terms(&data, &factor, k, Some(&weights)).1.expect("normal equations");
            let current = objective(&residuals, &weights);
            let mut moved = false;
            for _ in 0..12 {
                let mut m = a.clone();
                let ridge = 1e-9 * (0..k).map(|i| a[i][i]).fold(0.0, f64::max) + 1e-12;
                for (i, row) in m.iter_mut().enumerate() {
                    row[i] += lambda * a[i][i] + ridge;
                }
                let Some(step) = super::proteins::solve(m, g.iter().map(|x| -x).collect()) else {
                    lambda *= 10.0;
                    continue;
                };
                let trial: Vec<f64> = factor.iter().zip(&step).map(|(f, d)| f + d).collect();
                let (r, _) = pair_terms(&data, &trial, k, None);
                if objective(&r, &weights) <= current {
                    let largest = step.iter().fold(0.0f64, |m, d| m.max(d.abs()));
                    factor = trial;
                    lambda = (lambda / 3.0).max(1e-9);
                    moved = largest > 1e-6;
                    break;
                }
                lambda *= 5.0;
            }
            if !moved {
                break;
            }
        }
    }
    // each sample's level: the median log ratio of its summed ions to the
    // sample with the most ions
    if pairs > 0 && k > 1 {
        let mut sample_of = vec![usize::MAX; k];
        for (i, &r) in runs.iter().enumerate() {
            sample_of[i] = groups.sample[r].unwrap_or(usize::MAX);
        }
        let n_samples = samples.iter().max().map_or(0, |m| m + 1);
        let mut counts = vec![0usize; n_samples];
        let sums: Vec<Vec<(usize, f64)>> = data
            .iter()
            .map(|ion| {
                ion.iter()
                    .map(|runs| {
                        let s = sample_of[runs[0].0];
                        counts[s] += 1;
                        (s, runs.iter().map(|&(c, x)| x * 2f64.powf(factor[c])).sum::<f64>().log2())
                    })
                    .collect()
            })
            .collect();
        if let Some(reference) = (0..n_samples).max_by_key(|&s| (counts[s], std::cmp::Reverse(s))) {
            for s in 0..n_samples {
                if s == reference {
                    continue;
                }
                let mut ratios: Vec<f64> = sums
                    .iter()
                    .filter_map(|ion| {
                        let a = ion.iter().find(|(x, _)| *x == s)?.1;
                        let b = ion.iter().find(|(x, _)| *x == reference)?.1;
                        Some(a - b)
                    })
                    .collect();
                if ratios.len() >= 10 {
                    // within one MAD of the median: the ions that change all one
                    // way (a spike-in) would move a plain median with them
                    let shift = trimmed_median(&mut ratios);
                    for (i, f) in factor.iter_mut().enumerate() {
                        if sample_of[i] == s {
                            *f -= shift;
                        }
                    }
                }
            }
        }
    }
    // the factors on every ion of the runs with a sample
    for ion in ions.iter_mut() {
        for (run, f) in ion.runs.iter_mut().enumerate() {
            if let (Some(f), Some(c)) = (f.as_mut(), column.get(run).copied().flatten()) {
                f.normalized = f.intensity * 2f64.powf(factor[c]);
            }
        }
    }
    let linear: Vec<f64> = factor.iter().map(|f| 2f64.powf(*f)).collect();
    let lowest = (0..k).min_by(|&a, &b| linear[a].total_cmp(&linear[b]));
    let highest = (0..k).max_by(|&a, &b| linear[a].total_cmp(&linear[b]));
    DelayedSummary {
        runs: k,
        samples: samples.len(),
        ions: data.len(),
        pairs,
        min_factor: lowest.map_or(1.0, |i| linear[i]),
        max_factor: highest.map_or(1.0, |i| linear[i]),
        min_run: lowest.map(|i| runs[i]),
        max_run: highest.map(|i| runs[i]),
        iterations,
    }
}

/// Every pair of samples of every ion: the log2 ratio of their summed
/// intensities at the factors `factor` (log2); with `weights`, also the
/// normal equations of the weighted least squares (J'WJ and J'Wr, the
/// Jacobian's entries being each run's share of its sample's sum)
#[allow(clippy::type_complexity)]
fn pair_terms(
    data: &[Vec<Vec<(usize, f64)>>],
    factor: &[f64],
    k: usize,
    weights: Option<&[f64]>,
) -> (Vec<f64>, Option<(Vec<Vec<f64>>, Vec<f64>)>) {
    let mut residuals = Vec::new();
    let mut normal = weights.map(|_| (vec![vec![0.0f64; k]; k], vec![0.0f64; k]));
    let mut at = 0;
    for ion in data {
        // per sample: log2 of the sum, and each run's share of it
        let sums: Vec<(f64, Vec<(usize, f64)>)> = ion
            .iter()
            .map(|runs| {
                let scaled: Vec<(usize, f64)> = runs.iter().map(|&(c, x)| (c, x * 2f64.powf(factor[c]))).collect();
                let total: f64 = scaled.iter().map(|(_, x)| x).sum();
                (total.log2(), scaled.into_iter().map(|(c, x)| (c, x / total)).collect())
            })
            .collect();
        for i in 0..sums.len() {
            for j in i + 1..sums.len() {
                let r = sums[i].0 - sums[j].0;
                residuals.push(r);
                if let (Some((a, g)), Some(w)) = (normal.as_mut(), weights) {
                    let w = w[at];
                    let v: Vec<(usize, f64)> = sums[i].1.iter().copied().chain(sums[j].1.iter().map(|&(c, s)| (c, -s))).collect();
                    for &(p, x) in &v {
                        g[p] += w * x * r;
                        for &(q, y) in &v {
                            a[p][q] += w * x * y;
                        }
                    }
                }
                at += 1;
            }
        }
    }
    (residuals, normal)
}

/// Huber weights of the residuals: 1 within 1.345 robust standard
/// deviations (1.4826 MAD about 0, at least 0.05 log2), less beyond
fn huber(residuals: &[f64]) -> Vec<f64> {
    let mut abs: Vec<f64> = residuals.iter().map(|r| r.abs()).collect();
    let sigma = (1.4826 * median(&mut abs)).max(0.05);
    let c = 1.345 * sigma;
    residuals.iter().map(|r| if r.abs() <= c { 1.0 } else { c / r.abs() }).collect()
}

/// Tukey's biweight of the residuals: (1 - (r / c)^2)^2 within c = 4.685
/// robust standard deviations (1.4826 MAD about 0, at least 0.05 log2), 0
/// beyond: the ions that really change carry no weight
fn tukey(residuals: &[f64]) -> Vec<f64> {
    let mut abs: Vec<f64> = residuals.iter().map(|r| r.abs()).collect();
    let sigma = (1.4826 * median(&mut abs)).max(0.05);
    let c = 4.685 * sigma;
    residuals
        .iter()
        .map(|r| {
            let u = r / c;
            if u.abs() < 1.0 {
                (1.0 - u * u).powi(2)
            } else {
                0.0
            }
        })
        .collect()
}

/// The weighted sum of squares the factors minimize
fn objective(residuals: &[f64], weights: &[f64]) -> f64 {
    residuals.iter().zip(weights).map(|(r, w)| w * r * r).sum()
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

    /// Two samples of three fractions each, every ion in its main fraction
    /// and spilling into the next; sample B's fractions loaded at 2, 0.5 and
    /// 1.5 times A's, and a tenth of its ions really 4 times as abundant
    fn fractionated() -> (Vec<Ion>, RunGroups) {
        let (load_a, load_b) = ([1.0, 1.0, 1.0], [2.0, 0.5, 1.5]);
        let ions = (0..300)
            .map(|i| {
                let abundance = 1e5 * (1.0 + i as f64);
                let main = i % 3;
                let share = |f: usize| if f == main { 0.8 } else if f == (main + 1) % 3 { 0.2 } else { 0.0 };
                let change = if i < 30 { 4.0 } else { 1.0 };
                let a = (0..3).map(|f| (share(f) > 0.0).then(|| abundance * share(f) * load_a[f]));
                let b = (0..3).map(|f| (share(f) > 0.0).then(|| abundance * share(f) * load_b[f] * change));
                ion(&a.chain(b).collect::<Vec<_>>())
            })
            .collect();
        let groups = RunGroups { sample: vec![Some(0), Some(0), Some(0), Some(1), Some(1), Some(1)], fraction: vec![None; 6] };
        (ions, groups)
    }

    fn sums(ion: &Ion) -> (f64, f64) {
        let total = |runs: std::ops::Range<usize>| runs.filter_map(|r| ion.runs[r].as_ref()).map(|f| f.normalized).sum::<f64>();
        (total(0..3), total(3..6))
    }

    #[test]
    fn fractions_take_the_factors_that_keep_samples_sums_steady() {
        let (mut ions, groups) = fractionated();
        let summary = delayed(&mut ions, &groups);
        assert_eq!((summary.runs, summary.samples, summary.ions), (6, 2, 300));
        // the unchanged ions' sums are equal again, the changed ones 4 times
        for (i, ion) in ions.iter().enumerate() {
            let (a, b) = sums(ion);
            let want = if i < 30 { 2.0 } else { 0.0 };
            assert!(((b / a).log2() - want).abs() < 0.01, "ion {i}: log2 B/A {}", (b / a).log2());
        }
        // each fraction of B scaled by the inverse of its loading against A's
        let factor = |run: usize| ions.iter().find_map(|ion| ion.runs[run].as_ref().map(|f| f.normalized / f.intensity)).unwrap();
        for (f, load) in [2.0, 0.5, 1.5].iter().enumerate() {
            assert!((factor(3 + f) / factor(f) * load - 1.0).abs() < 0.01, "fraction {f}");
        }
    }

    #[test]
    fn a_sample_alone_keeps_its_fractions() {
        let (mut ions, _) = fractionated();
        // one sample of six fractions: nothing to compare them with
        let groups = RunGroups { sample: vec![Some(0); 6], fraction: vec![None; 6] };
        let summary = delayed(&mut ions, &groups);
        assert_eq!(summary.pairs, 0);
        for ion in &ions {
            for f in ion.runs.iter().flatten() {
                assert_eq!(f.normalized, f.intensity);
            }
        }
        // a run no sample has is not normalized
        let (mut ions, mut groups) = fractionated();
        groups.sample[5] = None;
        delayed(&mut ions, &groups);
        for ion in &ions {
            if let Some(f) = &ion.runs[5] {
                assert_eq!(f.normalized, f.intensity);
            }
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
