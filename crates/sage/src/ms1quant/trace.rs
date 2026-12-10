//! MS1 traces and peak detection for [`super`]: each run's MS1 spectra in
//! time order, the trace of an ion's first isotopes around a time, and the
//! peak in it (IonQuant's feature detection: min scans, min isotopes, apex
//! or area).

use crate::spectrum::ProcessedSpectrum;
use std::ops::Range;

/// Isotopes traced for every ion: the monoisotopic peak and the next two
pub const ISOTOPES: usize = 3;
/// Mass of a neutron, as `crate::mass::NEUTRON`
const NEUTRON: f32 = crate::mass::NEUTRON;
/// The peak ends where the smoothed trace falls below this share of its apex
const EDGE: f64 = 0.05;
/// An isotope counts when its trace follows the monoisotopic one this well
const MIN_ISOTOPE_CORRELATION: f64 = 0.5;

/// Every run's MS1 spectra in time order (indices into the spectra)
pub struct Ms1Index<'a> {
    spectra: &'a [ProcessedSpectrum],
    runs: Vec<Vec<usize>>,
    times: Vec<Vec<f32>>,
}

impl<'a> Ms1Index<'a> {
    pub fn new(spectra: &'a [ProcessedSpectrum], n_files: usize) -> Self {
        let mut runs = vec![Vec::new(); n_files];
        for (i, s) in spectra.iter().enumerate() {
            if s.level == 1 {
                if let Some(run) = runs.get_mut(s.file_id) {
                    run.push(i);
                }
            }
        }
        for run in &mut runs {
            run.sort_by(|&a, &b| spectra[a].scan_start_time.total_cmp(&spectra[b].scan_start_time));
        }
        let times = runs.iter().map(|run| run.iter().map(|&i| spectra[i].scan_start_time).collect()).collect();
        Self { spectra, runs, times }
    }

    pub fn has_run(&self, file: usize) -> bool {
        self.runs.get(file).is_some_and(|r| !r.is_empty())
    }

    /// Whether the run's MS1 peaks carry ion mobility
    pub fn has_mobility(&self, file: usize) -> bool {
        self.runs.get(file).and_then(|r| r.first()).is_some_and(|&i| !self.spectra[i].mobilities.is_empty())
    }

    /// The scans of `file` between `lo` and `hi` minutes, as positions in the run
    fn window(&self, file: usize, lo: f32, hi: f32) -> Range<usize> {
        let times = &self.times[file];
        times.partition_point(|&t| t < lo)..times.partition_point(|&t| t <= hi)
    }

    /// Summed intensity of the peaks within `ppm` of `mass` (m/z - proton,
    /// as the spectra store it) and, with ion mobility, inside `mobility`;
    /// with their intensity-weighted mass and mobility
    fn peak(s: &ProcessedSpectrum, mass: f32, ppm: f32, mobility: Option<(f32, f32)>) -> (f64, f64, f64) {
        let delta = mass * ppm * 1e-6;
        let lo = s.masses.partition_point(|&m| m < mass - delta);
        let hi = s.masses.partition_point(|&m| m <= mass + delta);
        let (mut sum, mut weighted_mass, mut weighted_mobility) = (0.0f64, 0.0f64, 0.0f64);
        for i in lo..hi {
            if let Some((im_lo, im_hi)) = mobility {
                match s.mobilities.get(i) {
                    Some(&im) if im >= im_lo && im <= im_hi => {
                        weighted_mobility += im as f64 * s.intensities[i] as f64;
                    }
                    Some(_) => continue,
                    None => {}
                }
            }
            let intensity = s.intensities[i] as f64;
            sum += intensity;
            weighted_mass += s.masses[i] as f64 * intensity;
        }
        (sum, weighted_mass, weighted_mobility)
    }
}

/// Where to look for an ion's peak in one run
#[derive(Clone, Copy, Debug)]
pub struct Query {
    pub file: usize,
    /// Neutral monoisotopic mass
    pub mass: f32,
    pub charge: u8,
    /// Theoretical relative abundances of the isotopes
    pub envelope: [f32; ISOTOPES],
    /// The apex must lie in this window (minutes)
    pub apex_lo: f32,
    pub apex_hi: f32,
    /// How far past the window the trace is read, for the peak's bounds
    pub margin: f32,
    /// Ion mobility window (1/K0), for runs with ion mobility
    pub mobility: Option<(f32, f32)>,
}

impl Query {
    /// Where isotope `i` sits in a spectrum's masses (m/z - proton)
    fn mass_of(&self, isotope: usize) -> f32 {
        (self.mass + isotope as f32 * NEUTRON) / self.charge as f32
    }
}

/// A peak found by [`detect`]
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Detected {
    /// Summed isotope trace at the apex
    pub apex: f64,
    /// Summed isotope trace integrated over the peak (intensity x minutes)
    pub area: f64,
    pub apex_rt: f32,
    pub start_rt: f32,
    pub end_rt: f32,
    /// Where the smoothed trace crosses half its apex
    pub half_start_rt: f32,
    pub half_end_rt: f32,
    /// Scans in the peak that carry the monoisotopic peak
    pub scans: usize,
    /// Scans at or above half the apex (how well the peak is sampled)
    pub scans_above_half: usize,
    /// Isotopes present, in order from the monoisotopic one
    pub isotopes: usize,
    /// Normalized spectral angle between the summed isotopes and the
    /// theoretical envelope (1 = the same shape)
    pub spectral_angle: f64,
    /// Kullback-Leibler divergence of the observed envelope from the theoretical one
    pub kl: f64,
    /// Mass error of the monoisotopic peak around the apex
    pub ppm: f32,
    /// Intensity-weighted 1/K0 of the monoisotopic peak around the apex (0 without ion mobility)
    pub mobility: f32,
}

/// Find the ion's peak in its run: trace the isotopes, smooth their sum,
/// take the highest apex inside the window, extend it to the local minima
/// (or 5% of the apex) on either side, and keep it if at least `min_scans`
/// scans carry the monoisotopic peak and `min_isotopes` isotopes follow it
pub fn detect(index: &Ms1Index, q: &Query, ppm: f32, min_scans: usize, min_isotopes: usize) -> Option<Detected> {
    if !index.has_run(q.file) {
        return None;
    }
    let window = index.window(q.file, q.apex_lo - q.margin, q.apex_hi + q.margin);
    let n = window.len();
    if n == 0 {
        return None;
    }
    let run = &index.runs[q.file];
    let times: Vec<f32> = index.times[q.file][window.clone()].to_vec();
    let masses: [f32; ISOTOPES] = std::array::from_fn(|i| q.mass_of(i));
    let mut traces = vec![[0.0f64; ISOTOPES]; n];
    let mut mono_mass = vec![0.0f64; n];
    let mut mono_mobility = vec![0.0f64; n];
    for (j, pos) in window.enumerate() {
        let s = &index.spectra[run[pos]];
        let mobility = if s.mobilities.is_empty() { None } else { q.mobility };
        for (i, &mass) in masses.iter().enumerate() {
            let (sum, weighted, weighted_im) = Ms1Index::peak(s, mass, ppm, mobility);
            traces[j][i] = sum;
            if i == 0 {
                mono_mass[j] = weighted;
                mono_mobility[j] = weighted_im;
            }
        }
    }
    let summed: Vec<f64> = traces.iter().map(|t| t.iter().sum()).collect();
    let smooth = smooth(&summed);

    // the apex: the highest local maximum inside the window
    let mut apex: Option<usize> = None;
    for j in 0..n {
        if times[j] < q.apex_lo || times[j] > q.apex_hi || smooth[j] <= 0.0 {
            continue;
        }
        let left = j == 0 || smooth[j] >= smooth[j - 1];
        let right = j + 1 == n || smooth[j] >= smooth[j + 1];
        if left && right && apex.is_none_or(|a| smooth[j] > smooth[a]) {
            apex = Some(j);
        }
    }
    let a = apex?;
    let top = smooth[a];

    // bounds: to the local minimum, or where the trace falls below EDGE of the apex
    let mut lo = a;
    while lo > 0 && smooth[lo - 1] >= EDGE * top && smooth[lo - 1] <= smooth[lo] * 1.02 {
        lo -= 1;
    }
    let mut hi = a;
    while hi + 1 < n && smooth[hi + 1] >= EDGE * top && smooth[hi + 1] <= smooth[hi] * 1.02 {
        hi += 1;
    }

    let scans = (lo..=hi).filter(|&j| traces[j][0] > 0.0).count();
    if scans < min_scans.max(1) {
        return None;
    }
    // isotopes in order: each present in the peak and following the monoisotopic trace
    let mono: Vec<f64> = (lo..=hi).map(|j| traces[j][0]).collect();
    let mut isotopes = 1;
    for i in 1..ISOTOPES {
        let trace: Vec<f64> = (lo..=hi).map(|j| traces[j][i]).collect();
        let present = trace.iter().filter(|&&x| x > 0.0).count();
        let follows = present >= scans.min(2).max(1)
            && (mono.len() < 3 || pearson(&mono, &trace).is_some_and(|r| r >= MIN_ISOTOPE_CORRELATION));
        if !follows {
            break;
        }
        isotopes += 1;
    }
    if isotopes < min_isotopes.clamp(1, ISOTOPES) {
        return None;
    }

    // the raw summed trace at the apex (the highest raw scan next to the smoothed apex)
    let apex_raw = (a.saturating_sub(1)..=(a + 1).min(n - 1)).map(|j| summed[j]).fold(0.0f64, f64::max);
    let mut area = 0.0;
    for j in lo..hi {
        area += (summed[j] + summed[j + 1]) / 2.0 * (times[j + 1] - times[j]) as f64;
    }
    if area <= 0.0 {
        // a one-scan peak: its height over a typical scan spacing
        let spacing = if n > 1 { (times[n - 1] - times[0]) as f64 / (n - 1) as f64 } else { 0.01 };
        area = apex_raw * spacing;
    }
    let scans_above_half = (lo..=hi).filter(|&j| smooth[j] >= top / 2.0).count();
    let (half_lo, half_hi) = half_height(&smooth, &times, a, lo, hi);

    // the isotope envelope over the peak
    let mut observed = [0.0f64; ISOTOPES];
    for j in lo..=hi {
        for i in 0..ISOTOPES {
            observed[i] += traces[j][i];
        }
    }
    let (spectral_angle, kl) = envelope_agreement(&observed, &q.envelope);

    // mass error and mobility of the monoisotopic peak around the apex
    let around = a.saturating_sub(1)..=(a + 1).min(n - 1);
    let (mut weighted, mut weight, mut weighted_im) = (0.0, 0.0, 0.0);
    for j in around {
        weighted += mono_mass[j];
        weighted_im += mono_mobility[j];
        weight += traces[j][0];
    }
    let ppm_error = if weight > 0.0 {
        let observed_mass = weighted / weight;
        ((observed_mass - masses[0] as f64) / masses[0] as f64 * 1e6) as f32
    } else {
        0.0
    };
    let mobility = if weight > 0.0 && q.mobility.is_some() { (weighted_im / weight) as f32 } else { 0.0 };

    Some(Detected {
        apex: apex_raw,
        area,
        apex_rt: times[a],
        start_rt: times[lo],
        end_rt: times[hi],
        half_start_rt: half_lo,
        half_end_rt: half_hi,
        scans,
        scans_above_half,
        isotopes,
        spectral_angle,
        kl,
        ppm: ppm_error,
        mobility,
    })
}

/// A Gaussian smoothing over five scans (sigma of one scan)
fn smooth(x: &[f64]) -> Vec<f64> {
    const K: [f64; 5] = [0.054_488_7, 0.244_201_3, 0.402_620_0, 0.244_201_3, 0.054_488_7];
    let n = x.len() as isize;
    (0..n)
        .map(|j| {
            let (mut sum, mut weight) = (0.0, 0.0);
            for (k, w) in K.iter().enumerate() {
                let i = j + k as isize - 2;
                if i >= 0 && i < n {
                    sum += w * x[i as usize];
                    weight += w;
                }
            }
            sum / weight
        })
        .collect()
}

/// Where the smoothed trace crosses half the apex height, interpolated
/// between scans, within the peak's bounds
fn half_height(smooth: &[f64], times: &[f32], apex: usize, lo: usize, hi: usize) -> (f32, f32) {
    let half = smooth[apex] / 2.0;
    let mut i = apex;
    while i > lo && smooth[i - 1] >= half {
        i -= 1;
    }
    let left = if i > lo && smooth[i] > smooth[i - 1] {
        let f = ((half - smooth[i - 1]) / (smooth[i] - smooth[i - 1])) as f32;
        times[i - 1] + f * (times[i] - times[i - 1])
    } else {
        times[i]
    };
    let mut j = apex;
    while j < hi && smooth[j + 1] >= half {
        j += 1;
    }
    let right = if j < hi && smooth[j] > smooth[j + 1] {
        let f = ((smooth[j] - half) / (smooth[j] - smooth[j + 1])) as f32;
        times[j] + f * (times[j + 1] - times[j])
    } else {
        times[j]
    };
    (left, right)
}

/// Normalized spectral angle and Kullback-Leibler divergence of an observed
/// isotope envelope from the theoretical one
pub fn envelope_agreement(observed: &[f64; ISOTOPES], theoretical: &[f32; ISOTOPES]) -> (f64, f64) {
    let total: f64 = observed.iter().sum();
    let expected: f64 = theoretical.iter().map(|&x| x as f64).sum();
    if total <= 0.0 || expected <= 0.0 {
        return (0.0, f64::INFINITY);
    }
    let dot: f64 = observed.iter().zip(theoretical).map(|(o, &t)| o * t as f64).sum();
    let norm_o = observed.iter().map(|o| o * o).sum::<f64>().sqrt();
    let norm_t = theoretical.iter().map(|&t| (t as f64).powi(2)).sum::<f64>().sqrt();
    let cos = (dot / (norm_o * norm_t)).clamp(-1.0, 1.0);
    let angle = 1.0 - 2.0 * cos.acos() / std::f64::consts::PI;
    let kl = observed
        .iter()
        .zip(theoretical)
        .map(|(&o, &t)| {
            let p = o / total;
            let q = (t as f64 / expected).max(1e-6);
            if p > 0.0 {
                p * (p / q).ln()
            } else {
                0.0
            }
        })
        .sum::<f64>()
        .max(0.0);
    (angle, kl)
}

/// Pearson correlation, `None` when either side is constant
pub fn pearson(x: &[f64], y: &[f64]) -> Option<f64> {
    let n = x.len().min(y.len());
    if n < 2 {
        return None;
    }
    let mx = x[..n].iter().sum::<f64>() / n as f64;
    let my = y[..n].iter().sum::<f64>() / n as f64;
    let (mut sxy, mut sxx, mut syy) = (0.0, 0.0, 0.0);
    for i in 0..n {
        let (dx, dy) = (x[i] - mx, y[i] - my);
        sxy += dx * dy;
        sxx += dx * dx;
        syy += dy * dy;
    }
    if sxx <= 0.0 || syy <= 0.0 {
        None
    } else {
        Some(sxy / (sxx * syy).sqrt())
    }
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;
    use crate::mass::PROTON;

    /// An MS1 spectrum of run `file` at `rt` holding `peaks` as (m/z, intensity)
    pub fn ms1(file: usize, rt: f32, peaks: &[(f32, f32)]) -> ProcessedSpectrum {
        let mut peaks = peaks.to_vec();
        peaks.sort_by(|a, b| a.0.total_cmp(&b.0));
        ProcessedSpectrum {
            level: 1,
            id: format!("scan={rt}"),
            file_id: file,
            scan_start_time: rt,
            ion_injection_time: 0.0,
            precursors: Vec::new(),
            masses: peaks.iter().map(|p| p.0 - PROTON).collect(),
            intensities: peaks.iter().map(|p| p.1).collect(),
            charges: vec![1; peaks.len()],
            mobilities: Vec::new(),
            total_ion_current: peaks.iter().map(|p| p.1).sum(),
            markers: 0,
        }
    }

    /// A run with one ion (neutral `mass`, `charge`) eluting as a Gaussian at
    /// `apex` (sigma 0.05 min, height `height`, isotopes `envelope`), one MS1
    /// scan every 0.02 min from 0 to 10 min, plus a noise peak per scan
    pub fn run(file: usize, mass: f32, charge: u8, apex: f32, height: f32, envelope: [f32; ISOTOPES]) -> Vec<ProcessedSpectrum> {
        (0..500)
            .map(|k| {
                let rt = k as f32 * 0.02;
                let g = (-(rt - apex).powi(2) / (2.0 * 0.05f32.powi(2))).exp();
                let mut peaks = vec![(250.0 + k as f32 * 0.001, 1000.0)];
                if g > 1e-3 {
                    for (i, &e) in envelope.iter().enumerate() {
                        let mz = (mass + i as f32 * NEUTRON) / charge as f32 + PROTON;
                        peaks.push((mz, height * g * e));
                    }
                }
                ms1(file, rt, &peaks)
            })
            .collect()
    }

    const ENVELOPE: [f32; ISOTOPES] = [1.0, 0.6, 0.25];

    fn query(mass: f32, charge: u8, lo: f32, hi: f32) -> Query {
        Query { file: 0, mass, charge, envelope: ENVELOPE, apex_lo: lo, apex_hi: hi, margin: 1.0, mobility: None }
    }

    #[test]
    fn a_gaussian_peak_is_found_with_its_area_and_isotopes() {
        let spectra = run(0, 1500.0, 2, 4.0, 1e6, ENVELOPE);
        let index = Ms1Index::new(&spectra, 1);
        let d = detect(&index, &query(1500.0, 2, 3.6, 4.4), 10.0, 3, 2).expect("the peak");
        assert!((d.apex_rt - 4.0).abs() < 0.021, "{d:?}");
        // the summed isotopes at the apex: 1e6 * (1 + 0.6 + 0.25)
        assert!((d.apex / 1.85e6 - 1.0).abs() < 0.01, "{d:?}");
        // a Gaussian's area: height * sigma * sqrt(2 pi)
        let expected = 1.85e6 * 0.05 * (2.0 * std::f64::consts::PI).sqrt();
        assert!((d.area / expected - 1.0).abs() < 0.05, "{} vs {expected}", d.area);
        assert_eq!(d.isotopes, 3);
        assert!(d.scans >= 10 && d.scans_above_half >= 5, "{d:?}");
        assert!(d.spectral_angle > 0.99 && d.kl < 1e-3, "{d:?}");
        assert!(d.ppm.abs() < 1.0, "{d:?}");
        // FWHM of a Gaussian: 2.355 sigma
        let fwhm = d.half_end_rt - d.half_start_rt;
        assert!((fwhm - 0.1178).abs() < 0.02, "{fwhm}");
    }

    #[test]
    fn no_peak_outside_the_window_or_at_another_mass() {
        let spectra = run(0, 1500.0, 2, 4.0, 1e6, ENVELOPE);
        let index = Ms1Index::new(&spectra, 1);
        assert!(detect(&index, &query(1500.0, 2, 6.0, 7.0), 10.0, 3, 2).is_none());
        assert!(detect(&index, &query(1510.0, 2, 3.6, 4.4), 10.0, 3, 2).is_none());
        // the right mass at the wrong charge is another m/z
        assert!(detect(&index, &query(1500.0, 3, 3.6, 4.4), 10.0, 3, 2).is_none());
    }

    #[test]
    fn min_scans_and_min_isotopes_are_required() {
        // only the monoisotopic peak
        let spectra = run(0, 1500.0, 2, 4.0, 1e6, [1.0, 0.0, 0.0]);
        let index = Ms1Index::new(&spectra, 1);
        assert!(detect(&index, &query(1500.0, 2, 3.6, 4.4), 10.0, 3, 2).is_none());
        let d = detect(&index, &query(1500.0, 2, 3.6, 4.4), 10.0, 3, 1).expect("one isotope is enough");
        assert_eq!(d.isotopes, 1);
        // a peak in too few scans
        assert!(detect(&index, &query(1500.0, 2, 3.6, 4.4), 10.0, 100, 1).is_none());
    }

    #[test]
    fn a_wrong_envelope_scores_lower() {
        let spectra = run(0, 1500.0, 2, 4.0, 1e6, [0.3, 1.0, 0.9]);
        let index = Ms1Index::new(&spectra, 1);
        let d = detect(&index, &query(1500.0, 2, 3.6, 4.4), 10.0, 3, 2).unwrap();
        assert!(d.spectral_angle < 0.8 && d.kl > 0.1, "{d:?}");
    }

    #[test]
    fn ion_mobility_limits_the_trace() {
        let mut spectra = run(0, 1500.0, 2, 4.0, 1e6, ENVELOPE);
        for s in &mut spectra {
            // every peak at 1/K0 1.0
            s.mobilities = vec![1.0; s.masses.len()];
        }
        let index = Ms1Index::new(&spectra, 1);
        let mut q = query(1500.0, 2, 3.6, 4.4);
        q.mobility = Some((0.95, 1.05));
        let d = detect(&index, &q, 10.0, 3, 2).expect("inside the mobility window");
        assert!((d.mobility - 1.0).abs() < 1e-4);
        q.mobility = Some((1.1, 1.2));
        assert!(detect(&index, &q, 10.0, 3, 2).is_none());
    }

    #[test]
    fn envelope_and_correlation_helpers() {
        let (angle, kl) = envelope_agreement(&[2.0, 1.2, 0.5], &ENVELOPE);
        assert!(angle > 0.99 && kl < 1e-3);
        assert_eq!(envelope_agreement(&[0.0; 3], &ENVELOPE).0, 0.0);
        assert!((pearson(&[1.0, 2.0, 3.0], &[2.0, 4.0, 6.0]).unwrap() - 1.0).abs() < 1e-12);
        assert!(pearson(&[1.0, 1.0, 1.0], &[2.0, 4.0, 6.0]).is_none());
    }
}
