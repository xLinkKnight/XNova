//! MS1 traces and peak detection for [`super`]: the trace of an ion's first
//! isotopes around a time in one run, and the peak in it (IonQuant's feature
//! detection: min scans, min isotopes, apex or area).
//!
//! Traces come from a run's MS1 spectra in memory ([`Ms1Index`]) or, for a
//! timsTOF run, straight from its raw ion events ([`RawRun`]: every event,
//! within the ion's own peak along 1/K0, as IonQuant reads timsTOF data).
//! [`Ms1Source`] holds both and finds many peaks at once, run by run.
//!
//! A FAIMS run's MS1 scans are traced one compensation voltage at a time, as
//! IonQuant does (Yu et al. 2021): an ion's trace reads the scans of its own
//! voltage ([`Query::faims_cv`]), not those of the voltages in between, which
//! hold other ions. An identification's voltage is its MS2 scan's
//! ([`ScanVoltages`]).

use crate::lfq::LfqSettings;
use crate::spectrum::{ProcessedSpectrum, RawSpectrum};
use rayon::prelude::*;
use std::collections::{BTreeMap, HashMap};
use std::ops::Range;

/// Isotopes traced for every ion: the monoisotopic peak and the next two
pub const ISOTOPES: usize = 3;
/// Mass of a neutron, as `crate::mass::NEUTRON`
const NEUTRON: f32 = crate::mass::NEUTRON;
/// The peak ends where the smoothed trace falls below this share of its apex
const EDGE: f64 = 0.05;
/// An isotope counts when its trace follows the monoisotopic one this well
const MIN_ISOTOPE_CORRELATION: f64 = 0.5;

/// A FAIMS compensation voltage as a key, to 0.01 V (`None`: no FAIMS)
pub fn voltage_key(cv: Option<f32>) -> Option<i32> {
    cv.map(|v| (v * 100.0).round() as i32)
}

/// Whether two FAIMS compensation voltages are the same setting
pub fn same_voltage(a: Option<f32>, b: Option<f32>) -> bool {
    voltage_key(a) == voltage_key(b)
}

/// Each MS2 scan's own FAIMS compensation voltage, by file and scan id (only
/// the scans that have one), recorded as the files are read: an
/// identification's voltage is its MS2 scan's. The run's MS1 scan before an
/// MS2 scan can be another voltage's: an Orbitrap Fusion Lumos FAIMS method
/// acquires the next voltage's MS1 scan before the MS2 scans of the voltage
/// before it (PRIDE PXD019926: none of 7,913 MS2 scans had the voltage of the
/// MS1 scan before them, all their master scan's).
#[derive(Default, Debug)]
pub struct ScanVoltages(HashMap<usize, HashMap<String, f32>>);

impl ScanVoltages {
    /// Record the voltages of the MSn scans (MS2 and up) of `spectra`
    pub fn record(&mut self, spectra: &[RawSpectrum]) {
        for s in spectra.iter().filter(|s| s.ms_level >= 2) {
            if let Some(cv) = s.faims_cv {
                self.0.entry(s.file_id).or_default().insert(s.id.clone(), cv);
            }
        }
    }

    /// The voltage of scan `scan` of file `file`, if it has one
    pub fn get(&self, file: usize, scan: &str) -> Option<f32> {
        self.0.get(&file)?.get(scan).copied()
    }

    pub fn is_empty(&self) -> bool {
        self.0.is_empty()
    }
}

/// One run's MS1 scans at one FAIMS compensation voltage (all of them
/// without FAIMS), in time order
struct Series {
    cv: Option<f32>,
    /// Indices into the spectra
    scans: Vec<usize>,
    times: Vec<f32>,
}

impl Series {
    /// The scans between `lo` and `hi` minutes, as positions in the series
    fn window(&self, lo: f32, hi: f32) -> Range<usize> {
        self.times.partition_point(|&t| t < lo)..self.times.partition_point(|&t| t <= hi)
    }
}

/// Every run's MS1 spectra in time order, one series per FAIMS compensation
/// voltage (a single one without FAIMS)
pub struct Ms1Index<'a> {
    spectra: &'a [ProcessedSpectrum],
    runs: Vec<Vec<Series>>,
}

impl<'a> Ms1Index<'a> {
    pub fn new(spectra: &'a [ProcessedSpectrum], n_files: usize) -> Self {
        let mut all = vec![Vec::new(); n_files];
        for (i, s) in spectra.iter().enumerate() {
            if s.level == 1 {
                if let Some(run) = all.get_mut(s.file_id) {
                    run.push(i);
                }
            }
        }
        let runs = all
            .into_iter()
            .map(|mut run| {
                run.sort_by(|&a, &b| spectra[a].scan_start_time.total_cmp(&spectra[b].scan_start_time));
                let mut series: Vec<Series> = Vec::new();
                for i in run {
                    let cv = spectra[i].faims_cv;
                    let k = match series.iter().position(|s| same_voltage(s.cv, cv)) {
                        Some(k) => k,
                        None => {
                            series.push(Series { cv, scans: Vec::new(), times: Vec::new() });
                            series.len() - 1
                        }
                    };
                    series[k].scans.push(i);
                    series[k].times.push(spectra[i].scan_start_time);
                }
                series
            })
            .collect();
        Self { spectra, runs }
    }

    pub fn has_run(&self, file: usize) -> bool {
        self.runs.get(file).is_some_and(|r| r.iter().any(|s| !s.scans.is_empty()))
    }

    /// Whether the run's MS1 peaks carry ion mobility
    pub fn has_mobility(&self, file: usize) -> bool {
        self.runs
            .get(file)
            .and_then(|r| r.first())
            .and_then(|s| s.scans.first())
            .is_some_and(|&i| !self.spectra[i].mobilities.is_empty())
    }

    /// The run's FAIMS compensation voltages (none without FAIMS)
    pub fn voltages(&self, file: usize) -> Vec<f32> {
        self.runs.get(file).map_or_else(Vec::new, |r| r.iter().filter_map(|s| s.cv).collect())
    }

    /// Whether the run has MS1 scans at FAIMS compensation voltage `cv`
    pub fn has_voltage(&self, file: usize, cv: f32) -> bool {
        self.series(file, Some(cv)).is_some()
    }

    /// The FAIMS compensation voltage of an MS2 scan of `file` at `rt` from
    /// the timing alone: that of the run's last MS1 scan at or before it
    /// (its parent on an Orbitrap Exploris, which acquires each voltage's MS1
    /// scan and then the MS2 scans it selects; not on a Fusion Lumos, see
    /// [`ScanVoltages`]), else of the run's first MS1 scan; `None` without
    /// FAIMS
    pub fn faims_cv(&self, file: usize, rt: f32) -> Option<f32> {
        let series = self.runs.get(file)?;
        if series.iter().all(|s| s.cv.is_none()) {
            return None;
        }
        let latest = |set: &mut dyn Iterator<Item = (f32, Option<f32>)>| set.max_by(|a, b| a.0.total_cmp(&b.0));
        let before = latest(&mut series.iter().filter_map(|s| {
            let k = s.times.partition_point(|&t| t <= rt);
            (k > 0).then(|| (s.times[k - 1], s.cv))
        }));
        match before {
            Some((_, cv)) => cv,
            None => series.iter().filter_map(|s| s.times.first().map(|&t| (t, s.cv))).min_by(|a, b| a.0.total_cmp(&b.0))?.1,
        }
    }

    /// The run's MS1 scans at this voltage (`None` if it has none there)
    fn series(&self, file: usize, cv: Option<f32>) -> Option<&Series> {
        self.runs.get(file)?.iter().find(|s| same_voltage(s.cv, cv))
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
    /// A time the peak must hold (an MS2 identification's): the peak around
    /// it is taken, not the highest in the window
    pub anchor: Option<f32>,
    /// FAIMS compensation voltage whose MS1 scans are read (`None` without
    /// FAIMS); a run without scans at it has no trace
    pub faims_cv: Option<f32>,
}

impl Query {
    /// Where isotope `i` sits in a spectrum's masses (m/z - proton)
    pub fn mass_of(&self, isotope: usize) -> f32 {
        (self.mass + isotope as f32 * NEUTRON) / self.charge as f32
    }

    /// Where the ion is expected: the anchor, else the middle of the apex window
    pub fn centre(&self) -> f32 {
        self.anchor.unwrap_or((self.apex_lo + self.apex_hi) / 2.0)
    }

    /// The times read: the apex window and its margins
    pub fn span(&self) -> (f32, f32) {
        (self.apex_lo - self.margin, self.apex_hi + self.margin)
    }
}

/// An ion's isotope traces over the MS1 scans of a [`Query::span`]
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Traces {
    /// Scan times (minutes), increasing
    pub times: Vec<f32>,
    /// Per scan: each isotope's summed intensity
    pub isotopes: Vec<[f64; ISOTOPES]>,
    /// Per scan: the monoisotopic peak's mass (m/z - proton) and 1/K0, each
    /// summed times intensity (over `isotopes[j][0]`: their means)
    pub mono_mass: Vec<f64>,
    pub mono_mobility: Vec<f64>,
}

impl Traces {
    /// Empty traces over these scan times
    pub fn new(times: Vec<f32>) -> Self {
        let n = times.len();
        Traces { times, isotopes: vec![[0.0; ISOTOPES]; n], mono_mass: vec![0.0; n], mono_mobility: vec![0.0; n] }
    }
}

/// A run read from its raw data rather than from MS1 spectra in memory (a
/// timsTOF run's frames: every ion event, within each ion's own peak along
/// 1/K0)
pub trait RawRun: Send + Sync {
    /// The traces of these queries, all of this run, in order (`None`: no
    /// scans in a query's span)
    fn traces(&self, queries: &[Query], ppm: f32) -> Vec<Option<Traces>>;
}

/// Every run's MS1 traces: from its spectra in memory, or from its raw data
pub struct Ms1Source<'a> {
    index: Ms1Index<'a>,
    raw: Vec<Option<Box<dyn RawRun + 'a>>>,
    /// The MS2 scans' own FAIMS voltages ([`Self::with_scan_voltages`])
    scans: Option<&'a ScanVoltages>,
}

impl<'a> Ms1Source<'a> {
    /// Every run from its MS1 spectra
    pub fn new(spectra: &'a [ProcessedSpectrum], n_files: usize) -> Self {
        Ms1Source { index: Ms1Index::new(spectra, n_files), raw: (0..n_files).map(|_| None).collect(), scans: None }
    }

    /// Give identifications their MS2 scan's own FAIMS voltage
    /// ([`Self::faims_cv`])
    pub fn with_scan_voltages(mut self, scans: &'a ScanVoltages) -> Self {
        self.scans = Some(scans);
        self
    }

    /// Read run `file` from its raw data instead
    pub fn with_raw(mut self, file: usize, run: Box<dyn RawRun + 'a>) -> Self {
        if let Some(slot) = self.raw.get_mut(file) {
            *slot = Some(run);
        }
        self
    }

    pub fn is_raw(&self, file: usize) -> bool {
        self.raw.get(file).is_some_and(|r| r.is_some())
    }

    pub fn has_run(&self, file: usize) -> bool {
        self.is_raw(file) || self.index.has_run(file)
    }

    /// Whether the run's MS1 data carry ion mobility (a raw run is a timsTOF run)
    pub fn has_mobility(&self, file: usize) -> bool {
        self.is_raw(file) || self.index.has_mobility(file)
    }

    /// The FAIMS compensation voltage of MS2 scan `scan` of `file` at `rt`:
    /// the scan's own ([`Self::with_scan_voltages`]) when the run has MS1
    /// scans at it, else the one its timing gives ([`Ms1Index::faims_cv`]);
    /// `None` for a run without FAIMS and for a raw (timsTOF) run
    pub fn faims_cv(&self, file: usize, scan: &str, rt: f32) -> Option<f32> {
        if self.is_raw(file) {
            return None;
        }
        let by_time = self.index.faims_cv(file, rt)?;
        let own = self.scans.and_then(|v| v.get(file, scan)).filter(|&cv| self.index.has_voltage(file, cv));
        Some(own.unwrap_or(by_time))
    }

    /// The run's FAIMS compensation voltages (none without FAIMS)
    pub fn voltages(&self, file: usize) -> Vec<f32> {
        if self.is_raw(file) {
            Vec::new()
        } else {
            self.index.voltages(file)
        }
    }

    /// The peak of every query ([`detect_in`]), run by run: a raw run's
    /// traces are read in one pass over its data and dropped once its peaks
    /// are found. The m/z tolerance is `ppm_tolerance`, or for raw runs
    /// `timstof_ppm_tolerance`
    pub fn detect(&self, queries: &[Query], settings: &LfqSettings) -> Vec<Option<Detected>> {
        let mut out = vec![None; queries.len()];
        let mut by_file: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
        for (i, q) in queries.iter().enumerate() {
            by_file.entry(q.file).or_default().push(i);
        }
        for (file, members) in by_file {
            let found: Vec<Option<Detected>> = match self.raw.get(file).and_then(|r| r.as_deref()) {
                Some(run) => {
                    let qs: Vec<Query> = members.iter().map(|&i| queries[i]).collect();
                    let traces = run.traces(&qs, settings.timstof_ppm_tolerance);
                    traces
                        .par_iter()
                        .zip(qs.par_iter())
                        .map(|(t, q)| t.as_ref().and_then(|t| detect_in(t, q, settings.min_scans, settings.min_isotopes)))
                        .collect()
                }
                None => members
                    .par_iter()
                    .map(|&i| detect(&self.index, &queries[i], settings.ppm_tolerance, settings.min_scans, settings.min_isotopes))
                    .collect(),
            };
            for (k, &i) in members.iter().enumerate() {
                out[i] = found[k];
            }
        }
        out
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

/// An ion's traces from a run's MS1 spectra in memory, at its FAIMS voltage
/// (`None`: no scans in the query's span, or none at its voltage)
pub fn trace(index: &Ms1Index, q: &Query, ppm: f32) -> Option<Traces> {
    let series = index.series(q.file, q.faims_cv)?;
    let (from, to) = q.span();
    let window = series.window(from, to);
    if window.is_empty() {
        return None;
    }
    let mut t = Traces::new(series.times[window.clone()].to_vec());
    let masses: [f32; ISOTOPES] = std::array::from_fn(|i| q.mass_of(i));
    for (j, pos) in window.enumerate() {
        let s = &index.spectra[series.scans[pos]];
        let mobility = if s.mobilities.is_empty() { None } else { q.mobility };
        for (i, &mass) in masses.iter().enumerate() {
            let (sum, weighted, weighted_im) = Ms1Index::peak(s, mass, ppm, mobility);
            t.isotopes[j][i] = sum;
            if i == 0 {
                t.mono_mass[j] = weighted;
                t.mono_mobility[j] = weighted_im;
            }
        }
    }
    Some(t)
}

/// Find the ion's peak in its run's MS1 spectra: [`trace`], then [`detect_in`]
pub fn detect(index: &Ms1Index, q: &Query, ppm: f32, min_scans: usize, min_isotopes: usize) -> Option<Detected> {
    trace(index, q, ppm).and_then(|t| detect_in(&t, q, min_scans, min_isotopes))
}

/// How far the smoothed trace reaches either side of a local maximum: to
/// the local minimum, or where it falls below [`EDGE`] of the maximum
fn extent(smooth: &[f64], m: usize) -> (usize, usize) {
    let top = smooth[m];
    let mut lo = m;
    while lo > 0 && smooth[lo - 1] >= EDGE * top && smooth[lo - 1] <= smooth[lo] * 1.02 {
        lo -= 1;
    }
    let mut hi = m;
    while hi + 1 < smooth.len() && smooth[hi + 1] >= EDGE * top && smooth[hi + 1] <= smooth[hi] * 1.02 {
        hi += 1;
    }
    (lo, hi)
}

/// The ion's peak in its traces: smooth the summed isotopes; take, with an
/// anchor, the highest peak that holds it (its extent widened by a tenth of
/// the window either side: an MS2 scan is often on a peak's tail, past where
/// it falls below 5% of its top; on PRIDE PXD014777 many were), else the
/// peak whose height, discounted by its distance from the anchor (a Gaussian
/// of a fifth of the window), is the highest; without an anchor the highest
/// apex inside the window. Extend it to the local minima (or 5% of the apex)
/// on either side, and keep it if at least `min_scans` scans carry the
/// monoisotopic peak and `min_isotopes` isotopes follow it (each isotope's
/// smoothed trace correlating with the monoisotopic one: sparse timsTOF
/// traces need the smoothing)
pub fn detect_in(t: &Traces, q: &Query, min_scans: usize, min_isotopes: usize) -> Option<Detected> {
    let n = t.times.len();
    if n == 0 {
        return None;
    }
    let times = &t.times;
    let traces = &t.isotopes;
    let summed: Vec<f64> = traces.iter().map(|t| t.iter().sum()).collect();
    let smooth = smooth(&summed);

    // the local maxima inside the window
    let maxima: Vec<usize> = (0..n)
        .filter(|&j| times[j] >= q.apex_lo && times[j] <= q.apex_hi && smooth[j] > 0.0)
        .filter(|&j| (j == 0 || smooth[j] >= smooth[j - 1]) && (j + 1 == n || smooth[j] >= smooth[j + 1]))
        .collect();
    let highest = |set: &mut dyn Iterator<Item = usize>| set.max_by(|&x, &y| smooth[x].total_cmp(&smooth[y]).then(y.cmp(&x)));
    let a = match q.anchor {
        Some(anchor) => {
            let window = (q.apex_hi - q.apex_lo).max(1e-3);
            // how far each maximum's peak lies from the anchor (0: it holds it)
            let distance = |m: usize| {
                let (lo, hi) = extent(&smooth, m);
                (times[lo] - anchor).max(anchor - times[hi]).max(0.0)
            };
            let holding = highest(&mut maxima.iter().copied().filter(|&m| distance(m) <= window / 10.0));
            holding.or_else(|| {
                let sigma = window / 5.0;
                let score = |m: usize| smooth[m] * (-(distance(m) / sigma).powi(2) as f64 / 2.0).exp();
                maxima.iter().copied().max_by(|&x, &y| score(x).total_cmp(&score(y)).then(y.cmp(&x)))
            })
        }
        None => highest(&mut maxima.iter().copied()),
    }?;
    let top = smooth[a];
    let (lo, hi) = extent(&smooth, a);

    let scans = (lo..=hi).filter(|&j| traces[j][0] > 0.0).count();
    if scans < min_scans.max(1) {
        return None;
    }
    // isotopes in order: each present in the peak and following the monoisotopic trace
    let smoothed = |i: usize| -> Vec<f64> {
        let all: Vec<f64> = traces.iter().map(|t| t[i]).collect();
        self::smooth(&all)[lo..=hi].to_vec()
    };
    let mono = smoothed(0);
    let mut isotopes = 1;
    for i in 1..ISOTOPES {
        let present = (lo..=hi).filter(|&j| traces[j][i] > 0.0).count();
        let follows = present >= scans.min(2).max(1)
            && (mono.len() < 3 || pearson(&mono, &smoothed(i)).is_some_and(|r| r >= MIN_ISOTOPE_CORRELATION));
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
        weighted += t.mono_mass[j];
        weighted_im += t.mono_mobility[j];
        weight += traces[j][0];
    }
    let mono_mass = q.mass_of(0) as f64;
    let ppm_error = if weight > 0.0 {
        let observed_mass = weighted / weight;
        ((observed_mass - mono_mass) / mono_mass * 1e6) as f32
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
            faims_cv: None,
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
        Query { file: 0, mass, charge, envelope: ENVELOPE, apex_lo: lo, apex_hi: hi, margin: 1.0, mobility: None, anchor: None, faims_cv: None }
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
    fn the_peak_around_the_identification_is_taken() {
        // the ion elutes at 4.0 and, three times higher, at 4.3 (another
        // species at the same m/z); identified at 4.02
        let mut spectra = run(0, 1500.0, 2, 4.0, 1e6, ENVELOPE);
        let other = run(0, 1500.0, 2, 4.3, 3e6, ENVELOPE);
        for (s, o) in spectra.iter_mut().zip(&other) {
            let mut peaks: Vec<(f32, f32)> = s.masses.iter().zip(&s.intensities).map(|(&m, &i)| (m + PROTON, i)).collect();
            peaks.extend(o.masses.iter().zip(&o.intensities).map(|(&m, &i)| (m + PROTON, i)).filter(|p| p.0 > 500.0));
            *s = ms1(0, s.scan_start_time, &peaks);
        }
        let index = Ms1Index::new(&spectra, 1);
        let mut q = query(1500.0, 2, 3.62, 4.42);
        let highest = detect(&index, &q, 10.0, 3, 2).unwrap();
        assert!((highest.apex_rt - 4.3).abs() < 0.03, "{highest:?}");
        q.anchor = Some(4.02);
        let around = detect(&index, &q, 10.0, 3, 2).unwrap();
        assert!((around.apex_rt - 4.0).abs() < 0.03, "{around:?}");
        assert!(around.apex < highest.apex / 2.0);
    }

    /// A raw run whose every query sees one Gaussian peak at 5.0 min
    struct FakeRaw;

    impl RawRun for FakeRaw {
        fn traces(&self, queries: &[Query], _ppm: f32) -> Vec<Option<Traces>> {
            queries
                .iter()
                .map(|q| {
                    let times: Vec<f32> = (0..200).map(|k| q.span().0 + k as f32 * 0.02).filter(|&t| t <= q.span().1).collect();
                    let mut t = Traces::new(times);
                    for j in 0..t.times.len() {
                        let g = (-(t.times[j] - 5.0).powi(2) / (2.0 * 0.05f32.powi(2))).exp() as f64;
                        t.isotopes[j] = [1e5 * g, 6e4 * g, 2.5e4 * g];
                        t.mono_mass[j] = q.mass_of(0) as f64 * t.isotopes[j][0];
                        t.mono_mobility[j] = 0.9 * t.isotopes[j][0];
                    }
                    Some(t)
                })
                .collect()
        }
    }

    /// The ion eluting at 4.0 (sigma 0.05: below 5% of its top past 4.12)
    /// and a small noise bump of the same ion's m/z at `bump`
    fn with_bump(bump: f32) -> Vec<ProcessedSpectrum> {
        let mut spectra = run(0, 1500.0, 2, 4.0, 1e6, ENVELOPE);
        let other = run(0, 1500.0, 2, bump, 2e4, ENVELOPE);
        for (s, o) in spectra.iter_mut().zip(&other) {
            let mut peaks: Vec<(f32, f32)> = s.masses.iter().zip(&s.intensities).map(|(&m, &i)| (m + PROTON, i)).collect();
            peaks.extend(o.masses.iter().zip(&o.intensities).map(|(&m, &i)| (m + PROTON, i)).filter(|p| p.0 > 500.0));
            *s = ms1(0, s.scan_start_time, &peaks);
        }
        spectra
    }

    #[test]
    fn an_identification_on_a_peaks_tail_takes_that_peak() {
        // its MS2 scan at 4.17, on the tail (within a tenth of the window of
        // the peak's end), with a bump at 4.3 holding the scan too
        let spectra = with_bump(4.3);
        let index = Ms1Index::new(&spectra, 1);
        let mut q = query(1500.0, 2, 3.77, 4.57);
        q.anchor = Some(4.17);
        let d = detect(&index, &q, 10.0, 3, 2).unwrap();
        assert!((d.apex_rt - 4.0).abs() < 0.03, "{d:?}");
        // a scan between the two peaks, held by neither: the tall one, though
        // the bump is nearer
        let spectra = with_bump(4.45);
        let index = Ms1Index::new(&spectra, 1);
        q.anchor = Some(4.22);
        let d = detect(&index, &q, 10.0, 3, 2).unwrap();
        assert!((d.apex_rt - 4.0).abs() < 0.03, "{d:?}");
    }

    #[test]
    fn a_source_reads_raw_runs_and_spectra_apart() {
        let spectra = run(0, 1500.0, 2, 4.0, 1e6, ENVELOPE);
        let source = Ms1Source::new(&spectra, 2).with_raw(1, Box::new(FakeRaw));
        assert!(source.has_run(0) && source.has_run(1) && !source.has_run(2));
        assert!(!source.is_raw(0) && source.is_raw(1));
        assert!(!source.has_mobility(0) && source.has_mobility(1));
        let mut queries = vec![query(1500.0, 2, 3.6, 4.4), query(1500.0, 2, 4.7, 5.3), query(1500.0, 2, 3.6, 4.4)];
        queries[1].file = 1;
        queries[1].mobility = Some((0.85, 0.95));
        queries[2].file = 1;
        let settings = LfqSettings { ppm_tolerance: 10.0, ..Default::default() };
        let found = source.detect(&queries, &settings);
        assert!((found[0].unwrap().apex_rt - 4.0).abs() < 0.021);
        let raw = found[1].unwrap();
        assert!((raw.apex_rt - 5.0).abs() < 0.021 && (raw.mobility - 0.9).abs() < 1e-4, "{raw:?}");
        // the raw run's peak lies outside the third query's window
        assert!(found[2].is_none());
    }

    /// A FAIMS run: MS1 scans every 0.01 min cycling through -40, -60 and
    /// -80 V; the ion passes at -40 V (apex 4.0 min), another of the same
    /// m/z at -60 V (apex 4.1 min, three times higher), none at -80 V
    fn faims_run() -> Vec<ProcessedSpectrum> {
        let cvs = [-40.0f32, -60.0, -80.0];
        (0..1000)
            .map(|k| {
                let rt = k as f32 * 0.01;
                let mut peaks = vec![(250.0 + k as f32 * 0.001, 1000.0)];
                let (apex, height) = match k % 3 {
                    0 => (4.0f32, 1e6f32),
                    1 => (4.1, 3e6),
                    _ => (0.0, 0.0),
                };
                let g = (-(rt - apex).powi(2) / (2.0 * 0.05f32.powi(2))).exp();
                if height > 0.0 && g > 1e-3 {
                    for (i, &e) in ENVELOPE.iter().enumerate() {
                        peaks.push(((1500.0 + i as f32 * NEUTRON) / 2.0 + PROTON, height * g * e));
                    }
                }
                let mut s = ms1(0, rt, &peaks);
                s.faims_cv = Some(cvs[k % 3]);
                s
            })
            .collect()
    }

    #[test]
    fn faims_runs_are_traced_per_voltage() {
        let spectra = faims_run();
        let index = Ms1Index::new(&spectra, 1);
        assert_eq!(index.voltages(0), vec![-40.0, -60.0, -80.0]);
        // an MS2 scan takes the voltage of the MS1 scan before it
        assert_eq!(index.faims_cv(0, 3.995), Some(-40.0));
        assert_eq!(index.faims_cv(0, 4.005), Some(-60.0));
        assert_eq!(index.faims_cv(0, 4.015), Some(-80.0));
        assert_eq!(index.faims_cv(0, -1.0), Some(-40.0));
        let mut q = query(1500.0, 2, 3.6, 4.4);
        q.anchor = Some(4.0);
        q.faims_cv = Some(-40.0);
        let d = detect(&index, &q, 10.0, 3, 2).expect("the peak at -40 V");
        assert!((d.apex_rt - 4.0).abs() < 0.031, "{d:?}");
        // the -40 V trace alone (scans 0.03 min apart), not the -60 V ion's
        let expected = 1.85e6 * 0.05 * (2.0 * std::f64::consts::PI).sqrt();
        assert!((d.area / expected - 1.0).abs() < 0.05, "{} vs {expected}", d.area);
        q.faims_cv = Some(-60.0);
        q.anchor = Some(4.1);
        let other = detect(&index, &q, 10.0, 3, 2).expect("the peak at -60 V");
        assert!((other.apex_rt - 4.1).abs() < 0.031 && other.apex > 2.0 * d.apex, "{other:?}");
        // none at -80 V, at a voltage the run lacks, or without a voltage
        for cv in [Some(-80.0), Some(-45.0), None] {
            q.faims_cv = cv;
            assert!(detect(&index, &q, 10.0, 3, 2).is_none(), "{cv:?}");
        }
        // a run without FAIMS: one series, no voltage
        let plain = run(0, 1500.0, 2, 4.0, 1e6, ENVELOPE);
        let index = Ms1Index::new(&plain, 1);
        assert!(index.voltages(0).is_empty() && index.faims_cv(0, 4.0).is_none());
        let mut q = query(1500.0, 2, 3.6, 4.4);
        assert!(detect(&index, &q, 10.0, 3, 2).is_some());
        q.faims_cv = Some(-40.0);
        assert!(detect(&index, &q, 10.0, 3, 2).is_none());
    }

    /// A Fusion Lumos FAIMS method acquires the next voltage's MS1 scan
    /// before the MS2 scans of the voltage before it: an MS2 scan at 4.005
    /// min follows the -60 V MS1 scan of 4.00 min but was taken at -40 V
    #[test]
    fn an_identification_takes_its_ms2_scans_voltage() {
        let spectra = faims_run();
        let scan = |id: &str, level: u8, cv: Option<f32>| RawSpectrum {
            ms_level: level,
            id: id.to_string(),
            faims_cv: cv,
            ..Default::default()
        };
        let mut scans = ScanVoltages::default();
        scans.record(&[scan("ms1", 1, Some(-60.0)), scan("none", 2, None)]);
        assert!(scans.is_empty(), "MS1 scans and scans without a voltage are not recorded");
        scans.record(&[scan("a", 2, Some(-40.0)), scan("b", 2, Some(-45.0)), scan("c", 3, Some(-80.0))]);
        assert_eq!((scans.get(0, "a"), scans.get(0, "c"), scans.get(1, "a")), (Some(-40.0), Some(-80.0), None));

        // by its timing alone it would be the -60 V scan's
        let source = Ms1Source::new(&spectra, 1);
        assert_eq!(source.faims_cv(0, "a", 4.005), Some(-60.0));
        let source = Ms1Source::new(&spectra, 1).with_scan_voltages(&scans);
        assert_eq!(source.faims_cv(0, "a", 4.005), Some(-40.0));
        // a voltage the run has no MS1 scans at, or a scan not recorded: the timing's
        assert_eq!(source.faims_cv(0, "b", 4.005), Some(-60.0));
        assert_eq!(source.faims_cv(0, "unknown", 4.005), Some(-60.0));
        // a run without FAIMS has none, whatever its scans recorded
        let plain = run(0, 1500.0, 2, 4.0, 1e6, ENVELOPE);
        let source = Ms1Source::new(&plain, 1).with_scan_voltages(&scans);
        assert_eq!(source.faims_cv(0, "a", 4.005), None);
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
