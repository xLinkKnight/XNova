//! A timsTOF run's MS1 traces for label-free quantification, read straight
//! from its frames ([`sage_core::ms1quant::trace::RawRun`]): every ion event,
//! where the search reads merged MS1 peaks (at most 10,000 per frame, and a
//! 2018 timsTOF Pro frame holds about 290,000 events, three quarters of its
//! merged peaks single events).
//!
//! Each ion (a query: its isotopes' m/z, a time window, a 1/K0 window) is
//! read as IonQuant reads timsTOF data (Yu et al., Mol Cell Proteomics 2020:
//! the 1/K0 tolerance is searched, then the ion's own peak along 1/K0 is
//! traced):
//!
//! 1. **Its peak along 1/K0.** The events within the m/z tolerance of its
//!    first isotopes, in the frames within [`PROFILE_MINUTES`] of where it is
//!    expected (its identification's time, or a transfer's), are summed in
//!    1/K0 bins of [`BIN`] across the query's 1/K0 window and smoothed. From
//!    the bin it is expected at (the window's middle: the precursor's or the
//!    transfer's 1/K0), the profile is climbed to the top of the peak that
//!    holds it, then followed to a tenth of that top or to the valley before
//!    a neighbouring peak, within [`MIN_HALF`] and [`MAX_HALF`] of the top.
//!    A fixed window of the tolerance's width would also sum the other ions
//!    at the same m/z and another mobility: on the HYE benchmark (PRIDE
//!    PXD014777, before its type-1 frames were decoded right) a +-0.05 1/K0
//!    window squeezed E. coli's 1:4 to -0.4 log2.
//! 2. **Its traces:** per MS1 frame of the query's span, each isotope's events
//!    within the m/z tolerance and inside that peak, summed.
//!
//! The events' m/z are on the run's TOF calibration
//! ([`crate::tof_calibration`]) less the run's measured precursor error
//! (`mass_calibration`), as the spectra the search reads. A run's frames are
//! read twice per call (for the profiles, then for the traces), in blocks of
//! [`BLOCK`] frames decoded in parallel.

use crate::mobility_peaks::{extent, gaussian_smooth, Ms1Frame, Scale};
use crate::tdf::BrukerProcessingConfig;
use crate::tims_calibration::{self, MobilityCalibration};
use crate::tof_calibration::{self, MzCalibration, TofModel};
use rayon::prelude::*;
use sage_core::mass::PROTON;
use sage_core::ms1quant::trace::{Query, RawRun, Traces, ISOTOPES};
use std::ops::Range;
use std::path::Path;
use std::sync::Arc;
use timsrust::core::MSLevel;
use timsrust::tdf::{Scan2ImConverter, TdfFrameReader};

/// Width of the 1/K0 bins of an ion's mobility profile
pub const BIN: f64 = 0.002;
/// The mobility profile sums the frames within this many minutes of where the
/// ion is expected
pub const PROFILE_MINUTES: f32 = 0.15;
/// Smoothing of the mobility profile, sigma in bins
const SMOOTH_BINS: f64 = 1.5;
/// Half-width of an ion's 1/K0 peak at least and at most (1/K0 either side of its top)
pub const MIN_HALF: f64 = 0.006;
pub const MAX_HALF: f64 = 0.03;
/// Half-width (1/K0) around the expected mobility when the profile is empty
pub const EMPTY_HALF: f64 = 0.012;
/// Frames decoded at a time
const BLOCK: usize = 48;
/// Decoded frames are kept for at most this many minutes, for the traces of
/// queries whose 1/K0 range is known only after their span has begun
pub const MAX_LOOKBACK: f32 = 3.0;

/// One MS1 frame of the run
#[derive(Clone, Copy, Debug)]
struct FrameRef {
    /// timsrust's frame index (`Frames.Id`)
    index: usize,
    minutes: f32,
}

/// A decoded MS1 frame and its scales
struct Decoded {
    /// position in [`TimsMs1Run::frames`]
    pos: usize,
    events: Ms1Frame,
    tof: TofModel,
    /// 1/K0 of each scan (decreasing with the scan)
    one_over_k0: Vec<f64>,
}

impl Decoded {
    /// The scans whose 1/K0 lies within `lo..=hi`
    fn scans(&self, lo: f64, hi: f64) -> (i64, i64) {
        let k = &self.one_over_k0;
        if k.len() > 1 && k[0] < k[k.len() - 1] {
            (k.partition_point(|&x| x < lo) as i64, k.partition_point(|&x| x <= hi) as i64 - 1)
        } else {
            // as timsTOF scans run: 1/K0 decreasing
            (k.partition_point(|&x| x > hi) as i64, k.partition_point(|&x| x >= lo) as i64 - 1)
        }
    }

    /// The TOF indices of m/z `mz` -/+ `ppm`
    fn tofs(&self, mz: f64, ppm: f64) -> (f64, f64) {
        (self.tof.tof(mz * (1.0 - ppm * 1e-6)), self.tof.tof(mz * (1.0 + ppm * 1e-6)))
    }
}

/// A timsTOF run read straight from its MS1 frames. Its frame reader is
/// opened for each call and dropped after it: timsrust maps the run's whole
/// `analysis.tdf_bin`, and 21 runs held open at once counted as 44 GB.
pub struct TimsMs1Run {
    name: String,
    folder: String,
    /// MS1 frames in time order
    frames: Vec<FrameRef>,
    mz: Arc<MzCalibration>,
    mobility: Option<Arc<MobilityCalibration>>,
    linear: Scan2ImConverter,
    /// The run's measured precursor error (ppm): its events' m/z read this
    /// much high, and are taken down by it
    error_ppm: f64,
}

/// One query's progress through a sweep
struct Progress {
    /// its mobility profile (stage 1), until its 1/K0 range is known
    profile: Vec<f64>,
    /// its 1/K0 range once known (`Some(None)`: all scans)
    range: Option<Option<(f64, f64)>>,
    /// frames up to this position are in its traces
    filled: usize,
    traces: Option<Traces>,
    /// its traces could not be filled from the frames kept (a second pass reads them)
    again: bool,
}

impl TimsMs1Run {
    /// The run in the `.d` folder at `path`, on the scales `config` reads its
    /// spectra on, its events' m/z less `error_ppm`
    pub fn open(path: &Path, config: &BrukerProcessingConfig, error_ppm: f64) -> Result<Self, String> {
        let folder = path.to_string_lossy().to_string();
        let reader = TdfFrameReader::new(folder.as_str()).map_err(|e| e.to_string())?;
        let mut frames: Vec<FrameRef> = reader
            .iter_indices()
            .filter_map(|i| reader.get_partial_frame_without_ions(i).ok())
            .filter(|f| f.info().ms_level() == MSLevel::MS1)
            .map(|f| FrameRef { index: f.index(), minutes: (f.info().rt_in_seconds() / 60.0) as f32 })
            .collect();
        frames.sort_by(|a, b| a.minutes.total_cmp(&b.minutes));
        if frames.is_empty() {
            return Err("no MS1 frames".into());
        }
        let mz = tof_calibration::for_path(path, config.mz_scale).ok_or("no m/z scale")?;
        let mobility = tims_calibration::for_path(path, config.ion_mobility_scale);
        let linear = Scan2ImConverter::new(folder.as_str());
        let name = path.file_name().unwrap_or(path.as_os_str()).to_string_lossy().to_string();
        Ok(TimsMs1Run { name, folder, frames, mz, mobility, linear, error_ppm })
    }

    fn reader(&self) -> Result<TdfFrameReader, String> {
        TdfFrameReader::new(self.folder.as_str()).map_err(|e| e.to_string())
    }

    /// The frames between `from` and `to` minutes, as positions in `frames`
    fn between(&self, from: f32, to: f32) -> Range<usize> {
        self.frames.partition_point(|f| f.minutes < from)..self.frames.partition_point(|f| f.minutes <= to)
    }

    /// An isotope's m/z on the run's raw scale (before its error is taken off)
    fn raw_mz(&self, q: &Query, isotope: usize) -> f64 {
        (q.mass_of(isotope) as f64 + PROTON as f64) / (1.0 - self.error_ppm * 1e-6)
    }

    /// The frames a query's mobility profile sums: those within
    /// [`PROFILE_MINUTES`] of its centre (none without a 1/K0 window)
    fn near(&self, q: &Query) -> Range<usize> {
        match q.mobility {
            Some(_) => {
                let c = q.centre();
                self.between(c - PROFILE_MINUTES, c + PROFILE_MINUTES)
            }
            None => 0..0,
        }
    }

    fn decode(&self, reader: &TdfFrameReader, pos: usize) -> Option<Decoded> {
        let f = self.frames[pos];
        let frame = match reader.get_frame(f.index) {
            Ok(frame) => frame,
            Err(e) => {
                log::warn!("{}: MS1 frame {}: {e}", self.name, f.index);
                return None;
            }
        };
        let events = Ms1Frame::new(&frame);
        let scale = Scale { calibration: self.mobility.as_deref(), linear: &self.linear };
        let one_over_k0 = (0..events.scans.max(1)).map(|s| scale.one_over_k0(f.index, s as f64)).collect();
        Some(Decoded { pos, events, tof: *self.mz.frame(f.index), one_over_k0 })
    }

    /// Visit the frames at the `needed` positions, in time order, a block of
    /// decoded frames at a time
    fn sweep(&self, reader: &TdfFrameReader, needed: &[bool], mut visit: impl FnMut(Vec<Decoded>)) {
        let positions: Vec<usize> = (0..needed.len()).filter(|&p| needed[p]).collect();
        for block in positions.chunks(BLOCK) {
            visit(block.par_iter().filter_map(|&p| self.decode(reader, p)).collect());
        }
    }

    /// Add frame `d`'s events of an ion (isotope m/z `mzs`) to its mobility
    /// profile over the 1/K0 `window`
    fn add_profile(profile: &mut [f64], d: &Decoded, window: (f64, f64), mzs: &[f64; ISOTOPES], ppm: f64) {
        let (lo, hi) = window;
        let (s0, s1) = d.scans(lo, hi);
        for &mz in mzs {
            let (t0, t1) = d.tofs(mz, ppm);
            d.events.each(t0, t1, s0, s1, |_, s, intensity| {
                let b = ((d.one_over_k0[s as usize] - lo) / BIN) as usize;
                if let Some(x) = profile.get_mut(b) {
                    *x += intensity;
                }
            });
        }
    }

    /// Add frame `d` (scan `j` of the traces) to an ion's traces: each
    /// isotope's events inside `range` (all scans: `None`), and the
    /// monoisotopic peak's mass and 1/K0 sums
    fn add_traces(&self, t: &mut Traces, j: usize, d: &Decoded, range: Option<(f64, f64)>, mzs: &[f64; ISOTOPES], ppm: f64) {
        let keep = 1.0 - self.error_ppm * 1e-6;
        let (s0, s1) = match range {
            Some((lo, hi)) => d.scans(lo, hi),
            None => (0, i64::MAX),
        };
        for (i, &mz) in mzs.iter().enumerate() {
            let (t0, t1) = d.tofs(mz, ppm);
            let (mut sum, mut mass, mut mobility) = (0.0, 0.0, 0.0);
            d.events.each(t0, t1, s0, s1, |tof, s, intensity| {
                sum += intensity;
                if i == 0 {
                    mass += (d.tof.mz(tof as f64) * keep - PROTON as f64) * intensity;
                    mobility += d.one_over_k0[s as usize] * intensity;
                }
            });
            t.isotopes[j][i] = sum;
            if i == 0 {
                t.mono_mass[j] = mass;
                t.mono_mobility[j] = mobility;
            }
        }
    }

    /// Each query's mobility profile: its isotopes' events in bins of [`BIN`]
    /// across its 1/K0 window, in the frames within [`PROFILE_MINUTES`] of
    /// its centre (empty without a 1/K0 window)
    fn mobility_profiles(&self, reader: &TdfFrameReader, queries: &[Query], ppm: f64) -> Vec<Vec<f64>> {
        let near: Vec<Range<usize>> = queries.iter().map(|q| self.near(q)).collect();
        let mut needed = vec![false; self.frames.len()];
        for r in &near {
            needed[r.clone()].iter_mut().for_each(|x| *x = true);
        }
        let mut profiles: Vec<Vec<f64>> = queries.iter().map(empty_profile).collect();
        let mzs: Vec<[f64; ISOTOPES]> = queries.iter().map(|q| std::array::from_fn(|i| self.raw_mz(q, i))).collect();
        self.sweep(reader, &needed, |block| {
            let (first, last) = (block[0].pos, block[block.len() - 1].pos);
            profiles.par_iter_mut().enumerate().for_each(|(k, profile)| {
                let r = &near[k];
                let Some((lo, hi)) = queries[k].mobility else { return };
                if r.end <= first || r.start > last {
                    return;
                }
                for d in block.iter().filter(|d| r.contains(&d.pos)) {
                    Self::add_profile(profile, d, (lo as f64, hi as f64), &mzs[k], ppm);
                }
            });
        });
        profiles
    }

    /// Each query's 1/K0 range: its peak along 1/K0 (`None` without a 1/K0
    /// window: all scans)
    fn mobility_ranges(&self, reader: &TdfFrameReader, queries: &[Query], ppm: f64) -> Vec<Option<(f64, f64)>> {
        let profiles = self.mobility_profiles(reader, queries, ppm);
        queries.iter().zip(&profiles).map(|(q, p)| q.mobility.map(|(lo, hi)| peak_range(p, lo as f64, hi as f64))).collect()
    }

    /// The traces of these queries in two sweeps: every profile first, then
    /// every trace (for those one sweep could not finish)
    fn two_sweeps(&self, reader: &TdfFrameReader, queries: &[Query], ppm: f64) -> (Vec<Option<Traces>>, usize) {
        let ranges = self.mobility_ranges(reader, queries, ppm);
        let spans: Vec<Range<usize>> = queries.iter().map(|q| self.span(q)).collect();
        let mut needed = vec![false; self.frames.len()];
        for r in &spans {
            needed[r.clone()].iter_mut().for_each(|x| *x = true);
        }
        let mut traces: Vec<Option<Traces>> = spans.iter().map(|r| self.empty_traces(r)).collect();
        let mzs: Vec<[f64; ISOTOPES]> = queries.iter().map(|q| std::array::from_fn(|i| self.raw_mz(q, i))).collect();
        let mut frames = 0;
        self.sweep(reader, &needed, |block| {
            frames += block.len();
            let (first, last) = (block[0].pos, block[block.len() - 1].pos);
            traces.par_iter_mut().enumerate().for_each(|(k, t)| {
                let r = &spans[k];
                let Some(t) = t.as_mut() else { return };
                if r.end <= first || r.start > last {
                    return;
                }
                for d in block.iter().filter(|d| r.contains(&d.pos)) {
                    self.add_traces(t, d.pos - r.start, d, ranges[k], &mzs[k], ppm);
                }
            });
        });
        (traces, frames)
    }

    /// The frames a query's traces cover
    fn span(&self, q: &Query) -> Range<usize> {
        let (from, to) = q.span();
        self.between(from, to)
    }

    fn empty_traces(&self, span: &Range<usize>) -> Option<Traces> {
        (!span.is_empty()).then(|| Traces::new(self.frames[span.clone()].iter().map(|f| f.minutes).collect()))
    }
}

/// An empty mobility profile over a query's 1/K0 window
fn empty_profile(q: &Query) -> Vec<f64> {
    match q.mobility {
        Some((lo, hi)) => vec![0.0; (((hi - lo) as f64 / BIN).ceil() as usize).max(1)],
        None => Vec::new(),
    }
}

/// The 1/K0 range of the peak in a mobility profile (bins of [`BIN`] from
/// `lo`) that holds the window's middle: climbed to its top, then out to a
/// tenth of the top or the valley before a neighbouring peak, kept within
/// [`MIN_HALF`]..[`MAX_HALF`] of the top; an empty profile gives the middle
/// -/+ [`EMPTY_HALF`]
pub fn peak_range(profile: &[f64], lo: f64, hi: f64) -> (f64, f64) {
    let middle = (lo + hi) / 2.0;
    let n = profile.len();
    let smooth = gaussian_smooth(profile, SMOOTH_BINS);
    let mut top = (((middle - lo) / BIN) as usize).min(n.saturating_sub(1));
    if n == 0 || smooth.iter().all(|&x| x <= 0.0) {
        return (middle - EMPTY_HALF, middle + EMPTY_HALF);
    }
    loop {
        let left = if top > 0 { smooth[top - 1] } else { f64::MIN };
        let right = if top + 1 < n { smooth[top + 1] } else { f64::MIN };
        if left > smooth[top] && left >= right {
            top -= 1;
        } else if right > smooth[top] {
            top += 1;
        } else {
            break;
        }
    }
    let height = smooth[top];
    if !(height > 0.0) {
        return (middle - EMPTY_HALF, middle + EMPTY_HALF);
    }
    let a = extent(&smooth, top, -1, 0.1 * height, height);
    let b = extent(&smooth, top, 1, 0.1 * height, height);
    let centre = lo + (top as f64 + 0.5) * BIN;
    let from = (lo + a as f64 * BIN).clamp(centre - MAX_HALF, centre - MIN_HALF);
    let to = (lo + (b + 1) as f64 * BIN).clamp(centre + MIN_HALF, centre + MAX_HALF);
    (from, to)
}

impl RawRun for TimsMs1Run {
    /// One sweep over the run's frames: each query's mobility profile from
    /// the frames near its centre; once those are read, its 1/K0 range, and
    /// its traces from the frames of its span, those already read taken from
    /// the decoded frames kept (the longest a query needs to look back, at
    /// most [`MAX_LOOKBACK`] minutes). Queries whose span starts further back
    /// are traced in a second, two-sweep pass.
    fn traces(&self, queries: &[Query], ppm: f32) -> Vec<Option<Traces>> {
        let started = std::time::Instant::now();
        let reader = match self.reader() {
            Ok(r) => r,
            Err(e) => {
                log::warn!("{}: its MS1 frames cannot be read ({e})", self.name);
                return vec![None; queries.len()];
            }
        };
        let ppm = ppm as f64;
        let near: Vec<Range<usize>> = queries.iter().map(|q| self.near(q)).collect();
        let spans: Vec<Range<usize>> = queries.iter().map(|q| self.span(q)).collect();
        let mzs: Vec<[f64; ISOTOPES]> = queries.iter().map(|q| std::array::from_fn(|i| self.raw_mz(q, i))).collect();
        let mut needed = vec![false; self.frames.len()];
        for r in near.iter().chain(&spans) {
            needed[r.clone()].iter_mut().for_each(|x| *x = true);
        }
        // how far back a query's traces start from where its profile is complete
        let lookback = queries
            .iter()
            .map(|q| q.centre() + PROFILE_MINUTES - q.span().0)
            .fold(0.0f32, f32::max)
            .min(MAX_LOOKBACK);
        let mut progress: Vec<Progress> = queries
            .iter()
            .zip(&spans)
            .zip(&near)
            .map(|((q, span), near)| {
                // without a 1/K0 window, or with no frames near it, the range is known at once
                let known = q.mobility.is_none() || near.is_empty();
                Progress {
                    profile: if known { Vec::new() } else { empty_profile(q) },
                    range: known.then(|| q.mobility.map(|(lo, hi)| peak_range(&[], lo as f64, hi as f64))),
                    filled: span.start,
                    traces: self.empty_traces(span),
                    again: false,
                }
            })
            .collect();
        let mut kept: std::collections::VecDeque<Decoded> = std::collections::VecDeque::new();
        let mut frames = 0usize;
        self.sweep(&reader, &needed, |block| {
            let Some(last) = block.last().map(|d| d.pos) else { return };
            frames += block.len();
            let end = last + 1;
            let fresh = block.len();
            kept.extend(block);
            let kept_frames: &[Decoded] = kept.make_contiguous();
            let oldest = kept_frames[0].pos;
            let this_block = &kept_frames[kept_frames.len() - fresh..];
            progress.par_iter_mut().enumerate().for_each(|(k, p)| {
                let q = &queries[k];
                if p.range.is_none() {
                    // stage 1: the profile, from this block's frames near the centre
                    let r = &near[k];
                    let window = q.mobility.map_or((0.0, 0.0), |(lo, hi)| (lo as f64, hi as f64));
                    for d in this_block.iter().filter(|d| r.contains(&d.pos)) {
                        Self::add_profile(&mut p.profile, d, window, &mzs[k], ppm);
                    }
                    if r.end <= end {
                        p.range = Some(Some(peak_range(&p.profile, window.0, window.1)));
                        p.profile = Vec::new();
                    }
                }
                let (Some(range), Some(t)) = (p.range, p.traces.as_mut()) else { return };
                let span = &spans[k];
                let to = span.end.min(end);
                if p.again || p.filled >= to {
                    return;
                }
                if p.filled < oldest {
                    p.again = true;
                    return;
                }
                // stage 2: the traces, from the kept frames not yet added
                let from = kept_frames.partition_point(|d| d.pos < p.filled);
                for d in kept_frames[from..].iter().take_while(|d| d.pos < to) {
                    self.add_traces(t, d.pos - span.start, d, range, &mzs[k], ppm);
                }
                p.filled = to;
            });
            let now = self.frames[last].minutes;
            while kept.front().is_some_and(|d| self.frames[d.pos].minutes < now - lookback) {
                kept.pop_front();
            }
        });
        drop(kept);
        let again: Vec<usize> = (0..queries.len()).filter(|&k| progress[k].again).collect();
        let mut traces: Vec<Option<Traces>> = progress.into_iter().map(|p| if p.again { None } else { p.traces }).collect();
        let mut second = 0;
        if !again.is_empty() {
            let subset: Vec<Query> = again.iter().map(|&k| queries[k]).collect();
            let (more, read) = self.two_sweeps(&reader, &subset, ppm);
            second = read;
            for (&k, t) in again.iter().zip(more) {
                traces[k] = t;
            }
        }
        log::info!(
            "- {}: {} ions traced in its raw MS1 frames ({} frames read{}, {:.1} s)",
            self.name,
            queries.len(),
            frames,
            if again.is_empty() { String::new() } else { format!("; {} ions with long windows read in a second pass, {second} frames", again.len()) },
            started.elapsed().as_secs_f32()
        );
        traces
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_peak_holding_the_expected_mobility_is_kept() {
        // a window 0.95..1.05 in bins of 0.002: a peak at 1.0 (bins 24-25),
        // a bigger neighbour at 1.03
        let lo = 0.95;
        let mut profile = vec![0.0; 50];
        for (b, x) in profile.iter_mut().enumerate() {
            let k = lo + (b as f64 + 0.5) * BIN;
            *x = 100.0 * (-(k - 1.0f64).powi(2) / (2.0 * 0.004f64.powi(2))).exp()
                + 300.0 * (-(k - 1.03f64).powi(2) / (2.0 * 0.003f64.powi(2))).exp();
        }
        let (from, to) = peak_range(&profile, lo, 1.05);
        assert!(from < 1.0 && to > 1.0, "{from} {to}");
        // it stops at the valley before the neighbour
        assert!(to < 1.022 && from > 0.984, "{from} {to}");
    }

    #[test]
    fn an_empty_profile_keeps_a_narrow_window_and_widths_are_kept_in_bounds() {
        assert_eq!(peak_range(&vec![0.0; 50], 0.95, 1.05), (1.0 - EMPTY_HALF, 1.0 + EMPTY_HALF));
        // one bin of signal: at least MIN_HALF either side of it
        let mut profile = vec![0.0; 50];
        profile[25] = 10.0;
        let (from, to) = peak_range(&profile, 0.95, 1.05);
        let top = 0.95 + 25.5 * BIN;
        assert!(from <= top - MIN_HALF + 1e-9 && to >= top + MIN_HALF - 1e-9, "{from} {to}");
        // a broad plateau: at most MAX_HALF
        let (from, to) = peak_range(&vec![5.0; 50], 0.95, 1.05);
        assert!(to - from <= 2.0 * MAX_HALF + 1e-9, "{from} {to}");
    }

    /// A developer's look at real ions: `XNOVA_TIMS_RUN` a `.d` folder,
    /// `XNOVA_TIMS_ERROR_PPM` its precursor error, `XNOVA_TIMS_QUERY` one or
    /// more `mass,charge,minutes,1/K0` separated by `;`. Prints each ion's
    /// mobility profile, the 1/K0 range kept and its traces.
    #[test]
    #[ignore]
    fn trace_real_ions() {
        let (Ok(path), Ok(list)) = (std::env::var("XNOVA_TIMS_RUN"), std::env::var("XNOVA_TIMS_QUERY")) else {
            return;
        };
        let error: f64 = std::env::var("XNOVA_TIMS_ERROR_PPM").ok().and_then(|v| v.parse().ok()).unwrap_or(0.0);
        let ppm: f64 = std::env::var("XNOVA_TIMS_PPM").ok().and_then(|v| v.parse().ok()).unwrap_or(10.0);
        let run = TimsMs1Run::open(Path::new(&path), &BrukerProcessingConfig::default(), error).unwrap();
        let queries: Vec<Query> = list
            .split(';')
            .map(|q| {
                let v: Vec<f32> = q.split(',').map(|x| x.trim().parse().unwrap()).collect();
                Query {
                    file: 0,
                    mass: v[0],
                    charge: v[1] as u8,
                    envelope: [1.0, 0.6, 0.25],
                    apex_lo: v[2] - 0.4,
                    apex_hi: v[2] + 0.4,
                    margin: 1.0,
                    mobility: Some((v[3] - 0.05, v[3] + 0.05)),
                    anchor: Some(v[2]),
                    faims_cv: None,
                }
            })
            .collect();
        let reader = run.reader().unwrap();
        let profiles = run.mobility_profiles(&reader, &queries, ppm);
        let traces = run.traces(&queries, ppm as f32);
        for (k, q) in queries.iter().enumerate() {
            let (lo, hi) = q.mobility.unwrap();
            println!("ion {} z{} at {} min, 1/K0 {}", q.mass, q.charge, q.centre(), (lo + hi) / 2.0);
            let p = &profiles[k];
            let line: Vec<String> = p.iter().enumerate().filter(|(_, &x)| x > 0.0).map(|(b, x)| format!("{:.3}:{:.0}", lo as f64 + (b as f64 + 0.5) * BIN, x)).collect();
            println!("  profile {}", line.join(" "));
            println!("  kept 1/K0 {:?}", peak_range(p, lo as f64, hi as f64));
            if let Some(t) = &traces[k] {
                for j in 0..t.times.len() {
                    let s: f64 = t.isotopes[j].iter().sum();
                    if s > 0.0 && (t.times[j] - q.centre()).abs() < 0.6 {
                        let m0 = q.mass_of(0) as f64;
                        let ppm = if t.isotopes[j][0] > 0.0 { (t.mono_mass[j] / t.isotopes[j][0] - m0) / m0 * 1e6 } else { f64::NAN };
                        let im = if t.isotopes[j][0] > 0.0 { t.mono_mobility[j] / t.isotopes[j][0] } else { f64::NAN };
                        println!(
                            "  {:.3} {:>8.0} {:>8.0} {:>8.0}   mono {:+6.1} ppm  1/K0 {:.4}",
                            t.times[j], t.isotopes[j][0], t.isotopes[j][1], t.isotopes[j][2], ppm, im
                        );
                    }
                }
                let d = sage_core::ms1quant::trace::detect_in(t, q, 3, 2);
                println!("  peak {d:?}");
            }
        }
    }

    /// A developer's look at how ion events spread in m/z: for the ions of
    /// `XNOVA_TIMS_QUERY` (as in [`trace_real_ions`]), the monoisotopic
    /// peak's events within 0.1 min of each ion's time and inside its 1/K0
    /// peak, summed in 2-ppm bins from -50 to +50 ppm
    #[test]
    #[ignore]
    fn event_spread() {
        let (Ok(path), Ok(list)) = (std::env::var("XNOVA_TIMS_RUN"), std::env::var("XNOVA_TIMS_QUERY")) else {
            return;
        };
        let error: f64 = std::env::var("XNOVA_TIMS_ERROR_PPM").ok().and_then(|v| v.parse().ok()).unwrap_or(0.0);
        let run = TimsMs1Run::open(Path::new(&path), &BrukerProcessingConfig::default(), error).unwrap();
        let queries: Vec<Query> = list
            .split(';')
            .filter(|q| !q.trim().is_empty())
            .map(|q| {
                let v: Vec<f32> = q.split(',').map(|x| x.trim().parse().unwrap()).collect();
                Query {
                    file: 0,
                    mass: v[0],
                    charge: v[1] as u8,
                    envelope: [1.0, 0.6, 0.25],
                    apex_lo: v[2] - 0.4,
                    apex_hi: v[2] + 0.4,
                    margin: 1.0,
                    mobility: Some((v[3] - 0.05, v[3] + 0.05)),
                    anchor: Some(v[2]),
                    faims_cv: None,
                }
            })
            .collect();
        let reader = run.reader().unwrap();
        let ranges = run.mobility_ranges(&reader, &queries, 15.0);
        let half: f64 = std::env::var("XNOVA_TIMS_SPREAD").ok().and_then(|v| v.parse().ok()).unwrap_or(50.0);
        let width = half / 25.0;
        let mut hist = vec![0.0f64; 50];
        for (k, q) in queries.iter().enumerate() {
            let (lo, hi) = ranges[k].unwrap();
            let mz = run.raw_mz(q, 0);
            for pos in run.between(q.centre() - 0.1, q.centre() + 0.1) {
                let Some(d) = run.decode(&reader, pos) else { continue };
                let (s0, s1) = d.scans(lo, hi);
                let (t0, t1) = d.tofs(mz, half);
                d.events.each(t0, t1, s0, s1, |tof, _, intensity| {
                    let ppm = (d.tof.mz(tof as f64) - mz) / mz * 1e6;
                    let b = ((ppm + half) / width) as usize;
                    if b < hist.len() {
                        hist[b] += intensity;
                    }
                });
            }
        }
        let total: f64 = hist.iter().sum();
        let centre = |b: usize| b as f64 * width - half + width / 2.0;
        let within = |w: f64| hist.iter().enumerate().filter(|(b, _)| centre(*b).abs() <= w).map(|(_, x)| x).sum::<f64>() / total;
        for (b, x) in hist.iter().enumerate() {
            println!("{:+6.0} ppm {:6.2}% {}", centre(b), 100.0 * x / total, "#".repeat((400.0 * x / total) as usize));
        }
        println!("within 10 ppm {:.0}%, 15 ppm {:.0}%, 20 ppm {:.0}%, 30 ppm {:.0}%", 100.0 * within(10.0), 100.0 * within(15.0), 100.0 * within(20.0), 100.0 * within(30.0));
    }

    /// A developer's look at one frame's raw events around an ion: the frame
    /// nearest `XNOVA_TIMS_QUERY`'s time (one ion), every event within 60 ppm
    /// of its monoisotopic m/z and 0.05 1/K0 of its 1/K0
    #[test]
    #[ignore]
    fn dump_events() {
        let (Ok(path), Ok(list)) = (std::env::var("XNOVA_TIMS_RUN"), std::env::var("XNOVA_TIMS_QUERY")) else {
            return;
        };
        let error: f64 = std::env::var("XNOVA_TIMS_ERROR_PPM").ok().and_then(|v| v.parse().ok()).unwrap_or(0.0);
        let run = TimsMs1Run::open(Path::new(&path), &BrukerProcessingConfig::default(), error).unwrap();
        let v: Vec<f32> = list.split(',').map(|x| x.trim().parse().unwrap()).collect();
        let q = Query {
            file: 0,
            mass: v[0],
            charge: v[1] as u8,
            envelope: [1.0, 0.6, 0.25],
            apex_lo: v[2] - 0.4,
            apex_hi: v[2] + 0.4,
            margin: 1.0,
            mobility: Some((v[3] - 0.05, v[3] + 0.05)),
            anchor: Some(v[2]),
            faims_cv: None,
        };
        let pos = run.between(v[2] - 0.02, v[2] + 0.02).start;
        let reader = run.reader().unwrap();
        let d = run.decode(&reader, pos).unwrap();
        let mz = run.raw_mz(&q, 0);
        println!("frame {} at {} min, m/z {mz}", run.frames[pos].index, run.frames[pos].minutes);
        let (s0, s1) = d.scans(v[3] as f64 - 0.05, v[3] as f64 + 0.05);
        let (t0, t1) = d.tofs(mz, 60.0);
        let mut events = Vec::new();
        d.events.each(t0, t1, s0, s1, |tof, s, i| events.push((tof, s, i)));
        events.sort_by(|a, b| a.0.cmp(&b.0).then(a.1.cmp(&b.1)));
        for (tof, s, i) in events {
            let m = d.tof.mz(tof as f64);
            println!("  tof {tof} m/z {m:.4} {:+6.1} ppm  scan {s} 1/K0 {:.4}  {i}", (m - mz) / mz * 1e6, d.one_over_k0[s as usize]);
        }
    }

    /// A developer's check on real ions (`XNOVA_TIMS_RUN`, `XNOVA_TIMS_QUERY`
    /// as in [`trace_real_ions`]): one sweep gives the traces two sweeps give
    #[test]
    #[ignore]
    fn one_sweep_traces_as_two() {
        let (Ok(path), Ok(list)) = (std::env::var("XNOVA_TIMS_RUN"), std::env::var("XNOVA_TIMS_QUERY")) else {
            return;
        };
        let run = TimsMs1Run::open(Path::new(&path), &BrukerProcessingConfig::default(), 0.0).unwrap();
        let queries: Vec<Query> = list
            .split(';')
            .filter(|q| !q.trim().is_empty())
            .map(|q| {
                let v: Vec<f32> = q.split(',').map(|x| x.trim().parse().unwrap()).collect();
                Query {
                    file: 0,
                    mass: v[0],
                    charge: v[1] as u8,
                    envelope: [1.0, 0.6, 0.25],
                    apex_lo: v[2] - 0.4,
                    apex_hi: v[2] + 0.4,
                    margin: 1.0,
                    mobility: Some((v[3] - 0.05, v[3] + 0.05)),
                    anchor: Some(v[2]),
                    faims_cv: None,
                }
            })
            .collect();
        let t0 = std::time::Instant::now();
        let one = run.traces(&queries, 15.0);
        let t1 = t0.elapsed();
        let reader = run.reader().unwrap();
        let (two, _) = run.two_sweeps(&reader, &queries, 15.0);
        println!("{} queries: one sweep {:.1} s, two sweeps {:.1} s", queries.len(), t1.as_secs_f32(), (t0.elapsed() - t1).as_secs_f32());
        assert_eq!(one, two);
    }

    #[test]
    fn frame_events_are_found_by_tof_and_scan() {
        let frame = Ms1Frame::from_events(&[(1000, 3, 5.0), (1001, 4, 7.0), (1001, 40, 11.0), (2000, 4, 13.0)], 50);
        let mut seen = Vec::new();
        frame.each(999.5, 1001.5, 0, 10, |t, s, i| seen.push((t, s, i)));
        seen.sort_by(|a, b| a.0.cmp(&b.0).then(a.1.cmp(&b.1)));
        assert_eq!(seen, vec![(1000, 3, 5.0), (1001, 4, 7.0)]);
    }
}
