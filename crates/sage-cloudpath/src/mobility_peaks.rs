//! The shape of each DDA-PASEF precursor's peak along the ion mobility axis.
//!
//! A timsTOF records each precursor's apex scan (`Precursors.ScanNumber`)
//! but not the width of its peak: the PASEF isolation window
//! (`PasefFrameMsMsInfo.ScanNumBegin`/`End`) has the same width for every
//! precursor of a run, centred on the apex. So the peak is measured here, as
//! a Gaussian, in the precursor's parent MS1 frame (the frame the instrument
//! picked it from, where it is the ion it chose):
//!
//! - **Signal:** the frame's ions within [`Settings::ppm`] of each of the
//!   precursor's first [`Settings::isotopes`] isotope peaks (or of its largest
//!   peak when it has no charge), summed per scan, on the run's m/z scale
//!   ([`crate::tof_calibration`]). The windows are first centred on the
//!   precursor's own peaks, within [`Settings::centre_ppm`], for what is
//!   left between the recorded m/z and the frame's.
//! - **Peak:** the profile, smoothed with a Gaussian of [`Settings::smooth`]
//!   (in 1/K0), climbed from the recorded apex to the top of the peak that
//!   holds it, out to a tenth of its height on each side or to the valley
//!   before a neighbouring peak.
//! - **Gaussian:** fitted to that peak (Guo's weighted least squares on the
//!   logarithm), with the smoothing taken back out of its variance. The FWHM
//!   is 2.355 sigma; `start` and `end` are the centre -/+ [`Settings::sigmas`]
//!   sigma (2: 95% of the ions).
//! - A peak with fewer than [`Settings::min_events`] ion hits between its
//!   start and end gets no width: it is too thin to measure.
//!
//! Neighbouring MS1 frames are left out: on a Pol II run (timsTOF SCP), the
//! centre of a precursor's peak moved by 3.6 scans (median) from one frame to
//! the next, and the sum of 7 frames was 1.6 times as wide as the parent frame
//! alone (6 times at the 90th percentile: other ions at the same m/z).

use crate::tims_calibration::MobilityCalibration;
use crate::tof_calibration::{MzCalibration, TofModel};
use rayon::prelude::*;
use rusqlite::{Connection, OpenFlags};
use sage_core::spectrum::MobilityPeak;
use std::collections::HashMap;
use std::path::Path;
use timsrust::core::{Converter, Frame, ScanIndex};
use timsrust::tdf::{Scan2ImConverter, TdfFrameReader};

const NEUTRON: f64 = 1.003_354_8;
/// TOF indices per bucket of a frame's m/z index
const SHIFT: u32 = 4;
/// A Gaussian's FWHM in sigmas
const FWHM_SIGMAS: f64 = 2.354_820_045;

/// How the peaks are measured
#[derive(Clone, Copy, Debug)]
pub struct Settings {
    /// half-width of each isotope's m/z window
    pub ppm: f64,
    /// how far the windows may move to centre on the precursor's own peaks
    pub centre_ppm: f64,
    /// isotope peaks summed (charged precursors)
    pub isotopes: usize,
    /// 1/K0 either side of the recorded apex that is looked at
    pub half_range: f64,
    /// Gaussian smoothing, sigma in 1/K0
    pub smooth: f64,
    /// `start` and `end`: the centre -/+ this many sigma
    pub sigmas: f64,
    /// ion hits between `start` and `end` needed for a width
    pub min_events: u32,
}

impl Default for Settings {
    fn default() -> Self {
        Settings { ppm: 15.0, centre_ppm: 25.0, isotopes: 4, half_range: 0.05, smooth: 0.001, sigmas: 2.0, min_events: 20 }
    }
}

/// One DDA precursor of the `Precursors` table
#[derive(Clone, Debug)]
struct Recorded {
    id: usize,
    /// monoisotopic m/z and charge, when recorded
    mono: Option<(f64, u8)>,
    largest: f64,
    scan: f64,
    parent: usize,
}

/// A measured peak, with what it was measured from
#[derive(Clone, Copy, Debug, Default)]
pub struct Measured {
    pub peak: Option<MobilityPeak>,
    /// ion hits between start and end
    pub events: u32,
    /// the fitted centre and sigma, in scans
    pub centre: f64,
    pub sigma: f64,
    /// the fitted centre less the recorded apex, in scans
    pub apex_shift: f64,
    /// how far the m/z windows were moved to centre them, ppm
    pub offset_ppm: f64,
}

/// One MS1 frame's peaks, bucketed by TOF index (also read by
/// [`crate::tims_ms1`])
pub(crate) struct Ms1Frame {
    tof: Vec<u32>,
    scan: Vec<u16>,
    intensity: Vec<f32>,
    starts: Vec<u32>,
    /// scans in the frame
    pub(crate) scans: usize,
}

impl Ms1Frame {
    pub(crate) fn new(frame: &Frame) -> Self {
        let ions = frame.ions();
        let offsets = ions.scan_offsets();
        let tofs = ions.tof_indices();
        let ints = ions.intensities();
        let scans = offsets.len().saturating_sub(1);
        let max = tofs.iter().map(|&t| u32::from(t)).max().unwrap_or(0);
        let buckets = (max >> SHIFT) as usize + 1;
        let mut starts = vec![0u32; buckets + 1];
        for &t in tofs {
            starts[(u32::from(t) >> SHIFT) as usize + 1] += 1;
        }
        for b in 0..buckets {
            starts[b + 1] += starts[b];
        }
        let n = tofs.len();
        let (mut tof, mut scan, mut intensity) = (vec![0u32; n], vec![0u16; n], vec![0f32; n]);
        let mut next: Vec<u32> = starts[..buckets].to_vec();
        for s in 0..scans {
            for i in offsets[s]..offsets[s + 1] {
                let t = u32::from(tofs[i]);
                let at = &mut next[(t >> SHIFT) as usize];
                tof[*at as usize] = t;
                scan[*at as usize] = s as u16;
                intensity[*at as usize] = u32::from(ints[i]) as f32;
                *at += 1;
            }
        }
        Ms1Frame { tof, scan, intensity, starts, scans }
    }

    /// From events (TOF index, scan, intensity), for tests
    #[cfg(test)]
    pub(crate) fn from_events(events: &[(u32, u16, f32)], scans: usize) -> Self {
        let max = events.iter().map(|e| e.0).max().unwrap_or(0);
        let buckets = (max >> SHIFT) as usize + 1;
        let mut starts = vec![0u32; buckets + 1];
        for e in events {
            starts[(e.0 >> SHIFT) as usize + 1] += 1;
        }
        for b in 0..buckets {
            starts[b + 1] += starts[b];
        }
        let n = events.len();
        let (mut tof, mut scan, mut intensity) = (vec![0u32; n], vec![0u16; n], vec![0f32; n]);
        let mut next: Vec<u32> = starts[..buckets].to_vec();
        for &(t, s, i) in events {
            let at = &mut next[(t >> SHIFT) as usize];
            tof[*at as usize] = t;
            scan[*at as usize] = s;
            intensity[*at as usize] = i;
            *at += 1;
        }
        Ms1Frame { tof, scan, intensity, starts, scans }
    }

    /// Each peak at TOF `lo..=hi` and scans `first..=last`: (TOF, scan, intensity)
    pub(crate) fn each(&self, lo: f64, hi: f64, first: i64, last: i64, mut f: impl FnMut(u32, i64, f64)) {
        if hi < 0.0 || self.starts.len() < 2 {
            return;
        }
        let top = self.starts.len() - 2;
        let (b0, b1) = (((lo.max(0.0) as u32) >> SHIFT) as usize, ((hi as u32) >> SHIFT) as usize);
        for b in b0..=b1.min(top) {
            for i in self.starts[b] as usize..self.starts[b + 1] as usize {
                let t = self.tof[i];
                let s = self.scan[i] as i64;
                if (t as f64) >= lo && (t as f64) <= hi && s >= first && s <= last {
                    f(t, s, self.intensity[i] as f64);
                }
            }
        }
    }
}

/// Scan to 1/K0 for one frame: its calibration model, else timsrust's linear scale
pub(crate) struct Scale<'a> {
    pub(crate) calibration: Option<&'a MobilityCalibration>,
    pub(crate) linear: &'a Scan2ImConverter,
}

impl Scale<'_> {
    pub(crate) fn one_over_k0(&self, frame: usize, scan: f64) -> f64 {
        match self.calibration {
            Some(c) => c.frame(frame).one_over_k0(scan),
            None => {
                let at = |s: f64| {
                    let s = ScanIndex::try_from(s.max(0.0) as usize).expect("scan index out of range");
                    f64::from(self.linear.convert(s))
                };
                let (a, f) = (scan.floor(), scan - scan.floor());
                at(a) + (at(a + 1.0) - at(a)) * f
            }
        }
    }
}

pub(crate) fn gaussian_smooth(v: &[f64], sigma: f64) -> Vec<f64> {
    if sigma <= 0.0 {
        return v.to_vec();
    }
    let r = (3.0 * sigma).ceil() as i64;
    let kernel: Vec<f64> = (-r..=r).map(|d| (-((d * d) as f64) / (2.0 * sigma * sigma)).exp()).collect();
    let n = v.len() as i64;
    (0..n)
        .map(|i| {
            let (mut s, mut w) = (0.0, 0.0);
            for d in -r..=r {
                let j = i + d;
                if j >= 0 && j < n {
                    let k = kernel[(d + r) as usize];
                    s += v[j as usize] * k;
                    w += k;
                }
            }
            s / w
        })
        .collect()
}

/// Walking from `apex` by `step`: the last index above `level`, or the
/// valley before a neighbouring peak rises by a quarter of `height`, or the
/// end of the profile
pub(crate) fn extent(profile: &[f64], apex: usize, step: i64, level: f64, height: f64) -> usize {
    let mut i = apex as i64;
    let (mut low, mut low_at) = (profile[apex], apex as i64);
    loop {
        let j = i + step;
        if j < 0 || j >= profile.len() as i64 {
            return i as usize;
        }
        let v = profile[j as usize];
        if v < level {
            return i as usize;
        }
        if v < low {
            (low, low_at) = (v, j);
        } else if v > low + 0.25 * height {
            return low_at as usize;
        }
        i = j;
    }
}

/// Solve the 3x3 system `m x = v` (Gaussian elimination, partial pivoting)
fn solve3(mut m: [[f64; 3]; 3], mut v: [f64; 3]) -> Option<[f64; 3]> {
    for c in 0..3 {
        let p = (c..3).max_by(|&a, &b| m[a][c].abs().total_cmp(&m[b][c].abs()))?;
        if m[p][c].abs() < 1e-300 {
            return None;
        }
        m.swap(c, p);
        v.swap(c, p);
        for r in c + 1..3 {
            let f = m[r][c] / m[c][c];
            for k in c..3 {
                m[r][k] -= f * m[c][k];
            }
            v[r] -= f * v[c];
        }
    }
    let mut x = [0.0; 3];
    for c in (0..3).rev() {
        let s: f64 = (c + 1..3).map(|k| m[c][k] * x[k]).sum();
        x[c] = (v[c] - s) / m[c][c];
    }
    x.iter().all(|x| x.is_finite()).then_some(x)
}

/// A Gaussian through the points `(x, y)` with `y > 0`: Guo's iteratively
/// reweighted least squares on `ln y` (IEEE Signal Processing Magazine 28,
/// 134, 2011). Returns its height, centre and sigma.
fn gaussian_fit(points: &[(f64, f64)]) -> Option<(f64, f64, f64)> {
    let points: Vec<(f64, f64)> = points.iter().copied().filter(|&(_, y)| y > 0.0).collect();
    if points.len() < 3 {
        return None;
    }
    let top = points.iter().map(|p| p.1).fold(0.0, f64::max);
    let total: f64 = points.iter().map(|p| p.1).sum();
    let x0 = points.iter().map(|p| p.0 * p.1).sum::<f64>() / total;
    let mut weights: Vec<f64> = points.iter().map(|p| p.1 / top).collect();
    let mut fit = None;
    for _ in 0..8 {
        let (mut m, mut v) = ([[0.0; 3]; 3], [0.0; 3]);
        for (&(x, y), &w) in points.iter().zip(&weights) {
            let u = x - x0;
            let f = [1.0, u, u * u];
            let ww = w * w;
            let ly = (y / top).ln();
            for i in 0..3 {
                v[i] += ww * f[i] * ly;
                for j in 0..3 {
                    m[i][j] += ww * f[i] * f[j];
                }
            }
        }
        let [a, b, c] = solve3(m, v)?;
        fit = Some([a, b, c]);
        for (w, &(x, _)) in weights.iter_mut().zip(&points) {
            let u = x - x0;
            *w = (a + b * u + c * u * u).exp().min(1e3);
        }
    }
    let [a, b, c] = fit?;
    if !(c < 0.0) {
        return None;
    }
    let sigma = (-0.5 / c).sqrt();
    let centre = x0 - b / (2.0 * c);
    let height = top * (a - b * b / (4.0 * c)).exp();
    (sigma.is_finite() && centre.is_finite() && height.is_finite()).then_some((height, centre, sigma))
}

fn recorded_precursors(tdf: &Path) -> Result<Vec<Recorded>, String> {
    let con = Connection::open_with_flags(tdf, OpenFlags::SQLITE_OPEN_READ_ONLY | OpenFlags::SQLITE_OPEN_NO_MUTEX)
        .map_err(|e| e.to_string())?;
    let sql = |e: rusqlite::Error| e.to_string();
    let has_precursors: i64 = con
        .query_row("SELECT COUNT(*) FROM sqlite_master WHERE type = 'table' AND name = 'Precursors'", [], |r| r.get(0))
        .map_err(sql)?;
    if has_precursors == 0 {
        return Ok(vec![]);
    }
    let mut stmt = con
        .prepare(
            "SELECT Id, MonoisotopicMz, Charge, LargestPeakMz, ScanNumber, Parent FROM Precursors \
             WHERE Parent IS NOT NULL AND ScanNumber IS NOT NULL",
        )
        .map_err(sql)?;
    let precursors = stmt
        .query_map([], |r| {
            let mono: Option<f64> = r.get(1)?;
            let charge: Option<i64> = r.get(2)?;
            Ok(Recorded {
                id: r.get::<_, i64>(0)? as usize,
                mono: match (mono, charge) {
                    (Some(m), Some(z)) if m > 0.0 && (1..=50).contains(&z) => Some((m, z as u8)),
                    _ => None,
                },
                largest: r.get::<_, Option<f64>>(3)?.unwrap_or(0.0),
                scan: r.get(4)?,
                parent: r.get::<_, i64>(5)? as usize,
            })
        })
        .map_err(sql)?
        .collect::<Result<Vec<_>, _>>()
        .map_err(sql)?;
    Ok(precursors)
}

/// Each DDA precursor's peak, by `Precursors.Id`, in the `.d` folder at
/// `path`; `calibration` gives 1/K0 (else timsrust's linear scale), `mz`
/// the m/z of the TOF indices
pub fn measure(
    path: &Path,
    calibration: Option<&MobilityCalibration>,
    mz: &MzCalibration,
    settings: &Settings,
) -> Result<HashMap<usize, Measured>, String> {
    let tdf = crate::tims_calibration::analysis_tdf(path).ok_or("no analysis.tdf")?;
    let precursors = recorded_precursors(&tdf)?;
    if precursors.is_empty() {
        return Ok(HashMap::new());
    }
    let folder = tdf.parent().ok_or("no .d folder")?.to_string_lossy().to_string();
    let reader = TdfFrameReader::new(folder.as_str()).map_err(|e| e.to_string())?;
    let linear = Scan2ImConverter::new(folder.as_str());
    let scale = Scale { calibration, linear: &linear };

    let mut by_parent: HashMap<usize, Vec<&Recorded>> = HashMap::new();
    for p in &precursors {
        by_parent.entry(p.parent).or_default().push(p);
    }
    let mut parents: Vec<(usize, Vec<&Recorded>)> = by_parent.into_iter().collect();
    parents.sort_unstable_by_key(|(frame, _)| *frame);
    let measured: Vec<(usize, Measured)> = parents
        .par_iter()
        .flat_map_iter(|(frame, ps)| {
            let frame = match reader.get_frame(*frame) {
                Ok(f) => Some(Ms1Frame::new(&f)),
                Err(e) => {
                    log::warn!("{folder}: MS1 frame {frame}: {e}");
                    None
                }
            };
            ps.iter()
                .map(|p| {
                    let m = frame.as_ref().map(|f| measure_one(p, f, &scale, mz.frame(p.parent), settings));
                    (p.id, m.unwrap_or_default())
                })
                .collect::<Vec<_>>()
        })
        .collect();
    Ok(measured.into_iter().collect())
}

fn measure_one(p: &Recorded, frame: &Ms1Frame, scale: &Scale, mz_model: &TofModel, settings: &Settings) -> Measured {
    let mzs: Vec<f64> = match p.mono {
        Some((m, z)) => (0..settings.isotopes).map(|k| m + k as f64 * NEUTRON / z as f64).collect(),
        None if p.largest > 0.0 => vec![p.largest],
        None => return Measured::default(),
    };
    let expected: Vec<f64> = mzs.iter().map(|&m| mz_model.tof(m)).collect();
    // TOF indices per ppm at each isotope
    let per_ppm: Vec<f64> = mzs.iter().zip(&expected).map(|(&m, &e)| mz_model.tof(m * (1.0 + 1e-6)) - e).collect();
    let step = (scale.one_over_k0(p.parent, p.scan) - scale.one_over_k0(p.parent, p.scan + 1.0)).abs();
    if !(step > 0.0) {
        return Measured::default();
    }
    let apex = p.scan.round() as i64;

    // centre the windows: the strongest m/z offset (1 ppm bins) near the recorded apex
    let near = ((0.003 / step).ceil() as i64).max(3);
    let bins = settings.centre_ppm.ceil() as i64;
    let mut hist = vec![0.0; (2 * bins + 1) as usize];
    for (k, &e) in expected.iter().enumerate() {
        let reach = (bins as f64 + 0.5) * per_ppm[k];
        frame.each(e - reach, e + reach, apex - near, apex + near, |t, _, intensity| {
            let b = ((t as f64 - e) / per_ppm[k]).round() as i64;
            if b.abs() <= bins {
                hist[(b + bins) as usize] += intensity;
            }
        });
    }
    let summed: Vec<f64> =
        (0..hist.len()).map(|i| (i.saturating_sub(2)..=(i + 2).min(hist.len() - 1)).map(|j| hist[j]).sum()).collect();
    let best = (0..summed.len()).max_by(|&a, &b| summed[a].total_cmp(&summed[b])).unwrap_or(0);
    let (mut w, mut x) = (0.0, 0.0);
    for j in best.saturating_sub(2)..=(best + 2).min(hist.len() - 1) {
        w += hist[j];
        x += hist[j] * (j as f64 - bins as f64);
    }
    let offset_ppm = if w > 0.0 { x / w } else { 0.0 };

    // the profile along the scans
    let reach = (settings.half_range / step).ceil() as i64;
    let first = apex - reach;
    let len = (2 * reach + 1) as usize;
    let mut profile = vec![0.0; len];
    let mut events = vec![0u32; len];
    for (k, &e) in expected.iter().enumerate() {
        let c = e + offset_ppm * per_ppm[k];
        let half = settings.ppm * per_ppm[k];
        frame.each(c - half, c + half, first, first + len as i64 - 1, |_, s, intensity| {
            profile[(s - first) as usize] += intensity;
            events[(s - first) as usize] += 1;
        });
    }
    let mut out = fit_profile(p, first, step, &profile, &events, scale, settings);
    out.offset_ppm = offset_ppm;
    out
}

/// The Gaussian of the peak that holds the recorded apex, in the profile
/// over scans `first..first + profile.len()`
fn fit_profile(
    p: &Recorded,
    first: i64,
    step: f64,
    profile: &[f64],
    events: &[u32],
    scale: &Scale,
    settings: &Settings,
) -> Measured {
    let mut out = Measured::default();
    let len = profile.len();
    let sigma_smooth = settings.smooth / step;
    let smooth = gaussian_smooth(profile, sigma_smooth);
    let mut apex = ((p.scan - first as f64).round().max(0.0) as usize).min(len - 1);
    loop {
        let left = if apex > 0 { smooth[apex - 1] } else { f64::MIN };
        let right = if apex + 1 < len { smooth[apex + 1] } else { f64::MIN };
        if left > smooth[apex] && left >= right {
            apex -= 1;
        } else if right > smooth[apex] {
            apex += 1;
        } else {
            break;
        }
    }
    let height = smooth[apex];
    if !(height > 0.0) {
        return out;
    }
    let lo = extent(&smooth, apex, -1, 0.1 * height, height);
    let hi = extent(&smooth, apex, 1, 0.1 * height, height);
    let points: Vec<(f64, f64)> = (lo..=hi).map(|i| (i as f64, smooth[i])).collect();
    let Some((_, centre, fitted)) = gaussian_fit(&points) else { return out };
    // the smoothing's variance out of the fitted one
    let sigma = (fitted * fitted - sigma_smooth * sigma_smooth).max(0.0).sqrt();
    if !(sigma > 0.25) || centre < lo as f64 - 1.0 || centre > hi as f64 + 1.0 {
        return out;
    }
    out.centre = first as f64 + centre;
    out.sigma = sigma;
    out.apex_shift = out.centre - p.scan;
    let from = (centre - settings.sigmas * sigma).ceil().max(0.0) as usize;
    let to = ((centre + settings.sigmas * sigma).floor().max(0.0) as usize).min(len - 1);
    out.events = if from <= to { events[from..=to].iter().sum() } else { 0 };
    if out.events < settings.min_events {
        return out;
    }
    let im = |scan: f64| scale.one_over_k0(p.parent, scan);
    let half = 0.5 * FWHM_SIGMAS * sigma;
    // 1/K0 falls as the scan number rises: the lower 1/K0 is on the right
    out.peak = Some(MobilityPeak {
        start: im(out.centre + settings.sigmas * sigma) as f32,
        end: im(out.centre - settings.sigmas * sigma) as f32,
        fwhm: (im(out.centre - half) - im(out.centre + half)) as f32,
    });
    out
}

#[cfg(test)]
mod test {
    use super::*;

    #[test]
    fn extent_stops_at_the_level_or_a_valley() {
        let p = [0.0, 2.0, 6.0, 10.0, 6.0, 2.0, 0.0];
        assert_eq!(extent(&p, 3, -1, 1.0, 10.0), 1);
        assert_eq!(extent(&p, 3, 1, 1.0, 10.0), 5);
        // a neighbouring peak: the valley at 4 (3) is the bound before 10% is reached
        let q = [0.0, 0.0, 10.0, 6.0, 3.0, 9.0, 9.0, 0.0];
        assert_eq!(extent(&q, 2, 1, 1.0, 10.0), 4);
        assert_eq!(extent(&[10.0, 8.0], 0, 1, 1.0, 10.0), 1);
    }

    #[test]
    fn gaussian_fit_recovers_a_gaussian() {
        let points: Vec<(f64, f64)> =
            (0..40).map(|i| (i as f64, 500.0 * (-((i as f64 - 17.3).powi(2)) / (2.0 * 4.2 * 4.2)).exp())).collect();
        let (h, c, s) = gaussian_fit(&points).unwrap();
        assert!((h - 500.0).abs() < 1e-6 && (c - 17.3).abs() < 1e-9 && (s - 4.2).abs() < 1e-9, "{h} {c} {s}");
        // with noise: still close
        let noisy: Vec<(f64, f64)> = points
            .iter()
            .enumerate()
            .map(|(i, &(x, y))| (x, y * (1.0 + 0.08 * ((i * 7919) % 13) as f64 / 13.0 - 0.04)))
            .collect();
        let (_, c, s) = gaussian_fit(&noisy).unwrap();
        assert!((c - 17.3).abs() < 0.2 && (s - 4.2).abs() < 0.2, "{c} {s}");
        // not a peak
        assert!(gaussian_fit(&[(0.0, 1.0), (1.0, 2.0), (2.0, 4.0)]).is_none());
    }

    #[test]
    fn solve3_solves() {
        let x = solve3([[2.0, 1.0, 0.0], [1.0, 3.0, 1.0], [0.0, 1.0, 4.0]], [3.0, 5.0, 5.0]).unwrap();
        assert!((x[0] - 1.0).abs() < 1e-12 && (x[1] - 1.0).abs() < 1e-12 && (x[2] - 1.0).abs() < 1e-12);
    }

    /// A Gaussian peak of ion hits on a linear 1/K0 scale: the fit gives its
    /// centre, FWHM and start/end, with the smoothing taken out
    #[test]
    fn fits_a_sampled_peak() {
        let linear = Scan2ImConverter::Uncalibrated(Default::default());
        let model = crate::tims_calibration::MobilityModel::new([
            1.0,
            1509.0,
            187.64779662120463,
            78.53435821105788,
            32.72727272727273,
            1.0,
            -0.007497305527082165,
            135.44099330647055,
            13.4184398563705,
            1708.689491089318,
        ]);
        let calibration = crate::tims_calibration::MobilityCalibration::single(model);
        let scale = Scale { calibration: Some(&calibration), linear: &linear };
        let p = Recorded { id: 1, mono: Some((800.0, 3)), largest: 800.0, scan: 702.0, parent: 1 };
        // sigma 9 scans around scan 700, 100 counts at the top, one hit per count of 10
        let first = 600i64;
        let profile: Vec<f64> =
            (0..201).map(|i| (100.0 * (-((first + i - 700) as f64).powi(2) / (2.0 * 81.0)).exp()).round()).collect();
        let events: Vec<u32> = profile.iter().map(|&v| (v / 10.0) as u32).collect();
        let step = (model.one_over_k0(702.0) - model.one_over_k0(703.0)).abs();
        let m = fit_profile(&p, first, step, &profile, &events, &scale, &Settings::default());
        assert!((m.centre - 700.0).abs() < 0.05 && (m.sigma - 9.0).abs() < 0.05, "{} {}", m.centre, m.sigma);
        let peak = m.peak.unwrap();
        let fwhm = model.one_over_k0(700.0 - 1.1774 * 9.0) - model.one_over_k0(700.0 + 1.1774 * 9.0);
        assert!((peak.fwhm as f64 - fwhm).abs() < 1e-4, "{} {fwhm}", peak.fwhm);
        assert!((peak.start as f64 - model.one_over_k0(718.0)).abs() < 1e-4);
        assert!((peak.end as f64 - model.one_over_k0(682.0)).abs() < 1e-4);
        // too few hits: no width
        let thin: Vec<u32> = events.iter().map(|&e| e.min(1) * (e > 8) as u32).collect();
        assert!(fit_profile(&p, first, step, &profile, &thin, &scale, &Settings::default()).peak.is_none());
    }

    fn q(v: &mut [f64], p: f64) -> f64 {
        if v.is_empty() {
            return f64::NAN;
        }
        v.sort_by(|a, b| a.total_cmp(b));
        v[((v.len() - 1) as f64 * p).round() as usize]
    }

    /// `XNOVA_TDF=<run>.d cargo test --release -p sage-cloudpath mobility_peaks -- --ignored --nocapture`
    #[test]
    #[ignore]
    fn real_run() {
        let path = std::path::PathBuf::from(std::env::var("XNOVA_TDF").expect("set XNOVA_TDF"));
        let calibration =
            crate::tims_calibration::for_path(&path, crate::tims_calibration::MobilityScale::Calibrated);
        let mz = crate::tof_calibration::for_path(&path, crate::tof_calibration::MzScale::Calibrated).unwrap();
        let recorded = recorded_precursors(&path.join("analysis.tdf")).unwrap();
        let charge: HashMap<usize, Option<u8>> = recorded.iter().map(|p| (p.id, p.mono.map(|m| m.1))).collect();
        let tdf_intensity: HashMap<usize, f64> = {
            let con = Connection::open_with_flags(path.join("analysis.tdf"), OpenFlags::SQLITE_OPEN_READ_ONLY).unwrap();
            let mut stmt = con.prepare("SELECT Id, Intensity FROM Precursors").unwrap();
            let rows = stmt
                .query_map([], |r| Ok((r.get::<_, i64>(0)? as usize, r.get::<_, Option<f64>>(1)?.unwrap_or(0.0))))
                .unwrap();
            rows.map(|r| r.unwrap()).collect()
        };
        {
            // where the time goes: decoding the parent frames, and indexing them
            let folder = path.to_string_lossy().to_string();
            let reader = TdfFrameReader::new(folder.as_str()).unwrap();
            let mut parents: Vec<usize> = recorded.iter().map(|p| p.parent).collect();
            parents.sort_unstable();
            parents.dedup();
            let t = std::time::Instant::now();
            let peaks: usize = parents.par_iter().map(|&f| reader.get_frame(f).map(|f| f.len()).unwrap_or(0)).sum();
            println!("decode {} frames ({peaks} peaks): {:.1} s", parents.len(), t.elapsed().as_secs_f64());
            let t = std::time::Instant::now();
            let n: usize =
                parents.par_iter().map(|&f| reader.get_frame(f).map(|f| Ms1Frame::new(&f).tof.len()).unwrap_or(0)).sum();
            println!("decode + index: {:.1} s ({n})", t.elapsed().as_secs_f64());
        }
        let t = std::time::Instant::now();
        let m = measure(&path, calibration.as_deref(), &mz, &Settings::default()).unwrap();
        println!("{} precursors in {:.1} s", m.len(), t.elapsed().as_secs_f64());
        let with = m.values().filter(|x| x.peak.is_some()).count();
        println!("  with a width: {with} ({:.1}%)", 100.0 * with as f64 / m.len() as f64);
        let mut sh: Vec<f64> = m.values().filter(|x| x.peak.is_some()).map(|x| x.apex_shift).collect();
        println!("  fitted centre - recorded apex, scans: p5 {:.1} median {:.1} p95 {:.1}", q(&mut sh, 0.05), q(&mut sh, 0.5), q(&mut sh, 0.95));
        let mut off: Vec<f64> = m.values().filter(|x| x.peak.is_some()).map(|x| x.offset_ppm).collect();
        println!("  m/z centring, ppm: p5 {:.1} median {:.1} p95 {:.1}", q(&mut off, 0.05), q(&mut off, 0.5), q(&mut off, 0.95));
        let by_id: HashMap<usize, &Recorded> = recorded.iter().map(|p| (p.id, p)).collect();
        let inside = m
            .iter()
            .filter_map(|(id, x)| Some((x.peak?, by_id[id])))
            .filter(|(peak, p)| {
                let im = calibration.as_ref().unwrap().frame(p.parent).one_over_k0(p.scan) as f32;
                peak.start <= im && im <= peak.end
            })
            .count();
        println!("  recorded apex between start and end: {inside} of {with}");
        for zs in [vec![None], vec![Some(1)], vec![Some(2)], vec![Some(3), Some(4), Some(5), Some(6), Some(7), Some(8)]] {
            for (a, b) in [(0.0, 2000.0), (2000.0, 5000.0), (5000.0, 20000.0), (20000.0, 1e12)] {
                let sel: Vec<&Measured> = m
                    .iter()
                    .filter(|(id, _)| zs.contains(&charge[id]) && (a..b).contains(&tdf_intensity[id]))
                    .map(|(_, x)| x)
                    .collect();
                let n = sel.len();
                let mut f: Vec<f64> = sel.iter().filter_map(|x| x.peak.map(|p| p.fwhm as f64)).collect();
                let mut ev: Vec<f64> = sel.iter().filter(|x| x.peak.is_some()).map(|x| x.events as f64).collect();
                println!(
                    "  z {:?} intensity {a}-{b}: {} of {n} with width; FWHM p10 {:.4} median {:.4} p90 {:.4}; hits median {:.0}",
                    zs[0],
                    f.len(),
                    q(&mut f, 0.1),
                    q(&mut f, 0.5),
                    q(&mut f, 0.9),
                    q(&mut ev, 0.5)
                );
            }
        }
    }
}
