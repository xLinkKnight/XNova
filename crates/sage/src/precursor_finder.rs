//! Precursors re-determined from the MS1 scan of an MS2 spectrum.
//!
//! The instrument records one precursor per MS2 scan, picked while it
//! acquires. For heavy, highly charged ions, crosslinked peptides above all,
//! that pick is often off: the monoisotopic peak is small and the instrument
//! takes the second or third isotope peak, the charge is wrong or missing, or
//! another precursor isolated with the chosen one is what fragmented. On two
//! HEK293T BS3 runs (Cao et al. 2026), 29% of pLink 3's crosslink-spectrum
//! matches used such a precursor, found by its pParse, and none of them can be
//! found from the instrument's.
//!
//! [`PrecursorFinder`] takes the MS1 peaks inside the isolation window, with
//! room for an envelope's peaks outside it, follows the isotope envelope of
//! each strong peak at each charge, and scores the envelope against the
//! averagine isotope pattern of its mass with its monoisotopic peak at each
//! place it could be, which gives the monoisotopic m/z even when that peak is
//! too small to see. The envelopes that fit and hold enough of the window's
//! intensity are the precursors to search besides the instrument's.

use crate::mass::{Tolerance, PROTON};
use crate::spectrum::{Precursor, RawSpectrum};

/// Mass between neighbouring isotope peaks of a peptide: mostly 13C, some
/// 15N, 2H and 18O
pub const ISOTOPE_SPACING: f32 = 1.002_868_6;

/// Expected +1 Da isotopes (13C, 15N, 2H, 17O, 33S) per Da of averagine,
/// C4.9384 H7.7583 N1.3577 O1.4773 S0.0417 per 111.1254 Da (Senko et al.,
/// J. Am. Soc. Mass Spectrom. 1995)
const PLUS_ONE_PER_DA: f64 = 5.4138e-4;
/// Expected +2 Da isotopes (18O, 34S) per Da of averagine
const PLUS_TWO_PER_DA: f64 = 4.4255e-5;

/// The relative intensities of the first `n` isotope peaks of an averagine
/// peptide of neutral `mass`: the heavy atoms of each kind are Poisson
/// counts. The largest is 1.
pub fn averagine(mass: f32, n: usize) -> Vec<f32> {
    if n == 0 {
        return Vec::new();
    }
    let poisson = |lambda: f64| {
        let mut p = vec![0f64; n];
        p[0] = (-lambda).exp();
        for k in 1..n {
            p[k] = p[k - 1] * lambda / k as f64;
        }
        p
    };
    let mass = mass.max(0.0) as f64;
    let (one, two) = (poisson(PLUS_ONE_PER_DA * mass), poisson(PLUS_TWO_PER_DA * mass));
    let mut out = vec![0f64; n];
    for (j, &w) in two.iter().enumerate().take_while(|&(j, _)| 2 * j < n) {
        for k in 0..n - 2 * j {
            out[k + 2 * j] += w * one[k];
        }
    }
    let top = out.iter().copied().fold(0.0, f64::max);
    out.into_iter().map(|x| if top > 0.0 { (x / top) as f32 } else { 0.0 }).collect()
}

/// The 1/K0 band of each charge in one run, to rule out charges for the
/// precursors the instrument gave none (Bruker timsTOF).
///
/// At a given m/z, peptides of one charge lie in a band of ion mobility, and
/// higher charges sit lower up to about 3+ (3+ to 5+ overlap). Each band is the
/// median and robust spread (1.4826 x the median absolute deviation) of the
/// 1/K0 of the precursors with a recorded charge, per 50 Th of m/z. A charge
/// is ruled out only where its band has at least 20 precursors and the 1/K0
/// lies more than three spreads from it; anywhere else it stays. On three Pol
/// II DSSO runs (timsTOF SCP) this ruled 2+ out for 47-74% of the precursors
/// without a charge, and never left 2+ alone.
#[derive(Clone, Debug, Default)]
pub struct MobilityBands {
    bands: std::collections::HashMap<(i32, u8), (f32, f32)>,
}

impl MobilityBands {
    /// Width of the m/z bins (Th)
    pub const BIN: f32 = 50.0;
    /// Precursors a band needs in a bin
    pub const MIN_BAND: usize = 20;
    /// Least spread of a band (1/K0, about six TIMS scans)
    pub const MIN_SPREAD: f32 = 0.003;

    fn bin(mz: f32) -> i32 {
        (mz / Self::BIN).floor() as i32
    }

    /// The bands of `points`: (m/z, 1/K0, charge) of precursors with a recorded charge
    pub fn fit(points: impl IntoIterator<Item = (f32, f32, u8)>) -> Self {
        let median = |v: &[f32]| if v.len() % 2 == 1 { v[v.len() / 2] } else { (v[v.len() / 2 - 1] + v[v.len() / 2]) / 2.0 };
        let mut by: std::collections::HashMap<(i32, u8), Vec<f32>> = std::collections::HashMap::new();
        for (mz, im, z) in points {
            if mz.is_finite() && mz > 0.0 && im.is_finite() && im > 0.0 {
                by.entry((Self::bin(mz), z)).or_default().push(im);
            }
        }
        let bands = by
            .into_iter()
            .filter(|(_, v)| v.len() >= Self::MIN_BAND)
            .map(|(key, mut v)| {
                v.sort_by(f32::total_cmp);
                let mid = median(&v);
                let mut dev: Vec<f32> = v.iter().map(|x| (x - mid).abs()).collect();
                dev.sort_by(f32::total_cmp);
                (key, (mid, (1.4826 * median(&dev)).max(Self::MIN_SPREAD)))
            })
            .collect();
        Self { bands }
    }

    pub fn is_empty(&self) -> bool {
        self.bands.is_empty()
    }

    /// Can a precursor at `mz` with 1/K0 `im` have charge `z`?
    pub fn allows(&self, mz: f32, im: f32, z: u8) -> bool {
        match self.bands.get(&(Self::bin(mz), z)) {
            Some(&(mid, spread)) => (im - mid).abs() <= 3.0 * spread,
            None => true,
        }
    }

    /// The charges of `charges` it allows, as a bit mask (bit `z` for charge `z`)
    pub fn mask(&self, mz: f32, im: f32, charges: std::ops::RangeInclusive<u8>) -> u32 {
        charges.filter(|&z| z < 32 && self.allows(mz, im, z)).fold(0, |m, z| m | 1 << z)
    }
}

fn cosine(a: &[f32], b: &[f32]) -> f32 {
    let (mut ab, mut aa, mut bb) = (0f64, 0f64, 0f64);
    for (&x, &y) in a.iter().zip(b) {
        ab += x as f64 * y as f64;
        aa += x as f64 * x as f64;
        bb += y as f64 * y as f64;
    }
    if aa == 0.0 || bb == 0.0 {
        0.0
    } else {
        (ab / (aa.sqrt() * bb.sqrt())) as f32
    }
}

/// An isotope envelope in an MS1 scan
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Envelope {
    /// m/z of its monoisotopic peak, where it is or, when too small to see,
    /// where it would be
    pub mono_mz: f32,
    pub charge: u8,
    /// Cosine between its peaks' intensities and the averagine pattern
    pub similarity: f32,
    /// Its peaks' summed intensity inside the isolation window
    pub intensity: f32,
    /// Peaks seen
    pub peaks: usize,
}

impl Envelope {
    /// Neutral monoisotopic mass
    pub fn mass(&self) -> f32 {
        (self.mono_mz - PROTON) * self.charge as f32
    }
}

/// Finds the precursors of an MS2 spectrum in its MS1 scan (see the module)
#[derive(Clone, Debug)]
pub struct PrecursorFinder {
    /// m/z tolerance between an envelope's peaks, ppm
    pub tolerance_ppm: f32,
    pub min_charge: u8,
    pub max_charge: u8,
    /// Fewest peaks an envelope needs
    pub min_peaks: usize,
    /// Lowest cosine to the averagine pattern
    pub min_similarity: f32,
    /// Least intensity inside the isolation window, as a share of the
    /// strongest envelope's there
    pub min_share: f32,
    /// Most precursors found per MS2 spectrum besides the instrument's
    pub max_added: usize,
    /// Half the isolation window when the file records none, m/z
    pub default_half_width: f32,
    /// Peaks of the isolation window to start envelopes from, the strongest first
    pub max_seeds: usize,
    /// A second place for an envelope's monoisotopic peak whose fit is
    /// within this cosine of the best is kept too: for heavy ions the first
    /// peaks are small, and which one is monoisotopic is often a near thing
    pub alt_similarity: f32,
    /// Ion mobility data (Bruker timsTOF): only MS1 peaks whose 1/K0 is within
    /// this share of the precursor's are used, so an envelope's peaks share
    /// its mobility and ions isolated at other mobilities stay out
    pub mobility_tolerance: f32,
    /// Ion mobility data: only the envelopes of the precursor's own ion (its
    /// m/z on one of their isotope peaks), see [`Self::added`]
    pub own_ion_only_with_mobility: bool,
}

impl Default for PrecursorFinder {
    fn default() -> Self {
        Self {
            tolerance_ppm: 10.0,
            min_charge: 2,
            max_charge: 8,
            min_peaks: 3,
            min_similarity: 0.85,
            min_share: 0.2,
            max_added: 3,
            default_half_width: 1.0,
            max_seeds: 12,
            alt_similarity: 0.05,
            mobility_tolerance: 0.025,
            own_ion_only_with_mobility: true,
        }
    }
}

/// Isotope peaks an envelope may be followed for on either side of its seed
const MAX_STEPS: usize = 16;
/// Missing monoisotopic peaks allowed before the first one seen
const MAX_MISSING: usize = 2;

impl PrecursorFinder {
    /// The m/z range the instrument isolated for `precursor`: centred on its
    /// isolation target (else its m/z), as wide as its isolation window
    pub fn window(&self, precursor: &Precursor) -> (f32, f32) {
        let half = match precursor.isolation_window {
            Some(Tolerance::Da(lo, hi)) if hi > lo => (hi - lo) / 2.0,
            _ => self.default_half_width,
        };
        let centre = precursor.isolation_target.unwrap_or(precursor.mz);
        (centre - half, centre + half)
    }

    /// Is `precursor` the ion of envelope `e`: its m/z on one of the
    /// envelope's isotope peaks (within twice the tolerance, as the
    /// instrument and XNova centroid apart), at the envelope's charge when it
    /// has one?
    pub fn same_ion(&self, e: &Envelope, precursor: &Precursor) -> bool {
        if precursor.charge.is_some_and(|z| z != e.charge) || e.charge == 0 {
            return false;
        }
        let step = ISOTOPE_SPACING / e.charge as f32;
        let k = ((precursor.mz - e.mono_mz) / step).round();
        k >= 0.0 && k <= MAX_STEPS as f32 && (precursor.mz - e.mono_mz - k * step).abs() <= 2.0 * precursor.mz * self.tolerance_ppm * 1e-6
    }

    /// How far outside the isolation window an envelope seeded inside it may reach
    fn reach(&self) -> f32 {
        (MAX_STEPS + MAX_MISSING) as f32 * ISOTOPE_SPACING / self.min_charge.max(1) as f32
    }

    /// The peaks of `scans` around `window` as one list sorted by m/z: peaks of
    /// different scans within the tolerance of each other are one peak, at
    /// their intensity-weighted m/z with their intensities summed. Each scan
    /// must be centroided and sorted by m/z.
    pub fn merge(&self, scans: &[&RawSpectrum], window: (f32, f32)) -> (Vec<f32>, Vec<f32>) {
        self.merge_at(scans, window, None)
    }

    /// As [`Self::merge`], with only the peaks whose 1/K0 lies in `mobility`
    /// (lowest, highest) from scans that record each peak's mobility
    pub fn merge_at(&self, scans: &[&RawSpectrum], window: (f32, f32), mobility: Option<(f32, f32)>) -> (Vec<f32>, Vec<f32>) {
        let (lo, hi) = (window.0 - self.reach(), window.1 + self.reach());
        let mut peaks: Vec<(f32, f32)> = Vec::new();
        for scan in scans {
            if scan.mz.len() != scan.intensity.len() {
                continue;
            }
            let start = scan.mz.partition_point(|&x| x < lo);
            let end = scan.mz.partition_point(|&x| x <= hi);
            let ims = scan.mobility.as_deref().filter(|m| m.len() == scan.mz.len());
            peaks.extend(
                (start..end.max(start))
                    .filter(|&i| match (mobility, ims) {
                        (Some((a, b)), Some(ims)) => ims[i] >= a && ims[i] <= b,
                        _ => true,
                    })
                    .map(|i| (scan.mz[i], scan.intensity[i])),
            );
        }
        peaks.sort_by(|a, b| a.0.total_cmp(&b.0));
        let (mut mz, mut intensity): (Vec<f32>, Vec<f32>) = (Vec::new(), Vec::new());
        for (m, i) in peaks {
            match (mz.last_mut(), intensity.last_mut()) {
                (Some(last), Some(sum)) if scans.len() > 1 && m - *last <= m * self.tolerance_ppm * 1e-6 => {
                    let total = *sum + i;
                    if total > 0.0 {
                        *last = (*last * *sum + m * i) / total;
                    }
                    *sum = total;
                }
                _ => {
                    mz.push(m);
                    intensity.push(i);
                }
            }
        }
        (mz, intensity)
    }

    /// The isotope envelopes of the peaks `mz` / `intensity` (centroids
    /// sorted by m/z, as [`Self::merge`] gives them) with peaks inside
    /// `window`, the strongest (intensity in the window x similarity) first,
    /// those below `min_share` of the strongest left out
    pub fn envelopes(&self, mz: &[f32], intensity: &[f32], window: (f32, f32)) -> Vec<Envelope> {
        let (lo, hi) = window;
        if mz.len() != intensity.len() || mz.is_empty() || hi <= lo {
            return Vec::new();
        }
        let reach = self.reach();
        let start = mz.partition_point(|&x| x < lo - reach);
        let end = mz.partition_point(|&x| x <= hi + reach);
        if start >= end {
            return Vec::new();
        }
        let (mz, intensity) = (&mz[start..end], &intensity[start..end]);
        // the strongest peak within tolerance of `target`
        let find = |target: f32| -> Option<usize> {
            let tol = target * self.tolerance_ppm * 1e-6;
            let a = mz.partition_point(|&x| x < target - tol);
            let b = mz.partition_point(|&x| x <= target + tol);
            (a..b).max_by(|&i, &j| intensity[i].total_cmp(&intensity[j]))
        };
        let mut seeds: Vec<usize> = (0..mz.len()).filter(|&i| mz[i] >= lo && mz[i] <= hi && intensity[i] > 0.0).collect();
        seeds.sort_by(|&a, &b| intensity[b].total_cmp(&intensity[a]));
        seeds.truncate(self.max_seeds);

        // each envelope with the peaks it was followed through
        let mut found: Vec<(Envelope, Vec<usize>)> = Vec::new();
        for charge in self.min_charge.max(1)..=self.max_charge {
            let step = ISOTOPE_SPACING / charge as f32;
            let mut used = vec![false; mz.len()];
            for &seed in &seeds {
                if used[seed] {
                    continue;
                }
                // follow the envelope down and up from the seed, peak by peak,
                // through no peak an envelope of this charge already holds
                let mut series = vec![seed];
                let mut at = mz[seed];
                while series.len() <= MAX_STEPS {
                    match find(at - step) {
                        Some(i) if !series.contains(&i) && !used[i] => {
                            series.insert(0, i);
                            at = mz[i];
                        }
                        _ => break,
                    }
                }
                at = mz[seed];
                for _ in 0..MAX_STEPS {
                    match find(at + step) {
                        Some(i) if !series.contains(&i) && !used[i] => {
                            series.push(i);
                            at = mz[i];
                        }
                        _ => break,
                    }
                }
                if series.len() < self.min_peaks {
                    continue;
                }
                let observed: Vec<f32> = series.iter().map(|&i| intensity[i]).collect();
                // the monoisotopic peak: the first seen, one or two before it
                // too small to see, or the second seen (the first an interfering peak)
                let mut fits: Vec<(f32, f32, usize)> = Vec::new(); // (similarity, mono m/z, peaks used)
                for skip in 0..=1usize {
                    if observed.len() - skip < self.min_peaks {
                        continue;
                    }
                    let seen = &observed[skip..];
                    let first = mz[series[skip]];
                    for missing in 0..=MAX_MISSING {
                        let mono = first - missing as f32 * step;
                        let theory = averagine((mono - PROTON) * charge as f32, missing + seen.len());
                        let mut obs = vec![0.0; missing];
                        obs.extend_from_slice(seen);
                        fits.push((cosine(&obs, &theory), mono, seen.len()));
                    }
                }
                // best first; of equal fits the first tried
                fits.sort_by(|a, b| b.0.total_cmp(&a.0));
                let Some(&(similarity, mono_mz, peaks)) = fits.first() else { continue };
                if similarity < self.min_similarity {
                    continue;
                }
                let inside: f32 = series.iter().filter(|&&i| mz[i] >= lo && mz[i] <= hi).map(|&i| intensity[i]).sum();
                if inside <= 0.0 {
                    continue;
                }
                for &i in &series {
                    used[i] = true;
                }
                found.push((Envelope { mono_mz, charge, similarity, intensity: inside, peaks }, series.clone()));
                // a near-equal fit with the monoisotopic peak elsewhere
                if let Some(&(s, mono, n)) = fits
                    .iter()
                    .skip(1)
                    .find(|f| similarity - f.0 <= self.alt_similarity && (f.1 - mono_mz).abs() > 0.5 * step)
                {
                    found.push((Envelope { mono_mz: mono, charge, similarity: s, intensity: inside, peaks: n }, series));
                }
            }
        }

        // a charge followed through every other (third, ...) peak of an
        // envelope of a multiple of it is that envelope read too low: drop it
        // when the higher charge holds its peaks and more
        found.sort_by(|a, b| b.0.charge.cmp(&a.0.charge).then(b.0.similarity.total_cmp(&a.0.similarity)));
        let mut kept: Vec<(Envelope, Vec<usize>)> = Vec::new();
        for (e, series) in found {
            let shadowed = kept.iter().any(|(k, held)| {
                k.charge != e.charge
                    && k.charge % e.charge == 0
                    && held.len() > series.len()
                    && series.iter().filter(|i| held.contains(i)).count() * 2 >= series.len()
            });
            if !shadowed {
                kept.push((e, series));
            }
        }
        let mut kept: Vec<Envelope> = kept.into_iter().map(|(e, _)| e).collect();
        let score = |e: &Envelope| e.intensity * e.similarity;
        kept.sort_by(|a, b| score(b).total_cmp(&score(a)));
        // one envelope per monoisotopic m/z and charge, the strongest
        let mut unique: Vec<Envelope> = Vec::with_capacity(kept.len());
        for e in kept {
            if !unique.iter().any(|u| u.charge == e.charge && (u.mono_mz - e.mono_mz).abs() <= e.mono_mz * self.tolerance_ppm * 1e-6) {
                unique.push(e);
            }
        }
        let mut kept = unique;
        if let Some(top) = kept.first().map(score) {
            kept.retain(|e| score(e) >= self.min_share * top);
        }
        kept
    }

    /// Precursors to search besides the instrument's `precursor`: the
    /// envelopes of [`Self::envelopes`] in its isolation window, in the MS1
    /// `scans` around its MS2 scan merged (the one it was chosen from and the
    /// next: within a cycle the next is often the nearer in time, and an ion
    /// still rising shows there first), other than its own (the same
    /// monoisotopic mass and charge), at most `max_added`. With ion mobility
    /// (the precursor's 1/K0 and each MS1 peak's), only the peaks within
    /// `mobility_tolerance` of the precursor's mobility.
    pub fn added(&self, scans: &[&RawSpectrum], precursor: &Precursor) -> Vec<Precursor> {
        let window = self.window(precursor);
        let own = |e: &Envelope| match precursor.charge {
            Some(z) => {
                let mass = (precursor.mz - PROTON) * z as f32;
                z == e.charge && (e.mass() - mass).abs() <= mass * self.tolerance_ppm * 1e-6
            }
            None => false,
        };
        let mobility = precursor
            .inverse_ion_mobility
            .filter(|&im| im > 0.0)
            .map(|im| (im * (1.0 - self.mobility_tolerance), im * (1.0 + self.mobility_tolerance)));
        // With ion mobility, the precursor's own ion only: its isolation in
        // mobility as well as m/z leaves few other ions to co-fragment, and on
        // Pol II DSSO timsTOF runs the other envelopes, 78% of those found,
        // pushed the FDR thresholds up so far that the crosslinks at 1% fell
        // from 1,206 to 361
        let own_ion_only =
            self.own_ion_only_with_mobility && mobility.is_some() && scans.iter().any(|s| s.mobility.is_some());
        let (mz, intensity) = self.merge_at(scans, window, mobility);
        let mut kept: Vec<Envelope> = Vec::new();
        for e in self.envelopes(&mz, &intensity, window) {
            let again = kept.iter().any(|k| k.charge == e.charge && (k.mono_mz - e.mono_mz).abs() <= e.mono_mz * 1e-7);
            if !own(&e) && !again && (!own_ion_only || self.same_ion(&e, precursor)) {
                kept.push(e);
            }
            if kept.len() >= self.max_added {
                break;
            }
        }
        kept.into_iter()
            .map(|e| Precursor {
                mz: e.mono_mz,
                intensity: Some(e.intensity),
                charge: Some(e.charge),
                spectrum_ref: precursor.spectrum_ref.clone(),
                isolation_window: precursor.isolation_window,
                inverse_ion_mobility: precursor.inverse_ion_mobility,
                isolation_target: precursor.isolation_target,
                allowed_charges: None,
                // measured for the recorded ion, not this one
                mobility_peak: None,
            })
            .collect()
    }
}

#[cfg(test)]
mod test {
    use super::*;

    #[test]
    fn mobility_bands_rule_out_far_charges_only() {
        // m/z 700-750: 2+ around 1.00, 3+ around 0.90 (1/K0), 30 precursors each
        let mut points = Vec::new();
        for i in 0..30 {
            let jitter = (i % 5) as f32 * 0.002 - 0.004;
            points.push((710.0 + i as f32, 1.00 + jitter, 2u8));
            points.push((712.0 + i as f32, 0.90 + jitter, 3u8));
        }
        // too few 4+ for a band
        points.extend((0..5).map(|i| (720.0 + i as f32, 0.95, 4u8)));
        let bands = MobilityBands::fit(points);
        assert!(!bands.is_empty());
        assert!(bands.allows(730.0, 1.001, 2) && !bands.allows(730.0, 1.001, 3), "in the 2+ band only");
        assert!(bands.allows(730.0, 1.001, 4), "4+ has no band here: not ruled out");
        assert!(bands.allows(830.0, 1.001, 3), "no band in this bin at all");
        // charges 2 to 6 at 0.90: 2+ out, the rest stay
        assert_eq!(bands.mask(730.0, 0.90, 2..=6), (1 << 3) | (1 << 4) | (1 << 5) | (1 << 6));
    }

    /// An MS1 scan with the averagine envelope of each `(mass, charge,
    /// height)`, from its monoisotopic peak, peaks below 2% of the tallest
    /// left out
    fn ms1(envelopes: &[(f32, u8, f32)], extra: &[(f32, f32)]) -> RawSpectrum {
        let mut peaks: Vec<(f32, f32)> = extra.to_vec();
        for &(mass, z, height) in envelopes {
            for (k, rel) in averagine(mass, 14).into_iter().enumerate() {
                if rel >= 0.02 {
                    peaks.push((mass / z as f32 + PROTON + k as f32 * ISOTOPE_SPACING / z as f32, rel * height));
                }
            }
        }
        peaks.sort_by(|a, b| a.0.total_cmp(&b.0));
        RawSpectrum {
            ms_level: 1,
            mz: peaks.iter().map(|p| p.0).collect(),
            intensity: peaks.iter().map(|p| p.1).collect(),
            ..Default::default()
        }
    }

    fn precursor(mz: f32, charge: Option<u8>, target: Option<f32>) -> Precursor {
        Precursor {
            mz,
            charge,
            isolation_window: Some(Tolerance::Da(-0.7, 0.7)),
            isolation_target: target,
            ..Default::default()
        }
    }

    #[test]
    fn ion_mobility_keeps_other_ions_out() {
        // 4+ ions isolated together: 3,000 Da at 1/K0 0.95, a stronger 3,002.5 Da at 1.10, and
        // 3,001.3 Da at the same 0.95 (another ion, though it shares the mobility)
        let mut peaks: Vec<(f32, f32, f32)> = Vec::new();
        for (mass, height, im) in [(3000.0f32, 1e6f32, 0.95f32), (3002.5, 2e6, 1.10), (3001.3, 0.8e6, 0.95)] {
            for (k, rel) in averagine(mass, 14).into_iter().enumerate() {
                if rel >= 0.02 {
                    peaks.push((mass / 4.0 + PROTON + k as f32 * ISOTOPE_SPACING / 4.0, rel * height, im));
                }
            }
        }
        peaks.sort_by(|a, b| a.0.total_cmp(&b.0));
        let scan = RawSpectrum {
            ms_level: 1,
            mz: peaks.iter().map(|p| p.0).collect(),
            intensity: peaks.iter().map(|p| p.1).collect(),
            mobility: Some(peaks.iter().map(|p| p.2).collect()),
            ..Default::default()
        };
        // a Bruker precursor without a charge, at the first ion's mobility
        let mut p = Precursor {
            mz: 3000.0 / 4.0 + PROTON + ISOTOPE_SPACING / 4.0,
            isolation_window: Some(Tolerance::Da(-1.5, 1.5)),
            inverse_ion_mobility: Some(0.95),
            ..Default::default()
        };
        let finder = PrecursorFinder::default();
        let masses = |added: Vec<Precursor>| -> Vec<(f32, u8)> {
            added.iter().map(|q| ((q.mz - PROTON) * q.charge.unwrap() as f32, q.charge.unwrap())).collect()
        };
        // with mobility: only its own ion (its m/z on one of the envelope's peaks)
        let at_its_mobility = masses(finder.added(&[&scan], &p));
        assert_eq!(at_its_mobility.len(), 1, "{at_its_mobility:?}");
        assert_eq!(at_its_mobility[0].1, 4);
        assert!((at_its_mobility[0].0 - 3000.0).abs() < 0.02, "{at_its_mobility:?}");
        // without mobility both ions are there, the stronger first
        p.inverse_ion_mobility = None;
        let all = masses(finder.added(&[&scan], &p));
        assert!(all.iter().any(|&(m, z)| z == 4 && (m - 3002.5).abs() < 0.02), "{all:?}");
        assert!(all.iter().any(|&(m, z)| z == 4 && (m - 3000.0).abs() < 0.02), "{all:?}");
    }

    #[test]
    fn averagine_peaks_shift_with_mass() {
        let small = averagine(1000.0, 6);
        assert_eq!(small[0], 1.0, "a 1 kDa peptide's monoisotopic peak is its tallest");
        assert!((small[1] - 0.55).abs() < 0.05, "{small:?}");
        let heavy = averagine(4000.0, 8);
        let top = heavy.iter().position(|&x| x == 1.0).unwrap();
        assert_eq!(top, 2, "a 4 kDa crosslink's tallest peak is its third: {heavy:?}");
        assert!(heavy[0] < 0.4);
    }

    /// The instrument took the third isotope peak of a 4 kDa, 4+ crosslink as
    /// monoisotopic: the envelope gives the true one, two peaks lower
    #[test]
    fn finds_the_monoisotopic_peak_the_instrument_missed() {
        let (mass, z) = (4012.03f32, 4u8);
        let scan = ms1(&[(mass, z, 1e6)], &[]);
        let wrong = (mass + 2.0 * ISOTOPE_SPACING) / z as f32 + PROTON;
        let p = precursor(wrong, Some(z), Some(wrong));
        let added = PrecursorFinder::default().added(&[&scan], &p);
        assert_eq!(added.len(), 1, "{added:?}");
        assert_eq!(added[0].charge, Some(z));
        let found = (added[0].mz - PROTON) * z as f32;
        assert!((found - mass).abs() < 0.01, "{found} vs {mass}");
        // a looser `alt_similarity` keeps the next-best place of the monoisotopic peak too
        let loose = PrecursorFinder { alt_similarity: 0.5, ..Default::default() };
        let both = loose.added(&[&scan], &p);
        assert_eq!(both.len(), 2, "{both:?}");
        assert!(((both[0].mz - PROTON) * z as f32 - mass).abs() < 0.01, "the better fit first: {both:?}");
    }

    #[test]
    fn the_instruments_own_precursor_is_not_added_again() {
        let (mass, z) = (2512.3f32, 3u8);
        let scan = ms1(&[(mass, z, 1e6)], &[]);
        let right = mass / z as f32 + PROTON;
        assert!(PrecursorFinder::default().added(&[&scan], &precursor(right, Some(z), None)).is_empty());
    }

    /// An ion that rises after the instrument chose the precursor shows in the
    /// next MS1 scan only: with both scans merged it is found
    #[test]
    fn the_next_ms1_scan_shows_a_rising_ion() {
        let a = (3600.4f32, 4u8, 1e6f32);
        let mz_a = a.0 / a.1 as f32 + PROTON;
        let rising = ((mz_a + 0.31 - PROTON) * 5.0, 5u8, 8e5f32);
        let before = ms1(&[a], &[]);
        let after = ms1(&[(a.0, a.1, 0.8e6), rising], &[]);
        let p = precursor(mz_a, Some(a.1), Some(mz_a + 0.2));
        let finder = PrecursorFinder::default();
        assert!(finder.added(&[&before], &p).is_empty());
        let added = finder.added(&[&before, &after], &p);
        assert!(added.iter().any(|q| q.charge == Some(5) && ((q.mz - PROTON) * 5.0 - rising.0).abs() < 0.02), "{added:?}");
        // the instrument's own ion, in both scans, is one envelope and not added
        let (mz, intensity) = finder.merge(&[&before, &after], finder.window(&p));
        let envelopes = finder.envelopes(&mz, &intensity, finder.window(&p));
        assert_eq!(envelopes.iter().filter(|e| e.charge == 4 && (e.mass() - a.0).abs() < 0.02).count(), 1, "{envelopes:?}");
    }

    /// A precursor isolated with the instrument's (co-isolation) is added;
    /// a charge that follows every other peak of a 6+ envelope is not
    #[test]
    fn finds_co_isolated_precursors_at_their_charge() {
        // a 4+ and a 6+ ion whose envelopes overlap in the isolation window
        let a = (3600.4f32, 4u8, 1e6f32);
        let mz_a = a.0 / a.1 as f32 + PROTON;
        let b = ((mz_a + 0.43 - PROTON) * 6.0, 6u8, 6e5f32);
        let scan = ms1(&[a, b], &[]);
        let mz_b = b.0 / b.1 as f32 + PROTON;
        let centre = (mz_a + mz_b) / 2.0;
        let p = Precursor {
            isolation_window: Some(Tolerance::Da(-1.2, 1.2)),
            ..precursor(mz_a, Some(a.1), Some(centre))
        };
        let finder = PrecursorFinder::default();
        let envelopes = finder.envelopes(&scan.mz, &scan.intensity, finder.window(&p));
        assert!(envelopes.iter().any(|e| e.charge == 6 && (e.mass() - b.0).abs() < 0.02), "{envelopes:?}");
        assert!(envelopes.iter().any(|e| e.charge == 4 && (e.mass() - a.0).abs() < 0.02), "{envelopes:?}");
        assert!(envelopes.iter().all(|e| e.charge == 4 || e.charge == 6), "an envelope also read at half its charge: {envelopes:?}");
        let added = finder.added(&[&scan], &p);
        assert!(added.iter().any(|q| q.charge == Some(6) && ((q.mz - PROTON) * 6.0 - b.0).abs() < 0.02), "{added:?}");
        assert!(!added.iter().any(|q| q.charge == Some(4) && ((q.mz - PROTON) * 4.0 - a.0).abs() < 0.02), "{added:?}");
    }

    #[test]
    fn noise_alone_gives_no_precursor() {
        // peaks 0.0913 m/z apart: no isotope spacing of charge 2 to 8
        let noise: Vec<(f32, f32)> = (0..40).map(|i| (800.0 + i as f32 * 0.0913, 1000.0 + (i * 37 % 11) as f32 * 300.0)).collect();
        let scan = ms1(&[], &noise);
        let p = precursor(801.5, Some(3), Some(801.5));
        assert!(PrecursorFinder::default().added(&[&scan], &p).is_empty());
    }
}
