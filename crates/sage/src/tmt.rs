//! Isobaric labels: the label types FragPipe offers (TMT, iTRAQ, DiLeu and
//! others), their channels, reporter ions and tag masses; reporter
//! intensities from MS2, MS3 or ZOOM-HR scans; precursor purity in the MS1
//! isolation window (TMT-Integrator's filters, Chang et al., Nat Commun 2026,
//! and `tmt_integrator`).
//!
//! Reporter m/z are the singly charged ions (an electron's mass taken off)
//! from their isotope compositions:
//! * TMT and TMTpro: C8H16N+ (126.127726) with 13C and 15N, as Thermo Fisher
//!   lists them; TMTproD (TMT-35's deuterated channels) has one 2H in place of
//!   a 13C: +2.922 mDa (127D 127.1340, Thermo Fisher's TMTpro 32plex brochure).
//! * iTRAQ: C6H13N2+ (113.107325) with 13C and 15N.
//! * DiLeu: C7H16N+ (114.127726) with 13C, 15N and 2H (Frost et al., Anal Chem
//!   2015; their 117c 117.14363 and 118b 118.14067 check the compositions).
//! * sCLIP-6, IBT-16, DeAla-13 and Trp-2: no reporter masses are built in (their
//!   papers' tables could not be checked); the settings give them
//!   (`tmt_settings.reporter_mz`).

#![allow(clippy::excessive_precision)]
use crate::mass::{Tolerance, PROTON};
use crate::spectrum::{ProcessedSpectrum, RawSpectrum};
use rayon::prelude::*;
use serde::{Deserialize, Serialize};
use std::collections::HashMap;

/// 13C - 12C
const C13: f64 = 1.003354838;
/// 15N - 14N
const N15: f64 = 0.997034886;
/// 2H - 1H
const H2: f64 = 1.006276746;
/// C8H16N+, TMT's and TMTpro's reporter without heavy atoms
const TMT_BASE: f64 = 126.127725939;
/// C6H13N2+, iTRAQ's reporter without heavy atoms
const ITRAQ_BASE: f64 = 113.107324840;
/// C7H16N+, DiLeu's reporter (N,N-dimethylleucine's immonium ion)
const DILEU_BASE: f64 = 114.127725939;

#[derive(Debug, Clone, PartialEq, PartialOrd, Serialize, Deserialize)]
pub enum Isobaric {
    #[serde(alias = "TMT-0")]
    Tmt0,
    #[serde(alias = "TMT-2")]
    Tmt2,
    #[serde(alias = "TMT-6")]
    Tmt6,
    #[serde(alias = "TMT-10")]
    Tmt10,
    #[serde(alias = "TMT-11")]
    Tmt11,
    #[serde(alias = "TMT-16")]
    Tmt16,
    #[serde(alias = "TMT-18")]
    Tmt18,
    #[serde(alias = "TMT-35")]
    Tmt35,
    #[serde(alias = "iodoTMT-6")]
    IodoTmt6,
    #[serde(alias = "iTRAQ-4")]
    Itraq4,
    #[serde(alias = "iTRAQ-8")]
    Itraq8,
    #[serde(alias = "sCLIP-6")]
    Sclip6,
    #[serde(alias = "IBT-16")]
    Ibt16,
    #[serde(alias = "DiLeu-12")]
    DiLeu12,
    #[serde(alias = "DiLeu-1")]
    DiLeu1,
    #[serde(alias = "DeAla-13")]
    DeAla13,
    #[serde(alias = "Trp-2")]
    Trp2,
    /// Reporter m/z given as they are
    User(Vec<f32>),
}

const TMT18_NAMES: [&str; 18] = [
    "126", "127N", "127C", "128N", "128C", "129N", "129C", "130N", "130C", "131N", "131C", "132N", "132C", "133N", "133C",
    "134N", "134C", "135N",
];
const TMT35_D_NAMES: [&str; 17] = [
    "127D", "128ND", "128CD", "129ND", "129CD", "130ND", "130CD", "131ND", "131CD", "132ND", "132CD", "133ND", "133CD",
    "134ND", "134CD", "135ND", "135CD",
];

/// TMT / TMTpro channel `name`'s reporter m/z: its nominal mass less 126 heavy
/// atoms, one of them 15N for an N channel, the others 13C; a D channel has a
/// 2H in place of one 13C
fn tmt_mz(name: &str) -> f64 {
    let digits: String = name.chars().take_while(|c| c.is_ascii_digit()).collect();
    let nominal: u32 = digits.parse().expect("a TMT channel starts with its nominal mass");
    let suffix = &name[digits.len()..];
    let heavy = (nominal - 126) as f64;
    let deuterium = suffix.ends_with('D');
    let n15 = suffix.starts_with('N');
    let mut mz = TMT_BASE;
    let mut c13 = heavy;
    if n15 {
        mz += N15;
        c13 -= 1.0;
    }
    if deuterium {
        mz += H2;
        c13 -= 1.0;
    }
    mz + c13 * C13
}

impl Isobaric {
    /// Every label type, in FragPipe's order (the user's own masses last)
    pub const NAMED: [Isobaric; 17] = [
        Isobaric::Tmt0,
        Isobaric::Tmt2,
        Isobaric::Tmt6,
        Isobaric::Tmt10,
        Isobaric::Tmt11,
        Isobaric::Tmt16,
        Isobaric::Tmt18,
        Isobaric::Tmt35,
        Isobaric::IodoTmt6,
        Isobaric::Itraq4,
        Isobaric::Itraq8,
        Isobaric::Sclip6,
        Isobaric::Ibt16,
        Isobaric::DiLeu12,
        Isobaric::DiLeu1,
        Isobaric::DeAla13,
        Isobaric::Trp2,
    ];

    /// FragPipe's name of the label type (`TMT-10`)
    pub fn name(&self) -> &'static str {
        match self {
            Isobaric::Tmt0 => "TMT-0",
            Isobaric::Tmt2 => "TMT-2",
            Isobaric::Tmt6 => "TMT-6",
            Isobaric::Tmt10 => "TMT-10",
            Isobaric::Tmt11 => "TMT-11",
            Isobaric::Tmt16 => "TMT-16",
            Isobaric::Tmt18 => "TMT-18",
            Isobaric::Tmt35 => "TMT-35",
            Isobaric::IodoTmt6 => "iodoTMT-6",
            Isobaric::Itraq4 => "iTRAQ-4",
            Isobaric::Itraq8 => "iTRAQ-8",
            Isobaric::Sclip6 => "sCLIP-6",
            Isobaric::Ibt16 => "IBT-16",
            Isobaric::DiLeu12 => "DiLeu-12",
            Isobaric::DiLeu1 => "DiLeu-1",
            Isobaric::DeAla13 => "DeAla-13",
            Isobaric::Trp2 => "Trp-2",
            Isobaric::User(_) => "custom",
        }
    }

    /// The channels' names, as FragPipe's annotation files give them
    pub fn channels(&self) -> Vec<String> {
        let names: Vec<&str> = match self {
            Isobaric::Tmt0 => vec!["126"],
            Isobaric::Tmt2 => vec!["126", "127C"],
            Isobaric::Tmt6 => vec!["126", "127N", "128C", "129N", "130C", "131N"],
            Isobaric::Tmt10 => TMT18_NAMES[..10].to_vec(),
            Isobaric::Tmt11 => TMT18_NAMES[..11].to_vec(),
            Isobaric::Tmt16 => TMT18_NAMES[..16].to_vec(),
            Isobaric::Tmt18 => TMT18_NAMES.to_vec(),
            Isobaric::Tmt35 => TMT18_NAMES.iter().chain(TMT35_D_NAMES.iter()).copied().collect(),
            Isobaric::IodoTmt6 => vec!["126", "127", "128", "129", "130", "131"],
            Isobaric::Itraq4 => vec!["114", "115", "116", "117"],
            Isobaric::Itraq8 => vec!["113", "114", "115", "116", "117", "118", "119", "121"],
            Isobaric::Sclip6 => vec!["300", "301N", "301C", "302N", "302O", "302C"],
            Isobaric::Ibt16 => vec![
                "114", "115N", "115C", "116N", "116C", "117N", "117C", "118N", "118C", "119N", "119C", "120N", "120C",
                "121N", "121C", "122",
            ],
            Isobaric::DiLeu12 => {
                vec!["115a", "115b", "116a", "116b", "116c", "117a", "117b", "117c", "118a", "118b", "118c", "118d"]
            }
            Isobaric::DiLeu1 => vec!["114"],
            Isobaric::DeAla13 => vec![
                "100", "101a", "101b", "102a", "102b", "102c", "103a", "103b", "103c", "104a", "104b", "105a", "105b",
            ],
            Isobaric::Trp2 => vec!["597", "603"],
            Isobaric::User(v) => return (1..=v.len()).map(|i| format!("user_{i}")).collect(),
        };
        names.into_iter().map(str::to_string).collect()
    }

    /// The reporter ions' m/z, one per channel; empty for the label types
    /// without built-in masses (sCLIP-6, IBT-16, DeAla-13, Trp-2)
    pub fn reporter_mz(&self) -> Vec<f64> {
        match self {
            Isobaric::Tmt0
            | Isobaric::Tmt2
            | Isobaric::Tmt6
            | Isobaric::Tmt10
            | Isobaric::Tmt11
            | Isobaric::Tmt16
            | Isobaric::Tmt18
            | Isobaric::Tmt35 => self.channels().iter().map(|c| tmt_mz(c)).collect(),
            // the same reporters as TMT-6
            Isobaric::IodoTmt6 => Isobaric::Tmt6.reporter_mz(),
            Isobaric::Itraq4 => vec![
                ITRAQ_BASE + C13,
                ITRAQ_BASE + C13 + N15,
                ITRAQ_BASE + 2.0 * C13 + N15,
                ITRAQ_BASE + 3.0 * C13 + N15,
            ],
            Isobaric::Itraq8 => vec![
                ITRAQ_BASE,
                ITRAQ_BASE + C13,
                ITRAQ_BASE + C13 + N15,
                ITRAQ_BASE + 2.0 * C13 + N15,
                ITRAQ_BASE + 3.0 * C13 + N15,
                ITRAQ_BASE + 3.0 * C13 + 2.0 * N15,
                ITRAQ_BASE + 4.0 * C13 + 2.0 * N15,
                ITRAQ_BASE + 6.0 * C13 + 2.0 * N15,
            ],
            Isobaric::DiLeu12 => vec![
                DILEU_BASE + N15,
                DILEU_BASE + C13,
                DILEU_BASE + C13 + N15,
                DILEU_BASE + 2.0 * C13,
                DILEU_BASE + 2.0 * H2,
                DILEU_BASE + 2.0 * C13 + N15,
                DILEU_BASE + N15 + 2.0 * H2,
                DILEU_BASE + C13 + 2.0 * H2,
                DILEU_BASE + 3.0 * C13 + N15,
                DILEU_BASE + C13 + N15 + 2.0 * H2,
                DILEU_BASE + 2.0 * C13 + 2.0 * H2,
                DILEU_BASE + 4.0 * H2,
            ],
            Isobaric::DiLeu1 => vec![DILEU_BASE],
            Isobaric::Sclip6 | Isobaric::Ibt16 | Isobaric::DeAla13 | Isobaric::Trp2 => Vec::new(),
            Isobaric::User(v) => v.iter().map(|&m| m as f64).collect(),
        }
    }

    /// The reporter ions' m/z as `f32` (empty without built-in masses)
    pub fn reporter_masses(&self) -> Vec<f32> {
        self.reporter_mz().into_iter().map(|m| m as f32).collect()
    }

    /// Are the reporter m/z built in? (Otherwise the settings give them.)
    pub fn has_masses(&self) -> bool {
        !self.reporter_mz().is_empty()
    }

    /// The monoisotopic mass the tag adds (the first of [`Self::tag_masses`])
    pub fn modification_mass(&self) -> Option<f32> {
        self.tag_masses().first().copied()
    }

    /// The masses a labelled peptide carries, as FragPipe gives TMT-Integrator
    /// (`label_masses`; a PSM is labelled when a modification is within 0.1 Da
    /// of one). Empty: unknown, so every PSM counts as labelled (DiLeu, DeAla,
    /// custom)
    pub fn tag_masses(&self) -> Vec<f32> {
        match self {
            Isobaric::Tmt0 => vec![224.152478, 295.1896],
            Isobaric::Tmt2 => vec![225.155833],
            Isobaric::Tmt6 | Isobaric::Tmt10 | Isobaric::Tmt11 => vec![229.162932],
            Isobaric::Tmt16 | Isobaric::Tmt18 | Isobaric::Tmt35 => vec![304.2071],
            Isobaric::IodoTmt6 => vec![329.226595],
            Isobaric::Itraq4 => vec![144.102063],
            Isobaric::Itraq8 => vec![304.205360],
            Isobaric::Sclip6 => vec![481.2],
            Isobaric::Ibt16 => vec![227.1],
            Isobaric::Trp2 => vec![875.3903],
            Isobaric::DiLeu12 | Isobaric::DiLeu1 | Isobaric::DeAla13 | Isobaric::User(_) => Vec::new(),
        }
    }

    /// The channel counts of the label type's sub-plexes, each normalized to
    /// its own reference: TMT-35's 18 TMTpro and 17 TMTproD channels
    /// (Chang et al. 2026), one for every other type
    pub fn subplexes(&self) -> Vec<usize> {
        match self {
            Isobaric::Tmt35 => vec![18, 17],
            other => vec![other.channels().len()],
        }
    }

    /// A column name for each channel of `tmt.tsv` and the crosslink tables
    pub fn headers(&self) -> Vec<String> {
        match self {
            Isobaric::User(v) => (1..=v.len()).map(|i| format!("user_{i}")).collect(),
            _ => (1..=self.channels().len()).map(|i| format!("tmt_{i}")).collect(),
        }
    }
}

/// Where the reporter ions are read
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize, Default)]
pub enum QuantLevel {
    /// The identification's MS2 scan
    #[default]
    #[serde(alias = "MS2")]
    Ms2,
    /// The SPS-MS3 scan of the identification's MS2 scan
    #[serde(alias = "MS3")]
    Ms3,
    /// The high-resolution quantification scan the Orbitrap Astral Zoom's TMT
    /// HR mode takes of the same precursor (untested: no public data)
    #[serde(alias = "ZOOM-HR")]
    ZoomHr,
}

impl QuantLevel {
    /// `level` 2 or 3 of XNova 2.6 and earlier
    pub fn from_level(level: u8) -> Self {
        if level >= 3 {
            QuantLevel::Ms3
        } else {
            QuantLevel::Ms2
        }
    }

    pub fn name(self) -> &'static str {
        match self {
            QuantLevel::Ms2 => "MS2",
            QuantLevel::Ms3 => "MS3",
            QuantLevel::ZoomHr => "ZOOM-HR",
        }
    }
}

/// An MS2 scan's precursor isolation, for its purity
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Isolation {
    /// Retention time of the MS2 scan, minutes
    pub rt: f32,
    /// The m/z the isolation window is centred on
    pub target: f32,
    /// The window's bounds, m/z
    pub lo: f32,
    pub hi: f32,
    /// The MS2 scan's FAIMS compensation voltage (`None` without FAIMS):
    /// purity is read in the MS1 scan before it at this voltage
    pub faims_cv: Option<f32>,
}

#[derive(Clone, Debug)]
pub struct TmtQuant {
    /// The MS2 scan the reporters belong to (an identification's scan)
    pub spec_id: String,
    pub file_id: usize,
    pub ion_injection_time: f32,
    /// Each channel's reporter intensity (0: no peak)
    pub peaks: Vec<f32>,
    /// Each channel's reporter peak m/z (0: no peak)
    pub mz: Vec<f32>,
    /// The scan the reporters were read in (the MS2 scan itself, its MS3 or
    /// its ZOOM-HR scan)
    pub quant_id: String,
    /// The MS2 scan's precursor isolation (for its purity)
    pub isolation: Option<Isolation>,
    /// Each channel's resolution and noise at its peak, when the file has
    /// them (Thermo .raw files read directly); empty otherwise
    pub resolution: Vec<f32>,
    pub noise: Vec<f32>,
}

impl TmtQuant {
    /// Each channel's signal-to-noise (intensity over noise), when the noise
    /// is known
    pub fn snr(&self) -> Option<Vec<f32>> {
        (self.noise.len() == self.peaks.len()).then(|| {
            self.peaks
                .iter()
                .zip(&self.noise)
                .map(|(&i, &n)| if n > 0.0 { i / n } else { 0.0 })
                .collect()
        })
    }
}

/// Return a vector containing the peaks closest to the m/zs defined in
/// `labels`, within a given tolerance window.
/// This function is MS-level agnostic, so it can be used for either MS2 or MS3
/// quant.
pub fn find_reporter_ions(
    masses: &[f32],
    intensities: &[f32],
    labels: &[f32],
    label_tolerance: Tolerance,
) -> Vec<Option<f32>> {
    labels
        .iter()
        .map(|&label| {
            crate::spectrum::select_most_intense_peak(masses, intensities, label, label_tolerance, Some(-PROTON))
                .map(|idx| intensities[idx])
        })
        .collect()
}

/// Each reporter's window, in ppm: `ppm`, but at most half the distance to
/// the nearest other reporter, so that no peak counts for two channels.
/// TMT-35's deuterated channels sit 2.9 mDa (23 ppm at m/z 127) from their
/// TMTpro partners: their windows are 11.5 ppm. Every other label type's
/// reporters are 5.8 mDa or more apart (45 ppm and up), wider than 20 ppm
/// windows need.
pub fn reporter_windows(reporters: &[f64], ppm: f32) -> Vec<f64> {
    reporters
        .iter()
        .enumerate()
        .map(|(k, &r)| {
            let nearest = reporters
                .iter()
                .enumerate()
                .filter(|(j, _)| *j != k)
                .map(|(_, &o)| (o - r).abs() / r * 1e6)
                .fold(f64::INFINITY, f64::min);
            (ppm as f64).min(nearest / 2.0)
        })
        .collect()
}

/// Each reporter's most intense peak within its window ([`reporter_windows`])
/// of its m/z, in an m/z-sorted centroid list: (intensity, m/z), (0, 0) when
/// there is none
pub fn reporters_in(mz: &[f32], intensity: &[f32], reporters: &[f64], ppm: f32) -> (Vec<f32>, Vec<f32>) {
    let mut peaks = vec![0.0f32; reporters.len()];
    let mut at = vec![0.0f32; reporters.len()];
    let windows = reporter_windows(reporters, ppm);
    for (k, &r) in reporters.iter().enumerate() {
        let lo = (r * (1.0 - windows[k] * 1e-6)) as f32;
        let hi = (r * (1.0 + windows[k] * 1e-6)) as f32;
        let start = mz.partition_point(|&m| m < lo);
        let mut best = 0.0f32;
        for i in start..mz.len() {
            if mz[i] > hi {
                break;
            }
            if intensity[i] > best {
                best = intensity[i];
                at[k] = mz[i];
            }
        }
        peaks[k] = best;
    }
    (peaks, at)
}

/// An MS2 scan's precursor isolation: the window the file records around its
/// isolation target (or its precursor m/z); without a recorded width, the
/// precursor m/z +- `default_half` m/z
fn isolation_of(spectrum: &RawSpectrum, default_half: f32) -> Option<Isolation> {
    let p = spectrum.precursors.first()?;
    let target = p.isolation_target.unwrap_or(p.mz);
    if !(target > 0.0) {
        return None;
    }
    let (lo, hi) = match p.isolation_window {
        Some(window) => window.bounds(target),
        None => (target - default_half, target + default_half),
    };
    Some(Isolation { rt: spectrum.scan_start_time, target, lo, hi, faims_cv: spectrum.faims_cv })
}

/// Read the reporter ions of a batch of raw spectra (MS2 and MS3 of one or
/// more files, in any order): one record per MS2 scan that has them, keyed by
/// that MS2 scan
///
/// * `reporters`: each channel's reporter m/z
/// * `ppm`: the reporter tolerance
/// * `level`: where they are read ([`QuantLevel`])
pub fn quantify_raw(spectra: &[RawSpectrum], reporters: &[f64], ppm: f32, level: QuantLevel) -> Vec<TmtQuant> {
    if reporters.is_empty() {
        return Vec::new();
    }
    let lowest = reporters.iter().copied().fold(f64::INFINITY, f64::min);
    let highest = reporters.iter().copied().fold(0.0, f64::max);
    let read = |s: &RawSpectrum| -> (Vec<f32>, Vec<f32>) {
        // only the reporter region: a short slice of a sorted list
        let lo = (lowest * (1.0 - 1e-4)) as f32;
        let hi = (highest * (1.0 + 1e-4)) as f32;
        let start = s.mz.partition_point(|&m| m < lo);
        let end = start + s.mz[start..].partition_point(|&m| m <= hi);
        reporters_in(&s.mz[start..end], &s.intensity[start..end], reporters, ppm)
    };
    // isolation windows of the MS2 scans, for their purity (a ZOOM-HR or MS3
    // record takes its MS2 scan's)
    let ms2: HashMap<(usize, &str), &RawSpectrum> =
        spectra.iter().filter(|s| s.ms_level == 2).map(|s| ((s.file_id, s.id.as_str()), s)).collect();
    let record = |owner: &RawSpectrum, quant: &RawSpectrum| -> TmtQuant {
        let (peaks, mz) = read(quant);
        TmtQuant {
            spec_id: owner.id.clone(),
            file_id: owner.file_id,
            ion_injection_time: quant.ion_injection_time,
            peaks,
            mz,
            quant_id: quant.id.clone(),
            isolation: isolation_of(owner, 1.0),
            resolution: Vec::new(),
            noise: Vec::new(),
        }
    };
    match level {
        QuantLevel::Ms2 => spectra.par_iter().filter(|s| s.ms_level == 2).map(|s| record(s, s)).collect(),
        QuantLevel::Ms3 => spectra
            .par_iter()
            .filter(|s| s.ms_level == 3)
            .filter_map(|s| {
                let parent = s.precursors.first()?.spectrum_ref.as_deref()?;
                match ms2.get(&(s.file_id, parent)) {
                    Some(owner) => Some(record(owner, s)),
                    // the MS2 scan is not in this batch: no isolation window
                    None => {
                        let (peaks, mz) = read(s);
                        Some(TmtQuant {
                            spec_id: parent.to_string(),
                            file_id: s.file_id,
                            ion_injection_time: s.ion_injection_time,
                            peaks,
                            mz,
                            quant_id: s.id.clone(),
                            isolation: None,
                            resolution: Vec::new(),
                            noise: Vec::new(),
                        })
                    }
                }
            })
            .collect(),
        QuantLevel::ZoomHr => {
            let pairs = zoom_hr_pairs(spectra);
            spectra
                .par_iter()
                .filter(|s| s.ms_level == 2)
                .filter_map(|s| {
                    let quant = *pairs.get(&(s.file_id, s.id.as_str()))?;
                    Some(record(s, quant))
                })
                .collect()
        }
    }
}

/// ZOOM-HR: each identification scan's quantification scan. The Orbitrap
/// Astral Zoom's TMT HR mode follows an MS2 scan with a high-resolution scan
/// of the same precursor's reporter region; the pair shares the precursor
/// (isolation target within 10 ppm) and comes within 0.1 min. Of a pair, the
/// scan with the narrower m/z range is the quantification scan; an MS2 scan
/// without a partner is read itself. Untested: no public data.
fn zoom_hr_pairs(spectra: &[RawSpectrum]) -> HashMap<(usize, &str), &RawSpectrum> {
    let mut by_file: HashMap<usize, Vec<&RawSpectrum>> = HashMap::new();
    for s in spectra.iter().filter(|s| s.ms_level == 2) {
        by_file.entry(s.file_id).or_default().push(s);
    }
    let span = |s: &RawSpectrum| match (s.mz.first(), s.mz.last()) {
        (Some(a), Some(b)) => b - a,
        _ => 0.0,
    };
    let target = |s: &RawSpectrum| s.precursors.first().map(|p| p.isolation_target.unwrap_or(p.mz)).unwrap_or(0.0);
    let mut out = HashMap::new();
    for (_, mut scans) in by_file {
        scans.sort_by(|a, b| a.scan_start_time.total_cmp(&b.scan_start_time));
        let mut quant_scans: std::collections::HashSet<&str> = std::collections::HashSet::new();
        for (i, s) in scans.iter().enumerate() {
            let t = target(s);
            let partner = scans[i + 1..]
                .iter()
                .take(8)
                .take_while(|o| o.scan_start_time - s.scan_start_time <= 0.1)
                .find(|o| t > 0.0 && ((target(o) - t) / t).abs() <= 10e-6);
            if let Some(o) = partner {
                if span(o) < span(s) {
                    out.insert((s.file_id, s.id.as_str()), *o);
                    quant_scans.insert(o.id.as_str());
                } else {
                    out.insert((o.file_id, o.id.as_str()), *s);
                    quant_scans.insert(s.id.as_str());
                }
            }
        }
        for s in scans {
            if !quant_scans.contains(s.id.as_str()) {
                out.entry((s.file_id, s.id.as_str())).or_insert(s);
            }
        }
    }
    out
}

/// Quantify isobaric tags from processed MS2 or MS3 spectra (XNova 2.6 and
/// earlier; [`quantify_raw`] reads every centroid instead of the top peaks
/// processing keeps)
///
/// * `spectra`: a slice (generally entire mzML) of spectra, that can be searched
///   for precursor spectra
/// * `isobaric_labels`: specify label m/zs to be used
/// * `isobaric_tolerance`: specify label tolerance
/// * `level`: MSn level to extract isobaric peaks from
pub fn quantify(
    spectra: &[ProcessedSpectrum],
    isobaric_labels: &Isobaric,
    isobaric_tolerance: Tolerance,
    level: u8,
) -> Vec<TmtQuant> {
    let labels = isobaric_labels.reporter_masses();
    spectra
        .par_iter()
        .filter(|spectrum| spectrum.level == level)
        .filter_map(|spectrum| {
            let spec_id = match level {
                1 => return None,
                2 => spectrum.id.clone(),
                _ => spectrum
                    .precursors
                    .first()
                    .and_then(|precursor| precursor.spectrum_ref.clone())
                    .unwrap_or_default(),
            };

            let peaks: Vec<f32> =
                find_reporter_ions(&spectrum.masses, &spectrum.intensities, &labels, isobaric_tolerance)
                    .into_iter()
                    .map(|peak| peak.unwrap_or_default())
                    .collect();

            Some(TmtQuant {
                spec_id,
                file_id: spectrum.file_id,
                ion_injection_time: spectrum.ion_injection_time,
                mz: vec![0.0; peaks.len()],
                peaks,
                quant_id: spectrum.id.clone(),
                isolation: None,
                resolution: Vec::new(),
                noise: Vec::new(),
            })
        })
        .collect()
}

/// The MS1 scans of each run by time, to find the one before an MS2 scan:
/// all of them, and those of each FAIMS compensation voltage (one series,
/// `None`, without FAIMS)
pub struct Ms1Lookup<'a> {
    runs: HashMap<usize, Vec<(f32, &'a ProcessedSpectrum)>>,
    voltages: HashMap<(usize, Option<i32>), Vec<(f32, &'a ProcessedSpectrum)>>,
}

impl<'a> Ms1Lookup<'a> {
    /// The runs' MS1 scans; those with ion mobility (timsTOF frames) are left
    /// out: their peaks are not one MS1 spectrum's
    pub fn new(ms1: &'a [ProcessedSpectrum]) -> Self {
        use crate::ms1quant::trace::voltage_key;
        let mut runs: HashMap<usize, Vec<(f32, &ProcessedSpectrum)>> = HashMap::new();
        let mut voltages: HashMap<(usize, Option<i32>), Vec<(f32, &ProcessedSpectrum)>> = HashMap::new();
        for s in ms1.iter().filter(|s| s.level == 1 && s.mobilities.is_empty()) {
            runs.entry(s.file_id).or_default().push((s.scan_start_time, s));
            voltages.entry((s.file_id, voltage_key(s.faims_cv))).or_default().push((s.scan_start_time, s));
        }
        for v in runs.values_mut().chain(voltages.values_mut()) {
            v.sort_by(|a, b| a.0.total_cmp(&b.0));
        }
        Self { runs, voltages }
    }

    pub fn has_run(&self, file: usize) -> bool {
        self.runs.contains_key(&file)
    }

    /// The last MS1 scan of `file` at or before `rt` at FAIMS compensation
    /// voltage `cv` (the MS2 scan's own; on a FAIMS run the other voltages'
    /// scans hold other ions, and a Fusion Lumos method acquires the next
    /// voltage's MS1 scan before the MS2 scans of the voltage before it), of
    /// any voltage when the run has no MS1 scan at `cv`
    pub fn before(&self, file: usize, rt: f32, cv: Option<f32>) -> Option<&'a ProcessedSpectrum> {
        let key = (file, crate::ms1quant::trace::voltage_key(cv));
        let scans = self.voltages.get(&key).or_else(|| self.runs.get(&file))?;
        let n = scans.partition_point(|(t, _)| *t <= rt);
        n.checked_sub(1).map(|i| scans[i].1)
    }
}

/// Precursor purity (IonQuant's and Philosopher's definition, Chang et al.
/// 2026): the share of the MS1 intensity in the isolation window that is the
/// precursor's, its isotope peaks within `ppm` of the m/z of a peptide of
/// neutral `mass` and `charge` (in the last MS1 scan before the MS2 scan, at
/// its FAIMS voltage: [`Ms1Lookup::before`]). `None` without that MS1 scan;
/// 0 when the window holds no peak.
pub fn purity(lookup: &Ms1Lookup, file: usize, isolation: &Isolation, mass: f32, charge: u8, ppm: f32) -> Option<f32> {
    let ms1 = lookup.before(file, isolation.rt, isolation.faims_cv)?;
    Some(window_purity(ms1, isolation.lo, isolation.hi, mass, charge, ppm))
}

/// [`purity`] in one MS1 scan, whose masses are its peaks' m/z less a proton
pub fn window_purity(ms1: &ProcessedSpectrum, lo: f32, hi: f32, mass: f32, charge: u8, ppm: f32) -> f32 {
    let (lo_mass, hi_mass) = (lo - PROTON, hi - PROTON);
    let start = ms1.masses.partition_point(|&m| m < lo_mass);
    let z = charge.max(1) as f64;
    let mut total = 0.0f64;
    let mut own = 0.0f64;
    for i in start..ms1.masses.len() {
        let m = ms1.masses[i];
        if m > hi_mass {
            break;
        }
        let intensity = ms1.intensities[i] as f64;
        total += intensity;
        // the isotope the peak would be, and how far it is from it
        let mz = m as f64 + PROTON as f64;
        let k = ((mz - PROTON as f64) * z - mass as f64) / C13;
        let nearest = k.round();
        if nearest >= 0.0 {
            let expected = (mass as f64 + nearest * C13) / z + PROTON as f64;
            if ((mz - expected) / expected).abs() * 1e6 <= ppm as f64 {
                own += intensity;
            }
        }
    }
    if total > 0.0 {
        (own / total) as f32
    } else {
        0.0
    }
}

#[cfg(test)]
mod test {
    use super::*;

    #[test]
    fn tmt_reporters_match_thermo_fishers_values() {
        let expected = [
            126.127726, 127.124761, 127.131081, 128.128116, 128.134436, 129.131471, 129.137790, 130.134825, 130.141145,
            131.138180, 131.144500, 132.141535, 132.147855, 133.144890, 133.151210, 134.148245, 134.154565, 135.151600,
        ];
        let found = Isobaric::Tmt18.reporter_mz();
        assert_eq!(found.len(), 18);
        for (f, e) in found.iter().zip(expected) {
            assert!((f - e).abs() < 2e-6, "{f} {e}");
        }
        // the earlier constants
        let six = Isobaric::Tmt6.reporter_mz();
        assert!((six[2] - 128.134436).abs() < 2e-6 && (six[5] - 131.138180).abs() < 2e-6);
        assert_eq!(Isobaric::Tmt10.reporter_mz().len(), 10);
        assert_eq!(Isobaric::Tmt11.channels()[10], "131C");
    }

    #[test]
    fn tmt35_deuterated_channels_sit_2_9_mda_above_their_partners() {
        let channels = Isobaric::Tmt35.channels();
        let mz = Isobaric::Tmt35.reporter_mz();
        assert_eq!((channels.len(), mz.len()), (35, 35));
        let of = |name: &str| mz[channels.iter().position(|c| c == name).unwrap()];
        // Thermo Fisher: 127D 127.1340
        assert!((of("127D") - 127.1340).abs() < 1e-4);
        assert!((of("127D") - of("127C") - 0.002922).abs() < 2e-6);
        assert!((of("128ND") - of("128N") - 0.002922).abs() < 2e-6);
        assert!((of("135CD") - of("134C") - (C13 + H2 - C13)).abs() < 2e-6);
        assert_eq!(Isobaric::Tmt35.subplexes(), vec![18, 17]);
        // every channel at least 2.9 mDa from every other
        let mut sorted = mz.clone();
        sorted.sort_by(f64::total_cmp);
        assert!(sorted.windows(2).all(|w| w[1] - w[0] > 0.0029));
    }

    #[test]
    fn itraq_and_dileu_reporters() {
        let four = Isobaric::Itraq4.reporter_mz();
        for (f, e) in four.iter().zip([114.110680, 115.107715, 116.111069, 117.114424]) {
            assert!((f - e).abs() < 2e-6, "{f} {e}");
        }
        let eight = Isobaric::Itraq8.reporter_mz();
        for (f, e) in eight.iter().zip([113.107325, 114.110680, 115.107715, 116.111069, 117.114424, 118.111459, 119.114814, 121.121524]) {
            assert!((f - e).abs() < 2e-6, "{f} {e}");
        }
        let dileu = Isobaric::DiLeu12.reporter_mz();
        // Frost et al. 2015: 117c 117.14363 and 118b 118.14067
        assert!((dileu[7] - 117.14363).abs() < 1e-5 && (dileu[9] - 118.14067).abs() < 1e-5);
        let mut sorted = dileu.clone();
        sorted.sort_by(f64::total_cmp);
        assert!(sorted.windows(2).all(|w| w[1] - w[0] > 0.0058), "{sorted:?}");
        for t in Isobaric::NAMED {
            let masses = t.reporter_mz();
            assert!(masses.is_empty() || masses.len() == t.channels().len(), "{}", t.name());
        }
        assert!(!Isobaric::DeAla13.has_masses() && Isobaric::Tmt0.has_masses());
    }

    #[test]
    fn label_names_read_as_fragpipe_writes_them() {
        let t: Isobaric = serde_json::from_str("\"TMT-16\"").unwrap();
        assert_eq!(t, Isobaric::Tmt16);
        let t: Isobaric = serde_json::from_str("\"Tmt11\"").unwrap();
        assert_eq!(t, Isobaric::Tmt11);
        let t: Isobaric = serde_json::from_str("{\"User\": [126.1, 127.1]}").unwrap();
        assert_eq!(t.channels(), vec!["user_1", "user_2"]);
        assert_eq!(serde_json::to_string(&Isobaric::Itraq8).unwrap(), "\"Itraq8\"");
    }

    #[test]
    fn close_reporters_share_no_peak() {
        // TMT-35: 127C and 127D are 23 ppm apart, so each gets 11.5 ppm
        let channels = Isobaric::Tmt35.channels();
        let mz = Isobaric::Tmt35.reporter_mz();
        let windows = reporter_windows(&mz, 20.0);
        let c = channels.iter().position(|c| c == "127C").unwrap();
        let d = channels.iter().position(|c| c == "127D").unwrap();
        assert!((windows[c] - 11.49).abs() < 0.05 && (windows[d] - 11.49).abs() < 0.05, "{} {}", windows[c], windows[d]);
        // a 127C peak 5 ppm high stays 127C's; 127D's peak is its own
        let peak_c = (mz[c] * (1.0 + 5e-6)) as f32;
        let (peaks, _) = reporters_in(&[peak_c], &[1000.0], &mz, 20.0);
        assert_eq!((peaks[c], peaks[d]), (1000.0, 0.0));
        // the other label types keep the full window
        for t in [Isobaric::Tmt18, Isobaric::Tmt11, Isobaric::Itraq8, Isobaric::DiLeu12] {
            assert!(reporter_windows(&t.reporter_mz(), 20.0).iter().all(|&w| w == 20.0), "{}", t.name());
        }
    }

    #[test]
    fn reporters_take_the_most_intense_peak_in_tolerance() {
        let mz = [126.1270, 126.1277, 126.1290, 127.1248, 127.1311];
        let intensity = [5.0, 10.0, 50.0, 3.0, 4.0];
        let (peaks, at) = reporters_in(&mz, &intensity, &Isobaric::Tmt6.reporter_mz()[..2], 20.0);
        // 126.1290 is 10 ppm off: in; the 127N peak at 127.1248
        assert_eq!(peaks, vec![50.0, 3.0]);
        assert_eq!(at, vec![126.1290, 127.1248]);
        let (peaks, _) = reporters_in(&mz, &intensity, &Isobaric::Tmt6.reporter_mz()[..2], 5.0);
        assert_eq!(peaks, vec![10.0, 3.0]);
    }

    fn raw(id: &str, level: u8, rt: f32, mz: Vec<f32>, intensity: Vec<f32>, precursor: Option<(f32, Option<&str>)>) -> RawSpectrum {
        RawSpectrum {
            file_id: 0,
            ms_level: level,
            id: id.into(),
            precursors: precursor
                .map(|(mz, parent)| crate::spectrum::Precursor {
                    mz,
                    spectrum_ref: parent.map(str::to_string),
                    isolation_window: Some(Tolerance::Da(-0.35, 0.35)),
                    ..Default::default()
                })
                .into_iter()
                .collect(),
            scan_start_time: rt,
            mz,
            intensity,
            ..Default::default()
        }
    }

    #[test]
    fn ms3_reporters_belong_to_their_ms2_scan() {
        let r = Isobaric::Tmt2.reporter_mz();
        let ms2 = raw("scan=10", 2, 1.0, vec![126.1277, 500.0], vec![1.0, 9.0], Some((600.0, Some("scan=9"))));
        let ms3 = raw("scan=11", 3, 1.01, vec![r[0] as f32, r[1] as f32], vec![100.0, 200.0], Some((500.0, Some("scan=10"))));
        let found = quantify_raw(&[ms2.clone(), ms3], &r, 20.0, QuantLevel::Ms3);
        assert_eq!(found.len(), 1);
        assert_eq!((found[0].spec_id.as_str(), found[0].quant_id.as_str()), ("scan=10", "scan=11"));
        assert_eq!(found[0].peaks, vec![100.0, 200.0]);
        // the MS2 scan's isolation window, for its purity
        let iso = found[0].isolation.unwrap();
        assert!((iso.lo - 599.65).abs() < 1e-3 && (iso.hi - 600.35).abs() < 1e-3);
        let found = quantify_raw(&[ms2], &r, 20.0, QuantLevel::Ms2);
        assert_eq!(found[0].peaks, vec![1.0, 0.0]);
    }

    #[test]
    fn zoom_hr_reads_the_narrow_scan_of_the_same_precursor() {
        let r = Isobaric::Tmt2.reporter_mz();
        let id = raw("scan=20", 2, 2.0, vec![110.0, 126.1277, 900.0], vec![1.0, 2.0, 3.0], Some((650.3, None)));
        let hr = raw("scan=21", 2, 2.001, vec![126.1277, 127.1311, 140.0], vec![40.0, 30.0, 1.0], Some((650.3, None)));
        let other = raw("scan=22", 2, 2.002, vec![126.1277, 1000.0], vec![5.0, 5.0], Some((700.0, None)));
        let found = quantify_raw(&[id, hr, other], &r, 20.0, QuantLevel::ZoomHr);
        let by: HashMap<&str, &TmtQuant> = found.iter().map(|q| (q.spec_id.as_str(), q)).collect();
        assert_eq!(by["scan=20"].quant_id, "scan=21");
        assert_eq!(by["scan=20"].peaks, vec![40.0, 30.0]);
        // the HR scan is nobody's identification; an unpaired scan reads itself
        assert!(!by.contains_key("scan=21"));
        assert_eq!(by["scan=22"].quant_id, "scan=22");
    }

    #[test]
    fn purity_is_the_precursors_share_of_the_window() {
        // a 2+ peptide of mass 1000: isotopes at m/z 501.0073, 501.5089, 502.0106
        let mass = 1000.0f32;
        let mz = |k: f64| ((mass as f64 + k * C13) / 2.0 + PROTON as f64) as f32;
        let ms1 = ProcessedSpectrum {
            level: 1,
            id: "ms1".into(),
            file_id: 0,
            scan_start_time: 1.0,
            ion_injection_time: 0.0,
            precursors: vec![],
            masses: [mz(0.0), mz(1.0), 501.3, mz(2.0), 503.0].iter().map(|m| m - PROTON).collect(),
            intensities: vec![60.0, 30.0, 10.0, 0.0, 100.0],
            charges: vec![1; 5],
            mobilities: vec![],
            total_ion_current: 0.0,
            markers: 0,
            faims_cv: None,
        };
        // the window 500.5-502.5 holds 60 + 30 + 10 + 0; 503 is outside
        let p = window_purity(&ms1, 500.5, 502.5, mass, 2, 10.0);
        assert!((p - 0.9).abs() < 1e-6, "{p}");
        // the lookup takes the MS1 scan before the MS2 scan
        let spectra = vec![ms1.clone()];
        let lookup = Ms1Lookup::new(&spectra);
        let iso = Isolation { rt: 1.5, target: 501.0, lo: 500.5, hi: 502.5, faims_cv: None };
        assert!((purity(&lookup, 0, &iso, mass, 2, 10.0).unwrap() - 0.9).abs() < 1e-6);
        assert!(purity(&lookup, 0, &Isolation { rt: 0.5, ..iso }, mass, 2, 10.0).is_none());
        assert_eq!(window_purity(&spectra[0], 600.0, 601.0, mass, 2, 10.0), 0.0);

        // FAIMS, as a Fusion Lumos acquires it: the -40 V MS1 scan (1.0 min),
        // then the -60 V one (1.2 min, another ion in the window), then the
        // -40 V MS2 scan (1.5 min): its purity is the -40 V scan's
        let other = ProcessedSpectrum {
            id: "ms1b".into(),
            scan_start_time: 1.2,
            masses: [501.2f32, 503.0].iter().map(|m| m - PROTON).collect(),
            intensities: vec![50.0, 100.0],
            charges: vec![1; 2],
            faims_cv: Some(-60.0),
            ..ms1.clone()
        };
        let faims = vec![ProcessedSpectrum { faims_cv: Some(-40.0), ..ms1 }, other];
        let lookup = Ms1Lookup::new(&faims);
        let at = |cv: Option<f32>| purity(&lookup, 0, &Isolation { faims_cv: cv, ..iso }, mass, 2, 10.0).unwrap();
        assert!((at(Some(-40.0)) - 0.9).abs() < 1e-6);
        assert_eq!(at(Some(-60.0)), 0.0, "the -60 V scan holds none of the precursor");
        // a voltage without MS1 scans, or none: the last MS1 scan of any voltage
        assert_eq!(at(Some(-80.0)), 0.0);
        assert_eq!(at(None), 0.0);
    }
}
