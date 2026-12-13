//! Label-free MS1 quantification at IonQuant's level (Yu et al., Mol Cell
//! Proteomics 2020 and 2021), reimplemented from the papers (IonQuant's own
//! code is not used):
//!
//! * each run's peak of every identified ion, around its MS2 identification
//!   ([`trace::detect`]: min scans, min isotopes, apex or area);
//! * match-between-runs with a controlled FDR ([`mbr`]): donor runs ranked
//!   by how well they agree with the acceptor, a local alignment around each
//!   transferred ion, an m/z-shifted decoy for every transfer, an LDA score
//!   trained on the acceptor's own identifications and a mixture model that
//!   gives each transfer a probability;
//! * normalization across runs ([`normalize`]): run against run, or for
//!   fractionated samples (several runs of one sample, [`RunGroups`]) each
//!   fraction's factor fitted so that the samples' summed intensities change
//!   least (MaxLFQ's delayed normalization).
//!
//! Inputs are generic: an [`Analyte`] is anything with a mass and an isotope
//! envelope (a peptide, or a crosslinked species), and [`Identification`]s
//! place it in runs. [`linear`] builds them from a linear search.
//!
//! Selected with `lfq_settings.peak_detection: "features"` (the default);
//! `"xnova25"` keeps XNova 2.5's tracing ([`crate::lfq`]). MS1 traces come
//! from an [`Ms1Source`]: each run's MS1 spectra, or a timsTOF run's raw ion
//! events ([`trace::RawRun`]).
//!
//! FAIMS runs are traced one compensation voltage at a time, as IonQuant
//! does: an identification takes the voltage of its MS2 scans
//! ([`Ms1Source::faims_cv`]), its peak is looked for in that voltage's MS1
//! scans, and match-between-runs transfers within a voltage. An ion seen at
//! several voltages of a run gets their peaks summed there, as the fractions
//! of a sample are. On FAIMS runs an identification is traced around each
//! of its PSMs, the most intense peak kept ([`places`]).

pub mod linear;
pub mod mbr;
pub mod normalize;
pub mod proteins;
pub mod trace;

use crate::lfq::LfqSettings;
use crate::ml::retention_alignment::Alignment;
use serde::{Deserialize, Serialize};
use std::collections::HashMap;
pub use trace::{Ms1Source, ScanVoltages};
use trace::{voltage_key, Detected, Query, ISOTOPES};

/// PSMs closer in time than this (minutes) to a better one of their ion are
/// not traced again ([`places`])
const SAME_PLACE: f32 = 0.02;

/// How MS1 peaks are found (`lfq_settings.peak_detection`)
#[derive(Copy, Clone, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
pub enum PeakDetection {
    /// Each run's own peak around its identifications, then
    /// match-between-runs with a controlled FDR (IonQuant's approach)
    #[default]
    #[serde(rename = "features")]
    Features,
    /// XNova 2.5 and Sage: every identified precursor traced in every run
    /// over one shared peak
    #[serde(rename = "xnova25")]
    Xnova25,
}

/// How an ion's intensity is taken from its peak (`lfq_settings.intensity_mode`)
#[derive(Copy, Clone, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum IntensityMode {
    /// The summed isotopes at the apex
    Apex,
    /// The summed isotopes integrated over the peak
    Area,
    /// Area when the runs sample their peaks well (a median of 6 or more MS1
    /// scans above half height), apex otherwise: chosen once for all runs
    #[default]
    Auto,
}

/// Where a timsTOF run's MS1 traces come from (`lfq_settings.timstof_ms1`)
#[derive(Copy, Clone, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum TimsMs1 {
    /// The run's raw ion events, within each ion's own peak along 1/K0 (as
    /// IonQuant reads timsTOF data)
    #[default]
    Raw,
    /// The merged MS1 peaks the search reads (at most 10,000 per frame)
    Merged,
}

/// Match-between-runs (`lfq_settings.mbr`), IonQuant's settings and defaults
#[derive(Copy, Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct MbrSettings {
    pub enabled: bool,
    /// Ion-level FDR of the transfers
    pub ion_fdr: f32,
    /// Peptide- and protein-level FDR of the transfers (1: not filtered)
    pub peptide_fdr: f32,
    pub protein_fdr: f32,
    /// Window (minutes) of the shared ions that align a transfer locally
    pub rt_tolerance: f32,
    /// Window (1/K0) of the shared ions that place a transfer in ion mobility
    pub mobility_tolerance: f32,
    /// Donor runs per acceptor run
    pub top_runs: usize,
    /// Minimum agreement between a donor and the acceptor
    pub min_correlation: f32,
}

impl Default for MbrSettings {
    fn default() -> Self {
        Self {
            enabled: true,
            ion_fdr: 0.01,
            peptide_fdr: 1.0,
            protein_fdr: 1.0,
            rt_tolerance: 1.0,
            mobility_tolerance: 0.05,
            top_runs: 10,
            min_correlation: 0.0,
        }
    }
}

/// Which peptides count for a protein (`lfq_settings.proteins.uniqueness`)
#[derive(Copy, Clone, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Uniqueness {
    /// Unique peptides, and each shared peptide for the protein group with
    /// the most peptides
    #[default]
    UniqueRazor,
    Unique,
    All,
}

/// Protein intensities (`lfq_settings.proteins`), IonQuant's settings and defaults
#[derive(Copy, Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct ProteinQuantSettings {
    pub maxlfq: bool,
    /// Ions two samples must share for a MaxLFQ ratio: 2 by default, as in
    /// IonQuant's paper and MaxQuant (FragPipe's workflows use 1); on
    /// PXD014415 it kept 15 instead of 156 of 480 yeast proteins out of the
    /// human-only samples
    pub min_ions: usize,
    /// Ions summed per protein for its intensity (0: all)
    pub top_n: usize,
    /// Share of samples an ion must be found in to count for its protein's intensity
    pub min_freq: f32,
    /// Experiments an ion must be found in to count for its protein's intensity
    pub min_experiments: usize,
    pub uniqueness: Uniqueness,
    /// Intensity over protein length (experimental)
    pub ibaq: bool,
}

impl Default for ProteinQuantSettings {
    fn default() -> Self {
        Self { maxlfq: true, min_ions: 2, top_n: 0, min_freq: 0.0, min_experiments: 1, uniqueness: Uniqueness::UniqueRazor, ibaq: false }
    }
}

/// Something quantified in MS1: a peptide with its modifications, or a
/// crosslinked species
#[derive(Clone, Debug)]
pub struct Analyte {
    /// Neutral monoisotopic mass
    pub mass: f32,
    /// Theoretical relative abundances of the first isotopes
    pub envelope: [f32; ISOTOPES],
    /// Groups for the peptide- and protein-level FDR of transfers
    pub peptide_group: u32,
    pub protein_group: u32,
}

/// An identification of an analyte at one charge (and FAIMS voltage) in one
/// run: where its PSMs there place it ([`places`]). Several of the same
/// analyte, charge, run and voltage are places to trace it at, of which
/// [`quantify`] keeps the most intense peak
#[derive(Clone, Copy, Debug)]
pub struct Identification {
    pub analyte: usize,
    pub charge: u8,
    pub file_id: usize,
    /// Time of the MS2 scan, minutes
    pub rt: f32,
    /// 1/K0 of the precursor, 0 without ion mobility
    pub mobility: f32,
    /// FAIMS compensation voltage of its MS2 scans ([`Ms1Source::faims_cv`]),
    /// `None` without FAIMS
    pub faims_cv: Option<f32>,
}

/// Where an ion's PSMs in one run place it, as (minutes, 1/K0): the medians
/// of their times and of their 1/K0 (0 without ion mobility). One PSM's
/// 1/K0 can be far off its ion's: on PRIDE PXD014777 (timsTOF Pro, 2018) the
/// best-scoring PSM of an ion with three or more in a run lay more than 0.01
/// 1/K0 from their median in 32% of cases and more than 0.02 in 19%, and a
/// peak traced along 1/K0 from there was another ion's
pub fn median_place(psms: &[(f32, f32)]) -> (f32, f32) {
    let median = |mut v: Vec<f32>| -> f32 {
        if v.is_empty() {
            return 0.0;
        }
        v.sort_by(f32::total_cmp);
        let n = v.len();
        if n % 2 == 1 {
            v[n / 2]
        } else {
            (v[n / 2 - 1] + v[n / 2]) / 2.0
        }
    };
    let mobilities: Vec<f32> = psms.iter().map(|p| p.1).filter(|&m| m > 0.0).collect();
    (median(psms.iter().map(|p| p.0).collect()), median(mobilities))
}

/// Where an ion's PSMs in one run, as (minutes, 1/K0) best first, have it
/// traced: at their medians ([`median_place`]), or on a FAIMS run (`faims`)
/// at each PSM's time (one within [`SAME_PLACE`] of a better one's left out),
/// [`quantify`] keeping the most intense peak. A median can fall off the
/// ion's peak, as data-dependent acquisition picks an ion again on a long
/// tail: on PRIDE PXD019926 (Fusion Lumos, FAIMS) a BSA peptide's three PSMs
/// at 32.5, 33.1 and 34.3 min placed it at 33.1, 0.6 min past its apex and
/// so outside the apex window, and a peak 800 times smaller was taken. The
/// best-scoring PSM would not do either: it was the one at 34.3 min.
pub fn places(psms: &[(f32, f32)], faims: bool) -> Vec<(f32, f32)> {
    let (rt, mobility) = median_place(psms);
    if !faims || psms.is_empty() {
        return vec![(rt, mobility)];
    }
    let mut out: Vec<(f32, f32)> = Vec::new();
    for &(t, _) in psms {
        if !out.iter().any(|o| (o.0 - t).abs() < SAME_PLACE) {
            out.push((t, mobility));
        }
    }
    out
}

/// Where a run's intensity of an ion comes from
#[derive(Copy, Clone, Debug, PartialEq, Eq)]
pub enum Origin {
    /// The run identified the ion by MS2
    Ms2,
    /// Matched between runs
    Mbr,
}

/// An ion's peak in one run
#[derive(Clone, Debug)]
pub struct RunFeature {
    pub origin: Origin,
    /// The chosen intensity (apex or area), before normalization
    pub intensity: f64,
    /// After normalization across runs (`intensity` without it)
    pub normalized: f64,
    pub peak: Detected,
    /// Probability that a transfer is right, 1 for an MS2 identification
    pub probability: f32,
    /// Ion-level FDR of a transfer, 0 for an MS2 identification
    pub q: f32,
}

/// An analyte at one charge, in every run
#[derive(Clone, Debug)]
pub struct Ion {
    pub analyte: usize,
    pub charge: u8,
    pub runs: Vec<Option<RunFeature>>,
    /// The runs that identified it by MS2 (with a peak or not)
    pub identified: Vec<bool>,
}

/// Which runs are fractions of one sample, and each run's fraction (the
/// experiment design, [`proteins::run_groups`])
#[derive(Clone, Debug, Default, PartialEq)]
pub struct RunGroups {
    /// Each run's sample (none: a run no sample has, e.g. identified only)
    pub sample: Vec<Option<usize>>,
    /// Each run's fraction number (none: not given)
    pub fraction: Vec<Option<u32>>,
}

impl RunGroups {
    /// Every run a sample of its own, no fractions: quantification as
    /// before fractions were known
    pub fn none(n_files: usize) -> Self {
        Self { sample: (0..n_files).map(Some).collect(), fraction: vec![None; n_files] }
    }

    /// Does some sample have several runs (fractions)?
    pub fn fractionated(&self) -> bool {
        let mut seen = std::collections::HashSet::new();
        self.sample.iter().flatten().any(|s| !seen.insert(*s))
    }

    /// Fraction numbers given for some runs
    pub fn has_fractions(&self) -> bool {
        self.fraction.iter().any(Option::is_some)
    }

    /// May run `donor` give match-between-runs transfers to run `acceptor`?
    /// Runs of fractions further apart than one may not (MaxQuant's rule);
    /// without fraction numbers, any may
    pub fn may_donate(&self, acceptor: usize, donor: usize) -> bool {
        match (self.fraction.get(acceptor).copied().flatten(), self.fraction.get(donor).copied().flatten()) {
            (Some(a), Some(d)) => a.abs_diff(d) <= 1,
            _ => true,
        }
    }
}

/// What [`quantify`] found
#[derive(Clone, Debug, Default)]
pub struct Summary {
    /// Ions with an MS2 identification in at least one run
    pub ions: usize,
    /// MS2 identifications (an ion in a run) and how many had a peak (at
    /// one of their FAIMS voltages at least)
    pub identifications: usize,
    pub ms2_peaks: usize,
    /// Intensity taken as area (or apex)
    pub area: bool,
    pub mbr: Option<mbr::MbrSummary>,
    /// The run the others were normalized to
    pub reference_run: Option<usize>,
    /// Fractionated samples: their fractions' factors (delayed normalization)
    pub delayed: Option<normalize::DelayedSummary>,
    /// FAIMS runs: what was traced per compensation voltage
    pub faims: Option<FaimsSummary>,
}

/// How [`quantify`] traced FAIMS runs
#[derive(Clone, Debug, Default)]
pub struct FaimsSummary {
    /// The compensation voltages of the runs, in increasing order
    pub voltages: Vec<f32>,
    /// MS2 identifications at their voltages (an ion in a run at a voltage)
    /// and how many had a peak there
    pub identifications: usize,
    pub peaks: usize,
}

pub struct Quantified {
    pub ions: Vec<Ion>,
    pub summary: Summary,
}

/// Quantify every identified ion in every run: its own peak where it was
/// identified, a transfer where it was not (with MBR; between the same or
/// adjacent fractions of `groups`), then normalize (fractionated samples:
/// the fractions' factors from the samples' sums)
pub fn quantify(
    analytes: &[Analyte],
    ids: &[Identification],
    source: &Ms1Source,
    n_files: usize,
    alignments: &[Alignment],
    settings: &LfqSettings,
    groups: &RunGroups,
) -> Quantified {

    // ions, one per analyte, charge and FAIMS voltage (a single voltage,
    // `None`, without FAIMS), and the places their identifications give them
    // in each run
    let mut slot: HashMap<(usize, u8, Option<i32>), usize> = HashMap::new();
    let mut ions: Vec<Ion> = Vec::new();
    let mut voltages: Vec<Option<f32>> = Vec::new();
    let mut found: Vec<(usize, Identification)> = Vec::new();
    for id in ids {
        let i = *slot.entry((id.analyte, id.charge, voltage_key(id.faims_cv))).or_insert_with(|| {
            ions.push(Ion { analyte: id.analyte, charge: id.charge, runs: vec![None; n_files], identified: vec![false; n_files] });
            voltages.push(id.faims_cv);
            ions.len() - 1
        });
        if id.file_id < n_files {
            ions[i].identified[id.file_id] = true;
            found.push((i, *id));
        }
    }
    let at_voltages: usize = ions.iter().map(|ion| ion.identified.iter().filter(|&&x| x).count()).sum();

    // each identification's own peak: the one around its MS2 scan, the most
    // intense of its places
    let queries: Vec<Query> = found.iter().map(|&(_, id)| own_query(&analytes[id.analyte], &id, source, settings)).collect();
    let peaks = strongest(source.detect(&queries, settings), &found);

    let area = match settings.intensity_mode {
        IntensityMode::Apex => false,
        IntensityMode::Area => true,
        IntensityMode::Auto => {
            let mut sampled: Vec<usize> = peaks.iter().map(|(_, _, d)| d.scans_above_half).collect();
            let mid = sampled.len() / 2;
            !sampled.is_empty() && *sampled.select_nth_unstable(mid).1 >= 6
        }
    };
    let pick = |d: &Detected| if area { d.area } else { d.apex };

    let ms2_peaks = peaks.len();
    for (ion, file, d) in peaks {
        let intensity = pick(&d);
        ions[ion].runs[file] = Some(RunFeature { origin: Origin::Ms2, intensity, normalized: intensity, peak: d, probability: 1.0, q: 0.0 });
    }

    let mbr = (settings.mbr.enabled && n_files > 1)
        .then(|| mbr::transfer(source, analytes, &mut ions, &voltages, n_files, alignments, settings, area, groups));

    // FAIMS: each ion's voltages merged into one ion per analyte and charge
    let faims = voltages.iter().any(Option::is_some).then(|| {
        let mut all: Vec<f32> = (0..n_files).flat_map(|file| source.voltages(file)).collect();
        all.sort_by(f32::total_cmp);
        all.dedup_by(|a, b| trace::same_voltage(Some(*a), Some(*b)));
        FaimsSummary { voltages: all, identifications: at_voltages, peaks: ms2_peaks }
    });
    let mut ions = merge_voltages(ions, &voltages, n_files);

    // a sample's fractions are not runs to compare with each other: with
    // fractionated samples, the factors that keep the samples' sums steady
    let (reference_run, delayed) = match (settings.normalize, groups.fractionated()) {
        (false, _) => (None, None),
        (true, false) => (normalize::normalize(&mut ions, n_files), None),
        (true, true) => (None, Some(normalize::delayed(&mut ions, groups))),
    };

    let identified = |ion: &Ion| ion.identified.iter().filter(|&&x| x).count();
    let with_peak = |ion: &Ion| ion.runs.iter().filter(|f| f.as_ref().is_some_and(|f| f.origin == Origin::Ms2)).count();
    let summary = Summary {
        ions: ions.len(),
        identifications: ions.iter().map(identified).sum(),
        ms2_peaks: ions.iter().map(with_peak).sum(),
        area,
        mbr,
        reference_run,
        delayed,
        faims,
    };
    Quantified { ions, summary }
}

/// Where to look for an identification's own peak: around its time, at its
/// voltage, within its 1/K0 window on runs with ion mobility
fn own_query(analyte: &Analyte, id: &Identification, source: &Ms1Source, settings: &LfqSettings) -> Query {
    let mobility = (source.has_mobility(id.file_id) && id.mobility > 0.0)
        .then(|| (id.mobility - settings.mobility_tolerance, id.mobility + settings.mobility_tolerance));
    Query {
        file: id.file_id,
        mass: analyte.mass,
        charge: id.charge,
        envelope: analyte.envelope,
        apex_lo: id.rt - settings.rt_tolerance,
        apex_hi: id.rt + settings.rt_tolerance,
        margin: 1.0,
        mobility,
        anchor: Some(id.rt),
        faims_cv: id.faims_cv,
    }
}

/// The peaks found for `found` (ion, identification), one per ion and run:
/// the highest apex of its places, in the order the pairs first have one
fn strongest(detected: Vec<Option<Detected>>, found: &[(usize, Identification)]) -> Vec<(usize, usize, Detected)> {
    let mut out: Vec<(usize, usize, Detected)> = Vec::new();
    let mut at: HashMap<(usize, usize), usize> = HashMap::new();
    for (d, &(ion, id)) in detected.into_iter().zip(found) {
        let Some(d) = d else { continue };
        match at.get(&(ion, id.file_id)) {
            Some(&k) => {
                if d.apex > out[k].2.apex {
                    out[k].2 = d;
                }
            }
            None => {
                at.insert((ion, id.file_id), out.len());
                out.push((ion, id.file_id, d));
            }
        }
    }
    out
}

/// An analyte's ions at one charge and several FAIMS voltages merged into
/// one: per run, their intensities summed (as the fractions of a sample
/// are), the peak of the most intense one (its apex and area the sums), an
/// MS2 identification if one of them was. Ions are kept in the order they
/// first appear; without FAIMS (every voltage `None`) nothing changes.
fn merge_voltages(ions: Vec<Ion>, voltages: &[Option<f32>], n_files: usize) -> Vec<Ion> {
    if voltages.iter().all(Option::is_none) {
        return ions;
    }
    let mut slot: HashMap<(usize, u8), usize> = HashMap::new();
    let mut groups: Vec<Vec<Ion>> = Vec::new();
    for ion in ions {
        let k = *slot.entry((ion.analyte, ion.charge)).or_insert_with(|| {
            groups.push(Vec::new());
            groups.len() - 1
        });
        groups[k].push(ion);
    }
    groups
        .into_iter()
        .map(|mut group| {
            if group.len() == 1 {
                return group.pop().expect("one ion");
            }
            let mut merged = Ion {
                analyte: group[0].analyte,
                charge: group[0].charge,
                runs: vec![None; n_files],
                identified: vec![false; n_files],
            };
            for run in 0..n_files {
                merged.identified[run] = group.iter().any(|ion| ion.identified[run]);
                let features: Vec<&RunFeature> = group.iter().filter_map(|ion| ion.runs[run].as_ref()).collect();
                let Some(top) = features.iter().copied().max_by(|a, b| a.intensity.total_cmp(&b.intensity)) else {
                    continue;
                };
                let ms2 = features.iter().any(|f| f.origin == Origin::Ms2);
                let mut peak = top.peak;
                peak.apex = features.iter().map(|f| f.peak.apex).sum();
                peak.area = features.iter().map(|f| f.peak.area).sum();
                merged.runs[run] = Some(RunFeature {
                    origin: if ms2 { Origin::Ms2 } else { Origin::Mbr },
                    intensity: features.iter().map(|f| f.intensity).sum(),
                    normalized: features.iter().map(|f| f.normalized).sum(),
                    peak,
                    probability: if ms2 { 1.0 } else { features.iter().map(|f| f.probability).fold(0.0, f32::max) },
                    q: if ms2 { 0.0 } else { features.iter().map(|f| f.q).fold(1.0, f32::min) },
                });
            }
            merged
        })
        .collect()
}

/// Each run's normalization factor: the median of its ions' normalized over
/// raw intensities (1 without ions), to normalize analytes quantified apart
/// (the crosslinks of the same runs) the way these were
pub fn run_factors(quantified: &Quantified, n_files: usize) -> Vec<f64> {
    (0..n_files)
        .map(|run| {
            let mut ratios: Vec<f64> = quantified
                .ions
                .iter()
                .filter_map(|ion| ion.runs[run].as_ref())
                .filter(|f| f.intensity > 0.0)
                .map(|f| f.normalized / f.intensity)
                .collect();
            if ratios.is_empty() {
                return 1.0;
            }
            let mid = ratios.len() / 2;
            *ratios.select_nth_unstable_by(mid, f64::total_cmp).1
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::trace::tests::{ms1, run};
    use super::*;
    use crate::mass::{NEUTRON, PROTON};

    const ENVELOPE: [f32; ISOTOPES] = [1.0, 0.6, 0.25];

    fn settings() -> LfqSettings {
        LfqSettings { ppm_tolerance: 10.0, ..Default::default() }
    }

    #[test]
    fn run_groups_say_what_is_fractionated_and_who_may_donate() {
        let none = RunGroups::none(3);
        assert!(!none.fractionated() && !none.has_fractions());
        assert!(none.may_donate(0, 2));
        let g = RunGroups { sample: vec![Some(0), Some(0), Some(1), Some(1), None], fraction: vec![Some(1), Some(2), Some(1), Some(4), None] };
        assert!(g.fractionated() && g.has_fractions());
        // the same or adjacent fractions only; a run without one, any
        assert!(g.may_donate(0, 2) && g.may_donate(1, 2));
        assert!(!g.may_donate(0, 3) && !g.may_donate(3, 1));
        assert!(g.may_donate(4, 3));
    }

    #[test]
    fn identifications_sit_at_their_psms_medians() {
        // the best PSM's 1/K0 (1.27) is another ion's
        assert_eq!(median_place(&[(10.0, 1.27), (10.2, 1.04), (10.1, 1.05)]), (10.1, 1.05));
        assert_eq!(median_place(&[(5.0, 0.0)]), (5.0, 0.0));
        assert_eq!(median_place(&[(5.0, 1.0), (7.0, 1.2)]), (6.0, 1.1));
    }

    /// A FAIMS run, MS1 scans alternating between -40 and -60 V, where the
    /// ion passes at both (twice as much at -60 V): identified at both, it
    /// is one ion with the two voltages' peaks summed; identified at one,
    /// that voltage's peak
    #[test]
    fn an_ion_at_two_voltages_is_summed() {
        let spectra: Vec<_> = (0..1000)
            .map(|k| {
                let rt = k as f32 * 0.01;
                let (cv, height) = if k % 2 == 0 { (-40.0, 1e6) } else { (-60.0, 2e6) };
                let g = (-(rt - 4.0f32).powi(2) / (2.0 * 0.05f32.powi(2))).exp();
                let mut peaks = vec![(250.0 + k as f32 * 0.001, 1000.0)];
                if g > 1e-3 {
                    for (i, &e) in ENVELOPE.iter().enumerate() {
                        peaks.push(((1500.0 + i as f32 * NEUTRON) / 2.0 + PROTON, height * g * e));
                    }
                }
                let mut s = ms1(0, rt, &peaks);
                s.faims_cv = Some(cv);
                s
            })
            .collect();
        let analytes = [Analyte { mass: 1500.0, envelope: ENVELOPE, peptide_group: 0, protein_group: 0 }];
        let id = |cv: f32| Identification { analyte: 0, charge: 2, file_id: 0, rt: 4.0, mobility: 0.0, faims_cv: Some(cv) };
        let mut s = settings();
        s.normalize = false;
        s.intensity_mode = IntensityMode::Area;
        let source = Ms1Source::new(&spectra, 1);
        assert_eq!(source.faims_cv(0, "", 4.005), Some(-40.0));
        let alignments = [Alignment::identity(0, 10.0)];
        // a Gaussian's area per unit of height (the isotopes summed)
        let unit = 1.85e6 * 0.05 * (2.0 * std::f64::consts::PI).sqrt();

        let q = quantify(&analytes, &[id(-40.0), id(-60.0)], &source, 1, &alignments, &s, &RunGroups::none(1));
        assert_eq!(q.ions.len(), 1);
        let f = q.ions[0].runs[0].as_ref().unwrap();
        assert_eq!(f.origin, Origin::Ms2);
        assert!((f.intensity / (3.0 * unit) - 1.0).abs() < 0.05, "{} vs {}", f.intensity, 3.0 * unit);
        assert_eq!(f.intensity, f.peak.area);
        assert_eq!((q.summary.identifications, q.summary.ms2_peaks), (1, 1));
        let faims = q.summary.faims.as_ref().unwrap();
        assert_eq!((faims.voltages.clone(), faims.identifications, faims.peaks), (vec![-60.0, -40.0], 2, 2));

        let q = quantify(&analytes, &[id(-60.0)], &source, 1, &alignments, &s, &RunGroups::none(1));
        let f = q.ions[0].runs[0].as_ref().unwrap();
        assert!((f.intensity / (2.0 * unit) - 1.0).abs() < 0.05, "{} vs {}", f.intensity, 2.0 * unit);
    }

    /// A FAIMS identification whose PSMs lie at the ion's apex (4.0 min) and
    /// far down its tail (4.9 to 5.0 min, where a small bump of the same m/z
    /// elutes): at their median (4.905) the bump would be taken; traced at
    /// each PSM, the apex's peak is the most intense and kept. Without FAIMS
    /// the place is the median, as before
    #[test]
    fn a_faims_identification_keeps_the_most_intense_peak_of_its_psms() {
        let psms = [(4.9, 0.0), (4.0, 0.0), (4.91, 0.0), (5.0, 0.0)];
        let median = places(&psms, false);
        assert!(median.len() == 1 && (median[0].0 - 4.905).abs() < 1e-4, "{median:?}");
        assert_eq!(places(&psms, true), vec![(4.9, 0.0), (4.0, 0.0), (5.0, 0.0)]);
        assert_eq!(places(&[(10.0, 1.27), (10.2, 1.04), (10.1, 1.05)], true), vec![(10.0, 1.05), (10.2, 1.05), (10.1, 1.05)]);

        let spectra: Vec<_> = (0..1000)
            .map(|k| {
                let rt = k as f32 * 0.01;
                let gauss = |apex: f32, height: f32| height * (-(rt - apex).powi(2) / (2.0 * 0.05f32.powi(2))).exp();
                let total = gauss(4.0, 1e6) + gauss(4.95, 2e4);
                let mut peaks = vec![(250.0 + k as f32 * 0.001, 1000.0)];
                if total > 1.0 {
                    for (i, &e) in ENVELOPE.iter().enumerate() {
                        peaks.push(((1500.0 + i as f32 * NEUTRON) / 2.0 + PROTON, total * e));
                    }
                }
                let mut s = ms1(0, rt, &peaks);
                s.faims_cv = Some(-40.0);
                s
            })
            .collect();
        let analytes = [Analyte { mass: 1500.0, envelope: ENVELOPE, peptide_group: 0, protein_group: 0 }];
        let mut s = settings();
        s.normalize = false;
        s.intensity_mode = IntensityMode::Area;
        let source = Ms1Source::new(&spectra, 1);
        let alignments = [Alignment::identity(0, 10.0)];
        let unit = 1.85e6 * 0.05 * (2.0 * std::f64::consts::PI).sqrt();
        let id = |rt: f32| Identification { analyte: 0, charge: 2, file_id: 0, rt, mobility: 0.0, faims_cv: Some(-40.0) };

        let ids: Vec<Identification> = places(&psms, true).into_iter().map(|(rt, _)| id(rt)).collect();
        let q = quantify(&analytes, &ids, &source, 1, &alignments, &s, &RunGroups::none(1));
        let f = q.ions[0].runs[0].as_ref().unwrap();
        assert!((f.peak.apex_rt - 4.0).abs() < 0.015 && (f.intensity / unit - 1.0).abs() < 0.05, "{f:?}");
        // one identification, with a peak, though traced at three places
        assert_eq!((q.summary.identifications, q.summary.ms2_peaks), (1, 1));
        let faims = q.summary.faims.as_ref().unwrap();
        assert_eq!((faims.identifications, faims.peaks), (1, 1));

        let q = quantify(&analytes, &[id(median[0].0)], &source, 1, &alignments, &s, &RunGroups::none(1));
        let f = q.ions[0].runs[0].as_ref().unwrap();
        assert!((f.peak.apex_rt - 4.95).abs() < 0.02 && f.intensity < unit / 10.0, "{f:?}");
    }

    #[test]
    fn identified_ions_get_their_own_peaks() {
        let mut spectra = run(0, 1500.0, 2, 4.0, 1e6, ENVELOPE);
        spectra.extend(run(1, 1500.0, 2, 4.2, 2e6, ENVELOPE));
        let analytes = [Analyte { mass: 1500.0, envelope: ENVELOPE, peptide_group: 0, protein_group: 0 }];
        let ids = [
            Identification { analyte: 0, charge: 2, file_id: 0, rt: 4.05, mobility: 0.0, faims_cv: None },
            Identification { analyte: 0, charge: 2, file_id: 1, rt: 4.1, mobility: 0.0, faims_cv: None },
        ];
        let alignments = [Alignment::identity(0, 10.0), Alignment::identity(1, 10.0)];
        let mut s = settings();
        s.normalize = false;
        let q = quantify(&analytes, &ids, &Ms1Source::new(&spectra, 2), 2, &alignments, &s, &RunGroups::none(2));
        assert_eq!(q.ions.len(), 1);
        let runs = &q.ions[0].runs;
        let (a, b) = (runs[0].as_ref().unwrap(), runs[1].as_ref().unwrap());
        assert_eq!((a.origin, b.origin), (Origin::Ms2, Origin::Ms2));
        // twice the height, twice the intensity (area, as the peaks are well sampled)
        assert!(q.summary.area);
        assert!((b.intensity / a.intensity - 2.0).abs() < 0.02, "{} {}", a.intensity, b.intensity);
        assert!((b.peak.apex_rt - 4.2).abs() < 0.021);
    }
}
