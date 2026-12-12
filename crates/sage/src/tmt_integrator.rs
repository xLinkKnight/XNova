//! Isobaric quantification at TMT-Integrator's level: its seven steps (Chang
//! et al., Nat Commun 2026, Methods), reimplemented in Rust. Where the paper
//! leaves a detail out, TMT-Integrator's source (Apache-2.0,
//! github.com/Nesvilab/TMT-Integrator, version 6.4.0) settles it; those
//! places say so.
//!
//! 1. **Filter** the PSMs: labelled, a reference channel above 0, purity,
//!    probability, the lowest share by summed reporter intensity, contaminants
//!    and excluded proteins, uniqueness, enzymatic termini, resolution and S/N;
//!    then the best PSM (highest summed reporter intensity) per peptide ion and
//!    run.
//! 2. **Ratios** to the reference (a sample, or a virtual one), log2; an
//!    optional normalization by retention time (10 bins).
//! 3. **Group** the PSMs (gene, protein, peptide, site, crosslink: the caller
//!    gives each PSM's group per level).
//! 4. **Outliers**: per group, plex and channel, values outside Q1 - 1.5 IQR
//!    and Q3 + 1.5 IQR (groups of 4 PSMs or more).
//! 5. **Aggregate**: the median, or the median weighted by precursor intensity.
//! 6. **Normalize**: MD (sample median centring), GN (MD, then scaled by the
//!    median MAD), SL+IRS (Plubell et al., Mol Cell Proteomics 2017).
//! 7. **Abundance** = ratio + log2 of the reference intensity: the mean over
//!    plexes of each group's summed MS1 intensity of its top 3 PSMs, weighted by
//!    the reference channel's share of the reporter intensity (or the MS2
//!    reference intensity); a plex without one takes the smallest found.

use serde::{Deserialize, Serialize};

/// What each PSM's ratios are taken to (`add_Ref`)
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize, Default)]
#[serde(rename_all = "snake_case")]
pub enum Reference {
    /// One channel of each (sub-)plex: the sample whose name holds the
    /// reference tag (`add_Ref` -1)
    Sample,
    /// The mean of the PSM's channels above 0 (`add_Ref` 1, FragPipe's
    /// "Virtual" and its workflows' default)
    #[default]
    Average,
    /// The sum of the PSM's channels (`add_Ref` 0)
    Sum,
    /// The median of the PSM's channels above 0 (`add_Ref` 2)
    Median,
    /// None: the reporter intensities themselves are aggregated, no ratios
    /// (`add_Ref` -2, TMT-Integrator's raw abundance export; it implies
    /// [`Analysis::Abundance`])
    None,
}

impl Reference {
    pub fn is_virtual(self) -> bool {
        self != Reference::Sample
    }
}

/// Step 6 (`prot_norm`)
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize, Default)]
pub enum Normalization {
    None,
    /// Median centring of each sample
    #[default]
    #[serde(rename = "MD")]
    Md,
    /// Median centring, then each sample scaled to the median MAD
    #[serde(rename = "GN")]
    Gn,
    /// Sample loading, then internal reference scaling (Plubell et al. 2017)
    #[serde(rename = "SL+IRS")]
    SlIrs,
}

impl Normalization {
    /// The file name tag of TMT-Integrator's reports
    pub fn tag(self) -> &'static str {
        match self {
            Normalization::None => "None",
            Normalization::Md => "MD",
            Normalization::Gn => "GN",
            Normalization::SlIrs => "SL+IRS",
        }
    }
}

/// Step 5 (`aggregation_method`)
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize, Default)]
#[serde(rename_all = "snake_case")]
pub enum Aggregation {
    #[default]
    Median,
    /// Weighted by each PSM's precursor (MS1) intensity
    Weighted,
}

/// What is aggregated (`abn_type`)
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize, Default)]
#[serde(rename_all = "snake_case")]
pub enum Analysis {
    /// Ratios to the reference, then abundances (TMT-Integrator's default)
    #[default]
    Ratio,
    /// The reporter intensities themselves, no ratios (`abn_type` 1): with no
    /// normalization or SL+IRS only
    Abundance,
}

/// The settings of steps 1-7
#[derive(Clone, Debug, PartialEq)]
pub struct IntegratorSettings {
    pub reference: Reference,
    /// `min_pep_prob`
    pub min_probability: f32,
    /// `min_purity`
    pub min_purity: f32,
    /// `min_percent`: the share of each plex's PSMs with the lowest summed
    /// reporter intensity left out
    pub min_percent: f32,
    /// `min_resolution`: a PSM is left out if a channel with S/N 1 or more has
    /// a lower resolution (when resolution and S/N are known)
    pub min_resolution: f32,
    /// `min_snr`: a PSM is left out if its summed S/N is lower
    pub min_snr: f32,
    /// `max_pep_prob_thres` (FragPipe's "Min best peptide probability"): a
    /// group is reported only if its best PSM's probability reaches it
    pub min_best_probability: f32,
    /// `min_ntt`
    pub min_ntt: u8,
    /// `unique_pep`: unique peptides only (else unique and razor)
    pub unique_only: bool,
    /// `unique_gene`: 0 every PSM; 1 not those also of another gene the data
    /// shows; 2 not those of another gene in the FASTA
    pub unique_gene: u8,
    pub best_psm: bool,
    /// Normalize each channel's ratios by retention time (10 bins)
    pub psm_norm: bool,
    pub allow_overlabel: bool,
    pub allow_unlabeled: bool,
    pub outlier_removal: bool,
    pub aggregation: Aggregation,
    /// Reference intensity from MS1 (else the MS2 reference intensity)
    pub ms1_intensity: bool,
    pub log2: bool,
    pub analysis: Analysis,
}

impl Default for IntegratorSettings {
    /// FragPipe 24's TMT workflows (`TMT10.workflow`)
    fn default() -> Self {
        Self {
            reference: Reference::Average,
            min_probability: 0.9,
            min_purity: 0.5,
            min_percent: 0.05,
            min_resolution: 0.0,
            min_snr: 0.0,
            min_best_probability: 0.9,
            min_ntt: 0,
            unique_only: false,
            unique_gene: 0,
            best_psm: true,
            psm_norm: false,
            allow_overlabel: true,
            allow_unlabeled: false,
            outlier_removal: true,
            aggregation: Aggregation::Median,
            ms1_intensity: true,
            log2: true,
            analysis: Analysis::Ratio,
        }
    }
}

/// One sub-plex of a plex: its channels (indices into the label type's
/// channels, those annotated NA left out) and, with a reference sample, the
/// reference channel (an index into the label type's channels). Hyperplexing
/// (an MS1 label, SILAC, on top of the isobaric one): each MS1 label has
/// sub-plexes of its own (`label`, the SILAC channel), which only that
/// label's PSMs fill, as TMT-Integrator's `light_subplex`, `medium_subplex`
/// and `heavy_subplex` do
#[derive(Clone, Debug, PartialEq)]
pub struct Subplex {
    pub channels: Vec<usize>,
    pub reference: Option<usize>,
    pub label: u8,
}

/// A plex: the runs (fractions) of one experiment, labelled together
#[derive(Clone, Debug, PartialEq)]
pub struct Plex {
    pub name: String,
    pub subplexes: Vec<Subplex>,
}

impl Plex {
    /// The plex's channels, sub-plex by sub-plex
    pub fn channels(&self) -> impl Iterator<Item = usize> + '_ {
        self.subplexes.iter().flat_map(|s| s.channels.iter().copied())
    }
}

/// A PSM with reporter intensities, as step 1 takes it
#[derive(Clone, Debug, PartialEq)]
pub struct QuantPsm {
    pub plex: usize,
    pub run: usize,
    /// The peptide ion (sequence, charge and mass): best PSM keeps one per ion
    /// and run
    pub ion: u64,
    /// 1 - posterior error probability (crosslinks: 1 - q-value)
    pub probability: f32,
    /// None: unknown (no MS1 scan), not filtered
    pub purity: Option<f32>,
    pub labelled: bool,
    /// Labelled on S (overlabelling)
    pub overlabelled: bool,
    /// The peptide maps to one protein group
    pub unique: bool,
    /// TMT-Integrator's gene category: 2 the peptide's genes are its protein's
    /// only, 1 others in the FASTA that the data does not show, 0 others the
    /// data shows
    pub gene_category: u8,
    /// A contaminant or an excluded protein
    pub excluded: bool,
    pub ntt: u8,
    /// Carries the PTM of PTM reports (always, for global reports)
    pub carries_mod: bool,
    pub rt: f32,
    /// Precursor (MS1) intensity, 0 unknown
    pub ms1: f64,
    /// Every channel of the label type
    pub intensities: Vec<f32>,
    /// Hyperplexing: the PSM's MS1 label (SILAC channel; 0 without one): its
    /// reporters are its label's sub-plexes' ([`Subplex::label`])
    pub label: u8,
    /// Each channel's resolution and S/N, empty when unknown
    pub resolution: Vec<f32>,
    pub snr: Vec<f32>,
}

/// Why step 1 left a PSM out, in TMT-Integrator's order of checks
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Fate {
    Used,
    ResolutionOrSnr,
    Purity,
    Probability,
    LowIntensity,
    Unlabelled,
    Overlabelled,
    NoModification,
    NotUnique,
    ExcludedProtein,
    SharedGene,
    Termini,
    NoReference,
    /// A better PSM of the same ion and run was kept
    NotBest,
}

impl Fate {
    pub fn label(self) -> &'static str {
        match self {
            Fate::Used => "used",
            Fate::ResolutionOrSnr => "resolution or S/N",
            Fate::Purity => "purity",
            Fate::Probability => "probability",
            Fate::LowIntensity => "low intensity",
            Fate::Unlabelled => "unlabelled",
            Fate::Overlabelled => "overlabelled",
            Fate::NoModification => "no modification",
            Fate::NotUnique => "not unique",
            Fate::ExcludedProtein => "excluded protein",
            Fate::SharedGene => "shared gene",
            Fate::Termini => "enzymatic termini",
            Fate::NoReference => "no reference",
            Fate::NotBest => "not the best PSM",
        }
    }
}

/// The channels of a PSM's own sub-plexes (its MS1 label's, hyperplexing)
fn own_channels<'a>(p: &'a QuantPsm, plex: &'a Plex) -> impl Iterator<Item = usize> + 'a {
    plex.subplexes.iter().filter(move |sp| sp.label == p.label).flat_map(|sp| sp.channels.iter().copied())
}

fn plex_sum(p: &QuantPsm, plex: &Plex) -> f64 {
    own_channels(p, plex).map(|c| p.intensities.get(c).copied().unwrap_or(0.0) as f64).sum()
}

/// Step 1: each PSM's fate, and each plex's intensity threshold
pub fn filter(psms: &[QuantPsm], plexes: &[Plex], s: &IntegratorSettings) -> (Vec<Fate>, Vec<f64>) {
    // the lowest `min_percent` of each plex's PSMs by summed intensity, all
    // its PSMs counted (TMT-Integrator's calculateTmtThreshold)
    let thresholds: Vec<f64> = (0..plexes.len())
        .map(|k| {
            let mut sums: Vec<f64> = psms.iter().filter(|p| p.plex == k).map(|p| plex_sum(p, &plexes[k])).collect();
            if sums.is_empty() {
                return 0.0;
            }
            sums.sort_by(f64::total_cmp);
            let at = ((sums.len() as f64 * s.min_percent as f64) as usize).min(sums.len() - 1);
            sums[at]
        })
        .collect();
    let mut fates: Vec<Fate> = psms
        .iter()
        .map(|p| {
            let plex = &plexes[p.plex];
            if !passes_resolution_snr(p, plex, s) {
                return Fate::ResolutionOrSnr;
            }
            if p.purity.is_some_and(|x| x < s.min_purity) {
                return Fate::Purity;
            }
            if p.probability < s.min_probability {
                return Fate::Probability;
            }
            if plex_sum(p, plex) < thresholds[p.plex] {
                return Fate::LowIntensity;
            }
            if !p.labelled && !s.allow_unlabeled {
                return Fate::Unlabelled;
            }
            if p.overlabelled && !s.allow_overlabel && !s.allow_unlabeled {
                return Fate::Overlabelled;
            }
            if !p.carries_mod {
                return Fate::NoModification;
            }
            if s.unique_only && !p.unique {
                return Fate::NotUnique;
            }
            if p.excluded {
                return Fate::ExcludedProtein;
            }
            if p.gene_category < s.unique_gene {
                return Fate::SharedGene;
            }
            if p.ntt < s.min_ntt {
                return Fate::Termini;
            }
            // every sub-plex's reference above 0, a virtual one too (no reporter
            // signal: TMT-Integrator's passReferenceCriteria)
            if plex.subplexes.iter().filter(|sp| sp.label == p.label).any(|sp| {
                let raw: Vec<f64> = sp.channels.iter().map(|&c| p.intensities.get(c).copied().unwrap_or(0.0) as f64).collect();
                let sample = sp.reference.map(|r| p.intensities.get(r).copied().unwrap_or(0.0) as f64);
                reference_of(&raw, s.reference, sample) <= 0.0
            }) {
                return Fate::NoReference;
            }
            Fate::Used
        })
        .collect();
    if s.best_psm {
        // the highest summed intensity of each ion in each run
        let mut best: std::collections::HashMap<(usize, usize, u64), (usize, f64)> = std::collections::HashMap::new();
        for (i, p) in psms.iter().enumerate().filter(|(i, _)| fates[*i] == Fate::Used) {
            let sum = plex_sum(p, &plexes[p.plex]);
            let entry = best.entry((p.plex, p.run, p.ion)).or_insert((i, sum));
            if sum > entry.1 {
                *entry = (i, sum);
            }
        }
        let keep: std::collections::HashSet<usize> = best.values().map(|&(i, _)| i).collect();
        for (i, fate) in fates.iter_mut().enumerate() {
            if *fate == Fate::Used && !keep.contains(&i) {
                *fate = Fate::NotBest;
            }
        }
    }
    (fates, thresholds)
}

/// TMT-Integrator's resolution and S/N check: the summed S/N of the plex's
/// channels reaches `min_snr`, and no channel with S/N 1 or more has a
/// resolution below `min_resolution` (when both are known)
fn passes_resolution_snr(p: &QuantPsm, plex: &Plex, s: &IntegratorSettings) -> bool {
    if p.snr.is_empty() || p.resolution.is_empty() {
        return true;
    }
    let snr: f64 = own_channels(p, plex).map(|c| p.snr.get(c).copied().unwrap_or(0.0) as f64).sum();
    if snr < s.min_snr as f64 {
        return false;
    }
    !own_channels(p, plex).any(|c| {
        let (res, sn) = (p.resolution.get(c).copied().unwrap_or(0.0), p.snr.get(c).copied().unwrap_or(0.0));
        res > 0.0 && res < s.min_resolution && sn >= 1.0
    })
}

/// A used PSM after step 2: its values per sub-plex (log2 ratios, or
/// intensities with [`Analysis::Abundance`]; NaN missing) and its reference
/// intensity per sub-plex for step 7
#[derive(Clone, Debug, PartialEq)]
pub struct Ratios {
    pub psm: usize,
    pub values: Vec<Vec<f64>>,
    pub ref_intensity: Vec<f64>,
}

fn median_of(values: &mut [f64]) -> f64 {
    if values.is_empty() {
        return f64::NAN;
    }
    values.sort_by(f64::total_cmp);
    let n = values.len();
    if n % 2 == 1 {
        values[n / 2]
    } else {
        (values[n / 2 - 1] + values[n / 2]) / 2.0
    }
}

/// The reference intensity of one sub-plex's channel values
fn reference_of(values: &[f64], reference: Reference, reference_value: Option<f64>) -> f64 {
    match reference {
        Reference::Sample => reference_value.unwrap_or(0.0),
        Reference::Sum | Reference::None => values.iter().sum(),
        Reference::Average => {
            let above: Vec<f64> = values.iter().copied().filter(|&v| v > 0.0).collect();
            if above.is_empty() {
                0.0
            } else {
                above.iter().sum::<f64>() / above.len() as f64
            }
        }
        Reference::Median => {
            let mut above: Vec<f64> = values.iter().copied().filter(|&v| v > 0.0).collect();
            if above.is_empty() {
                0.0
            } else {
                median_of(&mut above)
            }
        }
    }
}

/// Which plexes take their reference intensities from MS1: half or more of
/// their used PSMs have a precursor intensity. TMT-Integrator falls back on the
/// reporters' when a plex has none at all; XNova also when most PSMs have
/// none (before XNova traced FAIMS runs per compensation voltage, only 20% of
/// PXD054559's had one), since entries without would all sit at the smallest
/// reference intensity.
pub fn ms1_plexes(psms: &[QuantPsm], fates: &[Fate], plexes: &[Plex]) -> Vec<(bool, usize, usize)> {
    (0..plexes.len())
        .map(|k| {
            let used: Vec<&QuantPsm> = psms.iter().zip(fates).filter(|(p, f)| p.plex == k && **f == Fate::Used).map(|(p, _)| p).collect();
            let with = used.iter().filter(|p| p.ms1 > 0.0).count();
            (with > 0 && 2 * with >= used.len(), with, used.len())
        })
        .collect()
}

/// Step 2: the used PSMs' ratios (and reference intensities for step 7,
/// from MS1 where [`ms1_plexes`] allows it)
pub fn ratios(psms: &[QuantPsm], fates: &[Fate], plexes: &[Plex], s: &IntegratorSettings) -> Vec<Ratios> {
    let ms1_plexes: Vec<bool> = ms1_plexes(psms, fates, plexes).into_iter().map(|x| x.0).collect();
    let mut out: Vec<Ratios> = psms
        .iter()
        .enumerate()
        .filter(|(i, _)| fates[*i] == Fate::Used)
        .map(|(i, p)| {
            let plex = &plexes[p.plex];
            let total = plex_sum(p, plex);
            let mut values = Vec::with_capacity(plex.subplexes.len());
            let mut ref_intensity = Vec::with_capacity(plex.subplexes.len());
            for sp in &plex.subplexes {
                // hyperplexing: another MS1 label's sub-plex, not this PSM's
                if sp.label != p.label {
                    values.push(vec![f64::NAN; sp.channels.len()]);
                    ref_intensity.push(0.0);
                    continue;
                }
                let raw: Vec<f64> = sp.channels.iter().map(|&c| p.intensities.get(c).copied().unwrap_or(0.0) as f64).collect();
                let reference = reference_of(&raw, s.reference, sp.reference.map(|r| p.intensities.get(r).copied().unwrap_or(0.0) as f64));
                let v: Vec<f64> = match s.analysis {
                    Analysis::Ratio => raw
                        .iter()
                        .map(|&x| if x > 0.0 && reference > 0.0 { x.log2() - reference.log2() } else { f64::NAN })
                        .collect(),
                    Analysis::Abundance => raw,
                };
                values.push(v);
                // the MS1 intensity, weighted by the reference's share of the
                // reporter intensity (TMT-Integrator's useMS1Intensity)
                let r = if s.ms1_intensity && ms1_plexes[p.plex] && total > 0.0 { p.ms1 * reference / total } else { reference };
                ref_intensity.push(r);
            }
            Ratios { psm: i, values, ref_intensity }
        })
        .collect();
    if s.psm_norm && s.analysis == Analysis::Ratio {
        for k in 0..plexes.len() {
            let members: Vec<usize> = (0..out.len()).filter(|&r| psms[out[r].psm].plex == k).collect();
            rt_normalize(&mut out, &members, psms);
        }
    }
    out
}

/// TMT-Integrator's PSM normalization: 10 retention-time bins over the plex's
/// PSMs; in each, every channel's median ratio taken off
fn rt_normalize(rows: &mut [Ratios], members: &[usize], psms: &[QuantPsm]) {
    if members.is_empty() {
        return;
    }
    let rts: Vec<f32> = members.iter().map(|&r| psms[rows[r].psm].rt).collect();
    let lo = rts.iter().copied().fold(f32::INFINITY, f32::min);
    let hi = rts.iter().copied().fold(f32::NEG_INFINITY, f32::max);
    let width = (hi - lo) / 10.0;
    let bin = |rt: f32| if width > 0.0 { (((rt - lo) / width) as usize).min(9) } else { 0 };
    let mut bins: Vec<Vec<usize>> = vec![Vec::new(); 10];
    for (&r, &rt) in members.iter().zip(&rts) {
        bins[bin(rt)].push(r);
    }
    for b in bins.iter().filter(|b| !b.is_empty()) {
        let first = &rows[b[0]];
        let shape: Vec<usize> = first.values.iter().map(Vec::len).collect();
        for (sp, &n) in shape.iter().enumerate() {
            for c in 0..n {
                let mut v: Vec<f64> = b.iter().map(|&r| rows[r].values[sp][c]).filter(|x| !x.is_nan()).collect();
                let m = median_of(&mut v);
                if m.is_nan() {
                    continue;
                }
                for &r in b {
                    let x = &mut rows[r].values[sp][c];
                    if !x.is_nan() {
                        *x -= m;
                    }
                }
            }
        }
    }
}

/// Q1 - 1.5 IQR and Q3 + 1.5 IQR, the quartiles being the medians of the
/// lower and upper halves (TMT-Integrator's computeIQR)
pub fn iqr_bounds(values: &[f64]) -> (f64, f64) {
    let mut v = values.to_vec();
    v.sort_by(f64::total_cmp);
    let n = v.len() / 2;
    let q1 = median_of(&mut v[..n].to_vec());
    let q3 = median_of(&mut v[n..].to_vec());
    let iqr = q3 - q1;
    (q1 - 1.5 * iqr, q3 + 1.5 * iqr)
}

/// TMT-Integrator's weighted median: one value as it is, two their mean;
/// otherwise the values sorted, each weighted by its share of the weights, and
/// the first at which the cumulative weight reaches 0.5. Without weights, the
/// median.
pub fn weighted_median(values: &[(f64, f64)]) -> f64 {
    match values.len() {
        0 => return f64::NAN,
        1 => return values[0].0,
        2 => return (values[0].0 + values[1].0) / 2.0,
        _ => {}
    }
    let total: f64 = values.iter().map(|v| v.1.max(0.0)).sum();
    if !(total > 0.0) {
        let mut v: Vec<f64> = values.iter().map(|v| v.0).collect();
        return median_of(&mut v);
    }
    let mut sorted = values.to_vec();
    sorted.sort_by(|a, b| a.0.total_cmp(&b.0));
    let mut cumulative = 0.0;
    for (value, weight) in &sorted {
        cumulative += weight.max(0.0) / total;
        if cumulative >= 0.5 {
            return *value;
        }
    }
    sorted.iter().max_by(|a, b| a.1.total_cmp(&b.1)).map_or(f64::NAN, |v| v.0)
}

/// One group (gene, protein, peptide, ...) after steps 3-5
#[derive(Clone, Debug, PartialEq)]
pub struct Group {
    pub key: u32,
    /// PSMs, over all plexes
    pub psms: usize,
    /// The best PSM's probability
    pub max_probability: f32,
    /// `[plex][subplex][channel]`, NaN missing; a plex without PSMs is all NaN
    pub values: Vec<Vec<Vec<f64>>>,
    /// `[plex][subplex]`: the summed reference intensity of its top 3 PSMs
    /// (0: none)
    pub ref_intensity: Vec<Vec<f64>>,
}

impl Group {
    /// The plexes this group has PSMs in
    pub fn in_plex(&self, plex: usize) -> bool {
        self.ref_intensity[plex].iter().any(|&r| r > 0.0) || self.values[plex].iter().flatten().any(|v| !v.is_nan())
    }
}

/// Steps 3-5: group the used PSMs (`keys[psm]`: its group, None: not in this
/// level), take out outliers and aggregate. Groups come out ordered by key.
pub fn aggregate(
    psms: &[QuantPsm],
    rows: &[Ratios],
    keys: &[Option<u32>],
    plexes: &[Plex],
    s: &IntegratorSettings,
) -> Vec<Group> {
    let mut members: std::collections::BTreeMap<u32, Vec<Vec<usize>>> = std::collections::BTreeMap::new();
    for (r, row) in rows.iter().enumerate() {
        let Some(key) = keys[row.psm] else { continue };
        let plex = psms[row.psm].plex;
        members.entry(key).or_insert_with(|| vec![Vec::new(); plexes.len()])[plex].push(r);
    }
    members
        .into_iter()
        .map(|(key, by_plex)| {
            let mut values = Vec::with_capacity(plexes.len());
            let mut ref_intensity = Vec::with_capacity(plexes.len());
            let mut count = 0;
            let mut max_probability = 0.0f32;
            for (k, plex) in plexes.iter().enumerate() {
                let rs = &by_plex[k];
                count += rs.len();
                for &r in rs {
                    max_probability = max_probability.max(psms[rows[r].psm].probability);
                }
                let mut plex_values = Vec::with_capacity(plex.subplexes.len());
                let mut plex_refs = Vec::with_capacity(plex.subplexes.len());
                for (sp, subplex) in plex.subplexes.iter().enumerate() {
                    let mut channel_values = Vec::with_capacity(subplex.channels.len());
                    for c in 0..subplex.channels.len() {
                        let mut v: Vec<(f64, f64)> = rs
                            .iter()
                            .map(|&r| (rows[r].values[sp][c], psms[rows[r].psm].ms1))
                            .filter(|x| !x.0.is_nan())
                            .collect();
                        // step 4, on groups of 4 PSMs or more in the plex
                        if s.outlier_removal && rs.len() >= 4 && v.len() >= 4 {
                            let only: Vec<f64> = v.iter().map(|x| x.0).collect();
                            let (lo, hi) = iqr_bounds(&only);
                            v.retain(|x| x.0 >= lo && x.0 <= hi);
                        }
                        let aggregated = match s.aggregation {
                            Aggregation::Median => {
                                let mut only: Vec<f64> = v.iter().map(|x| x.0).collect();
                                median_of(&mut only)
                            }
                            Aggregation::Weighted => weighted_median(&v),
                        };
                        channel_values.push(aggregated);
                    }
                    plex_values.push(channel_values);
                    // the top 3 PSMs' reference intensities (all of them with fewer)
                    let mut refs: Vec<f64> = rs.iter().map(|&r| rows[r].ref_intensity[sp]).collect();
                    refs.sort_by(|a, b| b.total_cmp(a));
                    plex_refs.push(refs.iter().take(3).sum());
                }
                values.push(plex_values);
                ref_intensity.push(plex_refs);
            }
            Group { key, psms: count, max_probability, values, ref_intensity }
        })
        .collect()
}

/// Each (plex, sub-plex, channel)'s median over the groups, and the reference
/// channels left out
fn channel_medians(groups: &[Group], plexes: &[Plex], absolute: bool) -> Vec<Vec<Vec<f64>>> {
    plexes
        .iter()
        .enumerate()
        .map(|(k, plex)| {
            plex.subplexes
                .iter()
                .enumerate()
                .map(|(sp, subplex)| {
                    (0..subplex.channels.len())
                        .map(|c| {
                            let mut v: Vec<f64> = groups
                                .iter()
                                .map(|g| g.values[k][sp][c])
                                .filter(|x| !x.is_nan())
                                .map(|x| if absolute { x.abs() } else { x })
                                .collect();
                            median_of(&mut v)
                        })
                        .collect()
                })
                .collect()
        })
        .collect()
}

/// Is channel `c` of sub-plex `sp` the reference sample's?
fn is_reference(plexes: &[Plex], k: usize, sp: usize, c: usize, s: &IntegratorSettings) -> bool {
    s.reference == Reference::Sample && plexes[k].subplexes[sp].reference == Some(plexes[k].subplexes[sp].channels[c])
}

/// Each (plex, sub-plex, channel)'s median over a level's groups and the
/// MAD of the centred values, and the global MAD (the median of the samples',
/// reference channels left out): what MD and GN take off and scale by
#[derive(Clone, Debug, Default, PartialEq)]
pub struct ChannelScale {
    pub medians: Vec<Vec<Vec<f64>>>,
    pub mads: Vec<Vec<Vec<f64>>>,
    pub global_mad: f64,
    /// The groups they come from
    pub groups: usize,
}

/// [`ChannelScale`] of a level's groups
pub fn channel_scale(groups: &[Group], plexes: &[Plex], s: &IntegratorSettings) -> ChannelScale {
    let medians = channel_medians(groups, plexes, false);
    let mads: Vec<Vec<Vec<f64>>> = plexes
        .iter()
        .enumerate()
        .map(|(k, plex)| {
            plex.subplexes
                .iter()
                .enumerate()
                .map(|(sp, subplex)| {
                    (0..subplex.channels.len())
                        .map(|c| {
                            let m = medians[k][sp][c];
                            let mut v: Vec<f64> =
                                groups.iter().map(|g| (g.values[k][sp][c] - m).abs()).filter(|x| !x.is_nan()).collect();
                            median_of(&mut v)
                        })
                        .collect()
                })
                .collect()
        })
        .collect();
    let mut all: Vec<f64> = Vec::new();
    for (k, plex) in mads.iter().enumerate() {
        for (sp, subplex) in plex.iter().enumerate() {
            for (c, &m) in subplex.iter().enumerate() {
                if !m.is_nan() && !is_reference(plexes, k, sp, c, s) {
                    all.push(m);
                }
            }
        }
    }
    ChannelScale { medians, mads, global_mad: median_of(&mut all), groups: groups.len() }
}

/// Step 6 on ratios: MD or GN (None: as they are). SL+IRS works on abundances
/// ([`table`]).
pub fn normalize(groups: &[Group], plexes: &[Plex], how: Normalization, s: &IntegratorSettings) -> Vec<Group> {
    normalize_by(groups, plexes, how, s, None)
}

/// [`normalize`] by a given [`ChannelScale`] (else the groups' own)
pub fn normalize_by(
    groups: &[Group],
    plexes: &[Plex],
    how: Normalization,
    s: &IntegratorSettings,
    scale: Option<&ChannelScale>,
) -> Vec<Group> {
    let mut out = groups.to_vec();
    if !matches!(how, Normalization::Md | Normalization::Gn) || s.analysis != Analysis::Ratio {
        return out;
    }
    let own;
    let scale = match scale {
        Some(x) => x,
        None => {
            own = channel_scale(groups, plexes, s);
            &own
        }
    };
    for g in out.iter_mut() {
        for (k, plex) in g.values.iter_mut().enumerate() {
            for (sp, subplex) in plex.iter_mut().enumerate() {
                for (c, v) in subplex.iter_mut().enumerate() {
                    let m = scale.medians[k][sp][c];
                    if v.is_nan() {
                        continue;
                    }
                    if m.is_nan() {
                        *v = f64::NAN;
                        continue;
                    }
                    *v -= m;
                    if how == Normalization::Gn {
                        let mad = scale.mads[k][sp][c];
                        *v = if mad > 0.0 && !scale.global_mad.is_nan() { *v / mad * scale.global_mad } else { f64::NAN };
                    }
                }
            }
        }
    }
    out
}

/// The reference intensity of each group (step 7): the mean over all plexes of
/// its summed sub-plex reference intensities, a plex without one counted at
/// the smallest of the level (TMT-Integrator's calculateAvgAbundance; its
/// paper says the median)
pub fn reference_intensities(groups: &[Group]) -> Vec<f64> {
    let global_min = groups
        .iter()
        .flat_map(|g| g.ref_intensity.iter().flatten())
        .copied()
        .filter(|&r| r > 0.0)
        .fold(f64::INFINITY, f64::min);
    groups
        .iter()
        .map(|g| {
            let plexes = g.ref_intensity.len().max(1) as f64;
            g.ref_intensity
                .iter()
                .map(|subs| {
                    let total: f64 = subs.iter().sum();
                    if total > 0.0 {
                        total
                    } else if global_min.is_finite() {
                        global_min
                    } else {
                        0.0
                    }
                })
                .sum::<f64>()
                / plexes
        })
        .collect()
}

/// A report's values: per group, the values of every reported channel
/// (`[plex][subplex][channel]`) and its reference intensity
#[derive(Clone, Debug, PartialEq)]
pub struct Table {
    pub values: Vec<Vec<Vec<Vec<f64>>>>,
    pub reference: Vec<f64>,
}

/// TMT-Integrator's single-site reports (its generateSingleSite): each new
/// group is the median of the groups it collects (`members`: new key and the
/// indices of its groups), value by value, and of their reference intensities
pub fn collapse(groups: &[Group], members: &[(u32, Vec<usize>)]) -> Vec<Group> {
    members
        .iter()
        .filter(|(_, idx)| !idx.is_empty())
        .map(|(key, idx)| {
            let first = &groups[idx[0]];
            if idx.len() == 1 {
                return Group { key: *key, ..first.clone() };
            }
            let values = first
                .values
                .iter()
                .enumerate()
                .map(|(k, p)| {
                    p.iter()
                        .enumerate()
                        .map(|(sp, v)| {
                            (0..v.len())
                                .map(|c| {
                                    let mut x: Vec<f64> =
                                        idx.iter().map(|&g| groups[g].values[k][sp][c]).filter(|x| !x.is_nan()).collect();
                                    median_of(&mut x)
                                })
                                .collect()
                        })
                        .collect()
                })
                .collect();
            let ref_intensity = first
                .ref_intensity
                .iter()
                .enumerate()
                .map(|(k, p)| {
                    (0..p.len())
                        .map(|sp| {
                            let mut x: Vec<f64> =
                                idx.iter().map(|&g| groups[g].ref_intensity[k][sp]).filter(|&r| r > 0.0).collect();
                            if x.is_empty() {
                                0.0
                            } else {
                                median_of(&mut x)
                            }
                        })
                        .collect()
                })
                .collect();
            Group {
                key: *key,
                psms: idx.iter().map(|&g| groups[g].psms).sum(),
                max_probability: idx.iter().map(|&g| groups[g].max_probability).fold(0.0, f32::max),
                values,
                ref_intensity,
            }
        })
        .collect()
}

/// Step 7 and the reports' values: ratios (`abundance` false) or abundances,
/// log2 or not; SL+IRS gives abundances only
pub fn table(groups: &[Group], plexes: &[Plex], how: Normalization, abundance: bool, s: &IntegratorSettings) -> Table {
    table_collapsed(groups, plexes, how, abundance, s, None, None).1
}

/// [`table`], the normalized groups first collapsed into new ones (single
/// sites), MD and GN by a given scale (crosslinks: their plexes' linear
/// proteins'); returns the groups the table lists
pub fn table_collapsed(
    groups: &[Group],
    plexes: &[Plex],
    how: Normalization,
    abundance: bool,
    s: &IntegratorSettings,
    members: Option<&[(u32, Vec<usize>)]>,
    scale: Option<&ChannelScale>,
) -> (Vec<Group>, Table) {
    if how == Normalization::SlIrs {
        let groups = match members {
            Some(m) => collapse(groups, m),
            None => groups.to_vec(),
        };
        let t = sl_irs(&groups, plexes, s);
        return (groups, t);
    }
    let normalized = normalize_by(groups, plexes, how, s, scale);
    let normalized = match members {
        Some(m) => collapse(&normalized, m),
        None => normalized,
    };
    let t = values_table(&normalized, abundance, s);
    (normalized, t)
}

/// Ratios or abundances of normalized groups
fn values_table(normalized: &[Group], abundance: bool, s: &IntegratorSettings) -> Table {
    let reference = reference_intensities(normalized);
    let out_value = |v: f64, r: f64| -> f64 {
        if v.is_nan() {
            return f64::NAN;
        }
        match (s.analysis, abundance) {
            (Analysis::Abundance, _) => {
                if s.log2 {
                    if v > 0.0 {
                        v.log2()
                    } else {
                        f64::NAN
                    }
                } else {
                    v
                }
            }
            (Analysis::Ratio, false) => {
                if s.log2 {
                    v
                } else {
                    v.exp2()
                }
            }
            (Analysis::Ratio, true) => {
                if s.log2 {
                    v + r.log2()
                } else {
                    v.exp2() * r
                }
            }
        }
    };
    let values = normalized
        .iter()
        .zip(&reference)
        .map(|(g, &r)| g.values.iter().map(|p| p.iter().map(|sp| sp.iter().map(|&v| out_value(v, r)).collect()).collect()).collect())
        .collect();
    let reference = reference.iter().map(|&r| if s.log2 && r > 0.0 { r.log2() } else { r }).collect();
    Table { values, reference }
}

/// SL+IRS (Plubell et al., Mol Cell Proteomics 2017) on each plex's abundances
/// (ratio times the plex's own reference intensity, or the intensities
/// themselves): each channel scaled so that its total over the groups is the
/// mean total of all channels (sample loading); then each group's sub-plexes
/// scaled so that their reference (the reference channel, or the mean of their
/// channels) is the geometric mean of the plexes' (internal reference
/// scaling). TMT-Integrator's own SL+IRS differs.
fn sl_irs(groups: &[Group], plexes: &[Plex], s: &IntegratorSettings) -> Table {
    let global_min = groups
        .iter()
        .flat_map(|g| g.ref_intensity.iter().flatten())
        .copied()
        .filter(|&r| r > 0.0)
        .fold(f64::INFINITY, f64::min);
    // abundances per plex
    let mut a: Vec<Vec<Vec<Vec<f64>>>> = groups
        .iter()
        .map(|g| {
            g.values
                .iter()
                .enumerate()
                .map(|(k, p)| {
                    p.iter()
                        .enumerate()
                        .map(|(sp, v)| {
                            let r = g.ref_intensity[k][sp];
                            let r = if r > 0.0 { r } else { global_min };
                            v.iter()
                                .map(|&x| match s.analysis {
                                    Analysis::Ratio => {
                                        if x.is_nan() || !r.is_finite() {
                                            f64::NAN
                                        } else {
                                            x.exp2() * r
                                        }
                                    }
                                    Analysis::Abundance => {
                                        if x > 0.0 {
                                            x
                                        } else {
                                            f64::NAN
                                        }
                                    }
                                })
                                .collect()
                        })
                        .collect()
                })
                .collect()
        })
        .collect();
    // sample loading
    let mut totals: Vec<Vec<Vec<f64>>> =
        plexes.iter().map(|p| p.subplexes.iter().map(|sp| vec![0.0; sp.channels.len()]).collect()).collect();
    for g in &a {
        for (k, p) in g.iter().enumerate() {
            for (sp, v) in p.iter().enumerate() {
                for (c, &x) in v.iter().enumerate() {
                    if !x.is_nan() {
                        totals[k][sp][c] += x;
                    }
                }
            }
        }
    }
    let positive: Vec<f64> = totals.iter().flatten().flatten().copied().filter(|&t| t > 0.0).collect();
    let target = if positive.is_empty() { 0.0 } else { positive.iter().sum::<f64>() / positive.len() as f64 };
    for g in a.iter_mut() {
        for (k, p) in g.iter_mut().enumerate() {
            for (sp, v) in p.iter_mut().enumerate() {
                for (c, x) in v.iter_mut().enumerate() {
                    let t = totals[k][sp][c];
                    if !x.is_nan() && t > 0.0 {
                        *x *= target / t;
                    }
                }
            }
        }
    }
    // internal reference scaling
    let mut reference = Vec::with_capacity(a.len());
    for g in a.iter_mut() {
        let refs: Vec<Vec<f64>> = g
            .iter()
            .enumerate()
            .map(|(k, p)| {
                p.iter()
                    .enumerate()
                    .map(|(sp, v)| match plexes[k].subplexes[sp].reference.filter(|_| s.reference == Reference::Sample) {
                        Some(r) => {
                            let at = plexes[k].subplexes[sp].channels.iter().position(|&c| c == r);
                            at.map_or(f64::NAN, |i| v[i])
                        }
                        None => {
                            let present: Vec<f64> = v.iter().copied().filter(|x| !x.is_nan()).collect();
                            if present.is_empty() {
                                f64::NAN
                            } else {
                                present.iter().sum::<f64>() / present.len() as f64
                            }
                        }
                    })
                    .collect()
            })
            .collect();
        let logs: Vec<f64> = refs.iter().flatten().copied().filter(|r| r.is_finite() && *r > 0.0).map(f64::ln).collect();
        let geomean = if logs.is_empty() { f64::NAN } else { (logs.iter().sum::<f64>() / logs.len() as f64).exp() };
        for (k, p) in g.iter_mut().enumerate() {
            for (sp, v) in p.iter_mut().enumerate() {
                let r = refs[k][sp];
                let factor = if r.is_finite() && r > 0.0 && geomean.is_finite() { geomean / r } else { f64::NAN };
                for x in v.iter_mut() {
                    *x = if x.is_nan() || factor.is_nan() { f64::NAN } else { *x * factor };
                }
            }
        }
        reference.push(if s.log2 && geomean > 0.0 { geomean.log2() } else { geomean });
    }
    if s.log2 {
        for g in a.iter_mut() {
            for v in g.iter_mut().flatten().flatten() {
                *v = if *v > 0.0 { v.log2() } else { f64::NAN };
            }
        }
    }
    Table { values: a, reference }
}

/// The groups a report lists: the best PSM's probability reaches
/// `min_best_probability`, and there is a reference intensity
pub fn reported(groups: &[Group], s: &IntegratorSettings) -> Vec<bool> {
    let reference = reference_intensities(groups);
    groups
        .iter()
        .zip(reference)
        .map(|(g, r)| g.max_probability >= s.min_best_probability && r > 0.0)
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    fn plex(n: usize, reference: Option<usize>) -> Plex {
        Plex { name: "p".into(), subplexes: vec![Subplex { channels: (0..n).collect(), reference, label: 0 }] }
    }

    fn psm(plex: usize, run: usize, ion: u64, intensities: Vec<f32>) -> QuantPsm {
        QuantPsm {
            plex,
            run,
            ion,
            probability: 0.99,
            purity: Some(0.9),
            labelled: true,
            overlabelled: false,
            unique: true,
            gene_category: 2,
            excluded: false,
            ntt: 2,
            carries_mod: true,
            rt: 10.0,
            ms1: 1e6,
            intensities,
            resolution: Vec::new(),
            snr: Vec::new(),
            label: 0,
        }
    }

    /// Hyperplexing: a light and a heavy (SILAC) sub-plex of the same TMT
    /// channels; each PSM fills its own label's, and a group gets both
    #[test]
    fn hyperplexing_fills_each_labels_subplexes() {
        let both = Plex {
            name: "p".into(),
            subplexes: vec![
                Subplex { channels: vec![0, 1, 2], reference: None, label: 0 },
                Subplex { channels: vec![0, 1, 2], reference: None, label: 1 },
            ],
        };
        let s = IntegratorSettings { reference: Reference::Average, min_percent: 0.0, best_psm: false, ..Default::default() };
        let light = psm(0, 0, 1, vec![100.0, 200.0, 400.0]);
        let heavy = QuantPsm { label: 1, ion: 2, ms1: 5e5, ..psm(0, 0, 2, vec![400.0, 200.0, 100.0]) };
        let psms = vec![light, heavy];
        let plexes = vec![both];
        let (fates, _) = filter(&psms, &plexes, &s);
        assert_eq!(fates, vec![Fate::Used, Fate::Used]);
        let rows = ratios(&psms, &fates, &plexes, &s);
        // the light PSM: its values in sub-plex 0, none in the heavy one
        assert!(rows[0].values[0].iter().all(|v| v.is_finite()) && rows[0].values[1].iter().all(|v| v.is_nan()));
        assert!(rows[1].values[0].iter().all(|v| v.is_nan()) && rows[1].values[1].iter().all(|v| v.is_finite()));
        assert!(rows[0].ref_intensity[1] == 0.0 && rows[1].ref_intensity[0] == 0.0);
        let groups = aggregate(&psms, &rows, &[Some(7), Some(7)], &plexes, &s);
        assert_eq!(groups.len(), 1);
        let g = &groups[0];
        // light rises across the channels, heavy falls
        assert!(g.values[0][0][2] > g.values[0][0][0] && g.values[0][1][2] < g.values[0][1][0], "{:?}", g.values);
        assert!(g.ref_intensity[0][0] > 0.0 && g.ref_intensity[0][1] > 0.0);
    }

    #[test]
    fn step_1_filters_in_tmt_integrators_order_and_keeps_the_best_psm() {
        let plexes = vec![plex(3, None)];
        let mut psms: Vec<QuantPsm> = (0..20).map(|i| psm(0, 0, i, vec![100.0 + i as f32; 3])).collect();
        psms[1].purity = Some(0.4);
        psms[2].probability = 0.5;
        psms[3].labelled = false;
        psms[4].excluded = true;
        // the same ion as PSM 19 (the most intense of the plex), in the same run
        psms[5].ion = 19;
        psms[6].ion = 19;
        psms[6].run = 1;
        // no MS1 scan: purity unknown, not filtered
        psms[7].purity = None;
        let (fates, thresholds) = filter(&psms, &plexes, &IntegratorSettings::default());
        // 5% of 20: the lowest PSM (sum 300) is below the second lowest (303)
        assert_eq!(thresholds[0], 303.0);
        assert_eq!(fates[0], Fate::LowIntensity);
        assert_eq!(fates[1], Fate::Purity);
        assert_eq!(fates[2], Fate::Probability);
        assert_eq!(fates[3], Fate::Unlabelled);
        assert_eq!(fates[4], Fate::ExcludedProtein);
        assert_eq!(fates[5], Fate::NotBest);
        // another run: kept
        assert_eq!(fates[6], Fate::Used);
        assert_eq!(fates[7], Fate::Used);
        assert_eq!(fates[19], Fate::Used);
        // a reference sample of 0 intensity
        let plexes = vec![plex(3, Some(2))];
        let mut psms = vec![psm(0, 0, 1, vec![10.0, 20.0, 0.0])];
        psms.push(psm(0, 0, 2, vec![10.0, 20.0, 5.0]));
        let s = IntegratorSettings { reference: Reference::Sample, min_percent: 0.0, ..Default::default() };
        let (fates, _) = filter(&psms, &plexes, &s);
        assert_eq!(fates, vec![Fate::NoReference, Fate::Used]);
        // no reporter signal at all: no virtual reference either
        let psms = vec![psm(0, 0, 1, vec![0.0, 0.0, 0.0]), psm(0, 0, 2, vec![1.0, 0.0, 0.0])];
        let (fates, _) = filter(&psms, &plexes, &IntegratorSettings { min_percent: 0.0, ..Default::default() });
        assert_eq!(fates, vec![Fate::NoReference, Fate::Used]);
    }

    #[test]
    fn resolution_and_snr_filters_as_tmt_integrator() {
        let plexes = vec![plex(2, None)];
        let s = IntegratorSettings { min_resolution: 45000.0, min_snr: 1000.0, min_percent: 0.0, ..Default::default() };
        let mut a = psm(0, 0, 1, vec![1.0, 1.0]);
        a.snr = vec![600.0, 600.0];
        a.resolution = vec![60000.0, 50000.0];
        let mut b = a.clone();
        b.snr = vec![400.0, 500.0];
        let mut c = a.clone();
        c.resolution = vec![60000.0, 30000.0];
        // a low-resolution channel with S/N below 1 does not count
        let mut d = c.clone();
        d.snr = vec![1200.0, 0.5];
        let mut all = vec![a, b, c, d];
        for (i, p) in all.iter_mut().enumerate() {
            p.ion = i as u64;
        }
        let (fates, _) = filter(&all, &plexes, &s);
        assert_eq!(fates, vec![Fate::Used, Fate::ResolutionOrSnr, Fate::ResolutionOrSnr, Fate::Used]);
    }

    #[test]
    fn ratios_to_a_virtual_or_sample_reference() {
        let plexes = vec![plex(4, Some(3))];
        let p = psm(0, 0, 1, vec![100.0, 200.0, 0.0, 400.0]);
        let fates = vec![Fate::Used];
        // the mean of the channels above 0: 700 / 3
        let r = ratios(&[p.clone()], &fates, &plexes, &IntegratorSettings { ms1_intensity: false, ..Default::default() });
        let mean = 700.0f64 / 3.0;
        assert!((r[0].values[0][0] - (100.0 / mean).log2()).abs() < 1e-12);
        assert!(r[0].values[0][2].is_nan());
        assert!((r[0].ref_intensity[0] - mean).abs() < 1e-9);
        let s = IntegratorSettings { reference: Reference::Sample, ..Default::default() };
        let r = ratios(&[p.clone()], &fates, &plexes, &s);
        assert!((r[0].values[0][1] - (-1.0)).abs() < 1e-12);
        assert_eq!(r[0].values[0][3], 0.0);
        // MS1 1e6 weighted by the reference's share, 400 of 700
        assert!((r[0].ref_intensity[0] - 1e6 * 400.0 / 700.0).abs() < 1e-6);
        let s = IntegratorSettings { reference: Reference::Sum, ms1_intensity: false, ..Default::default() };
        assert_eq!(ratios(&[p.clone()], &fates, &plexes, &s)[0].ref_intensity[0], 700.0);
        let s = IntegratorSettings { reference: Reference::Median, ms1_intensity: false, ..Default::default() };
        assert_eq!(ratios(&[p], &fates, &plexes, &s)[0].ref_intensity[0], 200.0);
    }

    #[test]
    fn plexes_with_few_precursor_intensities_take_the_ms2_reference() {
        let plexes = vec![plex(2, None), plex(2, None)];
        let mut psms: Vec<QuantPsm> = (0..4).map(|i| psm(0, 0, i, vec![100.0, 300.0])).collect();
        psms.extend((0..4).map(|i| psm(1, 1, i, vec![100.0, 300.0])));
        // plex 1: one PSM of four with an MS1 peak
        for p in psms.iter_mut().skip(5) {
            p.ms1 = 0.0;
        }
        let s = IntegratorSettings { min_percent: 0.0, ..Default::default() };
        let (fates, _) = filter(&psms, &plexes, &s);
        assert_eq!(ms1_plexes(&psms, &fates, &plexes), vec![(true, 4, 4), (false, 1, 4)]);
        let rows = ratios(&psms, &fates, &plexes, &s);
        // plex 0: MS1 1e6 times the mean's share (200 of 400); plex 1: the mean, 200
        assert!((rows[0].ref_intensity[0] - 5e5).abs() < 1e-6);
        assert_eq!(rows[4].ref_intensity[0], 200.0);
    }

    #[test]
    fn iqr_and_weighted_median_follow_tmt_integrator() {
        // halves 1,2,3 and 4,5,100: Q1 2, Q3 5, IQR 3: 100 is out
        let (lo, hi) = iqr_bounds(&[5.0, 1.0, 100.0, 3.0, 2.0, 4.0]);
        assert_eq!((lo, hi), (-2.5, 9.5));
        assert_eq!(weighted_median(&[(1.0, 1.0)]), 1.0);
        assert_eq!(weighted_median(&[(1.0, 1.0), (3.0, 9.0)]), 2.0);
        // sorted 1 (w 1), 2 (w 1), 3 (w 8): the cumulative weight reaches 0.5 at 3
        assert_eq!(weighted_median(&[(3.0, 8.0), (1.0, 1.0), (2.0, 1.0)]), 3.0);
        assert_eq!(weighted_median(&[(3.0, 0.0), (1.0, 0.0), (2.0, 0.0)]), 2.0);
    }

    #[test]
    fn groups_take_out_outliers_and_their_top_3_reference_intensities() {
        let plexes = vec![plex(2, None)];
        let ints = [vec![100.0, 100.0], vec![100.0, 110.0], vec![100.0, 90.0], vec![100.0, 105.0], vec![100.0, 3000.0]];
        let mut psms: Vec<QuantPsm> = ints.iter().enumerate().map(|(i, v)| psm(0, 0, i as u64, v.clone())).collect();
        for (i, p) in psms.iter_mut().enumerate() {
            p.ms1 = 1e6 * (i + 1) as f64;
        }
        let s = IntegratorSettings { min_percent: 0.0, ..Default::default() };
        let (fates, _) = filter(&psms, &plexes, &s);
        let rows = ratios(&psms, &fates, &plexes, &s);
        let keys = vec![Some(7); psms.len()];
        let groups = aggregate(&psms, &rows, &keys, &plexes, &s);
        assert_eq!(groups.len(), 1);
        assert_eq!((groups[0].key, groups[0].psms), (7, 5));
        // channel 2's ratios without the 3000 outlier
        let expected: Vec<f64> = ints[..4].iter().map(|v| (v[1] as f64 / ((v[0] + v[1]) as f64 / 2.0)).log2()).collect();
        let mut e = expected.clone();
        let m = median_of(&mut e);
        assert!((groups[0].values[0][0][1] - m).abs() < 1e-12, "{} {m}", groups[0].values[0][0][1]);
        // reference intensity: MS1 times the mean's share (1/2), top 3: 5, 4, 3 (x 1e6 / 2)
        assert!((groups[0].ref_intensity[0][0] - 6e6).abs() < 1e-3, "{}", groups[0].ref_intensity[0][0]);
        let no_outliers = IntegratorSettings { outlier_removal: false, ..s.clone() };
        let g = aggregate(&psms, &rows, &keys, &plexes, &no_outliers);
        assert!(g[0].values[0][0][1] > groups[0].values[0][0][1]);
    }

    fn group(key: u32, values: Vec<f64>, reference: f64) -> Group {
        Group { key, psms: 1, max_probability: 0.99, values: vec![vec![values]], ref_intensity: vec![vec![reference]] }
    }

    #[test]
    fn md_gn_and_abundances() {
        let plexes = vec![plex(2, None)];
        let groups = vec![group(0, vec![1.0, -1.0], 4.0), group(1, vec![3.0, 0.0], 16.0), group(2, vec![2.0, f64::NAN], 0.0)];
        let s = IntegratorSettings::default();
        // channel medians 2 and -0.5
        let md = normalize(&groups, &plexes, Normalization::Md, &s);
        assert_eq!(md[0].values[0][0], vec![-1.0, -0.5]);
        assert_eq!(md[1].values[0][0], vec![1.0, 0.5]);
        assert!(md[2].values[0][0][1].is_nan());
        // MADs 1 and 0.5, global 0.75
        let gn = normalize(&groups, &plexes, Normalization::Gn, &s);
        assert_eq!(gn[0].values[0][0], vec![-0.75, -0.75]);
        // abundance = ratio + log2 reference; group 2 takes the smallest
        // reference intensity (4)
        let t = table(&groups, &plexes, Normalization::None, true, &s);
        assert_eq!(t.reference, vec![2.0, 4.0, 2.0]);
        assert_eq!(t.values[1][0][0], vec![7.0, 4.0]);
        assert_eq!(t.values[2][0][0][0], 4.0);
        let t = table(&groups, &plexes, Normalization::None, false, &IntegratorSettings { log2: false, ..s.clone() });
        assert_eq!(t.values[0][0][0], vec![2.0, 0.5]);
        assert!(reported(&groups, &s).iter().all(|&r| r));
        let strict = IntegratorSettings { min_best_probability: 0.995, ..s };
        assert!(reported(&groups, &strict).iter().all(|&r| !r));
    }

    #[test]
    fn a_given_scale_normalizes_few_groups() {
        let plexes = vec![plex(2, None)];
        let groups = vec![group(0, vec![1.0, -1.0], 4.0)];
        let scale = ChannelScale { medians: vec![vec![vec![0.5, -0.5]]], mads: vec![vec![vec![1.0, 2.0]]], global_mad: 1.0, groups: 100 };
        let s = IntegratorSettings::default();
        let md = normalize_by(&groups, &plexes, Normalization::Md, &s, Some(&scale));
        assert_eq!(md[0].values[0][0], vec![0.5, -0.5]);
        let gn = normalize_by(&groups, &plexes, Normalization::Gn, &s, Some(&scale));
        assert_eq!(gn[0].values[0][0], vec![0.5, -0.25]);
        // the groups' own scale: centred on themselves
        let own = channel_scale(&groups, &plexes, &s);
        assert_eq!(own.medians[0][0], vec![1.0, -1.0]);
    }

    #[test]
    fn sl_irs_equalizes_channel_totals_and_plex_references() {
        // two plexes of 2 channels, ratios 0 everywhere: abundances = the
        // plexes' reference intensities, which IRS brings to their geometric mean
        let plexes = vec![plex(2, None), plex(2, None)];
        let groups = vec![
            Group {
                key: 0,
                psms: 2,
                max_probability: 1.0,
                values: vec![vec![vec![0.0, 0.0]], vec![vec![0.0, 0.0]]],
                ref_intensity: vec![vec![100.0], vec![400.0]],
            },
            Group {
                key: 1,
                psms: 2,
                max_probability: 1.0,
                values: vec![vec![vec![1.0, -1.0]], vec![vec![0.0, 0.0]]],
                ref_intensity: vec![vec![50.0], vec![50.0]],
            },
        ];
        let s = IntegratorSettings { log2: false, ..Default::default() };
        let t = table(&groups, &plexes, Normalization::SlIrs, true, &s);
        // IRS: each group's plexes have the same reference (the mean of their
        // channels), the geometric mean of the plexes' after SL
        for g in &t.values {
            let mean = |p: &Vec<f64>| p.iter().sum::<f64>() / p.len() as f64;
            assert!((mean(&g[0][0]) - mean(&g[1][0])).abs() < 1e-9, "{g:?}");
        }
        // SL: plex 0's channel totals were 200 and 125, plex 1's 450 and 450
        // (mean 306.25); group 1's plex 0 channels 100 and 25 become 153.125
        // and 61.25 before IRS, a ratio of 2.5
        let g1 = &t.values[1][0][0];
        assert!((g1[0] / g1[1] - 2.5).abs() < 1e-9, "{g1:?}");
        // one plex whose channels have equal totals: ratios kept
        let one = vec![plex(2, None)];
        let groups = vec![group(0, vec![1.0, -1.0], 8.0), group(1, vec![-1.0, 1.0], 8.0)];
        let t = table(&groups, &one, Normalization::SlIrs, true, &s);
        assert!((t.values[0][0][0][0] / t.values[0][0][0][1] - 4.0).abs() < 1e-9);
    }
}
