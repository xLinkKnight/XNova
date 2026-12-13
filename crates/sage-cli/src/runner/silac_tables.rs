//! Labeling (SILAC, dimethyl) tables, written when the database has labels.
//!
//! XNova's own, with the columns they always had:
//!
//! - `silac.sage.tsv`: one row per peptide (its light form: labels removed,
//!   other modifications kept) identified in any channel, with its MS1
//!   intensity in every channel and run, and each labelled channel's ratio to
//!   light per run.
//! - `silac_proteins.sage.tsv`: per protein group, the median ratio of its
//!   peptides per run (the peptides as **Peptide-protein uniqueness** picks
//!   them: unique+razor by default, as the label-free tables), and how many
//!   gave one.
//! - `crosslinks.silac.tsv`: the same per crosslinked species (peptide pair,
//!   loop-linked peptide or multivalent species; link-site isomers have the
//!   same MS1 signal and share a row).
//! - `crosslinks_silac_residue_pairs.tsv` and
//!   `crosslinks_silac_protein_pairs.tsv`: per pair of linked residues and per
//!   pair of proteins, per sample of the experiment design: each channel's
//!   intensity (summed over the species that link them) and the median ratio
//!   of their species to light.
//!
//! FragPipe's label tables (`fragpipe_tables`, on by default; [`super::label_tables`]).
//!
//! Identifications pass at the LFQ `peptide_q_value` (spectrum and peptide
//! q-values; crosslinks: crosslink q-value), rank 1, targets only, each with
//! its MS2 scan's FAIMS voltage. All channels of a species are integrated over
//! one MS1 peak ([`sage_core::silac::quantify`]), the weaker ones by their
//! robust ratio to a run's most intense one, and a channel keeps its intensity
//! in a run only where its own peak is one (min scans, min isotopes, min
//! spectral angle; as in the label tables) and its trace follows the most
//! intense channel's (`min_channel_correlation`); with `requantify` off, only
//! the channels a run identified itself keep their intensity there
//! ([`sage_core::silac::keep_identified`]).

use super::crosslink_export::ExportContext;
use super::label_tables::{self, LinearPsm};
use super::Runner;
use sage_cloudpath::Url;
use sage_core::crosslink::{CrosslinkMatch, CrosslinkSettings, LinkKind, PairClass};
use sage_core::database::{IndexedDatabase, PeptideIx};
use sage_core::mass::{composition, Composition};
use sage_core::ms1quant::proteins::{crosslink_design, design, label_conditions, protein_sets, Design, LabelConditions, ProteinSets};
use sage_core::ms1quant::Uniqueness;
use sage_core::peptide::Peptide;
use sage_core::scoring::Feature;
use sage_core::silac::{self, Identified, Labels, SilacQuant};
use sage_core::spectrum::ProcessedSpectrum;
use std::collections::{BTreeMap, BTreeSet, HashMap};

/// What a row names: the species and its proteins
#[derive(Clone, Debug)]
struct Named {
    /// `linear`, `crosslink`, `loop`, `multivalent`
    kind: &'static str,
    /// The light form(s), as in `results.sage.tsv`
    name: String,
    proteins: String,
}

pub(super) fn envelope<'a>(sequences: impl Iterator<Item = &'a [u8]>, extra: (u16, u16)) -> [f32; 3] {
    let c: Composition = sequences.flat_map(|s| s.iter()).map(|&r| composition(r)).sum();
    sage_core::isotopes::peptide_isotopes(c.carbon + extra.0, c.sulfur + extra.1)
}

/// Mass of the light form in every channel
pub(super) fn masses(labels: &Labels, lights: &[Peptide], extra: f32) -> Vec<f32> {
    let light = lights.iter().map(|p| p.monoisotopic).sum::<f32>() + extra;
    (0..labels.len() as u8).map(|c| light + lights.iter().map(|p| labels.shift(p, c)).sum::<f32>()).collect()
}

/// The channel name of a peptide (`""` without labelled residues)
pub(super) fn channel_name(db: &IndexedDatabase, ix: PeptideIx) -> String {
    match (&db.silac, db.silac_channel(ix)) {
        (Some(labels), Some(c)) => labels.names[c as usize].clone(),
        _ => String::new(),
    }
}

/// The channel name of a crosslinked species: its peptides' channel, `mixed`
/// if they differ
pub(super) fn species_channel(db: &IndexedDatabase, peptides: &[PeptideIx]) -> String {
    let channels: BTreeSet<String> = peptides.iter().map(|&p| channel_name(db, p)).filter(|c| !c.is_empty()).collect();
    match channels.len() {
        0 => String::new(),
        1 => channels.into_iter().next().unwrap(),
        _ => "mixed".into(),
    }
}

/// The FAIMS compensation voltage of an identification: its run, MS2 scan id
/// and retention time (`None` without FAIMS)
type VoltageOf<'a> = &'a dyn Fn(usize, &str, f32) -> Option<f32>;

/// Linear PSMs to quantify: targets of rank 1 at the q-value cutoff with a
/// labelled site
fn linear_psms(db: &IndexedDatabase, labels: &Labels, features: &[Feature], q: f32, voltage: VoltageOf) -> Vec<LinearPsm> {
    let mut psms = Vec::new();
    for f in features.iter().filter(|f| f.label == 1 && f.rank == 1 && f.spectrum_q <= q && f.peptide_q <= q) {
        let peptide = &db[f.peptide_idx];
        let Some(channel) = labels.channel(peptide) else { continue };
        let light = labels.unlabel(peptide);
        let name = light.display(&db.modifications).to_string();
        let groups = f
            .protein_groups
            .clone()
            .unwrap_or_else(|| peptide.proteins(&db.decoy_tag, db.generate_decoys))
            .split(';')
            .filter(|g| !g.is_empty())
            .map(str::to_string)
            .collect();
        psms.push(LinearPsm {
            name,
            light,
            channel,
            charge: f.charge,
            file_id: f.file_id,
            rt: f.rt,
            ims: f.ims,
            score: f.hyperscore as f32,
            probability: 1.0 - 10f32.powf(f.posterior_error),
            proteins: peptide.proteins(&db.decoy_tag, db.generate_decoys),
            groups,
            faims_cv: voltage(f.file_id, &f.spec_id, f.rt),
        });
    }
    psms
}

/// One identification per PSM, keyed by its light form (`by_ion`: and its
/// charge, traced at that charge only)
fn identified(labels: &Labels, psms: &[LinearPsm], by_ion: bool) -> Vec<Identified> {
    psms.iter()
        .map(|p| Identified {
            key: match by_ion {
                true => format!("{}/{}", p.name, p.charge),
                false => p.name.clone(),
            },
            channel: p.channel,
            file_id: p.file_id,
            rt: p.rt,
            ims: p.ims,
            score: p.score,
            masses: masses(labels, std::slice::from_ref(&p.light), 0.0),
            envelope: envelope(std::iter::once(&p.light.sequence[..]), (0, 0)),
            charge: by_ion.then_some(p.charge),
            faims_cv: p.faims_cv,
        })
        .collect()
}

/// A crosslinked species' pair of linked residues, as the label-free pair
/// tables name it: proteins and absolute positions of each side (A-B and
/// B-A as one), and the link type
#[derive(Clone, Debug, Default, PartialEq, Eq, PartialOrd, Ord)]
struct ResiduePair {
    proteins_a: String,
    position_a: String,
    proteins_b: String,
    position_b: String,
}

fn residue_pair(ctx: &ExportContext, m: &CrosslinkMatch) -> (ResiduePair, &'static str) {
    let db = ctx.db;
    let proteins_a = db[m.alpha].proteins(&db.decoy_tag, db.generate_decoys);
    let position_a = ctx.absolute_positions(m.alpha, &[m.alpha_site]);
    let (proteins_b, position_b, kind) = match (m.kind, m.beta) {
        (LinkKind::Inter, Some(b)) => (
            db[b].proteins(&db.decoy_tag, db.generate_decoys),
            ctx.absolute_positions(b, &[m.beta_site]),
            if m.intra_protein { "intra" } else { "inter" },
        ),
        _ => (proteins_a.clone(), ctx.absolute_positions(m.alpha, &[m.beta_site]), "loop"),
    };
    let (a, b) = if (proteins_a.as_str(), position_a.as_str()) <= (proteins_b.as_str(), position_b.as_str()) {
        ((proteins_a, position_a), (proteins_b, position_b))
    } else {
        ((proteins_b, position_b), (proteins_a, position_a))
    };
    (ResiduePair { proteins_a: a.0, position_a: a.1, proteins_b: b.0, position_b: b.1 }, kind)
}

/// Where a crosslinked species' channels come from
enum Channels<'a> {
    /// SILAC (or dimethyl) labels on its peptides
    Silac(&'a Labels),
    /// The light and heavy forms of an isotope-labelled linker
    /// (`heavy_linker`, the heavy form's extra mass per link)
    Linker(f32),
}

/// Crosslink matches to quantify (a species whose peptides are in different
/// channels is not), and how many such mixed matches there were
fn crosslink_ids(
    db: &IndexedDatabase,
    channels_of: &Channels,
    matches: &[CrosslinkMatch],
    settings: &CrosslinkSettings,
    q: f32,
    voltage: VoltageOf,
) -> (Vec<Identified>, Vec<Named>, Vec<usize>, usize) {
    let (linker_c, linker_s) = settings.linker_composition();
    let mut ids = Vec::new();
    let mut named = Vec::new();
    let mut csms = Vec::new();
    let mut mixed = 0;
    for (index, m) in matches.iter().enumerate().filter(|(_, m)| m.class == PairClass::TT && m.rank == 1 && m.crosslink_q <= q) {
        let peptides: Vec<PeptideIx> = match &m.species {
            Some(s) => s.peptides.clone(),
            None => std::iter::once(m.alpha).chain(m.beta).collect(),
        };
        let links = m.species.as_ref().map_or(1, |s| s.links.len()) as u16;
        let (channel, lights, species_masses) = match channels_of {
            Channels::Silac(labels) => {
                let channels: BTreeSet<u8> = peptides.iter().filter_map(|&p| db.silac_channel(p)).collect();
                if channels.len() > 1 {
                    mixed += 1;
                }
                let (Some(&channel), 1) = (channels.iter().next(), channels.len()) else { continue };
                let lights: Vec<Peptide> = peptides.iter().map(|&p| labels.unlabel(&db[p])).collect();
                let species_masses = masses(labels, &lights, settings.linker_mass() * links as f32);
                (channel, lights, species_masses)
            }
            // each link one linker molecule: all light or all heavy
            Channels::Linker(shift) => {
                let lights: Vec<Peptide> = peptides.iter().map(|&p| db[p].clone()).collect();
                let light = lights.iter().map(|p| p.monoisotopic).sum::<f32>() + settings.linker_mass() * links as f32;
                (m.linker_label, lights, vec![light, light + shift * links as f32])
            }
        };
        let mut shown: Vec<String> = lights.iter().map(|p| p.display(&db.modifications).to_string()).collect();
        let kind = match m.kind {
            LinkKind::Inter => "crosslink",
            LinkKind::Loop => "loop",
            LinkKind::Multi => "multivalent",
        };
        let proteins = peptides
            .iter()
            .map(|&p| db[p].proteins(&db.decoy_tag, db.generate_decoys))
            .collect::<Vec<_>>()
            .join(" – ");
        let name = shown.join(" – ");
        shown.sort();
        ids.push(Identified {
            key: format!("{kind}:{}", shown.join("|")),
            channel,
            file_id: m.file_id,
            rt: m.rt,
            ims: m.ims,
            score: m.hyperscore as f32,
            masses: species_masses,
            envelope: envelope(lights.iter().map(|p| &p.sequence[..]), (linker_c * links, linker_s * links)),
            charge: None,
            faims_cv: voltage(m.file_id, &m.spec_id, m.rt),
        });
        named.push(Named { kind, name, proteins });
        csms.push(index);
    }
    (ids, named, csms, mixed)
}

/// How much later the heavy form of an isotope-labelled linker elutes than
/// the light one (minutes; deuterated forms come out earlier, so negative),
/// and from how many species: the median, over the species identified in
/// both forms in one run, of the heavy identifications' median retention time
/// less the light ones'. 0 from none.
fn linker_rt_offset(ids: &[Identified]) -> (f32, usize) {
    let mut times: HashMap<(&str, usize), [Vec<f32>; 2]> = HashMap::new();
    for id in ids.iter().filter(|id| id.channel <= 1) {
        times.entry((id.key.as_str(), id.file_id)).or_default()[id.channel as usize].push(id.rt);
    }
    let median = |v: &mut Vec<f32>| -> f32 {
        v.sort_by(f32::total_cmp);
        let n = v.len();
        if n % 2 == 1 { v[n / 2] } else { (v[n / 2 - 1] + v[n / 2]) / 2.0 }
    };
    let mut diffs: Vec<f32> = times
        .into_values()
        .filter(|[l, h]| !l.is_empty() && !h.is_empty())
        .map(|[mut l, mut h]| median(&mut h) - median(&mut l))
        .collect();
    match diffs.len() {
        0 => (0.0, 0),
        n => (median(&mut diffs), n),
    }
}

/// The heavy form's retention-time offset (minutes) at which the most
/// species have both forms quantified, the weaker following the stronger's
/// trace (`min_channel_correlation`), and how many: offsets from 0 to 1.5
/// times `by_ids` (the identifications' estimate, [`linker_rt_offset`]), in
/// steps of 2 s; ties go to the offset nearer 0. The identifications run
/// ahead of the peaks: on PRIDE PXD004107 (BS3-d0/d4) the heavy forms were
/// identified 26 s before the light ones, and their peaks came out 10 to 15 s
/// before.
fn best_linker_offset(ids: &[Identified], lfq: &sage_core::lfq::LfqSettings, ms1: &[ProcessedSpectrum], n_files: usize, charge: (u8, u8), by_ids: f32) -> (f32, usize) {
    let step = 2.0 / 60.0;
    let steps = ((1.5 * by_ids.abs()) / step).ceil() as usize;
    let mut best = (0.0f32, 0usize);
    for k in 0..=steps {
        let offset = by_ids.signum() * k as f32 * step;
        let quants = silac::quantify(ids, lfq, ms1, n_files, charge, false, &[0.0, offset]);
        let both = quants.iter().filter(|q| q.areas.iter().any(|a| a.len() >= 2 && a[0] > 0.0 && a[1] > 0.0)).count();
        if both > best.1 {
            best = (offset, both);
        }
    }
    best
}

/// A float cell, empty when there is none
fn cell(x: Option<f64>) -> String {
    x.map(|x| x.to_string()).unwrap_or_default()
}

/// A species' intensities per sample of `design` (`[sample][channel]`):
/// summed over the sample's runs (fractions)
fn sample_areas(q: &SilacQuant, design: &Design, n_ch: usize) -> Vec<Vec<f64>> {
    let mut out = vec![vec![0.0f64; n_ch]; design.samples.len()];
    for (run, areas) in q.areas.iter().enumerate() {
        let Some(sample) = design.run_sample.get(run).copied().flatten() else { continue };
        for (c, &a) in areas.iter().enumerate().take(n_ch) {
            out[sample][c] += a;
        }
    }
    out
}

/// Label swaps: the columns of each condition over the reference whichever
/// label carries them, per sample of the design (`<sample> <condition>/<reference>`)
/// and over the samples (`<condition>/<reference>`: their median, how many
/// gave one, and the log2 spread of their ratios: replicates that disagree,
/// label-swapped ones especially, show a quantification problem)
struct Oriented<'a> {
    lc: &'a LabelConditions,
    design: &'a Design,
    pairs: Vec<(usize, usize)>,
}

impl<'a> Oriented<'a> {
    fn new(lc: &'a LabelConditions, design: &'a Design) -> Self {
        Oriented { lc, design, pairs: lc.pairs() }
    }

    /// The conditions with a ratio in some sample
    fn conditions(&self) -> BTreeSet<usize> {
        self.pairs.iter().map(|&(_, c)| c).collect()
    }

    /// The columns' names; `counts`: each sample's ratio followed by the
    /// number of entries it is the median of (`peptides`, `species`)
    fn header(&self, counts: Option<&str>, out: &mut Vec<String>) {
        let reference = self.lc.reference();
        for &(s, c) in &self.pairs {
            let name = format!("{} {}/{reference}", self.design.samples[s].name, self.lc.conditions[c]);
            out.push(name.clone());
            if let Some(what) = counts {
                out.push(format!("{name} {what}"));
            }
        }
        for c in self.conditions() {
            out.push(format!("{}/{reference}", self.lc.conditions[c]));
            out.push(format!("{}/{reference} samples", self.lc.conditions[c]));
            out.push(format!("{}/{reference} spread", self.lc.conditions[c]));
        }
    }

    /// The values: per (sample, condition) its ratio (and count), then per
    /// condition the median over the samples (geometric mean of the middle
    /// two), how many gave one, and log2 of the highest over the lowest
    /// (blank under two)
    fn values(&self, mut per_pair: impl FnMut(usize, usize) -> (Option<f64>, usize), counts: bool, out: &mut Vec<String>) {
        let mut by_condition: BTreeMap<usize, Vec<f64>> = BTreeMap::new();
        for &(s, c) in &self.pairs {
            let (ratio, n) = per_pair(s, c);
            out.push(cell(ratio));
            if counts {
                out.push(n.to_string());
            }
            if let Some(r) = ratio {
                by_condition.entry(c).or_default().push(r);
            }
        }
        for c in self.conditions() {
            let mut list = by_condition.remove(&c).unwrap_or_default();
            out.push(cell(silac::median_ratio(&mut list)));
            out.push(list.len().to_string());
            let spread = (list.len() >= 2).then(|| {
                let (lo, hi) = list.iter().fold((f64::INFINITY, 0.0f64), |(lo, hi), &x| (lo.min(x), hi.max(x)));
                (hi / lo).log2()
            });
            out.push(cell(spread));
        }
    }
}

/// The log's lines about label swaps: which ratios, from how many samples,
/// how many with the labels swapped, and what was wrong with the labels
fn log_orientation(what: &str, lc: &LabelConditions, design: &Design) {
    for w in &lc.warnings {
        log::warn!("{what}: {w}");
    }
    let pairs = lc.pairs();
    let samples: BTreeSet<usize> = pairs.iter().map(|&(s, _)| s).collect();
    let conditions: BTreeSet<usize> = pairs.iter().map(|&(_, c)| c).collect();
    let swapped = lc.swapped();
    if pairs.is_empty() {
        log::warn!(
            "{what}: the runs' labels give no sample both the reference condition {} and another: no ratios between conditions",
            lc.reference()
        );
        return;
    }
    log::info!(
        "{what}: ratios {} over {} whichever label carries them, from {} sample(s){}",
        conditions.iter().map(|&c| lc.conditions[c].as_str()).collect::<Vec<_>>().join(", "),
        lc.reference(),
        samples.len(),
        match swapped.len() {
            0 => String::new(),
            n => format!(
                "; {n} with the labels swapped ({})",
                swapped.iter().map(|&s| design.samples[s].name.as_str()).collect::<Vec<_>>().join(", ")
            ),
        }
    );
}

/// The species table: who it is, where it was identified, and its
/// intensities and ratios per run and channel
fn species_tsv(
    quants: &[SilacQuant],
    ids: &[Identified],
    named: &[Named],
    names: &[String],
    filenames: &[String],
    crosslinks: bool,
    oriented: Option<&Oriented>,
) -> anyhow::Result<Vec<u8>> {
    let mut wtr = csv::WriterBuilder::new().delimiter(b'\t').from_writer(vec![]);
    let mut headers: Vec<String> = if crosslinks {
        vec!["link_type".into(), "peptides".into(), "proteins".into(), "identified_in".into(), "csms".into()]
    } else {
        vec!["peptide".into(), "proteins".into(), "identified_in".into(), "psms".into()]
    };
    headers.extend(["peak_score".into(), "spectral_angle".into()]);
    for file in filenames {
        for name in names {
            headers.push(format!("{file} {name}"));
        }
    }
    for file in filenames {
        for name in &names[1..] {
            headers.push(format!("{file} {name}/light"));
        }
    }
    if let Some(o) = oriented {
        o.header(None, &mut headers);
    }
    wtr.write_record(&headers)?;
    for q in quants {
        let first = &named[q.identifications[0]];
        let seen: BTreeSet<u8> = q.identifications.iter().map(|&i| ids[i].channel).collect();
        let identified_in = seen.iter().map(|&c| names[c as usize].as_str()).collect::<Vec<_>>().join(";");
        let mut record: Vec<String> = Vec::new();
        if crosslinks {
            record.push(first.kind.into());
        }
        record.extend([
            first.name.clone(),
            first.proteins.clone(),
            identified_in,
            q.identifications.len().to_string(),
            q.peak.score.to_string(),
            q.peak.spectral_angle.to_string(),
        ]);
        for run in &q.areas {
            record.extend(run.iter().map(|a| a.to_string()));
        }
        for run in &q.areas {
            record.extend(run[1..].iter().map(|&a| cell(silac::ratio(a, run[0]))));
        }
        if let Some(o) = oriented {
            let by_sample = sample_areas(q, o.design, names.len());
            o.values(|s, c| (o.lc.ratio(s, c, &by_sample[s]), 1), false, &mut record);
        }
        wtr.write_record(&record)?;
    }
    wtr.flush()?;
    Ok(wtr.into_inner()?)
}

/// The protein groups of the identified peptides (by sequence), with the
/// peptides each counts as the label-free tables pick them (unique, razor,
/// all: [`protein_sets`])
pub(super) struct Groups {
    /// Peptide sequence → its index
    pub index: HashMap<String, usize>,
    /// Each sequence's proteins, every group's members
    pub proteins: Vec<BTreeSet<String>>,
    pub sets: ProteinSets,
    /// Each sequence's razor group
    pub razor: Vec<Option<usize>>,
    /// Each sequence's groups: unique (the one it alone belongs to), all
    unique: Vec<Option<usize>>,
    all: Vec<Vec<usize>>,
}

impl Groups {
    /// From the protein groups of PSMs: (sequence, groups) pairs
    pub fn new<'a>(peptides: impl Iterator<Item = (&'a [u8], &'a [String])>) -> Groups {
        let mut index: HashMap<String, usize> = HashMap::new();
        let mut of_sequence: Vec<BTreeSet<String>> = Vec::new();
        for (sequence, groups) in peptides {
            let s = String::from_utf8_lossy(sequence).into_owned();
            let n = index.len();
            let i = *index.entry(s).or_insert(n);
            if i == of_sequence.len() {
                of_sequence.push(BTreeSet::new());
            }
            of_sequence[i].extend(groups.iter().cloned());
        }
        let sets = protein_sets(&of_sequence.iter().map(|g| g.iter().cloned().collect()).collect::<Vec<Vec<String>>>());
        let n = of_sequence.len();
        let (mut razor, mut unique, mut all) = (vec![None; n], vec![None; n], vec![Vec::new(); n]);
        for g in 0..sets.groups.len() {
            for &s in &sets.razor[g] {
                razor[s] = Some(g);
            }
            for &s in &sets.unique[g] {
                unique[s] = Some(g);
            }
            for &s in &sets.all[g] {
                all[s].push(g);
            }
        }
        let proteins = of_sequence
            .iter()
            .map(|groups| groups.iter().flat_map(|g| g.split('/').map(str::to_string)).collect())
            .collect();
        Groups { index, proteins, sets, razor, unique, all }
    }

    /// The groups the peptide `sequence` counts for under `uniqueness`
    pub fn counted(&self, sequence: usize, uniqueness: Uniqueness) -> Vec<usize> {
        match uniqueness {
            Uniqueness::Unique => self.unique[sequence].into_iter().collect(),
            Uniqueness::UniqueRazor => self.razor[sequence].into_iter().collect(),
            Uniqueness::All => self.all[sequence].clone(),
        }
    }
}

/// Per protein group: the median ratio of its peptides per run and channel
/// (`sequences`: each quantified species' peptide sequence)
#[allow(clippy::too_many_arguments)]
fn proteins_tsv(
    quants: &[SilacQuant],
    sequences: &[usize],
    groups: &Groups,
    uniqueness: Uniqueness,
    names: &[String],
    filenames: &[String],
    decoy_tag: &str,
    oriented: Option<&Oriented>,
) -> anyhow::Result<Vec<u8>> {
    // group → (peptides, ratios per (run, channel), oriented ratios per
    // (sample, condition))
    type Ratios = BTreeMap<(usize, usize), Vec<f64>>;
    let mut by_protein: BTreeMap<String, (usize, Ratios, Ratios)> = BTreeMap::new();
    for (q, &sequence) in quants.iter().zip(sequences) {
        let by_sample = oriented.map(|o| sample_areas(q, o.design, names.len()));
        for g in groups.counted(sequence, uniqueness) {
            let protein = &groups.sets.groups[g];
            if protein.starts_with(decoy_tag) || protein.is_empty() {
                continue;
            }
            let entry = by_protein.entry(protein.clone()).or_default();
            entry.0 += 1;
            for (run, areas) in q.areas.iter().enumerate() {
                for c in 1..areas.len() {
                    if let Some(r) = silac::ratio(areas[c], areas[0]) {
                        entry.1.entry((run, c)).or_default().push(r);
                    }
                }
            }
            if let (Some(o), Some(by_sample)) = (oriented, &by_sample) {
                for &(s, c) in &o.pairs {
                    if let Some(r) = o.lc.ratio(s, c, &by_sample[s]) {
                        entry.2.entry((s, c)).or_default().push(r);
                    }
                }
            }
        }
    }
    let mut wtr = csv::WriterBuilder::new().delimiter(b'\t').from_writer(vec![]);
    let mut headers = vec!["protein".to_string(), "peptides".to_string()];
    for file in filenames {
        for name in &names[1..] {
            headers.push(format!("{file} {name}/light"));
            headers.push(format!("{file} {name}/light peptides"));
        }
    }
    if let Some(o) = oriented {
        o.header(Some("peptides"), &mut headers);
    }
    wtr.write_record(&headers)?;
    for (protein, (n, ratios, sample_ratios)) in &mut by_protein {
        let mut record = vec![protein.clone(), n.to_string()];
        for run in 0..filenames.len() {
            for c in 1..names.len() {
                let list = ratios.get_mut(&(run, c));
                let count = list.as_ref().map_or(0, |l| l.len());
                record.push(cell(list.and_then(|l| silac::median_ratio(l))));
                record.push(count.to_string());
            }
        }
        if let Some(o) = oriented {
            o.values(
                |s, c| {
                    let list = sample_ratios.get_mut(&(s, c));
                    let count = list.as_ref().map_or(0, |l| l.len());
                    (list.and_then(|l| silac::median_ratio(l)), count)
                },
                true,
                &mut record,
            );
        }
        wtr.write_record(&record)?;
    }
    wtr.flush()?;
    Ok(wtr.into_inner()?)
}

/// The crosslinks' residue-pair and protein-pair tables: per pair and
/// sample, each channel's intensity (summed over the pair's species) and the
/// median ratio of its species to light
fn pair_tables(
    quants: &[SilacQuant],
    pairs: &[(ResiduePair, &'static str, f32)],
    names: &[String],
    design: &Design,
    oriented: Option<&Oriented>,
) -> anyhow::Result<(Vec<u8>, Vec<u8>, usize, usize)> {
    #[derive(Default)]
    struct Pair {
        species: usize,
        kinds: BTreeSet<&'static str>,
        best_q: f32,
        /// [sample][channel]
        intensity: Vec<Vec<f64>>,
        /// (sample, channel) → the species' ratios
        ratios: BTreeMap<(usize, usize), Vec<f64>>,
        /// Label swaps: (sample, condition) → the species' ratios over the
        /// reference
        oriented: BTreeMap<(usize, usize), Vec<f64>>,
    }
    let n_samples = design.samples.len();
    let n_ch = names.len();
    let mut residues: BTreeMap<ResiduePair, Pair> = BTreeMap::new();
    let mut proteins: BTreeMap<(String, String), Pair> = BTreeMap::new();
    for q in quants {
        let (pair, kind, best_q) = &pairs[q.identifications[0]];
        let mut by_sample = vec![vec![0.0f64; n_ch]; n_samples];
        for (run, areas) in q.areas.iter().enumerate() {
            let Some(sample) = design.run_sample.get(run).copied().flatten() else { continue };
            for (c, &a) in areas.iter().enumerate() {
                by_sample[sample][c] += a;
            }
        }
        let protein_key = (pair.proteins_a.clone(), pair.proteins_b.clone());
        for entry in [
            residues.entry(pair.clone()).or_insert_with(|| Pair { best_q: 1.0, ..Default::default() }),
            proteins.entry(protein_key).or_insert_with(|| Pair { best_q: 1.0, ..Default::default() }),
        ] {
            if entry.intensity.is_empty() {
                entry.intensity = vec![vec![0.0; n_ch]; n_samples];
            }
            entry.species += 1;
            entry.kinds.insert(kind);
            entry.best_q = entry.best_q.min(*best_q);
            for (s, values) in by_sample.iter().enumerate() {
                for c in 0..n_ch {
                    entry.intensity[s][c] += values[c];
                    if c > 0 {
                        if let Some(r) = silac::ratio(values[c], values[0]) {
                            entry.ratios.entry((s, c)).or_default().push(r);
                        }
                    }
                }
            }
            if let Some(o) = oriented {
                for &(s, c) in &o.pairs {
                    if let Some(r) = o.lc.ratio(s, c, &by_sample[s]) {
                        entry.oriented.entry((s, c)).or_default().push(r);
                    }
                }
            }
        }
    }
    let columns = |header: &mut Vec<String>| {
        for s in &design.samples {
            for name in names {
                header.push(format!("{} {name}", s.name));
            }
        }
        for s in &design.samples {
            for name in &names[1..] {
                header.push(format!("{} {name}/light", s.name));
                header.push(format!("{} {name}/light species", s.name));
            }
        }
        if let Some(o) = oriented {
            o.header(Some("species"), header);
        }
    };
    let values = |pair: &mut Pair, record: &mut Vec<String>| {
        for s in 0..n_samples {
            record.extend(pair.intensity[s].iter().map(|x| x.to_string()));
        }
        for s in 0..n_samples {
            for c in 1..n_ch {
                let list = pair.ratios.get_mut(&(s, c));
                let count = list.as_ref().map_or(0, |l| l.len());
                record.push(cell(list.and_then(|l| silac::median_ratio(l))));
                record.push(count.to_string());
            }
        }
        if let Some(o) = oriented {
            o.values(
                |s, c| {
                    let list = pair.oriented.get_mut(&(s, c));
                    let count = list.as_ref().map_or(0, |l| l.len());
                    (list.and_then(|l| silac::median_ratio(l)), count)
                },
                true,
                record,
            );
        }
    };
    let mut w = csv::WriterBuilder::new().delimiter(b'\t').from_writer(vec![]);
    let mut header: Vec<String> =
        ["proteins_a", "abs_pos_a", "proteins_b", "abs_pos_b", "link_type", "species", "crosslink_q"].map(String::from).to_vec();
    columns(&mut header);
    w.write_record(&header)?;
    let n_residues = residues.len();
    for (key, pair) in &mut residues {
        let mut record = vec![
            key.proteins_a.clone(),
            key.position_a.clone(),
            key.proteins_b.clone(),
            key.position_b.clone(),
            pair.kinds.iter().copied().collect::<Vec<_>>().join(";"),
            pair.species.to_string(),
            pair.best_q.to_string(),
        ];
        values(pair, &mut record);
        w.write_record(&record)?;
    }
    let residue_bytes = w.into_inner()?;
    let mut w = csv::WriterBuilder::new().delimiter(b'\t').from_writer(vec![]);
    let mut header: Vec<String> = ["proteins_a", "proteins_b", "link_type", "species", "crosslink_q"].map(String::from).to_vec();
    columns(&mut header);
    w.write_record(&header)?;
    let n_proteins = proteins.len();
    for ((a, b), pair) in &mut proteins {
        let mut record = vec![
            a.clone(),
            b.clone(),
            pair.kinds.iter().copied().collect::<Vec<_>>().join(";"),
            pair.species.to_string(),
            pair.best_q.to_string(),
        ];
        values(pair, &mut record);
        w.write_record(&record)?;
    }
    Ok((residue_bytes, w.into_inner()?, n_residues, n_proteins))
}

impl Runner {
    /// `silac.sage.tsv`, `silac_proteins.sage.tsv` and FragPipe's label
    /// tables of a linear search
    pub(super) fn write_silac_linear(
        &self,
        features: &[Feature],
        ms1: &[ProcessedSpectrum],
        filenames: &[String],
    ) -> anyhow::Result<Vec<Url>> {
        let Some(labels) = self.database.silac.clone() else { return Ok(Vec::new()) };
        let lfq = &self.parameters.quant.lfq_settings;
        let voltages = self.recorded_voltages();
        let source = sage_core::ms1quant::Ms1Source::new(ms1, filenames.len()).with_scan_voltages(&voltages);
        let psms = linear_psms(&self.database, &labels, features, lfq.peptide_q_value, &|f, s, rt| source.faims_cv(f, s, rt));
        drop(source);
        drop(voltages);
        let ids = identified(&labels, &psms, false);
        if ms1.is_empty() {
            log::warn!("SILAC: no MS1 spectra, so no ratios");
        }
        // each channel's own peak must be one (min scans, min isotopes, min
        // spectral angle), as in the label tables
        let mut quants = silac::quantify(&ids, lfq, ms1, filenames.len(), self.parameters.precursor_charge, true, &[]);
        if !lfq.requantify {
            silac::keep_identified(&mut quants, &ids);
        }
        // label swaps: each condition over the reference, whichever label
        // carries it in each sample
        let quant = &self.parameters.quant;
        let run_design = design(filenames, &quant.experiments);
        let conditions = label_conditions(&run_design, filenames, &quant.experiments, &labels.names, &quant.reference_condition);
        if let Some(lc) = &conditions {
            log_orientation("SILAC", lc, &run_design);
        }
        let oriented = conditions.as_ref().map(|lc| Oriented::new(lc, &run_design));
        let path = self.make_path("silac.sage.tsv");
        let named: Vec<Named> =
            psms.iter().map(|p| Named { kind: "linear", name: p.name.clone(), proteins: p.proteins.clone() }).collect();
        sage_cloudpath::write_bytes_sync(&path, species_tsv(&quants, &ids, &named, &labels.names, filenames, false, oriented.as_ref())?)?;
        let groups = Groups::new(psms.iter().map(|p| (&p.light.sequence[..], &p.groups[..])));
        let sequence_of =
            |p: &LinearPsm| groups.index[&String::from_utf8_lossy(&p.light.sequence).into_owned()];
        let sequences: Vec<usize> = quants.iter().map(|q| sequence_of(&psms[q.identifications[0]])).collect();
        let uniqueness = lfq.proteins.uniqueness;
        let proteins_path = self.make_path("silac_proteins.sage.tsv");
        let proteins = proteins_tsv(
            &quants,
            &sequences,
            &groups,
            uniqueness,
            &labels.names,
            filenames,
            &self.database.decoy_tag,
            oriented.as_ref(),
        )?;
        sage_cloudpath::write_bytes_sync(&proteins_path, proteins)?;
        log::info!(
            "SILAC: {} peptides quantified in {} channels ({} identifications; re-quantify {}, protein ratios from {} peptides)",
            quants.len(),
            labels.len(),
            ids.len(),
            if lfq.requantify { "on" } else { "off" },
            match uniqueness {
                Uniqueness::UniqueRazor => "unique+razor",
                Uniqueness::Unique => "unique",
                Uniqueness::All => "all",
            }
        );
        let mut paths = vec![path, proteins_path];
        if lfq.fragpipe_tables && !psms.is_empty() {
            paths.extend(self.write_label_tables(&labels, &psms, &groups, ms1, filenames)?);
        }
        Ok(paths)
    }

    /// FragPipe's label tables, per sample of the experiment design
    fn write_label_tables(
        &self,
        labels: &Labels,
        psms: &[LinearPsm],
        groups: &Groups,
        ms1: &[ProcessedSpectrum],
        filenames: &[String],
    ) -> anyhow::Result<Vec<Url>> {
        let lfq = &self.parameters.quant.lfq_settings;
        let ions = identified(labels, psms, true);
        let mut quants = silac::quantify(&ions, lfq, ms1, filenames.len(), self.parameters.precursor_charge, true, &[]);
        if !lfq.requantify {
            silac::keep_identified(&mut quants, &ions);
        }
        let design = design(filenames, &self.parameters.quant.experiments);
        let mut info = HashMap::new();
        for path in self.parameters.database.fasta_files() {
            let text = sage_cloudpath::util::read_text(&sage_cloudpath::to_url(path)?)?;
            super::lfq_tables::fasta_info(&text, &mut info);
        }
        let context = label_tables::Context {
            db: &self.database,
            labels,
            psms,
            quants: &quants,
            design: &design,
            groups,
            info: &info,
            uniqueness: lfq.proteins.uniqueness,
            normalize: lfq.normalize,
        };
        let mut paths = Vec::new();
        let mut counts = (0, 0, 0);
        for sample in 0..design.samples.len() {
            let tables = label_tables::tables(&context, sample)?;
            // one sample: the results folder; several: a folder each, as FragPipe's experiments
            let folder = match design.samples.len() {
                1 => String::new(),
                _ => format!("{}/", label_tables::folder_name(&design.samples[sample].name)),
            };
            for (name, bytes) in [
                ("ion_label_quant.tsv", tables.ion),
                ("peptide_label_quant.tsv", tables.peptide),
                ("protein_label_quant.tsv", tables.protein),
            ] {
                let path = self.make_path(format!("{folder}{name}"));
                sage_cloudpath::write_bytes_sync(&path, bytes)?;
                paths.push(path);
            }
            counts.0 += tables.rows.0;
            counts.1 += tables.rows.1;
            counts.2 += tables.rows.2;
        }
        log::info!(
            "- label tables (FragPipe's ion_label_quant.tsv, peptide_label_quant.tsv, protein_label_quant.tsv{}): {} ion, {} peptide and {} protein rows over {} sample(s)",
            if design.samples.len() > 1 { ", a folder per sample" } else { "" },
            counts.0,
            counts.1,
            counts.2,
            design.samples.len()
        );
        Ok(paths)
    }

    /// `crosslinks.silac.tsv` and the residue-pair and protein-pair tables
    pub(super) fn write_silac_crosslinks(
        &self,
        ctx: &ExportContext,
        matches: &[CrosslinkMatch],
        settings: &CrosslinkSettings,
        ms1: &[ProcessedSpectrum],
        filenames: &[String],
    ) -> anyhow::Result<Vec<Url>> {
        let silac_labels = self.database.silac.clone();
        // SILAC labels, or an isotope-labelled linker's light and heavy forms
        let (channels_of, names, stem, what) = match (&silac_labels, settings.heavy_linker) {
            (Some(labels), _) => (Channels::Silac(labels), labels.names.clone(), "silac", "SILAC"),
            (None, Some(shift)) => {
                (Channels::Linker(shift), vec!["light".to_string(), "heavy".to_string()], "linker_labels", "labelled linker")
            }
            (None, None) => return Ok(Vec::new()),
        };
        let lfq = &self.parameters.quant.lfq_settings;
        let voltages = self.recorded_voltages();
        let source = sage_core::ms1quant::Ms1Source::new(ms1, filenames.len()).with_scan_voltages(&voltages);
        let (ids, named, csms, mixed) = crosslink_ids(&self.database, &channels_of, matches, settings, lfq.peptide_q_value, &|f, s, rt| {
            source.faims_cv(f, s, rt)
        });
        drop(source);
        drop(voltages);
        // a deuterated linker form elutes earlier: its offset, from the
        // crosslinks identified in both forms
        let channel_rt = match channels_of {
            Channels::Linker(_) => {
                let (by_ids, pairs) = linker_rt_offset(&ids);
                let (offset, both) = best_linker_offset(&ids, lfq, ms1, filenames.len(), self.parameters.precursor_charge, by_ids);
                match pairs {
                    0 => log::info!("{what}: no crosslink identified in both forms in one run: the forms are traced as co-eluting"),
                    n => log::info!(
                        "{what}: the heavy form elutes {:.1} s {} the light one: the offset with the most species quantified in both \
                         forms ({both}); their identifications, {:.1} s apart (median of {n} crosslinks identified in both forms in one run), \
                         bound the search",
                        (offset * 60.0).abs(),
                        if offset < 0.0 { "before" } else { "after" },
                        (by_ids * 60.0).abs()
                    ),
                }
                vec![0.0, offset]
            }
            Channels::Silac(_) => Vec::new(),
        };
        let mut quants = silac::quantify(&ids, lfq, ms1, filenames.len(), self.parameters.precursor_charge, true, &channel_rt);
        if !lfq.requantify {
            silac::keep_identified(&mut quants, &ids);
        }
        // the crosslinked runs' samples (linear controls have no crosslinks);
        // label swaps: each condition over the reference, whichever label
        // (or linker form) carries it in each sample
        let quant = &self.parameters.quant;
        let design = crosslink_design(filenames, &quant.experiments);
        let conditions = label_conditions(&design, filenames, &quant.experiments, &names, &quant.reference_condition);
        if let Some(lc) = &conditions {
            log_orientation(&format!("{what} (crosslinks)"), lc, &design);
        }
        let oriented = conditions.as_ref().map(|lc| Oriented::new(lc, &design));
        let path = self.make_path(&format!("crosslinks.{stem}.tsv"));
        sage_cloudpath::write_bytes_sync(&path, species_tsv(&quants, &ids, &named, &names, filenames, true, oriented.as_ref())?)?;
        log::info!("{what}: {} crosslinked species quantified ({} identifications)", quants.len(), ids.len());
        if mixed > 0 {
            log::info!("SILAC: {mixed} crosslink matches join peptides of different channels (mixed crosslinks): not quantified");
        }
        let pairs: Vec<(ResiduePair, &'static str, f32)> = csms
            .iter()
            .map(|&i| {
                let (pair, kind) = residue_pair(ctx, &matches[i]);
                (pair, kind, matches[i].crosslink_q)
            })
            .collect();
        let (residues, proteins, n_residues, n_proteins) = pair_tables(&quants, &pairs, &names, &design, oriented.as_ref())?;
        let residue_name = format!("crosslinks_{stem}_residue_pairs.tsv");
        let residue_path = self.make_path(&residue_name);
        sage_cloudpath::write_bytes_sync(&residue_path, residues)?;
        let protein_name = format!("crosslinks_{stem}_protein_pairs.tsv");
        let protein_path = self.make_path(&protein_name);
        sage_cloudpath::write_bytes_sync(&protein_path, proteins)?;
        log::info!("- crosslink {what} tables: {n_residues} residue pairs ({residue_name}), {n_proteins} protein pairs ({protein_name})");
        Ok(vec![path, residue_path, protein_path])
    }
}

#[cfg(test)]
mod test {
    use super::*;
    use sage_core::ms1quant::proteins::RunDesign;

    fn quant(areas: Vec<Vec<f64>>) -> SilacQuant {
        SilacQuant { identifications: vec![0], peak: Default::default(), areas, channels: Vec::new(), correlations: Vec::new() }
    }

    #[test]
    fn tables_name_channels_and_ratios() {
        let names = vec!["light".to_string(), "heavy".to_string()];
        let ids = vec![Identified {
            key: "PEPTIDEK".into(),
            channel: 1,
            file_id: 0,
            rt: 1.0,
            ims: 0.0,
            score: 10.0,
            masses: vec![1000.0, 1008.0],
            envelope: [1.0, 0.5, 0.2],
            charge: None,
            faims_cv: None,
        }];
        let named = vec![Named { kind: "linear", name: "PEPTIDEK".into(), proteins: "sp|P1|A".into() }];
        let quants = vec![quant(vec![vec![100.0, 300.0], vec![0.0, 50.0]])];
        let files = vec!["a.d".to_string(), "b.d".to_string()];
        let text = String::from_utf8(species_tsv(&quants, &ids, &named, &names, &files, false, None).unwrap()).unwrap();
        let lines: Vec<&str> = text.lines().collect();
        assert_eq!(
            lines[0],
            "peptide\tproteins\tidentified_in\tpsms\tpeak_score\tspectral_angle\ta.d light\ta.d heavy\tb.d light\tb.d heavy\ta.d heavy/light\tb.d heavy/light"
        );
        // 300 / 100 = 3 in a.d; no light in b.d, so no ratio
        assert!(lines[1].starts_with("PEPTIDEK\tsp|P1|A\theavy\t1\t"), "{}", lines[1]);
        assert!(lines[1].ends_with("\t3\t"), "{}", lines[1]);
        let groups = Groups::new([(&b"PEPTIDEK"[..], &["sp|P1|A".to_string()][..])].into_iter());
        let proteins =
            String::from_utf8(proteins_tsv(&quants, &[0], &groups, Uniqueness::UniqueRazor, &names, &files, "rev_", None).unwrap()).unwrap();
        assert!(proteins.starts_with("protein\tpeptides\ta.d heavy/light\ta.d heavy/light peptides\t"), "{proteins}");
        assert!(proteins.lines().nth(1).unwrap().starts_with("sp|P1|A\t1\t3\t1\t\t0"), "{proteins}");
    }

    /// Protein ratios take the peptides as the uniqueness setting picks them:
    /// a peptide shared by A and B counts for A (more peptides) as razor,
    /// for neither as unique, for both as all
    #[test]
    fn protein_ratios_follow_uniqueness() {
        let a = vec!["A".to_string()];
        let b = vec!["B".to_string()];
        let both = vec!["A".to_string(), "B".to_string()];
        let groups = Groups::new(
            [(&b"AAAK"[..], &a[..]), (&b"CCCK"[..], &a[..]), (&b"DDDK"[..], &both[..]), (&b"EEEK"[..], &b[..])].into_iter(),
        );
        let names = vec!["light".to_string(), "heavy".to_string()];
        let files = vec!["r".to_string()];
        // ratios 2, 2, 8 (shared), 4
        let quants: Vec<SilacQuant> = [2.0, 2.0, 8.0, 4.0].iter().map(|&r| quant(vec![vec![100.0, 100.0 * r]])).collect();
        let sequences: Vec<usize> = ["AAAK", "CCCK", "DDDK", "EEEK"].iter().map(|s| groups.index[*s]).collect();
        let table = |u| {
            String::from_utf8(proteins_tsv(&quants, &sequences, &groups, u, &names, &files, "rev_", None).unwrap()).unwrap()
        };
        let rows = |text: String| -> Vec<String> { text.lines().skip(1).map(String::from).collect() };
        assert_eq!(rows(table(Uniqueness::Unique)), ["A\t2\t2\t2", "B\t1\t4\t1"]);
        assert_eq!(rows(table(Uniqueness::UniqueRazor)), ["A\t3\t2\t3", "B\t1\t4\t1"]);
        // all: B's median of 8 and 4 is their geometric mean
        let all = rows(table(Uniqueness::All));
        assert_eq!(all[0], "A\t3\t2\t3");
        assert!(all[1].starts_with("B\t2\t5.65"), "{all:?}");
    }

    /// Residue pairs sum their species per sample and take the median ratio
    #[test]
    fn crosslink_pairs_per_sample() {
        let names = vec!["light".to_string(), "heavy".to_string()];
        let files = vec!["f1.raw".to_string(), "f2.raw".to_string(), "g.raw".to_string()];
        let experiments: Vec<RunDesign> = serde_json::from_value(serde_json::json!([
            {"file": "f1.raw", "experiment": "F"}, {"file": "f2.raw", "experiment": "F"}
        ]))
        .unwrap();
        let design = design(&files, &experiments);
        assert_eq!(design.samples.len(), 2);
        let pair = |pos: &str| ResiduePair {
            proteins_a: "P1".into(),
            position_a: pos.into(),
            proteins_b: "P2".into(),
            position_b: "7".into(),
        };
        let pairs = vec![(pair("5"), "inter", 0.001), (pair("5"), "inter", 0.004), (pair("9"), "inter", 0.002)];
        let mut q1 = quant(vec![vec![10.0, 20.0], vec![10.0, 20.0], vec![5.0, 0.0]]);
        q1.identifications = vec![0];
        let mut q2 = quant(vec![vec![30.0, 30.0], vec![0.0, 0.0], vec![1.0, 1.0]]);
        q2.identifications = vec![1];
        let mut q3 = quant(vec![vec![1.0, 4.0], vec![0.0, 0.0], vec![0.0, 0.0]]);
        q3.identifications = vec![2];
        let (residues, proteins, n_res, n_prot) = pair_tables(&[q1, q2, q3], &pairs, &names, &design, None).unwrap();
        assert_eq!((n_res, n_prot), (2, 1));
        let residues = String::from_utf8(residues).unwrap();
        let lines: Vec<&str> = residues.lines().collect();
        assert_eq!(
            lines[0],
            "proteins_a\tabs_pos_a\tproteins_b\tabs_pos_b\tlink_type\tspecies\tcrosslink_q\tF light\tF heavy\tg light\tg heavy\tF heavy/light\tF heavy/light species\tg heavy/light\tg heavy/light species"
        );
        // P1 5 - P2 7: F sums 20 + 30 light, 40 + 30 heavy; ratios 2 and 1 (median sqrt 2); g: 1 of 2 species
        let fields: Vec<&str> = lines[1].split('\t').collect();
        assert_eq!(&fields[..7], ["P1", "5", "P2", "7", "inter", "2", "0.001"]);
        assert_eq!(&fields[7..11], ["50", "70", "6", "1"]);
        assert!(fields[11].starts_with("1.414"), "{fields:?}");
        assert_eq!((fields[12], fields[13], fields[14]), ("2", "1", "1"));
        let proteins = String::from_utf8(proteins).unwrap();
        assert!(proteins.lines().nth(1).unwrap().starts_with("P1\tP2\tinter\t3\t0.001\t51\t74\t6\t1\t2\t3\t"), "{proteins}");
    }

    /// Label swaps: F carries C3 light and C3b heavy, g the other way round;
    /// every table says C3b over C3
    #[test]
    fn label_swaps_orient_ratios() {
        let names = vec!["light".to_string(), "heavy".to_string()];
        let files = vec!["f1.raw".to_string(), "f2.raw".to_string(), "g.raw".to_string()];
        let experiments: Vec<RunDesign> = serde_json::from_value(serde_json::json!([
            {"file": "f1.raw", "experiment": "F", "labels": {"light": "C3", "heavy": "C3b"}},
            {"file": "f2.raw", "experiment": "F", "labels": {"light": "C3", "heavy": "C3b"}},
            {"file": "g.raw", "labels": {"light": "C3b", "heavy": "C3"}}
        ]))
        .unwrap();
        let design = design(&files, &experiments);
        let lc = label_conditions(&design, &files, &experiments, &names, "").unwrap();
        let oriented = Oriented::new(&lc, &design);
        // species: F sums its fractions (20 light, 40 heavy: 2), g 8 light (C3b) over 2 heavy (C3): 4
        let ids = vec![Identified {
            key: "PEPTIDEK".into(),
            channel: 1,
            file_id: 0,
            rt: 1.0,
            ims: 0.0,
            score: 10.0,
            masses: vec![1000.0, 1008.0],
            envelope: [1.0, 0.5, 0.2],
            charge: None,
            faims_cv: None,
        }];
        let named = vec![Named { kind: "linear", name: "PEPTIDEK".into(), proteins: "P1".into() }];
        let quants = vec![quant(vec![vec![10.0, 20.0], vec![10.0, 20.0], vec![8.0, 2.0]])];
        let text = String::from_utf8(species_tsv(&quants, &ids, &named, &names, &files, false, Some(&oriented)).unwrap()).unwrap();
        let header: Vec<&str> = text.lines().next().unwrap().split('\t').collect();
        assert_eq!(&header[header.len() - 5..], ["F C3b/C3", "g C3b/C3", "C3b/C3", "C3b/C3 samples", "C3b/C3 spread"]);
        let row: Vec<&str> = text.lines().nth(1).unwrap().split('\t').collect();
        assert_eq!(&row[row.len() - 5..row.len() - 3], ["2", "4"]);
        assert!(row[row.len() - 3].starts_with("2.828"), "{row:?}");
        // two samples, 2 and 4 apart by one doubling
        assert_eq!(&row[row.len() - 2..], ["2", "1"]);
        // residue pairs: per sample the median of the species' C3b/C3, then over the samples
        let pair = ResiduePair { proteins_a: "P1".into(), position_a: "5".into(), proteins_b: "P2".into(), position_b: "7".into() };
        let pairs = vec![(pair.clone(), "inter", 0.001), (pair, "inter", 0.004)];
        let mut q1 = quant(vec![vec![10.0, 20.0], vec![10.0, 20.0], vec![5.0, 0.0]]);
        q1.identifications = vec![0];
        let mut q2 = quant(vec![vec![30.0, 30.0], vec![0.0, 0.0], vec![1.0, 1.0]]);
        q2.identifications = vec![1];
        let (residues, _, _, _) = pair_tables(&[q1, q2], &pairs, &names, &design, Some(&oriented)).unwrap();
        let residues = String::from_utf8(residues).unwrap();
        let header: Vec<&str> = residues.lines().next().unwrap().split('\t').collect();
        assert_eq!(
            &header[header.len() - 7..],
            ["F C3b/C3", "F C3b/C3 species", "g C3b/C3", "g C3b/C3 species", "C3b/C3", "C3b/C3 samples", "C3b/C3 spread"]
        );
        let row: Vec<&str> = residues.lines().nth(1).unwrap().split('\t').collect();
        let tail = &row[row.len() - 7..];
        // F: species 2 and 1 (sqrt 2); g: q1's C3 (heavy) is 0, q2's 1 over 1
        assert!(tail[0].starts_with("1.414"), "{tail:?}");
        assert_eq!((tail[1], tail[2], tail[3]), ("2", "1", "1"));
        assert!(tail[4].starts_with("1.189"), "{tail:?}");
        assert_eq!(tail[5], "2");
        assert!((tail[6].parse::<f64>().unwrap() - 0.5).abs() < 1e-12, "{tail:?}");
    }
}
