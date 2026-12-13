//! Isobaric quantification at TMT-Integrator's level
//! (`sage_core::tmt_integrator`): the reporter ions, read from every centroid
//! of each MS2, MS3 or ZOOM-HR scan as the files are read; the plexes and
//! their channels (`quant.experiments` and `tmt_settings.plexes`); each PSM's
//! purity (MS1 isolation window), precursor intensity (its ion's MS1 peak) and,
//! for Thermo .raw files, the reporters' resolution and S/N; then the reports:
//!
//! * `tmt-report/ratio_<level>_<norm>.tsv` and `abundance_<level>_<norm>.tsv`
//!   with TMT-Integrator's columns (levels gene, protein, peptide,
//!   modified-peptide, multi-site, single-site; crosslinks: crosslink-species,
//!   crosslink-residue-pair, crosslink-protein-pair; normalizations None, MD,
//!   GN, SL+IRS), `raw2abundance_...` with `analysis: "abundance"`;
//! * `tmt-report/experiment_annotation.tsv`, FragPipe-Analyst's TMT annotation;
//! * `tmt-report/msstats_tmt.csv` (`msstats`), MSstatsTMT's PSM input;
//! * `tmt_psms.tsv`: every PSM with reporter ions, what step 1 made of it, its
//!   purity, precursor intensity and reporters.
//!
//! PSMs are the linear search's rank-1 targets at 1% PSM and peptide FDR whose
//! protein group is at 1% (FragPipe's sequential FDR); probability is
//! 1 - PEP. Protein groups are XNova's; a shared peptide goes to the group
//! with the most peptides (razor, `ms1quant::proteins::protein_sets`). Genes,
//! descriptions and sequences come from the FASTA headers.

use super::lfq_sites::sequence_window;
use super::lfq_tables::{fasta_info, ProteinInfo};
use super::Runner;
use crate::tmt_input::{parse_annotation, ChannelAnnotation, ChannelRole, Level, TmtSettings};
use sage_cloudpath::{FileFormat, Url};
use sage_core::database::{IndexedDatabase, PeptideIx};
use sage_core::ms1quant::proteins::{find_run, protein_sets, RunDesign};
use sage_core::peptide::Peptide;
use sage_core::scoring::Feature;
use sage_core::spectrum::{ProcessedSpectrum, RawSpectrum};
use sage_core::tmt::{Isobaric, Ms1Lookup, TmtQuant};
use sage_core::tmt_integrator::{self as tmti, Analysis, Fate, Group, IntegratorSettings, Normalization, Plex, QuantPsm, Reference, Subplex};
use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};

/// The reports' folder in the output directory
pub const REPORT_DIR: &str = "tmt-report";
/// Every PSM with reporter ions and what step 1 made of it
pub const PSM_TABLE: &str = "tmt_psms.tsv";
/// FDR of the PSMs, peptides and protein groups quantified
const FDR: f32 = 0.01;
/// Precursor isotopes within this of their m/z count for its purity
const PURITY_PPM: f32 = 10.0;

/// The plexes: each experiment's runs, labelled together
pub(super) struct TmtDesign {
    pub label: Isobaric,
    /// The label type's channel names
    pub channels: Vec<String>,
    pub plexes: Vec<Plex>,
    /// Each run's plex (none: a run only identified, or excluded)
    pub run_plex: Vec<Option<usize>>,
    /// Per plex, per lane, per channel of the label type: its annotation
    /// (sample `NA`: not used). With hyperplexing each SILAC label is a lane:
    /// its own annotation (a sample per channel and label), else the plex's;
    /// without, one lane
    pub annotation: Vec<Vec<Vec<ChannelAnnotation>>>,
    /// Per plex, per lane: annotated for its label alone
    pub own_lane: Vec<Vec<bool>>,
    /// Per plex, per lane, per channel: the column name in the reports (unique)
    pub columns: Vec<Vec<Vec<String>>>,
    /// Hyperplexing (SILAC labels on top of the isobaric ones): the MS1
    /// labels' names, each with sub-plexes of its own; empty without
    pub label_names: Vec<String>,
}

impl TmtDesign {
    /// The lane of sub-plex `sp` of plex `k`: its SILAC label's (0 without)
    pub fn lane(&self, k: usize, sp: usize) -> usize {
        (self.plexes[k].subplexes[sp].label as usize).min(self.annotation[k].len().saturating_sub(1))
    }

    /// Channel `c`'s annotation in sub-plex `sp` of plex `k`
    pub fn channel(&self, k: usize, sp: usize, c: usize) -> &ChannelAnnotation {
        &self.annotation[k][self.lane(k, sp)][c]
    }

    /// The report column of channel `c` of sub-plex `sp` of plex `k`: the
    /// channel's sample (with hyperplexing and a sample the labels share,
    /// its MS1 label after it)
    pub fn column(&self, k: usize, sp: usize, c: usize) -> String {
        self.columns[k][self.lane(k, sp)][c].clone()
    }

    /// The MS1 label of sub-plex `sp` of plex `k` (hyperplexing): its
    /// channels are `<channel>_<label>` for MSstatsTMT
    pub fn label_of(&self, k: usize, sp: usize) -> Option<&String> {
        self.label_names.get(self.plexes[k].subplexes[sp].label as usize).filter(|_| self.hyperplexed())
    }

    /// The label its conditions take after them (`<condition>_<label>`):
    /// a lane sharing the plex's annotation; a lane of its own says its
    /// conditions itself
    pub fn condition_label(&self, k: usize, sp: usize) -> Option<&String> {
        self.label_of(k, sp).filter(|_| !self.own_lane[k][self.lane(k, sp)])
    }

    /// Is this a hyperplexed design?
    pub fn hyperplexed(&self) -> bool {
        self.label_names.len() > 1
    }

    /// The reports' channel columns: (plex, sub-plex, position in the
    /// sub-plex, label channel), the reference sample's left out
    pub fn reported(&self, reference: Reference) -> Vec<(usize, usize, usize, usize)> {
        let mut out = Vec::new();
        for (k, plex) in self.plexes.iter().enumerate() {
            for (sp, subplex) in plex.subplexes.iter().enumerate() {
                for (i, &c) in subplex.channels.iter().enumerate() {
                    if reference == Reference::Sample && subplex.reference == Some(c) {
                        continue;
                    }
                    out.push((k, sp, i, c));
                }
            }
        }
        out
    }
}

/// What the reports say about one entry (gene, protein, peptide, ...)
#[derive(Clone, Debug, Default)]
pub(super) struct Entry {
    pub index: String,
    /// The info columns, in the level's header order
    pub info: Vec<String>,
}

fn format_value(v: f64) -> String {
    if v.is_nan() || v.is_infinite() {
        "NA".to_string()
    } else {
        format!("{v:.6}")
    }
}

/// `n[mass]` notation of the modifications, FragPipe's `Assigned
/// Modifications`: `N-term(229.1629), 8K(229.1629)`
fn assigned_modifications(peptide: &Peptide, db: &IndexedDatabase) -> String {
    let mut parts = Vec::new();
    if let Some(id) = peptide.nterm {
        parts.push(format!("N-term({:.4})", db.modifications.mass(Some(id))));
    }
    for (i, (m, r)) in peptide.modifications.iter().zip(peptide.sequence.iter()).enumerate() {
        if let Some(id) = m {
            parts.push(format!("{}{}({:.4})", i + 1, *r as char, db.modifications.mass(Some(*id))));
        }
    }
    if let Some(id) = peptide.cterm {
        parts.push(format!("C-term({:.4})", db.modifications.mass(Some(id))));
    }
    parts.join(", ")
}

/// The peptide's place in a protein: 1-based start and end, and TMT-Integrator's
/// window `7 before.PEPTIDE.7 after` (`_` past the ends)
fn place(sequence: &[u8], protein: &[u8]) -> Option<(usize, usize, String)> {
    let start = protein.windows(sequence.len()).position(|w| w == sequence)?;
    let before: String = (0..7)
        .map(|k| (start + k).checked_sub(7).and_then(|i| protein.get(i)).map_or('_', |&r| r as char))
        .collect();
    let end = start + sequence.len();
    let after: String = (0..7).map(|k| protein.get(end + k).map_or('_', |&r| r as char)).collect();
    Some((start + 1, end, format!("{before}.{}.{after}", String::from_utf8_lossy(sequence))))
}

/// Does a modification of the peptide carry the label? (within 0.1 Da of a
/// tag mass, as TMT-Integrator's label check). Unknown tag masses: labelled.
fn labelled(peptide: &Peptide, db: &IndexedDatabase, tags: &[f32]) -> (bool, bool) {
    if tags.is_empty() {
        return (true, false);
    }
    let is_tag = |id: Option<sage_core::modification::ModId>| {
        id.is_some() && {
            let m = db.modifications.mass(id);
            tags.iter().any(|t| (m - t).abs() < 0.1)
        }
    };
    let mut any = is_tag(peptide.nterm) || is_tag(peptide.cterm);
    let mut on_s = false;
    for (m, &r) in peptide.modifications.iter().zip(peptide.sequence.iter()) {
        if is_tag(*m) {
            any = true;
            if r == b'S' {
                on_s = true;
            }
        }
    }
    (any, on_s)
}

/// The peptide's residues carrying a modification tag `(residue, mass)`:
/// 0-based positions
fn tagged_sites(peptide: &Peptide, db: &IndexedDatabase, tags: &[(char, f32)]) -> Vec<usize> {
    peptide
        .modifications
        .iter()
        .zip(peptide.sequence.iter())
        .enumerate()
        .filter(|(_, (m, &r))| {
            m.is_some() && {
                let mass = db.modifications.mass(**m);
                tags.iter().any(|&(t, tm)| t == r as char && (mass - tm).abs() <= 0.01)
            }
        })
        .map(|(i, _)| i)
        .collect()
}

/// A stable id of a peptide ion (sequence, charge and mass), for best PSM
fn ion_id(sequence: &[u8], charge: u8, mass: f32) -> u64 {
    use std::hash::{Hash, Hasher};
    let mut h = std::collections::hash_map::DefaultHasher::new();
    sequence.hash(&mut h);
    charge.hash(&mut h);
    ((mass as f64 * 1000.0).round() as i64).hash(&mut h);
    h.finish()
}

impl Runner {
    /// TMT quantification with TMT-Integrator's steps (`tmt_settings.integrator`)
    pub(super) fn tmt_integrator_on(&self) -> bool {
        self.parameters.quant.tmt.is_some() && self.parameters.quant.tmt_settings.integrator
    }

    /// Read the reporter ions of a batch of raw MS2 and MS3 spectra, before
    /// processing keeps only their most intense peaks
    pub(super) fn read_reporters(&self, msn: &[RawSpectrum]) {
        let Some(isobaric) = &self.parameters.quant.tmt else { return };
        let ts = &self.parameters.quant.tmt_settings;
        let Ok(reporters) = ts.reporters(isobaric) else { return };
        let found = sage_core::tmt::quantify_raw(msn, &reporters, ts.tolerance, ts.quant_level);
        if let Ok(mut map) = self.reporters.lock() {
            for q in found {
                map.entry((q.file_id, q.spec_id.clone())).or_insert(q);
            }
        }
    }

    /// Every MS2 scan's reporters, by file and scan number
    pub(super) fn reporter_list(&self) -> Vec<TmtQuant> {
        let Ok(map) = self.reporters.lock() else { return Vec::new() };
        let mut v: Vec<TmtQuant> = map.values().cloned().collect();
        let number = |id: &str| id.rsplit('=').next().and_then(|n| n.parse::<u64>().ok()).unwrap_or(u64::MAX);
        v.sort_by(|a, b| (a.file_id, number(&a.spec_id), &a.spec_id).cmp(&(b.file_id, number(&b.spec_id), &b.spec_id)));
        v
    }

    /// The reporters' resolution and noise of the Thermo .raw files, when S/N
    /// or TMT-Integrator's resolution and S/N filters need them
    pub(super) fn read_peak_labels(&self) {
        let ts = &self.parameters.quant.tmt_settings;
        if self.parameters.quant.tmt.is_none() || !(ts.sn || ts.min_resolution > 0.0 || ts.min_snr > 0.0) {
            return;
        }
        let Ok(mut map) = self.reporters.lock() else { return };
        for (file_id, url) in self.parameters.mzml_paths.iter().enumerate() {
            if FileFormat::from(url.as_ref()) != FileFormat::ThermoRaw {
                continue;
            }
            let Ok(path) = url.to_file_path() else { continue };
            let scans: Vec<(String, Vec<f32>)> =
                map.values().filter(|q| q.file_id == file_id).map(|q| (q.quant_id.clone(), q.mz.clone())).collect();
            let started = std::time::Instant::now();
            match sage_cloudpath::thermoraw::peak_labels(&path, &scans) {
                Ok(labels) => {
                    let mut with = 0;
                    for q in map.values_mut().filter(|q| q.file_id == file_id) {
                        if let Some(l) = labels.get(&q.quant_id) {
                            q.resolution = l.resolution.clone();
                            q.noise = l.noise.clone();
                            with += 1;
                        }
                    }
                    log::info!(
                        "- reporter resolution and noise: {} of {} scans of {} ({} ms)",
                        crate::progress::thousands(with),
                        crate::progress::thousands(scans.len()),
                        path.file_name().map_or("?".into(), |n| n.to_string_lossy()),
                        started.elapsed().as_millis()
                    );
                }
                Err(e) => log::warn!("{}: no reporter resolution and noise ({e})", path.display()),
            }
        }
    }

    /// The plexes and their channels: each run's plex in `quant.experiments`
    /// (its `plex`, else its experiment; all runs one plex without them);
    /// each plex's channels as `tmt_settings.plexes` annotates them (else
    /// sample `<plex>_<channel>`)
    pub(super) fn tmt_design(&self, filenames: &[String]) -> anyhow::Result<TmtDesign> {
        let label = self.parameters.quant.tmt.clone().ok_or_else(|| anyhow::anyhow!("no isobaric label"))?;
        let ts = &self.parameters.quant.tmt_settings;
        let channels = label.channels();
        let (names, run_plex) = sage_core::ms1quant::proteins::plexes(filenames, &self.parameters.quant.experiments);
        // hyperplexing: each SILAC label gets the plex's sub-plexes, and a
        // lane of channel annotations (its own, or the plex's)
        // its messages once per search (the design is built for each report)
        static SAID: std::sync::atomic::AtomicBool = std::sync::atomic::AtomicBool::new(false);
        let say = !SAID.swap(true, std::sync::atomic::Ordering::Relaxed);
        macro_rules! say {
            ($level:ident, $($arg:tt)*) => {
                if say {
                    log::$level!($($arg)*);
                }
            };
        }
        let label_names: Vec<String> = self.database.silac.as_ref().map(|l| l.names.clone()).unwrap_or_default();
        let n_labels = label_names.len().max(1);
        let lanes = if label_names.len() > 1 { label_names.len() } else { 1 };
        // a plex's channels as annotated (listed, or in an annotation file),
        // the others `<plex>_<channel>`
        let read = |name: &str, given: Option<&crate::tmt_input::PlexAnnotation>| -> anyhow::Result<Vec<ChannelAnnotation>> {
            let mut listed: Vec<ChannelAnnotation> = match given {
                Some(p) => match &p.annotation {
                    Some(path) if !path.trim().is_empty() => {
                        let text = std::fs::read_to_string(path.trim())
                            .map_err(|e| anyhow::anyhow!("the annotation file of plex {name} ({path}): {e}"))?;
                        parse_annotation(&text)?
                    }
                    _ => p.channels.clone(),
                },
                None => Vec::new(),
            };
            for a in &listed {
                if !channels.contains(&a.channel) {
                    say!(warn, "plex {name}: channel {} is not one of {}'s ({})", a.channel, label.name(), channels.join(", "));
                }
            }
            Ok(channels
                .iter()
                .map(|c| match listed.iter().position(|a| a.channel == *c) {
                    Some(at) => listed.swap_remove(at),
                    None => ChannelAnnotation { channel: c.clone(), sample: format!("{name}_{c}"), ..Default::default() },
                })
                .collect())
        };
        let shared_plexes: Vec<&crate::tmt_input::PlexAnnotation> = ts.plexes.iter().filter(|p| p.label.is_none()).collect();
        let mut annotation = Vec::with_capacity(names.len());
        let mut own_lane = Vec::with_capacity(names.len());
        for name in &names {
            let given = shared_plexes.iter().copied().find(|p| p.plex == *name).or(if names.len() == 1 && shared_plexes.len() == 1 {
                shared_plexes.first().copied()
            } else {
                None
            });
            let shared = read(name, given)?;
            let mut rows = Vec::with_capacity(lanes);
            let mut own = Vec::with_capacity(lanes);
            for l in 0..lanes {
                // the label's entry for this plex (one plex: its one entry,
                // whatever plex it names, as for the plex's own)
                let given = label_names.get(l).filter(|_| lanes > 1).and_then(|ln| {
                    let of_label: Vec<&crate::tmt_input::PlexAnnotation> =
                        ts.plexes.iter().filter(|p| p.label.as_deref() == Some(ln.as_str())).collect();
                    of_label.iter().copied().find(|p| p.plex == *name).or(if names.len() == 1 && of_label.len() == 1 {
                        of_label.first().copied()
                    } else {
                        None
                    })
                });
                match given {
                    Some(g) => {
                        rows.push(read(name, Some(g))?);
                        own.push(true);
                    }
                    None => {
                        rows.push(shared.clone());
                        own.push(false);
                    }
                }
            }
            annotation.push(rows);
            own_lane.push(own);
        }
        if names.len() > 1 {
            for p in ts.plexes.iter().filter(|p| !names.contains(&p.plex)) {
                say!(warn, 
                    "tmt_settings.plexes: no run is in plex {}: its channels are not used (the runs' plexes: {})",
                    p.plex,
                    names.join(", ")
                );
            }
        }
        for p in ts.plexes.iter().filter(|p| p.label.is_some()) {
            let l = p.label.as_deref().unwrap_or("");
            if lanes == 1 || !label_names.iter().any(|n| n == l) {
                say!(warn, 
                    "tmt_settings.plexes: plex {}'s channels for the SILAC label {l} are not used: the search's labels are {}",
                    p.plex,
                    if lanes == 1 { "none (no hyperplexing)".to_string() } else { label_names.join(", ") }
                );
            }
        }
        // sub-plexes, their channels (NA left out) and reference samples, per
        // lane
        let counts = label.subplexes();
        let tags = [ts.ref_tag.trim().to_string(), ts.ref_d_tag.trim().to_string()];
        let mut plexes = Vec::with_capacity(names.len());
        for (k, name) in names.iter().enumerate() {
            let mut subplexes = Vec::with_capacity(counts.len() * n_labels);
            let mut offset = 0;
            for (sp, &count) in counts.iter().enumerate() {
                for l in 0..n_labels {
                    let row = &annotation[k][l.min(lanes - 1)];
                    let which = match own_lane[k][l.min(lanes - 1)] {
                        true => format!(" ({} label)", label_names[l]),
                        false => String::new(),
                    };
                    let used: Vec<usize> = (offset..offset + count).filter(|&c| !row[c].left_out()).collect();
                    let reference = if ts.reference == Reference::Sample {
                        // the channel the design calls the bridge, else the one
                        // whose sample holds the reference tag
                        let bridges: Vec<usize> = used.iter().copied().filter(|&c| row[c].role == ChannelRole::Bridge).collect();
                        let tag = &tags[sp.min(1)];
                        let hits: Vec<usize> = match bridges.is_empty() {
                            false => bridges,
                            true => used.iter().copied().filter(|&c| !tag.is_empty() && row[c].sample.contains(tag.as_str())).collect(),
                        };
                        match hits.as_slice() {
                            [one] => Some(*one),
                            [] => anyhow::bail!(
                                "plex {name}{which}: no bridge channel: no channel is marked as the bridge, and no channel's sample \
                                 holds the reference tag \"{tag}\" ({}); mark the bridge on the Design tab, name the reference \
                                 sample so, or take a virtual reference",
                                if sp == 0 { "ref_tag" } else { "ref_d_tag, the deuterated sub-plex" }
                            ),
                            _ => anyhow::bail!(
                                "plex {name}{which}: {} bridge channels ({}); a plex needs exactly one",
                                hits.len(),
                                hits.iter().map(|&c| row[c].channel.as_str()).collect::<Vec<_>>().join(", ")
                            ),
                        }
                    } else {
                        None
                    };
                    subplexes.push(Subplex { channels: used, reference, label: l as u8 });
                }
                offset += count;
            }
            plexes.push(Plex { name: name.clone(), subplexes });
        }
        let columns = report_columns(&annotation, &own_lane, &names, &label_names);
        if label_names.len() > 1 {
            let own: usize = own_lane.iter().flatten().filter(|&&x| x).count();
            say!(info, 
                "hyperplexing: the {} channels of each plex for each SILAC label ({}): each PSM fills its own label's{}",
                label.name(),
                label_names.join(", "),
                if own > 0 { format!("; {own} plex label(s) with samples of their own") } else { String::new() }
            );
        }
        Ok(TmtDesign { label, channels, plexes, run_plex, annotation, own_lane, columns, label_names })
    }

    /// The reporters as TMT-Integrator takes them: S/N with `sn` (a Thermo
    /// .raw file's from its noise; an mzML's were divided as read)
    pub(super) fn reporter_values(&self, q: &TmtQuant) -> Vec<f32> {
        if self.parameters.quant.tmt_settings.sn {
            if let Some(snr) = q.snr() {
                return snr;
            }
        }
        q.peaks.clone()
    }

    /// The isobaric quantification of the linear search: TMT-Integrator's
    /// steps and every report. Returns the files written.
    pub(super) fn quantify_tmt_linear(
        &mut self,
        features: &[Feature],
        ms1: &[ProcessedSpectrum],
        quant: &[TmtQuant],
        filenames: &[String],
    ) -> anyhow::Result<Vec<Url>> {
        let started = std::time::Instant::now();
        let design = self.tmt_design(filenames)?;
        let ts = self.parameters.quant.tmt_settings.clone();
        let s = ts.integrator();
        let db = &self.database;
        let n_files = filenames.len();

        // the PSMs: 1% PSM and peptide FDR, then the protein groups at 1%
        let candidates: Vec<&Feature> = features
            .iter()
            .filter(|f| f.label == 1 && f.rank == 1 && f.spectrum_q <= FDR && f.peptide_q <= FDR)
            .collect();
        let groups_of = |f: &Feature| -> Vec<String> {
            f.protein_groups
                .clone()
                .unwrap_or_else(|| db[f.peptide_idx].proteins(&db.decoy_tag, db.generate_decoys))
                .split(';')
                .filter(|g| !g.is_empty())
                .map(str::to_string)
                .collect()
        };
        let mut sequence_index: HashMap<Vec<u8>, usize> = HashMap::new();
        let mut sequence_groups: Vec<BTreeSet<String>> = Vec::new();
        let mut group_q: HashMap<String, f32> = HashMap::new();
        for f in &candidates {
            let seq = db[f.peptide_idx].sequence.to_vec();
            let n = sequence_index.len();
            let s = *sequence_index.entry(seq).or_insert(n);
            if s == sequence_groups.len() {
                sequence_groups.push(BTreeSet::new());
            }
            for g in groups_of(f) {
                let q = group_q.entry(g.clone()).or_insert(1.0);
                *q = q.min(f.protein_group_q);
                sequence_groups[s].insert(g);
            }
        }
        let sets = protein_sets(&sequence_groups.iter().map(|g| g.iter().cloned().collect()).collect::<Vec<Vec<String>>>());
        let mut razor: Vec<Option<usize>> = vec![None; sequence_groups.len()];
        for (g, members) in sets.razor.iter().enumerate() {
            for &s in members {
                razor[s] = Some(g);
            }
        }

        // the FASTA headers: genes, descriptions, sequences
        let mut info: HashMap<String, ProteinInfo> = HashMap::new();
        for path in self.parameters.database.fasta_files() {
            let text = sage_cloudpath::util::read_text(&sage_cloudpath::to_url(path)?)?;
            fasta_info(&text, &mut info);
        }
        let empty = ProteinInfo::default();
        let protein_info = |acc: &str| -> &ProteinInfo { info.get(acc).unwrap_or(&empty) };
        let first = |group: &str| group.split('/').next().unwrap_or(group).to_string();

        // precursor intensities: each identified ion's MS1 peak in its run
        let ms1_intensity = self.tmt_precursor_intensities(features, ms1, n_files);
        let lookup = Ms1Lookup::new(ms1);
        if !ms1.is_empty() && (0..n_files).all(|f| !lookup.has_run(f)) {
            log::info!("- purity: the MS1 scans carry ion mobility (timsTOF): purity is not computed");
        }

        let quant_by: HashMap<(usize, &str), &TmtQuant> = quant.iter().map(|q| ((q.file_id, q.spec_id.as_str()), q)).collect();
        let tags = design.label.tag_masses();
        let mod_tags = ts.mod_tags();
        let excluded_prefixes = ts.excluded_prefixes();
        let n_channels = design.channels.len();

        // every gene of the PSMs' proteins, for gene uniqueness
        let gene_of_group = |g: &str| -> String { protein_info(&first(g)).gene.clone() };
        let all_genes: HashSet<String> = candidates
            .iter()
            .filter_map(|f| razor[sequence_index[&db[f.peptide_idx].sequence.to_vec()]])
            .map(|g| gene_of_group(&sets.groups[g]))
            .filter(|g| !g.is_empty())
            .collect();

        let mut psms: Vec<QuantPsm> = Vec::new();
        let mut meta: Vec<PsmMeta> = Vec::new();
        let mut no_reporters = 0usize;
        let mut group_fdr_out = 0usize;
        for f in &candidates {
            // a run only identified is in no plex
            let Some(plex) = design.run_plex[f.file_id] else { continue };
            let peptide = &db[f.peptide_idx];
            let s_index = sequence_index[&peptide.sequence.to_vec()];
            let Some(g) = razor[s_index] else { continue };
            if group_q.get(&sets.groups[g]).copied().unwrap_or(1.0) > FDR {
                group_fdr_out += 1;
                continue;
            }
            let q = quant_by.get(&(f.file_id, f.spec_id.as_str())).copied();
            if q.is_none() {
                no_reporters += 1;
            }
            let group = &sets.groups[g];
            let protein = first(group);
            let pinfo = protein_info(&protein);
            let gene = pinfo.gene.clone();
            // the peptide's other genes (FragPipe's Mapped Genes)
            let mapped: BTreeSet<String> = peptide
                .proteins
                .iter()
                .map(|a| protein_info(a).gene.clone())
                .filter(|x| !x.is_empty() && !x.eq_ignore_ascii_case(&gene))
                .collect();
            let gene_category = if mapped.is_empty() {
                2
            } else if mapped.iter().any(|m| all_genes.contains(m)) {
                0
            } else {
                1
            };
            // hyperplexing: a heavy residue's TMT is one modification with its
            // SILAC label; the light form shows the tag alone
            let light = db.silac.as_ref().map(|l| l.unlabel(peptide));
            let (is_labelled, overlabelled) = labelled(light.as_ref().unwrap_or(peptide), db, &tags);
            // FragPipe's contaminant tag, and the excluded accessions (TMT-Integrator
            // checks the razor protein)
            let excluded = protein.contains("contam_") || excluded_prefixes.iter().any(|x| protein.contains(x.as_str()));
            let sites = tagged_sites(peptide, db, &mod_tags);
            let purity = q.and_then(|q| q.isolation.as_ref()).and_then(|iso| {
                sage_core::tmt::purity(&lookup, f.file_id, iso, peptide.monoisotopic, f.charge, PURITY_PPM)
            });
            let values = q.map(|q| self.reporter_values(q)).unwrap_or_else(|| vec![0.0; n_channels]);
            let (resolution, snr) = match q {
                Some(q) if q.resolution.len() == n_channels => (q.resolution.clone(), q.snr().unwrap_or_default()),
                _ => (Vec::new(), Vec::new()),
            };
            let probability = 1.0 - 10f32.powf(f.posterior_error);
            psms.push(QuantPsm {
                plex,
                run: f.file_id,
                ion: ion_id(&peptide.sequence, f.charge, peptide.monoisotopic),
                probability,
                purity,
                labelled: is_labelled,
                overlabelled,
                unique: sequence_groups[s_index].len() == 1,
                gene_category,
                excluded,
                ntt: if peptide.semi_enzymatic { 1 } else { 2 },
                carries_mod: mod_tags.is_empty() || !sites.is_empty(),
                rt: f.rt,
                ms1: ms1_intensity.get(&(f.peptide_idx, f.charge, f.file_id)).copied().unwrap_or(0.0),
                intensities: values,
                resolution,
                snr,
                label: db.silac_channel(f.peptide_idx).unwrap_or(0),
            });
            meta.push(PsmMeta {
                feature: *f,
                quant: q,
                protein,
                gene,
                mapped_genes: mapped.into_iter().collect::<Vec<_>>().join(", "),
                sites,
            });
        }
        if group_fdr_out > 0 {
            log::info!("- {group_fdr_out} PSMs left out: their protein group is not at 1% FDR");
        }
        if no_reporters > 0 {
            log::info!("- {no_reporters} PSMs without reporter ions ({} scans)", ts.quant_level.name());
        }

        self.log_layout(&design);
        let (fates, thresholds) = tmti::filter(&psms, &design.plexes, &s);
        let rows = tmti::ratios(&psms, &fates, &design.plexes, &s);
        self.log_fates(&fates, &thresholds, &design);
        self.log_ms1_coverage(&psms, &fates, &design);

        let mut written = Vec::new();
        written.push(self.write_channel_qc(&design, &psms, "channel_qc.tsv")?);
        written.push(self.write_tmt_psms(&design, &psms, &meta, &fates, filenames)?);
        written.push(self.write_tmt_annotation(&design)?);
        if ts.msstats {
            written.push(self.write_msstats_tmt(&design, &psms, &meta, &fates, filenames)?);
        }

        let ctx = LevelContext { design: &design, settings: &s, tmt: &ts };
        for &level in &ts.group_by {
            let (keys, entries, collapse) = self.level_keys(level, &psms, &meta, &fates, &info, &ts);
            if entries.is_empty() {
                log::info!("- {} level: no entries", level.tag());
                continue;
            }
            let groups = tmti::aggregate(&psms, &rows, &keys, &design.plexes, &s);
            if level == Level::Protein {
                self.tmt_linear = Some(tmti::channel_scale(&groups, &design.plexes, &s));
            }
            written.extend(self.write_level_reports(&ctx, level.tag(), level_header(level), &groups, &entries, collapse.as_deref(), None)?);
        }
        log::info!(
            "isobaric quantification ({}, {}): {} plexes, reports in {REPORT_DIR}/ ({} ms)",
            design.label.name(),
            ts.quant_level.name(),
            design.plexes.len(),
            started.elapsed().as_millis()
        );
        Ok(written)
    }

    /// Each identified ion's MS1 intensity in its run (IonQuant's per-PSM
    /// `Intensity` in FragPipe's TMT workflows): its own peak, no match-between-
    /// runs, no normalization. Keyed by (peptide, charge, run).
    fn tmt_precursor_intensities(
        &self,
        features: &[Feature],
        ms1: &[ProcessedSpectrum],
        n_files: usize,
    ) -> HashMap<(PeptideIx, u8, usize), f64> {
        let mut out = HashMap::new();
        if ms1.is_empty() || !self.parameters.quant.tmt_settings.ms1_intensity && self.parameters.quant.tmt_settings.aggregation != tmti::Aggregation::Weighted {
            return out;
        }
        let mut lfq = self.parameters.quant.lfq_settings;
        lfq.mbr.enabled = false;
        lfq.normalize = false;
        lfq.peptide_q_value = FDR;
        let formulas = self.mod_formulas();
        let voltages = self.recorded_voltages();
        let source = self.ms1_source(ms1, &voltages);
        let inputs =
            sage_core::ms1quant::linear::inputs(&self.database, features, &lfq, &formulas, |run, scan, rt| source.faims_cv(run, scan, rt));
        // retention times as they are: no alignment needed without transfers
        let alignments: Vec<sage_core::ml::retention_alignment::Alignment> = Vec::new();
        let quantified = sage_core::ms1quant::quantify(
            &inputs.analytes,
            &inputs.identifications,
            &source,
            n_files,
            &alignments,
            &lfq,
            &sage_core::ms1quant::RunGroups::none(n_files),
        );
        log::info!(
            "- precursor intensities: {} of {} identified ions in their runs have an MS1 peak",
            quantified.summary.ms2_peaks,
            quantified.summary.identifications
        );
        if let Some(line) = Self::faims_line(&quantified.summary) {
            log::info!("{line}");
        }
        for ion in &quantified.ions {
            for (run, feature) in ion.runs.iter().enumerate() {
                if let Some(f) = feature {
                    out.insert((inputs.peptides[ion.analyte], ion.charge, run), f.intensity);
                }
            }
        }
        out
    }

    /// Each plex's share of used PSMs with a precursor intensity, and the
    /// plexes whose abundances come from the MS2 reference intensity instead
    fn log_ms1_coverage(&self, psms: &[QuantPsm], fates: &[Fate], design: &TmtDesign) {
        if !self.parameters.quant.tmt_settings.ms1_intensity {
            return;
        }
        for ((ok, with, used), plex) in tmti::ms1_plexes(psms, fates, &design.plexes).into_iter().zip(&design.plexes) {
            if used == 0 {
                continue;
            }
            let share = 100.0 * with as f64 / used as f64;
            if ok {
                log::info!("- plex {}: {share:.0}% of the used PSMs have a precursor intensity (MS1 reference intensities)", plex.name);
            } else {
                log::warn!(
                    "plex {}: only {share:.0}% of the used PSMs have a precursor intensity; its abundances take the MS2 reference intensity",
                    plex.name
                );
            }
        }
    }

    fn log_fates(&self, fates: &[Fate], thresholds: &[f64], design: &TmtDesign) {
        let mut counts: BTreeMap<&'static str, usize> = BTreeMap::new();
        for f in fates {
            *counts.entry(f.label()).or_default() += 1;
        }
        let used = counts.remove("used").unwrap_or(0);
        let out: Vec<String> = counts.iter().map(|(k, v)| format!("{v} {k}")).collect();
        log::info!(
            "- TMT-Integrator step 1: {} of {} PSMs used{}",
            used,
            fates.len(),
            if out.is_empty() { String::new() } else { format!("; left out: {}", out.join(", ")) }
        );
        for (k, t) in thresholds.iter().enumerate() {
            log::trace!("  plex {}: lowest summed intensity kept {t:.1}", design.plexes[k].name);
        }
    }

    /// Each used PSM's group at `level`, the groups' report columns, and for
    /// single sites the multi-site groups each collects
    #[allow(clippy::type_complexity)]
    fn level_keys(
        &self,
        level: Level,
        psms: &[QuantPsm],
        meta: &[PsmMeta],
        fates: &[Fate],
        info: &HashMap<String, ProteinInfo>,
        ts: &TmtSettings,
    ) -> (Vec<Option<u32>>, Vec<Entry>, Option<Vec<(u32, Vec<usize>)>>) {
        let db = &self.database;
        let empty = ProteinInfo::default();
        let protein_info = |acc: &str| -> &ProteinInfo { info.get(acc).unwrap_or(&empty) };
        let mut index: HashMap<String, u32> = HashMap::new();
        let mut entries: Vec<Entry> = Vec::new();
        let mut keys: Vec<Option<u32>> = vec![None; psms.len()];
        // per entry: the PSMs, for its columns
        let mut members: Vec<Vec<usize>> = Vec::new();
        for (i, m) in meta.iter().enumerate() {
            if fates[i] != Fate::Used {
                continue;
            }
            let peptide = &db[m.feature.peptide_idx];
            let pinfo = protein_info(&m.protein);
            let id = if pinfo.protein_id.is_empty() { m.protein.clone() } else { pinfo.protein_id.clone() };
            let sequence = String::from_utf8_lossy(&peptide.sequence).to_string();
            let key = match level {
                Level::Gene => {
                    if m.gene.is_empty() {
                        id.clone()
                    } else {
                        m.gene.clone()
                    }
                }
                Level::Protein => m.protein.clone(),
                Level::Peptide => format!("{id}%{sequence}"),
                // hyperplexing: the label-free form, whose labels are sub-plexes
                Level::ModifiedPeptide => match &db.silac {
                    Some(labels) => format!("{id}%{}", labels.unlabel(peptide).display(&db.modifications)),
                    None => format!("{id}%{}", peptide.display(&db.modifications)),
                },
                Level::MultiSite | Level::SingleSite => {
                    if m.sites.is_empty() {
                        continue;
                    }
                    let Some((start, _, _)) = place(&peptide.sequence, pinfo.sequence.as_bytes()) else { continue };
                    let localized: Vec<(usize, f32)> = self.localized_sites(m, peptide, ts);
                    let first_site = m.sites.iter().min().map_or(0, |&p| p + start);
                    let last_site = m.sites.iter().max().map_or(0, |&p| p + start);
                    let positions: String = localized
                        .iter()
                        .map(|&(p, _)| format!("{}{}", peptide.sequence[p] as char, p + start))
                        .collect();
                    let mut k = format!("{id}%{first_site}%{last_site}%{}%{}", m.sites.len(), localized.len());
                    if !positions.is_empty() {
                        k.push('%');
                        k.push_str(&positions);
                    }
                    k
                }
            };
            let n = index.len() as u32;
            let at = *index.entry(key.clone()).or_insert(n);
            if at as usize == entries.len() {
                entries.push(Entry { index: key.replace('%', "_"), info: Vec::new() });
                members.push(Vec::new());
            }
            keys[i] = Some(at);
            members[at as usize].push(i);
        }
        // the report columns of each entry
        for (e, ms) in entries.iter_mut().zip(&members) {
            let first = &meta[ms[0]];
            let pinfo = protein_info(&first.protein);
            let peptide = &db[first.feature.peptide_idx];
            let ids: BTreeSet<String> = ms
                .iter()
                .map(|&i| {
                    let p = protein_info(&meta[i].protein);
                    if p.protein_id.is_empty() {
                        meta[i].protein.clone()
                    } else {
                        p.protein_id.clone()
                    }
                })
                .collect();
            let peptides: BTreeSet<String> = ms.iter().map(|&i| String::from_utf8_lossy(&db[meta[i].feature.peptide_idx].sequence).to_string()).collect();
            let mapped_genes: BTreeSet<String> = ms.iter().map(|&i| meta[i].mapped_genes.clone()).filter(|g| !g.is_empty()).collect();
            let mapped_proteins: BTreeSet<String> = ms
                .iter()
                .flat_map(|&i| db[meta[i].feature.peptide_idx].proteins.iter().map(|p| p.to_string()).collect::<Vec<_>>())
                .filter(|p| *p != first.protein)
                .collect();
            let indistinguishable = sage_core_group_members(&first_group(first, &self.database), &first.protein);
            let (start, end, window) =
                place(&peptide.sequence, pinfo.sequence.as_bytes()).map_or((0, 0, String::new()), |(a, b, w)| (a, b, w));
            let protein_id = if pinfo.protein_id.is_empty() { first.protein.clone() } else { pinfo.protein_id.clone() };
            e.info = match level {
                Level::Gene => vec![e.index.clone(), ids.into_iter().collect::<Vec<_>>().join(";")],
                Level::Protein => vec![
                    protein_id.clone(),
                    first.gene.clone(),
                    first.protein.clone(),
                    protein_id,
                    pinfo.entry_name.clone(),
                    pinfo.description.clone(),
                    pinfo.organism.clone(),
                    indistinguishable,
                ],
                Level::Peptide | Level::ModifiedPeptide => {
                    let mut v = vec![
                        e.index.clone(),
                        first.gene.clone(),
                        protein_id,
                        peptides.into_iter().collect::<Vec<_>>().join(";"),
                    ];
                    if level == Level::ModifiedPeptide {
                        v.push(assigned_modifications(peptide, db));
                    }
                    v.extend([
                        window,
                        start.to_string(),
                        end.to_string(),
                        first.protein.clone(),
                        pinfo.entry_name.clone(),
                        pinfo.description.clone(),
                        mapped_genes.into_iter().collect::<Vec<_>>().join(";"),
                        mapped_proteins.into_iter().collect::<Vec<_>>().join(";"),
                    ]);
                    v
                }
                Level::MultiSite | Level::SingleSite => {
                    // the localized residues in lower case
                    let localized: BTreeSet<String> = ms
                        .iter()
                        .map(|&i| {
                            let p = &db[meta[i].feature.peptide_idx];
                            let loc: HashSet<usize> = self.localized_sites(&meta[i], p, ts).into_iter().map(|x| x.0).collect();
                            p.sequence
                                .iter()
                                .enumerate()
                                .map(|(j, &r)| if loc.contains(&j) { (r as char).to_ascii_lowercase() } else { r as char })
                                .collect()
                        })
                        .collect();
                    let parts: Vec<&str> = e.index.split('_').collect();
                    let (site_start, site_end) = (parts.get(1).copied().unwrap_or(""), parts.get(2).copied().unwrap_or(""));
                    vec![
                        e.index.clone(),
                        first.gene.clone(),
                        protein_id,
                        localized.into_iter().collect::<Vec<_>>().join(";"),
                        window,
                        site_start.to_string(),
                        site_end.to_string(),
                        first.protein.clone(),
                        pinfo.entry_name.clone(),
                        pinfo.description.clone(),
                        mapped_genes.into_iter().collect::<Vec<_>>().join(";"),
                        mapped_proteins.into_iter().collect::<Vec<_>>().join(";"),
                    ]
                }
            };
        }
        if level != Level::SingleSite {
            return (keys, entries, None);
        }
        // single sites: each localized site of the multi-site entries; a site
        // seen singly localized takes those entries only (TMT-Integrator's
        // removeMultiSites)
        let mut site_members: BTreeMap<String, Vec<(usize, usize)>> = BTreeMap::new();
        for (e, entry) in entries.iter().enumerate() {
            let parts: Vec<&str> = entry.index.split('_').collect();
            if parts.len() < 6 {
                continue;
            }
            let n_localized: usize = parts[4].parse().unwrap_or(0);
            let protein = parts[0];
            // the localized positions: residue letter then number, repeated
            let positions = parts[5];
            let mut i = 0;
            let bytes = positions.as_bytes();
            while i < bytes.len() {
                let residue = bytes[i] as char;
                let mut j = i + 1;
                while j < bytes.len() && bytes[j].is_ascii_digit() {
                    j += 1;
                }
                site_members.entry(format!("{protein}_{residue}{}", &positions[i + 1..j])).or_default().push((e, n_localized));
                i = j;
            }
        }
        let mut site_entries: Vec<Entry> = Vec::new();
        let mut collapse: Vec<(u32, Vec<usize>)> = Vec::new();
        for (site, list) in site_members {
            let singles: Vec<usize> = list.iter().filter(|x| x.1 == 1).map(|x| x.0).collect();
            let chosen: Vec<usize> = if list.len() > 1 && !singles.is_empty() { singles } else { list.iter().map(|x| x.0).collect() };
            let base = &entries[chosen[0]];
            let mut info = base.info.clone();
            info[0] = site.clone();
            // the site's window, the site in lower case
            let residue_and_pos = site.rsplit('_').next().unwrap_or("");
            let pos: usize = residue_and_pos[1.min(residue_and_pos.len())..].parse().unwrap_or(0);
            let protein = &meta[members[chosen[0]][0]].protein;
            let seq = &protein_info(protein).sequence;
            if pos > 0 && pos <= seq.len() {
                let mut w = sequence_window(seq.as_bytes(), pos - 1);
                let mid = w.len() / 2;
                let lower = w[mid..mid + 1].to_ascii_lowercase();
                w.replace_range(mid..mid + 1, &lower);
                info[4] = w;
                info[5] = pos.to_string();
                info[6] = pos.to_string();
            }
            let key = site_entries.len() as u32;
            collapse.push((key, chosen));
            site_entries.push(Entry { index: site, info });
        }
        (keys, site_entries, Some(collapse))
    }

    /// The localized tagged sites of a PSM, (0-based position, probability):
    /// at or above `min_site_probability` by XNova's localization, or every
    /// tagged site as the search placed it (`min_site_probability` 0)
    fn localized_sites(&self, m: &PsmMeta, peptide: &Peptide, ts: &TmtSettings) -> Vec<(usize, f32)> {
        let min = ts.min_site_probability;
        if min <= 0.0 {
            return m.sites.iter().map(|&p| (p, 1.0)).collect();
        }
        let Some(loc) = &m.feature.localization else {
            // no localization: a site the peptide leaves no choice about
            return m.sites.iter().map(|&p| (p, 1.0)).filter(|_| m.sites.len() == count_candidates(peptide, &ts.mod_tags())).collect();
        };
        let mut out: Vec<(usize, f32)> = Vec::new();
        for g in &loc.groups {
            let mass = self.database.modifications.get(g.modification).mass;
            if !ts.mod_tags().iter().any(|&(_, t)| (mass - t).abs() <= 0.01) {
                continue;
            }
            for &(pos, p) in &g.sites {
                if p >= min {
                    out.push((pos as usize, p));
                }
            }
        }
        out.sort_by_key(|x| x.0);
        out
    }

    /// Write a level's reports: per normalization, ratios and abundances
    fn write_level_reports(
        &self,
        ctx: &LevelContext,
        tag: &str,
        header: &[&str],
        groups: &[Group],
        entries: &[Entry],
        collapse: Option<&[(u32, Vec<usize>)]>,
        scale: Option<&tmti::ChannelScale>,
    ) -> anyhow::Result<Vec<Url>> {
        let mut written = Vec::new();
        let s = ctx.settings;
        for &norm in &ctx.tmt.normalization {
            if s.analysis == Analysis::Abundance && matches!(norm, Normalization::Md | Normalization::Gn) {
                log::warn!("{tag}: {} normalization works on ratios; analysis \"abundance\" takes None or SL+IRS", norm.tag());
                continue;
            }
            let kinds: Vec<(&str, bool)> = match (s.analysis, norm) {
                (Analysis::Abundance, _) => vec![("raw2abundance", true)],
                (_, Normalization::SlIrs) => vec![("abundance", true)],
                _ => vec![("ratio", false), ("abundance", true)],
            };
            for (kind, abundance) in kinds {
                let (listed, table) = tmti::table_collapsed(groups, &ctx.design.plexes, norm, abundance, s, collapse, scale);
                let name = format!("{REPORT_DIR}/{kind}_{tag}_{}.tsv", norm.tag());
                let path = self.make_path(&name);
                let bytes = report_bytes(ctx, header, &listed, &table, entries)?;
                sage_cloudpath::write_bytes_sync(&path, bytes)?;
                written.push(path);
            }
        }
        log::info!("- {tag}: {} entries", groups.len());
        Ok(written)
    }

    /// `tmt_psms.tsv`
    fn write_tmt_psms(
        &self,
        design: &TmtDesign,
        psms: &[QuantPsm],
        meta: &[PsmMeta],
        fates: &[Fate],
        filenames: &[String],
    ) -> anyhow::Result<Url> {
        let db = &self.database;
        let mut w = csv::WriterBuilder::new().delimiter(b'\t').from_writer(Vec::new());
        let mut header: Vec<String> = [
            "file", "scan", "quant_scan", "plex", "peptide", "modified_peptide", "charge", "protein", "gene", "probability",
            "purity", "precursor_intensity", "summed_intensity", "used",
        ]
        .iter()
        .map(|s| s.to_string())
        .collect();
        if design.hyperplexed() {
            header.push("label".into());
        }
        header.extend(design.channels.iter().map(|c| format!("intensity_{c}")));
        let labels = psms.iter().any(|p| !p.resolution.is_empty());
        if labels {
            header.extend(design.channels.iter().map(|c| format!("snr_{c}")));
            header.extend(design.channels.iter().map(|c| format!("resolution_{c}")));
        }
        w.write_record(&header)?;
        for (i, (p, m)) in psms.iter().zip(meta).enumerate() {
            let peptide = &db[m.feature.peptide_idx];
            let plex = &design.plexes[p.plex];
            let sum: f64 = plex.channels().map(|c| p.intensities[c] as f64).sum();
            let mut row = vec![
                filenames.get(p.run).cloned().unwrap_or_default(),
                m.feature.spec_id.clone(),
                m.quant.map(|q| q.quant_id.clone()).unwrap_or_default(),
                plex.name.clone(),
                String::from_utf8_lossy(&peptide.sequence).to_string(),
                peptide.display(&db.modifications).to_string(),
                m.feature.charge.to_string(),
                m.protein.clone(),
                m.gene.clone(),
                format!("{:.6}", p.probability),
                p.purity.map_or("NA".into(), |x| format!("{x:.4}")),
                format!("{:.1}", p.ms1),
                format!("{sum:.1}"),
                fates[i].label().to_string(),
            ];
            if design.hyperplexed() {
                row.push(design.label_names.get(p.label as usize).cloned().unwrap_or_default());
            }
            row.extend(p.intensities.iter().map(|v| format!("{v:.1}")));
            if labels {
                if p.resolution.is_empty() {
                    row.extend(std::iter::repeat("NA".to_string()).take(2 * design.channels.len()));
                } else {
                    row.extend(p.snr.iter().map(|v| format!("{v:.2}")));
                    row.extend(p.resolution.iter().map(|v| format!("{v:.0}")));
                }
            }
            w.write_record(&row)?;
        }
        let path = self.make_path(PSM_TABLE);
        sage_cloudpath::write_bytes_sync(&path, w.into_inner()?)?;
        Ok(path)
    }

    /// The layout's warnings (the Design tab's checks), once per search
    fn log_layout(&self, design: &TmtDesign) {
        static LOGGED: std::sync::atomic::AtomicBool = std::sync::atomic::AtomicBool::new(false);
        if LOGGED.swap(true, std::sync::atomic::Ordering::Relaxed) {
            return;
        }
        for (warn, line) in layout_warnings(design, &self.parameters.quant.tmt_settings) {
            match warn {
                true => log::warn!("{line}"),
                false => log::info!("{line}"),
            }
        }
    }

    /// `tmt-report/<name>` (`channel_qc.tsv`, the crosslinks'
    /// `channel_qc_crosslinks.tsv`): each channel's reporters over its plex's
    /// PSMs, against the plex's sample channels; the channels that look
    /// mis-annotated said in the log
    fn write_channel_qc(&self, design: &TmtDesign, psms: &[QuantPsm], name: &str) -> anyhow::Result<Url> {
        let qc = channel_qc(design, psms);
        let mut w = csv::WriterBuilder::new().delimiter(b'\t').from_writer(Vec::new());
        w.write_record([
            "plex",
            "label",
            "channel",
            "role",
            "sample",
            "psms",
            "with_reporter",
            "median_reporter",
            "summed_reporter",
            "relative_to_plex",
            "flag",
        ])?;
        // a channel's sample: its column in the reports
        for q in &qc {
            let a = design.channel(q.plex, q.subplex, q.channel);
            let subplex = &design.plexes[q.plex].subplexes[q.subplex];
            let role = if !subplex.channels.contains(&q.channel) {
                "empty"
            } else if subplex.reference == Some(q.channel) || a.role == ChannelRole::Bridge {
                "bridge"
            } else {
                "sample"
            };
            w.write_record([
                design.plexes[q.plex].name.as_str(),
                design.label_of(q.plex, q.subplex).map_or("", String::as_str),
                a.channel.as_str(),
                role,
                if role == "empty" { String::new() } else { design.column(q.plex, q.subplex, q.channel) }.as_str(),
                &q.psms.to_string(),
                &format!("{:.3}", q.with_reporter),
                &format!("{:.1}", q.median),
                &format!("{:.4e}", q.sum),
                &format!("{:.3}", q.relative),
                q.flag.unwrap_or(""),
            ])?;
        }
        let flagged: Vec<&ChannelQc> = qc.iter().filter(|q| q.flag.is_some()).collect();
        if qc.is_empty() {
            log::info!("- channel check ({REPORT_DIR}/{name}): too few PSMs with reporters (20 per plex), or none in the samples' channels");
        } else if flagged.is_empty() {
            log::info!("- channel check ({REPORT_DIR}/{name}): every channel's reporters fit its annotation");
        } else {
            log::warn!("- channel check ({REPORT_DIR}/{name}): {} channel(s) look mis-annotated", flagged.len());
            for q in flagged.iter().take(8) {
                let a = design.channel(q.plex, q.subplex, q.channel);
                let lane = design.label_of(q.plex, q.subplex).map_or(String::new(), |l| format!(" ({l})"));
                let what = match q.flag {
                    Some(EMPTY_LOOKING) => "is annotated as a sample but its reporters look empty: mark it empty, or check its sample",
                    Some(CARRIER_LOOKING) => "carries several times the plex's reporters: a carrier (boost) channel? mark it empty to leave it out",
                    _ => "is left out but holds reporters like a sample's: a sample marked empty?",
                };
                log::warn!(
                    "  plex {}{lane}, channel {} ({}): reporters {:.0}% of the plex's sample channels' (median reporter {:.0}, in {:.0}% of the PSMs); it {what}",
                    design.plexes[q.plex].name,
                    a.channel,
                    if a.left_out() { "empty".to_string() } else { design.column(q.plex, q.subplex, q.channel) },
                    q.relative * 100.0,
                    q.median,
                    q.with_reporter * 100.0
                );
            }
            if flagged.len() > 8 {
                log::warn!("  and {} more", flagged.len() - 8);
            }
        }
        let path = self.make_path(format!("{REPORT_DIR}/{name}"));
        sage_cloudpath::write_bytes_sync(&path, w.into_inner()?)?;
        Ok(path)
    }

    /// `tmt-report/experiment_annotation.tsv`: FragPipe-Analyst's TMT
    /// annotation (plex, channel, sample, sample_name, condition, replicate)
    fn write_tmt_annotation(&self, design: &TmtDesign) -> anyhow::Result<Url> {
        let mut w = csv::WriterBuilder::new().delimiter(b'\t').from_writer(Vec::new());
        w.write_record(["plex", "channel", "sample", "sample_name", "condition", "replicate"])?;
        for (k, plex) in design.plexes.iter().enumerate() {
            for (sp, subplex) in plex.subplexes.iter().enumerate() {
                for &c in &subplex.channels {
                    let a = design.channel(k, sp, c);
                    let (mut condition, replicate) = condition_and_replicate(a, &plex.name);
                    let mut sample_name = a.sample.clone();
                    // hyperplexing with samples the labels share: each label's
                    // channels are samples of their own
                    if let Some(label) = design.condition_label(k, sp) {
                        condition = format!("{condition}_{label}");
                        sample_name = format!("{sample_name}_{label}");
                    }
                    w.write_record([
                        plex.name.as_str(),
                        a.channel.as_str(),
                        design.column(k, sp, c).as_str(),
                        sample_name.as_str(),
                        condition.as_str(),
                        replicate.as_str(),
                    ])?;
                }
            }
        }
        let path = self.make_path(format!("{REPORT_DIR}/experiment_annotation.tsv"));
        sage_cloudpath::write_bytes_sync(&path, w.into_inner()?)?;
        Ok(path)
    }

    /// `tmt-report/msstats_tmt.csv`: MSstatsTMT's PSM-level input, the PSMs
    /// step 1 kept, each channel's reporter intensity
    fn write_msstats_tmt(
        &self,
        design: &TmtDesign,
        psms: &[QuantPsm],
        meta: &[PsmMeta],
        fates: &[Fate],
        filenames: &[String],
    ) -> anyhow::Result<Url> {
        let db = &self.database;
        let s = &self.parameters.quant.tmt_settings;
        let fraction = fractions(design, filenames, &self.parameters.quant.experiments);
        let tech = tech_reps(filenames, &self.parameters.quant.experiments);
        let mut w = csv::WriterBuilder::new().from_writer(Vec::new());
        w.write_record([
            "ProteinName", "PeptideSequence", "Charge", "PSM", "Mixture", "TechRepMixture", "Run", "Fraction", "Channel",
            "Condition", "BioReplicate", "Intensity",
        ])?;
        for (i, (p, m)) in psms.iter().zip(meta).enumerate() {
            if fates[i] != Fate::Used {
                continue;
            }
            let peptide = &db[m.feature.peptide_idx];
            let modified = peptide.display(&db.modifications).to_string();
            let plex = &design.plexes[p.plex];
            let run = filenames.get(p.run).cloned().unwrap_or_default();
            for (sp, subplex) in plex.subplexes.iter().enumerate().filter(|(_, x)| x.label == p.label) {
                // hyperplexing: the channel `<channel>_<label>`; the condition
                // too when the labels share the plex's samples
                let label = design.label_of(p.plex, sp);
                let condition_label = design.condition_label(p.plex, sp);
                for &c in &subplex.channels {
                    let a = design.channel(p.plex, sp, c);
                    let reference = (s.reference == Reference::Sample && subplex.reference == Some(c)) || a.role == ChannelRole::Bridge;
                    let (condition, replicate) = condition_and_replicate(a, &plex.name);
                    let (condition, replicate) = if reference { ("Norm".to_string(), "Norm".to_string()) } else { (condition, replicate) };
                    let v = p.intensities[c];
                    w.write_record([
                        m.protein.as_str(),
                        modified.as_str(),
                        &m.feature.charge.to_string(),
                        &format!("{modified}_{}_{}_{}", m.feature.charge, run, m.feature.spec_id.rsplit('=').next().unwrap_or(&m.feature.spec_id)),
                        plex.name.as_str(),
                        &tech[p.run].to_string(),
                        run.as_str(),
                        &fraction[p.run].to_string(),
                        &label.map_or(a.channel.clone(), |l| format!("{}_{l}", a.channel)),
                        &condition_label.map_or(condition.clone(), |l| format!("{condition}_{l}")),
                        replicate.as_str(),
                        &if v > 0.0 { format!("{v:.2}") } else { "NA".into() },
                    ])?;
                }
            }
        }
        let path = self.make_path(format!("{REPORT_DIR}/msstats_tmt.csv"));
        sage_cloudpath::write_bytes_sync(&path, w.into_inner()?)?;
        Ok(path)
    }
}

impl Runner {
    /// The isobaric quantification of the crosslinks: their CSMs at 1% CSM
    /// and crosslink FDR (target-target, rank 1, pairs and loop-links) through
    /// TMT-Integrator's steps, at the crosslinked species, residue-pair and
    /// protein-pair levels (`crosslink_levels`). MD and GN take each channel's
    /// median (and MAD) from the linear search's proteins of the same plexes
    /// (`crosslink_linear_normalization`) when it has 100 or more; the
    /// crosslinks' own otherwise.
    pub(super) fn quantify_tmt_crosslinks(
        &self,
        ctx: &super::crosslink_export::ExportContext,
        matches: &[sage_core::crosslink::CrosslinkMatch],
        settings: &sage_core::crosslink::CrosslinkSettings,
        ms1: &[ProcessedSpectrum],
        filenames: &[String],
    ) -> anyhow::Result<Vec<Url>> {
        use crate::tmt_input::CrosslinkLevel;
        use sage_core::crosslink::LinkKind;
        let started = std::time::Instant::now();
        let design = self.tmt_design(filenames)?;
        let ts = self.parameters.quant.tmt_settings.clone();
        let s = ts.integrator();
        let db = &self.database;
        let n_files = filenames.len();
        let quant = self.reporter_list();
        let quant_by: HashMap<(usize, &str), &TmtQuant> = quant.iter().map(|q| ((q.file_id, q.spec_id.as_str()), q)).collect();
        let csms: Vec<usize> = (0..matches.len())
            .filter(|&i| {
                let m = &matches[i];
                m.accepted(FDR) && m.rank == 1 && m.kind != LinkKind::Multi
            })
            .collect();
        if csms.is_empty() {
            log::info!("isobaric quantification of the crosslinks: no crosslink-spectrum matches at 1% FDR");
            return Ok(Vec::new());
        }

        // precursor intensities: each species' MS1 peak per charge and run
        let mut intensity: HashMap<((u32, u32), u8, usize), f64> = HashMap::new();
        if !ms1.is_empty() && (ts.ms1_intensity || ts.aggregation == tmti::Aggregation::Weighted) {
            let mut lfq = self.parameters.quant.lfq_settings;
            lfq.mbr.enabled = false;
            lfq.normalize = false;
            lfq.combine_charge_states = false;
            lfq.peptide_q_value = FDR;
            let voltages = self.recorded_voltages();
            let source = self.ms1_source(ms1, &voltages);
            let formulas = self.mod_formulas();
            let result = sage_core::crosslink_quant::quantify_features(
                matches,
                settings,
                &lfq,
                db,
                ms1,
                &source,
                n_files,
                None,
                &formulas,
                &sage_core::ms1quant::RunGroups::none(n_files),
            );
            for entry in &result.lfq {
                let key = sage_core::crosslink_quant::species_key(&matches[entry.csm]);
                for (run, &a) in entry.areas.iter().enumerate() {
                    if a > 0.0 {
                        intensity.insert((key, entry.charge.unwrap_or(0), run), a);
                    }
                }
            }
        }
        let lookup = Ms1Lookup::new(ms1);
        let tags = design.label.tag_masses();
        let excluded_prefixes = ts.excluded_prefixes();
        let n_channels = design.channels.len();

        let mut psms: Vec<QuantPsm> = Vec::with_capacity(csms.len());
        // per CSM: species, residue pair, protein pair, and the report columns
        let mut keys_of: Vec<[String; 3]> = Vec::with_capacity(csms.len());
        let mut columns: HashMap<String, Vec<String>> = HashMap::new();
        for &i in &csms {
            let m = &matches[i];
            let Some(plex) = design.run_plex[m.file_id] else { continue };
            let alpha = &db[m.alpha];
            let q = quant_by.get(&(m.file_id, m.spec_id.as_str())).copied();
            let (la, sa) = labelled(alpha, db, &tags);
            let beta = match (m.kind, m.beta) {
                (LinkKind::Inter, Some(b)) => Some(b),
                _ => None,
            };
            let (lb, sb) = beta.map_or((false, false), |b| labelled(&db[b], db, &tags));
            let proteins_a = alpha.proteins(&db.decoy_tag, db.generate_decoys);
            let position_a = ctx.absolute_positions(m.alpha, &[m.alpha_site]);
            let (proteins_b, position_b, kind) = match beta {
                Some(b) => (
                    db[b].proteins(&db.decoy_tag, db.generate_decoys),
                    ctx.absolute_positions(b, &[m.beta_site]),
                    if m.intra_protein { "intra" } else { "inter" },
                ),
                None => (proteins_a.clone(), ctx.absolute_positions(m.alpha, &[m.beta_site]), "loop"),
            };
            let (a, b) = if (proteins_a.as_str(), position_a.as_str()) <= (proteins_b.as_str(), position_b.as_str()) {
                ((proteins_a.clone(), position_a), (proteins_b.clone(), position_b))
            } else {
                ((proteins_b.clone(), position_b), (proteins_a.clone(), position_a))
            };
            let peptide_a = alpha.display(&db.modifications).to_string();
            let species = match beta {
                Some(bx) => {
                    let pb = db[bx].display(&db.modifications).to_string();
                    if peptide_a <= pb {
                        format!("{peptide_a}--{pb}")
                    } else {
                        format!("{pb}--{peptide_a}")
                    }
                }
                None => format!("{peptide_a} (loop {}-{})", m.alpha_site + 1, m.beta_site + 1),
            };
            let residue = format!("{}:{}--{}:{}", a.0, a.1, b.0, b.1);
            let protein = format!("{}--{}", a.0, b.0);
            columns.entry(species.clone()).or_insert_with(|| vec![proteins_a.clone(), proteins_b.clone(), species.clone(), kind.to_string()]);
            columns.entry(residue.clone()).or_insert_with(|| vec![a.0.clone(), a.1.clone(), b.0.clone(), b.1.clone(), kind.to_string()]);
            columns.entry(protein.clone()).or_insert_with(|| vec![a.0.clone(), b.0.clone(), kind.to_string()]);
            keys_of.push([species, residue, protein]);

            let excluded = [proteins_a.as_str(), proteins_b.as_str()]
                .iter()
                .any(|p| p.contains("contam_") || excluded_prefixes.iter().any(|x| p.contains(x.as_str())));
            let purity = q.and_then(|q| q.isolation.as_ref()).and_then(|iso| {
                sage_core::tmt::purity(&lookup, m.file_id, iso, m.calcmass, m.charge, PURITY_PPM)
            });
            let values = q.map(|q| self.reporter_values(q)).unwrap_or_else(|| vec![0.0; n_channels]);
            let (resolution, snr) = match q {
                Some(q) if q.resolution.len() == n_channels => (q.resolution.clone(), q.snr().unwrap_or_default()),
                _ => (Vec::new(), Vec::new()),
            };
            let key = sage_core::crosslink_quant::species_key(m);
            let ion = {
                use std::hash::{Hash, Hasher};
                let mut h = std::collections::hash_map::DefaultHasher::new();
                keys_of.last().map(|k| k[0].clone()).hash(&mut h);
                m.charge.hash(&mut h);
                h.finish()
            };
            psms.push(QuantPsm {
                plex,
                run: m.file_id,
                ion,
                probability: 1.0 - m.spectrum_q.max(m.crosslink_q),
                purity,
                labelled: la || lb,
                overlabelled: sa || sb,
                unique: true,
                gene_category: 2,
                excluded,
                ntt: 2,
                carries_mod: true,
                rt: m.rt,
                ms1: intensity.get(&(key, m.charge, m.file_id)).copied().unwrap_or(0.0),
                intensities: values,
                resolution,
                snr,
                label: db.silac_channel(m.alpha).unwrap_or(0),
            });
        }
        self.log_layout(&design);
        let (fates, thresholds) = tmti::filter(&psms, &design.plexes, &s);
        let rows = tmti::ratios(&psms, &fates, &design.plexes, &s);
        let used = fates.iter().filter(|f| **f == Fate::Used).count();
        log::info!("isobaric quantification of the crosslinks: {used} of {} crosslink-spectrum matches at 1% FDR used", csms.len());
        self.log_fates(&fates, &thresholds, &design);
        self.log_ms1_coverage(&psms, &fates, &design);
        let mut written = vec![self.write_channel_qc(&design, &psms, "channel_qc_crosslinks.tsv")?];
        let rows_of: Vec<CsmRow> = csms
            .iter()
            .zip(&keys_of)
            .map(|(&i, k)| {
                let m = &matches[i];
                let q = quant_by.get(&(m.file_id, m.spec_id.as_str())).copied();
                CsmRow {
                    file: filenames.get(m.file_id).cloned().unwrap_or_default(),
                    scan: m.spec_id.clone(),
                    quant_scan: q.map(|q| q.quant_id.clone()).unwrap_or_default(),
                    keys: k.clone(),
                    charge: m.charge,
                }
            })
            .collect();
        written.push(self.write_tmt_csms(&design, &psms, &rows_of, &fates)?);
        written.push(self.write_tmt_annotation(&design)?);
        if ts.msstats {
            written.push(self.write_msstats_crosslinks(&design, &psms, &rows_of, &fates, filenames)?);
        }

        // the linear proteins' channel medians, when there are enough
        let scale = self
            .tmt_linear
            .as_ref()
            .filter(|x| ts.crosslink_linear_normalization && x.groups >= 100 && x.medians.len() == design.plexes.len());
        if ts.crosslink_linear_normalization && scale.is_none() && ts.normalization.iter().any(|n| matches!(n, Normalization::Md | Normalization::Gn)) {
            log::info!("- crosslinks normalized on themselves: the linear search quantified fewer than 100 proteins (or none)");
        }
        let ctx_level = LevelContext { design: &design, settings: &s, tmt: &ts };
        for &level in &ts.crosslink_levels {
            let at = match level {
                CrosslinkLevel::Species => 0,
                CrosslinkLevel::ResiduePair => 1,
                CrosslinkLevel::ProteinPair => 2,
            };
            let mut index: HashMap<&str, u32> = HashMap::new();
            let mut entries: Vec<Entry> = Vec::new();
            let mut keys: Vec<Option<u32>> = vec![None; psms.len()];
            for (i, k) in keys_of.iter().enumerate() {
                if fates[i] != Fate::Used {
                    continue;
                }
                let name = k[at].as_str();
                let n = index.len() as u32;
                let id = *index.entry(name).or_insert(n);
                if id as usize == entries.len() {
                    let mut info = vec![name.to_string()];
                    info.extend(columns[name].iter().cloned());
                    entries.push(Entry { index: name.to_string(), info });
                }
                keys[i] = Some(id);
            }
            if entries.is_empty() {
                continue;
            }
            let groups = tmti::aggregate(&psms, &rows, &keys, &design.plexes, &s);
            let header: &[&str] = match level {
                CrosslinkLevel::Species => &["Index", "NumberPSM", "Proteins1", "Proteins2", "Species", "Kind", "MaxPepProb"],
                CrosslinkLevel::ResiduePair => &["Index", "NumberPSM", "Protein1", "Position1", "Protein2", "Position2", "Kind", "MaxPepProb"],
                CrosslinkLevel::ProteinPair => &["Index", "NumberPSM", "Protein1", "Protein2", "Kind", "MaxPepProb"],
            };
            written.extend(self.write_level_reports(&ctx_level, level.tag(), header, &groups, &entries, None, scale)?);
        }
        log::info!("- crosslink reports in {REPORT_DIR}/ ({} ms)", started.elapsed().as_millis());
        Ok(written)
    }
}

/// A crosslink-spectrum match's columns in `tmt_csms.tsv`
pub(super) struct CsmRow {
    pub file: String,
    pub scan: String,
    pub quant_scan: String,
    /// Species, residue pair, protein pair
    pub keys: [String; 3],
    pub charge: u8,
}

impl Runner {
    /// `tmt_csms.tsv`: every crosslink-spectrum match at 1% FDR with what
    /// step 1 made of it
    fn write_tmt_csms(&self, design: &TmtDesign, psms: &[QuantPsm], rows: &[CsmRow], fates: &[Fate]) -> anyhow::Result<Url> {
        let mut w = csv::WriterBuilder::new().delimiter(b'\t').from_writer(Vec::new());
        let mut header: Vec<String> = [
            "file", "scan", "quant_scan", "plex", "species", "residue_pair", "protein_pair", "charge", "probability", "purity",
            "precursor_intensity", "summed_intensity", "used",
        ]
        .iter()
        .map(|s| s.to_string())
        .collect();
        header.extend(design.channels.iter().map(|c| format!("intensity_{c}")));
        w.write_record(&header)?;
        for ((p, r), fate) in psms.iter().zip(rows).zip(fates) {
            let plex = &design.plexes[p.plex];
            let sum: f64 = plex.channels().map(|c| p.intensities[c] as f64).sum();
            let mut row = vec![
                r.file.clone(),
                r.scan.clone(),
                r.quant_scan.clone(),
                plex.name.clone(),
                r.keys[0].clone(),
                r.keys[1].clone(),
                r.keys[2].clone(),
                r.charge.to_string(),
                format!("{:.6}", p.probability),
                p.purity.map_or("NA".into(), |x| format!("{x:.4}")),
                format!("{:.1}", p.ms1),
                format!("{sum:.1}"),
                fate.label().to_string(),
            ];
            row.extend(p.intensities.iter().map(|v| format!("{v:.1}")));
            w.write_record(&row)?;
        }
        let path = self.make_path("tmt_csms.tsv");
        sage_cloudpath::write_bytes_sync(&path, w.into_inner()?)?;
        Ok(path)
    }

    /// `tmt-report/msstats_tmt_crosslinks.csv`: MSstatsTMT's input for the
    /// crosslinks, each residue pair a "protein" and each species a "peptide"
    fn write_msstats_crosslinks(
        &self,
        design: &TmtDesign,
        psms: &[QuantPsm],
        rows: &[CsmRow],
        fates: &[Fate],
        filenames: &[String],
    ) -> anyhow::Result<Url> {
        let s = &self.parameters.quant.tmt_settings;
        let fraction = fractions(design, filenames, &self.parameters.quant.experiments);
        let tech = tech_reps(filenames, &self.parameters.quant.experiments);
        let mut w = csv::WriterBuilder::new().from_writer(Vec::new());
        w.write_record([
            "ProteinName", "PeptideSequence", "Charge", "PSM", "Mixture", "TechRepMixture", "Run", "Fraction", "Channel",
            "Condition", "BioReplicate", "Intensity",
        ])?;
        for ((p, r), fate) in psms.iter().zip(rows).zip(fates) {
            if *fate != Fate::Used {
                continue;
            }
            let plex = &design.plexes[p.plex];
            for (sp, subplex) in plex.subplexes.iter().enumerate().filter(|(_, x)| x.label == p.label) {
                // hyperplexing: the channel `<channel>_<label>`; the condition
                // too when the labels share the plex's samples
                let label = design.label_of(p.plex, sp);
                let condition_label = design.condition_label(p.plex, sp);
                for &c in &subplex.channels {
                    let a = design.channel(p.plex, sp, c);
                    let reference = (s.reference == Reference::Sample && subplex.reference == Some(c)) || a.role == ChannelRole::Bridge;
                    let (condition, replicate) = condition_and_replicate(a, &plex.name);
                    let (condition, replicate) = if reference { ("Norm".to_string(), "Norm".to_string()) } else { (condition, replicate) };
                    let v = p.intensities[c];
                    w.write_record([
                        r.keys[1].as_str(),
                        r.keys[0].as_str(),
                        &r.charge.to_string(),
                        &format!("{}_{}_{}_{}", r.keys[0], r.charge, r.file, r.scan.rsplit('=').next().unwrap_or(&r.scan)),
                        plex.name.as_str(),
                        &tech[p.run].to_string(),
                        r.file.as_str(),
                        &fraction[p.run].to_string(),
                        &label.map_or(a.channel.clone(), |l| format!("{}_{l}", a.channel)),
                        &condition_label.map_or(condition.clone(), |l| format!("{condition}_{l}")),
                        replicate.as_str(),
                        &if v > 0.0 { format!("{v:.2}") } else { "NA".into() },
                    ])?;
                }
            }
        }
        let path = self.make_path(format!("{REPORT_DIR}/msstats_tmt_crosslinks.csv"));
        sage_cloudpath::write_bytes_sync(&path, w.into_inner()?)?;
        Ok(path)
    }
}

/// The reports' column of each plex's, lane's and channel's sample: a sample
/// of the plex's annotation (a sample several plexes name, `_<plex>` after
/// it; with hyperplexing then `_<label>`), a lane's own as given. A name
/// still shared by used channels takes what tells them apart: their labels,
/// then their plexes, then their channels
fn report_columns(
    annotation: &[Vec<Vec<ChannelAnnotation>>],
    own_lane: &[Vec<bool>],
    names: &[String],
    label_names: &[String],
) -> Vec<Vec<Vec<String>>> {
    let lanes = annotation.first().map_or(1, Vec::len);
    // the plexes naming each sample in their shared annotation
    let mut seen: HashMap<String, BTreeSet<usize>> = HashMap::new();
    for (k, rows) in annotation.iter().enumerate() {
        if let Some(l) = (0..rows.len()).find(|&l| !own_lane[k][l]) {
            for a in &rows[l] {
                seen.entry(a.sample.clone()).or_default().insert(k);
            }
        }
    }
    let mut columns: Vec<Vec<Vec<String>>> = annotation
        .iter()
        .zip(names)
        .enumerate()
        .map(|(k, (rows, plex))| {
            rows.iter()
                .enumerate()
                .map(|(l, row)| {
                    row.iter()
                        .map(|a| match (own_lane[k][l], lanes > 1) {
                            (true, _) => a.sample.clone(),
                            (false, shared_by_labels) => {
                                let several = seen.get(&a.sample).map_or(0, BTreeSet::len) > 1;
                                let base = if several { format!("{}_{plex}", a.sample) } else { a.sample.clone() };
                                if shared_by_labels {
                                    format!("{base}_{}", label_names[l])
                                } else {
                                    base
                                }
                            }
                        })
                        .collect()
                })
                .collect()
        })
        .collect();
    // names still shared by used channels: a lane's own takes its label, then
    // its plex; then any lane its channel
    for pass in 0..3 {
        let mut taken: HashMap<String, Vec<(usize, usize)>> = HashMap::new();
        for (k, rows) in columns.iter().enumerate() {
            for (l, row) in rows.iter().enumerate() {
                for (c, name) in row.iter().enumerate() {
                    if !annotation[k][l][c].left_out() {
                        taken.entry(name.clone()).or_default().push((k, l));
                    }
                }
            }
        }
        for (k, rows) in columns.iter_mut().enumerate() {
            for (l, row) in rows.iter_mut().enumerate() {
                if pass < 2 && !own_lane[k][l] {
                    continue;
                }
                for (c, name) in row.iter_mut().enumerate() {
                    if annotation[k][l][c].left_out() {
                        continue;
                    }
                    let Some(at) = taken.get(name.as_str()).filter(|at| at.len() > 1) else {
                        continue;
                    };
                    let add = match pass {
                        0 if at.iter().any(|&(_, ll)| ll != l) => label_names.get(l).cloned(),
                        1 if at.iter().any(|&(kk, _)| kk != k) => Some(names[k].clone()),
                        2 => Some(annotation[k][l][c].channel.clone()),
                        _ => None,
                    };
                    if let Some(add) = add {
                        *name = format!("{name}_{add}");
                    }
                }
            }
        }
    }
    columns
}

/// A channel annotated as a sample whose summed reporters are under this
/// share of its plex's sample channels' (their median) looks empty
const EMPTY_SHARE: f64 = 0.10;
/// A channel left out holding more than this share looks like a sample
const SAMPLE_SHARE: f64 = 0.30;
/// A sample channel holding more than this many times looks like a carrier
const CARRIER_TIMES: f64 = 5.0;
const EMPTY_LOOKING: &str = "probably empty";
const CARRIER_LOOKING: &str = "a carrier?";
const SAMPLE_LOOKING: &str = "left out, but holds reporters";

/// One channel's reporters in one sub-plex of a plex
#[derive(Clone, Debug, PartialEq)]
pub(super) struct ChannelQc {
    pub plex: usize,
    pub subplex: usize,
    pub channel: usize,
    /// The sub-plex's PSMs with reporters, and the share with this channel's
    pub psms: usize,
    pub with_reporter: f64,
    pub median: f64,
    /// The channel's reporters summed over the PSMs (its loading)
    pub sum: f64,
    /// Its sum against the median of the sub-plex's sample channels' sums
    pub relative: f64,
    pub flag: Option<&'static str>,
}

/// Each channel's reporters summed over its plex's PSMs (of its label, with
/// hyperplexing; PSMs with reporters only: its loading, as sample loading
/// normalization takes it), against the median of the plex's sample
/// channels' sums: a sample whose reporters look empty, a carrier among the
/// samples, a channel left out that holds a sample's. Sums, not medians:
/// sparse reporters (single-cell channels beside a carrier) have medians of 0
pub(super) fn channel_qc(design: &TmtDesign, psms: &[QuantPsm]) -> Vec<ChannelQc> {
    let counts = design.label.subplexes();
    let mut out = Vec::new();
    for (k, plex) in design.plexes.iter().enumerate() {
        let n_labels = (plex.subplexes.len() / counts.len().max(1)).max(1);
        for (sp, subplex) in plex.subplexes.iter().enumerate() {
            let which = (sp / n_labels).min(counts.len().saturating_sub(1));
            let start: usize = counts[..which].iter().sum();
            let range = start..start + counts.get(which).copied().unwrap_or(0);
            let mine: Vec<&QuantPsm> =
                psms.iter().filter(|p| p.plex == k && p.label == subplex.label && p.intensities.iter().any(|&x| x > 0.0)).collect();
            if mine.len() < 20 {
                continue;
            }
            let stats: Vec<(usize, f64, f64, f64)> = range
                .map(|c| {
                    let mut v: Vec<f64> = mine.iter().map(|p| p.intensities.get(c).copied().unwrap_or(0.0) as f64).collect();
                    let with = v.iter().filter(|&&x| x > 0.0).count() as f64 / v.len() as f64;
                    let sum: f64 = v.iter().sum();
                    (c, median_of(&mut v), sum, with)
                })
                .collect();
            let is_sample =
                |c: usize| subplex.channels.contains(&c) && subplex.reference != Some(c) && design.channel(k, sp, c).role == ChannelRole::Sample;
            let mut level: Vec<f64> = stats.iter().filter(|s| is_sample(s.0)).map(|s| s.2).collect();
            let level = median_of(&mut level);
            if level <= 0.0 {
                continue;
            }
            for (c, m, sum, with) in stats {
                let relative = sum / level;
                let used = subplex.channels.contains(&c);
                let flag = if is_sample(c) && relative < EMPTY_SHARE {
                    Some(EMPTY_LOOKING)
                } else if is_sample(c) && relative > CARRIER_TIMES {
                    Some(CARRIER_LOOKING)
                } else if !used && relative > SAMPLE_SHARE {
                    Some(SAMPLE_LOOKING)
                } else {
                    None
                };
                out.push(ChannelQc { plex: k, subplex: sp, channel: c, psms: mine.len(), with_reporter: with, median: m, sum, relative, flag });
            }
        }
    }
    out
}

fn median_of(v: &mut [f64]) -> f64 {
    if v.is_empty() {
        return 0.0;
    }
    v.sort_by(f64::total_cmp);
    let n = v.len();
    if n % 2 == 1 {
        v[n / 2]
    } else {
        (v[n / 2 - 1] + v[n / 2]) / 2.0
    }
}

/// What may keep a layout from showing its conditions apart, as the Design
/// tab checks it, for sage.exe's own users: (a warning, the line)
pub(super) fn layout_warnings(design: &TmtDesign, ts: &TmtSettings) -> Vec<(bool, String)> {
    let mut out = Vec::new();
    let virtual_ref = ts.reference != Reference::Sample;
    let sl_irs = ts.normalization.contains(&Normalization::SlIrs);
    // the units normalized apart: each plex, and with samples per SILAC
    // label each plex's label (shared lanes: the plex's, said once)
    let lanes = design.own_lane.iter().flatten().any(|&own| own);
    let mut units: Vec<(usize, usize, String)> = Vec::new();
    for (k, plex) in design.plexes.iter().enumerate() {
        for l in 0..design.annotation[k].len() {
            if lanes {
                units.push((k, l, format!("{} ({})", plex.name, design.label_names[l])));
            } else if l == 0 {
                units.push((k, l, plex.name.clone()));
            }
        }
    }
    let unset = |a: &ChannelAnnotation, plex: &str| {
        a.role == ChannelRole::Sample && a.sample == format!("{plex}_{}", a.channel) && a.condition.is_empty() && a.replicate.is_empty()
    };
    // channels without a sample in plexes whose other channels have one
    // named (a bridge or empty channels alone leave the rest samples)
    for (k, l, unit) in &units {
        let plex = &design.plexes[*k];
        let row = &design.annotation[*k][*l];
        {
            let missing: Vec<&str> = row.iter().filter(|a| unset(a, &plex.name)).map(|a| a.channel.as_str()).collect();
            let named = row.iter().any(|a| a.role == ChannelRole::Sample && !a.left_out() && !unset(a, &plex.name));
            if named && !missing.is_empty() {
                out.push((
                    true,
                    format!(
                        "plex {unit}: channel(s) {} have no sample annotated: they are reported as samples{}; mark them empty (\"role\": \"empty\", or sample NA) if they are",
                        missing.join(", "),
                        if virtual_ref { ", and their noise counts in the virtual reference" } else { "" }
                    ),
                ));
            }
        }
    }
    // conditions confounded with the units
    if units.len() > 1 {
        let conditions: Vec<BTreeSet<String>> = units
            .iter()
            .map(|(k, l, _)| {
                let plex = &design.plexes[*k].name;
                design.annotation[*k][*l]
                    .iter()
                    .filter(|a| !a.left_out() && a.role == ChannelRole::Sample && !unset(a, plex))
                    .map(|a| condition_and_replicate(a, plex).0)
                    .collect()
            })
            .collect();
        let all: BTreeSet<&String> = conditions.iter().flatten().collect();
        let alone: Vec<&str> = (0..units.len()).filter(|&u| conditions[u].len() == 1).map(|u| units[u].2.as_str()).collect();
        if all.len() > 1 && !alone.is_empty() {
            let which = match (alone.len() == units.len(), lanes) {
                (true, false) => "each plex holds one condition".to_string(),
                (true, true) => "each plex's SILAC label holds one condition".to_string(),
                (false, _) => format!("plex(es) {} hold one condition only", alone.join(", ")),
            };
            let (warn, why) = if virtual_ref && sl_irs {
                (true, "SL+IRS without a bridge scales every plex to the same level, which removes the differences between their conditions; add a bridge to every plex (\"role\": \"bridge\", tmt_settings.reference sample), or spread the conditions over the plexes")
            } else if virtual_ref {
                (true, "ratios to each plex's average cannot show the differences between their conditions, and the abundances keep them only through the MS1 reference intensity; spread the conditions over the plexes, or add a bridge")
            } else {
                (false, "the bridge links the plexes, but plex and condition effects cannot be told apart")
            };
            out.push((warn, format!("isobaric design: {which}: {why}")));
        }
    }
    if virtual_ref && design.annotation.iter().flatten().flatten().any(|a| a.role == ChannelRole::Bridge) {
        out.push((
            false,
            "isobaric design: channels are marked as the bridge, but the reference is virtual (tmt_settings.reference): the bridges are reported as samples".to_string(),
        ));
    }
    out
}

/// Each run's fraction within its plex: as the design gives it, else 1, 2,
/// ... in file order
fn fractions(design: &TmtDesign, filenames: &[String], experiments: &[RunDesign]) -> Vec<usize> {
    let mut fraction = vec![0usize; filenames.len()];
    for k in 0..design.plexes.len() {
        let mut n = 0;
        for (run, p) in design.run_plex.iter().enumerate() {
            if *p == Some(k) {
                n += 1;
                fraction[run] = find_run(experiments, &filenames[run]).and_then(|d| d.fraction).map_or(n, |f| f as usize);
            }
        }
    }
    fraction
}

/// Each run's technical replicate (MSstatsTMT's TechRepMixture; 1 unless
/// the design gives one)
fn tech_reps(filenames: &[String], experiments: &[RunDesign]) -> Vec<u32> {
    filenames.iter().map(|f| find_run(experiments, f).and_then(|d| d.tech_rep).unwrap_or(1)).collect()
}

/// What the linear PSMs carry besides [`QuantPsm`]
pub(super) struct PsmMeta<'a> {
    pub feature: &'a Feature,
    pub quant: Option<&'a TmtQuant>,
    /// The group's first protein (accession)
    pub protein: String,
    pub gene: String,
    pub mapped_genes: String,
    /// 0-based positions of the residues carrying a modification tag
    pub sites: Vec<usize>,
}

/// The candidate residues of the modification tags in a peptide
fn count_candidates(peptide: &Peptide, tags: &[(char, f32)]) -> usize {
    peptide.sequence.iter().filter(|&&r| tags.iter().any(|&(t, _)| t == r as char)).count()
}

/// The proteins of a PSM's razor group (`A/B/C`)
fn first_group(m: &PsmMeta, db: &IndexedDatabase) -> String {
    m.feature
        .protein_groups
        .clone()
        .unwrap_or_else(|| db[m.feature.peptide_idx].proteins(&db.decoy_tag, db.generate_decoys))
        .split(';')
        .find(|g| g.split('/').any(|p| p == m.protein))
        .unwrap_or("")
        .to_string()
}

/// The group's other proteins, FragPipe's `Indistinguishable Proteins`
fn sage_core_group_members(group: &str, protein: &str) -> String {
    group.split('/').filter(|p| !p.is_empty() && *p != protein).collect::<Vec<_>>().join(", ")
}

/// A channel's condition and replicate for MSstatsTMT and FragPipe-Analyst:
/// as annotated, else from its sample name (`HEK_3`: condition HEK,
/// replicate 3); the default name `<plex>_<channel>` is a condition of its
/// own, replicate 1
pub(super) fn condition_and_replicate(a: &ChannelAnnotation, plex: &str) -> (String, String) {
    let default = a.sample == format!("{plex}_{}", a.channel);
    let (c, r) = match a.sample.rsplit_once('_') {
        Some((c, r)) if !default && !c.is_empty() && !r.is_empty() && r.chars().all(|x| x.is_ascii_digit()) => (c.to_string(), r.to_string()),
        _ => (a.sample.clone(), "1".to_string()),
    };
    (
        if a.condition.is_empty() { c } else { a.condition.clone() },
        if a.replicate.is_empty() { r } else { a.replicate.clone() },
    )
}

/// The info columns of each level, TMT-Integrator's (before
/// ReferenceIntensity; NumberPSM and MaxPepProb are added where it has them)
fn level_header(level: Level) -> &'static [&'static str] {
    match level {
        Level::Gene => &["Index", "NumberPSM", "ProteinID", "MaxPepProb"],
        Level::Protein => &[
            "Index", "NumberPSM", "Gene", "MaxPepProb", "Protein", "Protein ID", "Entry Name", "Protein Description", "Organism",
            "Indistinguishable Proteins",
        ],
        Level::Peptide | Level::MultiSite | Level::SingleSite => &[
            "Index", "Gene", "ProteinID", "Peptide", "SequenceWindow", "Start", "End", "MaxPepProb", "Spectrum Number", "Protein",
            "Entry Name", "Protein Description", "Mapped Genes", "Mapped Proteins",
        ],
        Level::ModifiedPeptide => &[
            "Index", "Gene", "ProteinID", "Peptide", "Assigned Modification", "SequenceWindow", "Start", "End", "MaxPepProb",
            "Spectrum Number", "Protein", "Entry Name", "Protein Description", "Mapped Genes", "Mapped Proteins",
        ],
    }
}

pub(super) struct LevelContext<'a> {
    pub design: &'a TmtDesign,
    pub settings: &'a IntegratorSettings,
    pub tmt: &'a TmtSettings,
}

/// One report: info columns (with NumberPSM / Spectrum Number and MaxPepProb
/// where the header has them), ReferenceIntensity, the channels, and
/// `RefInt_<plex>` with `print_ref_intensity`
pub(super) fn report_bytes(ctx: &LevelContext, header: &[&str], groups: &[Group], table: &tmti::Table, entries: &[Entry]) -> anyhow::Result<Vec<u8>> {
    let s = ctx.settings;
    let columns = ctx.design.reported(s.reference);
    let mut w = csv::WriterBuilder::new().delimiter(b'\t').flexible(true).from_writer(Vec::new());
    let mut head: Vec<String> = header.iter().map(|h| h.to_string()).collect();
    head.push("ReferenceIntensity".into());
    head.extend(columns.iter().map(|&(k, sp, _, c)| ctx.design.column(k, sp, c)));
    if ctx.tmt.print_ref_intensity {
        for (k, plex) in ctx.design.plexes.iter().enumerate() {
            for sp in 0..plex.subplexes.len() {
                let labels = ctx.design.label_names.len().max(1);
                let suffix = match ctx.design.label_names.get(plex.subplexes[sp].label as usize) {
                    Some(label) if ctx.design.hyperplexed() && plex.subplexes.len() > labels => format!("_{}_{label}", sp / labels + 1),
                    Some(label) if ctx.design.hyperplexed() => format!("_{label}"),
                    _ if plex.subplexes.len() > 1 => format!("_{}", sp + 1),
                    _ => String::new(),
                };
                head.push(format!("RefInt_{}{suffix}", ctx.design.plexes[k].name));
            }
        }
    }
    w.write_record(&head)?;
    let reported = tmti::reported(groups, s);
    for (gi, g) in groups.iter().enumerate() {
        if !reported[gi] {
            continue;
        }
        let Some(entry) = entries.get(g.key as usize) else { continue };
        // the info columns, NumberPSM and MaxPepProb put where the header has them
        let mut row: Vec<String> = Vec::with_capacity(head.len());
        let mut info = entry.info.iter();
        for h in header {
            match *h {
                "NumberPSM" | "Spectrum Number" => row.push(g.psms.to_string()),
                "MaxPepProb" => row.push(format!("{:.4}", g.max_probability)),
                _ => row.push(info.next().cloned().unwrap_or_default()),
            }
        }
        row.push(format_value(table.reference[gi]));
        for &(k, sp, i, _) in &columns {
            row.push(format_value(table.values[gi][k][sp][i]));
        }
        if ctx.tmt.print_ref_intensity {
            for refs in &g.ref_intensity {
                for &r in refs {
                    row.push(if r > 0.0 { format_value(if s.log2 { r.log2() } else { r }) } else { "NA".into() });
                }
            }
        }
        w.write_record(&row)?;
    }
    Ok(w.into_inner()?)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn annotate(channel: &str, sample: &str, condition: &str, role: ChannelRole) -> ChannelAnnotation {
        ChannelAnnotation { channel: channel.into(), sample: sample.into(), condition: condition.into(), role, ..Default::default() }
    }

    /// A TMT10 design of `rows` (per plex, per lane), every channel used
    /// unless left out, no reference channel
    fn design_of(rows: Vec<Vec<Vec<ChannelAnnotation>>>, own_lane: Vec<Vec<bool>>, label_names: Vec<String>) -> TmtDesign {
        let label = Isobaric::Tmt10;
        let channels = label.channels();
        let names: Vec<String> = (1..=rows.len()).map(|k| format!("P{k}")).collect();
        let n_labels = label_names.len().max(1);
        let plexes = rows
            .iter()
            .zip(&names)
            .map(|(lanes, name)| Plex {
                name: name.clone(),
                subplexes: (0..n_labels)
                    .map(|l| {
                        let row = &lanes[l.min(lanes.len() - 1)];
                        Subplex { channels: (0..row.len()).filter(|&c| !row[c].left_out()).collect(), reference: None, label: l as u8 }
                    })
                    .collect(),
            })
            .collect();
        let columns = report_columns(&rows, &own_lane, &names, &label_names);
        TmtDesign { label, channels, plexes, run_plex: Vec::new(), annotation: rows, own_lane, columns, label_names }
    }

    fn plex_of(name: &str, conditions: &[&str]) -> Vec<ChannelAnnotation> {
        Isobaric::Tmt10
            .channels()
            .iter()
            .zip(conditions)
            .enumerate()
            .map(|(i, (c, cond))| match *cond {
                "" => annotate(c, &format!("{name}_{c}"), "", ChannelRole::Sample),
                "NA" => annotate(c, "NA", "", ChannelRole::Empty),
                "Bridge" => annotate(c, &format!("Bridge_{name}"), "", ChannelRole::Bridge),
                cond => annotate(c, &format!("{cond}_{name}_{i}"), cond, ChannelRole::Sample),
            })
            .collect()
    }

    #[test]
    fn lanes_name_their_columns() {
        let labels = vec!["light".to_string(), "heavy".to_string()];
        let shared = plex_of("P1", &["A"; 10]);
        // the labels share the plex's samples: `<sample>_<label>`
        let d = design_of(vec![vec![shared.clone(), shared.clone()]], vec![vec![false, false]], labels.clone());
        assert_eq!(d.column(0, 0, 0), "A_P1_0_light");
        assert_eq!(d.column(0, 1, 0), "A_P1_0_heavy");
        assert_eq!(d.condition_label(0, 1).map(String::as_str), Some("heavy"));
        // a lane of its own: its samples as given, its conditions its own
        let mut heavy = plex_of("P1", &["B"; 10]);
        heavy[3].sample = "A_P1_3".into();
        let d = design_of(vec![vec![shared.clone(), heavy]], vec![vec![false, true]], labels);
        assert_eq!(d.column(0, 1, 0), "B_P1_0");
        assert_eq!(d.channel(0, 1, 0).condition, "B");
        assert_eq!(d.condition_label(0, 1), None);
        assert_eq!(d.label_of(0, 1).map(String::as_str), Some("heavy"));
        // a name the shared samples have, but no column: as given
        assert_eq!(d.column(0, 1, 3), "A_P1_3");
        assert_eq!(d.column(0, 0, 3), "A_P1_3_light");
        // two lanes of their own naming one sample alike: each its label after it
        let twin = plex_of("P1", &["C"; 10]);
        let d = design_of(vec![vec![twin.clone(), twin]], vec![vec![true, true]], vec!["light".into(), "heavy".into()]);
        assert_eq!((d.column(0, 0, 2), d.column(0, 1, 2)), ("C_P1_2_light".to_string(), "C_P1_2_heavy".to_string()));
        // two plexes' light lanes naming a pool alike: each its plex after it
        let mut p1 = plex_of("P1", &["C"; 10]);
        let mut p2 = plex_of("P2", &["D"; 10]);
        p1[9].sample = "pool_light".into();
        p2[9].sample = "pool_light".into();
        let d = design_of(
            vec![vec![p1.clone(), plex_of("P1", &["E"; 10])], vec![p2, plex_of("P2", &["F"; 10])]],
            vec![vec![true, true], vec![true, true]],
            vec!["light".into(), "heavy".into()],
        );
        assert_eq!((d.column(0, 0, 9), d.column(1, 0, 9)), ("pool_light_P1".to_string(), "pool_light_P2".to_string()));
        // two channels of one plex named alike: each its channel after it
        p1[1].sample = p1[0].sample.clone();
        let d = design_of(vec![vec![p1]], vec![vec![false]], Vec::new());
        assert_eq!((d.column(0, 0, 0), d.column(0, 0, 1)), ("C_P1_0_126".to_string(), "C_P1_0_127N".to_string()));
        // no hyperplexing: one lane, the samples as they are
        let d = design_of(vec![vec![shared]], vec![vec![false]], Vec::new());
        assert_eq!(d.column(0, 0, 0), "A_P1_0");
        assert_eq!(d.label_of(0, 0), None);
    }

    #[test]
    fn layouts_that_hide_conditions_are_said() {
        let p1 = plex_of("P1", &["Ctrl", "Ctrl", "Ctrl", "Ctrl", "Ctrl", "Ctrl", "Ctrl", "Ctrl", "Ctrl", ""]);
        let p2 = plex_of("P2", &["KO"; 10]);
        let d = design_of(vec![vec![p1], vec![p2]], vec![vec![false], vec![false]], Vec::new());
        let mut ts = TmtSettings::default();
        ts.reference = Reference::Average;
        ts.normalization = vec![Normalization::SlIrs];
        let w = layout_warnings(&d, &ts);
        assert!(w.iter().any(|(warn, t)| *warn && t.starts_with("plex P1: channel(s) 131N have no sample")), "{w:?}");
        assert!(w.iter().any(|(warn, t)| *warn && t.contains("each plex holds one condition") && t.contains("removes the differences")), "{w:?}");
        // empty channels alone: the others are samples, nothing to say
        let mut one_empty = plex_of("P1", &[""; 10]);
        one_empty[1] = annotate("127N", "NA", "", ChannelRole::Empty);
        let d1 = design_of(vec![vec![one_empty]], vec![vec![false]], Vec::new());
        assert!(layout_warnings(&d1, &ts).is_empty(), "{:?}", layout_warnings(&d1, &ts));
        // with a bridge: said, not warned
        ts.reference = Reference::Sample;
        let w = layout_warnings(&d, &ts);
        assert!(w.iter().any(|(warn, t)| !*warn && t.contains("cannot be told apart")), "{w:?}");
        // conditions spread over the plexes: nothing to say about them
        let mixed = plex_of("P1", &["Ctrl", "KO", "Ctrl", "KO", "Ctrl", "KO", "Ctrl", "KO", "Ctrl", "KO"]);
        let d = design_of(vec![vec![mixed.clone()], vec![mixed]], vec![vec![false], vec![false]], Vec::new());
        assert!(layout_warnings(&d, &ts).is_empty());
        // a sample per SILAC label: each label's channels are normalized
        // apart, so a label holding one condition hides it
        ts.reference = Reference::Average;
        let labels = vec!["light".to_string(), "heavy".to_string()];
        let d = design_of(vec![vec![plex_of("P1", &["WT"; 10]), plex_of("P1", &["KO"; 10])]], vec![vec![true, true]], labels.clone());
        let w = layout_warnings(&d, &ts);
        assert!(w.iter().any(|(warn, t)| *warn && t.contains("each plex's SILAC label holds one condition")), "{w:?}");
        // the labels sharing the plex's: said once, for the plex
        let half = plex_of("P1", &["WT", "WT", "WT", "WT", "WT", "", "", "", "", ""]);
        let d = design_of(vec![vec![half.clone(), half]], vec![vec![false, false]], labels);
        let w = layout_warnings(&d, &ts);
        assert_eq!(w.iter().filter(|(_, t)| t.contains("have no sample")).count(), 1, "{w:?}");
        assert!(w[0].1.starts_with("plex P1: channel(s) 129N, 129C, 130N, 130C, 131N have"), "{w:?}");
    }

    #[test]
    fn channels_whose_reporters_do_not_fit_their_annotation_are_flagged() {
        // 127N a sample but empty; 131N left out but full; 126 a carrier
        let mut row = plex_of("P1", &["A"; 10]);
        row[9] = annotate("131N", "NA", "", ChannelRole::Empty);
        let d = design_of(vec![vec![row]], vec![vec![false]], Vec::new());
        let psms: Vec<QuantPsm> = (0..40)
            .map(|i| {
                let base = 1000.0 + 10.0 * i as f32;
                let mut x = vec![base; 10];
                x[0] = base * 20.0;
                x[1] = base * 0.02;
                x[9] = base * 0.9;
                QuantPsm {
                    plex: 0,
                    run: 0,
                    ion: i,
                    probability: 1.0,
                    purity: None,
                    labelled: true,
                    overlabelled: false,
                    unique: true,
                    gene_category: 0,
                    excluded: false,
                    ntt: 2,
                    carries_mod: true,
                    rt: 10.0,
                    ms1: 0.0,
                    intensities: x,
                    label: 0,
                    resolution: Vec::new(),
                    snr: Vec::new(),
                }
            })
            .collect();
        let qc = channel_qc(&d, &psms);
        let flag = |c: usize| qc.iter().find(|q| q.channel == c).and_then(|q| q.flag);
        assert_eq!(flag(0), Some(CARRIER_LOOKING));
        assert_eq!(flag(1), Some(EMPTY_LOOKING));
        assert_eq!(flag(9), Some(SAMPLE_LOOKING));
        assert_eq!(flag(4), None);
        assert_eq!(qc.len(), 10);
    }

    #[test]
    fn peptide_places_and_windows() {
        let protein = b"MKAPLDARPEPTIDEKLLGSAVR";
        let (start, end, window) = place(b"PEPTIDEK", protein).unwrap();
        assert_eq!((start, end), (9, 16));
        assert_eq!(window, "KAPLDAR.PEPTIDEK.LLGSAVR");
        let (start, _, window) = place(b"MKAP", protein).unwrap();
        assert_eq!(start, 1);
        assert_eq!(window, "_______.MKAP.LDARPEP");
        assert!(place(b"WWW", protein).is_none());
    }

    #[test]
    fn conditions_and_replicates_from_sample_names() {
        let a = |s: &str| ChannelAnnotation { channel: "126".into(), sample: s.into(), ..Default::default() };
        assert_eq!(condition_and_replicate(&a("HEK_3"), "p"), ("HEK".to_string(), "3".to_string()));
        assert_eq!(condition_and_replicate(&a("Bridge"), "p"), ("Bridge".to_string(), "1".to_string()));
        // the default name is its own condition
        assert_eq!(condition_and_replicate(&a("plex1_126"), "plex1"), ("plex1_126".to_string(), "1".to_string()));
        let given = ChannelAnnotation { condition: "ctrl".into(), replicate: "2".into(), ..a("x_y") };
        assert_eq!(condition_and_replicate(&given, "p"), ("ctrl".to_string(), "2".to_string()));
    }

    #[test]
    fn values_print_as_numbers_or_na() {
        assert_eq!(format_value(f64::NAN), "NA");
        assert_eq!(format_value(1.5), "1.500000");
    }
}
