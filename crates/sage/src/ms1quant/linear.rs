//! [`super`] on a linear search: every peptide (with its modifications) is
//! an analyte, its PSMs per charge and run an identification, and the
//! result becomes the precursor table every LFQ output reads
//! (`lfq.tsv`, `lfq_long.tsv`, the report, `peptides.sage.tsv`).

use super::trace::{voltage_key, ISOTOPES};
use super::{Analyte, Identification, Origin, Quantified};
use crate::database::{IndexedDatabase, PeptideIx};
use crate::formula::ModFormulas;
use crate::lfq::{LfqSettings, Peak, PeakFile, PrecursorId};
use crate::ml::retention_alignment::Alignment;
use crate::scoring::Feature;
use std::collections::HashMap;

/// A linear search's analytes and identifications
pub struct LinearInputs {
    pub analytes: Vec<Analyte>,
    /// Each analyte's peptide
    pub peptides: Vec<PeptideIx>,
    pub identifications: Vec<Identification>,
    /// Each analyte's best peptide-level q-value
    pub q: Vec<f32>,
}

/// Target rank-1 PSMs at the cutoff (PSM and peptide q-value): each
/// peptide's per charge and run, one identification at their medians, and
/// with FAIMS one per voltage, each PSM's from `faims_cv(run, scan id, time)`
/// ([`super::Ms1Source::faims_cv`]), placed at each of its PSMs
/// ([`super::places`]); its isotope envelope from its residues and
/// modifications (`formulas`)
pub fn inputs(
    db: &IndexedDatabase,
    features: &[Feature],
    settings: &LfqSettings,
    formulas: &ModFormulas,
    faims_cv: impl Fn(usize, &str, f32) -> Option<f32>,
) -> LinearInputs {
    let cutoff = settings.peptide_q_value;
    let mut psms: Vec<&Feature> = features
        .iter()
        .filter(|f| f.label == 1 && f.rank == 1 && f.peptide_q <= cutoff && f.spectrum_q <= cutoff)
        .collect();
    psms.sort_by(|a, b| a.spectrum_q.total_cmp(&b.spectrum_q).then(b.discriminant_score.total_cmp(&a.discriminant_score)));

    let mut slot: HashMap<PeptideIx, usize> = HashMap::new();
    let mut sequences: HashMap<&[u8], u32> = HashMap::new();
    let mut proteins: HashMap<&str, u32> = HashMap::new();
    let mut out = LinearInputs { analytes: Vec::new(), peptides: Vec::new(), identifications: Vec::new(), q: Vec::new() };
    let mut places: HashMap<(usize, u8, usize, Option<i32>), (Option<f32>, Vec<(f32, f32)>)> = HashMap::new();
    let mut order: Vec<(usize, u8, usize, Option<i32>)> = Vec::new();
    for f in psms {
        let peptide = &db[f.peptide_idx];
        let analyte = *slot.entry(f.peptide_idx).or_insert_with(|| {
            let n = sequences.len() as u32;
            let peptide_group = *sequences.entry(&peptide.sequence[..]).or_insert(n);
            let n = proteins.len() as u32;
            let protein_group = peptide.proteins.first().map_or(u32::MAX, |p| *proteins.entry(&p[..]).or_insert(n));
            out.analytes.push(Analyte {
                mass: peptide.monoisotopic,
                envelope: formulas.peptide(peptide).envelope::<ISOTOPES>(),
                peptide_group,
                protein_group,
            });
            out.peptides.push(f.peptide_idx);
            out.q.push(f.peptide_q);
            out.analytes.len() - 1
        });
        out.q[analyte] = out.q[analyte].min(f.peptide_q);
        let cv = faims_cv(f.file_id, &f.spec_id, f.rt);
        let key = (analyte, f.charge, f.file_id, voltage_key(cv));
        let at = places.entry(key).or_insert_with(|| (cv, Vec::new()));
        if at.1.is_empty() {
            order.push(key);
        }
        at.1.push((f.rt, f.ims));
    }
    for key in order {
        let (cv, psms) = &places[&key];
        for (rt, mobility) in super::places(psms, cv.is_some()) {
            out.identifications.push(Identification { analyte: key.0, charge: key.1, file_id: key.2, rt, mobility, faims_cv: *cv });
        }
    }
    out
}

/// The engine's ions as precursors (each peptide with its charges summed,
/// or each charge on its own): per run the intensity before normalization,
/// and each run's peak (times on the aligned scale, as XNova 2.5's;
/// `q_value` the transfer's ion-level FDR, 0 for an MS2 identification; a
/// run without a peak has NaN times). The precursor's q-value is its
/// peptide's best identification.
pub fn areas(
    quantified: &Quantified,
    inputs: &LinearInputs,
    alignments: &[Alignment],
    n_files: usize,
    combine_charges: bool,
) -> HashMap<(PrecursorId, bool), (Peak, Vec<f64>), fnv::FnvBuildHasher> {
    let empty = PeakFile {
        apex_rt: f32::NAN,
        start_rt: f32::NAN,
        end_rt: f32::NAN,
        half_start_rt: f32::NAN,
        half_end_rt: f32::NAN,
        spectral_angle: 0.0,
        score: 0.0,
        q_value: 1.0,
    };
    // per precursor: the intensity per run, and the most intense ion's peak per run
    let mut table: HashMap<PrecursorId, (Vec<f64>, Vec<(f64, PeakFile)>, usize)> = HashMap::new();
    for ion in &quantified.ions {
        let peptide = inputs.peptides[ion.analyte];
        let id = if combine_charges { PrecursorId::Combined(peptide) } else { PrecursorId::Charged((peptide, ion.charge)) };
        let entry = table
            .entry(id)
            .or_insert_with(|| (vec![0.0; n_files], vec![(f64::NEG_INFINITY, empty.clone()); n_files], ion.analyte));
        for (run, feature) in ion.runs.iter().enumerate() {
            let Some(f) = feature else { continue };
            entry.0[run] += f.intensity;
            if f.intensity > entry.1[run].0 {
                let aligned = |t: f32| alignments.get(run).map_or(t, |a| a.transform(t));
                let peak = &f.peak;
                entry.1[run] = (
                    f.intensity,
                    PeakFile {
                        apex_rt: aligned(peak.apex_rt),
                        start_rt: aligned(peak.start_rt),
                        end_rt: aligned(peak.end_rt),
                        half_start_rt: aligned(peak.half_start_rt),
                        half_end_rt: aligned(peak.half_end_rt),
                        spectral_angle: peak.spectral_angle,
                        score: peak.spectral_angle * f.intensity.max(0.0).ln_1p(),
                        q_value: if f.origin == Origin::Ms2 { 0.0 } else { f.q },
                    },
                );
            }
        }
    }
    table
        .into_iter()
        .map(|(id, (intensities, files, analyte))| {
            let files: Vec<PeakFile> = files.into_iter().map(|(_, f)| f).collect();
            let total: f64 = intensities.iter().sum();
            let spectral_angle = if total > 0.0 {
                files.iter().zip(&intensities).map(|(f, i)| f.spectral_angle * i).sum::<f64>() / total
            } else {
                0.0
            };
            let score = files.iter().map(|f| f.score).fold(0.0, f64::max);
            let peak = Peak { rt: 0, spectral_angle, score, q_value: inputs.q[analyte], files };
            ((id, false), (peak, intensities))
        })
        .collect()
}
