//! `lfq_sites.tsv`: each modification site's intensity per sample, as
//! IonQuant's site reports give them (`lfq_settings.site_reports`). IonQuant
//! does not publish its site columns, so this table is XNova's own, keyed like
//! `sites.tsv` (protein, position, residue, modification).
//!
//! * A quantified peptide counts for a site where its best PSM (lowest
//!   q-value, then highest score) localizes a variable modification there
//!   with at least `min_site_probability` (`sage_core::localization`).
//!   Without localization (Scoring & output) only the sites a peptide leaves
//!   no choice about count, at probability 1.
//! * A peptide with several sites counts for each. Modifications on a
//!   terminus and fixed ones have no sites; `exclude_mods` does not apply.
//! * Peptides that localize to the same sites are one form: of its ions at
//!   each charge only the most intense counts, so positional isomers traced
//!   onto the same MS1 peak are not counted twice.
//! * A site sits on every protein of its peptides (where each peptide first
//!   occurs); its intensity per sample is summed as the protein table sums
//!   ions (top N, min freq, min experiments), with the MaxLFQ intensity
//!   (when on) and the spectral count of its peptides.

use super::lfq_tables::ProteinInfo;
use super::Runner;
use sage_cloudpath::Url;
use sage_core::database::PeptideIx;
use sage_core::localization::{LocalizationSettings, Localizer};
use sage_core::modification::ModId;
use sage_core::ms1quant::linear::LinearInputs;
use sage_core::ms1quant::proteins::{maxlfq, summed, Design};
use sage_core::ms1quant::Quantified;
use sage_core::scoring::Feature;
use std::collections::{BTreeMap, BTreeSet, HashMap};

/// Residues each side of a site in its sequence window
const WINDOW: usize = 7;

/// `protein`'s residues around 0-based `at`, `_` past its ends
pub fn sequence_window(protein: &[u8], at: usize) -> String {
    (0..2 * WINDOW + 1)
        .map(|k| {
            let i = (at + k).checked_sub(WINDOW);
            match i.and_then(|i| protein.get(i)) {
                Some(&r) => r as char,
                None => '_',
            }
        })
        .collect()
}

/// What `write_lfq_sites` reads from the LFQ tables
pub(super) struct SiteInputs<'a> {
    pub quantified: &'a Quantified,
    pub inputs: &'a LinearInputs,
    pub features: &'a [Feature],
    pub design: &'a Design,
    /// Each ion's normalized intensity per sample
    pub ion_matrix: &'a [Vec<f64>],
    pub ions_of_analyte: &'a [Vec<usize>],
    /// PSMs per peptide and sample
    pub peptide_counts: &'a HashMap<PeptideIx, Vec<u32>>,
    /// FASTA headers and sequences, by accession
    pub info: &'a HashMap<String, ProteinInfo>,
}

struct Site {
    mass: f32,
    window: String,
    /// Contributing analytes
    analytes: BTreeSet<usize>,
    probability: f32,
    localization_q: f32,
}

impl Runner {
    /// `lfq_sites.tsv`, when any site has a quantified peptide
    pub(super) fn write_lfq_sites(&self, x: SiteInputs) -> anyhow::Result<Option<Url>> {
        let lfq = &self.parameters.quant.lfq_settings;
        let settings = lfq.proteins;
        let db = &self.database;
        let cutoff = lfq.peptide_q_value;
        let n_samples = x.design.samples.len();

        // each peptide's best PSM
        let mut best: HashMap<PeptideIx, &Feature> = HashMap::new();
        for f in x.features.iter().filter(|f| f.label == 1 && f.rank == 1 && f.spectrum_q <= cutoff && f.peptide_q <= cutoff) {
            let e = best.entry(f.peptide_idx).or_insert(f);
            if f.spectrum_q.total_cmp(&e.spectrum_q).then(e.discriminant_score.total_cmp(&f.discriminant_score)).is_lt() {
                *e = f;
            }
        }
        // without localization, the arrangements alone: a site with no
        // alternative has probability 1
        let unscored = match self.parameters.localization {
            Some(_) => None,
            None => Some(Localizer::new(&self.parameters.database.modifications, &LocalizationSettings::default())),
        };
        let min_p = if unscored.is_some() { 0.999 } else { lfq.min_site_probability };

        let mut sites: BTreeMap<(String, usize, char, String), Site> = BTreeMap::new();
        // each analyte's form: its sequence, mass and localized sites
        let mut forms: Vec<(Vec<u8>, i64, Vec<(ModId, u16)>)> = Vec::with_capacity(x.inputs.peptides.len());
        for (a, &p) in x.inputs.peptides.iter().enumerate() {
            let peptide = &db[p];
            let loc = match &unscored {
                Some(localizer) => localizer.localize_peptide(peptide, |_| 0.0),
                None => best.get(&p).and_then(|f| f.localization.clone()),
            };
            let mut localized: Vec<(ModId, u16)> = Vec::new();
            if let Some(loc) = loc {
                // where the peptide first occurs in each of its proteins
                let places: Vec<(&str, &[u8], usize)> = peptide
                    .proteins
                    .iter()
                    .filter_map(|acc| {
                        let sequence = x.info.get(acc.as_ref())?.sequence.as_bytes();
                        let start = sequence.windows(peptide.sequence.len()).position(|w| w == &peptide.sequence[..])?;
                        Some((acc.as_ref(), sequence, start))
                    })
                    .collect();
                for group in &loc.groups {
                    let m = db.modifications.get(group.modification);
                    let label = m.to_string();
                    let q = if unscored.is_some() { 0.0 } else { group.q };
                    for &(i, probability) in group.sites.iter().filter(|s| s.1 >= min_p) {
                        localized.push((group.modification, i));
                        for &(accession, sequence, start) in &places {
                            let at = start + i as usize;
                            let key = (accession.to_string(), at + 1, sequence[at] as char, label.clone());
                            let site = sites.entry(key).or_insert_with(|| Site {
                                mass: m.mass,
                                window: sequence_window(sequence, at),
                                analytes: BTreeSet::new(),
                                probability: 0.0,
                                localization_q: 1.0,
                            });
                            site.analytes.insert(a);
                            site.probability = site.probability.max(probability);
                            site.localization_q = site.localization_q.min(q);
                        }
                    }
                }
            }
            localized.sort_unstable();
            forms.push((peptide.sequence.to_vec(), (peptide.monoisotopic as f64 * 100.0).round() as i64, localized));
        }
        let has_variable_mods = !self.parameters.database.modifications.variable_mods.is_empty();
        if sites.is_empty() {
            if has_variable_mods {
                log::info!("- lfq_sites.tsv: no quantified peptide localizes a modification site");
            }
            return Ok(None);
        }

        let total = |i: usize| x.ion_matrix[i].iter().sum::<f64>();
        let mut w = csv::WriterBuilder::new().delimiter(b'\t').from_writer(vec![]);
        let mut header: Vec<String> = [
            "protein",
            "gene",
            "position",
            "residue",
            "modification",
            "mass",
            "sequence_window",
            "probability",
            "localization_q",
            "peptides",
        ]
        .iter()
        .map(|s| s.to_string())
        .collect();
        for s in &x.design.samples {
            header.push(format!("{} intensity", s.name));
            header.push(format!("{} maxlfq_intensity", s.name));
            header.push(format!("{} spectral_count", s.name));
        }
        w.write_record(&header)?;
        let mut modifications: BTreeSet<&str> = BTreeSet::new();
        let mut peptides_with_sites: BTreeSet<usize> = BTreeSet::new();
        for ((protein, position, residue, modification), site) in &sites {
            // one ion per form and charge: the most intense
            let mut chosen: HashMap<(&Vec<u8>, i64, &Vec<(ModId, u16)>, u8), usize> = HashMap::new();
            for &a in &site.analytes {
                let (sequence, mass, localized) = &forms[a];
                for &i in &x.ions_of_analyte[a] {
                    let key = (sequence, *mass, localized, x.quantified.ions[i].charge);
                    let e = chosen.entry(key).or_insert(i);
                    if total(i) > total(*e) {
                        *e = i;
                    }
                }
            }
            let mut ions: Vec<usize> = chosen.into_values().collect();
            ions.sort_unstable();
            let matrix: Vec<Vec<f64>> = ions.iter().map(|&i| x.ion_matrix[i].clone()).collect();
            let intensity = summed(&matrix, &x.design.sample_experiment, settings.top_n, settings.min_freq, settings.min_experiments);
            let lfq_values = if settings.maxlfq { maxlfq(&matrix, n_samples, settings.min_ions) } else { vec![0.0; n_samples] };
            let mut counts = vec![0u32; n_samples];
            for &a in &site.analytes {
                if let Some(c) = x.peptide_counts.get(&x.inputs.peptides[a]) {
                    for (o, v) in counts.iter_mut().zip(c) {
                        *o += v;
                    }
                }
            }
            let sequences: BTreeSet<&Vec<u8>> = site.analytes.iter().map(|&a| &forms[a].0).collect();
            modifications.insert(modification);
            peptides_with_sites.extend(site.analytes.iter().copied());
            let mut record = vec![
                protein.clone(),
                x.info.get(protein).map_or(String::new(), |p| p.gene.clone()),
                position.to_string(),
                residue.to_string(),
                modification.clone(),
                format!("{:.4}", site.mass),
                site.window.clone(),
                format!("{:.4}", site.probability),
                ryu::Buffer::new().format(site.localization_q).to_string(),
                sequences.len().to_string(),
            ];
            for j in 0..n_samples {
                record.push(float(intensity[j]));
                record.push(float(lfq_values[j]));
                record.push(counts[j].to_string());
            }
            w.write_record(&record)?;
        }
        let path = self.make_path("lfq_sites.tsv");
        sage_cloudpath::write_bytes_sync(&path, w.into_inner()?)?;
        log::info!(
            "- lfq_sites.tsv: {} sites of {} modification{} from {} quantified peptides ({})",
            sites.len(),
            modifications.len(),
            if modifications.len() == 1 { "" } else { "s" },
            peptides_with_sites.len(),
            if unscored.is_some() {
                "localization off: only sites a peptide leaves no choice about".to_string()
            } else {
                format!("localized at probability {} or more", lfq.min_site_probability)
            }
        );
        Ok(Some(path))
    }
}

fn float(x: f64) -> String {
    if x == 0.0 {
        "0".to_string()
    } else {
        ryu::Buffer::new().format(x).to_string()
    }
}

#[cfg(test)]
mod test {
    use super::sequence_window;

    #[test]
    fn sequence_windows_pad_past_the_ends() {
        let protein = b"MSTKPEPTIDESEQ";
        assert_eq!(sequence_window(protein, 0), "_______MSTKPEPT");
        assert_eq!(sequence_window(protein, 7), "MSTKPEPTIDESEQ_");
        assert_eq!(sequence_window(protein, 13), "PTIDESEQ_______");
        assert_eq!(sequence_window(protein, 7).len(), 15);
    }
}
