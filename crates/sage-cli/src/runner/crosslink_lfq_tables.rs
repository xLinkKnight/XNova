//! The crosslinks' label-free tables with each run's own peaks
//! (`peak_detection: "features"`), per sample (the experiment design's runs
//! of one experiment and replicate summed), from normalized intensities:
//!
//! * `crosslinks_lfq_residue_pairs.tsv`: each pair of linked residues
//!   (proteins and positions; loop-links too), summed over the species that
//!   link them (other peptides, missed cleavages, modifications, charges);
//! * `crosslinks_lfq_protein_pairs.tsv`: each pair of proteins.
//!
//! Each gets its summed intensity (IonQuant's rule: the `top_n` ions found
//! often enough) and its MaxLFQ intensity over its species' ions.

use super::crosslink_export::ExportContext;
use super::Runner;
use sage_cloudpath::Url;
use sage_core::crosslink::{CrosslinkMatch, LinkKind};
use sage_core::crosslink_quant::FeatureLfq;
use sage_core::ms1quant::proteins::{crosslink_design, maxlfq, summed};
use std::collections::BTreeMap;

/// The rows of one pair: its species' ions (per sample), how many species,
/// their kinds and the best crosslink q-value
#[derive(Default)]
struct Pair {
    ions: Vec<Vec<f64>>,
    species: usize,
    kinds: std::collections::BTreeSet<&'static str>,
    best_q: f32,
}

impl Runner {
    pub(super) fn write_crosslink_lfq_pairs(
        &self,
        ctx: &ExportContext,
        matches: &[CrosslinkMatch],
        result: &FeatureLfq,
        filenames: &[String],
    ) -> anyhow::Result<Vec<Url>> {
        let db = &self.database;
        // the crosslinked runs' samples (linear controls have no crosslinks)
        let design = crosslink_design(filenames, &self.parameters.quant.experiments);
        let n_samples = design.samples.len();
        let settings = self.parameters.quant.lfq_settings.proteins;
        let to_samples = |row: &Vec<f64>| -> Vec<f64> {
            let mut out = vec![0.0; n_samples];
            for (run, x) in row.iter().enumerate() {
                if let Some(sample) = design.run_sample[run] {
                    out[sample] += x;
                }
            }
            out
        };

        let mut residues: BTreeMap<(String, String, String, String), Pair> = BTreeMap::new();
        let mut proteins: BTreeMap<(String, String), Pair> = BTreeMap::new();
        for (e, entry) in result.lfq.iter().enumerate() {
            let m = &matches[entry.csm];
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
            // one key for A-B and B-A
            let (a, b) = if (proteins_a.as_str(), position_a.as_str()) <= (proteins_b.as_str(), position_b.as_str()) {
                ((proteins_a, position_a), (proteins_b, position_b))
            } else {
                ((proteins_b, position_b), (proteins_a, position_a))
            };
            let rows: Vec<Vec<f64>> = result.ions[e].iter().map(to_samples).collect();
            for pair in [
                residues.entry((a.0.clone(), a.1.clone(), b.0.clone(), b.1.clone())).or_insert_with(|| Pair { best_q: 1.0, ..Default::default() }),
                proteins.entry((a.0.clone(), b.0.clone())).or_insert_with(|| Pair { best_q: 1.0, ..Default::default() }),
            ] {
                pair.ions.extend(rows.iter().cloned());
                pair.species += 1;
                pair.kinds.insert(kind);
                pair.best_q = pair.best_q.min(m.crosslink_q);
            }
        }

        let float = |x: f64| if x == 0.0 { "0".to_string() } else { ryu::Buffer::new().format(x).to_string() };
        let values = |pair: &Pair| -> (Vec<f64>, Vec<f64>) {
            let intensity = summed(&pair.ions, &design.sample_experiment, settings.top_n, settings.min_freq, settings.min_experiments);
            let lfq = if settings.maxlfq { maxlfq(&pair.ions, n_samples, settings.min_ions) } else { vec![0.0; n_samples] };
            (intensity, lfq)
        };
        let sample_columns = |header: &mut Vec<String>| {
            for s in &design.samples {
                header.push(format!("{} intensity", s.name));
                if settings.maxlfq {
                    header.push(format!("{} maxlfq_intensity", s.name));
                }
            }
        };
        let mut paths = Vec::new();

        let mut w = csv::WriterBuilder::new().delimiter(b'\t').from_writer(vec![]);
        let mut header: Vec<String> = ["proteins_a", "abs_pos_a", "proteins_b", "abs_pos_b", "link_type", "species", "crosslink_q"]
            .iter()
            .map(|s| s.to_string())
            .collect();
        sample_columns(&mut header);
        w.write_record(&header)?;
        for ((pa, sa, pb, sb), pair) in &residues {
            let (intensity, lfq) = values(pair);
            let mut record = vec![
                pa.clone(),
                sa.clone(),
                pb.clone(),
                sb.clone(),
                pair.kinds.iter().copied().collect::<Vec<_>>().join(";"),
                pair.species.to_string(),
                pair.best_q.to_string(),
            ];
            for j in 0..n_samples {
                record.push(float(intensity[j]));
                if settings.maxlfq {
                    record.push(float(lfq[j]));
                }
            }
            w.write_record(&record)?;
        }
        let path = self.make_path("crosslinks_lfq_residue_pairs.tsv");
        sage_cloudpath::write_bytes_sync(&path, w.into_inner()?)?;
        paths.push(path);

        let mut w = csv::WriterBuilder::new().delimiter(b'\t').from_writer(vec![]);
        let mut header: Vec<String> =
            ["proteins_a", "proteins_b", "link_type", "species", "crosslink_q"].iter().map(|s| s.to_string()).collect();
        sample_columns(&mut header);
        w.write_record(&header)?;
        for ((pa, pb), pair) in &proteins {
            let (intensity, lfq) = values(pair);
            let mut record = vec![
                pa.clone(),
                pb.clone(),
                pair.kinds.iter().copied().collect::<Vec<_>>().join(";"),
                pair.species.to_string(),
                pair.best_q.to_string(),
            ];
            for j in 0..n_samples {
                record.push(float(intensity[j]));
                if settings.maxlfq {
                    record.push(float(lfq[j]));
                }
            }
            w.write_record(&record)?;
        }
        let path = self.make_path("crosslinks_lfq_protein_pairs.tsv");
        sage_cloudpath::write_bytes_sync(&path, w.into_inner()?)?;
        paths.push(path);
        log::info!(
            "- crosslink label-free tables: {} residue pairs (crosslinks_lfq_residue_pairs.tsv), {} protein pairs (crosslinks_lfq_protein_pairs.tsv)",
            residues.len(),
            proteins.len()
        );
        Ok(paths)
    }
}
