//! `design.tsv`: the experiment design the search used, one row per run (an
//! isobaric search: per run and channel), for statistics after the search.
//! Columns: file, type (sample, linear, identify), plex, fraction, tech_rep,
//! batch, channel, role (sample, bridge, empty), sample (the tables'
//! column), condition, bio_rep.

use super::Runner;
use crate::tmt_input::ChannelRole;
use sage_core::ms1quant::proteins::{design, find_run, RunType};

/// The design table's file name
pub const DESIGN_TABLE: &str = "design.tsv";

impl Runner {
    /// Is there a design worth writing: a quantification, or a design given?
    fn wants_design_table(&self) -> bool {
        let q = &self.parameters.quant;
        q.lfq
            || q.tmt.is_some()
            || !q.experiments.is_empty()
            || self.database.silac.is_some()
            || self.parameters.crosslink.as_ref().is_some_and(|c| c.heavy_linker.is_some())
    }

    /// Write `design.tsv` (when [`Self::wants_design_table`])
    pub(super) fn write_design_table(&mut self) -> anyhow::Result<()> {
        if !self.wants_design_table() {
            return Ok(());
        }
        let filenames: Vec<String> = self
            .parameters
            .mzml_paths
            .iter()
            .map(|url| sage_cloudpath::filename(url).unwrap_or_else(|| url.as_str()).to_string())
            .collect();
        let bytes = self.design_table(&filenames)?;
        let path = self.make_path(DESIGN_TABLE);
        sage_cloudpath::write_bytes_sync(&path, bytes)?;
        self.parameters.output_paths.push(path);
        Ok(())
    }

    pub(super) fn design_table(&self, filenames: &[String]) -> anyhow::Result<Vec<u8>> {
        let experiments = &self.parameters.quant.experiments;
        let mut w = csv::WriterBuilder::new().delimiter(b'\t').from_writer(Vec::new());
        w.write_record([
            "file", "type", "plex", "fraction", "tech_rep", "batch", "channel", "role", "sample", "condition", "bio_rep",
        ])?;
        let type_name = |t: RunType| match t {
            RunType::Sample => "sample",
            RunType::Linear => "linear",
            RunType::Identify => "identify",
            RunType::Exclude => "exclude",
        };
        let num = |x: Option<u32>| x.map_or(String::new(), |x| x.to_string());
        // an isobaric search: a row per run and channel
        let tmt = match self.parameters.quant.tmt {
            Some(_) => self.tmt_design(filenames).ok(),
            None => None,
        };
        let samples = design(filenames, experiments);
        for (run, file) in filenames.iter().enumerate() {
            let entry = find_run(experiments, file);
            let run_type = entry.map_or(RunType::Sample, |d| d.run_type);
            let fraction = entry.and_then(|d| d.fraction);
            let tech_rep = entry.and_then(|d| d.tech_rep);
            let batch = entry.map_or("", |d| d.batch.as_str());
            match (&tmt, tmt.as_ref().and_then(|t| t.run_plex[run])) {
                (Some(t), Some(k)) => {
                    let plex = &t.plexes[k];
                    for (sp, subplex) in plex.subplexes.iter().enumerate() {
                        let label = t.label_names.get(subplex.label as usize).filter(|_| t.hyperplexed());
                        // every channel of the label type, the empty ones too
                        for (c, a) in t.annotation[k][t.lane(k, sp)].iter().enumerate() {
                            if !channel_in_subplex(t, k, sp, c) {
                                continue;
                            }
                            let used = subplex.channels.contains(&c);
                            let bridge = subplex.reference == Some(c) || a.role == ChannelRole::Bridge;
                            let role = if !used {
                                "empty"
                            } else if bridge {
                                "bridge"
                            } else {
                                "sample"
                            };
                            let (condition, replicate) = if role == "sample" {
                                super::tmt_quant::condition_and_replicate(a, &plex.name)
                            } else {
                                (String::new(), String::new())
                            };
                            // hyperplexed, a lane sharing the plex's samples:
                            // the condition of the label's channels, as in the
                            // reports
                            let condition = match t.condition_label(k, sp) {
                                Some(l) if !condition.is_empty() => format!("{condition}_{l}"),
                                _ => condition,
                            };
                            let sample = if used { t.column(k, sp, c) } else { String::new() };
                            let channel = label.map_or(a.channel.clone(), |l| format!("{}_{l}", a.channel));
                            w.write_record([
                                file.as_str(),
                                type_name(run_type),
                                plex.name.as_str(),
                                &num(fraction),
                                &num(tech_rep),
                                batch,
                                &channel,
                                role,
                                &sample,
                                &condition,
                                &replicate,
                            ])?;
                        }
                    }
                }
                _ => {
                    let sample = samples.run_sample[run].map(|s| &samples.samples[s]);
                    w.write_record([
                        file.as_str(),
                        type_name(run_type),
                        entry.map_or("", |d| d.plex.as_str()),
                        &num(fraction),
                        &num(tech_rep),
                        batch,
                        "",
                        "",
                        sample.map_or("", |s| s.name.as_str()),
                        sample.map_or("", |s| s.experiment.as_str()),
                        &num(sample.and_then(|s| s.replicate)),
                    ])?;
                }
            }
        }
        Ok(w.into_inner()?)
    }
}

/// Is channel `c` in sub-plex `sp` of plex `k`? The sub-plexes are the label
/// type's (TMT-35's two split the channels), each repeated per MS1 label
/// when hyperplexed.
fn channel_in_subplex(t: &super::tmt_quant::TmtDesign, k: usize, sp: usize, c: usize) -> bool {
    let counts = t.label.subplexes();
    let n_labels = t.plexes[k].subplexes.len() / counts.len().max(1);
    let which = (sp / n_labels.max(1)).min(counts.len().saturating_sub(1));
    let start: usize = counts[..which].iter().sum();
    (start..start + counts[which]).contains(&c)
}
