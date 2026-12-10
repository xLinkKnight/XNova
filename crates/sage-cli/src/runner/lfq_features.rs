//! Label-free quantification of a linear search with each run's own peaks
//! and match-between-runs (`sage_core::ms1quant`, `peak_detection:
//! "features"`): the engine, its log lines and its tables (`lfq_tables`).
//! Its precursors feed the same outputs as XNova 2.5's tracing (`lfq.tsv`,
//! `lfq_long.tsv`, the report).

use super::Runner;
use sage_core::lfq::{Peak, PrecursorId};
use sage_core::ml::retention_alignment::Alignment;
use sage_core::scoring::Feature;
use sage_core::spectrum::ProcessedSpectrum;
use std::collections::HashMap;

impl Runner {
    pub(super) fn quantify_ms1_linear(
        &self,
        features: &[Feature],
        ms1: &[ProcessedSpectrum],
        alignments: &[Alignment],
        filenames: &[String],
    ) -> anyhow::Result<(HashMap<(PrecursorId, bool), (Peak, Vec<f64>), fnv::FnvBuildHasher>, Vec<sage_cloudpath::Url>, Vec<f64>)> {
        let lfq = &self.parameters.quant.lfq_settings;
        let n_files = self.parameters.mzml_paths.len();
        let inputs = sage_core::ms1quant::linear::inputs(&self.database, features, lfq);
        let quantified =
            sage_core::ms1quant::quantify(&inputs.analytes, &inputs.identifications, ms1, n_files, alignments, lfq);
        let s = &quantified.summary;
        log::info!(
            "label-free quantification (each run's own peaks): {} ions, {} of {} identifications with a peak (intensity as {})",
            s.ions,
            s.ms2_peaks,
            s.identifications,
            if s.area { "area" } else { "apex" }
        );
        if let Some(m) = &s.mbr {
            log::info!(
                "- match-between-runs: {} transfers at {}% ion FDR ({} with a peak of {} looked for; {} decoys; LDA trained on {} identified ions; {:.0}% right by the mixture model)",
                m.accepted,
                lfq.mbr.ion_fdr * 100.0,
                m.found,
                m.tried,
                m.decoys,
                m.training,
                m.right_share * 100.0
            );
        }
        if let Some(r) = s.reference_run {
            log::info!("- normalized to {}", filenames.get(r).map_or("?", String::as_str));
        }
        let tables = self.write_lfq_tables(&quantified, &inputs, features, filenames)?;
        let areas = sage_core::ms1quant::linear::areas(&quantified, &inputs, alignments, n_files, lfq.combine_charge_states);
        let factors = sage_core::ms1quant::run_factors(&quantified, n_files);
        Ok((areas, tables, factors))
    }
}
