//! Label-free quantification of a linear search with each run's own peaks
//! and match-between-runs (`sage_core::ms1quant`, `peak_detection:
//! "features"`): the engine, its log lines and its tables (`lfq_tables`).
//! Its precursors feed the same outputs as XNova 2.5's tracing (`lfq.tsv`,
//! `lfq_long.tsv`, the report).

use super::Runner;
use sage_cloudpath::tims_ms1::TimsMs1Run;
use sage_cloudpath::FileFormat;
use sage_core::formula::{FormulaSource, ModFormulas};
use sage_core::lfq::{Peak, PrecursorId};
use sage_core::ml::retention_alignment::Alignment;
use sage_core::ms1quant::{Ms1Source, ScanVoltages, TimsMs1};
use sage_core::scoring::Feature;
use sage_core::spectrum::ProcessedSpectrum;
use std::collections::{BTreeMap, HashMap};

impl Runner {
    /// The MS2 scans' FAIMS voltages recorded as the files were read, for
    /// [`Runner::ms1_source`]
    pub(super) fn recorded_voltages(&self) -> std::sync::MutexGuard<'_, ScanVoltages> {
        self.scan_voltages.lock().unwrap_or_else(|e| e.into_inner())
    }

    /// Where label-free quantification reads each run's MS1 traces: its MS1
    /// spectra, or for a timsTOF run (`timstof_ms1: "raw"`, the default) its
    /// raw ion events, on the m/z scale its spectra were read on (its
    /// measured precursor error taken off, as from them); FAIMS runs at the
    /// voltage of each identification's MS2 scan (`voltages`,
    /// [`Runner::recorded_voltages`])
    pub(super) fn ms1_source<'a>(&self, ms1: &'a [ProcessedSpectrum], voltages: &'a ScanVoltages) -> Ms1Source<'a> {
        let n_files = self.parameters.mzml_paths.len();
        let mut source = Ms1Source::new(ms1, n_files).with_scan_voltages(voltages);
        if self.parameters.quant.lfq_settings.timstof_ms1 != TimsMs1::Raw {
            return source;
        }
        let errors: BTreeMap<usize, f32> = match self.mass_calibrations.lock() {
            Ok(m) => m.iter().filter_map(|(&file, c)| c.as_ref().map(|c| (file, c.precursor_ppm))).collect(),
            Err(_) => BTreeMap::new(),
        };
        for (file, url) in self.parameters.mzml_paths.iter().enumerate() {
            if FileFormat::from(url.as_ref()) != FileFormat::TDF {
                continue;
            }
            let Ok(path) = url.to_file_path() else { continue };
            let error = errors.get(&file).copied().unwrap_or(0.0) as f64;
            match TimsMs1Run::open(&path, &self.parameters.bruker_config, error) {
                Ok(run) => source = source.with_raw(file, Box::new(run)),
                Err(e) => log::warn!("{}: label-free quantification from its merged MS1 peaks ({e})", path.display()),
            }
        }
        source
    }

    /// Each run's sample and fraction, as the experiment design gives them:
    /// a sample's fractions are normalized together, and match-between-runs
    /// keeps to the same or adjacent fractions (the crosslinks: the
    /// crosslinked runs' samples)
    pub(super) fn run_groups(&self, crosslinks: bool) -> sage_core::ms1quant::RunGroups {
        use sage_core::ms1quant::proteins::{run_groups, RunType};
        let filenames: Vec<String> = self
            .parameters
            .mzml_paths
            .iter()
            .map(|url| sage_cloudpath::filename(url).unwrap_or_else(|| url.as_str()).to_string())
            .collect();
        let experiments = &self.parameters.quant.experiments;
        match crosslinks {
            true => run_groups(&filenames, experiments, |t| t == RunType::Sample),
            false => run_groups(&filenames, experiments, RunType::quantified),
        }
    }

    /// What the normalization did, and how match-between-runs kept to the
    /// fractions
    pub(super) fn normalization_lines(s: &sage_core::ms1quant::Summary, groups: &sage_core::ms1quant::RunGroups, filenames: &[String]) -> Vec<String> {
        let mut out = Vec::new();
        if let Some(r) = s.reference_run {
            out.push(format!("- normalized to {}", filenames.get(r).map_or("?", String::as_str)));
        }
        if let Some(d) = &s.delayed {
            out.push(match d.pairs {
                0 => format!(
                    "- fractionated samples ({} runs of {} sample(s)): no ion in two samples, so their fractions are left as they are",
                    d.runs, d.samples
                ),
                _ => {
                    let run = |r: Option<usize>| r.and_then(|r| filenames.get(r)).map_or("?", String::as_str);
                    format!(
                        "- fractionated samples: each of {} runs (fractions of {} samples) normalized so that the samples' summed intensities change least \
                         (delayed normalization, from {} ions in two samples or more); factors {:.2} ({}) to {:.2} ({})",
                        d.runs,
                        d.samples,
                        d.ions,
                        d.min_factor,
                        run(d.min_run),
                        d.max_factor,
                        run(d.max_run)
                    )
                }
            });
        }
        if s.mbr.is_some() && groups.has_fractions() {
            out.push("- match-between-runs between the same or adjacent fractions only (the runs' fraction numbers)".to_string());
        }
        out
    }

    /// Each modification's formula for isotope envelopes
    /// (`sage_core::formula`): the given ones, sage-gui's Unimod ones,
    /// XNova's common ones, else averagine
    pub(super) fn mod_formulas(&self) -> ModFormulas {
        let quant = &self.parameters.quant;
        ModFormulas::new(&self.database.modifications, &quant.formula, &quant.unimod_formulas)
    }

    /// A warning when FAIMS runs go through a quantification (`what`) that
    /// reads the MS1 scans of every compensation voltage together: an ion's
    /// trace there has gaps, the scans of the other voltages
    pub(super) fn warn_faims(ms1: &[ProcessedSpectrum], what: &str) {
        if ms1.iter().any(|s| s.level == 1 && s.faims_cv.is_some()) {
            log::warn!(
                "FAIMS runs: {what} reads the MS1 scans of all compensation voltages together, so an ion's trace has gaps (the other voltages' scans); \
                 label-free quantification with peak detection \"features\" traces each voltage apart"
            );
        }
    }

    /// The log line on FAIMS runs: the voltages traced apart, and how many
    /// identifications had a peak at theirs
    pub(super) fn faims_line(summary: &sage_core::ms1quant::Summary) -> Option<String> {
        let f = summary.faims.as_ref()?;
        let voltages: Vec<String> = f.voltages.iter().map(|v| v.to_string()).collect();
        Some(format!(
            "- FAIMS: MS1 scans traced per compensation voltage ({} V), around each PSM (the most intense peak kept); {} of {} identifications at their voltage with a peak; an ion's voltages summed in each run",
            voltages.join(", "),
            f.peaks,
            f.identifications
        ))
    }

    /// The log line on where the modifications' formulas came from
    pub(super) fn formulas_line(&self, formulas: &ModFormulas) -> Option<String> {
        // a modification of no mass (a placeholder) has nothing to say
        let mods: Vec<(String, FormulaSource)> = self
            .database
            .modifications
            .iter()
            .zip(formulas.sources())
            .filter(|(m, _)| m.mass.abs() > 1e-4)
            .map(|(m, (_, s))| (m.to_string(), s))
            .collect();
        if mods.is_empty() {
            return None;
        }
        let count = |s: FormulaSource| mods.iter().filter(|m| m.1 == s).count();
        let averagine: Vec<&str> = mods.iter().filter(|m| m.1 == FormulaSource::Averagine).map(|m| m.0.as_str()).collect();
        Some(format!(
            "- isotope envelopes of the {} modifications: {} by the formulas given, {} from Unimod, {} common{}",
            mods.len(),
            count(FormulaSource::Given),
            count(FormulaSource::Unimod),
            count(FormulaSource::Common),
            if averagine.is_empty() { String::new() } else { format!("; averagine for {}", averagine.join(", ")) }
        ))
    }

    pub(super) fn quantify_ms1_linear(
        &self,
        features: &[Feature],
        ms1: &[ProcessedSpectrum],
        alignments: &[Alignment],
        filenames: &[String],
    ) -> anyhow::Result<(HashMap<(PrecursorId, bool), (Peak, Vec<f64>), fnv::FnvBuildHasher>, Vec<sage_cloudpath::Url>, Vec<f64>)> {
        let lfq = &self.parameters.quant.lfq_settings;
        let n_files = self.parameters.mzml_paths.len();
        let formulas = self.mod_formulas();
        let voltages = self.recorded_voltages();
        let source = self.ms1_source(ms1, &voltages);
        let inputs =
            sage_core::ms1quant::linear::inputs(&self.database, features, lfq, &formulas, |run, scan, rt| source.faims_cv(run, scan, rt));
        let groups = self.run_groups(false);
        let quantified =
            sage_core::ms1quant::quantify(&inputs.analytes, &inputs.identifications, &source, n_files, alignments, lfq, &groups);
        let s = &quantified.summary;
        log::info!(
            "label-free quantification (each run's own peaks): {} ions, {} of {} identifications with a peak (intensity as {})",
            s.ions,
            s.ms2_peaks,
            s.identifications,
            if s.area { "area" } else { "apex" }
        );
        if let Some(line) = self.formulas_line(&formulas) {
            log::info!("{line}");
        }
        if let Some(line) = Self::faims_line(s) {
            log::info!("{line}");
        }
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
        for line in Self::normalization_lines(s, &groups, filenames) {
            log::info!("{line}");
        }
        let tables = self.write_lfq_tables(&quantified, &inputs, features, filenames)?;
        let areas = sage_core::ms1quant::linear::areas(&quantified, &inputs, alignments, n_files, lfq.combine_charge_states);
        let factors = sage_core::ms1quant::run_factors(&quantified, n_files);
        Ok((areas, tables, factors))
    }
}
