use anyhow::{ensure, Context};
use clap::ArgMatches;
use sage_cloudpath::tdf::BrukerProcessingConfig;
use sage_cloudpath::Url;
use sage_core::scoring::ScoreType;
use sage_core::{
    crosslink::CrosslinkSettings,
    database::{Builder, Parameters},
    lfq::LfqSettings,
    mass::Tolerance,
    tmt::Isobaric,
};
use serde::{Deserialize, Serialize};

#[derive(Serialize, Clone)]
/// Actual search parameters - may include overrides or default values not set by user
pub struct Search {
    pub version: String,
    pub database: Parameters,
    pub quant: QuantSettings,
    pub precursor_tol: Tolerance,
    pub fragment_tol: Tolerance,
    pub precursor_charge: (u8, u8),
    pub override_precursor_charge: bool,
    pub isotope_errors: (i8, i8),
    pub deisotope: bool,
    /// Take each file's precursor and fragment mass errors, measured on a
    /// first search, off its spectra ([`sage_core::mass_calibration`]):
    /// `true` every file, `false` none, unset (the default) Bruker timsTOF
    /// `.d` files only
    pub mass_calibration: Option<bool>,
    pub chimera: bool,
    pub wide_window: bool,
    pub min_peaks: usize,
    pub max_peaks: usize,
    pub max_fragment_charge: Option<u8>,
    pub min_matched_peaks: u16,
    pub report_psms: usize,
    pub predict_rt: bool,
    pub mzml_paths: Vec<Url>,
    pub output_paths: Vec<Url>,
    pub bruker_config: BrukerProcessingConfig,
    pub protein_grouping: bool,
    pub protein_grouping_peptide_fdr: f32,
    /// Present only for crosslinking (XL-MS) searches
    #[serde(skip_serializing_if = "Option::is_none")]
    pub crosslink: Option<CrosslinkSettings>,

    #[serde(skip_serializing)]
    pub output_directory: Url,

    #[serde(skip_serializing)]
    pub write_pin: bool,

    #[serde(skip_serializing)]
    pub write_report: bool,

    /// Write `results.annotator.csv` / `crosslinks.annotator.csv` for Annotator
    #[serde(skip_serializing)]
    pub write_annotator: bool,

    /// Write `explorer.html`, the results explorer (on unless
    /// `"write_explorer": false` or `--no-explorer`)
    #[serde(skip_serializing)]
    pub write_explorer: bool,

    #[serde(skip_serializing)]
    pub annotate_matches: bool,

    pub score_type: ScoreType,

    /// Diagnostic ions searched in every MS2 spectrum (`diagnostic_ions.tsv`)
    #[serde(skip_serializing_if = "Option::is_none")]
    pub diagnostic_ions: Option<Vec<sage_core::diagnostic::DiagnosticIon>>,

    /// Stop the search when sage.exe uses more memory than this (GB)
    #[serde(skip_serializing_if = "Option::is_none")]
    pub max_memory_gb: Option<f64>,

    /// Entrapment proteins (accessions containing a tag) for an estimate of
    /// the false discoveries at the reported FDR
    #[serde(skip_serializing_if = "Option::is_none")]
    pub entrapment: Option<sage_core::entrapment::EntrapmentConfig>,

    /// Localize variable modifications: site probabilities, FLR, sites.tsv
    #[serde(skip_serializing_if = "Option::is_none")]
    pub localization: Option<sage_core::localization::LocalizationSettings>,

    /// Spectral libraries of the results, for DIA-NN, Spectronaut and PEAKS
    #[serde(skip_serializing_if = "Option::is_none")]
    pub spectral_library: Option<sage_core::spectral_library::LibrarySettings>,

    /// Quality control: digestion summary, polymer check, diagnostic ions
    #[serde(skip_serializing_if = "Option::is_none")]
    pub qc: Option<crate::runner::QcReport>,
}

#[derive(Deserialize)]
/// Input search parameters deserialized from JSON file
pub struct Input {
    pub database: Builder,
    pub precursor_tol: Tolerance,
    pub fragment_tol: Tolerance,
    pub report_psms: Option<usize>,
    pub chimera: Option<bool>,
    pub wide_window: Option<bool>,
    pub min_peaks: Option<usize>,
    pub max_peaks: Option<usize>,
    pub max_fragment_charge: Option<u8>,
    pub min_matched_peaks: Option<u16>,
    pub precursor_charge: Option<(u8, u8)>,
    pub override_precursor_charge: Option<bool>,
    pub isotope_errors: Option<(i8, i8)>,
    pub deisotope: Option<bool>,
    /// Per-file mass recalibration from a first search: `true` every file,
    /// `false` none; unset: timsTOF `.d` files only
    pub mass_calibration: Option<bool>,
    pub quant: Option<QuantOptions>,
    pub predict_rt: Option<bool>,
    pub output_directory: Option<String>,
    pub mzml_paths: Option<Vec<String>>,
    pub bruker_config: Option<BrukerProcessingConfig>,
    pub protein_grouping: Option<bool>,
    pub protein_grouping_peptide_fdr: Option<f32>,
    /// Enables a chemical crosslinking search (non-cleavable linkers)
    pub crosslink: Option<CrosslinkSettings>,

    pub annotate_matches: Option<bool>,
    pub write_pin: Option<bool>,
    pub write_report: Option<bool>,
    pub write_annotator: Option<bool>,
    pub write_explorer: Option<bool>,
    pub score_type: Option<ScoreType>,
    /// `true` for the built-in diagnostic ions, or a list of ions
    pub diagnostic_ions: Option<sage_core::diagnostic::DiagnosticIonsConfig>,
    /// `nonlinear` (default) or `linear` retention-time alignment across runs
    pub retention_time_alignment: Option<sage_core::ml::retention_alignment::AlignmentMethod>,
    /// Stop the search when sage.exe uses more memory than this (GB)
    pub max_memory_gb: Option<f64>,
    /// Entrapment proteins: `{"tag": "ENTRAP_"}`
    pub entrapment: Option<sage_core::entrapment::EntrapmentConfig>,
    /// Modification site localization: `{}` (or `{"decoy_residues": "A"}`)
    pub localization: Option<sage_core::localization::LocalizationSettings>,
    /// Spectral libraries (`library.tsv`, `library.spectronaut.xls`, and for
    /// crosslink searches `xlibrary.*`): `{}` for the defaults
    pub spectral_library: Option<sage_core::spectral_library::LibrarySettings>,
}

#[derive(Serialize, Deserialize, Debug)]
pub struct LfqOptions {
    pub peak_scoring: Option<sage_core::lfq::PeakScoringStrategy>,
    pub integration: Option<sage_core::lfq::IntegrationStrategy>,
    pub spectral_angle: Option<f64>,
    pub ppm_tolerance: Option<f32>,
    pub mobility_pct_tolerance: Option<f32>,
    pub combine_charge_states: Option<bool>,
    pub peptide_q_value: Option<f32>,
    /// Write `lfq_long.tsv`, one row per precursor and run (default true)
    pub long_form: Option<bool>,
    /// `"features"` (default): each run's own peaks and match-between-runs;
    /// `"xnova25"`: XNova 2.5's tracing
    pub peak_detection: Option<sage_core::ms1quant::PeakDetection>,
    pub rt_tolerance: Option<f32>,
    pub mobility_tolerance: Option<f32>,
    pub min_scans: Option<usize>,
    pub min_isotopes: Option<usize>,
    pub intensity_mode: Option<sage_core::ms1quant::IntensityMode>,
    pub mbr: Option<sage_core::ms1quant::MbrSettings>,
    pub normalize: Option<bool>,
    pub proteins: Option<sage_core::ms1quant::ProteinQuantSettings>,
    /// Write `lfq_sites.tsv` (default true)
    pub site_reports: Option<bool>,
    pub min_site_probability: Option<f32>,
    pub fragpipe_tables: Option<bool>,
    pub msstats: Option<bool>,
    /// Modifications left out of peptide and protein intensities:
    /// IonQuant's `<residues><mass>;...` (`M15.9949;STY79.96633`)
    pub exclude_mods: Option<String>,
    /// Modifications' elemental formulas for isotope envelopes, IonQuant's
    /// `C(2)H(2)O;HO(3)P;2H(4)C(2)`; each modification takes the one closest
    /// to its mass (within 0.01 Da)
    pub formula: Option<String>,
    /// The search modifications' formulas as sage-gui writes them from Unimod
    /// (same notation; `formula` comes first)
    pub unimod_formulas: Option<String>,
    /// timsTOF runs: `"raw"` (default) traces each run's raw ion events,
    /// `"merged"` the merged MS1 peaks the search reads
    pub timstof_ms1: Option<sage_core::ms1quant::TimsMs1>,
    /// m/z tolerance (ppm) of raw timsTOF ion events (default 10)
    pub timstof_ppm_tolerance: Option<f32>,
    /// Labeling: quantify the channels without an identification of their
    /// own too (IonQuant's `--requantify`, default true)
    pub requantify: Option<bool>,
    /// Labeling: the Pearson correlation a weaker channel's MS1 trace needs
    /// with a run's most intense channel's to be quantified there (default 0;
    /// -1 turns the check off)
    pub min_channel_correlation: Option<f32>,
}

impl From<LfqOptions> for LfqSettings {
    fn from(value: LfqOptions) -> LfqSettings {
        let default = LfqSettings::default();
        let settings = LfqSettings {
            peak_scoring: value.peak_scoring.unwrap_or(default.peak_scoring),
            integration: value.integration.unwrap_or(default.integration),
            spectral_angle: value.spectral_angle.unwrap_or(default.spectral_angle).abs(),
            ppm_tolerance: value.ppm_tolerance.unwrap_or(default.ppm_tolerance).abs(),
            peptide_q_value: value.peptide_q_value.unwrap_or(default.peptide_q_value),
            mobility_pct_tolerance: value
                .mobility_pct_tolerance
                .unwrap_or(default.mobility_pct_tolerance),
            combine_charge_states: value
                .combine_charge_states
                .unwrap_or(default.combine_charge_states),
            // set from the top-level `retention_time_alignment`
            alignment: default.alignment,
            long_form: value.long_form.unwrap_or(default.long_form),
            peak_detection: value.peak_detection.unwrap_or(default.peak_detection),
            rt_tolerance: value.rt_tolerance.unwrap_or(default.rt_tolerance).abs(),
            mobility_tolerance: value.mobility_tolerance.unwrap_or(default.mobility_tolerance).abs(),
            min_scans: value.min_scans.unwrap_or(default.min_scans).max(1),
            min_isotopes: value.min_isotopes.unwrap_or(default.min_isotopes).clamp(1, 3),
            intensity_mode: value.intensity_mode.unwrap_or(default.intensity_mode),
            mbr: value.mbr.unwrap_or(default.mbr),
            normalize: value.normalize.unwrap_or(default.normalize),
            proteins: value.proteins.unwrap_or(default.proteins),
            site_reports: value.site_reports.unwrap_or(default.site_reports),
            min_site_probability: value.min_site_probability.unwrap_or(default.min_site_probability).clamp(0.0, 1.0),
            fragpipe_tables: value.fragpipe_tables.unwrap_or(default.fragpipe_tables),
            msstats: value.msstats.unwrap_or(default.msstats),
            timstof_ms1: value.timstof_ms1.unwrap_or(default.timstof_ms1),
            timstof_ppm_tolerance: value.timstof_ppm_tolerance.unwrap_or(default.timstof_ppm_tolerance).abs(),
            requantify: value.requantify.unwrap_or(default.requantify),
            min_channel_correlation: value
                .min_channel_correlation
                .unwrap_or(default.min_channel_correlation)
                .clamp(-1.0, 1.0),
        };
        if settings.ppm_tolerance > 20.0 {
            log::warn!("lfq_settings.ppm_tolerance is higher than expected");
        }
        if settings.mobility_pct_tolerance > 4.0 {
            log::warn!("lfq_settings.mobility_pct_tolerance is higher than expected");
        }
        if settings.mobility_pct_tolerance < 0.05 {
            log::warn!("lfq_settings.mobility_pct_tolerance is smaller than expected");
        }
        if settings.spectral_angle < 0.50 {
            log::warn!("lfq_settings.spectral_angle is lower than expected");
        }
        if settings.peptide_q_value > 0.01 {
            log::info!("lfq_settings.peptide_q_value is higher than expected, expect increased runtime and memory usage");
        }
        if settings.peptide_q_value < 0.01 {
            log::warn!("lfq_settings.peptide_q_value is lower than expected, not all identified peptides will have MS1 intensities extracted");
        }

        settings
    }
}

pub use crate::tmt_input::{TmtOptions, TmtSettings};

#[derive(Serialize, Deserialize, Default, Debug)]
pub struct QuantOptions {
    pub tmt: Option<Isobaric>,
    #[serde(rename = "tmt_settings")]
    pub tmt_options: Option<TmtOptions>,

    pub lfq: Option<bool>,
    #[serde(rename = "lfq_settings")]
    pub lfq_options: Option<LfqOptions>,
    /// The experiment design: each run's experiment and replicate
    pub experiments: Option<Vec<sage_core::ms1quant::proteins::RunDesign>>,
    /// The condition label ratios are taken over (each run's `labels` say
    /// which label carries it); unset, the light label's in the first run
    pub reference_condition: Option<String>,
}

#[derive(Serialize, Default, Clone)]
pub struct QuantSettings {
    pub tmt: Option<Isobaric>,
    pub tmt_settings: TmtSettings,
    pub lfq: bool,
    pub lfq_settings: LfqSettings,
    /// Modifications left out of peptide and protein intensities (`lfq_settings.exclude_mods`)
    #[serde(skip_serializing_if = "String::is_empty")]
    pub exclude_mods: String,
    /// Modifications' formulas for isotope envelopes (`lfq_settings.formula`)
    #[serde(skip_serializing_if = "String::is_empty")]
    pub formula: String,
    /// sage-gui's Unimod formulas of the search's modifications (`lfq_settings.unimod_formulas`)
    #[serde(skip_serializing_if = "String::is_empty")]
    pub unimod_formulas: String,
    /// Each run's experiment and replicate (runs not listed: their own experiment)
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub experiments: Vec<sage_core::ms1quant::proteins::RunDesign>,
    /// The condition label ratios are taken over (`quant.reference_condition`)
    #[serde(skip_serializing_if = "String::is_empty")]
    pub reference_condition: String,
}

impl From<QuantOptions> for QuantSettings {
    fn from(value: QuantOptions) -> Self {
        let exclude_mods = value.lfq_options.as_ref().and_then(|o| o.exclude_mods.clone()).unwrap_or_default();
        let formula = value.lfq_options.as_ref().and_then(|o| o.formula.clone()).unwrap_or_default();
        let unimod_formulas = value.lfq_options.as_ref().and_then(|o| o.unimod_formulas.clone()).unwrap_or_default();
        Self {
            tmt: value.tmt,
            tmt_settings: value.tmt_options.map(Into::into).unwrap_or_default(),

            lfq: value.lfq.unwrap_or(false),
            lfq_settings: value.lfq_options.map(Into::into).unwrap_or_default(),
            exclude_mods,
            formula,
            unimod_formulas,
            experiments: value.experiments.unwrap_or_default(),
            reference_condition: value.reference_condition.map(|r| r.trim().to_string()).unwrap_or_default(),
        }
    }
}

/// The runs the experiment design does not exclude (`"type": "exclude"`)
pub fn without_excluded(paths: Vec<Url>, design: &[sage_core::ms1quant::proteins::RunDesign]) -> anyhow::Result<Vec<Url>> {
    use sage_core::ms1quant::proteins::{run_type, RunType};
    let total = paths.len();
    let (kept, excluded): (Vec<Url>, Vec<Url>) = paths.into_iter().partition(|url| {
        let name = sage_cloudpath::filename(url).unwrap_or_else(|| url.as_str()).to_string();
        run_type(design, &name) != RunType::Exclude
    });
    if !excluded.is_empty() {
        let names: Vec<String> =
            excluded.iter().map(|u| sage_cloudpath::filename(u).unwrap_or_else(|| u.as_str()).to_string()).collect();
        log::info!(
            "experiment design: {} of {total} runs excluded, not searched ({})",
            excluded.len(),
            if names.len() > 5 { format!("{}, ...", names[..5].join(", ")) } else { names.join(", ") }
        );
    }
    anyhow::ensure!(!kept.is_empty(), "the experiment design excludes every run: nothing to search");
    Ok(kept)
}

impl Input {
    pub fn from_arguments(matches: ArgMatches) -> anyhow::Result<Self> {
        let path = matches
            .get_one::<String>("parameters")
            .expect("required parameters");
        let mut input = Input::load(path)
            .with_context(|| format!("Failed to read parameters from `{path}`"))?;

        // Handle JSON configuration overrides
        if let Some(output_directory) = matches.get_one::<String>("output_directory") {
            input.output_directory = Some(output_directory.into());
        }
        if let Some(fasta) = matches.get_one::<String>("fasta") {
            input.database.fasta = Some(fasta.into());
        }
        if let Some(mzml_paths) = matches.get_many::<String>("mzml_paths") {
            input.mzml_paths = Some(mzml_paths.into_iter().map(|p| p.into()).collect());
        }

        // Output switches: a flag turns an output on; without the flag the
        // configuration file decides. (`SetTrue` flags read as `false` when
        // absent, which used to override `"write_pin": true` in the file.)
        if matches.get_flag("write-pin") {
            input.write_pin = Some(true);
        }
        if matches.get_flag("write-report") {
            input.write_report = Some(true);
        }
        if matches.get_flag("write-annotator") {
            input.write_annotator = Some(true);
        }
        if matches.get_flag("no-explorer") {
            input.write_explorer = Some(false);
        }
        if matches.get_flag("annotate-matches") {
            input.annotate_matches = Some(true);
        }

        // avoid to later panic if these parameters are not set (but doesn't check if files exist)

        ensure!(
            input.database.fasta.is_some() || input.database.crosslink_databases.is_some(),
            "`database.fasta` (or `database.crosslink_databases`) must be set. For more information try '--help'"
        );
        if input.database.crosslink_databases.is_some() && input.database.fasta.is_some() {
            log::warn!("`database.crosslink_databases` is set: `database.fasta` is ignored");
        }
        ensure!(
            input
                .mzml_paths
                .as_ref()
                .map(|p| p.len())
                .unwrap_or_default()
                > 0,
            "`mzml_paths` must be set. For more information try '--help'"
        );

        Ok(input)
    }

    pub fn load<S: AsRef<str>>(path: S) -> anyhow::Result<Self> {
        sage_cloudpath::util::read_json(path).map_err(anyhow::Error::from)
    }

    fn check_mass_tolerances(tolerance: &Tolerance) {
        let (lo, hi) = match tolerance {
            Tolerance::Ppm(lo, hi) => (*lo, *hi),
            Tolerance::Pct(lo, hi) => {
                log::warn!(
                    "Pct tolerances are very rarely used for mass tolerances, did you mean ppm?"
                );
                (*lo, *hi)
            }
            Tolerance::Da(lo, hi) => (*lo, *hi),
        };
        if hi.abs() > lo.abs() {
            log::warn!(
                "Tolerances are applied to experimental masses, not theoretical: [{}, {}]",
                lo,
                hi
            );
        }
        if lo > 0.0 {
            log::warn!(
                "The `left` tolerance should probably be negative, for example: [{}, {}]",
                -lo,
                hi.abs()
            )
        }
        if hi < 0.0 {
            log::warn!(
                "The `right` tolerance should probably be positive, for example: [{}, {}]",
                -lo.abs(),
                hi
            )
        }
    }

    /// Checks and adjusts settings that only matter for crosslink searches
    fn prepare_crosslink(&mut self) -> anyhow::Result<()> {
        let Some(crosslink) = &self.crosslink else {
            return Ok(());
        };
        crosslink.validate().map_err(anyhow::Error::msg)?;

        // The prefilter keeps only peptides that identify *linearly*. A crosslink
        // partner often can't, so prefiltering would silently drop true links.
        ensure!(
            !self.database.prefilter.unwrap_or(false),
            "`database.prefilter` cannot be combined with `crosslink`: partner peptides of a \
             crosslink usually don't identify as linear peptides and would be discarded"
        );
        ensure!(
            !self.wide_window.unwrap_or(false),
            "`wide_window` is not supported for crosslink searches"
        );
        if self.chimera.unwrap_or(false) {
            log::warn!("`chimera` is ignored for crosslink searches");
        }
        // A residue carrying a static modification can't be linked: with TMT on K
        // as a static mod, no lysine could carry a crosslink. Labelling after
        // crosslinking leaves linked lysines unlabelled, which a *variable* label
        // on K models (Sage then only links the unlabelled form).
        // An end that takes any residue (SDA's carbene) is left out: it would
        // flag every static modification, carbamidomethyl C included, and
        // those residues are simply not linked
        let reactive = match crosslink.hetero_sites() {
            Some((site1, site2)) => [site1, site2]
                .into_iter()
                .filter(|s| !sage_core::crosslink::takes_any_residue(s))
                .collect::<String>(),
            None => crosslink.link_residues().to_string(),
        };
        let blocked = self
            .database
            .static_mods
            .iter()
            .flatten()
            .filter_map(|(target, _)| match target {
                sage_core::modification::ModificationSpecificity::Residue(aa)
                    if reactive.as_bytes().contains(aa) =>
                {
                    Some(*aa as char)
                }
                _ => None,
            })
            .collect::<String>();
        if !blocked.is_empty() && crosslink.is_disulfide() {
            log::warn!(
                "static modification on C: no cysteine can then carry a disulfide. Block the free \
                 cysteines (NEM, IAA) before digestion and search the block as a variable \
                 modification on C"
            );
        } else if !blocked.is_empty() {
            log::warn!(
                "static modification(s) on crosslink-reactive residue(s) `{}`: these residues can't \
                 carry a crosslink. For isobaric labels (TMT) applied after crosslinking, make the \
                 label on these residues a variable modification instead (keep it static on the \
                 peptide N-terminus, `^`)",
                blocked
            );
        }
        if crosslink.is_disulfide() && crosslink.disulfide_etd {
            log::info!(
                "disulfide search for ETD and EThcD spectra (disulfide_etd): pairs are found from the two \
                 peptides ETD releases when it breaks the S-S bond. For ETD or EThcD data only: HCD and CID \
                 spectra seldom show them, and most disulfides would be missed"
            );
        }
        if self.quant.as_ref().and_then(|q| q.lfq).unwrap_or(false) {
            log::info!(
                "crosslink LFQ: quantifying crosslinked peptide pairs in MS1 (crosslinks.lfq.tsv)"
            );
        }

        if crosslink.is_cleavable() {
            // Stub-peptide (doublet) peaks are often weak; keep more peaks than the
            // linear default of 150 unless the user chose a value
            if self.max_peaks.is_none() {
                log::info!("cleavable crosslink search: setting `max_peaks` to 300");
                self.max_peaks = Some(300);
            }
            if !self.deisotope.unwrap_or(true) {
                log::warn!(
                    "cleavable crosslink search works best with `deisotope: true`, which \
                     assigns charge states to the stub-peptide ions"
                );
            }
        }

        // Crosslinked partners can be small; the linear default (500 Da) would hide them.
        // A disulfide's can be smaller still: NISTmAb's CH2 bond is often to CK (249 Da)
        if self.database.peptide_min_mass.is_none() {
            let least = if crosslink.is_disulfide() { 200.0 } else { 350.0 };
            log::info!("crosslink search: setting `database.peptide_min_mass` to {least} Da");
            self.database.peptide_min_mass = Some(least);
        }

        // A crosslinked lysine is not cleaved by trypsin, so linked peptides contain
        // an *internal* K. With 0 missed cleavages there is no such peptide.
        let missed_cleavages = match &self.database.enzyme {
            None => 0, // Sage's default enzyme allows no missed cleavages
            Some(enzyme) => enzyme.missed_cleavages.unwrap_or(1),
        };
        if missed_cleavages == 0 {
            log::warn!(
                "crosslink search with `database.enzyme.missed_cleavages` = 0: crosslinked \
                 residues block cleavage, so no linkable peptides will be generated. \
                 Set `missed_cleavages` to at least 1 (typically 2)."
            );
        }
        Ok(())
    }

    pub fn build(mut self) -> anyhow::Result<Search> {
        self.prepare_crosslink()?;

        if let Some(enzyme) = &self.database.enzyme {
            enzyme.validate().map_err(anyhow::Error::msg)?;
            if enzyme.enzymes.is_some() && enzyme.cleave_at.is_some() {
                log::warn!("`database.enzyme.enzymes` is set: `cleave_at`, `restrict` and `c_terminal` are ignored");
            }
        }

        let mut database = self
            .database
            .make_parameters()
            .context("invalid modification configuration")?;
        ensure!(
            self.crosslink.is_none() || database.modifications.offset_mods.is_empty(),
            "mass offsets (`search_mode: mass_offset`) are for linear searches and cannot be combined with `crosslink`"
        );
        if let Some(settings) = database.site_library.clone() {
            let url = sage_cloudpath::to_url(&settings.path)?;
            let text = sage_cloudpath::util::read_text(&url)
                .with_context(|| format!("Failed to read the site library `{}`", settings.path))?;
            let library = database
                .load_site_library(&text)
                .map_err(anyhow::Error::msg)
                .with_context(|| format!("invalid site library `{}`", settings.path))?;
            log::info!(
                "site library {}: {} sites, {} of them for modifications with site_mode library",
                settings.path,
                library.rows,
                library.used
            );
            if library.used == 0 && database.modifications.has_library_mods() {
                log::warn!(
                    "no site of the site library names a modification with site_mode library (by its name or \
                     mass, on its residue): those modifications will not be searched"
                );
            }
        }

        Self::check_mass_tolerances(&self.fragment_tol);
        Self::check_mass_tolerances(&self.precursor_tol);
        if let Some(lfq) = self.quant.as_ref().and_then(|q| q.lfq_options.as_ref()) {
            for (key, text) in [("formula", &lfq.formula), ("unimod_formulas", &lfq.unimod_formulas)] {
                if let Some(text) = text {
                    sage_core::formula::parse_list(text).map_err(|e| anyhow::anyhow!("lfq_settings.{key}: {e}"))?;
                }
            }
        }

        if let Some(isotope_errors) = self.isotope_errors {
            if isotope_errors.0 > isotope_errors.1 {
                log::error!("Minimum isotope_error value greater than maximum! Typical usage: `isotope_errors: [-1, 3]`");
                std::process::exit(1);
            }
        }
        if let Some(charges) = self.precursor_charge {
            if charges.0 > charges.1 {
                log::error!(
                    "Precursor charges should be specified [low, high], user provided: [{}, {}]",
                    charges.0,
                    charges.1
                );
                std::process::exit(1);
            }
        }

        if !self.predict_rt.unwrap_or(true)
            && self.quant.as_ref().and_then(|q| q.lfq).unwrap_or(false)
        {
            log::warn!(
                "`predict_rt: false` and `lfq: true` are incompatible. Setting `predict_rt: true`"
            );
            self.predict_rt = Some(true);
        }

        let mzml_paths = self
            .mzml_paths
            .expect("'mzml_paths' must be provided!")
            .iter()
            .map(|s| sage_cloudpath::to_url(s))
            .collect::<Result<Vec<_>, _>>()?;
        // the experiment design's excluded runs are not searched
        let mzml_paths = match self.quant.as_ref().and_then(|q| q.experiments.as_ref()) {
            Some(design) => without_excluded(mzml_paths, design)?,
            None => mzml_paths,
        };

        // TMT signal-to-noise: an mzML's noise arrays divide its intensities as
        // they are read; a Thermo .raw file's noise comes with its centroids.
        // Other files have none.
        if let Some(q) = self.quant.as_ref().filter(|q| q.tmt.is_some()) {
            use sage_cloudpath::util::FileFormat;
            let sn = q.tmt_options.as_ref().and_then(|t| t.sn).unwrap_or(false);
            if sn {
                if let Some(other) = mzml_paths.iter().find(|url| {
                    !matches!(FileFormat::from(url.as_str()), FileFormat::ThermoRaw | FileFormat::MzML)
                }) {
                    log::warn!(
                        "TMT signal-to-noise (quant.tmt_settings.sn) needs noise data, which {other} does not have: \
                         its reporters are intensities"
                    );
                }
            }
            // a label type without built-in reporter masses needs them given
            let settings: TmtSettings = q.tmt_options.clone().unwrap_or_default().into();
            if let Some(isobaric) = &q.tmt {
                settings.reporters(isobaric)?;
            }
        }

        let output_directory = match self.output_directory {
            Some(path) => {
                match sage_cloudpath::try_parse_url(&path) {
                    Some(mut url) => {
                        // Valid URL, might still be a local directory that doesn't exist
                        if url.scheme() == "file" {
                            let path = url.to_file_path().expect("url scheme is file");
                            std::fs::create_dir_all(path)?;
                        }

                        if !url.path().ends_with("/") {
                            url.set_path(&format!("{}/", url.path()));
                        }
                        url
                    }
                    None => {
                        // Treat as a local path (covers Windows `C:\...` which
                        // otherwise parses as a URL with scheme `c`).
                        let path = std::path::Path::new(&path);
                        std::fs::create_dir_all(path)?;
                        Url::from_directory_path(path.canonicalize()?).expect("valid path")
                    }
                }
            }
            None => {
                let dir = std::env::current_dir()?;
                Url::from_directory_path(dir).expect("valid path")
            }
        };

        let score_type = self.score_type.unwrap_or(ScoreType::SageHyperScore);

        Ok(Search {
            version: clap::crate_version!().into(),
            database,
            quant: {
                let mut quant: QuantSettings = self.quant.map(Into::into).unwrap_or_default();
                quant.lfq_settings.alignment = self.retention_time_alignment.unwrap_or_default();
                quant
            },
            mzml_paths,
            output_directory,
            precursor_tol: self.precursor_tol,
            fragment_tol: self.fragment_tol,
            report_psms: self.report_psms.unwrap_or(1),
            max_peaks: self.max_peaks.unwrap_or(150),
            min_peaks: self.min_peaks.unwrap_or(15),
            min_matched_peaks: self.min_matched_peaks.unwrap_or(4),
            max_fragment_charge: self.max_fragment_charge,
            annotate_matches: self.annotate_matches.unwrap_or(false),
            precursor_charge: self.precursor_charge.unwrap_or((2, 4)),
            override_precursor_charge: self.override_precursor_charge.unwrap_or(false),
            isotope_errors: self.isotope_errors.unwrap_or((0, 0)),
            deisotope: self.deisotope.unwrap_or(true),
            mass_calibration: self.mass_calibration,
            chimera: self.chimera.unwrap_or(false),
            wide_window: self.wide_window.unwrap_or(false),
            predict_rt: self.predict_rt.unwrap_or(true),
            output_paths: Vec::new(),
            write_pin: self.write_pin.unwrap_or(false),
            bruker_config: self.bruker_config.unwrap_or_default(),
            write_report: self.write_report.unwrap_or(false),
            write_annotator: self.write_annotator.unwrap_or(false),
            write_explorer: self.write_explorer.unwrap_or(true),
            protein_grouping: self.protein_grouping.unwrap_or(true),
            protein_grouping_peptide_fdr: self.protein_grouping_peptide_fdr.unwrap_or(0.01),
            crosslink: self.crosslink,
            score_type,
            diagnostic_ions: self.diagnostic_ions.and_then(|d| d.resolve()),
            max_memory_gb: self.max_memory_gb.filter(|gb| *gb > 0.0),
            entrapment: self.entrapment.filter(|e| !e.tag.is_empty()),
            localization: self.localization,
            spectral_library: match self.spectral_library {
                Some(library) => {
                    library.validate().map_err(anyhow::Error::msg)?;
                    Some(library)
                }
                None => None,
            },
            qc: None,
        })
    }
}

#[cfg(test)]
mod test {

    use sage_core::{database::EnzymeBuilder, enzyme::EnzymeParameters};

    #[test]
    fn deserialize_enzyme_builder() -> Result<(), serde_json::Error> {
        let a: EnzymeBuilder = serde_json::from_value(serde_json::json!({
            "cleave_at": "KR",
        }))?;
        let b: EnzymeBuilder = serde_json::from_value(serde_json::json!({
            "cleave_at": "KR",
            "restrict": "P",
        }))?;
        let c: EnzymeBuilder = serde_json::from_value(serde_json::json!({
            "cleave_at": "KR",
            "restrict": "",
        }))?;

        let a: EnzymeParameters = a.into();
        let b: EnzymeParameters = b.into();
        let c: EnzymeParameters = c.into();

        assert_eq!(a.enzyme.map(|e| e.skip_suffix), Some([false; 26]));
        {
            let mut expected = [false; 26];
            expected[(b'P' - b'A') as usize] = true;
            assert_eq!(b.enzyme.map(|e| e.skip_suffix), Some(expected));
        }
        assert_eq!(c.enzyme.map(|e| e.skip_suffix), Some([false; 26]));

        Ok(())
    }

    #[test]
    fn deserialize_enzyme_list() -> Result<(), serde_json::Error> {
        let builder: EnzymeBuilder = serde_json::from_value(serde_json::json!({
            "missed_cleavages": 1,
            "min_len": 2,
            "enzymes": ["Trypsin", {"cleave_at": "D", "c_terminal": false}],
        }))?;
        assert!(builder.validate().is_ok());
        let params: EnzymeParameters = builder.into();
        let peptides = params
            .digest("MADEEKLPPGWEKR", std::sync::Arc::default())
            .into_iter()
            .map(|d| d.sequence)
            .collect::<Vec<_>>();
        assert!(peptides.contains(&"DEEK".to_string()));

        let unknown: EnzymeBuilder =
            serde_json::from_value(serde_json::json!({ "enzymes": ["pepsin"] }))?;
        assert!(unknown.validate().unwrap_err().contains("unknown enzyme"));
        let empty: EnzymeBuilder = serde_json::from_value(serde_json::json!({ "enzymes": [] }))?;
        assert!(empty.validate().is_err());
        Ok(())
    }
}
