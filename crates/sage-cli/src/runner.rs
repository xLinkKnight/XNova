use super::input::Search;
use super::output::SageResults;
use super::telemetry;
use anyhow::Context;
use csv::ByteRecord;
use log::info;
use rayon::prelude::*;
use sage_cloudpath::{FileFormat, Url};
use sage_core::database::{IndexedDatabase, Parameters};
use sage_core::fasta::Fasta;
use sage_core::ion_series::Kind;
use sage_core::lfq::{Peak, PrecursorId};
use sage_core::mass::Tolerance;
use sage_core::peptide::Peptide;
use sage_core::scoring::Fragments;
use sage_core::scoring::{Feature, Scorer};
use sage_core::spectrum::{ProcessedSpectrum, RawSpectrum, SpectrumProcessor};
use sage_core::tmt::TmtQuant;
use std::collections::{HashMap, HashSet};
use std::sync::atomic::AtomicUsize;
use std::time::Instant;
// HTML report specific imports
use maud::{html, PreEscaped};
use report_builder::{
    plots::{plot_boxplot, plot_pp, plot_scatter, plot_score_histogram},
    Report, ReportSection,
};

mod annotator_export;
mod crosslink_export;
mod crosslink_files;
mod crosslink_mzid;
mod crosslink_report;
mod crosslink_runner;
mod design_table;
mod entrapment;
mod crosslink_lfq_tables;
mod lfq_features;
mod lfq_long;
mod lfq_sites;
mod lfq_tables;
mod mass_calibration;
mod qc;
mod library;
mod sites;
pub use qc::QcReport;
mod label_tables;
mod silac_tables;
mod tmt_quant;
mod summary_tables;
mod xlink_proteins;

/// Time spent on the parts of a search, for the summary at its end
#[derive(Default)]
struct Timing {
    read: std::time::Duration,
    linear: std::time::Duration,
    crosslink: std::time::Duration,
}

pub struct Runner {
    pub database: IndexedDatabase,
    pub parameters: Search,
    start: Instant,
    timing: std::sync::Mutex<Timing>,
    /// Total MS2 spectra searched (summed over all chunks), reported in telemetry
    spectra_searched: AtomicUsize,
    /// Spectrum files the linear and the crosslink search have done, over
    /// every batch (`- x.raw: searched for ... (2 of 3 files done)`)
    pub(crate) linear_files_done: AtomicUsize,
    pub(crate) crosslink_files_done: AtomicUsize,
    /// Quality control gathered while the spectra are read
    qc: std::sync::Mutex<qc::QcCollector>,
    /// The linear spectral library's scales, for the crosslink library
    library: Option<library::LibraryContext>,
    /// Crosslink searches with `linear_proteins`: the proteins the linear
    /// search found, which make the crosslink search's database
    linear_proteins: Option<std::collections::HashSet<std::sync::Arc<str>>>,
    /// Crosslink searches with `skip_linear_spectra`: the spectra the linear
    /// search explained (file id -> spectrum ids), left out of the crosslink search
    linear_spectra: Option<crosslink_runner::Explained>,
    /// Label-free quantification with each run's own peaks: each run's
    /// normalization factor from the linear peptides, for the crosslinks
    linear_lfq_factors: Option<Vec<f64>>,
    /// Crosslink searches with `precursors` `file`: the precursors other
    /// programs list for each MS2 scan, searched after the instrument's
    precursor_lists: Option<sage_core::precursor_list::PrecursorLists>,
    /// The spectrum files' positions for the Annotator exports, read once
    annotator_files: std::sync::Mutex<HashMap<usize, Option<std::sync::Arc<annotator_export::SpectrumFile>>>>,
    /// `mass_calibration`: each file's mass errors, measured when it is first
    /// read (`None`: too few matches to measure them)
    mass_calibrations: std::sync::Mutex<std::collections::BTreeMap<usize, Option<sage_core::mass_calibration::MassCalibration>>>,
    /// Isobaric reporter ions of every MS2 scan, read from its MS2, MS3 or
    /// ZOOM-HR scan's centroids as the files are read, keyed by (file id,
    /// MS2 scan id)
    reporters: std::sync::Mutex<HashMap<(usize, String), TmtQuant>>,
    /// The linear search's protein-level channel medians and MADs per plex,
    /// for normalizing the crosslinks' isobaric ratios
    tmt_linear: Option<sage_core::tmt_integrator::ChannelScale>,
    /// Each MS2 scan's own FAIMS compensation voltage, recorded as the files
    /// are read when MS1 scans are quantified: an identification is traced at
    /// its MS2 scan's voltage ([`sage_core::ms1quant::ScanVoltages`])
    scan_voltages: std::sync::Mutex<sage_core::ms1quant::ScanVoltages>,
}

#[derive(Default)]
struct RawSpectrumAccumulator {
    pub ms1: Vec<RawSpectrum>,
    pub msn: Vec<RawSpectrum>,
}

/// `precursors` `ms1`: each MS2 spectrum's precursors found in its MS1
/// scans, after the instrument's: the MS1 scan its precursor names (else the
/// last one before it in its file) merged with the next MS1 scan of its file
/// at that scan's FAIMS compensation voltage. A FAIMS method cycles its MS1
/// scans through the voltages, each passing other ions, so the next MS1 scan
/// of the file is another voltage's; without FAIMS it is simply the next one.
/// The spectra of the files in `skip` (Bruker `.d`) are left as they are.
/// Returns (spectra given any, precursors added).
fn add_ms1_precursors(
    finder: &sage_core::precursor_finder::PrecursorFinder,
    ms1: &[RawSpectrum],
    msn: &mut [RawSpectrum],
    skip: &HashSet<usize>,
) -> (usize, usize) {
    use sage_core::ms1quant::trace::voltage_key;
    let by_id: HashMap<(usize, &str), usize> = ms1.iter().enumerate().map(|(i, s)| ((s.file_id, s.id.as_str()), i)).collect();
    // each file's MS1 scans in time order, all of them and those of each
    // voltage (one series, `None`, without FAIMS)
    let mut by_time: HashMap<usize, Vec<(f32, usize)>> = HashMap::new();
    let mut by_voltage: HashMap<(usize, Option<i32>), Vec<(f32, usize)>> = HashMap::new();
    for (i, s) in ms1.iter().enumerate() {
        by_time.entry(s.file_id).or_default().push((s.scan_start_time, i));
        by_voltage.entry((s.file_id, voltage_key(s.faims_cv))).or_default().push((s.scan_start_time, i));
    }
    for scans in by_time.values_mut().chain(by_voltage.values_mut()) {
        scans.sort_by(|a, b| a.0.total_cmp(&b.0));
    }
    // the finder needs centroids in m/z order, as Thermo and mzML give them
    let sorted: Vec<bool> = ms1.par_iter().map(|s| s.mz.windows(2).all(|w| w[0] <= w[1])).collect();
    msn.par_iter_mut()
        .filter(|s| s.ms_level == 2 && !skip.contains(&s.file_id))
        .map(|s| {
            let Some(precursor) = s.precursors.first() else {
                return (0, 0);
            };
            let named = precursor.spectrum_ref.as_deref().and_then(|id| by_id.get(&(s.file_id, id))).copied();
            let parent = named.or_else(|| {
                let scans = by_time.get(&s.file_id)?;
                let k = scans.partition_point(|x| x.0 <= s.scan_start_time);
                k.checked_sub(1).map(|k| scans[k].1)
            });
            // the next MS1 scan at the parent's voltage (without a parent, the
            // MS2 scan's own)
            let cv = parent.map_or(s.faims_cv, |i| ms1[i].faims_cv);
            let next = by_voltage
                .get(&(s.file_id, voltage_key(cv)))
                .and_then(|scans| scans.get(scans.partition_point(|x| x.0 <= s.scan_start_time)))
                .map(|x| x.1);
            let scans: Vec<&RawSpectrum> = [parent, next]
                .into_iter()
                .flatten()
                .filter(|&i| sorted[i])
                .map(|i| &ms1[i])
                .collect();
            if scans.is_empty() {
                return (0, 0);
            }
            let added = finder.added(&scans, precursor);
            let n = added.len();
            s.precursors.extend(added);
            ((n > 0) as usize, n)
        })
        .reduce(|| (0, 0), |a, b| (a.0 + b.0, a.1 + b.1))
}

/// Bruker `.d` files (`files`, by file id): the charges of `charges` that the
/// ion mobility of each precursor without a recorded charge allows, from its
/// run's bands ([`sage_core::precursor_finder::MobilityBands`], fitted on the
/// precursors with one), in `allowed_charges`. Returns (precursors without a
/// charge, those given fewer charges).
fn set_mobility_charges(msn: &mut [RawSpectrum], files: &HashSet<usize>, charges: (u8, u8)) -> (usize, usize) {
    use sage_core::precursor_finder::MobilityBands;
    let mut points: HashMap<usize, Vec<(f32, f32, u8)>> = HashMap::new();
    for s in msn.iter().filter(|s| s.ms_level == 2 && files.contains(&s.file_id)) {
        if let Some(p) = s.precursors.first() {
            if let (Some(z), Some(im)) = (p.charge, p.inverse_ion_mobility) {
                points.entry(s.file_id).or_default().push((p.mz, im, z));
            }
        }
    }
    let bands: HashMap<usize, MobilityBands> = points.into_iter().map(|(f, v)| (f, MobilityBands::fit(v))).collect();
    let all = (charges.0..=charges.1).filter(|&z| z < 32).fold(0u32, |m, z| m | 1 << z);
    let (mut without, mut fewer) = (0, 0);
    for s in msn.iter_mut().filter(|s| s.ms_level == 2 && files.contains(&s.file_id)) {
        let Some(bands) = bands.get(&s.file_id) else { continue };
        let Some(p) = s.precursors.first_mut() else { continue };
        let (None, Some(im)) = (p.charge, p.inverse_ion_mobility) else { continue };
        without += 1;
        let mask = bands.mask(p.mz, im, charges.0..=charges.1);
        fewer += (mask != all) as usize;
        p.allowed_charges = Some(mask);
    }
    (without, fewer)
}

/// Precursor lists in `dir` and its subfolders, `depth` levels down: `.tsv`,
/// `.csv` and `.ms2` files, but not Bullseye's `*.no-pid.ms2` (the spectra it
/// found no precursor for)
fn find_precursor_lists(dir: &std::path::Path, depth: usize, out: &mut Vec<std::path::PathBuf>) {
    let Ok(entries) = std::fs::read_dir(dir) else {
        return;
    };
    for entry in entries.flatten() {
        let path = entry.path();
        if path.is_dir() {
            if depth > 0 {
                find_precursor_lists(&path, depth - 1, out);
            }
            continue;
        }
        let name = path.file_name().map(|n| n.to_string_lossy().to_ascii_lowercase()).unwrap_or_default();
        if [".tsv", ".csv", ".ms2"].iter().any(|x| name.ends_with(x)) && !name.ends_with(".no-pid.ms2") {
            out.push(path);
        }
    }
}

/// `precursors` `file`: read the lists of `paths` (files, or folders whose
/// lists are found with [`find_precursor_lists`]) and match each to its
/// spectrum file of `files`. A file named in `paths` must be a list; files
/// found in a folder that are not, or that match no spectrum file, are left
/// out with a word in the log.
fn read_precursor_lists(paths: &[String], files: &[Url]) -> anyhow::Result<sage_core::precursor_list::PrecursorLists> {
    use sage_core::precursor_list::{file_of, parse, stem, PrecursorLists};
    let names: Vec<String> = files
        .iter()
        .map(|url| sage_cloudpath::filename(url).unwrap_or_else(|| url.as_str()).to_string())
        .collect();
    let stems: Vec<String> = names.iter().map(|n| stem(n).to_string()).collect();
    let mut lists: Vec<(std::path::PathBuf, bool)> = Vec::new();
    for p in paths {
        let path = std::path::PathBuf::from(p);
        if path.is_dir() {
            let mut found = Vec::new();
            find_precursor_lists(&path, 3, &mut found);
            if found.is_empty() {
                anyhow::bail!("precursor lists: no .tsv, .csv or .ms2 file in {}", path.display());
            }
            found.sort();
            lists.extend(found.into_iter().map(|f| (f, false)));
        } else if path.is_file() {
            lists.push((path, true));
        } else {
            anyhow::bail!("precursor lists: {} is neither a file nor a folder", path.display());
        }
    }
    let mut out = PrecursorLists::default();
    for (path, named_in_settings) in &lists {
        let shown = path.display();
        let text = std::fs::read_to_string(path).with_context(|| format!("reading the precursor list {shown}"))?;
        let (kind, listed) = match parse(&text) {
            Ok(x) => x,
            Err(e) if *named_in_settings => anyhow::bail!("precursor list {shown}: {e}"),
            Err(e) => {
                info!("- {shown}: not a precursor list ({e}), left out");
                continue;
            }
        };
        let names_files = listed.iter().any(|p| p.file.is_some());
        let file = if names_files { None } else { file_of(path, &stems) };
        if !names_files && file.is_none() {
            log::warn!(
                "precursor list {shown} left out: neither its name nor its folder's is that of a spectrum file \
                 of this search (name it <spectrum file without extension>.<anything>, or put it in a folder \
                 named so)"
            );
            continue;
        }
        let (kept, elsewhere) = out.add(listed, file, &stems);
        info!(
            "- precursor list {shown} ({}): {} precursors{}{}",
            kind.name(),
            crate::progress::thousands(kept),
            file.map(|i| format!(" for {}", names[i])).unwrap_or_default(),
            if elsewhere > 0 {
                format!(", {} for files not in this search", crate::progress::thousands(elsewhere))
            } else {
                String::new()
            }
        );
    }
    if out.is_empty() {
        anyhow::bail!("precursor lists: none of them gives a precursor for a spectrum file of this search");
    }
    let without: Vec<&str> = (0..names.len()).filter(|&i| !out.covers(i)).map(|i| names[i].as_str()).collect();
    if !without.is_empty() {
        log::warn!(
            "precursor lists: none for {}; those are searched at the instrument's precursors only",
            without.join(", ")
        );
    }
    Ok(out)
}

impl RawSpectrumAccumulator {
    pub fn fold_op(mut self, rhs: RawSpectrum) -> Self {
        if rhs.ms_level == 1 {
            self.ms1.push(rhs);
        } else {
            self.msn.push(rhs);
        }
        self
    }

    pub fn reduce(mut self, other: Self) -> Self {
        self.ms1.extend(other.ms1);
        self.msn.extend(other.msn);
        self
    }
}

impl FromParallelIterator<RawSpectrum> for RawSpectrumAccumulator {
    fn from_par_iter<I>(par_iter: I) -> Self
    where
        I: IntoParallelIterator<Item = RawSpectrum>,
    {
        par_iter
            .into_par_iter()
            .fold(
                RawSpectrumAccumulator::default,
                RawSpectrumAccumulator::fold_op,
            )
            .reduce(
                RawSpectrumAccumulator::default,
                RawSpectrumAccumulator::reduce,
            )
    }
}

impl FromIterator<RawSpectrum> for RawSpectrumAccumulator {
    fn from_iter<I>(iter: I) -> Self
    where
        I: IntoIterator<Item = RawSpectrum>,
    {
        iter.into_iter().fold(
            RawSpectrumAccumulator::default(),
            RawSpectrumAccumulator::fold_op,
        )
    }
}

/// One FASTA file of the search
/// Size on disk of a local spectrum file, or of a folder (Bruker .d), in bytes
fn local_size(url: &Url) -> Option<u64> {
    fn size(path: &std::path::Path) -> u64 {
        match std::fs::metadata(path) {
            Ok(m) if m.is_dir() => std::fs::read_dir(path)
                .map(|d| d.filter_map(Result::ok).map(|e| size(&e.path())).sum())
                .unwrap_or(0),
            Ok(m) => m.len(),
            Err(_) => 0,
        }
    }
    let path = url.to_file_path().ok()?;
    Some(size(&path))
}

fn read_fasta_file(path: &str, decoy_tag: &str, generate_decoys: bool) -> anyhow::Result<Fasta> {
    let url = sage_cloudpath::to_url(path)?;
    sage_cloudpath::util::read_fasta(&url, decoy_tag, generate_decoys)
        .with_context(|| format!("Failed to build database from `{path}`"))
}

/// The proteins searched: `database.fasta`, or the two crosslink databases
/// as one (remembering which database each protein is in)
pub fn read_protein_databases(db: &mut Parameters) -> anyhow::Result<Fasta> {
    let (tag, generate) = (db.decoy_tag.clone(), db.generate_decoys);
    match db.crosslink_databases.clone() {
        Some(two) => {
            let first = read_fasta_file(&two.database_1, &tag, generate)?;
            let second = read_fasta_file(&two.database_2, &tag, generate)?;
            info!(
                "two crosslink databases: {} proteins in database 1, {} in database 2; \
                 crosslinks only between them",
                first.targets.len(),
                second.targets.len()
            );
            Ok(db.merge_databases(first, second))
        }
        None => read_fasta_file(&db.fasta, &tag, generate),
    }
}

impl Runner {
    pub fn new(parameters: Search, parallel: usize) -> anyhow::Result<Self> {
        let mut parameters = parameters.clone();
        let start = Instant::now();
        // the experiment design's linear controls need the linear search
        let linear_runs = Self::linear_runs_of(&parameters).iter().filter(|&&x| x).count();
        if let Some(xl) = parameters.crosslink.as_mut() {
            if linear_runs > 0 {
                info!(
                    "experiment design: {linear_runs} linear control run(s), searched for linear peptides only (no crosslink search)"
                );
                if !xl.linear_search {
                    info!("- the linear peptide search is switched on for them (crosslink.linear_search)");
                    xl.linear_search = true;
                }
            }
        }
        // read first: a list that cannot be read stops the search before the FASTA is digested
        let precursor_lists = match &parameters.crosslink {
            Some(xl) if xl.precursors == sage_core::crosslink::PrecursorSource::File => {
                Some(read_precursor_lists(&xl.precursor_lists, &parameters.mzml_paths)?)
            }
            _ => None,
        };
        let fasta = read_protein_databases(&mut parameters.database)?;
        let fasta_name = std::path::Path::new(&parameters.database.fasta)
            .file_name()
            .map(|n| n.to_string_lossy().into_owned())
            .unwrap_or_else(|| parameters.database.fasta.clone());
        info!(
            "database: {} protein sequences in {}, {}",
            crate::progress::thousands(fasta.targets.len()),
            fasta_name,
            if parameters.database.generate_decoys {
                format!("reversed decoys made with the tag {}", parameters.database.decoy_tag)
            } else {
                format!("decoys from the FASTA (tag {})", parameters.database.decoy_tag)
            }
        );
        let _step = crate::progress::step("digesting the proteins and building the fragment index", 0, "");

        let database = match parameters.database.prefilter {
            false => parameters.database.clone().build(fasta),
            true => {
                parameters
                    .database
                    .auto_calculate_prefilter_chunk_size(&fasta);
                if parameters.database.prefilter_chunk_size >= fasta.targets.len() {
                    parameters.database.clone().build(fasta)
                } else {
                    info!(
                        "using {} db chunks of size {}",
                        (fasta.targets.len() + parameters.database.prefilter_chunk_size - 1)
                            / parameters.database.prefilter_chunk_size,
                        parameters.database.prefilter_chunk_size,
                    );
                    let mini_runner = Self {
                        database: IndexedDatabase::default(),
                        parameters: parameters.clone(),
                        start,
                        timing: Default::default(),
                        spectra_searched: AtomicUsize::new(0),
                        linear_files_done: AtomicUsize::new(0),
                        crosslink_files_done: AtomicUsize::new(0),
                        qc: Default::default(),
                        library: None,
                        linear_proteins: None,
                        linear_spectra: None,
                        linear_lfq_factors: None,
                        precursor_lists: None,
                        annotator_files: Default::default(),
                        mass_calibrations: Default::default(),
                        reporters: Default::default(),
                        tmt_linear: None,
                        scan_voltages: Default::default(),
                    };
                    let peptides = mini_runner.prefilter_peptides(parallel, fasta);
                    parameters.database.clone().build_from_peptides(peptides)
                }
            }
        };

        info!(
            "generated {} fragments, {} peptides in {:#?}",
            database.fragments.len(),
            database.peptides.len(),
            (start.elapsed())
        );
        Ok(Self {
            database,
            parameters,
            start,
            timing: Default::default(),
            spectra_searched: AtomicUsize::new(0),
            linear_files_done: AtomicUsize::new(0),
            crosslink_files_done: AtomicUsize::new(0),
            qc: Default::default(),
            library: None,
            linear_proteins: None,
            linear_spectra: None,
            linear_lfq_factors: None,
            precursor_lists,
            annotator_files: Default::default(),
            mass_calibrations: Default::default(),
            reporters: Default::default(),
            tmt_linear: None,
            scan_voltages: Default::default(),
        })
    }

    /// The prefilter's scorer for one database chunk
    fn prefilter_scorer<'db>(&self, db: &'db IndexedDatabase) -> Scorer<'db> {
        Scorer {
            db,
            precursor_tol: self.parameters.precursor_tol,
            fragment_tol: self.parameters.fragment_tol,
            min_matched_peaks: self.parameters.min_matched_peaks,
            min_isotope_err: self.parameters.isotope_errors.0,
            max_isotope_err: self.parameters.isotope_errors.1,
            min_precursor_charge: self.parameters.precursor_charge.0,
            max_precursor_charge: self.parameters.precursor_charge.1,
            override_precursor_charge: self.parameters.override_precursor_charge,
            max_fragment_charge: self.parameters.max_fragment_charge,
            chimera: self.parameters.chimera,
            report_psms: self.parameters.report_psms + 1,
            wide_window: self.parameters.wide_window,
            annotate_matches: self.parameters.annotate_matches,
            score_type: self.parameters.score_type,
        }
    }

    pub fn prefilter_peptides(self, parallel: usize, fasta: Fasta) -> Vec<Peptide> {
        let spectra: Option<Vec<ProcessedSpectrum>> =
            match parallel >= self.parameters.mzml_paths.len() {
                true => Some(
                    self.read_processed_spectra(&self.parameters.mzml_paths, 0, 0)
                        .1,
                ),
                false => None,
            };
        if spectra.is_none() {
            return self.streamed_prefilter_peptides(parallel, fasta);
        }

        let db_params = self.parameters.database.clone();
        // TODO: Don't generate decoys for fast searching
        // * if `generate_decoys` is used, we should re-generate at the end
        //  to ensure that picked-peptide conditions are used, otherwise,
        //  if the user supplied decoys in the fasta file, then we should retain them
        //
        // db_params.generate_decoys = false;

        let mut all_peptides: Vec<Peptide> = fasta
            .iter_chunks(self.parameters.database.prefilter_chunk_size)
            .enumerate()
            .flat_map(|(chunk_id, fasta_chunk)| {
                let start = Instant::now();
                info!("pre-filtering fasta chunk {}", chunk_id,);
                let mut db = db_params.clone().build(fasta_chunk);

                info!(
                    "generated {} fragments, {} peptides in {}ms",
                    db.fragments.len(),
                    db.peptides.len(),
                    (Instant::now() - start).as_millis()
                );

                let scorer = Scorer {
                    db: &db,
                    precursor_tol: self.parameters.precursor_tol,
                    fragment_tol: self.parameters.fragment_tol,
                    min_matched_peaks: self.parameters.min_matched_peaks,
                    min_isotope_err: self.parameters.isotope_errors.0,
                    max_isotope_err: self.parameters.isotope_errors.1,
                    min_precursor_charge: self.parameters.precursor_charge.0,
                    max_precursor_charge: self.parameters.precursor_charge.1,
                    override_precursor_charge: self.parameters.override_precursor_charge,
                    max_fragment_charge: self.parameters.max_fragment_charge,
                    chimera: self.parameters.chimera,
                    report_psms: self.parameters.report_psms + 1, // Q: Why is 1 being added here? (JSPP: Feb 2024)
                    wide_window: self.parameters.wide_window,
                    annotate_matches: self.parameters.annotate_matches,
                    score_type: self.parameters.score_type,
                };

                // Allocate an array of booleans indicating whether a peptide was identified in a
                // preliminary pass of the data
                let keep = (0..db.peptides.len())
                    .map(|_| std::sync::atomic::AtomicBool::new(false))
                    .collect::<Vec<_>>();

                match &spectra {
                    Some(spectra) => self.peptide_filter_processed_spectra(&scorer, spectra, &keep),
                    None => self
                        .parameters
                        .mzml_paths
                        .chunks(parallel)
                        .enumerate()
                        .for_each(|(chunk_idx, chunk)| {
                            let spectra_chunk =
                                self.read_processed_spectra(chunk, chunk_idx, parallel).1;
                            self.peptide_filter_processed_spectra(&scorer, &spectra_chunk, &keep)
                        }),
                };

                // Retain only peptides where `keep[ix] = true`
                let peptides = db
                    .peptides
                    .drain(..)
                    .enumerate()
                    .filter_map(|(ix, peptide)| {
                        let val = keep[ix].load(std::sync::atomic::Ordering::Relaxed);
                        if val {
                            Some(peptide)
                        } else {
                            None
                        }
                    })
                    .collect::<Vec<_>>();

                info!(
                    "found {} pre-filtered peptides for fasta chunk {}",
                    peptides.len(),
                    chunk_id,
                );
                peptides
            })
            .collect();

        Parameters::reorder_peptides(&mut all_peptides);
        all_peptides
    }

    /// The prefilter when the spectra do not fit in memory at once (more
    /// files than `--batch-size`): each batch of files is read once and
    /// searched against every database chunk in turn (each chunk is rebuilt
    /// per batch, and once more to collect its peptides), instead of reading
    /// every file again for every chunk. Building a chunk is deterministic, so
    /// its peptides keep their indices across rebuilds. (Streamed prefilter,
    /// after Sage Plus, MIT.)
    fn streamed_prefilter_peptides(self, parallel: usize, fasta: Fasta) -> Vec<Peptide> {
        use std::sync::atomic::{AtomicBool, Ordering};
        let db_params = self.parameters.database.clone();
        let chunks: Vec<Fasta> = fasta.iter_chunks(self.parameters.database.prefilter_chunk_size).collect();
        let mut keep: Vec<Vec<AtomicBool>> = (0..chunks.len()).map(|_| Vec::new()).collect();
        let batches = self.parameters.mzml_paths.len().div_ceil(parallel.max(1));
        info!(
            "streaming the prefilter: {} file batches, each searched against {} database chunks",
            batches,
            chunks.len()
        );
        for (batch, files) in self.parameters.mzml_paths.chunks(parallel.max(1)).enumerate() {
            let spectra = self.read_processed_spectra(files, batch, parallel).1;
            for (chunk_id, chunk) in chunks.iter().enumerate() {
                let start = Instant::now();
                let db = db_params.clone().build(chunk.clone());
                if keep[chunk_id].is_empty() {
                    keep[chunk_id] = (0..db.peptides.len()).map(|_| AtomicBool::new(false)).collect();
                }
                debug_assert_eq!(keep[chunk_id].len(), db.peptides.len());
                log::trace!(
                    "file batch {batch}, fasta chunk {chunk_id}: {} peptides in {}ms",
                    db.peptides.len(),
                    start.elapsed().as_millis()
                );
                let scorer = self.prefilter_scorer(&db);
                self.peptide_filter_processed_spectra(&scorer, &spectra, &keep[chunk_id]);
            }
        }
        let mut all_peptides: Vec<Peptide> = chunks
            .into_iter()
            .enumerate()
            .flat_map(|(chunk_id, chunk)| {
                let mut db = db_params.clone().build(chunk);
                let flags = &keep[chunk_id];
                let peptides: Vec<Peptide> = db
                    .peptides
                    .drain(..)
                    .enumerate()
                    .filter(|(ix, _)| flags.get(*ix).is_some_and(|f| f.load(Ordering::Relaxed)))
                    .map(|(_, p)| p)
                    .collect();
                info!("found {} pre-filtered peptides for fasta chunk {}", peptides.len(), chunk_id);
                peptides
            })
            .collect();
        Parameters::reorder_peptides(&mut all_peptides);
        all_peptides
    }

    fn peptide_filter_processed_spectra(
        &self,
        scorer: &Scorer,
        spectra: &[ProcessedSpectrum],
        keep: &[std::sync::atomic::AtomicBool],
    ) {
        use std::sync::atomic::{AtomicUsize, Ordering};
        let counter = AtomicUsize::new(0);
        let start = Instant::now();

        spectra
            .par_iter()
            .filter(|spec| spec.masses.len() >= self.parameters.min_peaks && spec.level == 2)
            .for_each(|spectrum| {
                let prev = counter.fetch_add(1, Ordering::Relaxed);
                if prev > 0 && prev % 10_000 == 0 {
                    let duration = Instant::now().duration_since(start).as_millis() as usize;

                    let rate = prev * 1000 / (duration + 1);
                    log::trace!("- searched {} spectra ({} spectra/s)", prev, rate);
                }
                scorer.quick_score(
                    spectrum,
                    self.parameters.database.prefilter_low_memory,
                    keep,
                )
            });

        let duration = Instant::now().duration_since(start).as_millis() as usize;
        let prev = counter.load(Ordering::Relaxed);
        let rate = prev * 1000 / (duration + 1);
        log::info!(
            "- prefilter search:  {:8} ms ({} spectra/s)",
            duration,
            rate
        );
    }

    fn spectrum_fdr(&self, features: &mut [Feature]) -> usize {
        if sage_core::ml::linear_discriminant::score_psms(features, self.parameters.precursor_tol)
            .is_none()
        {
            log::warn!("linear model fitting failed, falling back to heuristic discriminant score");
            features.par_iter_mut().for_each(|feat| {
                feat.discriminant_score = (-feat.poisson as f32).ln_1p() + feat.longest_y_pct / 3.0
            });
        }
        features.par_sort_unstable_by(|a, b| b.discriminant_score.total_cmp(&a.discriminant_score));
        sage_core::ml::qvalue::spectrum_q_value(features)
    }

    // Create a path for `file_name` in the specified output directory, if it exists,
    // otherwise, write to current directory
    fn make_path<S: AsRef<str>>(&self, file_name: S) -> Url {
        self.parameters
            .output_directory
            .join(file_name.as_ref())
            .expect("valid path segment")
    }

    /// The linear search of a batch of files (`files`: their ids). The
    /// spectra are taken in order, so each file is done before the next.
    pub(crate) fn search_processed_spectra(
        &self,
        scorer: &Scorer,
        msn_spectra: &[ProcessedSpectrum],
        files: std::ops::Range<usize>,
    ) -> Vec<Feature> {
        use std::sync::atomic::{AtomicUsize, Ordering};
        let counter = AtomicUsize::new(0);
        let start = Instant::now();
        let wanted: Vec<&ProcessedSpectrum> = msn_spectra
            .iter()
            .filter(|spec| spec.masses.len() >= self.parameters.min_peaks && spec.level == 2)
            .collect();
        let to_search = wanted.len();
        let searching = crate::progress::step(
            format!("linear search, {}", self.files_of(msn_spectra)),
            to_search,
            "spectra",
        );
        let localizer = self
            .parameters
            .localization
            .as_ref()
            .map(|s| sage_core::localization::Localizer::new(&self.parameters.database.modifications, s));

        let files_searched = crate::progress::FilesSearched::new(
            "linear peptides",
            self.file_names(files),
            wanted.iter().map(|spec| spec.file_id),
            &self.linear_files_done,
            self.parameters.mzml_paths.len(),
        );
        let features: Vec<_> = sage_core::parallel::par_map_in_order(&wanted, |spec| {
            let prev = counter.fetch_add(1, Ordering::Relaxed);
            searching.add(1);
            if prev > 0 && prev % 10_000 == 0 {
                let duration = Instant::now().duration_since(start).as_millis() as usize;

                let rate = prev * 1000 / (duration + 1);
                log::trace!("- searched {} spectra ({} spectra/s)", prev, rate);
            }
            let mut features = scorer.score(spec);
            if let Some(localizer) = &localizer {
                localizer.localize(scorer, spec, &mut features);
            }
            files_searched.spectrum_done(spec.file_id);
            features
        })
        .into_iter()
        .flatten()
        .collect();

        let duration = Instant::now().duration_since(start).as_millis() as usize;
        let prev = counter.load(Ordering::Relaxed);
        let rate = prev * 1000 / (duration + 1);
        log::info!("- search:  {:8} ms ({} spectra/s)", duration, rate);
        if let Ok(mut t) = self.timing.lock() {
            t.linear += start.elapsed();
        }
        self.spectra_searched.fetch_add(prev, Ordering::Relaxed);
        self.warn_no_precursor(msn_spectra);
        features
    }

    /// Which runs the experiment design calls linear controls (`"type":
    /// "linear"`): a crosslink search searches them for linear peptides only
    pub(crate) fn linear_runs_of(parameters: &Search) -> Vec<bool> {
        use sage_core::ms1quant::proteins::{run_type, RunType};
        let design = &parameters.quant.experiments;
        parameters
            .mzml_paths
            .iter()
            .map(|url| {
                let name = sage_cloudpath::filename(url).unwrap_or_else(|| url.as_str());
                !design.is_empty() && run_type(design, name) == RunType::Linear
            })
            .collect()
    }

    /// The ids and names of the files `files`
    pub(crate) fn file_names(&self, files: std::ops::Range<usize>) -> Vec<(usize, String)> {
        files
            .filter_map(|id| {
                let path = self.parameters.mzml_paths.get(id)?;
                Some((id, sage_cloudpath::filename(path).unwrap_or_else(|| path.as_str()).to_string()))
            })
            .collect()
    }

    /// `files 1-8 of 21`: the files these spectra come from
    pub(crate) fn files_of(&self, spectra: &[ProcessedSpectrum]) -> String {
        let lo = spectra.iter().map(|s| s.file_id).min().unwrap_or(0);
        let hi = spectra.iter().map(|s| s.file_id).max().unwrap_or(0);
        let n = self.parameters.mzml_paths.len();
        if lo == hi {
            format!("file {} of {}", lo + 1, n)
        } else {
            format!("files {}-{} of {}", lo + 1, hi + 1, n)
        }
    }

    /// What the search will do, at its start: the spectrum files, the
    /// settings that decide what it finds, and the order of the work
    pub(crate) fn log_plan(&self) {
        let p = &self.parameters;
        let n = p.mzml_paths.len();
        let mut formats: Vec<(&str, usize)> = Vec::new();
        let mut bytes = 0u64;
        for (i, url) in p.mzml_paths.iter().enumerate() {
            let kind = match FileFormat::from(url.as_ref()) {
                FileFormat::TDF => "Bruker .d",
                FileFormat::ThermoRaw => "Thermo .raw",
                FileFormat::MzML => "mzML",
                FileFormat::MGF => "MGF",
                FileFormat::Unidentified => "other",
            };
            match formats.iter_mut().find(|(k, _)| *k == kind) {
                Some(slot) => slot.1 += 1,
                None => formats.push((kind, 1)),
            }
            let size = local_size(url);
            bytes += size.unwrap_or(0);
            log::debug!(
                "  file {} of {}: {} ({})",
                i + 1,
                n,
                sage_cloudpath::filename(url).unwrap_or_else(|| url.as_str()),
                size.map(|b| format!("{:.2} GB", b as f64 / 1e9)).unwrap_or_else(|| "size unknown".into())
            );
        }
        let formats = formats.iter().map(|(k, c)| format!("{c} {k}")).collect::<Vec<_>>().join(", ");
        let size = if bytes > 0 { format!(", {:.1} GB", bytes as f64 / 1e9) } else { String::new() };
        info!("spectrum files: {n} ({formats}{size})");

        let tol = |t: Tolerance| match t {
            Tolerance::Ppm(lo, hi) => format!("{lo} to {hi} ppm"),
            Tolerance::Da(lo, hi) => format!("{lo} to {hi} Da"),
            Tolerance::Pct(lo, hi) => format!("{lo} to {hi}%"),
        };
        let e = &p.database.enzyme;
        info!(
            "settings: precursor {}, fragment {}, charge {} to {}, isotope errors {} to {}, up to {} missed cleavages, \
             peptides of {} to {} residues, top {} peaks per spectrum, deisotoping {}",
            tol(p.precursor_tol),
            tol(p.fragment_tol),
            p.precursor_charge.0,
            p.precursor_charge.1,
            p.isotope_errors.0,
            p.isotope_errors.1,
            e.missed_cleavages.unwrap_or(0),
            e.min_len.unwrap_or(0),
            e.max_len.unwrap_or(0),
            p.max_peaks,
            if p.deisotope { "on" } else { "off" }
        );
        if let Some(xl) = &p.crosslink {
            let name = xl.reagent.map(|r| r.name().to_string()).unwrap_or_else(|| "custom crosslinker".into());
            let sites = match xl.hetero_sites() {
                Some((s1, s2)) => format!("{} to {}", crate::summary::site_text(&s1), crate::summary::site_text(&s2)),
                None => format!("{}{}", xl.link_residues(), if xl.links_protein_nterm() { " and protein N-termini" } else { "" }),
            };
            // favor_lysine, said where an end chooses between K and S/T/Y
            let on = sage_core::crosslink::CrosslinkSettings { favor_lysine: true, ..xl.clone() };
            let ties = match (sage_core::crosslink::AmineFavor::of(&on).any(), xl.favor_lysine) {
                (true, true) => "; K over S/T/Y on equal scores",
                (true, false) => "; K not favoured on equal scores",
                _ => "",
            };
            let disulfide = match (xl.is_disulfide(), xl.cleaved_disulfide_ions, xl.disulfide_etd) {
                (false, ..) => "",
                (true, true, false) => "; ions of a broken S-S bond scored",
                (true, false, false) => "; ions of a broken S-S bond not scored",
                (true, true, true) => "; ETD/EThcD search of the released peptides; ions of a broken S-S bond scored",
                (true, false, true) => "; ETD/EThcD search of the released peptides",
            };
            info!(
                "crosslinker: {} ({:.4} Da{}{}) on {}; loop-links {}; multivalent {}{}{}",
                name,
                xl.linker_mass(),
                if xl.is_cleavable() { ", MS-cleavable" } else { "" },
                match xl.heavy_linker {
                    Some(shift) => format!(", isotope-labelled: heavy form +{shift:.4} Da"),
                    None => String::new(),
                },
                sites,
                if xl.loop_links { "on" } else { "off" },
                match xl.multivalent {
                    Some(v) if v >= 2 => format!("up to {v} linkers"),
                    _ => "off".into(),
                },
                ties,
                disulfide
            );
            match xl.precursors {
                sage_core::crosslink::PrecursorSource::Instrument => {}
                sage_core::crosslink::PrecursorSource::Ms1 => {
                    info!("precursors: the instrument's, and those XNova finds in the MS1 scans (Thermo .raw and mzML)")
                }
                sage_core::crosslink::PrecursorSource::File => {
                    info!("precursors: the instrument's, and those listed in {}", xl.precursor_lists.join(", "))
                }
            }
            info!(
                "plan: {}",
                if xl.linear_first() {
                    match (xl.linear_proteins, xl.skip_linear_spectra) {
                        (true, true) => "the linear peptide search of each batch of files, then its results; the proteins \
                            of its peptides make the crosslink database (LinearProteins.fasta); then the crosslink search \
                            of each batch of files, without the spectra the linear search explained (each file read \
                            twice), then the crosslink FDR and reports",
                        (true, false) => "the linear peptide search of each batch of files, then its results; the proteins \
                            of its peptides make the crosslink database (LinearProteins.fasta); then the crosslink search \
                            of each batch of files (each file read twice), then the crosslink FDR and reports",
                        _ => "the linear peptide search of each batch of files, then its results; then the crosslink \
                            search of each batch of files, without the spectra the linear search explained (each file \
                            read twice), then the crosslink FDR and reports",
                    }
                } else if xl.linear_search {
                    "the linear peptide search and the crosslink search of each batch of files, each file read once; \
                     then the linear results, then the crosslink FDR and reports"
                } else {
                    "the crosslink search of each batch of files, then its FDR and reports"
                }
            );
        } else {
            info!("plan: search each batch of files, then rescoring, FDR, proteins and reports");
        }
    }

    /// Where the time went: reading, searching, the rest
    pub(crate) fn log_time_summary(&self) {
        let total = self.start.elapsed();
        let Ok(t) = self.timing.lock() else { return };
        let rest = total.saturating_sub(t.read + t.linear + t.crosslink);
        let d = crate::progress::duration;
        let mut parts = vec![format!("reading spectra {}", d(t.read))];
        if !t.linear.is_zero() {
            parts.push(format!("linear search {}", d(t.linear)));
        }
        if !t.crosslink.is_zero() {
            parts.push(format!("crosslink search {}", d(t.crosslink)));
        }
        parts.push(format!("everything else {}", d(rest)));
        info!("time: {}; total {}", parts.join(", "), d(total));
    }

    /// An MS2 scan with no precursor (neither a selected ion nor an isolation
    /// window target) has no mass to search the index with, so it is skipped.
    /// Say how many, per file: a file whose MS2 scans carry no precursor
    /// information otherwise searches to completion and reports nothing. Scans
    /// below `min_peaks` are not counted; the peak filter drops them first.
    pub(crate) fn warn_no_precursor(&self, msn_spectra: &[ProcessedSpectrum]) {
        let mut skipped: std::collections::BTreeMap<usize, usize> = std::collections::BTreeMap::new();
        for spectrum in msn_spectra
            .iter()
            .filter(|s| s.masses.len() >= self.parameters.min_peaks && s.level == 2 && s.precursors.is_empty())
        {
            *skipped.entry(spectrum.file_id).or_default() += 1;
        }
        for (file_id, count) in skipped {
            let scans = if count == 1 { "scan" } else { "scans" };
            match self.parameters.mzml_paths.get(file_id) {
                Some(path) => log::warn!("skipped {count} MS2 {scans} in {path} with no precursor information"),
                None => log::warn!("skipped {count} MS2 {scans} with no precursor information"),
            }
        }
    }

    fn complete_features(
        &self,
        msn_spectra: Vec<ProcessedSpectrum>,
        ms1_spectra: Vec<ProcessedSpectrum>,
        features: Vec<Feature>,
    ) -> SageResults {
        // the reporter ions were read with the spectra ([`Self::reporter_list`])
        drop(msn_spectra);
        SageResults {
            features,
            quant: Vec::new(),
            ms1: ms1_spectra,
        }
    }

    fn requires_ms1(&self) -> bool {
        // SILAC ratios come from MS1 too. The precursor finder needs none read
        // on purpose: Thermo .raw and mzML files bring their MS1 scans anyway,
        // and it leaves Bruker .d files out.
        self.parameters.quant.lfq || self.database.silac.is_some() || self.tmt_integrator_on()
    }

    /// Does the crosslink search correct the instrument's precursors
    /// (`precursors` other than `instrument`)?
    fn precursors_corrected(&self) -> bool {
        self.parameters
            .crosslink
            .as_ref()
            .is_some_and(|c| c.precursors != sage_core::crosslink::PrecursorSource::Instrument)
    }

    /// The crosslink search's `precursors` `ms1`
    fn precursor_finder(&self) -> Option<sage_core::precursor_finder::PrecursorFinder> {
        self.parameters
            .crosslink
            .as_ref()
            .filter(|c| c.precursors == sage_core::crosslink::PrecursorSource::Ms1)
            .map(|_| Default::default())
    }

    fn process_chunk(
        &self,
        scorer: &Scorer,
        chunk: &[Url],
        chunk_idx: usize,
        batch_size: usize,
    ) -> SageResults {
        let spectra = self.read_search_spectra(chunk, chunk_idx, batch_size);
        let files = batch_size * chunk_idx..batch_size * chunk_idx + chunk.len();
        let features = self.search_processed_spectra(scorer, &spectra.1, files);
        self.complete_features(spectra.1, spectra.0, features)
    }

    fn read_processed_spectra(
        &self,
        chunk: &[Url],
        chunk_idx: usize,
        batch_size: usize,
    ) -> (Vec<ProcessedSpectrum>, Vec<ProcessedSpectrum>) {
        // Read all of the spectra at once - this can help prevent memory over-consumption issues
        info!(
            "processing files {} .. {} ",
            batch_size * chunk_idx,
            batch_size * chunk_idx + chunk.len()
        );
        let start = Instant::now();

        let sn = self
            .parameters
            .quant
            .tmt_settings
            .sn
            .then_some(self.parameters.quant.tmt_settings.level);

        let min_deisotope_mz = match &self.parameters.quant.tmt {
            Some(i) => match self.parameters.quant.tmt_settings.level {
                2 => i.reporter_masses().last().map(|x| x * (1.0 + 20E-6)),
                _ => None,
            },
            None => None,
        };

        // a crosslinker's diagnostic ions at a fixed m/z are looked up in the raw
        // peaks: they are often weaker than the top-N peaks the scoring keeps
        let markers = self.parameters.crosslink.as_ref().map(|c| c.marker_mz()).unwrap_or_default();
        let sp = SpectrumProcessor::new(
            self.parameters.max_peaks,
            self.parameters.deisotope,
            min_deisotope_mz.unwrap_or(0.0),
        )
        .with_markers(markers, self.parameters.fragment_tol);

        // If the file format supports parallel reading, then we can read
        // then it is faster to read each file in series. (since each spectra
        // will be processed internally in parallel).
        let file_serial_read = chunk
            .iter()
            .all(|path| FileFormat::from(path.as_ref()).within_file_parallel());
        log::trace!("file serial read: {}", file_serial_read);
        let n_files = self.parameters.mzml_paths.len();
        let first = batch_size * chunk_idx;
        let reading = crate::progress::step(
            format!("reading files {}-{} of {}", first + 1, first + chunk.len(), n_files),
            chunk.len(),
            "files",
        );
        let inner_closure = |(idx, path): (usize, &Url)| {
            let file_id = chunk_idx * batch_size + idx;
            let name = sage_cloudpath::filename(path).unwrap_or_else(|| path.as_str());
            reading.detail(format!("now file {}: {}", file_id + 1, name));
            let started = Instant::now();
            // Thermo .raw: MS1 scans too, for the polymer check (mzML gives them anyway)
            let thermo = FileFormat::from(path.as_ref()) == FileFormat::ThermoRaw;
            let res = sage_cloudpath::util::read_spectra(
                path,
                file_id,
                sn,
                self.parameters.bruker_config,
                self.requires_ms1() || thermo,
            );

            reading.add(1);
            match res {
                Ok(s) => {
                    let ms1 = s.iter().filter(|x| x.ms_level == 1).count();
                    info!(
                        "- file {} of {}: {} read in {}: {} MS2 spectra{}",
                        file_id + 1,
                        n_files,
                        name,
                        crate::progress::duration(started.elapsed()),
                        crate::progress::thousands(s.len() - ms1),
                        if ms1 > 0 { format!(", {} MS1", crate::progress::thousands(ms1)) } else { String::new() }
                    );
                    Ok(s)
                }
                Err(e) => {
                    log::error!("- {}: {}", path, e);
                    Err(e)
                }
            }
        };

        let spectra: RawSpectrumAccumulator = if file_serial_read {
            chunk
                .iter()
                .enumerate()
                .flat_map(inner_closure)
                .flatten()
                .collect()
        } else {
            chunk
                .par_iter()
                .enumerate()
                .flat_map(inner_closure)
                .flatten()
                .collect()
        };

        // quality control on the raw spectra, before deisotoping and trimming
        if let Ok(mut qc) = self.qc.lock() {
            qc.collect(&spectra.ms1, &spectra.msn, self.parameters.diagnostic_ions.as_deref());
        }

        // precursors found in the MS1 scans, before deisotoping merges their isotope peaks
        let mut spectra = spectra;
        if let Some(finder) = self.precursor_finder() {
            let started = Instant::now();
            // Bruker .d files keep the instrument's precursor: on Pol II DSSO
            // timsTOF runs the finder (own ion, at its mobility) gave 13% more
            // crosslink-spectrum matches at 1% FDR but 5% fewer unique
            // crosslinks, for 45% more time and three times the memory
            let bruker: HashSet<usize> = chunk
                .iter()
                .enumerate()
                .filter(|(_, url)| FileFormat::from(url.as_ref()) == FileFormat::TDF)
                .map(|(i, _)| chunk_idx * batch_size + i)
                .collect();
            // the files of this chunk the finder runs on: the line only for them
            if bruker.len() < chunk.len() {
                let (spectra_with, added) = add_ms1_precursors(&finder, &spectra.ms1, &mut spectra.msn, &bruker);
                info!(
                    "- precursors from MS1 scans: {} more for {} of {} MS2 spectra ({} ms)",
                    crate::progress::thousands(added),
                    crate::progress::thousands(spectra_with),
                    crate::progress::thousands(
                        spectra.msn.iter().filter(|s| s.ms_level == 2 && !bruker.contains(&s.file_id)).count()
                    ),
                    started.elapsed().as_millis()
                );
            }
            if !bruker.is_empty() {
                info!(
                    "- precursors from MS1 scans: not for Bruker .d files ({} here), which keep the instrument's",
                    bruker.len()
                );
            }
        }
        // Bruker .d files, precursors without a monoisotopic m/z or charge: the
        // charges their ion mobility allows; not with `precursors` `instrument`
        if self.precursors_corrected() {
            let bruker: HashSet<usize> = chunk
                .iter()
                .enumerate()
                .filter(|(_, url)| FileFormat::from(url.as_ref()) == FileFormat::TDF)
                .map(|(i, _)| chunk_idx * batch_size + i)
                .collect();
            if !bruker.is_empty() {
                let (without, fewer) = set_mobility_charges(&mut spectra.msn, &bruker, self.parameters.precursor_charge);
                let ms2 = spectra.msn.iter().filter(|s| s.ms_level == 2 && bruker.contains(&s.file_id)).count();
                if without > 0 {
                    info!(
                        "- precursors without a charge (Bruker .d): {} of {} MS2 spectra; {} of them searched at \
                         fewer charges, from ion mobility",
                        crate::progress::thousands(without),
                        crate::progress::thousands(ms2),
                        crate::progress::thousands(fewer)
                    );
                }
            }
        }
        // precursors other programs list (`precursors` `file`)
        if let Some(lists) = &self.precursor_lists {
            let started = Instant::now();
            let (spectra_with, added) = lists.extend(&mut spectra.msn);
            info!(
                "- precursors from the lists: {} more for {} of {} MS2 spectra ({} ms)",
                crate::progress::thousands(added),
                crate::progress::thousands(spectra_with),
                crate::progress::thousands(spectra.msn.iter().filter(|s| s.ms_level == 2).count()),
                started.elapsed().as_millis()
            );
        }
        // isobaric reporters from every centroid, before processing keeps the top peaks
        self.read_reporters(&spectra.msn);
        // each MS2 scan's own FAIMS voltage, for MS1 quantification
        if self.requires_ms1() {
            if let Ok(mut voltages) = self.scan_voltages.lock() {
                voltages.record(&spectra.msn);
            }
        }
        let msn_spectra = spectra
            .msn
            .into_par_iter()
            .map(|s| sp.process(s))
            .collect::<Vec<_>>();

        let has_ims = spectra.ms1.iter().any(|x| x.mobility.is_some());
        let ms1_spectra = if spectra.ms1.is_empty() {
            log::trace!("no MS1 spectra found");
            Vec::new()
        } else {
            if has_ims {
                log::trace!("Processing MS1 spectra with IMS columns");
            } else {
                log::trace!("Processing MS1 spectra without IMS");
            }
            spectra.ms1.into_par_iter().map(|s| sp.process(s)).collect()
        };

        let io_time = Instant::now() - start;
        info!("- file IO: {:8} ms", io_time.as_millis());
        if let Ok(mut t) = self.timing.lock() {
            t.read += io_time;
        }

        (ms1_spectra, msn_spectra)
    }

    pub fn batch_files(&self, scorer: &Scorer, batch_size: usize) -> SageResults {
        self.parameters
            .mzml_paths
            .chunks(batch_size)
            .enumerate()
            .map(|(chunk_idx, chunk)| self.process_chunk(scorer, chunk, chunk_idx, batch_size))
            .collect::<SageResults>()
    }

    pub fn run(mut self, parallel: usize, parquet: bool) -> anyhow::Result<telemetry::Telemetry> {
        self.log_plan();
        if let Some(crosslink) = &self.parameters.crosslink {
            if crosslink.linear_search {
                return self.run_linear_and_crosslink(parallel, parquet);
            }
            return self.run_crosslink(parallel, parquet);
        }
        self.run_linear(parallel, parquet)?;
        self.write_design_table()?;

        let path = self.make_path("results.json");
        let bytes = serde_json::to_vec_pretty(&self.parameters)?;
        sage_cloudpath::write_bytes_sync(&path, bytes)?;
        self.parameters.output_paths.push(path);
        if self.parameters.write_explorer {
            crate::explorer::after_search(&self.parameters);
        }
        // the settings, files and checks for people; results.json has them as JSON
        crate::summary::to_log(&self.parameters);

        self.log_time_summary();
        let run_time = (Instant::now() - self.start).as_secs();
        info!("finished in {}s", run_time);
        info!("cite: \"Sage: An Open-Source Tool for Fast Proteomics Searching and Quantification at Scale\" https://doi.org/10.1021/acs.jproteome.3c00486");

        let telemetry = telemetry::Telemetry::new(
            self.parameters,
            self.database.peptides.len(),
            self.database.fragments.len(),
            self.spectra_searched
                .load(std::sync::atomic::Ordering::Relaxed),
            parquet,
            run_time,
        );

        Ok(telemetry)
    }

    /// Linear peptide search: scores, FDR, quantification and the
    /// `results.sage.*` outputs (everything but `results.json`)
    fn run_linear(&mut self, parallel: usize, parquet: bool) -> anyhow::Result<()> {
        info!("=== searching the spectrum files ===");
        let outputs = self.batch_files(&self.linear_scorer(), parallel);
        self.finish_linear(outputs, parquet)?;
        Ok(())
    }

    /// The scorer of the linear peptide search
    fn linear_scorer(&self) -> Scorer<'_> {
        Scorer {
            db: &self.database,
            precursor_tol: self.parameters.precursor_tol,
            fragment_tol: self.parameters.fragment_tol,
            min_matched_peaks: self.parameters.min_matched_peaks,
            min_isotope_err: self.parameters.isotope_errors.0,
            max_isotope_err: self.parameters.isotope_errors.1,
            min_precursor_charge: self.parameters.precursor_charge.0,
            max_precursor_charge: self.parameters.precursor_charge.1,
            override_precursor_charge: self.parameters.override_precursor_charge,
            max_fragment_charge: self.parameters.max_fragment_charge,
            chimera: self.parameters.chimera,
            report_psms: self.parameters.report_psms,
            wide_window: self.parameters.wide_window,
            // a spectral library needs the matched fragments
            annotate_matches: self.parameters.annotate_matches || self.parameters.spectral_library.is_some(),
            score_type: self.parameters.score_type,
        }
    }

    /// The linear search's results, once every file is searched: FDR,
    /// proteins, quantification and the `results.sage.*` outputs. Returns the
    /// MS1 spectra, for a crosslink search that quantifies from them too.
    fn finish_linear(&mut self, mut outputs: SageResults, parquet: bool) -> anyhow::Result<Vec<ProcessedSpectrum>> {
        info!("=== linear peptide results (results.sage.tsv) ===");
        let _step = crate::progress::step("linear search: rescoring, FDR, proteins and reports", 0, "");
        // PSMs with a mass offset: their placed peptides get indices of their own
        if !self.database.mass_offsets.is_empty() {
            let placed = self.database.materialize_mass_offsets(&mut outputs.features);
            log::trace!(
                "mass offsets: {} PSMs with an offset, {} peptide forms",
                placed,
                self.database.offset_peptides.len()
            );
        }

        let alignments = if self.parameters.predict_rt {
            // Poisson probability is usually the best single feature for refining FDR.
            // Take our set of 1% FDR filtered PSMs, and use them to train a linear
            // regression model for predicting retention time
            outputs
                .features
                .par_sort_unstable_by(|a, b| a.poisson.total_cmp(&b.poisson));
            sage_core::ml::qvalue::spectrum_q_value(&mut outputs.features);

            let alignments = sage_core::ml::retention_alignment::global_alignment_with_method(
                &mut outputs.features,
                self.parameters.mzml_paths.len(),
                self.parameters.quant.lfq_settings.alignment,
            );
            let _ = sage_core::ml::retention_model::predict(&self.database, &mut outputs.features);
            let _ = sage_core::ml::mobility_model::predict(&self.database, &mut outputs.features);
            Some(alignments)
        } else {
            None
        };

        let q_spectrum = self.spectrum_fdr(&mut outputs.features);
        if !self.database.mass_offsets.is_empty() {
            let indexed = self.database.peptides.len();
            let with_offset = outputs
                .features
                .iter()
                .filter(|f| f.label == 1 && f.spectrum_q <= 0.01 && f.peptide_idx.0 as usize >= indexed)
                .count();
            info!("- mass offsets: {with_offset} target PSMs at 1% FDR carry one");
        }
        if self.parameters.localization.is_some() {
            sage_core::localization::assign_localization_q(&mut outputs.features, 0.01);
        }
        let q_peptide = sage_core::fdr::picked_peptide(&self.database, &mut outputs.features);
        // Protein FDR is based exclusively on proteotypic (unique, non-shared) peptides. Shared peptides
        // are reported with protein FDR = 1.0
        let q_protein = sage_core::fdr::picked_protein(&self.database, &mut outputs.features);
        // Conducts "IDPicker-based protein grouping at 1% peptide FDR"
        sage_core::protein_grouping::generate_protein_groups(
            &self.database,
            &mut outputs.features,
            self.parameters.protein_grouping,
            Some(self.parameters.protein_grouping_peptide_fdr),
        );
        // Uses the "Picked Group FDR" approach to compute protein group FDR for the IDPicker groups,
        // including rescued subset grouping (rsG). Shared peptides (between different groups)
        // are reported with protein group FDR = 1.0
        let q_protein_group =
            sage_core::fdr::picked_protein_group(&self.database, &mut outputs.features);
        // the proteins the crosslink search is then narrowed to: every protein
        // of a target peptide at the cutoff (shared peptides bring all theirs)
        if let Some(fdr) = self.parameters.crosslink.as_ref().filter(|c| c.linear_proteins).map(|c| c.linear_protein_fdr) {
            let mut proteins = std::collections::HashSet::new();
            for f in outputs.features.iter().filter(|f| f.label == 1 && f.spectrum_q <= fdr && f.peptide_q <= fdr) {
                proteins.extend(self.database[f.peptide_idx].proteins.iter().cloned());
            }
            self.linear_proteins = Some(proteins);
        }
        // the spectra the crosslink search then leaves out: a target PSM at the cutoff
        if let Some(fdr) = self.parameters.crosslink.as_ref().filter(|c| c.skip_linear_spectra).map(|c| c.linear_spectrum_fdr) {
            self.linear_spectra = Some(crosslink_runner::explained_spectra(&outputs.features, fdr));
        }

        if let Some(library) = self.parameters.spectral_library.clone() {
            // the library's retention times are the aligned ones
            let aligned = match &alignments {
                Some(alignments) => alignments.clone(),
                None => sage_core::ml::retention_alignment::global_alignment_with_method(
                    &mut outputs.features,
                    self.parameters.mzml_paths.len(),
                    self.parameters.quant.lfq_settings.alignment,
                ),
            };
            self.write_linear_library(&outputs.features, &library, aligned)?;
        }

        let filenames = self
            .parameters
            .mzml_paths
            .iter()
            .map(|url| {
                sage_cloudpath::filename(url)
                    .unwrap_or_else(|| url.as_str())
                    .to_string()
            })
            .collect::<Vec<_>>();

        let areas = match (&alignments, self.parameters.quant.lfq) {
            (Some(alignments), true) => match self.parameters.quant.lfq_settings.peak_detection {
                sage_core::ms1quant::PeakDetection::Xnova25 => {
                    log::trace!("performing LFQ");
                    Self::warn_faims(&outputs.ms1, "XNova 2.5 tracing");
                    let mut areas = sage_core::lfq::build_feature_map(
                        self.parameters.quant.lfq_settings,
                        self.parameters.precursor_charge,
                        &outputs.features,
                    )
                    .quantify(&self.database, &outputs.ms1, alignments);

                    let q_precursor = sage_core::fdr::picked_precursor(&mut areas);

                    log::info!("discovered {} target MS1 peaks at 5% FDR", q_precursor);
                    if self.parameters.quant.lfq_settings.long_form {
                        let rows = sage_core::fdr::picked_precursor_rows(&mut areas);
                        log::info!(
                            "- {} precursor-run extractions at 1% row-level q (lfq_long.tsv; a diagnostic, not a match-between-runs FDR)",
                            rows
                        );
                    }
                    Some(areas)
                }
                sage_core::ms1quant::PeakDetection::Features => {
                    let (areas, tables, factors) = self.quantify_ms1_linear(&outputs.features, &outputs.ms1, alignments, &filenames)?;
                    self.parameters.output_paths.extend(tables);
                    self.linear_lfq_factors = Some(factors);
                    Some(areas)
                }
            },
            _ => None,
        };

        // the reporter ions read with the spectra, with their resolution and noise
        if self.parameters.quant.tmt.is_some() {
            self.read_peak_labels();
            outputs.quant = self.reporter_list();
        }

        log::info!(
            "discovered {} target peptide-spectrum matches at 1% FDR",
            q_spectrum
        );
        log::info!("discovered {} target peptides at 1% FDR", q_peptide);
        log::info!(
            "discovered {} target proteins (supported by proteotypic peptides only) at 1% FDR",
            q_protein
        );
        log::info!(
            "discovered {} target protein groups (supported by proteotypic peptides only) at 1% FDR",
            q_protein_group
        );
        log::trace!("writing outputs");

        // Write either a single parquet file, or multiple tsv files
        if parquet {
            log::warn!("parquet output format is currently unstable! There may be failures or schema changes!");

            // the reporters as tmt.tsv gives them (S/N with `sn`)
            let reporters: Vec<TmtQuant> =
                outputs.quant.iter().map(|q| TmtQuant { peaks: self.reporter_values(q), ..q.clone() }).collect();
            let bytes = sage_cloudpath::parquet::serialize_features(
                &outputs.features,
                &reporters,
                &filenames,
                &self.database,
            )?;

            let path = self.make_path("results.sage.parquet");
            sage_cloudpath::write_bytes_sync(&path, bytes)?;
            self.parameters.output_paths.push(path);

            if self.parameters.annotate_matches {
                let bytes =
                    sage_cloudpath::parquet::serialize_matched_fragments(&outputs.features)?;
                let path = self.make_path("matched_fragments.sage.parquet");
                sage_cloudpath::write_bytes_sync(&path, bytes)?;
                self.parameters.output_paths.push(path);
            }

            if let Some(areas) = &areas {
                let bytes =
                    sage_cloudpath::parquet::serialize_lfq(areas, &filenames, &self.database)?;

                let path = self.make_path("lfq.parquet");
                sage_cloudpath::write_bytes_sync(&path, bytes)?;
                self.parameters.output_paths.push(path);
            }
        } else {
            self.parameters
                .output_paths
                .push(self.write_features(&outputs.features, &filenames)?);

            if self.parameters.annotate_matches {
                self.parameters
                    .output_paths
                    .push(self.write_fragments(&outputs.features)?);
            }

            if !outputs.quant.is_empty() {
                self.parameters
                    .output_paths
                    .push(self.write_tmt(&outputs.quant, &filenames)?);
            }
            if let Some(areas) = areas.clone() {
                self.parameters
                    .output_paths
                    .push(self.write_lfq(areas, &filenames)?);
            }
            if let (Some(areas), Some(alignments)) = (&areas, &alignments) {
                if self.parameters.quant.lfq_settings.long_form {
                    let path = self.write_lfq_long(areas, &outputs.features, &filenames, alignments)?;
                    self.parameters.output_paths.push(path);
                }
            }
        }

        // Peptide- and protein-level tables (1% FDR)
        let tables = self.write_summary_tables(&outputs.features, &filenames, areas.as_ref())?;
        self.parameters.output_paths.extend(tables);

        // isobaric quantification at TMT-Integrator's level (tmt-report/)
        if self.tmt_integrator_on() {
            let started = Instant::now();
            match self.quantify_tmt_linear(&outputs.features, &outputs.ms1, &outputs.quant, &filenames) {
                Ok(paths) => self.parameters.output_paths.extend(paths),
                Err(e) => log::error!("isobaric quantification: {e:#}; no {} reports", tmt_quant::REPORT_DIR),
            }
            log::trace!("isobaric quantification took {} ms", started.elapsed().as_millis());
        }

        // SILAC: ratios of every channel to light, per peptide and protein
        if self.database.silac.is_some() {
            let tables = self.write_silac_linear(&outputs.features, &outputs.ms1, &filenames)?;
            self.parameters.output_paths.extend(tables);
        }

        // Write percolator input file if requested
        if self.parameters.write_pin {
            self.parameters
                .output_paths
                .push(self.write_pin(&outputs.features, &filenames)?);
        }

        // Identifications for Annotator's annotated spectra, if requested
        if self.parameters.write_annotator {
            let path = self.write_annotator_linear(&outputs.features)?;
            self.parameters.output_paths.push(path);
        }

        // Write an html report if requested
        if self.parameters.write_report {
            self.parameters.output_paths.push(self.write_report(
                &outputs.features,
                areas,
                &filenames,
            )?);
        }

        // localized modification sites on proteins
        if self.parameters.localization.is_some() {
            if let Some(path) = self.write_sites(&outputs.features)? {
                self.parameters.output_paths.push(path);
            }
        }

        // digestion summary, polymer check, diagnostic ions
        self.finish_qc(Some(&outputs.features), &filenames)?;
        Ok(outputs.ms1)
    }
    /// A row of `results.sage.tsv`; `ion_mobility`: the search's spectra
    /// carry ion mobility, and the row its columns (see [`Self::write_features`])
    pub fn serialize_feature(&self, feature: &Feature, filenames: &[String], ion_mobility: bool) -> csv::ByteRecord {
        let mut record = csv::ByteRecord::new();

        record.push_field(itoa::Buffer::new().format(feature.psm_id).as_bytes());

        let peptide = &self.database[feature.peptide_idx];
        record.push_field(
            peptide
                .display(&self.database.modifications)
                .to_string()
                .as_bytes(),
        );
        record.push_field(
            peptide
                .proteins(&self.database.decoy_tag, self.database.generate_decoys)
                .as_bytes(),
        );
        record.push_field(feature.protein_groups.as_deref().unwrap_or("").as_bytes());
        record.push_field(
            itoa::Buffer::new()
                .format(peptide.proteins.len())
                .as_bytes(),
        );
        record.push_field(
            itoa::Buffer::new()
                .format(feature.num_protein_groups)
                .as_bytes(),
        );
        record.push_field(filenames[feature.file_id].as_bytes());
        record.push_field(feature.spec_id.as_bytes());
        record.push_field(itoa::Buffer::new().format(feature.rank).as_bytes());
        record.push_field(itoa::Buffer::new().format(feature.label).as_bytes());
        record.push_field(ryu::Buffer::new().format(feature.expmass).as_bytes());
        record.push_field(ryu::Buffer::new().format(feature.calcmass).as_bytes());
        record.push_field(itoa::Buffer::new().format(feature.charge).as_bytes());
        // the precursor's m/z (the instrument's) and the peptide's calculated m/z
        record.push_field(crosslink_export::mz_text(feature.expmass, feature.charge).as_bytes());
        record.push_field(crosslink_export::mz_text(feature.calcmass, feature.charge).as_bytes());
        record.push_field(itoa::Buffer::new().format(feature.peptide_len).as_bytes());
        record.push_field(
            itoa::Buffer::new()
                .format(feature.missed_cleavages)
                .as_bytes(),
        );
        record.push_field(
            itoa::Buffer::new()
                .format(peptide.semi_enzymatic as u8)
                .as_bytes(),
        );
        record.push_field(ryu::Buffer::new().format(feature.isotope_error).as_bytes());
        record.push_field(ryu::Buffer::new().format(feature.delta_mass).as_bytes());
        record.push_field(ryu::Buffer::new().format(feature.average_ppm).as_bytes());
        record.push_field(ryu::Buffer::new().format(feature.hyperscore).as_bytes());
        record.push_field(ryu::Buffer::new().format(feature.delta_next).as_bytes());
        record.push_field(ryu::Buffer::new().format(feature.delta_best).as_bytes());
        record.push_field(ryu::Buffer::new().format(feature.rt).as_bytes());
        record.push_field(ryu::Buffer::new().format(feature.aligned_rt).as_bytes());
        record.push_field(ryu::Buffer::new().format(feature.predicted_rt).as_bytes());
        record.push_field(ryu::Buffer::new().format(feature.delta_rt_model).as_bytes());
        if ion_mobility {
            record.push_field(ryu::Buffer::new().format(feature.ims).as_bytes());
            record.push_field(ryu::Buffer::new().format(feature.predicted_ims).as_bytes());
            record.push_field(
                ryu::Buffer::new()
                    .format(feature.delta_ims_model)
                    .as_bytes(),
            );
            // the precursor's CCS, and its peak along 1/K0 (timsTOF DDA-PASEF)
            record.push_field(crosslink_export::ccs_text(feature.ims, feature.expmass, feature.charge).as_bytes());
            for value in crosslink_export::mobility_peak_texts(feature.ims_peak) {
                record.push_field(value.as_bytes());
            }
        }
        record.push_field(itoa::Buffer::new().format(feature.matched_peaks).as_bytes());
        record.push_field(itoa::Buffer::new().format(feature.longest_b).as_bytes());
        record.push_field(itoa::Buffer::new().format(feature.longest_y).as_bytes());
        record.push_field(ryu::Buffer::new().format(feature.longest_y_pct).as_bytes());
        record.push_field(
            ryu::Buffer::new()
                .format(feature.matched_intensity_pct)
                .as_bytes(),
        );
        record.push_field(
            itoa::Buffer::new()
                .format(feature.scored_candidates)
                .as_bytes(),
        );
        record.push_field(ryu::Buffer::new().format(feature.poisson).as_bytes());
        record.push_field(
            ryu::Buffer::new()
                .format(feature.discriminant_score)
                .as_bytes(),
        );
        record.push_field(
            ryu::Buffer::new()
                .format(feature.posterior_error)
                .as_bytes(),
        );
        record.push_field(ryu::Buffer::new().format(feature.spectrum_q).as_bytes());
        record.push_field(ryu::Buffer::new().format(feature.peptide_q).as_bytes());
        record.push_field(ryu::Buffer::new().format(feature.protein_q).as_bytes());
        record.push_field(
            ryu::Buffer::new()
                .format(feature.protein_group_q)
                .as_bytes(),
        );
        record.push_field(ryu::Buffer::new().format(feature.ms2_intensity).as_bytes());
        if self.database.silac.is_some() {
            record.push_field(silac_tables::channel_name(&self.database, feature.peptide_idx).as_bytes());
        }
        if self.database.protein_labels.is_some() {
            let label = self.database.isotope_label(feature.peptide_idx);
            record.push_field(label.map_or("", |l| l.name()).as_bytes());
        }
        if self.parameters.localization.is_some() {
            match &feature.localization {
                Some(loc) => {
                    let proforma = sage_core::localization::localized_proforma(
                        &self.database[feature.peptide_idx],
                        loc,
                        &self.database.modifications,
                    );
                    record.push_field(proforma.as_bytes());
                    record.push_field(format!("{:.4}", loc.probability).as_bytes());
                    record.push_field(ryu::Buffer::new().format(loc.q).as_bytes());
                }
                None => {
                    record.push_field(b"");
                    record.push_field(b"");
                    record.push_field(b"");
                }
            }
        }
        record
    }

    pub fn serialize_fragments(
        &self,
        psm_id: usize,
        fragments_: &Option<Fragments>,
    ) -> Vec<ByteRecord> {
        let mut frag_records = vec![];

        if let Some(fragments) = fragments_ {
            for id in 0..fragments.fragment_ordinals.len() {
                let mut record = ByteRecord::new();
                record.push_field(itoa::Buffer::new().format(psm_id).as_bytes());
                let ion_type = match fragments.kinds[id] {
                    Kind::A => "a",
                    Kind::B => "b",
                    Kind::C => "c",
                    Kind::X => "x",
                    Kind::Y => "y",
                    Kind::Z => "z",
                    Kind::ZRadical => "z_radical",
                };
                record.push_field(ion_type.as_bytes());
                record.push_field(
                    itoa::Buffer::new()
                        .format(fragments.fragment_ordinals[id])
                        .as_bytes(),
                );
                record.push_field(itoa::Buffer::new().format(fragments.charges[id]).as_bytes());
                record.push_field(
                    ryu::Buffer::new()
                        .format(fragments.mz_calculated[id])
                        .as_bytes(),
                );
                record.push_field(
                    ryu::Buffer::new()
                        .format(fragments.mz_experimental[id])
                        .as_bytes(),
                );
                record.push_field(
                    ryu::Buffer::new()
                        .format(fragments.intensities[id])
                        .as_bytes(),
                );
                frag_records.push(record);
            }
        }

        frag_records
    }

    pub fn write_features(
        &self,
        features: &[Feature],
        filenames: &[String],
    ) -> anyhow::Result<Url> {
        let path = self.make_path("results.sage.tsv");

        let mut wtr = csv::WriterBuilder::new()
            .delimiter(b'\t')
            .from_writer(vec![]);

        let csv_headers = vec![
            "psm_id",
            "peptide",
            "proteins",
            "protein_groups",
            "num_proteins",
            "num_protein_groups",
            "filename",
            "scannr",
            "rank",
            "label",
            "expmass",
            "calcmass",
            "charge",
            "exp_mz",
            "calc_mz",
            "peptide_len",
            "missed_cleavages",
            "semi_enzymatic",
            "isotope_error",
            "precursor_ppm",
            "fragment_ppm",
            "hyperscore",
            "delta_next",
            "delta_best",
            "rt",
            "aligned_rt",
            "predicted_rt",
            "delta_rt_model",
        ];
        let mut csv_headers = csv_headers;
        // the ion mobility columns only for spectra that have it (timsTOF):
        // Thermo and Orbitrap data have none, and get none of its columns
        let ion_mobility = features.iter().any(|f| f.ims > 0.0);
        if ion_mobility {
            csv_headers.extend([
                "ion_mobility",
                "predicted_mobility",
                "delta_mobility",
                "ccs",
                "ion_mobility_start",
                "ion_mobility_end",
                "ion_mobility_fwhm",
            ]);
        }
        csv_headers.extend([
            "matched_peaks",
            "longest_b",
            "longest_y",
            "longest_y_pct",
            "matched_intensity_pct",
            "scored_candidates",
            "poisson",
            "sage_discriminant_score",
            "posterior_error",
            "spectrum_q",
            "peptide_q",
            "protein_q",
            "protein_group_q",
            "ms2_intensity",
        ]);
        if self.database.silac.is_some() {
            csv_headers.push("silac_channel");
        }
        if self.database.protein_labels.is_some() {
            csv_headers.push("isotope_label");
        }
        if self.parameters.localization.is_some() {
            csv_headers.extend(["localized_peptide", "localization_probability", "localization_q"]);
        }

        let headers = csv::ByteRecord::from(csv_headers);

        wtr.write_byte_record(&headers)?;
        for record in features
            .into_par_iter()
            .map(|feat| self.serialize_feature(feat, filenames, ion_mobility))
            .collect::<Vec<_>>()
        {
            wtr.write_byte_record(&record)?;
        }

        wtr.flush()?;
        let bytes = wtr.into_inner()?;
        sage_cloudpath::write_bytes_sync(&path, bytes)?;
        Ok(path)
    }

    pub fn write_fragments(&self, features: &[Feature]) -> anyhow::Result<Url> {
        let path = self.make_path("matched_fragments.sage.tsv");

        let mut wtr = csv::WriterBuilder::new()
            .delimiter(b'\t')
            .from_writer(vec![]);

        let headers = csv::ByteRecord::from(vec![
            "psm_id",
            "fragment_type",
            "fragment_ordinals",
            "fragment_charge",
            "fragment_mz_calculated",
            "fragment_mz_experimental",
            "fragment_intensity",
        ]);

        wtr.write_byte_record(&headers)?;

        for record in features
            .into_par_iter()
            .map(|feat| self.serialize_fragments(feat.psm_id, &feat.fragments))
            .flatten()
            .collect::<Vec<_>>()
        {
            wtr.write_byte_record(&record)?;
        }

        wtr.flush()?;
        let bytes = wtr.into_inner()?;
        sage_cloudpath::write_bytes_sync(&path, bytes)?;
        Ok(path)
    }

    fn serialize_pin(
        &self,
        re: &regex::Regex,
        feature: &Feature,
        filenames: &[String],
    ) -> csv::ByteRecord {
        let scannr = re
            .captures_iter(&feature.spec_id)
            .last()
            .and_then(|cap| cap.get(1).map(|cap| cap.as_str()))
            .unwrap_or(&feature.spec_id);

        let mut record = csv::ByteRecord::new();
        let peptide = &self.database[feature.peptide_idx];
        record.push_field(itoa::Buffer::new().format(feature.psm_id).as_bytes());
        record.push_field(itoa::Buffer::new().format(feature.label).as_bytes());
        record.push_field(scannr.as_bytes());
        record.push_field(ryu::Buffer::new().format(feature.expmass).as_bytes());
        record.push_field(ryu::Buffer::new().format(feature.calcmass).as_bytes());
        record.push_field(filenames[feature.file_id].as_bytes());
        record.push_field(ryu::Buffer::new().format(feature.rt).as_bytes());
        record.push_field(ryu::Buffer::new().format(feature.ims).as_bytes());
        record.push_field(itoa::Buffer::new().format(feature.rank).as_bytes());
        record.push_field(
            itoa::Buffer::new()
                .format((feature.charge == 2) as i32)
                .as_bytes(),
        );
        record.push_field(
            itoa::Buffer::new()
                .format((feature.charge == 3) as i32)
                .as_bytes(),
        );
        record.push_field(
            itoa::Buffer::new()
                .format((feature.charge == 4) as i32)
                .as_bytes(),
        );
        record.push_field(
            itoa::Buffer::new()
                .format((feature.charge == 5) as i32)
                .as_bytes(),
        );
        record.push_field(
            itoa::Buffer::new()
                .format((feature.charge == 6) as i32)
                .as_bytes(),
        );
        record.push_field(
            itoa::Buffer::new()
                .format(if feature.charge < 2 || feature.charge > 6 {
                    feature.charge
                } else {
                    0
                })
                .as_bytes(),
        );
        record.push_field(itoa::Buffer::new().format(feature.peptide_len).as_bytes());
        record.push_field(
            itoa::Buffer::new()
                .format(feature.missed_cleavages)
                .as_bytes(),
        );
        record.push_field(
            itoa::Buffer::new()
                .format(peptide.semi_enzymatic as u8)
                .as_bytes(),
        );
        record.push_field(ryu::Buffer::new().format(feature.isotope_error).as_bytes());
        record.push_field(
            ryu::Buffer::new()
                .format(feature.delta_mass.abs().ln_1p())
                .as_bytes(),
        );
        record.push_field(ryu::Buffer::new().format(feature.average_ppm).as_bytes());
        record.push_field(
            ryu::Buffer::new()
                .format(feature.hyperscore.ln_1p())
                .as_bytes(),
        );
        record.push_field(
            ryu::Buffer::new()
                .format(feature.delta_next.ln_1p())
                .as_bytes(),
        );
        record.push_field(
            ryu::Buffer::new()
                .format(feature.delta_best.ln_1p())
                .as_bytes(),
        );
        record.push_field(ryu::Buffer::new().format(feature.aligned_rt).as_bytes());
        record.push_field(ryu::Buffer::new().format(feature.predicted_rt).as_bytes());
        record.push_field(
            ryu::Buffer::new()
                .format(feature.delta_rt_model.clamp(0.001, 1.0).sqrt())
                .as_bytes(),
        );
        record.push_field(ryu::Buffer::new().format(feature.predicted_ims).as_bytes());
        record.push_field(
            ryu::Buffer::new()
                .format(feature.delta_ims_model)
                .as_bytes(),
        );
        record.push_field(itoa::Buffer::new().format(feature.matched_peaks).as_bytes());
        record.push_field(itoa::Buffer::new().format(feature.longest_b).as_bytes());
        record.push_field(itoa::Buffer::new().format(feature.longest_y).as_bytes());
        record.push_field(ryu::Buffer::new().format(feature.longest_y_pct).as_bytes());
        record.push_field(
            ryu::Buffer::new()
                .format(feature.matched_intensity_pct.ln_1p())
                .as_bytes(),
        );
        record.push_field(
            itoa::Buffer::new()
                .format(feature.scored_candidates)
                .as_bytes(),
        );
        record.push_field(
            ryu::Buffer::new()
                .format((-feature.poisson).ln_1p())
                .as_bytes(),
        );
        record.push_field(
            ryu::Buffer::new()
                .format(feature.posterior_error)
                .as_bytes(),
        );
        record.push_field(
            peptide
                .display(&self.database.modifications)
                .to_string()
                .as_bytes(),
        );
        record.push_field(
            peptide
                .proteins(&self.database.decoy_tag, self.database.generate_decoys)
                .as_bytes(),
        );
        record
    }

    pub fn write_pin(&self, features: &[Feature], filenames: &[String]) -> anyhow::Result<Url> {
        let path = self.make_path("results.sage.pin");

        let mut wtr = csv::WriterBuilder::new()
            .delimiter(b'\t')
            .from_writer(vec![]);

        let headers = csv::ByteRecord::from(vec![
            "SpecId",
            "Label",
            "ScanNr",
            "ExpMass",
            "CalcMass",
            "FileName",
            "retentiontime",
            "ion_mobility",
            "rank",
            "z=2",
            "z=3",
            "z=4",
            "z=5",
            "z=6",
            "z=other",
            "peptide_len",
            "missed_cleavages",
            "semi_enzymatic",
            "isotope_error",
            "ln(precursor_ppm)",
            "fragment_ppm",
            "ln(hyperscore)",
            "ln(delta_next)",
            "ln(delta_best)",
            "aligned_rt",
            "predicted_rt",
            "sqrt(delta_rt_model)",
            "predicted_mobility",
            "sqrt(delta_mobility)",
            "matched_peaks",
            "longest_b",
            "longest_y",
            "longest_y_pct",
            "ln(matched_intensity_pct)",
            "scored_candidates",
            "ln(-poisson)",
            "posterior_error",
            "Peptide",
            "Proteins",
        ]);

        let re = regex::Regex::new(r"scan=(\d+)").expect("This is valid regex");

        wtr.write_byte_record(&headers)?;
        for record in features
            .into_par_iter()
            .map(|feat| self.serialize_pin(&re, feat, filenames))
            .collect::<Vec<_>>()
        {
            wtr.write_byte_record(&record)?;
        }

        wtr.flush()?;
        let bytes = wtr.into_inner()?;
        sage_cloudpath::write_bytes_sync(&path, bytes)?;
        Ok(path)
    }

    pub fn write_tmt(&self, quant: &[TmtQuant], filenames: &[String]) -> anyhow::Result<Url> {
        let path = self.make_path("tmt.tsv");

        let mut wtr = csv::WriterBuilder::new()
            .delimiter(b'\t')
            .from_writer(vec![]);
        let mut headers = csv::ByteRecord::from(vec!["filename", "scannr", "ion_injection_time"]);
        headers.extend(
            self.parameters
                .quant
                .tmt
                .as_ref()
                .map(|tmt| tmt.headers())
                .expect("TMT quant cannot be performed without setting this parameter"),
        );

        wtr.write_byte_record(&headers)?;

        let records = quant
            .into_par_iter()
            .map(|q| {
                let mut record = csv::ByteRecord::new();
                record.push_field(filenames[q.file_id].as_bytes());
                record.push_field(q.spec_id.as_bytes());
                record.push_field(ryu::Buffer::new().format(q.ion_injection_time).as_bytes());
                // S/N with `sn` (a Thermo .raw file's from its noise)
                for peak in self.reporter_values(q) {
                    record.push_field(ryu::Buffer::new().format(peak).as_bytes());
                }
                record
            })
            .collect::<Vec<csv::ByteRecord>>();

        for record in records {
            wtr.write_record(&record)?;
        }
        wtr.flush()?;

        let bytes = wtr.into_inner()?;
        sage_cloudpath::write_bytes_sync(&path, bytes)?;
        Ok(path)
    }

    pub fn write_lfq(
        &self,
        areas: HashMap<(PrecursorId, bool), (Peak, Vec<f64>), fnv::FnvBuildHasher>,
        filenames: &[String],
    ) -> anyhow::Result<Url> {
        let path = self.make_path("lfq.tsv");

        let mut wtr = csv::WriterBuilder::new()
            .delimiter(b'\t')
            .from_writer(vec![]);
        let mut headers = csv::ByteRecord::from(vec![
            "peptide",
            "charge",
            "proteins",
            "q_value",
            "score",
            "spectral_angle",
        ]);
        headers.extend(filenames);

        wtr.write_byte_record(&headers)?;

        let records = areas
            .into_par_iter()
            .filter_map(|((id, decoy), (peak, data))| {
                if decoy {
                    return None;
                };
                let mut record = csv::ByteRecord::new();
                let (peptide_ix, charge) = match id {
                    PrecursorId::Combined(x) => (x, None),
                    PrecursorId::Charged((x, charge)) => (x, Some(charge as i32)),
                };
                record.push_field(
                    self.database[peptide_ix]
                        .display(&self.database.modifications)
                        .to_string()
                        .as_bytes(),
                );
                record.push_field(itoa::Buffer::new().format(charge.unwrap_or(-1)).as_bytes());
                record.push_field(
                    self.database[peptide_ix]
                        .proteins(&self.database.decoy_tag, self.database.generate_decoys)
                        .as_bytes(),
                );
                record.push_field(ryu::Buffer::new().format(peak.q_value).as_bytes());
                record.push_field(ryu::Buffer::new().format(peak.score).as_bytes());
                record.push_field(ryu::Buffer::new().format(peak.spectral_angle).as_bytes());
                for x in data {
                    record.push_field(ryu::Buffer::new().format(x).as_bytes());
                }
                Some(record)
            })
            .collect::<Vec<csv::ByteRecord>>();

        for record in records {
            wtr.write_record(&record)?;
        }
        wtr.flush()?;

        let bytes = wtr.into_inner()?;
        sage_cloudpath::write_bytes_sync(&path, bytes)?;
        Ok(path)
    }

    fn write_report(
        &self,
        features: &[Feature],
        areas: Option<HashMap<(PrecursorId, bool), (Peak, Vec<f64>), fnv::FnvBuildHasher>>,
        filenames: &[String],
    ) -> anyhow::Result<Url> {
        let path = self.make_path("results.sage.report.html");

        let global_q_value_filter = 0.01;
        let predict_section_q_value_filter = 0.01;

        // Create a new report
        let mut report = Report::new(
            "Sage",
            &self.parameters.version,
            Some("https://github.com/lazear/sage/blob/master/figures/logo.png?raw=true"),
            "Sage Report",
        );

        /* Section 1: Introduction */
        {
            let mut intro_section = ReportSection::new("Results Overview");
            intro_section.add_content(html! {
                "The following files were processed:"
                ul {
                    @for filename in filenames {
                        li { (filename) }
                    }
                }
            });

            // Number of targets identified at global q-value filter at spectrum level per file
            let num_psm_targets_per_file: Vec<usize> = filenames
                .iter()
                .map(|filename| {
                    features
                        .iter()
                        .filter(|f| {
                            f.label == 1
                                && f.spectrum_q <= global_q_value_filter
                                && filenames[f.file_id] == *filename
                        })
                        .count()
                })
                .collect();

            // Number of peptides identified at global q-value filter at peptide level per file
            let mut num_peptide_targets_per_file: Vec<usize> = Vec::new();
            for filename in filenames {
                let mut peptides = HashSet::new();
                for feature in features.iter().filter(|f| {
                    f.label == 1
                        && f.peptide_q <= global_q_value_filter
                        && filenames[f.file_id] == *filename
                }) {
                    peptides.insert(
                        self.database[feature.peptide_idx]
                            .display(&self.database.modifications)
                            .to_string(),
                    );
                }
                num_peptide_targets_per_file.push(peptides.len());
            }

            // Number of proteins identified at global q-value filter at protein level per file
            let mut num_protein_targets_per_file: Vec<usize> = Vec::new();
            for filename in filenames {
                let mut proteins = HashSet::new();
                for feature in features.iter().filter(|f| {
                    f.label == 1
                        && f.protein_q <= global_q_value_filter
                        && filenames[f.file_id] == *filename
                }) {
                    proteins.insert(
                        self.database[feature.peptide_idx]
                            .proteins(&self.database.decoy_tag, self.database.generate_decoys),
                    );
                }
                num_protein_targets_per_file.push(proteins.len());
            }

            // Total MS2 intensity at global q-value filter at each level per file
            let total_ms2_intensity_per_file: Vec<f32> = filenames
                .iter()
                .map(|filename| {
                    features
                        .iter()
                        .filter(|f| {
                            f.label == 1
                                && f.spectrum_q <= global_q_value_filter
                                && f.peptide_q <= global_q_value_filter
                                && f.protein_q <= global_q_value_filter
                                && filenames[f.file_id] == *filename
                        })
                        .map(|f| f.ms2_intensity)
                        .sum()
                })
                .collect();

            // Total LFQ (MS1) intensity at global q-value filter per file (if LFQ is enabled)
            let total_lfq_intensity_per_file: Vec<f32> = if let Some(areas) = &areas {
                let mut total_lfq_intensities = Vec::new();
                for i in 0..filenames.len() {
                    let mut intensities = Vec::new();
                    for ((_id, decoy), (peak, data)) in areas {
                        if !decoy && peak.q_value <= global_q_value_filter {
                            intensities.push(data[i] as f32);
                        }
                    }
                    total_lfq_intensities.push(intensities.iter().sum());
                }
                total_lfq_intensities
            } else {
                vec![0.0; filenames.len()]
            };

            // Mmedian MS1 mass accuracy for each file, using feature.delta_mass
            let median_ms1_mass_accuracy_per_file: Vec<f32> = filenames
                .iter()
                .map(|filename| {
                    let mut accuracies = Vec::new();
                    for feature in features.iter().filter(|f| {
                        filenames[f.file_id] == *filename
                            && f.label == 1
                            && f.spectrum_q <= global_q_value_filter
                    }) {
                        accuracies.push(feature.delta_mass);
                    }
                    accuracies.sort_by(|a, b| a.partial_cmp(b).unwrap());
                    let mid = accuracies.len() / 2;

                    if accuracies.is_empty() {
                        return f32::NAN;
                    }

                    if accuracies.len() % 2 == 0 {
                        if mid > 0 {
                            (accuracies[mid - 1] + accuracies[mid]) / 2.0
                        } else {
                            accuracies[mid]
                        }
                    } else {
                        accuracies[mid]
                    }
                })
                .collect();

            // Median MS2 mass accuracy for each file, using feature.average_ppm
            let median_ms2_mass_accuracy_per_file: Vec<f32> = filenames
                .iter()
                .map(|filename| {
                    let mut accuracies = Vec::new();
                    for feature in features.iter().filter(|f| {
                        filenames[f.file_id] == *filename
                            && f.label == 1
                            && f.spectrum_q <= global_q_value_filter
                    }) {
                        accuracies.push(feature.average_ppm);
                    }
                    accuracies.sort_by(|a, b| a.partial_cmp(b).unwrap());
                    let mid = accuracies.len() / 2;

                    if accuracies.is_empty() {
                        return f32::NAN;
                    }

                    if accuracies.len() % 2 == 0 {
                        if mid > 0 {
                            (accuracies[mid - 1] + accuracies[mid]) / 2.0
                        } else {
                            accuracies[mid]
                        }
                    } else {
                        accuracies[mid]
                    }
                })
                .collect();

            // Median RT deviation for each file, using feature.delta_rt_model
            let median_rt_deviation_per_file: Vec<f32> = filenames
                .iter()
                .map(|filename| {
                    let mut deviations = Vec::new();
                    for feature in features.iter().filter(|f| {
                        filenames[f.file_id] == *filename
                            && f.label == 1
                            && f.spectrum_q <= global_q_value_filter
                    }) {
                        deviations.push(feature.delta_rt_model);
                    }
                    deviations.sort_by(|a, b| a.partial_cmp(b).unwrap());
                    let mid = deviations.len() / 2;

                    if deviations.is_empty() {
                        return f32::NAN;
                    }

                    if deviations.len() % 2 == 0 {
                        if mid > 0 {
                            (deviations[mid - 1] + deviations[mid]) / 2.0
                        } else {
                            deviations[mid]
                        }
                    } else {
                        deviations[mid]
                    }
                })
                .collect();

            // Median IM deviation for each file, using feature.delta_ims_model
            let median_im_deviation_per_file: Vec<f32> = filenames
                .iter()
                .map(|filename| {
                    let mut deviations = Vec::new();
                    for feature in features.iter().filter(|f| {
                        filenames[f.file_id] == *filename
                            && f.label == 1
                            && f.spectrum_q <= global_q_value_filter
                    }) {
                        deviations.push(feature.delta_ims_model);
                    }
                    deviations.sort_by(|a, b| a.partial_cmp(b).unwrap());
                    let mid = deviations.len() / 2;

                    if deviations.is_empty() {
                        return f32::NAN;
                    }

                    if deviations.len() % 2 == 0 {
                        if mid > 0 {
                            (deviations[mid - 1] + deviations[mid]) / 2.0
                        } else {
                            deviations[mid]
                        }
                    } else {
                        deviations[mid]
                    }
                })
                .collect();

            // Average peptide length for each file
            let avg_peptide_length_per_file: Vec<f32> = filenames
                .iter()
                .map(|filename| {
                    let mut lengths = Vec::new();
                    for feature in features.iter().filter(|f| {
                        filenames[f.file_id] == *filename
                            && f.label == 1
                            && f.spectrum_q <= global_q_value_filter
                    }) {
                        lengths.push(feature.peptide_len as f32);
                    }
                    lengths.iter().sum::<f32>() / lengths.len() as f32
                })
                .collect();

            // Average peptide charge for each file
            let avg_peptide_charge_per_file: Vec<f32> = filenames
                .iter()
                .map(|filename| {
                    let mut charges = Vec::new();
                    for feature in features.iter().filter(|f| {
                        filenames[f.file_id] == *filename
                            && f.label == 1
                            && f.spectrum_q <= global_q_value_filter
                    }) {
                        charges.push(feature.charge as f32);
                    }
                    charges.iter().sum::<f32>() / charges.len() as f32
                })
                .collect();

            // Average number of matched peaks for each file
            let avg_matched_peaks_per_file: Vec<f32> = filenames
                .iter()
                .map(|filename| {
                    let mut peaks = Vec::new();
                    for feature in features.iter().filter(|f| {
                        filenames[f.file_id] == *filename
                            && f.label == 1
                            && f.spectrum_q <= global_q_value_filter
                    }) {
                        peaks.push(feature.matched_peaks as f32);
                    }
                    peaks.iter().sum::<f32>() / peaks.len() as f32
                })
                .collect();

            // Prepare html table to add to the report
            let table = html! {
                div class="table-container" {
                    table id="dataTable"  class="display" {
                        thead {
                            tr {
                                th { "File" }
                                th { "PSMs" }
                                th { "Peptides" }
                                th { "Proteins" }
                                th { "Total MS1 Intensity" }
                                th { "Total MS2 Intensity" }
                                th { "Median MS1 Delta Mass" }
                                th { "Median MS2 Delta Mass" }
                                th { "Median RT Deviation" }
                                th { "Median IM Deviation" }
                                th { "Average Peptide Length" }
                                th { "Average Peptide Charge" }
                                th { "Average Matched Peaks" }
                            }
                        }
                        tbody {
                            @for (i, filename) in filenames.iter().enumerate() {
                                tr {
                                    td { (filename) }
                                    td { (num_psm_targets_per_file[i]) }
                                    td { (num_peptide_targets_per_file[i]) }
                                    td { (num_protein_targets_per_file[i]) }
                                    td { (total_lfq_intensity_per_file[i]) }
                                    td { (total_ms2_intensity_per_file[i]) }
                                    td { (median_ms1_mass_accuracy_per_file[i]) }
                                    td { (median_ms2_mass_accuracy_per_file[i]) }
                                    td { (median_rt_deviation_per_file[i]) }
                                    td { (median_im_deviation_per_file[i]) }
                                    td { (avg_peptide_length_per_file[i]) }
                                    td { (avg_peptide_charge_per_file[i]) }
                                    td { (avg_matched_peaks_per_file[i]) }
                                }
                            }
                        }
                    }
                    button id="downloadCsv" { "Download as CSV" }
                }
            };

            intro_section.add_content(table);

            // Add boxplot of the LFQ intensities from areas if available
            if let Some(areas) = areas {
                let mut lfq_intensities: Vec<Vec<f64>> = Vec::new();
                for i in 0..filenames.len() {
                    let mut intensities = Vec::new();
                    for ((_id, decoy), (peak, data)) in &areas {
                        if !decoy && peak.q_value <= global_q_value_filter {
                            intensities.push(data[i].log2());
                        }
                    }
                    lfq_intensities.push(intensities);
                }

                let lfq_boxplot = plot_boxplot(
                    &lfq_intensities,
                    filenames.to_vec(),
                    &format!("LFQ Intensities ({:?}% Q-value)", global_q_value_filter),
                    "Run",
                    "Log2(Intensity)",
                )
                .unwrap();
                intro_section.add_plot(lfq_boxplot);
            }

            report.add_section(intro_section);
        }

        /* Section 2: Scoring QC */
        {
            let mut scoring_section = ReportSection::new("Scoring Quality Control");

            scoring_section.add_content(html! {
                "It is important to assess the quality of the scoring model to ensure that the model is performing as expected, and that we're not overfitting or violating any assumptions of the Target-Decoy approach. The plot below shows the distribution of discriminant scores for each PSM, colored by whether the PSM is a target or decoy. We would expect the target distributions to be bimodal, where the first mode represents false targets that should align with the decoy distribution, and the second mode represents true targets."
            });

            // Extract sage_discriminant_score and label from features
            let (scores, labels): (Vec<f64>, Vec<i32>) = features
                .iter()
                .map(|f| (f.discriminant_score as f64, f.label))
                .unzip();

            if !scores.is_empty() && scores.len() > 100 {
                let score_histogram =
                    plot_score_histogram(&scores, &labels, "LDA Score", "Score").unwrap();

                scoring_section.add_plot(score_histogram);

                let pp_plot = plot_pp(&scores, &labels, "PP Plot").unwrap();

                scoring_section.add_content(html! {
                    "The Probability-Probability (PP) plot is a diagnostic tool that can be used to assess the quality of the scoring model. It plots the empirical cumulative distribution function (ECDF) of the target distribution against the ECDF of the decoy distribution. See: Debrie, E. et. al. (2023) Journal of Proteome Research. for more information."
                });
                scoring_section.add_plot(pp_plot);

                let spectrum_q_histogram = plot_score_histogram(
                    &features
                        .iter()
                        .map(|f| f.spectrum_q as f64)
                        .collect::<Vec<f64>>(),
                    &labels,
                    "Spectrum Q-value",
                    "Q-value",
                )
                .unwrap();
                scoring_section.add_plot(spectrum_q_histogram);

                let peptide_q_histogram = plot_score_histogram(
                    &features
                        .iter()
                        .map(|f| f.peptide_q as f64)
                        .collect::<Vec<f64>>(),
                    &labels,
                    "Peptide Q-value",
                    "Q-value",
                )
                .unwrap();
                scoring_section.add_plot(peptide_q_histogram);

                let protein_q_histogram = plot_score_histogram(
                    &features
                        .iter()
                        .map(|f| f.protein_q as f64)
                        .collect::<Vec<f64>>(),
                    &labels,
                    "Protein Q-value",
                    "Q-value",
                )
                .unwrap();
                scoring_section.add_plot(protein_q_histogram);
            } else {
                scoring_section.add_content(html! {
                    div style="margin-top: 10px; margin-bottom: 10px; padding: 15px; background-color: #ffe6e6; border: 1px solid #ff9999; color: #cc0000; border-radius: 5px; white-space: pre-line;" {
                        p {
                            "There are not enough scores to plot the scoring quality control plots."
                        }
                    }
                });
            }

            report.add_section(scoring_section);
        }

        /* Section 3: Predicted Properties */
        {
            let mut predicted_properties_section = ReportSection::new("Predicted Properties");

            predicted_properties_section.add_content(html! {
                "The following plots show the predicted properties of target peptides. The plots show the predicted retention time and ion mobility if present. The predicted properties are used to assess the quality of the model and to identify potential outliers."
            });

            // Normalized experimental RT per file
            let mut rt_per_file: Vec<Vec<f64>> = Vec::new();
            for i in 0..filenames.len() {
                let mut rts = Vec::new();
                for feature in features.iter().filter(|f| {
                    f.label == 1
                        && f.spectrum_q <= predict_section_q_value_filter
                        && filenames[f.file_id] == filenames[i]
                }) {
                    rts.push(feature.rt as f64);
                }

                let min_rt = rts.iter().cloned().fold(f64::INFINITY, f64::min);
                let max_rt = rts.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
                rts = rts
                    .iter()
                    .map(|rt| (rt - min_rt) / (max_rt - min_rt))
                    .collect();

                rt_per_file.push(rts);
            }

            // Predicted RT per file
            let mut predicted_rt_per_file: Vec<Vec<f64>> = Vec::new();
            for i in 0..filenames.len() {
                let mut predicted_rts = Vec::new();
                for feature in features.iter().filter(|f| {
                    f.label == 1
                        && f.spectrum_q <= predict_section_q_value_filter
                        && filenames[f.file_id] == filenames[i]
                }) {
                    predicted_rts.push(feature.predicted_rt as f64);
                }
                predicted_rt_per_file.push(predicted_rts);
            }

            let rt_scatter = plot_scatter(
                &rt_per_file,
                &predicted_rt_per_file,
                filenames.to_vec(),
                "Retention Time LR Model",
                "Retention Time",
                "Predicted Retention Time",
            )
            .unwrap();
            predicted_properties_section.add_plot(rt_scatter);

            // Experimental IMS per file
            let mut ims_per_file: Vec<Vec<f64>> = Vec::new();
            for i in 0..filenames.len() {
                let mut imss = Vec::new();
                for feature in features.iter().filter(|f| {
                    f.label == 1
                        && f.spectrum_q <= predict_section_q_value_filter
                        && filenames[f.file_id] == filenames[i]
                }) {
                    imss.push(feature.ims as f64);
                }

                ims_per_file.push(imss);
            }

            // Predicted IMS per file
            let mut predicted_ims_per_file: Vec<Vec<f64>> = Vec::new();
            for i in 0..filenames.len() {
                let mut predicted_imss = Vec::new();
                for feature in features.iter().filter(|f| {
                    f.label == 1
                        && f.spectrum_q <= predict_section_q_value_filter
                        && filenames[f.file_id] == filenames[i]
                }) {
                    predicted_imss.push(feature.predicted_ims as f64);
                }
                predicted_ims_per_file.push(predicted_imss);
            }

            if !ims_per_file.is_empty() && !predicted_ims_per_file.is_empty() {
                let ims_scatter = plot_scatter(
                    &ims_per_file,
                    &predicted_ims_per_file,
                    filenames.to_vec(),
                    "Ion Mobility LR Model",
                    "Ion Mobility",
                    "Predicted Ion Mobility",
                )
                .unwrap();
                predicted_properties_section.add_plot(ims_scatter);
            }

            report.add_section(predicted_properties_section);
        }

        /* Section 4: Configuration */
        {
            let mut config_section = ReportSection::new("Configuration");
            config_section.add_content(html! {
                style {
                    ".code-container {
                        background-color: #f5f5f5;
                        padding: 10px;
                        border-radius: 5px;
                        overflow-x: auto;
                        font-family: monospace;
                        white-space: pre-wrap;
                    }"
                }
                div class="code-container" {
                    pre {
                        code { (PreEscaped(serde_json::to_string_pretty(&self.parameters)?)) }
                    }
                }
            });
            report.add_section(config_section);
        }

        let bytes = report.to_string().into_bytes();
        sage_cloudpath::write_bytes_sync(&path, bytes)?;

        Ok(path)
    }
}

#[cfg(test)]
mod precursor_list_test {
    use super::*;

    #[test]
    fn mobility_rules_out_charges_for_bruker_precursors_without_one() {
        use sage_core::spectrum::Precursor;
        let spectrum = |file_id: usize, mz: f32, im: f32, charge: Option<u8>| RawSpectrum {
            ms_level: 2,
            file_id,
            precursors: vec![Precursor {
                mz,
                charge,
                inverse_ion_mobility: Some(im),
                ..Default::default()
            }],
            ..Default::default()
        };
        // file 0: 2+ at 1/K0 1.00 and 3+ at 0.90 between m/z 700 and 750
        let mut msn: Vec<RawSpectrum> = (0..30)
            .flat_map(|i| {
                let j = (i % 5) as f32 * 0.002 - 0.004;
                [spectrum(0, 705.0 + i as f32, 1.00 + j, Some(2)), spectrum(0, 706.0 + i as f32, 0.90 + j, Some(3))]
            })
            .collect();
        msn.push(spectrum(0, 720.0, 0.90, None)); // in the 3+ band: 2+ ruled out
        msn.push(spectrum(0, 720.0, 1.00, None)); // in the 2+ band: 3+ ruled out
        msn.push(spectrum(1, 720.0, 0.90, None)); // a file that is not Bruker's
        let bruker: HashSet<usize> = [0].into();
        assert_eq!(set_mobility_charges(&mut msn, &bruker, (2, 4)), (2, 2));
        let n = msn.len();
        assert_eq!(msn[n - 3].precursors[0].allowed_charges, Some((1 << 3) | (1 << 4)), "4+ has no band: kept");
        assert_eq!(msn[n - 2].precursors[0].allowed_charges, Some((1 << 2) | (1 << 4)));
        assert_eq!(msn[n - 1].precursors[0].allowed_charges, None);
        assert_eq!(msn[0].precursors[0].allowed_charges, None, "a recorded charge is left as it is");
    }

    /// `precursors` `ms1` on a FAIMS run: the parent MS1 scan merged with the
    /// next one at its compensation voltage, not the next of the file (another
    /// voltage's, with other ions); without FAIMS the next of the file
    #[test]
    fn ms1_precursors_follow_the_faims_voltage() {
        use sage_core::mass::PROTON;
        use sage_core::precursor_finder::{averagine, PrecursorFinder, ISOTOPE_SPACING};
        use sage_core::spectrum::Precursor;
        // an MS1 scan with the averagine envelope of each (mass, charge, height)
        let scan = |id: &str, time: f32, cv: f32, envelopes: &[(f32, u8, f32)]| {
            let mut peaks: Vec<(f32, f32)> = Vec::new();
            for &(mass, z, height) in envelopes {
                for (k, rel) in averagine(mass, 14).into_iter().enumerate() {
                    if rel >= 0.02 {
                        peaks.push((mass / z as f32 + PROTON + k as f32 * ISOTOPE_SPACING / z as f32, rel * height));
                    }
                }
            }
            peaks.sort_by(|a, b| a.0.total_cmp(&b.0));
            RawSpectrum {
                ms_level: 1,
                id: id.to_string(),
                scan_start_time: time,
                faims_cv: Some(cv),
                mz: peaks.iter().map(|p| p.0).collect(),
                intensity: peaks.iter().map(|p| p.1).collect(),
                ..Default::default()
            }
        };
        // the instrument's precursor, a 4+ ion; in its isolation window a 6+
        // ion that only -60 V passes, and a 5+ one at -40 V rising after the
        // parent scan
        let a = (3600.4f32, 4u8, 1e6f32);
        let mz_a = a.0 / a.1 as f32 + PROTON;
        let other = ((mz_a + 0.43 - PROTON) * 6.0, 6u8, 8e5f32);
        let rising = ((mz_a + 0.31 - PROTON) * 5.0, 5u8, 8e5f32);
        let ms1 = vec![
            scan("1", 1.00, -40.0, &[a]),
            scan("2", 1.01, -60.0, &[other]),
            scan("3", 1.02, -40.0, &[(a.0, a.1, 0.8e6), rising]),
            scan("4", 1.03, -60.0, &[other]),
        ];
        let ms2 = |time: f32, cv: Option<f32>, parent: Option<&str>| RawSpectrum {
            ms_level: 2,
            scan_start_time: time,
            faims_cv: cv,
            precursors: vec![Precursor {
                mz: mz_a,
                charge: Some(a.1),
                isolation_window: Some(Tolerance::Da(-0.7, 0.7)),
                isolation_target: Some(mz_a + 0.2),
                spectrum_ref: parent.map(str::to_string),
                ..Default::default()
            }],
            ..Default::default()
        };
        // an ion among the precursors the finder added
        let found = |s: &RawSpectrum, ion: (f32, u8, f32)| {
            s.precursors.iter().skip(1).any(|q| q.charge == Some(ion.1) && ((q.mz - PROTON) * ion.1 as f32 - ion.0).abs() < 0.02)
        };
        let finder = PrecursorFinder::default();
        // at -40 V, its parent named or the last MS1 scan before it; at -60 V
        // before any MS1 scan, no parent: the first MS1 scan at its own voltage
        let mut msn = vec![ms2(1.005, Some(-40.0), Some("1")), ms2(1.005, Some(-40.0), None), ms2(0.99, Some(-60.0), None)];
        assert_eq!(add_ms1_precursors(&finder, &ms1, &mut msn, &HashSet::new()).0, 3);
        for s in &msn[..2] {
            assert!(found(s, rising) && !found(s, other), "{:?}", s.precursors);
        }
        assert!(found(&msn[2], other) && !found(&msn[2], rising), "{:?}", msn[2].precursors);
        // the same scans without FAIMS: the next MS1 scan of the file
        let plain: Vec<RawSpectrum> = ms1.into_iter().map(|s| RawSpectrum { faims_cv: None, ..s }).collect();
        let mut msn = vec![ms2(1.005, None, Some("1"))];
        assert_eq!(add_ms1_precursors(&finder, &plain, &mut msn, &HashSet::new()).0, 1);
        assert!(found(&msn[0], other) && !found(&msn[0], rising), "{:?}", msn[0].precursors);
    }

    #[test]
    fn precursor_lists_are_found_and_matched_to_their_files() {
        let dir = std::env::temp_dir().join(format!("xnova_precursor_lists_{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(dir.join("E6_BS3_DDA")).unwrap();
        // PepPre's list named after its run; Bullseye's in a folder named after its run
        std::fs::write(dir.join("E5_BS3_DDA.precursor.tsv"), "scan\tmz\tz\n7\t500.1\t3\n8\t600.2\t4\n").unwrap();
        let bullseye = dir.join("E6_BS3_DDA");
        std::fs::write(bullseye.join("bullseye.pid.ms2"), "H\tFileGenerator\tBullseye\nS\t7\t7\t500\nZ\t2\t999.5\n").unwrap();
        // left out: spectra Bullseye found nothing for, a table that is no list, a run not searched
        std::fs::write(bullseye.join("bullseye.no-pid.ms2"), "S\t9\t9\t500\nZ\t2\t999.5\n").unwrap();
        std::fs::write(dir.join("notes.tsv"), "a\tb\n1\t2\n").unwrap();
        std::fs::write(dir.join("E9_BS3_DDA.precursor.tsv"), "scan\tmz\tz\n1\t400\t2\n").unwrap();
        let files: Vec<Url> = ["file:///C:/data/E5_BS3_DDA.raw", "file:///C:/data/E6_BS3_DDA.raw", "file:///C:/data/E7.raw"]
            .iter()
            .map(|u| Url::parse(u).unwrap())
            .collect();
        let lists = read_precursor_lists(&[dir.display().to_string()], &files).unwrap();
        assert_eq!(lists.len(), 3, "E5's two and E6's one");
        assert!(lists.covers(0) && lists.covers(1) && !lists.covers(2));
        // a file named in the settings must be a list; a path must exist
        let err = read_precursor_lists(&[dir.join("notes.tsv").display().to_string()], &files).unwrap_err();
        assert!(err.to_string().contains("no `scan`"), "{err}");
        assert!(read_precursor_lists(&[dir.join("missing").display().to_string()], &files).is_err());
        // lists for none of the files searched
        let err = read_precursor_lists(&[dir.join("E9_BS3_DDA.precursor.tsv").display().to_string()], &files);
        assert!(err.is_err());
        let _ = std::fs::remove_dir_all(&dir);
    }
}
