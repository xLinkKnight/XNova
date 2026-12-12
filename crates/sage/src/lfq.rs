use crate::database::{binary_search_slice, IndexedDatabase, PeptideIx};
use crate::mass::{composition, Composition, Tolerance, NEUTRON};
use crate::ml::{matrix::Matrix, retention_alignment::Alignment};
use crate::scoring::Feature;
use crate::spectrum::ProcessedSpectrum;
use dashmap::DashMap;
use rayon::prelude::*;
use serde::{Deserialize, Serialize};
use std::collections::HashMap;

/// Minimum normalized spectral angle required to integrate a peak
// const MIN_SPECTRAL_ANGLE: f64 = 0.70;
/// Retention time tolerance, in fraction of total run length, to search for
/// precursor ions
pub(crate) const RT_TOL: f32 = 0.0050;
/// Width of gaussian kernel used for smoothing intensities
const K_WIDTH: usize = 10;
/// Mass tolerance, in ppm, to seach for precursor ions
// const PPM_TOL: f32 = 5.0;
/// Number of equally spaced bins that will be used to integrate ions in (-RT_TOL, +RT_TOL)
pub(crate) const GRID_SIZE: usize = 100;
/// Number of isotopes to search for
pub(crate) const N_ISOTOPES: usize = 3;

#[derive(Copy, Clone, Debug, PartialEq, Eq, PartialOrd, Ord, Serialize, Deserialize)]
pub enum PeakScoringStrategy {
    RetentionTime,
    SpectralAngle,
    Intensity,
    Hybrid,
}

#[derive(Copy, Clone, Debug, Serialize, Deserialize)]
pub enum IntegrationStrategy {
    Apex,
    Sum,
}

#[derive(Copy, Clone, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum PrecursorId {
    Combined(PeptideIx),
    Charged((PeptideIx, u8)),
}

#[derive(Copy, Clone, Debug, Deserialize, Serialize)]
pub struct LfqSettings {
    pub peak_scoring: PeakScoringStrategy,
    pub integration: IntegrationStrategy,
    pub spectral_angle: f64,
    pub ppm_tolerance: f32,
    pub mobility_pct_tolerance: f32,
    pub combine_charge_states: bool,
    pub peptide_q_value: f32,
    /// How runs are aligned for tracing (also SILAC and crosslink quantification)
    #[serde(default)]
    pub alignment: crate::ml::retention_alignment::AlignmentMethod,
    /// Write `lfq_long.tsv`: one row per precursor and run
    #[serde(default = "default_long_form")]
    pub long_form: bool,
    /// How MS1 peaks are found: each run's own peaks and match-between-runs
    /// ([`crate::ms1quant`], the default), or XNova 2.5's shared grid (this module)
    #[serde(default)]
    pub peak_detection: crate::ms1quant::PeakDetection,
    /// Per-run peak detection: the apex within this many minutes of the
    /// identification, at least `min_scans` MS1 scans and `min_isotopes`
    /// isotopes, ion mobility within `mobility_tolerance` (1/K0)
    #[serde(default = "default_rt_tolerance")]
    pub rt_tolerance: f32,
    #[serde(default = "default_mobility_tolerance")]
    pub mobility_tolerance: f32,
    #[serde(default = "default_min_scans")]
    pub min_scans: usize,
    #[serde(default = "default_min_isotopes")]
    pub min_isotopes: usize,
    #[serde(default)]
    pub intensity_mode: crate::ms1quant::IntensityMode,
    #[serde(default)]
    pub mbr: crate::ms1quant::MbrSettings,
    /// Normalize intensities across runs
    #[serde(default = "default_true")]
    pub normalize: bool,
    #[serde(default)]
    pub proteins: crate::ms1quant::ProteinQuantSettings,
    /// Write `lfq_sites.tsv`: each modification site's intensity per sample
    /// (IonQuant's site reports)
    #[serde(default = "default_true")]
    pub site_reports: bool,
    /// A peptide's intensity counts for a site only where its best PSM
    /// localizes the modification with at least this probability
    #[serde(default = "default_site_probability")]
    pub min_site_probability: f32,
    /// Also write FragPipe's tables (`combined_*.tsv`, `experiment_annotation.tsv`)
    #[serde(default = "default_true")]
    pub fragpipe_tables: bool,
    /// Also write `MSstats.csv`
    #[serde(default)]
    pub msstats: bool,
    /// timsTOF runs (with `peak_detection: "features"`): MS1 traces from each
    /// run's raw ion events, within each ion's own peak along 1/K0 (`"raw"`,
    /// the default), or from the merged MS1 peaks the search reads (`"merged"`)
    #[serde(default)]
    pub timstof_ms1: crate::ms1quant::TimsMs1,
    /// m/z tolerance (ppm) of raw timsTOF ion events: 10, IonQuant's (on
    /// PXD014777 10 ppm gave E. coli -1.98 and 15 ppm -1.88, expected -2)
    #[serde(default = "default_timstof_ppm")]
    pub timstof_ppm_tolerance: f32,
    /// Labeling (SILAC, dimethyl): quantify every channel of an identified
    /// species, also those without an identification of their own
    /// (IonQuant's `--requantify`, on by default); off: only the channels
    /// identified in a run are quantified there
    #[serde(default = "default_true")]
    pub requantify: bool,
    /// Labeling: a channel other than a run's most intense one is quantified
    /// there only when its MS1 trace over the shared peak correlates (Pearson)
    /// at least this well with the most intense channel's. Co-eluting labels
    /// rise and fall together, so a trace that does not follow is another ion
    /// or noise. 0 by default; -1 turns the check off
    #[serde(default)]
    pub min_channel_correlation: f32,
}

fn default_long_form() -> bool {
    true
}

fn default_true() -> bool {
    true
}

fn default_rt_tolerance() -> f32 {
    0.4
}

fn default_mobility_tolerance() -> f32 {
    0.05
}

fn default_min_scans() -> usize {
    3
}

fn default_min_isotopes() -> usize {
    2
}

fn default_site_probability() -> f32 {
    0.75
}

fn default_timstof_ppm() -> f32 {
    10.0
}

impl Default for LfqSettings {
    fn default() -> Self {
        Self {
            peak_scoring: PeakScoringStrategy::Hybrid,
            integration: IntegrationStrategy::Sum,
            spectral_angle: 0.70,
            ppm_tolerance: 5.0,
            mobility_pct_tolerance: 1.0,
            combine_charge_states: true,
            peptide_q_value: 0.01,
            alignment: Default::default(),
            long_form: true,
            peak_detection: Default::default(),
            rt_tolerance: default_rt_tolerance(),
            mobility_tolerance: default_mobility_tolerance(),
            min_scans: default_min_scans(),
            min_isotopes: default_min_isotopes(),
            intensity_mode: Default::default(),
            mbr: Default::default(),
            normalize: true,
            proteins: Default::default(),
            site_reports: true,
            min_site_probability: default_site_probability(),
            fragpipe_tables: true,
            msstats: false,
            timstof_ms1: Default::default(),
            timstof_ppm_tolerance: default_timstof_ppm(),
            requantify: true,
            min_channel_correlation: 0.0,
        }
    }
}

#[derive(Copy, Clone, Debug)]
pub struct PrecursorRange {
    pub rt: f32,
    pub mass_lo: f32,
    pub mass_hi: f32,
    pub mobility_lo: f32,
    pub mobility_hi: f32,
    pub charge: u8,
    pub isotope: usize,
    pub peptide: PeptideIx,
    pub file_id: usize,
    pub decoy: bool,
}

/// Create a data structure analogous to [`IndexedDatabase`] - instaed of
/// storing fragment masses binned by precursor mass, store MS1 precursors
/// binned by RT - This should enable rapid quantification as well
pub struct FeatureMap {
    pub ranges: Vec<PrecursorRange>,
    pub min_rts: Vec<f32>,
    pub bin_size: usize,
    pub settings: LfqSettings,
}

pub fn build_feature_map(
    settings: LfqSettings,
    precursor_charge: (u8, u8),
    features: &[Feature],
) -> FeatureMap {
    let map: DashMap<PeptideIx, PrecursorRange, fnv::FnvBuildHasher> = DashMap::default();
    features
        .iter()
        .filter(|feat| feat.peptide_q <= settings.peptide_q_value && feat.label == 1)
        .for_each(|feat| {
            // `features` is sorted by confidence, so just take the first entry
            if !map.contains_key(&feat.peptide_idx) {
                // let mass = if feat.isotope_error > 0.0 || feat.delta_mass >= settings.ppm_tolerance * 3.0 {
                //    feat.expmass - feat.isotope_error
                // } else {
                //     feat.calcmass
                // };
                let (mobility_lo, mobility_hi) = Tolerance::Pct(
                    -settings.mobility_pct_tolerance,
                    settings.mobility_pct_tolerance,
                )
                .bounds(feat.ims);
                map.insert(
                    feat.peptide_idx,
                    PrecursorRange {
                        rt: feat.aligned_rt,
                        mass_lo: feat.calcmass,
                        mass_hi: 0.0,
                        peptide: feat.peptide_idx,
                        charge: feat.charge,
                        isotope: 0,
                        file_id: feat.file_id,
                        mobility_lo,
                        mobility_hi,
                        decoy: false,
                    },
                );
            }
        });

    // Cartesian product of (observed RT ranges, mass) with charge and isotopes
    let mut ranges = map
        .into_par_iter()
        .flat_map_iter(|(_, range)| {
            (precursor_charge.0..=precursor_charge.1).flat_map(move |charge| {
                (0..N_ISOTOPES).flat_map(move |isotope| {
                    let mass = (range.mass_lo + isotope as f32 * NEUTRON) / charge as f32;
                    let (mass_lo, mass_hi) =
                        Tolerance::Ppm(-settings.ppm_tolerance, settings.ppm_tolerance)
                            .bounds(mass);

                    let fwd = PrecursorRange {
                        mass_lo,
                        mass_hi,
                        charge,
                        isotope,
                        decoy: false,
                        ..range
                    };

                    let (mass_lo, mass_hi) =
                        Tolerance::Ppm(-settings.ppm_tolerance, settings.ppm_tolerance)
                            .bounds(mass + 11.06);

                    let rev = PrecursorRange {
                        rt: (fwd.rt - RT_TOL * 2.0).max(0.0),
                        mass_lo,
                        mass_hi,
                        decoy: true,
                        ..fwd
                    };

                    [fwd, rev]
                })
            })
        })
        .collect::<Vec<_>>();

    // Essentially the same procedure for binning as the MS2 search engine
    // (see `database.rs` for explanation)
    ranges.par_sort_unstable_by(|a, b| a.rt.total_cmp(&b.rt));
    let min_rts = ranges
        .par_chunks_mut(16 * 1024)
        .map(|chunk| {
            // There should always be at least one item in the chunk!
            //  we know the chunk is already sorted by retention time too, so this is minimum value
            let min = chunk[0].rt;
            chunk.par_sort_unstable_by(|a, b| a.mass_lo.total_cmp(&b.mass_lo));
            min
        })
        .collect::<Vec<_>>();

    log::trace!("building feature map");
    FeatureMap {
        ranges,
        min_rts,
        bin_size: 16 * 1024,
        settings,
    }
}

struct Query<'a> {
    ranges: &'a [PrecursorRange],
    page_lo: usize,
    page_hi: usize,
    bin_size: usize,
    min_rt: f32,
    max_rt: f32,
}

impl FeatureMap {
    fn rt_slice(&self, rt: f32, rt_tol: f32) -> Query<'_> {
        let (page_lo, page_hi) = binary_search_slice(
            &self.min_rts,
            |rt, x| rt.total_cmp(x),
            rt - rt_tol,
            rt + rt_tol,
        );

        Query {
            ranges: &self.ranges,
            page_lo,
            page_hi,
            bin_size: self.bin_size,
            max_rt: rt + rt_tol,
            min_rt: rt - rt_tol,
        }
    }
}

impl FeatureMap {
    /// Run label-free quantification module
    pub fn quantify(
        &self,
        db: &IndexedDatabase,
        spectra: &[ProcessedSpectrum],
        alignments: &[Alignment],
    ) -> HashMap<(PrecursorId, bool), (Peak, Vec<f64>), fnv::FnvBuildHasher> {
        let scores: DashMap<(PrecursorId, bool), Grid, fnv::FnvBuildHasher> = DashMap::default();

        log::info!("tracing MS1 features");

        if spectra.is_empty() {
            log::warn!("no MS1 spectra found for quantification");
        } else {
            spectra.par_iter().for_each(|spectrum| {
                let rt = alignments[spectrum.file_id].transform(spectrum.scan_start_time);
                let query = self.rt_slice(rt, RT_TOL);

                let add_entry = |entry: &PrecursorRange, intensity: f32| {
                    let id = match self.settings.combine_charge_states {
                        true => PrecursorId::Combined(entry.peptide),
                        false => PrecursorId::Charged((entry.peptide, entry.charge)),
                    };

                    let mut grid = scores.entry((id, entry.decoy)).or_insert_with(|| {
                        let p = &db[entry.peptide];
                        let composition = p
                            .sequence
                            .iter()
                            .map(|r| composition(*r))
                            .sum::<Composition>();
                        let dist = crate::isotopes::peptide_isotopes(
                            composition.carbon,
                            composition.sulfur,
                        );
                        Grid::new(entry, RT_TOL, dist, alignments.len(), GRID_SIZE)
                    });

                    grid.add_entry(rt, entry.isotope, spectrum.file_id, intensity);
                };

                if spectrum.mobilities.is_empty() {
                    for (&mass, &intensity) in
                        spectrum.masses.iter().zip(spectrum.intensities.iter())
                    {
                        for entry in query.mass_lookup(mass) {
                            add_entry(entry, intensity);
                        }
                    }
                } else {
                    for ((&mass, &intensity), &mobility) in spectrum
                        .masses
                        .iter()
                        .zip(spectrum.intensities.iter())
                        .zip(spectrum.mobilities.iter())
                    {
                        for entry in query.mass_mobility_lookup(mass, mobility) {
                            add_entry(entry, intensity);
                        }
                    }
                }
            });
        }

        log::info!("integrating MS1 features");

        scores
            .into_par_iter()
            .filter_map(|(peptide_ix, mut grid)| {
                // MS1 ions have been added to any relevant grids, so we now
                // attempt to trace the peaks, find the best peak, and integrate
                // it across all of the files
                let mut traces = grid.summarize_traces();
                let (peak, data) = traces.integrate(&self.settings)?;

                Some((peptide_ix, (peak, data)))
            })
            .collect::<HashMap<_, _, _>>()
    }
}

pub struct Grid {
    rt_min: f32,
    rt_step: f32,
    files: usize,
    /// File with the most confident PSM
    reference_file_id: usize,
    /// Relative theoretical isotopic abundances
    pub distribution: [f32; N_ISOTOPES],
    /// Matrix of summed intensities for each isotopic trace in each file, divided
    /// among equally spaced retention time bins. This is a [N_FILES * N_ISOTOPES, GRID_SIZE]
    /// sized matrix.
    ///
    /// Isotopic summed intensities are arranged in consequtive rows, ordered by file. The first
    /// N_ISOTOPE rows correspond to file 0, then the following N_ISOTOPE rows correspond to file 1, etc.
    /// Indexing into the matrix is done by [(n_file * N_ISOTOPES + isotope, rt_window)]
    pub matrix: Matrix,
}

pub struct Traces {
    /// Matrix of dot(MS1 ions, Grid.distribution). This collapses our N_FILES * N_ISOTOPES rows
    /// down to just N_FILES
    pub dot_product: Matrix,
    /// Matrix of spectral angles at each retention time for each file
    pub spectral_angle: Matrix,
    /// File with the most confident PSM
    reference_file_id: usize,
    /// Aligned retention time of bin 0, and the width of a bin
    rt_min: f32,
    rt_step: f32,
    /// Each file's time warp (bins): warped bin `i` holds the file's bin `i + warp`
    warps: Vec<isize>,
    /// The integrated peak's bounds (warped bins, inclusive), set by
    /// [`Traces::integrate`]
    pub window: Option<(usize, usize)>,
}

#[derive(Clone, Debug, Default)]
pub struct Peak {
    /// Discretized retention time
    pub rt: usize,
    /// Intensity weighted normalized spectral angle
    pub spectral_angle: f64,
    /// Peak score
    pub score: f64,

    pub q_value: f32,
    /// Each run's view of the peak (`lfq_long.tsv`)
    pub files: Vec<PeakFile>,
}

/// One run's view of an integrated peak (adapted from Sage Plus, MIT). Times
/// are aligned (the runs' common scale); [`Alignment::inverse`] turns them
/// back into the run's own retention times.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct PeakFile {
    /// This run's apex inside the shared integration window
    pub apex_rt: f32,
    /// The shared integration window, in this run's (time-warped) frame
    pub start_rt: f32,
    pub end_rt: f32,
    /// Where the smoothed trace crosses half the apex height (FWHM bounds)
    pub half_start_rt: f32,
    pub half_end_rt: f32,
    /// Intensity-weighted normalized spectral angle in the window
    pub spectral_angle: f64,
    /// Extraction score, `spectral_angle * ln(1 + area)`: compared with the
    /// paired decoy's in the same run for the row-level q-value
    pub score: f64,
    /// Row-level extraction q-value (see `fdr::picked_precursor_rows`)
    pub q_value: f32,
}

impl Traces {
    /// Calculate and apply time warping factors
    fn warp(&mut self) {
        let time_warps = self.find_time_warps(&self.dot_product, 75);
        Self::apply_time_warps(&mut self.spectral_angle, &time_warps);
        Self::apply_time_warps(&mut self.dot_product, &time_warps);
        self.warps = time_warps;
    }

    /// Time warping for rows that come in groups of `group` which co-elute
    /// (a run's SILAC channels): one warp per group, found on its summed
    /// trace, so that a weak or interfered channel is not shifted onto
    /// another peak on its own
    fn warp_grouped(&mut self, group: usize) {
        if group <= 1 {
            return self.warp();
        }
        let (rows, cols) = (self.dot_product.rows, self.dot_product.cols);
        let n = rows / group;
        let mut summed = Matrix::new(vec![0.0; n * cols], n, cols);
        for row in 0..n * group {
            for (c, x) in self.dot_product.row_slice(row).iter().enumerate() {
                summed[(row / group, c)] += x;
            }
        }
        let warps = time_warps(&summed, self.reference_file_id / group, 75);
        let time_warps: Vec<isize> = (0..rows).map(|row| warps.get(row / group).copied().unwrap_or(0)).collect();
        Self::apply_time_warps(&mut self.spectral_angle, &time_warps);
        Self::apply_time_warps(&mut self.dot_product, &time_warps);
        self.warps = time_warps;
    }

    /// Each row's time warp (bins): warped bin `i` holds the row's bin `i + warp`
    pub fn warps(&self) -> &[isize] {
        &self.warps
    }

    /// This run's view of the peak integrated over `left..=right` (warped
    /// bins) around the shared apex `apex`
    fn peak_file(&self, file: usize, apex: usize, left: usize, right: usize, area: f64) -> PeakFile {
        let row = self.dot_product.row_slice(file);
        let angles = self.spectral_angle.row_slice(file);
        // this run's own apex in the window (the shared one without signal)
        let (apex, height) = (left..=right).fold((apex, 0.0f64), |(best, top), i| {
            if row[i] > top {
                (i, row[i])
            } else {
                (best, top)
            }
        });
        let warp = self.warps.get(file).copied().unwrap_or(0) as f64;
        let rt = |bin: f64| self.rt_min + ((bin + warp) as f32) * self.rt_step;

        // half-height crossings, linearly interpolated between bins
        let (mut half_lo, mut half_hi) = (apex as f64, apex as f64);
        if height > 0.0 {
            let half = height / 2.0;
            let mut i = apex;
            while i > 0 && row[i - 1] >= half {
                i -= 1;
            }
            half_lo = match i {
                0 => 0.0,
                i => (i - 1) as f64 + (half - row[i - 1]) / (row[i] - row[i - 1]),
            };
            let mut j = apex;
            while j + 1 < row.len() && row[j + 1] >= half {
                j += 1;
            }
            half_hi = match j + 1 < row.len() {
                true => j as f64 + (row[j] - half) / (row[j] - row[j + 1]),
                false => j as f64,
            };
        }

        let (weighted, summed) = (left..=right).fold((0.0, 0.0), |(w, s), i| (w + angles[i] * row[i], s + row[i]));
        let spectral_angle = if summed > 0.0 { weighted / summed } else { 0.0 };
        PeakFile {
            apex_rt: rt(apex as f64),
            start_rt: rt(left as f64),
            end_rt: rt(right as f64),
            half_start_rt: rt(half_lo),
            half_end_rt: rt(half_hi),
            spectral_angle,
            score: spectral_angle * area.max(0.0).ln_1p(),
            q_value: 1.0,
        }
    }

    /// Find time warping offsets for each file that maximize the dot product
    /// with the most intense run
    ///
    /// * Use the LC-MS run with the most confident PSM for a peptide as the reference run
    /// * For each LC-MS run, find the time warping shif that maximizes dot product
    ///   with the `reference` run
    pub fn find_time_warps(&self, matrix: &Matrix, slack: isize) -> Vec<isize> {
        time_warps(matrix, self.reference_file_id, slack)
    }

    /// Perform local Correlation Optimization Warping
    fn apply_time_warps(matrix: &mut Matrix, time_warps: &[isize]) {
        for (row, warp) in time_warps.iter().enumerate() {
            let run = matrix.row_slice_mut(row);
            let mut shifted = vec![0.0; run.len()];
            for (i, val) in shifted.iter_mut().enumerate() {
                let j = i as isize + warp;
                if j >= 0 && j < run.len() as isize {
                    *val = run[j as usize];
                }
            }
            run.copy_from_slice(&shifted);
        }
    }

    pub fn scores(&self, strategy: PeakScoringStrategy) -> (Vec<f64>, Vec<f64>) {
        let mut spectral = Vec::with_capacity(self.spectral_angle.cols);
        let mut intensity = Vec::with_capacity(self.spectral_angle.cols);
        let mut max = 0.0f64;
        for col in 0..self.spectral_angle.cols {
            let mut summed_int = 1.0;
            let mut weighted = 0.0;
            for (sa, dotp) in self.spectral_angle.col(col).zip(self.dot_product.col(col)) {
                weighted += sa * dotp;
                summed_int += dotp;
            }
            spectral.push(weighted / summed_int);
            intensity.push(summed_int);
            max = max.max(summed_int);
        }

        let center = self.spectral_angle.cols as isize / 2;
        let scores = spectral
            .iter()
            .zip(intensity.iter())
            .enumerate()
            .map(|(rt, (s, i))| match strategy {
                PeakScoringStrategy::RetentionTime => {
                    (1.0 - ((rt as isize - center).abs() as f64 / center as f64)).powf(0.33)
                }
                PeakScoringStrategy::SpectralAngle => *s,
                PeakScoringStrategy::Intensity => (*i / max).sqrt(),
                PeakScoringStrategy::Hybrid => {
                    let rt = 1.0 - ((rt as isize - center).abs() as f64 / center as f64);
                    s.powi(3) * rt.powf(0.33) * (*i / max).sqrt()
                    // s.powi(3) * (*i / max).sqrt()
                }
            })
            .collect();
        (scores, spectral)
    }

    /// Align and integrate MS1 traces across files
    ///
    /// * Calculate time warping factors for each file, aligning them so that
    ///   the correlation between them is maximized (we just do a dot product)
    /// * Locate the retention time window corresponding to the maximum average
    ///   angle observed across all of the files
    /// * Integrate all of the MS1 traces within said window, returning a vector
    ///   of length `n_files` containing the summed MS1 intensities
    pub fn integrate(&mut self, settings: &LfqSettings) -> Option<(Peak, Vec<f64>)> {
        self.warp();
        self.integrate_warped(settings)
    }

    /// [`Traces::integrate`] with rows in groups of `group` that co-elute
    /// (a run's SILAC channels) warped together ([`Traces::warp_grouped`])
    pub fn integrate_grouped(&mut self, settings: &LfqSettings, group: usize) -> Option<(Peak, Vec<f64>)> {
        self.warp_grouped(group);
        self.integrate_warped(settings)
    }

    fn integrate_warped(&mut self, settings: &LfqSettings) -> Option<(Peak, Vec<f64>)> {
        let (scores, spectral) = self.scores(settings.peak_scoring);
        let mut best = Peak::default();
        for (rt, s) in scores.iter().enumerate() {
            if *s > best.score && spectral[rt] >= settings.spectral_angle {
                best.score = *s;
                best.rt = rt;
            }
        }

        if best.score == 0.0 {
            return None;
        }

        // Inclusive boundaries contain only bins that pass both thresholds.
        let mut left = best.rt;
        let mut right = best.rt;

        let threshold = best.score * 0.50;

        // Don't let peaks extend more than one fifth of the grid to either side.
        let max_width = scores.len() / 5;
        while left > best.rt.saturating_sub(max_width)
            && scores[left - 1] >= threshold
            && spectral[left - 1] >= settings.spectral_angle
        {
            left -= 1;
        }

        while right < (scores.len() - 1).min(best.rt + max_width)
            && scores[right + 1] >= threshold
            && spectral[right + 1] >= settings.spectral_angle
        {
            right += 1;
        }

        // Actually perform integration
        let mut areas = Vec::with_capacity(self.dot_product.rows);
        for file in 0..self.dot_product.rows {
            let area = match settings.integration {
                IntegrationStrategy::Sum => self.dot_product.row_slice(file)[left..=right]
                    .iter()
                    .sum::<f64>(),
                IntegrationStrategy::Apex => self.dot_product.row_slice(file)[best.rt],
            };

            areas.push(area);
        }

        let mut summed_int = 1.0;
        let mut weighted = 0.0;
        for (sa, dotp) in self
            .spectral_angle
            .col(best.rt)
            .zip(self.dot_product.col(best.rt))
        {
            weighted += sa * dotp;
            summed_int += dotp;
        }
        best.spectral_angle = weighted / summed_int;
        best.files = areas
            .iter()
            .enumerate()
            .map(|(file, &area)| self.peak_file(file, best.rt, left, right, area))
            .collect();
        self.window = Some((left, right));
        Some((best, areas))
    }
}

/// For each row of `matrix`, the shift within `slack` bins that maximizes its
/// dot product with row `reference` (see [`Traces::find_time_warps`])
fn time_warps(matrix: &Matrix, reference: usize, slack: isize) -> Vec<isize> {
    let reference = matrix.row_slice(reference);
    let mut offsets = vec![0; matrix.rows];

    for (row, offset) in offsets.iter_mut().enumerate() {
        let run = matrix.row_slice(row);

        let mut best_offset = (0isize, 0.0);
        for offset in -slack..=slack {
            let mut dot = 0.0;
            for (i, ref_int) in reference.iter().enumerate() {
                let j = i as isize + offset;
                if j >= 0 && j < run.len() as isize {
                    dot += ref_int * run[j as usize];
                }
            }

            // Without evidence for a shift, preserve the trace. For tied
            // correlations, prefer the smallest displacement.
            if dot > best_offset.1
                || (dot == best_offset.1 && offset.abs() < best_offset.0.abs())
            {
                best_offset = (offset, dot);
            }
        }
        *offset = best_offset.0;
    }
    offsets
}

impl Grid {
    pub fn new(
        entry: &PrecursorRange,
        rt_tol: f32,
        distribution: [f32; N_ISOTOPES],
        files: usize,
        grid_size: usize,
    ) -> Grid {
        Self::centered(entry.rt, entry.file_id, rt_tol, distribution, files, grid_size)
    }

    /// A grid spanning `rt ± rt_tol` (aligned retention time), whose best
    /// identification came from `reference_file_id`
    pub fn centered(
        rt: f32,
        reference_file_id: usize,
        rt_tol: f32,
        distribution: [f32; N_ISOTOPES],
        files: usize,
        grid_size: usize,
    ) -> Grid {
        let matrix = Matrix::new(
            vec![0.0; grid_size * files * N_ISOTOPES],
            files * N_ISOTOPES,
            grid_size,
        );
        let rt_step = (rt_tol * 2.0) / (grid_size) as f32;

        Grid {
            rt_min: rt - rt_tol,
            rt_step,
            distribution,
            matrix,
            files,
            reference_file_id,
        }
    }

    /// Add a data point to the integration grid
    pub fn add_entry(&mut self, spectrum_rt: f32, isotope: usize, file_id: usize, intensity: f32) {
        let bin_lo = ((spectrum_rt - self.rt_min) / self.rt_step).floor() as usize;
        let bin_lo = bin_lo.min(self.matrix.cols - 1);
        let bin_hi = (bin_lo + 1).min(self.matrix.cols - 1);

        let bin_lo_rt = bin_lo as f32 * self.rt_step + self.rt_min;
        // what fraction [0.0, 1.0] of the way are we to the higher bin?
        let interp = (spectrum_rt - bin_lo_rt) / self.rt_step;

        self.matrix[(file_id * N_ISOTOPES + isotope, bin_lo)] +=
            ((1.0 - interp) * intensity) as f64;
        self.matrix[(file_id * N_ISOTOPES + isotope, bin_hi)] += (interp * intensity) as f64;
    }

    /// Combine individual isotopic traces across files into aligned, summed
    /// MS1 traces for each file
    ///
    /// * Perform gaussian smoothing on summed intensities
    /// * Calculate normalized spectral angle for observed isotopic distribution
    ///   relative to theoretical distribution
    pub fn summarize_traces(&mut self) -> Traces {
        let k = gaussian_kernel(0.5, K_WIDTH);

        let mut spectral_angle = Matrix::new(
            vec![0.0; self.files * self.matrix.cols],
            self.files,
            self.matrix.cols,
        );

        let mut dot_product = spectral_angle.clone();

        // square root of the summed squared relative abundances of theoretical
        // isotopic distribution
        let ss_dist = self
            .distribution
            .iter()
            .map(|&x| (x as f64).powi(2))
            .sum::<f64>()
            .sqrt();

        for file in 0..self.files {
            let mut summed_squared_intensities = vec![0.0; self.matrix.cols];
            for isotope in 0..N_ISOTOPES {
                let convolved = convolve(self.matrix.row_slice(file * N_ISOTOPES + isotope), &k);
                for (col, intensity) in convolved.iter().enumerate() {
                    spectral_angle[(file, col)] += intensity * self.distribution[isotope] as f64;
                    summed_squared_intensities[col] += intensity.powi(2);
                }
                self.matrix
                    .row_slice_mut(file * N_ISOTOPES + isotope)
                    .copy_from_slice(&convolved);
            }

            for (col, ss) in summed_squared_intensities.iter().enumerate() {
                let dot = spectral_angle[(file, col)];
                let similarity = if *ss > 0.0 {
                    dot / (ss.sqrt() * ss_dist)
                } else {
                    0.0
                };

                // Calculate the normalized spectral angle
                spectral_angle[(file, col)] =
                    1.0 - 2.0 * similarity.clamp(-1.0, 1.0).acos() / std::f64::consts::PI;
                dot_product[(file, col)] = dot;
            }
        }

        Traces {
            dot_product,
            spectral_angle,
            reference_file_id: self.reference_file_id,
            rt_min: self.rt_min,
            rt_step: self.rt_step,
            warps: vec![0; self.files],
            window: None,
        }
    }
}

/// Create a symmetrical gaussian kernel of given standard deviation and length
fn gaussian_kernel(sigma: f64, len: usize) -> Vec<f64> {
    let step = 2.0 / (len - 1) as f64;
    let constant = 1.0 / (sigma * (2.0 * std::f64::consts::PI).sqrt());

    let mut kernel = (0..len)
        .map(|i| {
            let x = i as f64 * step - 1.0;
            constant * (-0.5 * (x / sigma).powi(2)).exp()
        })
        .collect::<Vec<_>>();

    let sum = kernel.iter().sum::<f64>();
    kernel.iter_mut().for_each(|x| *x /= sum);
    kernel
}

/// Convolve a signal with a symmetrical kernel
/// - This should behave the same as `np.convolve(..., mode='same')`
fn convolve(slice: &[f64], kernel: &[f64]) -> Vec<f64> {
    // Middle index of kernel
    let n = kernel.len() - (kernel.len() / 2);

    (0..slice.len())
        .map(|idx| {
            // If idx < kernel.len(), take only some subset of the kernel (at least half)
            let k = &kernel[kernel.len().saturating_sub(n + idx)..];
            // If idx < kernel.len(), then start from 0
            let w = &slice[idx.saturating_sub(n - 1)..];
            // Dot product
            w.iter().zip(k).fold(0.0, |acc, (x, y)| acc + x * y)
        })
        .collect()
}

impl Query<'_> {
    pub fn mass_lookup(&self, mass: f32) -> impl Iterator<Item = &PrecursorRange> {
        (self.page_lo..self.page_hi).flat_map(move |page| {
            let left_idx = page * self.bin_size;
            // Last chunk not guaranted to be modulo bucket size, make sure we don't
            // accidentally go out of bounds!
            let right_idx = (left_idx + self.bin_size).min(self.ranges.len());

            // Narrow down into our region of interest, then perform another binary
            // search to further refine down to the slice of matching precursor mzs
            let slice = &self.ranges[left_idx..right_idx];

            let (inner_left, inner_right) = binary_search_slice(
                slice,
                |frag, bounds| frag.mass_lo.total_cmp(bounds),
                mass - 0.1,
                mass + 0.1,
            );

            // Finally, filter down our slice into exact matches only
            slice[inner_left..inner_right].iter().filter(move |frag| {
                frag.rt <= self.max_rt
                    && frag.rt >= self.min_rt
                    && mass >= frag.mass_lo
                    && mass <= frag.mass_hi
            })
        })
    }

    pub fn mass_mobility_lookup(
        &self,
        mass: f32,
        mobility: f32,
    ) -> impl Iterator<Item = &PrecursorRange> {
        self.mass_lookup(mass).filter(move |precursor| {
            // TODO: replace this magic number with a patameter.
            (precursor.mobility_hi >= mobility) && (precursor.mobility_lo <= mobility)
        })
    }
}

#[cfg(test)]
mod lfq_spectral_angle_nan_tests {
    #[test]
    fn lfq_perfect_isotopes_finite() {
        use crate::{
            database::PeptideIx,
            lfq::{Grid, PrecursorRange},
        };
        for carbon in 20..100 {
            let dist = crate::isotopes::peptide_isotopes(carbon, 1);
            let e = PrecursorRange {
                rt: 0.5,
                mass_lo: 0.0,
                mass_hi: 0.0,
                mobility_lo: 0.0,
                mobility_hi: 0.0,
                charge: 2,
                isotope: 0,
                peptide: PeptideIx(0),
                file_id: 0,
                decoy: false,
            };
            let mut grid = Grid::new(&e, 0.005, dist, 1, 100);
            for i in 0..3 {
                grid.add_entry(0.5, i, 0, dist[i] * 1000.0);
            }
            let mut trace = grid.summarize_traces();
            assert!(trace
                .integrate(&crate::lfq::LfqSettings::default())
                .is_some());
            assert!(
                trace
                    .spectral_angle
                    .row_slice(0)
                    .iter()
                    .all(|x| x.is_finite()),
                "NaN spectral angle for carbon={carbon}, distribution={dist:?}"
            );
        }
    }
}

#[cfg(test)]
mod alignment_integration_tests {
    use super::*;

    fn traces(rows: Vec<Vec<f64>>) -> Traces {
        let n = rows.len();
        let cols = rows[0].len();
        Traces {
            dot_product: Matrix::new(rows.into_iter().flatten().collect::<Vec<_>>(), n, cols),
            spectral_angle: Matrix::new(vec![1.0; n * cols], n, cols),
            reference_file_id: 0,
            rt_min: 0.0,
            rt_step: 0.01,
            warps: vec![0; n],
            window: None,
        }
    }

    /// Each run's apex, bounds and FWHM, in that run's own (unwarped) frame
    #[test]
    fn per_run_peak_details() {
        // a triangle peak at bin 50 (height 100, half height at 45 and 55),
        // and the same peak 10 bins later in the second run
        let triangle = |center: usize| {
            let mut row = vec![0.0; 100];
            for (i, x) in row.iter_mut().enumerate() {
                *x = (100.0 - 10.0 * (i as f64 - center as f64).abs()).max(0.0);
            }
            row
        };
        let mut t = traces(vec![triangle(50), triangle(60), vec![0.0; 100]]);
        let (peak, areas) = t.integrate(&settings()).unwrap();
        assert_eq!(peak.files.len(), 3);
        let close = |a: f32, b: f32| (a - b).abs() < 1e-4;
        let (first, second, empty) = (&peak.files[0], &peak.files[1], &peak.files[2]);
        assert!(close(first.apex_rt, 0.50) && close(second.apex_rt, 0.60), "{first:?} {second:?}");
        assert!(close(first.half_start_rt, 0.45) && close(first.half_end_rt, 0.55), "{first:?}");
        assert!(close(second.half_start_rt, 0.55) && close(second.half_end_rt, 0.65), "{second:?}");
        assert!(first.start_rt <= first.apex_rt && first.apex_rt <= first.end_rt);
        assert!(close(second.start_rt - first.start_rt, 0.10));
        assert!((first.spectral_angle - 1.0).abs() < 1e-9);
        assert!((first.score - areas[0].ln_1p()).abs() < 1e-9);
        // a run without signal: no width, no score
        assert_eq!(empty.score, 0.0);
        assert!(close(empty.half_start_rt, empty.half_end_rt));
        assert!(peak.files.iter().all(|f| f.q_value == 1.0));
    }

    fn settings() -> LfqSettings {
        LfqSettings {
            peak_scoring: PeakScoringStrategy::Intensity,
            ..Default::default()
        }
    }

    #[test]
    fn empty_reference_preserves_other_runs() {
        let mut signal = vec![0.0; 100];
        signal[50] = 100.0;
        let mut t = traces(vec![vec![0.0; 100], signal]);
        assert_eq!(t.find_time_warps(&t.dot_product, 75), vec![0, 0]);
        let (_, areas) = t
            .integrate(&settings())
            .expect("signal in the non-reference run");
        assert_eq!(areas, vec![0.0, 100.0]);
    }

    #[test]
    fn informative_reference_still_aligns_shifted_peaks() {
        let mut reference = vec![0.0; 100];
        let mut shifted = reference.clone();
        reference[50] = 100.0;
        shifted[60] = 100.0;
        let mut t = traces(vec![reference, shifted, vec![0.0; 100]]);
        assert_eq!(t.find_time_warps(&t.dot_product, 75), vec![0, 10, 0]);
        assert_eq!(t.integrate(&settings()).unwrap().1, vec![100.0, 100.0, 0.0]);
    }

    #[test]
    fn tied_correlations_prefer_smallest_shift() {
        let mut reference = vec![0.0; 100];
        let mut plateau = reference.clone();
        reference[50] = 100.0;
        plateau[48..=52].fill(100.0);
        let t = traces(vec![reference, plateau]);
        assert_eq!(t.find_time_warps(&t.dot_product, 75), vec![0, 0]);
    }

    #[test]
    fn mirrored_peaks_exclude_failing_boundary_bins() {
        for tail in [49, 51] {
            for spectral_failure in [false, true] {
                let mut row = vec![0.0; 100];
                row[50] = 100.0;
                row[tail] = if spectral_failure { 40.0 } else { 10.0 };
                let mut t = traces(vec![row]);
                if spectral_failure {
                    t.spectral_angle[(0, tail)] = 0.0;
                }
                assert_eq!(t.integrate(&settings()).unwrap().1, vec![100.0]);
            }
        }
    }

    #[test]
    fn integration_includes_passing_bins_at_both_grid_edges() {
        for (apex, neighbor) in [(0, 1), (1, 0), (98, 99), (99, 98)] {
            let mut row = vec![0.0; 100];
            row[apex] = 100.0;
            row[neighbor] = 40.0;
            let mut t = traces(vec![row]);
            assert_eq!(t.integrate(&settings()).unwrap().1, vec![140.0]);
        }
    }
}
