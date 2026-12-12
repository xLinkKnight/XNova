use rayon::prelude::*;
use sage_core::{
    mass::Tolerance,
    spectrum::{MobilityPeak, Precursor, RawSpectrum, Representation},
};
use serde::{Deserialize, Serialize};
use crate::tims_calibration::{self, MobilityCalibration, MobilityScale};
use crate::tof_calibration::{self, MzCalibration, MzScale};
use std::{cmp::Ordering, collections::HashMap, path::Path, sync::Arc};
use timsrust::core::{Converter, ScanIndex};
use timsrust::tdf::{self, MetadataReaderError, Scan2ImConverter};
use timsrust::SpectrumReader;

// Serializable settings preserve the existing Sage parameter format.
#[derive(Default, Deserialize, Serialize, Debug, Clone, Copy)]
pub struct TimsrustSpectrumConfig {
    pub spectrum_processing_params: SpectrumProcessingParams,
    pub frame_splitting_params: FrameWindowSplittingConfiguration,
}

#[derive(Deserialize, Serialize, Debug, Clone, Copy)]
pub struct SpectrumProcessingParams {
    pub smoothing_window: u32,
    pub centroiding_window: u32,
    pub calibration_tolerance: f64,
    pub calibrate: bool,
}

impl Default for SpectrumProcessingParams {
    fn default() -> Self {
        let params = tdf::SpectrumProcessingParams::default();
        Self {
            smoothing_window: params.smoothing_window,
            centroiding_window: params.centroiding_window,
            calibration_tolerance: params.calibration_tolerance,
            calibrate: params.calibrate,
        }
    }
}

#[derive(Deserialize, Serialize, Debug, Clone, Copy)]
pub enum FrameWindowSplittingConfiguration {
    Quadrupole(QuadWindowExpansionStrategy),
    Window(QuadWindowExpansionStrategy),
}

impl Default for FrameWindowSplittingConfiguration {
    fn default() -> Self {
        Self::Quadrupole(QuadWindowExpansionStrategy::Even(1))
    }
}

#[derive(Deserialize, Serialize, Debug, Clone, Copy)]
pub enum QuadWindowExpansionStrategy {
    None,
    Even(usize),
    // The legacy converter is replaced by the dataset's calibration at runtime.
    UniformMobility(
        (f64, f64),
        #[serde(deserialize_with = "ignore_legacy_converter")] Option<()>,
    ),
    UniformScan((usize, usize)),
}

impl From<TimsrustSpectrumConfig> for tdf::SpectrumReaderConfig<timsrust::ImConverter> {
    fn from(config: TimsrustSpectrumConfig) -> Self {
        let params = config.spectrum_processing_params;
        let convert = |strategy| match strategy {
            QuadWindowExpansionStrategy::None => tdf::QuadWindowExpansionStrategy::None,
            QuadWindowExpansionStrategy::Even(n) => tdf::QuadWindowExpansionStrategy::Even(n),
            QuadWindowExpansionStrategy::UniformMobility(span_step, _) => {
                tdf::QuadWindowExpansionStrategy::UniformMobility(span_step, None)
            }
            QuadWindowExpansionStrategy::UniformScan(span_step) => {
                tdf::QuadWindowExpansionStrategy::UniformScan(span_step)
            }
        };
        Self {
            spectrum_processing_params: tdf::SpectrumProcessingParams {
                smoothing_window: params.smoothing_window,
                centroiding_window: params.centroiding_window,
                calibration_tolerance: params.calibration_tolerance,
                calibrate: params.calibrate,
            },
            frame_splitting_params: match config.frame_splitting_params {
                FrameWindowSplittingConfiguration::Quadrupole(strategy) => {
                    tdf::FrameWindowSplittingConfiguration::Quadrupole(convert(strategy))
                }
                FrameWindowSplittingConfiguration::Window(strategy) => {
                    tdf::FrameWindowSplittingConfiguration::Window(convert(strategy))
                }
            },
        }
    }
}

fn ignore_legacy_converter<'de, D: serde::Deserializer<'de>>(
    deserializer: D,
) -> Result<Option<()>, D::Error> {
    serde::de::IgnoredAny::deserialize(deserializer)?;
    Ok(None)
}

pub struct TdfReader;

#[derive(Deserialize, Serialize, Debug, Clone, Copy)]
pub struct BrukerMS1CentoidingConfig {
    pub mz_ppm: f32,
    pub ims_pct: f32,
}

impl Default for BrukerMS1CentoidingConfig {
    fn default() -> Self {
        BrukerMS1CentoidingConfig {
            mz_ppm: 5.0,
            ims_pct: 3.0,
        }
    }
}

#[derive(Deserialize, Serialize, Debug, Clone, Copy)]
pub struct BrukerProcessingConfig {
    // each part may be left out (e.g. only `ion_mobility_scale` given)
    #[serde(default)]
    pub ms2: TimsrustSpectrumConfig,
    #[serde(default)]
    pub ms1: BrukerMS1CentoidingConfig,
    /// 1/K0 from each frame's TimsCalibration (default), or timsrust's linear scale
    #[serde(default)]
    pub ion_mobility_scale: MobilityScale,
    /// m/z from each frame's MzCalibration at its temperatures (default), or
    /// timsrust's linear scale ([`crate::tof_calibration`])
    #[serde(default)]
    pub mz_scale: MzScale,
    /// Measure each DDA-PASEF precursor's peak along 1/K0 in its parent MS1
    /// frame ([`crate::mobility_peaks`]: the results' start, end and FWHM).
    /// On by default; it decodes the MS1 frames, a few seconds per run.
    #[serde(default = "yes")]
    pub mobility_peaks: bool,
}

impl Default for BrukerProcessingConfig {
    fn default() -> Self {
        Self {
            ms2: Default::default(),
            ms1: Default::default(),
            ion_mobility_scale: Default::default(),
            mz_scale: Default::default(),
            mobility_peaks: true,
        }
    }
}

fn yes() -> bool {
    true
}

/// Each DDA precursor's peak along 1/K0 ([`crate::mobility_peaks`]), by
/// precursor id; `None` when the run has none (DIA) or they cannot be read
fn measure_mobility_peaks(
    path: &Path,
    calibration: Option<&MobilityCalibration>,
    mz: &MzCalibration,
) -> Option<HashMap<usize, MobilityPeak>> {
    let start = std::time::Instant::now();
    let name = path.file_name().unwrap_or(path.as_os_str()).to_string_lossy();
    match crate::mobility_peaks::measure(path, calibration, mz, &crate::mobility_peaks::Settings::default()) {
        Ok(measured) if !measured.is_empty() => {
            let total = measured.len();
            let peaks: HashMap<usize, MobilityPeak> =
                measured.into_iter().filter_map(|(id, m)| Some((id, m.peak?))).collect();
            log::info!(
                "{name}: ion mobility peaks of {} of {total} precursors in {:.1} s",
                peaks.len(),
                start.elapsed().as_secs_f64()
            );
            Some(peaks)
        }
        Ok(_) => None,
        Err(e) => {
            log::warn!("{name}: ion mobility peaks not measured ({e})");
            None
        }
    }
}

/// The run's m/z scale ([`tof_calibration::for_path`]); an error when not
/// even timsrust's scale can be read from its metadata
fn mz_calibration(path: &Path, scale: MzScale) -> Result<Arc<MzCalibration>, timsrust::TimsRustError> {
    tof_calibration::for_path(path, scale).ok_or_else(|| {
        MetadataReaderError::KeyNotFound("the m/z scale (MzAcqRangeLower, MzAcqRangeUpper, DigitizerNumSamples)".into())
            .into()
    })
}

impl TdfReader {
    pub fn parse(
        &self,
        path_name: impl AsRef<Path>,
        file_id: usize,
        config: BrukerProcessingConfig,
        requires_ms1: bool,
    ) -> Result<Vec<RawSpectrum>, timsrust::TimsRustError> {
        let path = timsrust::TimsTofPath::new(path_name.as_ref().to_string_lossy().as_ref())?;
        let spectrum_reader = SpectrumReader::build()
            .with_path(path)
            .with_config(config.ms2.into())
            .finalize()?;
        let calibration = tims_calibration::for_path(path_name.as_ref(), config.ion_mobility_scale);
        let mz = mz_calibration(path_name.as_ref(), config.mz_scale)?;
        if mz.is_calibrated() {
            let (lo, hi) = mz.linear_offset_ppm();
            log::info!(
                "{}: m/z on the instrument's TOF calibration (timsrust's linear scale is {lo:+.1} to {hi:+.1} ppm off it)",
                path_name.as_ref().file_name().unwrap_or(path_name.as_ref().as_os_str()).to_string_lossy()
            );
        }
        let peaks = config
            .mobility_peaks
            .then(|| measure_mobility_peaks(path_name.as_ref(), calibration.as_deref(), &mz))
            .flatten();
        let mut spectra = self.read_msn_spectra(file_id, &spectrum_reader, calibration.as_deref(), &mz, peaks.as_ref())?;
        if requires_ms1 {
            let ms1s = self.read_ms1_spectra(&path_name, file_id, config.ms1, calibration.as_deref(), &mz)?;
            spectra.extend(ms1s);
        }

        Ok(spectra)
    }

    /// Only the MS2 spectra with these ids (see [`TdfSpectra::read`])
    pub fn read_ids(
        &self,
        path_name: impl AsRef<Path>,
        file_id: usize,
        config: BrukerProcessingConfig,
        ids: &[usize],
    ) -> Result<Vec<RawSpectrum>, timsrust::TimsRustError> {
        Ok(TdfSpectra::open(path_name, file_id, config)?.read(ids))
    }

    fn read_ms1_spectra(
        &self,
        path_name: impl AsRef<Path>,
        file_id: usize,
        config: BrukerMS1CentoidingConfig,
        calibration: Option<&MobilityCalibration>,
        mz_calibration: &MzCalibration,
    ) -> Result<Vec<RawSpectrum>, timsrust::TimsRustError> {
        let start = std::time::Instant::now();
        let path = path_name.as_ref().to_string_lossy();
        let frame_reader = timsrust::tdf::TdfFrameReader::new(path.as_ref())?;
        let ims_converter = Scan2ImConverter::new(path.as_ref());
        let tol_ppm = config.mz_ppm;
        let im_tol_pct = config.ims_pct;

        let ms1_spectra: Vec<RawSpectrum> = frame_reader
            .parallel_filter(|f| f.info().ms_level() == timsrust::core::MSLevel::MS1)
            .map_init(
                || PeakBuffer::with_capacity(2 * MAX_PEAKS),
                |buffer, frame| match frame {
                    Ok(frame) => {
                        buffer.clear();
                        // each scan's 1/K0: the frame's calibration, else the linear scale
                        let model = calibration.map(|c| *c.frame(frame.index()));
                        let one_over_k0 = |scan: usize| match &model {
                            Some(model) => model.one_over_k0(scan as f64) as f32,
                            None => f64::from(
                                ims_converter.convert(ScanIndex::try_from(scan).expect("scan index out of range")),
                            ) as f32,
                        };
                        let mz_model = *mz_calibration.frame(frame.index());
                        let mz_of = |tof: u32| mz_model.mz(tof as f64) as f32;
                        buffer.with_frame(&frame, &one_over_k0, &mz_of);

                        // Squash the mobility dimension
                        let (mz, (intensity, mobility)): (Vec<f32>, (Vec<f32>, Vec<f32>)) =
                            buffer.fastcentroid_frame(tol_ppm, im_tol_pct);

                        let scan_start_time = frame.info().rt_in_seconds() as f32 / 60.0;
                        let ion_injection_time = 100.0; // This is made up, in theory we can read
                                                        // if from the tdf file
                        let total_ion_current = intensity.iter().sum::<f32>();
                        let id = frame.index().to_string();

                        let spec = RawSpectrum {
                            file_id,
                            precursors: vec![],
                            representation: Representation::Centroid,
                            scan_start_time,
                            ion_injection_time,
                            mz,
                            ms_level: 1,
                            id,
                            intensity,
                            total_ion_current,
                            mobility: Some(mobility),
                            faims_cv: None,
                        };
                        Some(spec)
                    }
                    Err(x) => {
                        log::error!("error parsing spectrum: {:?}", x);
                        None
                    }
                },
            )
            .flatten()
            .collect();
        log::info!(
            "read {} ms1 spectra in {:#?}",
            ms1_spectra.len(),
            start.elapsed()
        );
        Ok(ms1_spectra)
    }

    fn read_msn_spectra(
        &self,
        file_id: usize,
        spectrum_reader: &SpectrumReader,
        calibration: Option<&MobilityCalibration>,
        mz: &MzCalibration,
        peaks: Option<&HashMap<usize, MobilityPeak>>,
    ) -> Result<Vec<RawSpectrum>, timsrust::TimsRustError> {
        Ok(spectrum_reader
            .par_iter()
            .filter_map(|spectrum| spectrum.ok())
            .filter_map(|spectrum| Self::parse_spectrum(file_id, &spectrum, calibration, mz, peaks))
            .collect())
    }

    /// The precursor's 1/K0: with a calibration, a DDA precursor's parent
    /// frame model at its fractional scan (other precursors, e.g. DIA windows:
    /// the model of most frames at their scan); else timsrust's linear value
    fn precursor_mobility(
        precursor: &timsrust::core::Precursor,
        calibration: Option<&MobilityCalibration>,
    ) -> f32 {
        let linear = f64::from(precursor.im());
        let Some(calibration) = calibration else { return linear as f32 };
        calibration
            .precursor(precursor.index(), usize::from(precursor.frame_index()))
            .unwrap_or_else(|| calibration.dominant().one_over_k0(usize::from(precursor.scan_index()) as f64))
            as f32
    }

    /// `mz`: the run's m/z scale (timsrust's m/z are on its linear scale);
    /// `peaks`: the precursors' peaks along 1/K0, by precursor id
    fn parse_spectrum(
        file_id: usize,
        spectrum: &timsrust::core::Spectrum<timsrust::core::Mz>,
        calibration: Option<&MobilityCalibration>,
        mz_calibration: &MzCalibration,
        peaks: Option<&HashMap<usize, MobilityPeak>>,
    ) -> Option<RawSpectrum> {
        let dda_precursor = spectrum.precursor().as_ref()?;
        let window = spectrum.isolation_window();
        let mz = f64::from(dda_precursor.mz());
        // timsrust 0.6 uses zero when MonoisotopicMz is NULL in the TDF.
        // Such precursors still have a measured quadrupole isolation center,
        // which timsControl puts on their largest isotope peak.
        let mz = if mz.is_finite() && mz > 0.0 { mz } else { f64::from(window.center()) };

        let precursor = Precursor {
            mz: mz as f32,
            charge: dda_precursor
                .charge()
                .and_then(|x| u8::try_from(i8::from(x)).ok()),
            intensity: dda_precursor.intensity().map(|x| x as f32),
            spectrum_ref: Option::from(dda_precursor.frame_index().to_string()),
            inverse_ion_mobility: Some(Self::precursor_mobility(dda_precursor, calibration)),
            isolation_window: Some(Tolerance::Da(
                (f64::from(window.lower()) - mz) as f32,
                (f64::from(window.upper()) - mz) as f32,
            )),
            isolation_target: Some(((f64::from(window.lower()) + f64::from(window.upper())) / 2.0) as f32),
            allowed_charges: None,
            mobility_peak: peaks.and_then(|p| p.get(&dda_precursor.index()).copied()),
        };

        Some(RawSpectrum {
            file_id,
            precursors: vec![precursor],
            representation: Representation::Centroid,
            scan_start_time: f64::from(dda_precursor.rt()) as f32 / 60.0,
            ion_injection_time: f64::from(dda_precursor.rt()) as f32,
            total_ion_current: 0.0,
            // the fragments: timsrust's TOF scale undone, onto the frame's calibration
            mz: {
                let frame = usize::from(dda_precursor.frame_index());
                spectrum
                    .mz_values()
                    .iter()
                    .map(|&x| mz_calibration.from_linear(frame, f64::from(x)) as f32)
                    .collect()
            },
            ms_level: 2,
            id: spectrum.index().to_string(),
            intensity: spectrum.intensities().iter().map(|&x| x as f32).collect(),
            mobility: None,
            faims_cv: None,
        })
    }
}

/// A Bruker run opened to read MS2 spectra by id, without decoding the
/// rest of the run. Each spectrum is read exactly as [`TdfReader::parse`]
/// reads it: the bulk read also gets every spectrum on its own, by index.
pub struct TdfSpectra {
    reader: SpectrumReader,
    file_id: usize,
    calibration: Option<Arc<MobilityCalibration>>,
    mz: Arc<MzCalibration>,
}

impl TdfSpectra {
    pub fn open(
        path_name: impl AsRef<Path>,
        file_id: usize,
        config: BrukerProcessingConfig,
    ) -> Result<Self, timsrust::TimsRustError> {
        let path = timsrust::TimsTofPath::new(path_name.as_ref().to_string_lossy().as_ref())?;
        let reader = SpectrumReader::build()
            .with_path(path)
            .with_config(config.ms2.into())
            .finalize()?;
        let calibration = tims_calibration::for_path(path_name.as_ref(), config.ion_mobility_scale);
        let mz = mz_calibration(path_name.as_ref(), config.mz_scale)?;
        Ok(TdfSpectra { reader, file_id, calibration, mz })
    }

    /// The spectra with these ids (Sage's spectrum ids: the TDF precursor
    /// ids); ids that are not in the run are left out
    pub fn read(&self, ids: &[usize]) -> Vec<RawSpectrum> {
        let n = self.reader.len();
        // DDA precursor ids run 1, 2, ...: spectrum `id` is at index id - 1
        let direct: Vec<Result<RawSpectrum, usize>> = ids
            .par_iter()
            .map(|&id| {
                id.checked_sub(1)
                    .filter(|&i| i < n)
                    .and_then(|i| self.reader.get(i).ok())
                    .filter(|s| s.index() == id)
                    .and_then(|s| TdfReader::parse_spectrum(self.file_id, &s, self.calibration.as_deref(), &self.mz, None))
                    .ok_or(id)
            })
            .collect();
        let mut spectra = Vec::with_capacity(ids.len());
        let mut missing = std::collections::HashSet::new();
        for r in direct {
            match r {
                Ok(s) => spectra.push(s),
                Err(id) => {
                    missing.insert(id);
                }
            }
        }
        // ids numbered otherwise (or not in the run): look through the whole run
        if !missing.is_empty() {
            spectra.extend(
                self.reader
                    .par_iter()
                    .filter_map(|s| s.ok())
                    .filter(|s| missing.contains(&s.index()))
                    .filter_map(|s| TdfReader::parse_spectrum(self.file_id, &s, self.calibration.as_deref(), &self.mz, None))
                    .collect::<Vec<_>>(),
            );
        }
        spectra
    }
}

#[derive(Clone, Copy)]
struct ImsPeak {
    mz: f32,
    intensity: f32,
    im: f32,
}
const MAX_PEAKS: usize = 10_000;

/// Buffer that gets re-used on each thread to store the intermediates
/// of the centroiding for a single frame.
#[derive(Clone)]
struct PeakBuffer {
    peaks: Vec<ImsPeak>,
    order: Vec<usize>,
    agg_buff: Vec<ImsPeak>,
}

impl PeakBuffer {
    fn with_capacity(capacity: usize) -> Self {
        Self {
            peaks: Vec::with_capacity(capacity),
            order: Vec::with_capacity(capacity),
            agg_buff: Vec::with_capacity(MAX_PEAKS),
        }
    }

    fn with_frame(
        &mut self,
        frame: &timsrust::core::Frame,
        one_over_k0: &dyn Fn(usize) -> f32,
        mz_of: &dyn Fn(u32) -> f32,
    ) {
        let expect_len = frame.ions().tof_indices().len();
        self.expand_to_capacity(expect_len);

        let mz_iter = frame
            .ions()
            .tof_indices()
            .iter()
            .map(|&x| mz_of(u32::from(x)));
        let intensities_iter = frame
            .ions()
            .intensities()
            .iter()
            .map(|&x| u32::from(x) as f32);
        let imss_iter = Self::expand_mobility_iter(frame.ions().scan_offsets(), one_over_k0);

        let peak_iter = mz_iter
            .zip(intensities_iter)
            .zip(imss_iter)
            .map(|((mz, intensity), im)| ImsPeak { mz, intensity, im });
        self.peaks.extend(peak_iter);
        assert_eq!(self.peaks.len(), expect_len);

        // sort by mz ... bc binary searching on the mz space
        // for neighbors is the fastest way to find neighbors that I have tried.
        self.peaks.sort_by(|a, b| a.mz.partial_cmp(&b.mz).unwrap());

        // The "order" is sorted by intensity
        // This will be used later during the centroiding (for details check that implementation)
        self.order.extend(0..self.len());
        self.order.sort_unstable_by(|&a, &b| {
            self.peaks[b]
                .intensity
                .partial_cmp(&self.peaks[a].intensity)
                .unwrap_or(Ordering::Equal)
        });
    }

    fn clear(&mut self) {
        self.peaks.clear();
        self.order.clear();
        self.agg_buff.clear();
    }

    fn expand_to_capacity(&mut self, capacity: usize) {
        if capacity <= self.len() {
            return;
        }
        let diff = capacity - self.len();
        // Grow by whatever is the largest 20% of the current capacity
        // or the difference.
        let diff = diff.max(self.len() / 5);

        self.peaks.reserve(diff);
        self.order.reserve(diff);
        self.agg_buff.reserve(capacity);
    }

    fn len(&self) -> usize {
        self.peaks.len()
    }

    /// Expand the scan offset slice to mobilities.
    ///
    /// The scan offsets is in essence a run-length
    /// encoded vector of scan numbers that can be converter to the 1/k0
    /// values.
    ///
    /// Essentially ... the slice [0,4,5,5], would expand to
    /// [0,0,0,0,1]; 0 to 4 have index 0, 4 to 5 have index 1, 5 to 5 would
    /// have index 2 but its empty!
    ///
    /// Then this index is converted to 1/K0 by `one_over_k0`.
    ///
    /// ... This should problably be implemented and exposed in timsrust.
    fn expand_mobility_iter<'a>(
        scan_offsets: &'a [usize],
        one_over_k0: &'a dyn Fn(usize) -> f32,
    ) -> impl Iterator<Item = f32> + 'a {
        let ims_iter = scan_offsets
            .windows(2)
            .enumerate()
            .filter_map(|(i, w)| {
                let num = w[1] - w[0];
                if num == 0 {
                    return None;
                }
                let lo = w[0];
                let hi = w[1];

                let im = one_over_k0(i);
                Some((im, lo, hi))
            })
            .flat_map(|(im, lo, hi)| (lo..hi).map(move |_| im));
        ims_iter
    }

    /// Centroiding of the IM-containing spectra
    ///
    /// This is a very rudimentary centroiding algorithm but... it seems to work well.
    /// It iterativelty goes over the peaks in decreasing intensity order and
    /// accumulates the intensity of the peaks surrounding the peak. (sort of
    /// like the first pass in dbscan).
    ///
    /// The preserved mobility and mz are the ones from the apex peak.
    /// A more complex version where the weighted mean is preserved is possible
    /// but I have seen only marginal gains and a lot more complexity + time.
    ///
    /// This dramatically reduces the number of peaks in the spectra
    /// which saves a ton of memory and time when doing LFQ, since we
    /// iterate over each peak.
    fn fastcentroid_frame(
        &mut self,
        mz_tol_ppm: f32,
        im_tol_pct: f32,
    ) -> (Vec<f32>, (Vec<f32>, Vec<f32>)) {
        // Make sure the array is mz sorted ... I should delete
        // this assertions once I am confident of the implementation.
        // but tbh, its not that slow and its simple.
        assert!(
            self.peaks.windows(2).all(|x| x[0].mz <= x[1].mz),
            "mz_array is not sorted"
        );
        assert!(self.agg_buff.is_empty(), "agg_buff is not empty");

        let mut global_num_included = 0;

        let utol = mz_tol_ppm / 1e6;
        let im_tol = im_tol_pct / 100.0;

        for &idx in &self.order {
            if self.peaks[idx].intensity <= 0.0 {
                continue;
            }
            if self.agg_buff.len() > MAX_PEAKS {
                let curr_loc_int = self.peaks[idx].intensity;
                // once per MS1 frame: trace, or a verbose log drowns in it
                if curr_loc_int > 200.0 {
                    log::trace!(
                        "Reached limit of the agg buffer at index {}/{} curr int={}",
                        idx,
                        self.len(),
                        curr_loc_int
                    );
                }
                break;
            }

            let mz = self.peaks[idx].mz;
            let im = self.peaks[idx].im;
            let da_tol = mz * utol;
            let left_e = mz - da_tol;
            let right_e = mz + da_tol;

            let ss_start = self.peaks.partition_point(|&x| x.mz < left_e);
            let ss_end = self.peaks.partition_point(|&x| x.mz <= right_e);

            let abs_im_tol = im * im_tol;
            let left_im = im - abs_im_tol;
            let right_im = im + abs_im_tol;

            let mut curr_intensity = 0.0;

            let mut num_includable = 0;
            for i in ss_start..ss_end {
                let im_i = self.peaks[i].im;
                if (self.peaks[i].intensity > 0.0) && im_i >= left_im && im_i <= right_im {
                    curr_intensity += self.peaks[i].intensity;
                    self.peaks[i].intensity = -1.0;
                    num_includable += 1;
                }
            }

            assert!(num_includable > 0, "At least 'itself' should be included");

            self.agg_buff.push(ImsPeak {
                mz,
                intensity: curr_intensity,
                im,
            });
            global_num_included += num_includable;

            if global_num_included == self.len() {
                log::trace!("All peaks were included in the centroiding");
                break;
            }
        }

        self.agg_buff
            .sort_unstable_by(|a, b| a.mz.partial_cmp(&b.mz).unwrap());
        // println!("Centroiding: Start len: {}; end len: {};", arr_len, result.len());
        // Ultra data is usually start: 40k end 10k,
        // HT2 data is usually start 400k end 40k, limiting to 10k
        // rarely leaves peaks with intensity > 200 ... ive never seen
        // it happen. -JSP 2025-Jan

        self.agg_buff
            .drain(..)
            .map(|x| (x.mz, (x.intensity, x.im)))
            .unzip()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use timsrust::core::{FrameIndex, Im, IsolationWindow, Mz, Rt, Spectrum};

    #[test]
    fn missing_monoisotopic_mz_uses_isolation_center() {
        let precursor = timsrust::core::Precursor::new(
            Mz::from(0.0),
            Im::from(1.2),
            Rt::from(120.0),
            ScanIndex::try_from(0usize).unwrap(),
            None,
            Some(1000.0),
            1,
            FrameIndex::try_from(7usize).unwrap(),
        );
        let spectrum = Spectrum::new(
            vec![10.0],
            1,
            Some(precursor),
            vec![Mz::from(100.0)],
            IsolationWindow::new_from_center(Mz::from(924.0), Mz::from(3.0), 30.0),
        );
        let raw = TdfReader::parse_spectrum(0, &spectrum, None, &MzCalibration::identity(), None).unwrap();
        assert_eq!(raw.precursors[0].mz, 924.0);
        assert_eq!(raw.precursors[0].charge, None);
        assert!(matches!(
            raw.precursors[0].isolation_window,
            Some(Tolerance::Da(-1.5, 1.5))
        ));
    }

    /// A configuration may give only the mobility scale
    #[test]
    fn partial_bruker_config() {
        let config: BrukerProcessingConfig =
            serde_json::from_value(serde_json::json!({"ion_mobility_scale": "linear"})).unwrap();
        assert_eq!(config.ion_mobility_scale, MobilityScale::Linear);
        assert_eq!(config.mz_scale, MzScale::Calibrated);
        assert_eq!(config.ms1.mz_ppm, BrukerMS1CentoidingConfig::default().mz_ppm);
        let config: BrukerProcessingConfig = serde_json::from_value(serde_json::json!({})).unwrap();
        assert_eq!(config.ion_mobility_scale, MobilityScale::Calibrated);
        assert_eq!(config.mz_scale, MzScale::Calibrated);
        let config: BrukerProcessingConfig = serde_json::from_value(serde_json::json!({"mz_scale": "linear"})).unwrap();
        assert_eq!(config.mz_scale, MzScale::Linear);
        assert_eq!(config.ion_mobility_scale, MobilityScale::Calibrated);
    }

    #[test]
    fn skips_spectra_without_precursors() {
        let spectrum = Spectrum::new(vec![], 0, None, vec![], IsolationWindow::default());
        assert!(TdfReader::parse_spectrum(0, &spectrum, None, &MzCalibration::identity(), None).is_none());
    }

    #[test]
    fn legacy_processing_config_roundtrips() {
        use timsrust::tdf::{
            FrameWindowSplittingConfiguration as F, QuadWindowExpansionStrategy as Q,
        };
        for container in ["Quadrupole", "Window"] {
            for strategy in [
                serde_json::json!("None"),
                serde_json::json!({"Even": 3}),
                serde_json::json!({"UniformScan": [20, 10]}),
                serde_json::json!({"UniformMobility": [[0.1, 0.05], null]}),
            ] {
                let mut json = serde_json::to_value(BrukerProcessingConfig::default()).unwrap();
                json["ms2"]["spectrum_processing_params"] = serde_json::json!({
                    "smoothing_window": 3, "centroiding_window": 5,
                    "calibration_tolerance": 0.2, "calibrate": true,
                });
                json["ms2"]["frame_splitting_params"] = serde_json::json!({container: strategy});
                let config: BrukerProcessingConfig = serde_json::from_value(json.clone()).unwrap();
                assert_eq!(serde_json::to_value(config).unwrap(), json);
                let mapped: timsrust::tdf::SpectrumReaderConfig<timsrust::ImConverter> =
                    config.ms2.into();
                assert_eq!(mapped.spectrum_processing_params.smoothing_window, 3);
                assert_eq!(mapped.spectrum_processing_params.centroiding_window, 5);
                assert_eq!(mapped.spectrum_processing_params.calibration_tolerance, 0.2);
                assert!(mapped.spectrum_processing_params.calibrate);
                let mapped_strategy = match (container, mapped.frame_splitting_params) {
                    ("Quadrupole", F::Quadrupole(s)) | ("Window", F::Window(s)) => s,
                    _ => panic!("changed splitting mode"),
                };
                match mapped_strategy {
                    Q::None => assert_eq!(strategy, serde_json::json!("None")),
                    Q::Even(n) => assert_eq!(n, 3),
                    Q::UniformScan(pair) => assert_eq!(pair, (20, 10)),
                    Q::UniformMobility(pair, converter) => {
                        assert_eq!(pair, (0.1, 0.05));
                        assert!(converter.is_none());
                    }
                }
            }
        }
    }
}

/// Time each step of reading Bruker .d folders, one after another, and of
/// processing their spectra as a cleavable-crosslinker search does (top 300
/// peaks, deisotoped), on `XNOVA_READ_THREADS` threads (default 16):
/// `XNOVA_READ_TIMING=<a.d>;<b.d>;... cargo test --release -p sage-cloudpath read_timing -- --ignored --nocapture`
///
/// Listing one file several times shows how reading slows down within a
/// process: on Windows, a 1.9 GB timsTOF file read in 2.0, 5.6, 9.0 and
/// 11.3 s on 16 threads, and in 9.2 s every time on one thread.
#[cfg(test)]
mod read_timing {
    use super::*;

    #[test]
    #[ignore]
    fn read_timing() {
        let list = std::env::var("XNOVA_READ_TIMING").expect("set XNOVA_READ_TIMING");
        let config = BrukerProcessingConfig::default();
        let threads: usize = std::env::var("XNOVA_READ_THREADS").ok().and_then(|t| t.parse().ok()).unwrap_or(16);
        let pool = rayon::ThreadPoolBuilder::new().num_threads(threads).build().unwrap();
        let sp = sage_core::spectrum::SpectrumProcessor::new(300, true, 0.0);
        println!("file\topen_s\tcalibration_s\tmsn_s\tread_s\tprocess_s\tspectra\tpeaks\tmax_peaks\tover_2000\tGB");
        for (file_id, path_name) in list.split(';').filter(|p| !p.trim().is_empty()).enumerate() {
            let size: u64 = std::fs::read_dir(path_name)
                .map(|d| d.filter_map(|e| e.ok()?.metadata().ok()).map(|m| m.len()).sum())
                .unwrap_or(0);
            let t0 = std::time::Instant::now();
            let path = timsrust::TimsTofPath::new(path_name).unwrap();
            let reader = SpectrumReader::build().with_path(path).with_config(config.ms2.into()).finalize().unwrap();
            let t1 = std::time::Instant::now();
            let calibration = tims_calibration::for_path(path_name.as_ref(), config.ion_mobility_scale);
            let mz = mz_calibration(path_name.as_ref(), config.mz_scale).unwrap();
            let t2 = std::time::Instant::now();
            let spectra = pool.install(|| TdfReader.read_msn_spectra(file_id, &reader, calibration.as_deref(), &mz, None)).unwrap();
            let t3 = std::time::Instant::now();
            let n = spectra.len();
            let peaks: usize = spectra.iter().map(|s| s.mz.len()).sum();
            let max_peaks = spectra.iter().map(|s| s.mz.len()).max().unwrap_or(0);
            let over_2000 = spectra.iter().filter(|s| s.mz.len() > 2000).count();
            let processed: Vec<_> = pool.install(|| spectra.into_par_iter().map(|s| sp.process(s)).collect());
            let t4 = std::time::Instant::now();
            drop(processed);
            let name = std::path::Path::new(path_name).file_name().unwrap().to_string_lossy().to_string();
            println!(
                "{name}\t{:.1}\t{:.1}\t{:.1}\t{:.1}\t{:.1}\t{n}\t{peaks}\t{max_peaks}\t{over_2000}\t{:.2}",
                (t1 - t0).as_secs_f64(),
                (t2 - t1).as_secs_f64(),
                (t3 - t2).as_secs_f64(),
                (t3 - t0).as_secs_f64(),
                (t4 - t3).as_secs_f64(),
                size as f64 / 1e9
            );
        }
    }
}
