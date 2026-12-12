use crate::database::binary_search_slice;
use crate::mass::{Tolerance, NEUTRON, PROTON};

/// A de-isotoped peak, that might have some charge state information
#[derive(PartialEq, PartialOrd, Debug, Copy, Clone)]
pub struct Deisotoped {
    pub mz: f32,
    // Cumulative intensity of all isotopic peaks in the envelope higher than this one
    pub intensity: f32,
    // Assigned charge
    pub charge: Option<u8>,
    // If `Some(idx)`, idx is the index of the parent isotopic envelope
    pub envelope: Option<usize>,
}

#[derive(Debug, Clone)]
pub struct SpectrumProcessor {
    pub take_top_n: usize,
    pub min_deisotope_mz: f32,
    pub deisotope: bool,
    /// Singly charged m/z looked up in every MS2 spectrum's raw peaks, before
    /// deisotoping and the top-N cut (a crosslinker's fixed diagnostic ions,
    /// often weaker than the peaks the scoring keeps); at most 32. The result
    /// is [`ProcessedSpectrum::markers`].
    pub markers: Vec<f32>,
    pub marker_tolerance: Tolerance,
}

#[derive(Default, Debug, Clone)]
pub struct Precursor {
    pub mz: f32,
    pub intensity: Option<f32>,
    pub charge: Option<u8>,
    // pub scan: Option<usize>,
    pub spectrum_ref: Option<String>,
    pub isolation_window: Option<Tolerance>,
    pub inverse_ion_mobility: Option<f32>,
    /// The m/z the isolation window is centred on, when the file records it
    /// apart from `mz` (Thermo's isolation target; mzML's isolation window
    /// target m/z): the instrument isolates around its chosen peak, which
    /// need not be the monoisotopic one in `mz`
    pub isolation_target: Option<f32>,
    /// Without a recorded charge: the charges its ion mobility allows, bit
    /// `z` for charge `z` (see [`crate::precursor_finder::MobilityBands`]).
    /// `None`: any charge
    pub allowed_charges: Option<u32>,
    /// The precursor's peak along the ion mobility axis, where it was
    /// measured (timsTOF DDA-PASEF, in its MS1 frames)
    pub mobility_peak: Option<MobilityPeak>,
}

/// A precursor's peak along the ion mobility axis, in 1/K0 (V·s/cm²): the
/// Gaussian fitted to it in its parent MS1 frame (timsTOF DDA-PASEF,
/// `sage_cloudpath::mobility_peaks`)
#[derive(Clone, Copy, Debug, Default, PartialEq, serde::Serialize)]
pub struct MobilityPeak {
    /// the Gaussian's centre less two sigma: 95% of the ions lie between
    /// `start` and `end`
    pub start: f32,
    /// the Gaussian's centre plus two sigma
    pub end: f32,
    /// full width at half maximum (2.355 sigma)
    pub fwhm: f32,
}

/// The collision cross section (Å²) of an ion of `mz` and `charge` at
/// `one_over_k0` (V·s/cm²): the Mason-Schamp equation with nitrogen as the
/// drift gas at 305 K, as Bruker's software converts timsTOF mobilities
pub fn ccs(one_over_k0: f64, mz: f64, charge: u8) -> f64 {
    // (3/16) (e / N0) sqrt(2 pi / k_B), in Å² for masses in Da and 1/K0 in V·s/cm²
    const MASON_SCHAMP: f64 = 18_509.863_216_340_5;
    const NITROGEN: f64 = 28.013;
    const TEMPERATURE: f64 = 305.0;
    let mass = mz * charge as f64;
    let reduced = mass * NITROGEN / (mass + NITROGEN);
    MASON_SCHAMP * charge as f64 * one_over_k0 / (reduced * TEMPERATURE).sqrt()
}

#[derive(Clone, Default, Debug)]
pub struct ProcessedSpectrum {
    /// MSn level
    pub level: u8,
    /// Scan ID
    pub id: String,
    /// File ID
    pub file_id: usize,
    /// Retention time in minutes
    pub scan_start_time: f32,
    /// Ion injection time
    pub ion_injection_time: f32,
    /// Selected ions for precursors, if `level > 1`
    pub precursors: Vec<Precursor>,
    /// MS peak masses, sorted in ascending order
    pub masses: Vec<f32>,
    /// MS peak intensities, parallel to `masses`
    pub intensities: Vec<f32>,
    /// MS peak charges, parallel to `masses`
    pub charges: Vec<u8>,
    /// Ion mobility values, parallel to `masses` for IMS spectra and empty otherwise
    pub mobilities: Vec<f32>,
    /// Total ion current
    pub total_ion_current: f32,
    /// Which of the processor's [`SpectrumProcessor::markers`] the raw MS2
    /// peaks hold: bit `j` for the `j`-th
    pub markers: u32,
    /// FAIMS compensation voltage (V) of the scan, `None` without FAIMS
    pub faims_cv: Option<f32>,
}

#[derive(Default, Debug, Clone)]
/// An unprocessed mass spectrum, as returned by a parser
/// *CRITICAL*: Users must set all fields manually, including `file_id`
pub struct RawSpectrum {
    pub file_id: usize,
    /// MSn level
    pub ms_level: u8,
    /// Spectrum identifier
    pub id: String,
    /// Vector of precursors associated with this spectrum
    pub precursors: Vec<Precursor>,
    /// Profile or Centroided data
    pub representation: Representation,
    /// Scan start time in minutes
    pub scan_start_time: f32,
    /// Ion injection time
    pub ion_injection_time: f32,
    /// Total ion current
    pub total_ion_current: f32,
    /// M/z array
    pub mz: Vec<f32>,
    /// Intensity array
    pub intensity: Vec<f32>,
    /// Mobility array
    pub mobility: Option<Vec<f32>>,
    /// FAIMS compensation voltage (V) of the scan, `None` without FAIMS
    pub faims_cv: Option<f32>,
}

impl RawSpectrum {
    /// Return a [`RawSpectrum`] with default values, but with the `file_id` field
    /// properly set
    pub fn default_with_file_id(file_id: usize) -> Self {
        Self {
            file_id,
            ..Default::default()
        }
    }
}

#[derive(Copy, Clone, Debug, PartialEq, Eq, PartialOrd, Ord, Default)]
pub enum Representation {
    #[default]
    Profile,
    Centroid,
}

/// Binary search followed by linear search to select the most intense peak within `tolerance` window
/// * `offset` - this parameter allows for a static adjustment to the lower and upper bounds of the search window.
///
/// Sage subtracts a proton (and assumes z=1) for all experimental peaks, and stores all fragments as monoisotopic
/// masses. This simplifies downstream calculations at multiple charge states, but it also subtly changes tolerance
/// bounds. For most applications this is completely OK to ignore - however, for exact similarity of TMT reporter ion
/// measurements with ProteomeDiscoverer, FragPipe, etc, we need to account for this minor difference (which has an impact
/// perhaps 0.01% of the time)
pub fn select_most_intense_peak(
    masses: &[f32],
    intensities: &[f32],
    center: f32,
    tolerance: Tolerance,
    offset: Option<f32>,
) -> Option<usize> {
    debug_assert_eq!(masses.len(), intensities.len());
    let (lo, hi) = tolerance.bounds(center);
    let (lo, hi) = (
        lo + offset.unwrap_or_default(),
        hi + offset.unwrap_or_default(),
    );

    let (i, j) = binary_search_slice(masses, |mass, query| mass.total_cmp(query), lo, hi);

    let mut best_peak = None;
    let mut max_int = 0.0;
    for idx in (i..j).filter(|&idx| masses[idx] >= lo && masses[idx] <= hi) {
        if intensities[idx] >= max_int {
            max_int = intensities[idx];
            best_peak = Some(idx);
        }
    }
    best_peak
}

// pub fn find_spectrum_by_id(
//     spectra: &[ProcessedSpectrum],
//     scan_id: usize,
// ) -> Option<&ProcessedSpectrum> {
//     // First try indexing by scan
//     if let Some(first) = spectra.get(scan_id.saturating_sub(1)) {
//         if first.scan == scan_id {
//             return Some(first);
//         }
//     }
//     // Fall back to binary search
//     let idx = spectra
//         .binary_search_by(|spec| spec.scan.cmp(&scan_id))
//         .ok()?;
//     spectra.get(idx)
// }

/// Deisotope a set of peaks by attempting to find C13 peaks under a given `ppm` tolerance
pub fn deisotope(
    mz: &[f32],
    int: &[f32],
    max_charge: u8,
    ppm: f32,
    min_mz: f32,
) -> Vec<Deisotoped> {
    let mut peaks = mz
        .iter()
        .zip(int.iter())
        .map(|(mz, int)| Deisotoped {
            mz: *mz,
            intensity: *int,
            envelope: None,
            charge: None,
        })
        .collect::<Vec<_>>();

    // Is the peak at index `i` an isotopic peak?
    for i in (0..mz.len()).rev() {
        // Two pointer approach, j is fast pointer
        let mut j = i.saturating_sub(1);
        while mz[i] - mz[j] <= NEUTRON + Tolerance::ppm_to_delta_mass(mz[i], ppm) && mz[j] >= min_mz
        {
            let delta = mz[i] - mz[j];
            let tol = Tolerance::ppm_to_delta_mass(mz[i], ppm);
            for charge in 1..=max_charge {
                let iso = NEUTRON / charge as f32;
                if (delta - iso).abs() <= tol && int[i] < int[j] {
                    // Make sure this peak isn't already part of an isotopic envelope
                    if let Some(existing) = peaks[i].charge {
                        if existing != charge {
                            continue;
                        }
                    }
                    peaks[j].intensity += peaks[i].intensity;
                    peaks[j].charge = Some(charge);
                    peaks[i].charge = Some(charge);
                    peaks[i].envelope = Some(j);
                }
            }
            j = j.saturating_sub(1);
            if j == 0 {
                break;
            }
        }
    }
    peaks
}

/// Path compression of isotopic envelope links
pub fn path_compression(peaks: &mut [Deisotoped]) {
    for idx in 0..peaks.len() {
        if let Some(parent) = peaks[idx].envelope {
            if let Some(upper) = peaks[parent].envelope {
                peaks[idx].envelope = Some(upper);
            }
            peaks[idx].intensity = 0.0;
        }
    }
}

fn retain_top_n_by_intensity(
    indices: &mut Vec<usize>,
    masses: &[f32],
    intensities: &[f32],
    n: usize,
    prefer_low_mass: bool,
) {
    debug_assert_eq!(masses.len(), intensities.len());
    if n == 0 {
        indices.clear();
        return;
    }

    if indices.len() <= n {
        return;
    }

    let keep_from = indices.len() - n;
    indices.select_nth_unstable_by(keep_from, |&a, &b| {
        intensities[a].total_cmp(&intensities[b]).then_with(|| {
            if prefer_low_mass {
                masses[b].total_cmp(&masses[a])
            } else {
                masses[a].total_cmp(&masses[b])
            }
        })
    });
    indices.drain(..keep_from);
}

fn select_columns(
    indices: Vec<usize>,
    masses: &[f32],
    intensities: &[f32],
    charges: &[u8],
) -> (Vec<f32>, Vec<f32>, Vec<u8>) {
    debug_assert_eq!(masses.len(), intensities.len());
    debug_assert_eq!(masses.len(), charges.len());

    let mut selected_masses = Vec::with_capacity(indices.len());
    let mut selected_intensities = Vec::with_capacity(indices.len());
    let mut selected_charges = Vec::with_capacity(indices.len());

    for idx in indices {
        selected_masses.push(masses[idx]);
        selected_intensities.push(intensities[idx]);
        selected_charges.push(charges[idx]);
    }

    (selected_masses, selected_intensities, selected_charges)
}

fn sort_columns_by_mass(
    masses: Vec<f32>,
    intensities: Vec<f32>,
    charges: Vec<u8>,
    mobilities: Vec<f32>,
) -> (Vec<f32>, Vec<f32>, Vec<u8>, Vec<f32>) {
    debug_assert_eq!(masses.len(), intensities.len());
    debug_assert_eq!(masses.len(), charges.len());
    debug_assert!(mobilities.is_empty() || mobilities.len() == masses.len());

    if masses.len() <= 1 {
        return (masses, intensities, charges, mobilities);
    }

    let has_mobility = !mobilities.is_empty();
    let mut order = (0..masses.len()).collect::<Vec<_>>();
    order.sort_by(|&a, &b| masses[a].total_cmp(&masses[b]));

    let mut sorted_masses = Vec::with_capacity(masses.len());
    let mut sorted_intensities = Vec::with_capacity(intensities.len());
    let mut sorted_charges = Vec::with_capacity(charges.len());
    let mut sorted_mobilities = Vec::with_capacity(mobilities.len());

    for idx in order {
        sorted_masses.push(masses[idx]);
        sorted_intensities.push(intensities[idx]);
        sorted_charges.push(charges[idx]);
        if has_mobility {
            sorted_mobilities.push(mobilities[idx]);
        }
    }

    (
        sorted_masses,
        sorted_intensities,
        sorted_charges,
        sorted_mobilities,
    )
}

impl ProcessedSpectrum {
    pub fn len(&self) -> usize {
        self.masses.len()
    }

    pub fn is_empty(&self) -> bool {
        self.masses.is_empty()
    }

    pub fn peak_mz(&self, idx: usize) -> f32 {
        self.masses[idx] / self.charges[idx] as f32 + PROTON
    }

    pub fn extract_ms1_precursor(&self) -> Option<(f32, u8)> {
        let precursor = self.precursors.first()?;
        let charge = precursor.charge?;
        let mass = (precursor.mz - PROTON) * charge as f32;
        Some((mass, charge))
    }
    pub fn in_isolation_window(&self, mz: f32) -> Option<bool> {
        let precursor = self.precursors.first()?;
        let (lo, hi) = precursor.isolation_window?.bounds(precursor.mz - PROTON);
        Some(mz >= lo && mz <= hi)
    }
}

impl SpectrumProcessor {
    /// Create a new [`SpectrumProcessor`]
    ///
    /// # Arguments
    /// * `take_top_n`: Keep only the top N most intense peaks from the spectrum
    /// * `min_fragment_mz`: Keep only fragments >= this m/z
    /// * `max_fragment_mz`: Keep only fragments <= this m/z
    /// * `deisotope`: Perform deisotoping & charge state deconvolution
    pub fn new(take_top_n: usize, deisotope: bool, min_deisotope_mz: f32) -> Self {
        Self {
            take_top_n,
            min_deisotope_mz,
            deisotope,
            markers: Vec::new(),
            marker_tolerance: Tolerance::Ppm(-20.0, 20.0),
        }
    }

    /// Also look up these singly charged m/z in each MS2 spectrum's raw peaks
    /// (at most 32; see [`SpectrumProcessor::markers`])
    pub fn with_markers(mut self, markers: Vec<f32>, tolerance: Tolerance) -> Self {
        self.markers = markers.into_iter().take(32).collect();
        self.marker_tolerance = tolerance;
        self
    }

    /// The markers among `mz`: bit `j` for the `j`-th of [`SpectrumProcessor::markers`]
    fn find_markers(&self, mz: &[f32]) -> u32 {
        let mut bits = 0u32;
        if self.markers.is_empty() {
            return bits;
        }
        let sorted = mz.windows(2).all(|w| w[0] <= w[1]);
        for (j, &marker) in self.markers.iter().enumerate() {
            let (lo, hi) = self.marker_tolerance.bounds(marker);
            let hit = if sorted {
                let start = mz.partition_point(|&x| x < lo);
                mz.get(start).is_some_and(|&x| x <= hi)
            } else {
                mz.iter().any(|&x| x >= lo && x <= hi)
            };
            if hit {
                bits |= 1 << j;
            }
        }
        bits
    }

    fn process_ms2(
        &self,
        should_deisotope: bool,
        spectrum: &RawSpectrum,
    ) -> (Vec<f32>, Vec<f32>, Vec<u8>) {
        if spectrum.representation != Representation::Centroid {
            // Panic, because there's really nothing we can do with profile data
            panic!(
                "Scan {} contains profile data! Please convert to centroid",
                spectrum.id
            );
        }

        // If there is no precursor charge from the mzML file, then deisotope fragments up to z=3
        let charge = spectrum
            .precursors
            .first()
            .and_then(|p| p.charge)
            .unwrap_or(3);

        if should_deisotope {
            let peaks = deisotope(
                &spectrum.mz,
                &spectrum.intensity,
                charge,
                10.0,
                self.min_deisotope_mz,
            );
            let mz = peaks.iter().map(|peak| peak.mz).collect::<Vec<_>>();
            let intensities = peaks.iter().map(|peak| peak.intensity).collect::<Vec<_>>();
            let charges = peaks
                .iter()
                .map(|peak| peak.charge.unwrap_or(1))
                .collect::<Vec<_>>();
            let mut indices = peaks
                .iter()
                .enumerate()
                .filter_map(|(idx, peak)| peak.envelope.is_none().then_some(idx))
                .collect::<Vec<_>>();

            retain_top_n_by_intensity(&mut indices, &mz, &intensities, self.take_top_n, true);

            let mut masses = Vec::with_capacity(indices.len());
            let mut selected_intensities = Vec::with_capacity(indices.len());
            let mut selected_charges = Vec::with_capacity(indices.len());
            for idx in indices {
                let charge = charges[idx];
                masses.push((mz[idx] - PROTON) * charge as f32);
                selected_intensities.push(intensities[idx]);
                selected_charges.push(charge);
            }

            (masses, selected_intensities, selected_charges)
        } else {
            let masses = spectrum
                .mz
                .iter()
                .map(|mz| (mz - PROTON) * 1.0)
                .collect::<Vec<_>>();
            let intensities = spectrum.intensity.clone();
            let charges = vec![1; masses.len()];
            let mut indices = (0..masses.len()).collect::<Vec<_>>();
            retain_top_n_by_intensity(&mut indices, &masses, &intensities, self.take_top_n, false);
            select_columns(indices, &masses, &intensities, &charges)
        }
    }

    pub fn process(&self, spectrum: RawSpectrum) -> ProcessedSpectrum {
        debug_assert_eq!(spectrum.mz.len(), spectrum.intensity.len());
        if let Some(mobilities) = spectrum.mobility.as_ref() {
            debug_assert_eq!(spectrum.mz.len(), mobilities.len());
        }

        let (masses, intensities, charges, mobilities) =
            if spectrum.ms_level == 1 && spectrum.mobility.is_some() {
                let raw_mobilities = spectrum.mobility.as_ref().expect("checked above");
                let masses = spectrum
                    .mz
                    .iter()
                    .map(|mass| mass - PROTON)
                    .collect::<Vec<_>>();
                let intensities = spectrum.intensity.clone();
                let charges = vec![1; masses.len()];
                let mobilities = raw_mobilities.clone();
                sort_columns_by_mass(masses, intensities, charges, mobilities)
            } else {
                let (masses, intensities, charges) = match spectrum.ms_level {
                    2 => self.process_ms2(self.deisotope, &spectrum),
                    _ => {
                        let masses = spectrum
                            .mz
                            .iter()
                            .map(|mass| (mass - PROTON) * 1.0)
                            .collect::<Vec<_>>();
                        let intensities = spectrum.intensity.clone();
                        let charges = vec![1; masses.len()];
                        (masses, intensities, charges)
                    }
                };
                sort_columns_by_mass(masses, intensities, charges, Vec::new())
            };

        let total_ion_current = intensities.iter().sum::<f32>();
        let markers = if spectrum.ms_level >= 2 { self.find_markers(&spectrum.mz) } else { 0 };

        ProcessedSpectrum {
            level: spectrum.ms_level,
            id: spectrum.id,
            file_id: spectrum.file_id,
            scan_start_time: spectrum.scan_start_time,
            ion_injection_time: spectrum.ion_injection_time,
            precursors: spectrum.precursors,
            masses,
            intensities,
            charges,
            mobilities,
            total_ion_current,
            markers,
            faims_cv: spectrum.faims_cv,
        }
    }
}

#[cfg(test)]
mod test {
    use super::*;

    /// The Mason-Schamp constant from the physical constants (CODATA 2018):
    /// CCS = (3/16) (z e / N0) sqrt(2 pi / (mu k_B T)) / K0
    #[test]
    fn ccs_follows_mason_schamp() {
        let (e, n0, kb, da) = (1.602_176_634e-19, 2.686_780_111e25, 1.380_649e-23, 1.660_539_066_60e-27);
        for (ook0, mz, z) in [(1.0, 500.0, 2u8), (0.85, 812.4, 3), (1.32, 1250.7, 4)] {
            let mass = mz * z as f64;
            let mu = mass * 28.013 / (mass + 28.013) * da;
            // 1/K0 in V·s/cm² is 1e4 times 1/K0 in V·s/m²
            let si = 3.0 / 16.0 * (z as f64 * e / n0) * (2.0 * std::f64::consts::PI / (mu * kb * 305.0)).sqrt() * ook0 * 1e4;
            let angstrom2 = si * 1e20;
            assert!((ccs(ook0, mz, z) / angstrom2 - 1.0).abs() < 1e-6, "{} {angstrom2}", ccs(ook0, mz, z));
        }
        // a doubly charged peptide of 1 kDa at 1/K0 1.0: about 406 Å²
        assert!((ccs(1.0, 500.0, 2) - 406.07).abs() < 0.01, "{}", ccs(1.0, 500.0, 2));
    }

    #[test]
    fn test_deisotope() {
        let mut mz = [
            800.9,
            800.9 + NEUTRON * 1.0,
            800.9 + NEUTRON * 2.0,
            803.4080,
            804.4108,
            805.4106,
            806.4116,
            810.0,
            812.0,
            812.0 + NEUTRON / 2.0,
        ];
        let mut int = [2., 1.5, 1., 4., 3., 2., 1., 1., 9.0, 4.5];
        let mut peaks = deisotope(&mut mz, &mut int, 2, 5.0, 800.91);

        assert_eq!(
            peaks,
            vec![
                Deisotoped {
                    mz: 800.9,
                    intensity: 2.0,
                    charge: None,
                    envelope: None,
                },
                Deisotoped {
                    mz: 800.9 + NEUTRON * 1.0,
                    intensity: 2.5,
                    charge: Some(1),
                    envelope: None,
                },
                Deisotoped {
                    mz: 800.9 + NEUTRON * 2.0,
                    intensity: 1.0,
                    charge: Some(1),
                    envelope: Some(1),
                },
                Deisotoped {
                    mz: 803.4080,
                    intensity: 10.0,
                    charge: Some(1),
                    envelope: None,
                },
                Deisotoped {
                    mz: 804.4108,
                    intensity: 6.0,
                    charge: Some(1),
                    envelope: Some(3),
                },
                Deisotoped {
                    mz: 805.4106,
                    intensity: 3.0,
                    charge: Some(1),
                    envelope: Some(4),
                },
                Deisotoped {
                    mz: 806.4116,
                    intensity: 1.0,
                    charge: Some(1),
                    envelope: Some(5),
                },
                Deisotoped {
                    mz: 810.0,
                    intensity: 1.0,
                    charge: None,
                    envelope: None,
                },
                Deisotoped {
                    mz: 812.0,
                    intensity: 13.5,
                    charge: Some(2),
                    envelope: None,
                },
                Deisotoped {
                    mz: 812.0 + NEUTRON / 2.0,
                    intensity: 4.5,
                    charge: Some(2),
                    envelope: Some(8),
                }
            ]
        );

        path_compression(&mut peaks);
        assert_eq!(
            peaks,
            vec![
                Deisotoped {
                    mz: 800.9,
                    intensity: 2.0,
                    charge: None,
                    envelope: None,
                },
                Deisotoped {
                    mz: 800.9 + NEUTRON * 1.0,
                    intensity: 2.5,
                    charge: Some(1),
                    envelope: None,
                },
                Deisotoped {
                    mz: 800.9 + NEUTRON * 2.0,
                    intensity: 0.0,
                    charge: Some(1),
                    envelope: Some(1),
                },
                Deisotoped {
                    mz: 803.4080,
                    intensity: 10.0,
                    charge: Some(1),
                    envelope: None,
                },
                Deisotoped {
                    mz: 804.4108,
                    intensity: 0.0,
                    charge: Some(1),
                    envelope: Some(3),
                },
                Deisotoped {
                    mz: 805.4106,
                    intensity: 0.0,
                    charge: Some(1),
                    envelope: Some(3),
                },
                Deisotoped {
                    mz: 806.4116,
                    intensity: 0.0,
                    charge: Some(1),
                    envelope: Some(3),
                },
                Deisotoped {
                    mz: 810.0,
                    intensity: 1.0,
                    charge: None,
                    envelope: None,
                },
                Deisotoped {
                    mz: 812.0,
                    intensity: 13.5,
                    charge: Some(2),
                    envelope: None,
                },
                Deisotoped {
                    mz: 812.0 + NEUTRON / 2.0,
                    intensity: 0.0,
                    charge: Some(2),
                    envelope: Some(8),
                }
            ]
        );
    }

    #[test]
    fn select_most_intense_peak_uses_parallel_columns() {
        let masses = vec![99.0, 100.0, 100.01, 100.02, 101.0];
        let intensities = vec![10.0, 20.0, 50.0, 30.0, 100.0];

        let idx = select_most_intense_peak(
            &masses,
            &intensities,
            100.01,
            Tolerance::Da(-0.02, 0.02),
            None,
        )
        .expect("peak in tolerance");

        assert_eq!(idx, 2);
        assert_eq!(masses[idx], 100.01);
        assert_eq!(intensities[idx], 50.0);
    }

    #[test]
    fn select_most_intense_peak_applies_offset() {
        let label = 126.127726;
        let masses = vec![label - PROTON - 0.01, label - PROTON, label - PROTON + 0.01];
        let intensities = vec![10.0, 100.0, 50.0];

        let idx = select_most_intense_peak(
            &masses,
            &intensities,
            label,
            Tolerance::Da(-0.005, 0.005),
            Some(-PROTON),
        )
        .expect("offset peak in tolerance");

        assert_eq!(idx, 1);
    }

    /// A crosslinker's fixed diagnostic ions are looked up in the raw peaks:
    /// a weak one is found though the top-N cut drops it, and MS1 spectra
    /// are not looked at
    #[test]
    fn markers_are_found_in_the_raw_peaks() {
        let processor = SpectrumProcessor::new(2, false, 0.0)
            .with_markers(vec![305.2224, 222.1489, 600.0], Tolerance::Ppm(-10.0, 10.0));
        let raw = |level: u8, mz: Vec<f32>| RawSpectrum {
            ms_level: level,
            intensity: vec![1.0, 2.0, 100.0, 90.0][..mz.len()].to_vec(),
            mz,
            representation: Representation::Centroid,
            ..RawSpectrum::default_with_file_id(0)
        };
        let s = processor.process(raw(2, vec![150.0, 305.2234, 500.0, 600.003]));
        assert_eq!(s.masses.len(), 2, "the two most intense peaks are kept");
        // M3 (3 ppm off) and 600 (5 ppm), not 222
        assert_eq!(s.markers, 0b101);
        // unsorted peaks too
        let s = processor.process(raw(2, vec![600.003, 150.0, 222.1489, 500.0]));
        assert_eq!(s.markers, 0b110);
        assert_eq!(processor.process(raw(1, vec![150.0, 305.2224])).markers, 0);
        assert_eq!(SpectrumProcessor::new(2, false, 0.0).process(raw(2, vec![305.2224])).markers, 0);
    }

    #[test]
    fn process_ms1_without_mobility_builds_empty_mobility_column() {
        let processor = SpectrumProcessor::new(10, false, 0.0);
        let spectrum = RawSpectrum {
            ms_level: 1,
            mz: vec![102.0, 100.0, 101.0],
            intensity: vec![30.0, 10.0, 20.0],
            ..RawSpectrum::default_with_file_id(7)
        };

        let processed = processor.process(spectrum);

        assert_eq!(processed.file_id, 7);
        assert_eq!(
            processed.masses,
            vec![100.0 - PROTON, 101.0 - PROTON, 102.0 - PROTON]
        );
        assert_eq!(processed.intensities, vec![10.0, 20.0, 30.0]);
        assert_eq!(processed.charges, vec![1, 1, 1]);
        assert!(processed.mobilities.is_empty());
        assert_eq!(processed.total_ion_current, 60.0);
    }

    #[test]
    fn process_ms1_with_mobility_sorts_all_columns_by_mass() {
        let processor = SpectrumProcessor::new(10, false, 0.0);
        let spectrum = RawSpectrum {
            ms_level: 1,
            mz: vec![102.0, 100.0, 101.0],
            intensity: vec![30.0, 10.0, 20.0],
            mobility: Some(vec![3.0, 1.0, 2.0]),
            ..RawSpectrum::default_with_file_id(7)
        };

        let processed = processor.process(spectrum);

        assert_eq!(
            processed.masses,
            vec![100.0 - PROTON, 101.0 - PROTON, 102.0 - PROTON]
        );
        assert_eq!(processed.intensities, vec![10.0, 20.0, 30.0]);
        assert_eq!(processed.charges, vec![1, 1, 1]);
        assert_eq!(processed.mobilities, vec![1.0, 2.0, 3.0]);
        assert_eq!(processed.masses.len(), processed.intensities.len());
        assert_eq!(processed.masses.len(), processed.charges.len());
        assert_eq!(processed.masses.len(), processed.mobilities.len());
    }

    #[test]
    fn process_keeps_the_faims_voltage() {
        let processor = SpectrumProcessor::new(10, false, 0.0);
        for level in [1, 2] {
            let spectrum = RawSpectrum {
                ms_level: level,
                representation: Representation::Centroid,
                mz: vec![100.0, 101.0],
                intensity: vec![10.0, 20.0],
                faims_cv: Some(-45.0),
                ..RawSpectrum::default_with_file_id(0)
            };
            assert_eq!(processor.process(spectrum).faims_cv, Some(-45.0));
        }
        let without = RawSpectrum { ms_level: 1, ..RawSpectrum::default_with_file_id(0) };
        assert_eq!(processor.process(without).faims_cv, None);
    }

    #[test]
    fn process_ms2_without_deisotoping_defaults_charges_to_one() {
        let processor = SpectrumProcessor::new(10, false, 0.0);
        let spectrum = RawSpectrum {
            ms_level: 2,
            representation: Representation::Centroid,
            mz: vec![102.0, 100.0, 101.0],
            intensity: vec![30.0, 10.0, 20.0],
            ..RawSpectrum::default_with_file_id(7)
        };

        let processed = processor.process(spectrum);

        assert_eq!(
            processed.masses,
            vec![100.0 - PROTON, 101.0 - PROTON, 102.0 - PROTON]
        );
        assert_eq!(processed.intensities, vec![10.0, 20.0, 30.0]);
        assert_eq!(processed.charges, vec![1, 1, 1]);
        assert_eq!(processed.peak_mz(1), 101.0);
    }

    #[test]
    fn process_ms2_with_deisotoping_tracks_reassigned_charge() {
        let processor = SpectrumProcessor::new(10, true, 0.0);
        let spectrum = RawSpectrum {
            ms_level: 2,
            representation: Representation::Centroid,
            mz: vec![812.0, 812.0 + NEUTRON / 2.0],
            intensity: vec![9.0, 4.5],
            ..RawSpectrum::default_with_file_id(7)
        };

        let processed = processor.process(spectrum);

        assert_eq!(processed.masses.len(), 1);
        assert_eq!(processed.intensities, vec![13.5]);
        assert_eq!(processed.charges, vec![2]);
        assert!((processed.masses[0] - (812.0 - PROTON) * 2.0).abs() < 0.001);
        assert!((processed.peak_mz(0) - 812.0).abs() < 0.001);
    }
}
