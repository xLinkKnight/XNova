//! A timsTOF run (Bruker `.d`, TDF) for the raw-data viewer: its tables
//! (frames, precursors, PASEF windows, metadata), heat maps binned from the
//! raw ion events, spectra, and traces (XIC, mobilogram, RT x 1/K0 slice).
//!
//! Frames are decoded with timsrust, as the search decodes them, only when a
//! view needs them, and dropped once binned. A 1 h timsTOF SCP run holds about
//! 634 million MS1 ion events: kept in memory they would take about 4 GB,
//! while decoding all of its MS1 frames takes a few seconds. The binned maps
//! are kept instead (a few MB each), so going back to a view is immediate.
//!
//! m/z is timsrust's scale (a few ppm off Bruker's calibration); 1/K0 is each
//! frame's own `TimsCalibration` model, the scale XNova's search reports.

use rayon::prelude::*;
use rusqlite::{Connection, OpenFlags};
use sage_cloudpath::tims_calibration::{self, MobilityScale};
use std::collections::{HashMap, VecDeque};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicBool, AtomicU32, AtomicU64, Ordering};
use std::sync::{Arc, Mutex};
use std::time::Instant;
use timsrust::core::{Converter, Im, Mz, ScanIndex, TofIndex};
use timsrust::tdf::{Scan2ImConverter, TdfFrameReader, Tof2MzConverter};

pub const NEUTRON: f64 = 1.003_354_8;
pub const PROTON: f64 = 1.007_276_466_6;

/// A bin that is outside the view
const SKIP: u32 = u32::MAX;
/// Binned maps kept per run
const MAPS_KEPT: usize = 32;

/// Which frames a view takes
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Level {
    Ms1,
    Ms2,
    All,
}

impl Level {
    pub fn parse(text: &str) -> Level {
        match text {
            "2" | "ms2" => Level::Ms2,
            "all" => Level::All,
            _ => Level::Ms1,
        }
    }

    pub fn takes(self, ms_level: u8) -> bool {
        match self {
            Level::Ms1 => ms_level == 1,
            Level::Ms2 => ms_level == 2,
            Level::All => true,
        }
    }
}

/// The two axes of a heat map (the third is summed over)
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Axes {
    /// x RT, y m/z
    RtMz,
    /// x RT, y 1/K0
    RtIm,
    /// x m/z, y 1/K0
    MzIm,
}

impl Axes {
    pub fn parse(text: &str) -> Axes {
        match text {
            "rt_im" => Axes::RtIm,
            "mz_im" => Axes::MzIm,
            _ => Axes::RtMz,
        }
    }
}

/// A row of the `Frames` table
#[derive(Clone, Debug)]
pub struct FrameMeta {
    pub id: usize,
    /// seconds
    pub rt: f64,
    /// 1 (MS1) or 2 (any fragment frame: PASEF, dia-PASEF, MS/MS)
    pub ms_level: u8,
    pub msms_type: i64,
    pub scans: usize,
    pub peaks: u64,
    pub summed: f64,
    pub max: f64,
}

/// A row of the `Precursors` table (DDA-PASEF)
#[derive(Clone, Debug)]
pub struct PrecursorMeta {
    pub id: usize,
    pub largest_mz: f64,
    pub mono_mz: Option<f64>,
    pub charge: Option<u8>,
    /// apex scan (fractional)
    pub scan: f64,
    pub intensity: f64,
    /// MS1 frame it was picked from
    pub parent: usize,
}

impl PrecursorMeta {
    /// Monoisotopic m/z, else the largest peak's
    pub fn mz(&self) -> f64 {
        self.mono_mz.unwrap_or(self.largest_mz)
    }
}

/// A row of `PasefFrameMsMsInfo`: where a precursor was fragmented
#[derive(Clone, Debug)]
pub struct PasefWindow {
    pub frame: usize,
    pub scan_begin: usize,
    pub scan_end: usize,
    pub isolation_mz: f64,
    pub isolation_width: f64,
    pub collision_energy: f64,
}

/// A spectrum the viewer steps through: an MS1 frame (summed over mobility)
/// or a DDA precursor's MS2 spectrum (as the search reads it)
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum SpectrumRef {
    Ms1 { frame: usize },
    Ms2 { precursor: usize },
}

/// A binned heat map: `values[iy * nx + ix]`, the brightest ion event in each
/// cell (0 for none); `iy` 0 is the lowest y
pub struct Grid {
    pub nx: usize,
    pub ny: usize,
    pub values: Vec<f32>,
    pub frames: usize,
    pub events: u64,
    pub millis: u64,
}

impl Grid {
    /// `XNG1`, nx, ny, frames (u32 little-endian), then the values (f32)
    pub fn to_bytes(&self) -> Vec<u8> {
        let mut out = Vec::with_capacity(16 + 4 * self.values.len());
        out.extend_from_slice(b"XNG1");
        for v in [self.nx as u32, self.ny as u32, self.frames as u32] {
            out.extend_from_slice(&v.to_le_bytes());
        }
        for v in &self.values {
            out.extend_from_slice(&v.to_le_bytes());
        }
        out
    }
}

/// What a heat map shows
#[derive(Clone, Debug, PartialEq)]
pub struct MapRequest {
    pub axes: Axes,
    pub level: Level,
    /// x and y ranges (RT in seconds)
    pub x: (f64, f64),
    pub y: (f64, f64),
    /// m/z x 1/K0: the RT range summed over (none: the whole run)
    pub rt: Option<(f64, f64)>,
    /// RT x m/z: the 1/K0 range summed over (none: all)
    pub im_cut: Option<(f64, f64)>,
    /// RT x 1/K0: the m/z range summed over (none: all)
    pub mz_cut: Option<(f64, f64)>,
    pub nx: usize,
    pub ny: usize,
    /// ion events below this intensity are left out
    pub floor: f32,
    /// only this precursor's PASEF frames and scans (MS2)
    pub precursor: Option<usize>,
}

/// What a trace request sums: ion events within m/z windows
#[derive(Clone, Debug)]
pub struct TraceRequest {
    /// m/z windows, each traced on its own
    pub windows: Vec<(f64, f64)>,
    pub level: Level,
    /// RT range (seconds)
    pub rt: (f64, f64),
    /// only these frames (e.g. a precursor's parent frame); none: all in `rt`
    pub frames: Option<Vec<usize>>,
    /// 1/K0 gate of the XIC and the slice (the mobilogram is not gated)
    pub im: Option<(f64, f64)>,
    /// the mobilogram's range and bins
    pub im_range: (f64, f64),
    pub im_bins: usize,
    /// the RT x 1/K0 slice's size (none: no slice)
    pub slice: Option<(usize, usize)>,
    pub floor: f32,
    pub precursor: Option<usize>,
}

/// XIC (a value per frame and window), mobilogram (per bin and window) and
/// the RT x 1/K0 slice of a trace request
pub struct Traces {
    /// seconds, one per frame summed
    pub rt: Vec<f64>,
    pub frame_ids: Vec<usize>,
    pub xic: Vec<Vec<f64>>,
    /// bin centres
    pub im: Vec<f64>,
    pub mobilogram: Vec<Vec<f64>>,
    pub slice: Option<Grid>,
    pub events: u64,
    pub millis: u64,
}

/// An opened `.d` run
pub struct Run {
    pub path: PathBuf,
    pub name: String,
    reader: TdfFrameReader,
    /// m/z of each TOF index
    mz_of_tof: Vec<f64>,
    /// 1/K0 of each scan, per calibration model
    scan_im: Vec<Vec<f64>>,
    /// each frame's model (index into `scan_im`), by place in `frames`
    frame_model: Vec<u16>,
    pub frames: Vec<FrameMeta>,
    frame_at: HashMap<usize, usize>,
    pub precursors: Vec<PrecursorMeta>,
    precursor_at: HashMap<usize, usize>,
    /// each precursor's PASEF windows
    pub windows: HashMap<usize, Vec<PasefWindow>>,
    /// MS1 frames and DDA precursors, by RT
    pub spectra: Vec<(f64, SpectrumRef)>,
    pub metadata: Vec<(String, String)>,
    pub max_scans: usize,
    pub mz_range: (f64, f64),
    pub im_range: (f64, f64),
    /// 1/K0 from `TimsCalibration` (else timsrust's linear scale)
    pub calibrated: bool,
    maps: Mutex<VecDeque<(String, Arc<Grid>)>>,
    map_generation: AtomicU64,
    trace_generation: AtomicU64,
    ms2: Mutex<Option<Arc<sage_cloudpath::tdf::TdfSpectra>>>,
}

/// The `.d` folder of a path (the folder, or a file in it)
pub fn d_folder(path: &Path) -> PathBuf {
    if path.is_file() {
        if let Some(parent) = path.parent() {
            return parent.to_path_buf();
        }
    }
    path.to_path_buf()
}

/// `(x - lo) / (hi - lo)` as one of `n` bins, or [`SKIP`]
fn bin(x: f64, lo: f64, hi: f64, n: usize) -> u32 {
    if !(x >= lo && x <= hi) || hi <= lo || n == 0 {
        return SKIP;
    }
    (((x - lo) / (hi - lo) * n as f64) as usize).min(n - 1) as u32
}

fn sql_error(e: rusqlite::Error) -> String {
    e.to_string()
}

fn has_table(con: &Connection, name: &str) -> bool {
    con.query_row("SELECT COUNT(*) FROM sqlite_master WHERE type = 'table' AND name = ?1", [name], |r| r.get::<_, i64>(0))
        .map(|n| n > 0)
        .unwrap_or(false)
}

impl Run {
    /// Open a `.d` folder: its tables, TOF and scan scales (a second or two)
    pub fn open(path: &Path) -> Result<Run, String> {
        let path = d_folder(path);
        let tdf = path.join("analysis.tdf");
        if !tdf.is_file() {
            if path.join("analysis.tsf").is_file() {
                return Err(format!(
                    "{}: a TSF run (no ion mobility); the raw-data viewer reads TDF runs only",
                    path.display()
                ));
            }
            return Err(format!("{}: not a Bruker .d folder (no analysis.tdf)", path.display()));
        }
        let name = path.file_name().map(|n| n.to_string_lossy().to_string()).unwrap_or_else(|| path.display().to_string());
        let con = Connection::open_with_flags(&tdf, OpenFlags::SQLITE_OPEN_READ_ONLY | OpenFlags::SQLITE_OPEN_NO_MUTEX)
            .map_err(|e| format!("{}: {e}", tdf.display()))?;

        let mut metadata = Vec::new();
        if has_table(&con, "GlobalMetadata") {
            let mut stmt = con.prepare("SELECT Key, Value FROM GlobalMetadata").map_err(sql_error)?;
            let rows = stmt
                .query_map([], |r| {
                    let value: rusqlite::types::Value = r.get(1)?;
                    let text = match value {
                        rusqlite::types::Value::Text(t) => t,
                        rusqlite::types::Value::Integer(i) => i.to_string(),
                        rusqlite::types::Value::Real(f) => f.to_string(),
                        _ => String::new(),
                    };
                    Ok((r.get::<_, String>(0)?, text))
                })
                .map_err(sql_error)?;
            for row in rows {
                metadata.push(row.map_err(sql_error)?);
            }
        }
        let meta = |key: &str| metadata.iter().find(|(k, _)| k == key).map(|(_, v)| v.clone());
        let meta_f64 = |key: &str| meta(key).and_then(|v| v.trim().parse::<f64>().ok());

        let mut frames = Vec::new();
        {
            let mut stmt = con
                .prepare("SELECT Id, Time, MsMsType, NumScans, NumPeaks, SummedIntensities, MaxIntensity FROM Frames ORDER BY Id")
                .map_err(sql_error)?;
            let rows = stmt
                .query_map([], |r| {
                    let msms_type: i64 = r.get(2)?;
                    Ok(FrameMeta {
                        id: r.get::<_, i64>(0)? as usize,
                        rt: r.get(1)?,
                        ms_level: if msms_type == 0 { 1 } else { 2 },
                        msms_type,
                        scans: r.get::<_, i64>(3)? as usize,
                        peaks: r.get::<_, Option<i64>>(4)?.unwrap_or(0).max(0) as u64,
                        summed: r.get::<_, Option<f64>>(5)?.unwrap_or(0.0),
                        max: r.get::<_, Option<f64>>(6)?.unwrap_or(0.0),
                    })
                })
                .map_err(sql_error)?;
            for row in rows {
                frames.push(row.map_err(sql_error)?);
            }
        }
        if frames.is_empty() {
            return Err(format!("{}: no frames", path.display()));
        }
        let frame_at: HashMap<usize, usize> = frames.iter().enumerate().map(|(i, f)| (f.id, i)).collect();

        let mut precursors = Vec::new();
        if has_table(&con, "Precursors") {
            let mut stmt = con
                .prepare("SELECT Id, LargestPeakMz, MonoisotopicMz, Charge, ScanNumber, Intensity, Parent FROM Precursors ORDER BY Id")
                .map_err(sql_error)?;
            let rows = stmt
                .query_map([], |r| {
                    Ok(PrecursorMeta {
                        id: r.get::<_, i64>(0)? as usize,
                        largest_mz: r.get::<_, Option<f64>>(1)?.unwrap_or(0.0),
                        mono_mz: r.get::<_, Option<f64>>(2)?,
                        charge: r.get::<_, Option<i64>>(3)?.filter(|&c| c > 0 && c < 256).map(|c| c as u8),
                        scan: r.get::<_, Option<f64>>(4)?.unwrap_or(0.0),
                        intensity: r.get::<_, Option<f64>>(5)?.unwrap_or(0.0),
                        parent: r.get::<_, Option<i64>>(6)?.unwrap_or(0).max(0) as usize,
                    })
                })
                .map_err(sql_error)?;
            for row in rows {
                precursors.push(row.map_err(sql_error)?);
            }
        }
        let precursor_at: HashMap<usize, usize> = precursors.iter().enumerate().map(|(i, p)| (p.id, i)).collect();

        let mut windows: HashMap<usize, Vec<PasefWindow>> = HashMap::new();
        if has_table(&con, "PasefFrameMsMsInfo") {
            let mut stmt = con
                .prepare(
                    "SELECT Frame, ScanNumBegin, ScanNumEnd, IsolationMz, IsolationWidth, CollisionEnergy, Precursor \
                     FROM PasefFrameMsMsInfo",
                )
                .map_err(sql_error)?;
            let rows = stmt
                .query_map([], |r| {
                    Ok((
                        r.get::<_, Option<i64>>(6)?,
                        PasefWindow {
                            frame: r.get::<_, i64>(0)? as usize,
                            scan_begin: r.get::<_, i64>(1)?.max(0) as usize,
                            scan_end: r.get::<_, i64>(2)?.max(0) as usize,
                            isolation_mz: r.get::<_, Option<f64>>(3)?.unwrap_or(0.0),
                            isolation_width: r.get::<_, Option<f64>>(4)?.unwrap_or(0.0),
                            collision_energy: r.get::<_, Option<f64>>(5)?.unwrap_or(0.0),
                        },
                    ))
                })
                .map_err(sql_error)?;
            for row in rows {
                let (precursor, window) = row.map_err(sql_error)?;
                if let Some(p) = precursor {
                    windows.entry(p.max(0) as usize).or_default().push(window);
                }
            }
            for list in windows.values_mut() {
                list.sort_by_key(|w| (w.frame, w.scan_begin));
            }
        }
        drop(con);

        let folder = path.to_string_lossy().to_string();
        let reader = TdfFrameReader::new(folder.as_str()).map_err(|e| format!("{}: {e}", path.display()))?;

        // the TOF scale: every index up to the digitizer's samples
        let converter = Tof2MzConverter::new(folder.as_str());
        let to_mz = |t: u32| -> f64 {
            TofIndex::try_from(t)
                .map(|t| f64::from(<Tof2MzConverter as Converter<TofIndex, Mz>>::convert(&converter, t)))
                .unwrap_or(f64::NAN)
        };
        let mz_upper = meta_f64("MzAcqRangeUpper").unwrap_or(1700.0);
        let tof_max = meta_f64("DigitizerNumSamples").map(|n| n as u32).unwrap_or_else(|| {
            u32::from(<Tof2MzConverter as Converter<Mz, TofIndex>>::convert(&converter, Mz::from(mz_upper + 100.0)))
        });
        let mz_of_tof: Vec<f64> = (0..=tof_max.max(1)).map(to_mz).collect();

        // the scan scale: each frame's calibration model, else linear
        let max_scans = frames.iter().map(|f| f.scans).max().unwrap_or(0).max(1);
        let calibration = tims_calibration::for_path(&path, MobilityScale::Calibrated);
        let mut scan_im: Vec<Vec<f64>> = Vec::new();
        let mut frame_model = vec![0u16; frames.len()];
        match &calibration {
            Some(cal) => {
                let mut index: HashMap<usize, u16> = HashMap::new();
                for (i, f) in frames.iter().enumerate() {
                    let model = cal.frame(f.id);
                    let key = model as *const _ as usize;
                    let k = *index.entry(key).or_insert_with(|| {
                        scan_im.push((0..max_scans).map(|s| model.one_over_k0(s as f64)).collect());
                        (scan_im.len() - 1) as u16
                    });
                    frame_model[i] = k;
                }
            }
            None => {
                let linear = Scan2ImConverter::new(folder.as_str());
                scan_im.push(
                    (0..max_scans)
                        .map(|s| {
                            ScanIndex::try_from(s)
                                .map(|s| f64::from(<Scan2ImConverter as Converter<ScanIndex, Im>>::convert(&linear, s)))
                                .unwrap_or(f64::NAN)
                        })
                        .collect(),
                );
            }
        }

        let mz_range = (meta_f64("MzAcqRangeLower").unwrap_or(100.0), mz_upper);
        // every scan's 1/K0 (the calibrated scale reaches a little past the
        // acquisition limits at the first and last scans)
        let im_all = scan_im.iter().flatten().copied().filter(|v| v.is_finite());
        let (im_lo, im_hi) = im_all.fold((f64::MAX, f64::MIN), |(a, b), v| (a.min(v), b.max(v)));
        let im_range = match (meta_f64("OneOverK0AcqRangeLower"), meta_f64("OneOverK0AcqRangeUpper")) {
            (Some(a), Some(b)) if b > a && im_hi > im_lo => (a.min(im_lo), b.max(im_hi)),
            (Some(a), Some(b)) if b > a => (a, b),
            _ if im_hi > im_lo => (im_lo, im_hi),
            _ => (0.6, 1.6),
        };

        // what the viewer steps through, by RT
        let mut spectra: Vec<(f64, SpectrumRef)> =
            frames.iter().filter(|f| f.ms_level == 1).map(|f| (f.rt, SpectrumRef::Ms1 { frame: f.id })).collect();
        for p in &precursors {
            let rt = windows
                .get(&p.id)
                .and_then(|ws| ws.iter().filter_map(|w| frame_at.get(&w.frame).map(|&i| frames[i].rt)).reduce(f64::min))
                .or_else(|| frame_at.get(&p.parent).map(|&i| frames[i].rt))
                .unwrap_or(0.0);
            spectra.push((rt, SpectrumRef::Ms2 { precursor: p.id }));
        }
        spectra.sort_by(|a, b| a.0.total_cmp(&b.0));

        Ok(Run {
            path,
            name,
            reader,
            mz_of_tof,
            scan_im,
            frame_model,
            frames,
            frame_at,
            precursors,
            precursor_at,
            windows,
            spectra,
            metadata,
            max_scans,
            mz_range,
            im_range,
            calibrated: calibration.is_some(),
            maps: Mutex::new(VecDeque::new()),
            map_generation: AtomicU64::new(0),
            trace_generation: AtomicU64::new(0),
            ms2: Mutex::new(None),
        })
    }

    pub fn frame(&self, id: usize) -> Option<&FrameMeta> {
        self.frame_at.get(&id).map(|&i| &self.frames[i])
    }

    pub fn precursor(&self, id: usize) -> Option<&PrecursorMeta> {
        self.precursor_at.get(&id).map(|&i| &self.precursors[i])
    }

    pub fn metadata_value(&self, key: &str) -> Option<&str> {
        self.metadata.iter().find(|(k, _)| k == key).map(|(_, v)| v.as_str())
    }

    /// 1/K0 of a (fractional) scan in a frame
    pub fn one_over_k0(&self, frame: usize, scan: f64) -> f64 {
        let ims = self.frame_at.get(&frame).map(|&i| &self.scan_im[self.frame_model[i] as usize]).unwrap_or(&self.scan_im[0]);
        if ims.is_empty() {
            return f64::NAN;
        }
        let s = scan.clamp(0.0, (ims.len() - 1) as f64);
        let (a, f) = (s.floor() as usize, s - s.floor());
        let b = (a + 1).min(ims.len() - 1);
        ims[a] + (ims[b] - ims[a]) * f
    }

    /// The scans of a frame whose 1/K0 lies in `range` (first, last)
    pub fn scans_of(&self, frame: usize, range: (f64, f64)) -> Option<(usize, usize)> {
        let ims = self.frame_at.get(&frame).map(|&i| &self.scan_im[self.frame_model[i] as usize])?;
        let inside: Vec<usize> = (0..ims.len()).filter(|&s| ims[s] >= range.0 && ims[s] <= range.1).collect();
        Some((*inside.first()?, *inside.last()?))
    }

    /// The TOF indices of an m/z window (first, last), if any
    fn tof_window(&self, lo: f64, hi: f64) -> Option<(u32, u32)> {
        let a = self.mz_of_tof.partition_point(|&m| m < lo);
        let b = self.mz_of_tof.partition_point(|&m| m <= hi);
        (b > a).then(|| (a as u32, (b - 1) as u32))
    }

    /// The precursor's frames and scan ranges (its PASEF windows)
    fn precursor_scans(&self, precursor: usize) -> HashMap<usize, (usize, usize)> {
        let mut out = HashMap::new();
        for w in self.windows.get(&precursor).into_iter().flatten() {
            let e = out.entry(w.frame).or_insert((w.scan_begin, w.scan_end));
            e.0 = e.0.min(w.scan_begin);
            e.1 = e.1.max(w.scan_end);
        }
        out
    }

    /// A heat map: the brightest ion event in each cell, and whether it was
    /// kept from before. A request made while this one runs stops it
    /// (`Err("superseded")`): the viewer only wants the latest view.
    pub fn map(&self, req: &MapRequest) -> Result<(Arc<Grid>, bool), String> {
        let key = format!("{req:?}");
        if let Ok(mut maps) = self.maps.lock() {
            if let Some(at) = maps.iter().position(|(k, _)| *k == key) {
                let entry = maps.remove(at).expect("present");
                let grid = entry.1.clone();
                maps.push_front(entry);
                return Ok((grid, true));
            }
        }
        let generation = self.map_generation.fetch_add(1, Ordering::SeqCst) + 1;
        let start = Instant::now();
        let (nx, ny) = (req.nx.clamp(8, 4096), req.ny.clamp(8, 4096));
        let rt_window = match req.axes {
            Axes::RtMz | Axes::RtIm => Some(req.x),
            Axes::MzIm => req.rt,
        };
        let precursor = req.precursor.map(|p| self.precursor_scans(p));
        let chosen: Vec<usize> = (0..self.frames.len())
            .filter(|&i| {
                let f = &self.frames[i];
                req.level.takes(f.ms_level)
                    && rt_window.is_none_or(|(a, b)| f.rt >= a && f.rt <= b)
                    && precursor.as_ref().is_none_or(|p| p.contains_key(&f.id))
            })
            .collect();
        // TOF index -> m/z bin (when m/z is an axis)
        let tof_bin: Vec<u32> = match req.axes {
            Axes::RtMz => self.mz_of_tof.iter().map(|&m| bin(m, req.y.0, req.y.1, ny)).collect(),
            Axes::MzIm => self.mz_of_tof.iter().map(|&m| bin(m, req.x.0, req.x.1, nx)).collect(),
            Axes::RtIm => Vec::new(),
        };
        // RT x 1/K0: the TOF indices of the m/z range summed over (an empty
        // range when none lies in it)
        let mz_tofs: Option<(u32, u32)> = match (req.axes, req.mz_cut) {
            (Axes::RtIm, Some((a, b))) => Some(self.tof_window(a, b).unwrap_or((1, 0))),
            _ => None,
        };
        // scan -> 1/K0 bin per model (when 1/K0 is an axis), else 0 or SKIP (the cutoff)
        let scan_bin: Vec<Vec<u32>> = self
            .scan_im
            .iter()
            .map(|ims| {
                ims.iter()
                    .map(|&im| match req.axes {
                        Axes::RtIm | Axes::MzIm => bin(im, req.y.0, req.y.1, ny),
                        Axes::RtMz => match req.im_cut {
                            Some((a, b)) if !(im >= a && im <= b) => SKIP,
                            _ => 0,
                        },
                    })
                    .collect()
            })
            .collect();
        let grid: Vec<AtomicU32> = (0..nx * ny).map(|_| AtomicU32::new(0)).collect();
        let events = AtomicU64::new(0);
        let stopped = AtomicBool::new(false);
        chosen.par_iter().for_each(|&fi| {
            if stopped.load(Ordering::Relaxed) {
                return;
            }
            if self.map_generation.load(Ordering::Relaxed) != generation {
                stopped.store(true, Ordering::Relaxed);
                return;
            }
            let meta = &self.frames[fi];
            let Ok(frame) = self.reader.get_frame(meta.id) else { return };
            let ions = frame.ions();
            let (offsets, tofs, ints) = (ions.scan_offsets(), ions.tof_indices(), ions.intensities());
            let sb = &scan_bin[self.frame_model[fi] as usize];
            let limits = precursor.as_ref().and_then(|p| p.get(&meta.id)).copied();
            let mut n = 0u64;
            match req.axes {
                Axes::RtMz | Axes::RtIm => {
                    let ix = bin(meta.rt, req.x.0, req.x.1, nx);
                    if ix == SKIP {
                        return;
                    }
                    let mut column = vec![0f32; ny];
                    for s in 0..offsets.len().saturating_sub(1) {
                        let scan_bin = sb.get(s).copied().unwrap_or(SKIP);
                        if scan_bin == SKIP || limits.is_some_and(|(a, b)| s < a || s > b) {
                            continue;
                        }
                        for i in offsets[s]..offsets[s + 1] {
                            let v = u32::from(ints[i]) as f32;
                            if v < req.floor {
                                continue;
                            }
                            let iy = if req.axes == Axes::RtMz {
                                tof_bin.get(u32::from(tofs[i]) as usize).copied().unwrap_or(SKIP)
                            } else {
                                match mz_tofs {
                                    Some((a, b)) if !(a..=b).contains(&u32::from(tofs[i])) => SKIP,
                                    _ => scan_bin,
                                }
                            };
                            if iy == SKIP {
                                continue;
                            }
                            n += 1;
                            let c = &mut column[iy as usize];
                            if v > *c {
                                *c = v;
                            }
                        }
                    }
                    for (iy, &v) in column.iter().enumerate() {
                        if v > 0.0 {
                            grid[iy * nx + ix as usize].fetch_max(v.to_bits(), Ordering::Relaxed);
                        }
                    }
                }
                Axes::MzIm => {
                    for s in 0..offsets.len().saturating_sub(1) {
                        let iy = sb.get(s).copied().unwrap_or(SKIP);
                        if iy == SKIP || limits.is_some_and(|(a, b)| s < a || s > b) {
                            continue;
                        }
                        let row = iy as usize * nx;
                        for i in offsets[s]..offsets[s + 1] {
                            let v = u32::from(ints[i]) as f32;
                            if v < req.floor {
                                continue;
                            }
                            let ix = tof_bin.get(u32::from(tofs[i]) as usize).copied().unwrap_or(SKIP);
                            if ix == SKIP {
                                continue;
                            }
                            n += 1;
                            // positive floats order as their bits: max without a lock
                            let cell = &grid[row + ix as usize];
                            let bits = v.to_bits();
                            if bits > cell.load(Ordering::Relaxed) {
                                cell.fetch_max(bits, Ordering::Relaxed);
                            }
                        }
                    }
                }
            }
            events.fetch_add(n, Ordering::Relaxed);
        });
        if stopped.load(Ordering::Relaxed) || self.map_generation.load(Ordering::SeqCst) != generation {
            return Err("superseded".into());
        }
        let grid = Arc::new(Grid {
            nx,
            ny,
            values: grid.into_iter().map(|a| f32::from_bits(a.into_inner())).collect(),
            frames: chosen.len(),
            events: events.into_inner(),
            millis: start.elapsed().as_millis() as u64,
        });
        if let Ok(mut maps) = self.maps.lock() {
            maps.push_front((key, grid.clone()));
            maps.truncate(MAPS_KEPT);
        }
        Ok((grid, false))
    }

    /// XIC, mobilogram and RT x 1/K0 slice of ion events within m/z windows.
    /// A trace request made while this one runs stops it, like [`Run::map`].
    pub fn traces(&self, req: &TraceRequest) -> Result<Traces, String> {
        let generation = self.trace_generation.fetch_add(1, Ordering::SeqCst) + 1;
        let start = Instant::now();
        let tofs: Vec<(u32, u32)> =
            req.windows.iter().map(|&(lo, hi)| self.tof_window(lo, hi).unwrap_or((1, 0))).collect();
        let (t_min, t_max) =
            tofs.iter().filter(|(a, b)| a <= b).fold((u32::MAX, 0u32), |(lo, hi), &(a, b)| (lo.min(a), hi.max(b)));
        let precursor = req.precursor.map(|p| self.precursor_scans(p));
        let mut chosen: Vec<usize> = match &req.frames {
            Some(ids) => ids.iter().filter_map(|id| self.frame_at.get(id).copied()).collect(),
            None => (0..self.frames.len())
                .filter(|&i| {
                    let f = &self.frames[i];
                    req.level.takes(f.ms_level)
                        && f.rt >= req.rt.0
                        && f.rt <= req.rt.1
                        && precursor.as_ref().is_none_or(|p| p.contains_key(&f.id))
                })
                .collect(),
        };
        chosen.sort_by(|&a, &b| self.frames[a].rt.total_cmp(&self.frames[b].rt));
        let nw = req.windows.len();
        let bins = req.im_bins.clamp(1, 4096);
        // per model: each scan's mobilogram bin, slice row, and whether the gate takes it
        let (sx, sy) = req.slice.map(|(x, y)| (x.clamp(8, 4096), y.clamp(8, 4096))).unwrap_or((0, 0));
        let per_model: Vec<Vec<(u32, u32, bool)>> = self
            .scan_im
            .iter()
            .map(|ims| {
                ims.iter()
                    .map(|&im| {
                        let gate = req.im.is_none_or(|(a, b)| im >= a && im <= b);
                        (bin(im, req.im_range.0, req.im_range.1, bins), bin(im, req.im_range.0, req.im_range.1, sy), gate)
                    })
                    .collect()
            })
            .collect();
        let slice: Vec<AtomicU32> = (0..sx * sy).map(|_| AtomicU32::new(0)).collect();
        let stopped = AtomicBool::new(false);
        let events = AtomicU64::new(0);
        let per_frame: Vec<(Vec<f64>, Vec<f64>)> = chosen
            .par_iter()
            .map(|&fi| {
                let mut xic = vec![0f64; nw];
                let mut mob = vec![0f64; nw * bins];
                if t_min > t_max || stopped.load(Ordering::Relaxed) {
                    return (xic, mob);
                }
                if self.trace_generation.load(Ordering::Relaxed) != generation {
                    stopped.store(true, Ordering::Relaxed);
                    return (xic, mob);
                }
                let meta = &self.frames[fi];
                let Ok(frame) = self.reader.get_frame(meta.id) else { return (xic, mob) };
                let ions = frame.ions();
                let (offsets, tof, ints) = (ions.scan_offsets(), ions.tof_indices(), ions.intensities());
                let model = &per_model[self.frame_model[fi] as usize];
                let limits = precursor.as_ref().and_then(|p| p.get(&meta.id)).copied();
                let ix = if sx > 0 { bin(meta.rt, req.rt.0, req.rt.1, sx) } else { SKIP };
                let mut n = 0u64;
                for s in 0..offsets.len().saturating_sub(1) {
                    let Some(&(mb, sb, gate)) = model.get(s) else { continue };
                    if limits.is_some_and(|(a, b)| s < a || s > b) {
                        continue;
                    }
                    for i in offsets[s]..offsets[s + 1] {
                        let t = u32::from(tof[i]);
                        if t < t_min || t > t_max {
                            continue;
                        }
                        let v = u32::from(ints[i]) as f32;
                        if v < req.floor {
                            continue;
                        }
                        let mut inside = false;
                        for (w, &(a, b)) in tofs.iter().enumerate() {
                            if t >= a && t <= b {
                                inside = true;
                                if gate {
                                    xic[w] += v as f64;
                                }
                                if mb != SKIP {
                                    mob[w * bins + mb as usize] += v as f64;
                                }
                            }
                        }
                        if inside {
                            n += 1;
                            if gate && ix != SKIP && sb != SKIP {
                                let cell = &slice[sb as usize * sx + ix as usize];
                                let bits = v.to_bits();
                                if bits > cell.load(Ordering::Relaxed) {
                                    cell.fetch_max(bits, Ordering::Relaxed);
                                }
                            }
                        }
                    }
                }
                events.fetch_add(n, Ordering::Relaxed);
                (xic, mob)
            })
            .collect();
        if stopped.load(Ordering::Relaxed) || self.trace_generation.load(Ordering::SeqCst) != generation {
            return Err("superseded".into());
        }
        let mut xic = vec![Vec::with_capacity(chosen.len()); nw];
        let mut mobilogram = vec![vec![0f64; bins]; nw];
        for (x, m) in &per_frame {
            for w in 0..nw {
                xic[w].push(x[w]);
                for b in 0..bins {
                    mobilogram[w][b] += m[w * bins + b];
                }
            }
        }
        let width = (req.im_range.1 - req.im_range.0) / bins as f64;
        Ok(Traces {
            rt: chosen.iter().map(|&i| self.frames[i].rt).collect(),
            frame_ids: chosen.iter().map(|&i| self.frames[i].id).collect(),
            xic,
            im: (0..bins).map(|b| req.im_range.0 + (b as f64 + 0.5) * width).collect(),
            mobilogram,
            slice: (sx > 0).then(|| Grid {
                nx: sx,
                ny: sy,
                values: slice.into_iter().map(|a| f32::from_bits(a.into_inner())).collect(),
                frames: chosen.len(),
                events: events.load(Ordering::Relaxed),
                millis: start.elapsed().as_millis() as u64,
            }),
            events: events.into_inner(),
            millis: start.elapsed().as_millis() as u64,
        })
    }

    /// A frame's ion events summed per TOF index over its scans (or a scan
    /// range), within an m/z window: (m/z, intensity), by m/z
    pub fn frame_spectrum(
        &self,
        frame: usize,
        scans: Option<(usize, usize)>,
        mz: Option<(f64, f64)>,
    ) -> Result<(Vec<f64>, Vec<f32>), String> {
        let frame = self.reader.get_frame(frame).map_err(|e| format!("frame {frame}: {e}"))?;
        let ions = frame.ions();
        let (offsets, tofs, ints) = (ions.scan_offsets(), ions.tof_indices(), ions.intensities());
        let (lo, hi) = match mz.and_then(|(a, b)| self.tof_window(a, b)) {
            Some((a, b)) => (a, b),
            None if mz.is_some() => return Ok((Vec::new(), Vec::new())),
            None => (0, u32::MAX),
        };
        let mut sum: HashMap<u32, f64> = HashMap::new();
        let mut dense = if mz.is_none() { vec![0f64; self.mz_of_tof.len()] } else { Vec::new() };
        for s in 0..offsets.len().saturating_sub(1) {
            if scans.is_some_and(|(a, b)| s < a || s > b) {
                continue;
            }
            for i in offsets[s]..offsets[s + 1] {
                let t = u32::from(tofs[i]);
                if t < lo || t > hi {
                    continue;
                }
                let v = u32::from(ints[i]) as f64;
                match dense.get_mut(t as usize) {
                    Some(d) => *d += v,
                    None => *sum.entry(t).or_default() += v,
                }
            }
        }
        let mut peaks: Vec<(u32, f64)> = sum.into_iter().collect();
        peaks.extend(dense.iter().enumerate().filter(|(_, &v)| v > 0.0).map(|(t, &v)| (t as u32, v)));
        peaks.sort_by_key(|&(t, _)| t);
        let mzs = peaks.iter().map(|&(t, _)| self.mz_of_tof.get(t as usize).copied().unwrap_or(f64::NAN)).collect();
        Ok((mzs, peaks.into_iter().map(|(_, v)| v as f32).collect()))
    }

    /// A DDA precursor's MS2 spectrum as the search reads it (timsrust's
    /// spectrum reader, XNova's default processing)
    pub fn ms2_spectrum(&self, precursor: usize) -> Result<sage_core::spectrum::RawSpectrum, String> {
        let reader = {
            let mut slot = self.ms2.lock().map_err(|e| e.to_string())?;
            if slot.is_none() {
                let opened = sage_cloudpath::tdf::TdfSpectra::open(&self.path, 0, Default::default())
                    .map_err(|e| format!("{}: {e}", self.name))?;
                *slot = Some(Arc::new(opened));
            }
            slot.clone().expect("opened")
        };
        reader.read(&[precursor]).into_iter().next().ok_or_else(|| format!("precursor {precursor}: no spectrum"))
    }

    /// The index in [`Run::spectra`] nearest an RT, of a level
    pub fn nearest_spectrum(&self, rt: f64, level: Level) -> Option<usize> {
        let take = |r: &SpectrumRef| match r {
            SpectrumRef::Ms1 { .. } => level != Level::Ms2,
            SpectrumRef::Ms2 { .. } => level != Level::Ms1,
        };
        let at = self.spectra.partition_point(|(t, _)| *t < rt);
        let after = self.spectra[at..].iter().position(|(_, r)| take(r)).map(|i| at + i);
        let before = self.spectra[..at].iter().rposition(|(_, r)| take(r));
        match (before, after) {
            (Some(b), Some(a)) => Some(if (rt - self.spectra[b].0) <= (self.spectra[a].0 - rt) { b } else { a }),
            (b, a) => b.or(a),
        }
    }
}

#[cfg(test)]
mod test {
    use super::*;

    #[test]
    fn bins() {
        assert_eq!(bin(0.0, 0.0, 10.0, 10), 0);
        assert_eq!(bin(9.99, 0.0, 10.0, 10), 9);
        assert_eq!(bin(10.0, 0.0, 10.0, 10), 9);
        assert_eq!(bin(-0.1, 0.0, 10.0, 10), SKIP);
        assert_eq!(bin(f64::NAN, 0.0, 10.0, 10), SKIP);
        assert_eq!(bin(5.0, 10.0, 0.0, 10), SKIP);
        assert_eq!(Level::parse("2"), Level::Ms2);
        assert!(Level::All.takes(1) && Level::All.takes(2) && !Level::Ms1.takes(2));
        assert_eq!(Axes::parse("mz_im"), Axes::MzIm);
    }

    /// A real run (`XNOVA_TDF`=<.d folder>): every MS1 ion event is binned
    /// once into the full RT x m/z map, as many as the `Frames` table counts
    #[test]
    #[ignore]
    fn real_run() {
        let Some(path) = std::env::var_os("XNOVA_TDF") else { return };
        let t = Instant::now();
        let run = Run::open(Path::new(&path)).unwrap();
        println!(
            "opened {} in {:.1} s: {} frames, {} precursors, scans {}, m/z {:?}, 1/K0 {:?}, calibrated {}",
            run.name,
            t.elapsed().as_secs_f64(),
            run.frames.len(),
            run.precursors.len(),
            run.max_scans,
            run.mz_range,
            run.im_range,
            run.calibrated
        );
        let ms1: u64 = run.frames.iter().filter(|f| f.ms_level == 1).map(|f| f.peaks).sum();
        let rt = (run.frames[0].rt, run.frames.last().unwrap().rt);
        let all_mz = (0.0, 1.0e6);
        let req = MapRequest {
            axes: Axes::RtMz,
            level: Level::Ms1,
            x: rt,
            y: all_mz,
            rt: None,
            im_cut: None,
            nx: 1800,
            ny: 460,
            floor: 0.0,
            precursor: None,
            mz_cut: None,
        };
        let (grid, kept) = run.map(&req).unwrap();
        assert!(!kept);
        println!("RT x m/z, MS1: {} frames, {} events in {} ms (Frames table: {ms1})", grid.frames, grid.events, grid.millis);
        assert_eq!(grid.events, ms1);
        // a second time: kept
        let again = Instant::now();
        assert!(run.map(&req).unwrap().1);
        assert!(again.elapsed().as_millis() < 50);
        for axes in [Axes::RtIm, Axes::MzIm] {
            let req = MapRequest {
                axes,
                x: if axes == Axes::MzIm { (0.0, 1.0e6) } else { rt },
                y: run.im_range,
                ..req.clone()
            };
            let (grid, _) = run.map(&req).unwrap();
            println!("{axes:?}: {} events in {} ms", grid.events, grid.millis);
            // the run's 1/K0 range holds every scan
            assert_eq!(grid.events, ms1);
        }
        // RT x 1/K0 within m/z ranges, m/z x 1/K0 within RT ranges: two
        // halves hold every ion event (none sits exactly on the split)
        let halves = |a: MapRequest, b: MapRequest| run.map(&a).unwrap().0.events + run.map(&b).unwrap().0.events;
        let rt_im = MapRequest { axes: Axes::RtIm, x: rt, y: run.im_range, ..req.clone() };
        // split between two neighbouring TOF bins
        let t = run.mz_of_tof.partition_point(|&m| m <= 650.0);
        let split = halves(
            MapRequest { mz_cut: Some((0.0, run.mz_of_tof[t - 1])), ..rt_im.clone() },
            MapRequest { mz_cut: Some((run.mz_of_tof[t], 1.0e6)), ..rt_im.clone() },
        );
        println!("RT x 1/K0, m/z below and above 650: {split} events");
        assert_eq!(split, ms1);
        let narrow = run.map(&MapRequest { mz_cut: Some((600.0, 601.0)), ..rt_im.clone() }).unwrap().0.events;
        assert!(narrow > 0 && narrow < ms1 / 100, "{narrow}");
        let mz_im = MapRequest { axes: Axes::MzIm, x: (0.0, 1.0e6), y: run.im_range, ..req.clone() };
        // split between two neighbouring frames
        let k = run.frames.partition_point(|f| f.rt <= (rt.0 + rt.1) / 2.0);
        let middle = run.frames[k - 1].rt;
        let split = halves(
            MapRequest { rt: Some((rt.0, middle)), ..mz_im.clone() },
            MapRequest { rt: Some((run.frames[k].rt, rt.1)), ..mz_im.clone() },
        );
        println!("m/z x 1/K0, RT before and after {middle:.0} s: {split} events");
        assert_eq!(split, ms1);
        // the noise floor: ion events below it are left out
        let above = |floor: f32| run.map(&MapRequest { floor, ..req.clone() }).unwrap().0.events;
        let (a100, a1000, none) = (above(100.0), above(1000.0), above(1.0e9));
        println!("noise floor 100 counts: {a100} events, 1000: {a1000}, 1e9: {none}");
        assert!(ms1 > a100 && a100 > a1000 && a1000 > 0 && none == 0);
        // a frame's summed spectrum holds every ion event's intensity
        // (Bruker's SummedIntensities is on another scale: printed only)
        for f in run.frames.iter().filter(|f| f.ms_level == 1).step_by(500) {
            let (_, ints) = run.frame_spectrum(f.id, None, None).unwrap();
            let total: f64 = ints.iter().map(|&v| v as f64).sum();
            let frame = run.reader.get_frame(f.id).unwrap();
            let decoded: f64 = frame.ions().intensities().iter().map(|&v| u32::from(v) as f64).sum();
            println!(
                "frame {}: summed {total}, Frames.SummedIntensities {} (x{:.3}), correction factor {}",
                f.id,
                f.summed,
                total / f.summed.max(1.0),
                frame.info().intensity_correction_factor()
            );
            assert!((total - decoded).abs() <= 1e-6 * decoded, "{total} vs {decoded}");
        }
        // an XIC of a precursor around its parent frame
        let p = run.precursors.iter().find(|p| p.charge.is_some() && p.intensity > 1e4).unwrap();
        let parent = run.frame(p.parent).unwrap();
        let z = p.charge.unwrap() as f64;
        let ppm = |m: f64| m * 20e-6;
        let windows = (0..4).map(|k| p.mz() + k as f64 * NEUTRON / z).map(|m| (m - ppm(m), m + ppm(m))).collect();
        let t = Instant::now();
        let traces = run
            .traces(&TraceRequest {
                windows,
                level: Level::Ms1,
                rt: (parent.rt - 60.0, parent.rt + 60.0),
                frames: None,
                im: None,
                im_range: run.im_range,
                im_bins: 400,
                slice: Some((300, 200)),
                floor: 0.0,
                precursor: None,
            })
            .unwrap();
        let peak = traces.xic[0].iter().cloned().fold(0.0, f64::max);
        println!(
            "precursor {} (m/z {:.4}, {}+): XIC over {} frames in {} ms, mono peak {peak}",
            p.id,
            p.mz(),
            z,
            traces.rt.len(),
            t.elapsed().as_millis()
        );
        assert!(peak > 0.0);
        let s = run.ms2_spectrum(p.id).unwrap();
        println!("MS2 of precursor {}: {} peaks", p.id, s.mz.len());
        assert!(!s.mz.is_empty());
    }
}
