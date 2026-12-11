//! timsTOF m/z from the instrument's own TOF calibration.
//!
//! timsrust 0.6 (without Bruker's SDK) puts TOF index 0 at
//! `MzAcqRangeLower` (less 5 for otofControl), the last index
//! (`DigitizerNumSamples`) at `MzAcqRangeUpper` (plus 5), and interpolates
//! linearly in sqrt(m/z) between them. On recent acquisitions that is a few
//! ppm off (a 2025 timsTOF SCP run: +9.5 ppm at m/z 150 to -6 ppm at 1500).
//! On older ones it can be far off: a 2018 timsTOF Pro run (otofControl 5.1,
//! PRIDE PXD014777) starts its TOF axis at m/z 94.76 rather than 95 and has a
//! calibration with second-order terms, so timsrust's m/z are +1,780 ppm off
//! at m/z 150, +355 ppm at 700 and -40 ppm at 1700. Fragments then hardly
//! match, and MS1 signal is looked for in the wrong place.
//!
//! Bruker's software instead uses each frame's `MzCalibration` row
//! (`Frames.MzCalibration`) at the frame's temperatures (`Frames.T1`, `T2`).
//! For TOF index `i` the flight time is
//! `t = DigitizerDelay + DigitizerTimebase * i` (ns), and
//!
//! ```text
//! t   = C0 + 1e6 * sqrt(M / C1) + C2 * M,       M = m/z + C4
//! m/z = m/z * (1 - 1e-6 * (dC1 * (T1 - T1cal) + dC2 * (T2 - T2cal)))
//! ```
//!
//! (the first solved for m/z as a quadratic in sqrt(M); `T1cal`, `T2cal`
//! are the row's own T1 and T2, the temperatures at calibration).
//!
//! How this was established (2026-12-10; `diagnose_mz` below):
//! - Each `analysis.tdf` keeps its calibrant points in `CalibrationInfo`
//!   (`MeasuredTimesOfFlight` and `MassesCorrectedCalibration`, doubles).
//!   The model reproduces them to 0.002 ppm or better for a 2018 timsTOF Pro
//!   (calibration mode 4: C2 and C4 set, both polarities), 2019 timsTOF Pro
//!   and 2025 timsTOF SCP runs (mode 1: C2 = C4 = 0).
//! - The MGF Bruker DataAnalysis 5.1 wrote for the 2018 run: 11,371 fragment
//!   peaks agree with the model to +0.69 ppm at every m/z from 100 to 1800,
//!   which is dC1 * dT1 (27 ppm/K * 0.026 K), the temperature term.
//! - timsControl's own precursor m/z (`Precursors.LargestPeakMz`) against the
//!   apex in the parent MS1 frame, model without the temperature term: on a
//!   2019 timsTOF Pro run the residuals regress on dT1 and dT2 with slopes
//!   73.7 and -3.78 ppm/K (the row: dC1 77, dC2 -3.7), intercept 0.005 ppm;
//!   on a 2025 run they are +2.1 ppm = 20 ppm/K * 0.105 K.
//!
//! C3 is 0 in every file seen, so its term is unknown: a row with C3 != 0,
//! or with another ModelType, is not used (timsrust's scale, with a warning).

use rusqlite::{Connection, OpenFlags};
use serde::{Deserialize, Serialize};
use std::collections::HashMap;
use std::path::Path;
use std::sync::Arc;

/// Which TOF-to-m/z scale timsTOF spectra are read on
#[derive(Deserialize, Serialize, Debug, Clone, Copy, Default, PartialEq, Eq)]
#[serde(rename_all = "snake_case")]
pub enum MzScale {
    /// Each frame's `MzCalibration` at its temperatures, as Bruker's software
    #[default]
    Calibrated,
    /// timsrust's straight line between the acquisition limits (XNova 2.5
    /// and earlier)
    Linear,
}

/// TOF index to m/z, for one frame
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct TofModel {
    /// flight time at TOF index 0 (ns)
    delay: f64,
    /// ns per TOF index
    timebase: f64,
    c0: f64,
    /// 1e6 / sqrt(C1)
    k: f64,
    c2: f64,
    c4: f64,
    /// the temperature correction, a factor on m/z
    scale: f64,
}

impl TofModel {
    /// timsrust's scale, `sqrt(m/z) = a + b * index`, as a model
    fn linear(a: f64, b: f64) -> Self {
        TofModel { delay: a, timebase: b, c0: 0.0, k: 1.0, c2: 0.0, c4: 0.0, scale: 1.0 }
    }

    /// m/z of a (fractional) TOF index
    pub fn mz(&self, tof: f64) -> f64 {
        let t = self.delay + self.timebase * tof;
        let c = self.c0 - t;
        // the root of C2 s^2 + k s + c = 0, s = sqrt(M), without cancellation
        let d = (self.k * self.k - 4.0 * self.c2 * c).sqrt();
        let s = -2.0 * c / (self.k + d);
        (s * s - self.c4) * self.scale
    }

    /// The (fractional) TOF index of an m/z
    pub fn tof(&self, mz: f64) -> f64 {
        let m = mz / self.scale + self.c4;
        let t = self.c0 + self.k * m.sqrt() + self.c2 * m;
        (t - self.delay) / self.timebase
    }
}

/// One `MzCalibration` row
#[derive(Clone, Copy, Debug, PartialEq)]
struct Row {
    id: i64,
    model_type: i64,
    timebase: f64,
    delay: f64,
    t1: Option<f64>,
    t2: Option<f64>,
    dc1: f64,
    dc2: f64,
    c: [f64; 5],
}

impl Row {
    /// Why XNova cannot use the row, if it cannot
    fn unusable(&self) -> Option<String> {
        if self.model_type != 1 {
            Some(format!("MzCalibration {} uses ModelType {}", self.id, self.model_type))
        } else if self.c[3] != 0.0 {
            Some(format!("MzCalibration {} has a C3 term", self.id))
        } else if !(self.c[1] > 0.0 && self.timebase > 0.0 && self.c.iter().all(|c| c.is_finite())) {
            Some(format!("MzCalibration {} is not a valid calibration", self.id))
        } else {
            None
        }
    }

    /// The model at a frame's temperatures (none known: the calibration's own)
    fn model(&self, t1: Option<f64>, t2: Option<f64>) -> TofModel {
        let delta = |at: Option<f64>, cal: Option<f64>| match (at, cal) {
            (Some(at), Some(cal)) if at.is_finite() && cal.is_finite() => at - cal,
            _ => 0.0,
        };
        TofModel {
            delay: self.delay,
            timebase: self.timebase,
            c0: self.c[0],
            k: 1e6 / self.c[1].sqrt(),
            c2: self.c[2],
            c4: self.c[4],
            scale: 1.0 - 1e-6 * (self.dc1 * delta(t1, self.t1) + self.dc2 * delta(t2, self.t2)),
        }
    }
}

/// The TOF-to-m/z models of one acquisition: each frame's, and timsrust's
/// scale (to undo it on spectra timsrust has converted)
#[derive(Debug, Clone)]
pub struct MzCalibration {
    /// by `Frames.Id`
    frames: Vec<Option<TofModel>>,
    /// the model of most frames, at their median temperatures: frames
    /// without a model, and values without a frame
    dominant: TofModel,
    linear: TofModel,
    calibrated: bool,
    /// m/z range acquired (`MzAcqRangeLower` / `Upper`)
    range: (f64, f64),
}

fn open(tdf: &Path) -> Result<Connection, String> {
    Connection::open_with_flags(tdf, OpenFlags::SQLITE_OPEN_READ_ONLY | OpenFlags::SQLITE_OPEN_NO_MUTEX)
        .map_err(|e| e.to_string())
}

fn sql(e: rusqlite::Error) -> String {
    e.to_string()
}

fn columns(con: &Connection, table: &str) -> Result<Vec<String>, String> {
    let mut stmt = con.prepare(&format!("PRAGMA table_info({table})")).map_err(sql)?;
    let names = stmt.query_map([], |r| r.get::<_, String>(1)).map_err(sql)?.collect::<Result<Vec<_>, _>>().map_err(sql)?;
    Ok(names)
}

fn metadata(con: &Connection) -> Result<HashMap<String, String>, String> {
    let mut stmt = con.prepare("SELECT Key, Value FROM GlobalMetadata").map_err(sql)?;
    let rows = stmt
        .query_map([], |r| Ok((r.get::<_, String>(0)?, r.get::<_, Option<String>>(1)?.unwrap_or_default())))
        .map_err(sql)?
        .collect::<Result<HashMap<_, _>, _>>()
        .map_err(sql)?;
    Ok(rows)
}

/// timsrust's TOF scale for these metadata, computed as timsrust 0.6 does
/// (`UncalibratedTof2MzConverter::from_boundaries`, bit for bit)
fn linear_scale(meta: &HashMap<String, String>) -> Result<TofModel, String> {
    let value = |key: &str| -> Result<f64, String> {
        meta.get(key).ok_or(format!("no {key}"))?.trim().parse::<f64>().map_err(|_| format!("{key} is not a number"))
    };
    let (mut lo, mut hi) = (value("MzAcqRangeLower")?, value("MzAcqRangeUpper")?);
    if meta.get("AcquisitionSoftware").map(String::as_str) == Some("Bruker otofControl") {
        lo -= 5.0;
        hi += 5.0;
    }
    let samples: u32 = meta
        .get("DigitizerNumSamples")
        .ok_or("no DigitizerNumSamples")?
        .trim()
        .parse()
        .map_err(|_| "DigitizerNumSamples is not a number")?;
    let a = lo.sqrt();
    let b = (hi.sqrt() - a) / samples as f64;
    Ok(TofModel::linear(a, b))
}

impl MzCalibration {
    /// Read the calibration of a `.d` folder (or of a file inside it)
    pub fn read(path: &Path) -> Result<Self, String> {
        let tdf = crate::tims_calibration::analysis_tdf(path).ok_or("no analysis.tdf")?;
        let con = open(&tdf)?;
        let meta = metadata(&con)?;
        let linear = linear_scale(&meta)?;
        let range = Self::range_of(&meta);

        let cols = columns(&con, "MzCalibration")?;
        if cols.is_empty() {
            return Err("no MzCalibration table".into());
        }
        let col = |name: &str| if cols.iter().any(|c| c == name) { name.to_string() } else { "NULL".to_string() };
        let query = format!(
            "SELECT Id, ModelType, DigitizerTimebase, DigitizerDelay, {}, {}, {}, {}, C0, C1, C2, {}, {} FROM MzCalibration",
            col("T1"),
            col("T2"),
            col("dC1"),
            col("dC2"),
            col("C3"),
            col("C4")
        );
        let mut stmt = con.prepare(&query).map_err(sql)?;
        let rows: Vec<Row> = stmt
            .query_map([], |r| {
                Ok(Row {
                    id: r.get(0)?,
                    model_type: r.get(1)?,
                    timebase: r.get(2)?,
                    delay: r.get(3)?,
                    t1: r.get(4)?,
                    t2: r.get(5)?,
                    dc1: r.get::<_, Option<f64>>(6)?.unwrap_or(0.0),
                    dc2: r.get::<_, Option<f64>>(7)?.unwrap_or(0.0),
                    c: [
                        r.get(8)?,
                        r.get(9)?,
                        r.get(10)?,
                        r.get::<_, Option<f64>>(11)?.unwrap_or(0.0),
                        r.get::<_, Option<f64>>(12)?.unwrap_or(0.0),
                    ],
                })
            })
            .map_err(sql)?
            .collect::<Result<_, _>>()
            .map_err(sql)?;
        let rows: HashMap<i64, Row> = rows.into_iter().map(|r| (r.id, r)).collect();

        let fcols = columns(&con, "Frames")?;
        let fcol = |name: &str| if fcols.iter().any(|c| c == name) { name.to_string() } else { "NULL".to_string() };
        let mut stmt = con
            .prepare(&format!("SELECT Id, MzCalibration, {}, {} FROM Frames", fcol("T1"), fcol("T2")))
            .map_err(sql)?;
        let frames: Vec<(usize, i64, Option<f64>, Option<f64>)> = stmt
            .query_map([], |r| Ok((r.get::<_, i64>(0)?.max(0) as usize, r.get(1)?, r.get(2)?, r.get(3)?)))
            .map_err(sql)?
            .collect::<Result<_, _>>()
            .map_err(sql)?;
        if frames.is_empty() {
            return Err("no frames".into());
        }

        let mut models = vec![None; frames.iter().map(|f| f.0).max().unwrap_or(0) + 1];
        let mut uses: HashMap<i64, Vec<(f64, f64)>> = HashMap::new();
        for &(frame, id, t1, t2) in &frames {
            let row = rows.get(&id).ok_or(format!("frame {frame} references missing MzCalibration {id}"))?;
            if let Some(why) = row.unusable() {
                return Err(why);
            }
            models[frame] = Some(row.model(t1, t2));
            uses.entry(id).or_default().push((t1.unwrap_or(f64::NAN), t2.unwrap_or(f64::NAN)));
        }
        let (&id, temps) = uses
            .iter()
            .max_by_key(|(id, t)| (t.len(), std::cmp::Reverse(**id)))
            .expect("frames use a calibration");
        let median = |mut v: Vec<f64>| -> Option<f64> {
            v.retain(|x| x.is_finite());
            v.sort_by(|a, b| a.total_cmp(b));
            (!v.is_empty()).then(|| v[v.len() / 2])
        };
        let dominant = rows[&id].model(median(temps.iter().map(|t| t.0).collect()), median(temps.iter().map(|t| t.1).collect()));
        Ok(MzCalibration { frames: models, dominant, linear, calibrated: true, range })
    }

    /// timsrust's scale for every frame (`MzScale::Linear`)
    pub fn read_linear(path: &Path) -> Result<Self, String> {
        let tdf = crate::tims_calibration::analysis_tdf(path).ok_or("no analysis.tdf")?;
        let meta = metadata(&open(&tdf)?)?;
        let linear = linear_scale(&meta)?;
        Ok(MzCalibration { frames: vec![], dominant: linear, linear, calibrated: false, range: Self::range_of(&meta) })
    }

    /// m/z left as timsrust gives them, without a run (tests)
    #[cfg(test)]
    pub(crate) fn identity() -> Self {
        let linear = TofModel::linear(0.0, 1.0);
        MzCalibration { frames: vec![], dominant: linear, linear, calibrated: false, range: (100.0, 1700.0) }
    }

    fn range_of(meta: &HashMap<String, String>) -> (f64, f64) {
        let value = |key: &str| meta.get(key).and_then(|v| v.trim().parse::<f64>().ok());
        match (value("MzAcqRangeLower"), value("MzAcqRangeUpper")) {
            (Some(lo), Some(hi)) if lo > 0.0 && hi > lo => (lo, hi),
            _ => (100.0, 1700.0),
        }
    }

    /// The model of `frame` (its `Frames.Id`)
    pub fn frame(&self, frame: usize) -> &TofModel {
        self.frames.get(frame).and_then(Option::as_ref).unwrap_or(&self.dominant)
    }

    /// The model of most frames, at their median temperatures
    pub fn dominant(&self) -> &TofModel {
        &self.dominant
    }

    /// Whether the instrument's calibration is used (else timsrust's scale)
    pub fn is_calibrated(&self) -> bool {
        self.calibrated
    }

    /// An m/z on timsrust's scale (as timsrust's spectrum readers give them),
    /// on `frame`'s calibration
    pub fn from_linear(&self, frame: usize, mz: f64) -> f64 {
        if !self.calibrated {
            return mz;
        }
        self.frame(frame).mz(self.linear.tof(mz))
    }

    /// How far timsrust's scale is from the calibration over the acquired
    /// m/z range, in ppm: (lowest, highest)
    pub fn linear_offset_ppm(&self) -> (f64, f64) {
        let (lo, hi) = self.range;
        let (mut min, mut max) = (f64::INFINITY, f64::NEG_INFINITY);
        for k in 0..=64 {
            let mz = lo + (hi - lo) * k as f64 / 64.0;
            let tof = self.dominant.tof(mz);
            let ppm = (self.linear.mz(tof) - mz) / mz * 1e6;
            min = min.min(ppm);
            max = max.max(ppm);
        }
        (min, max)
    }
}

/// The m/z scale of a `.d` folder: the instrument's calibration, or
/// timsrust's scale when asked for (or, with a warning, when the folder has
/// no calibration XNova can use). `None` when even timsrust's scale cannot
/// be read (timsrust then fails on the folder too).
pub fn for_path(path: &Path, scale: MzScale) -> Option<Arc<MzCalibration>> {
    let name = path.file_name().unwrap_or(path.as_os_str()).to_string_lossy();
    let linear = || match MzCalibration::read_linear(path) {
        Ok(c) => Some(Arc::new(c)),
        Err(e) => {
            log::warn!("{name}: m/z scale not read ({e})");
            None
        }
    };
    match scale {
        MzScale::Linear => linear(),
        MzScale::Calibrated => match MzCalibration::read(path) {
            Ok(calibration) => {
                let (lo, hi) = calibration.linear_offset_ppm();
                log::debug!(
                    "{name}: m/z on the instrument's TOF calibration (timsrust's linear scale: {lo:+.1} to {hi:+.1} ppm off it)"
                );
                Some(Arc::new(calibration))
            }
            Err(e) => {
                log::warn!("{name}: m/z on timsrust's linear scale, not the instrument's calibration ({e})");
                linear()
            }
        },
    }
}

#[cfg(test)]
mod test {
    use super::*;

    /// The calibration of the 2018 timsTOF Pro run of PXD014777 (mode 4)
    fn row_2018() -> Row {
        Row {
            id: 1,
            model_type: 1,
            timebase: 0.19999999999999998,
            delay: 24863.999999999996,
            t1: Some(25.575099569135446),
            t2: Some(25.779247577118827),
            dc1: 27.0,
            dc2: 0.0,
            c: [308.6111861556652, 157227.69496827776, -0.003337252748885729, 0.0, 0.04228141371285337],
        }
    }

    /// Its calibrant points (CalibrationInfo): flight time (ns) -> m/z
    const CALIBRANTS_2018: [(f64, f64); 5] = [
        (45568.5595, 322.048120),
        (63207.2456, 622.028996),
        (76885.1490, 922.009697),
        (88465.6225, 1221.990751),
        (98692.1269, 1521.971432),
    ];

    #[test]
    fn reproduces_calibrant_masses() {
        // at the calibration's own temperatures
        let model = row_2018().model(None, None);
        for (t, mz) in CALIBRANTS_2018 {
            let index = (t - model.delay) / model.timebase;
            let got = model.mz(index);
            assert!(((got - mz) / mz * 1e6).abs() < 0.01, "{t}: {got} vs {mz}");
            assert!((model.tof(got) - index).abs() < 1e-6);
        }
        // a 2025 timsTOF SCP calibration (mode 1: C2 = C4 = 0)
        let row = Row {
            id: 1,
            model_type: 1,
            timebase: 0.2,
            delay: 25992.6,
            t1: Some(25.483613560695797),
            t2: Some(21.753746312050634),
            dc1: 20.0,
            dc2: 0.0,
            c: [321.5166489266364, 151741.824173886, 0.0, 0.0, 0.0],
        };
        let model = row.model(None, None);
        for (t, mz) in [(64346.9656, 622.028904), (78271.3433, 922.009950), (90060.5262, 1221.990543)] {
            let got = model.mz((t - model.delay) / model.timebase);
            assert!(((got - mz) / mz * 1e6).abs() < 0.01, "{t}: {got} vs {mz}");
        }
    }

    #[test]
    fn temperature_lowers_mz_by_dc1_per_kelvin() {
        let row = row_2018();
        let cold = row.model(row.t1, row.t2);
        let warm = row.model(row.t1.map(|t| t + 0.0257), row.t2.map(|t| t + 5.0));
        let index = 250_000.0;
        let ppm = (warm.mz(index) - cold.mz(index)) / cold.mz(index) * 1e6;
        // dC1 27 ppm/K over 0.0257 K; dC2 is 0
        assert!((ppm + 0.694).abs() < 0.001, "{ppm}");
        assert!((warm.tof(warm.mz(index)) - index).abs() < 1e-6);
    }

    #[test]
    fn rows_xnova_cannot_use() {
        let mut row = row_2018();
        assert!(row.unusable().is_none());
        row.c[3] = 1e-5;
        assert!(row.unusable().is_some());
        let mut row = row_2018();
        row.model_type = 2;
        assert!(row.unusable().is_some());
    }

    fn meta(pairs: &[(&str, &str)]) -> HashMap<String, String> {
        pairs.iter().map(|(k, v)| (k.to_string(), v.to_string())).collect()
    }

    /// A `.d` folder with the tables the calibration reads, and an empty
    /// `analysis.tdf_bin` (timsrust looks for it)
    fn fixture(dir: &Path, meta: &[(&str, &str)], frames: &[(i64, i64, f64, f64)]) {
        std::fs::create_dir_all(dir).unwrap();
        std::fs::write(dir.join("analysis.tdf_bin"), b"").unwrap();
        let tdf = dir.join("analysis.tdf");
        let _ = std::fs::remove_file(&tdf);
        let con = Connection::open(&tdf).unwrap();
        con.execute_batch(
            "CREATE TABLE GlobalMetadata (Key TEXT PRIMARY KEY, Value TEXT);
             CREATE TABLE MzCalibration (Id INTEGER PRIMARY KEY, ModelType INTEGER, DigitizerTimebase REAL,
                DigitizerDelay REAL, T1 REAL, T2 REAL, dC1 REAL, dC2 REAL, C0 REAL, C1 REAL, C2 REAL, C3 REAL, C4 REAL);
             CREATE TABLE Frames (Id INTEGER PRIMARY KEY, MzCalibration INTEGER, T1 REAL, T2 REAL);",
        )
        .unwrap();
        for (k, v) in meta {
            con.execute("INSERT INTO GlobalMetadata VALUES (?1, ?2)", [k, v]).unwrap();
        }
        let r = row_2018();
        con.execute(
            "INSERT INTO MzCalibration VALUES (1, 1, ?1, ?2, ?3, ?4, ?5, ?6, ?7, ?8, ?9, ?10, ?11)",
            rusqlite::params![r.timebase, r.delay, r.t1, r.t2, r.dc1, r.dc2, r.c[0], r.c[1], r.c[2], r.c[3], r.c[4]],
        )
        .unwrap();
        for &(id, cal, t1, t2) in frames {
            con.execute("INSERT INTO Frames VALUES (?1, ?2, ?3, ?4)", rusqlite::params![id, cal, t1, t2]).unwrap();
        }
    }

    const META_2018: [(&str, &str); 4] = [
        ("MzAcqRangeLower", "100.000000"),
        ("MzAcqRangeUpper", "1700.000000"),
        ("AcquisitionSoftware", "Bruker otofControl"),
        ("DigitizerNumSamples", "397888"),
    ];

    /// timsrust's scale is reproduced bit for bit, so `MzScale::Linear`
    /// reads exactly what earlier versions read
    #[test]
    fn linear_scale_is_timsrusts() {
        use timsrust::core::{Converter, Mz, TofIndex};
        let dir = std::env::temp_dir().join(format!("xnova-tof-linear-{}.d", std::process::id()));
        for (software, samples) in [("Bruker otofControl", "397888"), ("timsTOF", "400873")] {
            let meta_rows = [
                ("MzAcqRangeLower", "99.998609"),
                ("MzAcqRangeUpper", "1700.000000"),
                ("AcquisitionSoftware", software),
                ("DigitizerNumSamples", samples),
            ];
            fixture(&dir, &meta_rows, &[(1, 1, 25.6, 26.1)]);
            let ours = linear_scale(&meta(&meta_rows)).unwrap();
            let theirs = timsrust::tdf::Tof2MzConverter::new(dir.to_str().unwrap());
            for index in [0u32, 1, 17, 31_679, 95_640, 233_875, 365_577, 397_887] {
                let expected = f64::from(<timsrust::tdf::Tof2MzConverter as Converter<TofIndex, Mz>>::convert(
                    &theirs,
                    TofIndex::try_from(index).unwrap(),
                ));
                assert_eq!(ours.mz(index as f64).to_bits(), expected.to_bits(), "{software} {index}");
                assert!((ours.tof(expected) - index as f64).abs() < 1e-6);
            }
        }
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn reads_frames_and_undoes_timsrusts_scale() {
        let dir = std::env::temp_dir().join(format!("xnova-tof-read-{}.d", std::process::id()));
        fixture(&dir, &META_2018, &[(1, 1, 25.600791887456893, 26.14), (2, 1, 25.61, 26.2), (3, 1, 25.62, 26.3)]);
        let cal = MzCalibration::read(&dir).unwrap();
        assert!(cal.is_calibrated());
        let row = row_2018();
        assert_eq!(*cal.frame(2), row.model(Some(25.61), Some(26.2)));
        // a frame the table does not have: the model of most frames at their median temperatures
        assert_eq!(*cal.frame(99), row.model(Some(25.61), Some(26.2)));
        // an m/z on timsrust's scale back to its TOF index, then calibrated
        let linear = linear_scale(&meta(&META_2018)).unwrap();
        let index = 260_105.0;
        let back = cal.from_linear(1, linear.mz(index));
        assert!((back - cal.frame(1).mz(index)).abs() < 1e-9);
        // the calibrant at 922.0097 is +232 ppm off on timsrust's scale
        let ppm = (linear.mz(index) - back) / back * 1e6;
        assert!(ppm > 220.0 && ppm < 240.0, "{ppm}");
        let (lo, hi) = cal.linear_offset_ppm();
        assert!(lo < -30.0 && hi > 1000.0, "{lo} {hi}");

        // the linear scale: m/z left as they are
        let lin = MzCalibration::read_linear(&dir).unwrap();
        assert!(!lin.is_calibrated());
        assert_eq!(lin.from_linear(1, 922.2), 922.2);
        assert_eq!(*lin.frame(1), linear);

        // a calibration XNova does not know: an error (the caller falls back)
        let con = Connection::open(dir.join("analysis.tdf")).unwrap();
        con.execute("UPDATE MzCalibration SET C3 = 0.001", []).unwrap();
        drop(con);
        assert!(MzCalibration::read(&dir).is_err());
        assert!(!for_path(&dir, MzScale::Calibrated).unwrap().is_calibrated());
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn scale_configuration() {
        assert_eq!(serde_json::to_value(MzScale::default()).unwrap(), serde_json::json!("calibrated"));
        assert_eq!(serde_json::from_value::<MzScale>(serde_json::json!("linear")).unwrap(), MzScale::Linear);
    }
}

/// Diagnostic: Bruker's model against Bruker's own m/z values, and how far
/// timsrust's scale is from it.
///
/// - (A) the precursor table: each sampled precursor's `LargestPeakMz`
///   against the apex of its peak in the parent MS1 frame (recorded scan
///   +-10), on the model without the temperature term; the residuals by m/z
///   and their regression on the frames' dT1 and dT2 (slopes = dC1, dC2).
/// - (B) with `XNOVA_MGF` (the MGF Bruker DataAnalysis writes into the
///   `.d`): its fragment peaks against centroids of the raw spectra, on the
///   model with the temperature term and on timsrust's scale, and against
///   the peaks timsrust's MS2 processing keeps (local maxima) on the model.
///
/// `XNOVA_TDF=<a.d> [XNOVA_MGF=<a.mgf>] [XNOVA_MIN_INT=20000] cargo test --release -p sage-cloudpath diagnose_mz -- --ignored --nocapture`
#[cfg(test)]
mod diagnose {
    use super::*;
    use rayon::prelude::*;
    use std::io::BufRead;
    use timsrust::core::utils::reader::Reader;
    use timsrust::tdf::TdfFrameReader;

    fn quantile(v: &mut [f64], q: f64) -> f64 {
        if v.is_empty() {
            return f64::NAN;
        }
        v.sort_by(|a, b| a.total_cmp(b));
        v[((v.len() - 1) as f64 * q).round() as usize]
    }

    /// Frames.Id -> (MzCalibration, T1, T2)
    fn frame_rows(con: &Connection) -> HashMap<usize, (i64, f64, f64)> {
        let mut stmt = con.prepare("SELECT Id, MzCalibration, T1, T2 FROM Frames").unwrap();
        let rows = stmt
            .query_map([], |r| Ok((r.get::<_, i64>(0)? as usize, (r.get(1)?, r.get(2)?, r.get(3)?))))
            .unwrap()
            .collect::<Result<HashMap<_, _>, _>>()
            .unwrap();
        rows
    }

    fn rows(con: &Connection) -> HashMap<i64, Row> {
        let mut stmt = con
            .prepare("SELECT Id, ModelType, DigitizerTimebase, DigitizerDelay, T1, T2, dC1, dC2, C0, C1, C2, C3, C4 FROM MzCalibration")
            .unwrap();
        let rows = stmt
            .query_map([], |r| {
                Ok(Row {
                    id: r.get(0)?,
                    model_type: r.get(1)?,
                    timebase: r.get(2)?,
                    delay: r.get(3)?,
                    t1: r.get(4)?,
                    t2: r.get(5)?,
                    dc1: r.get(6)?,
                    dc2: r.get(7)?,
                    c: [r.get(8)?, r.get(9)?, r.get(10)?, r.get(11)?, r.get(12)?],
                })
            })
            .unwrap()
            .collect::<Result<Vec<_>, _>>()
            .unwrap();
        rows.into_iter().map(|r| (r.id, r)).collect()
    }

    #[test]
    #[ignore]
    fn diagnose_mz() {
        let folder = std::env::var("XNOVA_TDF").expect("set XNOVA_TDF");
        let tdf = Path::new(&folder).join("analysis.tdf");
        let con = open(&tdf).unwrap();
        let rows = rows(&con);
        let frames = frame_rows(&con);
        let cal = MzCalibration::read(Path::new(&folder)).unwrap();
        let linear = linear_scale(&metadata(&con).unwrap()).unwrap();
        println!("MzCalibration rows: {rows:?}");
        let (lo, hi) = cal.linear_offset_ppm();
        println!("timsrust's scale against the model: {lo:+.1} to {hi:+.1} ppm");
        for mz in [150.0, 300.0, 500.0, 800.0, 1100.0, 1500.0, 1700.0] {
            let t = cal.dominant().tof(mz);
            println!("  m/z {mz}: TOF index {t:.1}, timsrust {:+.1} ppm", (linear.mz(t) - mz) / mz * 1e6);
        }
        // the model without the temperature term, and dT1, dT2
        let untempered = |frame: usize| {
            let (id, t1, t2) = frames[&frame];
            let row = rows[&id];
            (row.model(None, None), t1 - row.t1.unwrap_or(t1), t2 - row.t2.unwrap_or(t2), row)
        };

        // (A) the precursor table
        let min_int: f64 = std::env::var("XNOVA_MIN_INT").ok().and_then(|v| v.parse().ok()).unwrap_or(20000.0);
        let mut stmt = con
            .prepare(
                "SELECT LargestPeakMz, ScanNumber, Parent FROM Precursors \
                 WHERE Parent IS NOT NULL AND Charge IS NOT NULL AND Intensity >= ?1 ORDER BY Id",
            )
            .unwrap();
        let precursors: Vec<(f64, f64, usize)> = stmt
            .query_map([min_int], |r| Ok((r.get(0)?, r.get(1)?, r.get::<_, i64>(2)? as usize)))
            .unwrap()
            .collect::<Result<_, _>>()
            .unwrap();
        let step = (precursors.len() / 8000).max(1);
        let sample: Vec<_> = precursors.iter().step_by(step).cloned().collect();
        let reader = TdfFrameReader::new(folder.as_str()).unwrap();
        // (m/z, ppm, dT1, dT2)
        let found: Vec<(f64, f64, f64, f64)> = sample
            .par_iter()
            .filter_map(|&(largest, scan, parent)| {
                let frame = reader.get_frame(parent).ok()?;
                let (model, dt1, dt2, _) = untempered(parent);
                let s = scan.round() as i64;
                let (lo, hi) = (model.tof(largest * (1.0 - 30e-6)), model.tof(largest * (1.0 + 30e-6)));
                let (lo_i, hi_i) = (lo.floor() as i64 - 3, hi.ceil() as i64 + 3);
                let mut hist = vec![0.0f64; (hi_i - lo_i + 1) as usize];
                let ions = frame.ions();
                let offsets = ions.scan_offsets();
                let (tofs, ints) = (ions.tof_indices(), ions.intensities());
                for sc in (s - 10).max(0)..=(s + 10).min(offsets.len() as i64 - 2) {
                    for i in offsets[sc as usize]..offsets[sc as usize + 1] {
                        let t = u32::from(tofs[i]) as i64;
                        if t >= lo_i && t <= hi_i {
                            hist[(t - lo_i) as usize] += u32::from(ints[i]) as f64;
                        }
                    }
                }
                // smoothed (sigma 1.5 indices), apex within 12 ppm of the m/z, centroid of +-3 indices
                let n = hist.len();
                let smooth: Vec<f64> = (0..n)
                    .map(|i| {
                        (-4i64..=4)
                            .filter_map(|d| {
                                let j = i as i64 + d;
                                (j >= 0 && (j as usize) < n).then(|| hist[j as usize] * (-((d * d) as f64) / 4.5).exp())
                            })
                            .sum()
                    })
                    .collect();
                let centre = model.tof(largest) - lo_i as f64;
                let reach = (model.tof(largest * (1.0 + 12e-6)) - model.tof(largest)).max(2.0);
                let a = (3..n - 3).filter(|&i| (i as f64 - centre).abs() <= reach).max_by(|&a, &b| smooth[a].total_cmp(&smooth[b]))?;
                let (mut w, mut x) = (0.0, 0.0);
                for j in a - 3..=a + 3 {
                    w += hist[j];
                    x += hist[j] * (lo_i + j as i64) as f64;
                }
                (w > 0.0).then(|| (largest, (model.mz(x / w) - largest) / largest * 1e6, dt1, dt2))
            })
            .collect();
        println!("(A) precursor table: {} precursors (intensity >= {min_int}) sampled, {} apexes", sample.len(), found.len());
        for w in [0.0, 450.0, 600.0, 750.0, 900.0, 1100.0, 1300.0, 2000.0].windows(2) {
            let mut v: Vec<f64> = found.iter().filter(|f| f.0 >= w[0] && f.0 < w[1]).map(|f| f.1).collect();
            let within = v.iter().filter(|p| p.abs() <= 5.0).count() as f64 / v.len().max(1) as f64;
            println!(
                "  m/z {:>5}-{:<5} n {:>5}: median {:+.2} ppm (q25 {:+.2}, q75 {:+.2}); within 5 ppm {:.0}%",
                w[0],
                w[1],
                v.len(),
                quantile(&mut v, 0.5),
                quantile(&mut v, 0.25),
                quantile(&mut v, 0.75),
                100.0 * within
            );
        }
        // ppm = a + b1 dT1 + b2 dT2, over the apexes within 10 ppm
        let core: Vec<(f64, f64, f64)> = found.iter().filter(|f| f.1.abs() <= 10.0).map(|f| (f.2, f.3, f.1)).collect();
        if core.len() > 10 {
            let (mut m, mut v) = ([[0.0f64; 3]; 3], [0.0f64; 3]);
            for &(d1, d2, p) in &core {
                let f = [1.0, d1, d2];
                for i in 0..3 {
                    v[i] += f[i] * p;
                    for j in 0..3 {
                        m[i][j] += f[i] * f[j];
                    }
                }
            }
            let det = |m: &[[f64; 3]; 3]| {
                m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1]) - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
                    + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0])
            };
            let d = det(&m);
            let fit: Vec<f64> = (0..3)
                .map(|k| {
                    let mut mk = m;
                    for i in 0..3 {
                        mk[i][k] = v[i];
                    }
                    det(&mk) / d
                })
                .collect();
            let row = untempered(*frames.keys().min().unwrap()).3;
            println!(
                "  fit: ppm = {:+.3} {:+.3} dT1 {:+.3} dT2 (the row: dC1 {}, dC2 {})",
                fit[0], fit[1], fit[2], row.dc1, row.dc2
            );
        }

        // (B) the MGF
        let Ok(mgf) = std::env::var("XNOVA_MGF") else { return };
        let limit: usize = std::env::var("XNOVA_MGF_SPECTRA").ok().and_then(|v| v.parse().ok()).unwrap_or(6000);
        let mut spectra: Vec<(usize, Vec<(f64, f64)>)> = vec![];
        let mut current: Option<(usize, Vec<(f64, f64)>)> = None;
        for line in std::io::BufReader::new(std::fs::File::open(&mgf).unwrap()).lines() {
            let line = line.unwrap();
            if let Some(rest) = line.strip_prefix("TITLE=Cmpd ") {
                current = rest.split(',').next().and_then(|n| n.trim().parse().ok()).map(|n| (n, vec![]));
            } else if line.starts_with("END IONS") {
                if let Some(c) = current.take().filter(|c| c.1.len() >= 20) {
                    spectra.push(c);
                }
                if spectra.len() >= limit {
                    break;
                }
            } else if let Some(c) = current.as_mut() {
                let mut it = line.split_whitespace();
                if let (Some(Ok(mz)), Some(Ok(i))) = (it.next().map(str::parse::<f64>), it.next().map(str::parse::<f64>)) {
                    // peaks DataAnalysis deconvoluted to a higher charge are left out
                    if it.next().map_or(true, |z| z == "1+") {
                        c.1.push((mz, i));
                    }
                }
            }
        }
        let config = timsrust::tdf::SpectrumReaderConfig::<timsrust::ImConverter> {
            spectrum_processing_params: timsrust::tdf::SpectrumProcessingParams {
                smoothing_window: 0,
                centroiding_window: 0,
                calibration_tolerance: 0.1,
                calibrate: false,
            },
            frame_splitting_params: Default::default(),
        };
        let im = Arc::new(timsrust::ImConverter::new(&folder).unwrap());
        let raw = timsrust::tdf::TDFSpectrumReader::new(folder.as_str(), config, im.clone()).unwrap();
        // as XNova reads MS2 spectra: timsrust's smoothing and local maxima (windows 1 and 1)
        let default = timsrust::tdf::TDFSpectrumReader::new(folder.as_str(), Default::default(), im).unwrap();
        // (m/z, model ppm, timsrust ppm, apex ppm)
        let matched: Vec<(f64, f64, f64, f64)> = spectra
            .par_iter()
            .flat_map_iter(|(n, peaks)| {
                let mut out = vec![];
                let Ok(s) = raw.get(n - 1) else { return out };
                if s.index() != *n {
                    return out;
                }
                let frame = s.precursor().as_ref().map(|p| usize::from(p.frame_index())).unwrap_or(1);
                let model = cal.frame(frame);
                let tofs: Vec<f64> = s.tof_indices().iter().map(|&t| u32::from(t) as f64).collect();
                let ints = s.intensities();
                // centroids: local maxima over +-2 indices, weighted over +-3
                let mut cents: Vec<f64> = vec![];
                for i in 0..tofs.len() {
                    let (mut top, mut w, mut x) = (true, 0.0, 0.0);
                    for j in i.saturating_sub(6)..(i + 7).min(tofs.len()) {
                        let d = tofs[j] - tofs[i];
                        if d.abs() <= 2.0 && ints[j] > ints[i] {
                            top = false;
                        }
                        if d.abs() <= 3.0 {
                            w += ints[j];
                            x += ints[j] * tofs[j];
                        }
                    }
                    if top && ints[i] >= 10.0 {
                        cents.push(x / w);
                    }
                }
                let on_model: Vec<f64> = cents.iter().map(|&t| model.mz(t)).collect();
                let on_linear: Vec<f64> = cents.iter().map(|&t| linear.mz(t)).collect();
                let apexes: Vec<f64> = match default.get(n - 1) {
                    Ok(d) => d.tof_indices().iter().map(|&t| model.mz(u32::from(t) as f64)).collect(),
                    Err(_) => vec![],
                };
                let nearest = |v: &[f64], mz: f64| -> Option<f64> {
                    let i = v.partition_point(|&x| x < mz);
                    [i.checked_sub(1), Some(i)]
                        .into_iter()
                        .flatten()
                        .filter(|&k| k < v.len())
                        .map(|k| (v[k] - mz) / mz * 1e6)
                        .min_by(|a, b| a.abs().total_cmp(&b.abs()))
                };
                let mut top = peaks.clone();
                top.sort_by(|a, b| b.1.total_cmp(&a.1));
                for &(mz, _) in top.iter().take(40) {
                    let m = nearest(&on_model, mz).filter(|p| p.abs() < 30.0);
                    let u = nearest(&on_linear, mz).filter(|p| p.abs() < 3000.0);
                    let a = nearest(&apexes, mz).filter(|p| p.abs() < 30.0);
                    if let (Some(m), Some(u), Some(a)) = (m, u, a) {
                        out.push((mz, m, u, a));
                    }
                }
                out
            })
            .collect();
        println!("(B) MGF: {} spectra, {} fragment peaks matched to the raw spectra", spectra.len(), matched.len());
        for w in [100.0, 200.0, 300.0, 400.0, 500.0, 600.0, 800.0, 1000.0, 1200.0, 1500.0, 1800.0].windows(2) {
            let sel: Vec<_> = matched.iter().filter(|f| f.0 >= w[0] && f.0 < w[1]).collect();
            let mut m: Vec<f64> = sel.iter().map(|f| f.1).collect();
            let mut u: Vec<f64> = sel.iter().map(|f| f.2).collect();
            let mut a: Vec<f64> = sel.iter().map(|f| f.3).collect();
            println!(
                "  m/z {:>5}-{:<5} n {:>6}: centroids on the model {:+.2} ppm (q25 {:+.2}, q75 {:+.2}); timsrust's apexes on the model {:+.2} (q25 {:+.2}, q75 {:+.2}); on timsrust's scale {:+.1} ppm",
                w[0],
                w[1],
                sel.len(),
                quantile(&mut m, 0.5),
                quantile(&mut m, 0.25),
                quantile(&mut m, 0.75),
                quantile(&mut a, 0.5),
                quantile(&mut a, 0.25),
                quantile(&mut a, 0.75),
                quantile(&mut u, 0.5)
            );
        }
    }
}
