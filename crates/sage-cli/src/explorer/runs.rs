//! What a spectrum file records about its run: when it was acquired, on
//! which instrument, how many MS1 and MS2 scans, their injection times, the
//! MS1 total ion current over the run and the method's name. Thermo `.raw`
//! (sage-plus-raw, the header and scan index only), Bruker `.d`
//! (`analysis.tdf`) and mzML (its first megabyte); other formats give
//! nothing. Operator and computer names are not read.

use rayon::prelude::*;
use serde::Serialize;
use std::io::Read;
use std::path::{Path, PathBuf};

#[derive(Serialize, Default, Clone, Debug, PartialEq)]
pub struct RunMeta {
    /// The instrument's local wall-clock time, `2018-12-04T10:22:31`
    #[serde(skip_serializing_if = "Option::is_none")]
    pub acquired: Option<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub instrument: Option<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub serial: Option<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub software: Option<String>,
    /// The acquisition method's file name
    #[serde(skip_serializing_if = "Option::is_none")]
    pub method_name: Option<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub sample_id: Option<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub vial: Option<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub injection_volume: Option<f64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub ms1: Option<u64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub ms2: Option<u64>,
    /// Spectra of every level, where the file tells only that
    #[serde(skip_serializing_if = "Option::is_none")]
    pub spectra: Option<u64>,
    /// The last scan's time (min)
    #[serde(skip_serializing_if = "Option::is_none")]
    pub rt_end: Option<f64>,
    /// MS1 total ion current, summed over the run
    #[serde(skip_serializing_if = "Option::is_none")]
    pub ms1_tic: Option<f64>,
    /// Median injection (accumulation) times, ms
    #[serde(skip_serializing_if = "Option::is_none")]
    pub ms1_it: Option<f64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub ms2_it: Option<f64>,
    /// FAIMS compensation voltages used
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub faims: Vec<f32>,
    /// MS1 total ion current over the run: `[minutes, TIC]`
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub tic: Vec<[f32; 2]>,
}

/// Every file's record (in parallel); a file that cannot be read gives an
/// empty one. `tic_points`: the TIC trace's points per run (0: none).
pub fn read_all(paths: &[Option<PathBuf>], tic_points: usize) -> Vec<RunMeta> {
    paths
        .par_iter()
        .map(|p| p.as_deref().map(|p| read(p, tic_points)).unwrap_or_default())
        .collect()
}

pub fn read(path: &Path, tic_points: usize) -> RunMeta {
    let lower = path.to_string_lossy().to_ascii_lowercase();
    let lower = lower.trim_end_matches(['/', '\\']);
    let meta = if lower.ends_with(".raw") {
        thermo(path, tic_points)
    } else if lower.ends_with(".d") || path.join("analysis.tdf").is_file() {
        bruker(path, tic_points)
    } else if lower.ends_with(".mzml") || lower.ends_with(".mzml.gz") {
        mzml(path)
    } else {
        None
    };
    meta.unwrap_or_default()
}

/// `2018-08-11T16:47:01.856+02:00` and `2018-12-04T10:22:31Z` as
/// `2018-08-11T16:47:01`: the wall-clock time where it was measured
fn wall_clock(s: &str) -> Option<String> {
    let s = s.trim();
    let head = s.get(..19)?;
    if !head.as_bytes()[..4].iter().all(u8::is_ascii_digit) {
        return None;
    }
    let mut t = head.replace(' ', "T");
    if t.as_bytes().get(10) != Some(&b'T') {
        t.replace_range(10..11, "T");
    }
    Some(t)
}

/// Seconds since 1970 as `2018-12-04T10:22:31`; `None` before 1990
fn unix_time(seconds: f64) -> Option<String> {
    if !seconds.is_finite() || seconds < 631_152_000.0 {
        return None;
    }
    let secs = seconds as i64;
    let (days, rem) = (secs.div_euclid(86_400), secs.rem_euclid(86_400));
    let (year, month, day) = super::civil_from_days(days);
    Some(format!("{year:04}-{month:02}-{day:02}T{:02}:{:02}:{:02}", rem / 3600, rem % 3600 / 60, rem % 60))
}

fn median(mut v: Vec<f64>) -> Option<f64> {
    v.retain(|x| x.is_finite());
    if v.is_empty() {
        return None;
    }
    v.sort_by(f64::total_cmp);
    let n = v.len();
    Some(if n % 2 == 1 { v[n / 2] } else { (v[n / 2 - 1] + v[n / 2]) / 2.0 })
}

/// `(minutes, TIC)` of each MS1 scan, as `points` means over equal slices of the run
pub(crate) fn tic_trace(scans: &[(f64, f64)], points: usize) -> Vec<[f32; 2]> {
    if points == 0 || scans.is_empty() {
        return Vec::new();
    }
    let end = scans.iter().map(|s| s.0).fold(0.0f64, f64::max);
    if end <= 0.0 {
        return Vec::new();
    }
    let width = end / points as f64;
    let mut sums = vec![(0.0f64, 0usize); points];
    for &(rt, tic) in scans {
        let bin = ((rt / width) as usize).min(points - 1);
        sums[bin].0 += tic;
        sums[bin].1 += 1;
    }
    sums.iter()
        .enumerate()
        .filter(|(_, (_, n))| *n > 0)
        .map(|(i, (sum, n))| [((i as f64 + 0.5) * width) as f32, (sum / *n as f64) as f32])
        .collect()
}

/// The last part of a Windows or Unix path, without `.meth` / `.m`
fn method_file(name: &str) -> Option<String> {
    let base = name.trim().rsplit(['\\', '/']).next()?.trim();
    let base = base.strip_suffix(".meth").or_else(|| base.strip_suffix(".m")).unwrap_or(base);
    (!base.is_empty()).then(|| base.to_string())
}

fn thermo(path: &Path, tic_points: usize) -> Option<RunMeta> {
    use sage_plus_raw::{scan_metadata, RawFileReader};
    let raw = RawFileReader::open_path(path).ok()?;
    // the acquisition's date in the file's information block; older files
    // leave it empty and have only the file's creation stamp (UTC)
    let acquired = raw
        .raw_file_info
        .preamble
        .acquisition_date_rfc3339()
        .as_deref()
        .and_then(wall_clock)
        .or_else(|| unix_time(raw.header.audit_start.time));
    let mut m = RunMeta {
        acquired,
        instrument: raw.instrument_model.map(str::to_string),
        method_name: method_file(&raw.seq_row.inst_method),
        sample_id: Some(raw.seq_row.id.trim().to_string()).filter(|s| !s.is_empty()),
        vial: Some(raw.seq_row.vial.trim().to_string()).filter(|s| !s.is_empty()),
        injection_volume: Some(raw.seq_row.injection.injection_volume).filter(|v| v.is_finite() && *v > 0.0),
        ..Default::default()
    };
    let (mut ms1, mut ms2) = (0u64, 0u64);
    let mut ms1_scans = Vec::new();
    let (mut it1, mut it2) = (Vec::new(), Vec::new());
    let mut faims: Vec<f32> = Vec::new();
    let mut end = 0.0f64;
    for idx in 0..raw.num_scans {
        let Some(scan) = scan_metadata(&raw, idx) else { continue };
        end = end.max(scan.retention_time_min);
        let trailer = raw.scan_trailer(scan.scan_number);
        let it = trailer.and_then(|t| t.ion_injection_time_ms);
        if let Some(cv) = trailer.and_then(|t| if t.faims_voltage_on == Some(false) { None } else { t.faims_cv }) {
            let cv = cv as f32;
            if !faims.iter().any(|f| (f - cv).abs() < 0.05) && faims.len() < 16 {
                faims.push(cv);
            }
        }
        if scan.ms_level == 1 {
            ms1 += 1;
            ms1_scans.push((scan.retention_time_min, scan.total_ion_current));
            it1.extend(it);
        } else {
            ms2 += 1;
            it2.extend(it);
        }
    }
    faims.sort_by(f32::total_cmp);
    m.ms1 = Some(ms1);
    m.ms2 = Some(ms2);
    m.rt_end = (end > 0.0).then_some(end);
    m.ms1_tic = Some(ms1_scans.iter().map(|s| s.1).sum::<f64>()).filter(|t| *t > 0.0);
    m.ms1_it = median(it1);
    m.ms2_it = median(it2);
    m.faims = faims;
    m.tic = tic_trace(&ms1_scans, tic_points);
    Some(m)
}

fn bruker(path: &Path, tic_points: usize) -> Option<RunMeta> {
    use rusqlite::{Connection, OpenFlags};
    let con = Connection::open_with_flags(
        path.join("analysis.tdf"),
        OpenFlags::SQLITE_OPEN_READ_ONLY | OpenFlags::SQLITE_OPEN_NO_MUTEX,
    )
    .ok()?;
    let mut global = std::collections::HashMap::new();
    if let Ok(mut stmt) = con.prepare("SELECT Key, Value FROM GlobalMetadata") {
        if let Ok(rows) = stmt.query_map([], |r| Ok((r.get::<_, String>(0)?, r.get::<_, Option<String>>(1)?))) {
            for (k, v) in rows.flatten() {
                if let Some(v) = v.filter(|v| !v.trim().is_empty() && v != "<unknown>") {
                    global.insert(k, v);
                }
            }
        }
    }
    let get = |k: &str| global.get(k).cloned();
    let software = match (get("AcquisitionSoftware"), get("AcquisitionSoftwareVersion")) {
        (Some(s), Some(v)) => Some(format!("{s} {v}")),
        (s, _) => s,
    };
    let mut m = RunMeta {
        acquired: get("AcquisitionDateTime").as_deref().and_then(wall_clock),
        instrument: get("InstrumentName"),
        serial: get("InstrumentSerialNumber"),
        software,
        method_name: get("MethodName").as_deref().and_then(method_file),
        sample_id: get("SampleName"),
        ..Default::default()
    };
    let mut ms1_scans = Vec::new();
    let (mut ms1, mut ms2_frames) = (0u64, 0u64);
    let (mut it1, mut it2) = (Vec::new(), Vec::new());
    let mut end = 0.0f64;
    if let Ok(mut stmt) = con.prepare("SELECT Time, SummedIntensities, MsMsType, AccumulationTime FROM Frames") {
        if let Ok(rows) = stmt.query_map([], |r| {
            Ok((
                r.get::<_, f64>(0)?,
                r.get::<_, Option<f64>>(1)?.unwrap_or(0.0),
                r.get::<_, i64>(2)?,
                r.get::<_, Option<f64>>(3)?,
            ))
        }) {
            for (time, tic, kind, accumulation) in rows.flatten() {
                let minutes = time / 60.0;
                end = end.max(minutes);
                if kind == 0 {
                    ms1 += 1;
                    ms1_scans.push((minutes, tic));
                    it1.extend(accumulation);
                } else {
                    ms2_frames += 1;
                    it2.extend(accumulation);
                }
            }
        }
    }
    // DDA-PASEF: a spectrum per precursor; DIA: the MS2 frames
    let precursors: Option<u64> = con
        .query_row("SELECT COUNT(*) FROM Precursors", [], |r| r.get::<_, i64>(0))
        .ok()
        .map(|n| n as u64);
    m.ms1 = Some(ms1);
    m.ms2 = Some(precursors.filter(|n| *n > 0).unwrap_or(ms2_frames));
    m.rt_end = (end > 0.0).then_some(end);
    m.ms1_tic = Some(ms1_scans.iter().map(|s| s.1).sum::<f64>()).filter(|t| *t > 0.0);
    m.ms1_it = median(it1);
    m.ms2_it = median(it2);
    m.tic = tic_trace(&ms1_scans, tic_points);
    Some(m)
}

/// The value of `attribute="..."` after `from` in `text`
fn attribute<'a>(text: &'a str, from: usize, attribute: &str) -> Option<&'a str> {
    let key = format!("{attribute}=\"");
    let at = text[from..].find(&key)? + from + key.len();
    let end = text[at..].find('"')? + at;
    Some(&text[at..end])
}

fn mzml(path: &Path) -> Option<RunMeta> {
    let file = std::fs::File::open(path).ok()?;
    let mut head = Vec::new();
    let limit = 1 << 20;
    if path.to_string_lossy().to_ascii_lowercase().ends_with(".gz") {
        flate2::read::GzDecoder::new(file).take(limit).read_to_end(&mut head).ok()?;
    } else {
        file.take(limit).read_to_end(&mut head).ok()?;
    }
    let text = String::from_utf8_lossy(&head);
    let mut m = RunMeta::default();
    if let Some(run) = text.find("<run ") {
        m.acquired = attribute(&text, run, "startTimeStamp").and_then(wall_clock);
    }
    // the instrument: the first named term of the instrument configuration
    // (or of the parameter group it refers to), its serial number apart
    let mut from = 0;
    while let Some(at) = text[from..].find("<cvParam ").map(|a| a + from) {
        from = at + 9;
        let end = text[at..].find("/>").map(|e| e + at).unwrap_or(text.len());
        let before = &text[..at];
        let in_instrument = before.rfind("<instrumentConfiguration").map_or(false, |i| {
            before.rfind("</instrumentConfiguration>").map_or(true, |c| c < i)
        }) || before.rfind("<referenceableParamGroup").map_or(false, |i| {
            before.rfind("</referenceableParamGroup>").map_or(true, |c| c < i)
        });
        if !in_instrument {
            continue;
        }
        let tag = &text[at..end];
        let name = attribute(tag, 0, "name").unwrap_or("");
        if name == "instrument serial number" {
            m.serial = attribute(tag, 0, "value").map(str::to_string).filter(|v| !v.is_empty());
        } else if m.instrument.is_none() && !name.is_empty() && !name.contains("serial") {
            m.instrument = Some(name.to_string());
        }
    }
    if let Some(list) = text.find("<spectrumList ") {
        m.spectra = attribute(&text, list, "count").and_then(|c| c.parse().ok());
    }
    Some(m)
}

#[cfg(test)]
mod test {
    use super::*;

    #[test]
    fn times_read_as_wall_clock() {
        assert_eq!(unix_time(1_544_005_351.0).unwrap(), "2018-12-05T10:22:31");
        assert_eq!(unix_time(0.0), None);
        assert_eq!(wall_clock("2018-08-11T16:47:01.856+02:00").unwrap(), "2018-08-11T16:47:01");
        assert_eq!(wall_clock("2018-12-04T10:22:31Z").unwrap(), "2018-12-04T10:22:31");
        assert_eq!(wall_clock("2018-12-04 10:22:31").unwrap(), "2018-12-04T10:22:31");
        assert_eq!(wall_clock("Tuesday"), None);
    }

    #[test]
    fn the_tic_is_averaged_in_slices() {
        let scans = [(0.5, 10.0), (0.6, 20.0), (9.9, 5.0), (10.0, 7.0)];
        let t = tic_trace(&scans, 2);
        assert_eq!(t, vec![[2.5, 15.0], [7.5, 6.0]]);
        assert!(tic_trace(&scans, 0).is_empty());
    }

    #[test]
    fn method_names_lose_their_folder() {
        assert_eq!(method_file("C:\\Xcalibur\\methods\\DDA_120min.meth").unwrap(), "DDA_120min");
        assert_eq!(method_file("20170914_5.0.13brute20kIMEX.m").unwrap(), "20170914_5.0.13brute20kIMEX");
        assert_eq!(method_file("  "), None);
    }

    #[test]
    fn an_mzml_header_gives_time_and_instrument() {
        let dir = std::env::temp_dir().join(format!("xnova-explorer-mzml-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join("a.mzML");
        std::fs::write(
            &path,
            r#"<?xml version="1.0"?><mzML><referenceableParamGroupList count="1">
<referenceableParamGroup id="CommonInstrumentParams">
<cvParam cvRef="MS" accession="MS:1001911" name="Q Exactive" value=""/>
<cvParam cvRef="MS" accession="MS:1000529" name="instrument serial number" value="Exactive Series slot #1"/>
</referenceableParamGroup></referenceableParamGroupList>
<run id="a" startTimeStamp="2019-03-01T08:15:42Z"><spectrumList count="45210" defaultDataProcessingRef="p">"#,
        )
        .unwrap();
        let m = read(&path, 10);
        assert_eq!(m.acquired.as_deref(), Some("2019-03-01T08:15:42"));
        assert_eq!(m.instrument.as_deref(), Some("Q Exactive"));
        assert_eq!(m.serial.as_deref(), Some("Exactive Series slot #1"));
        assert_eq!(m.spectra, Some(45210));
        std::fs::remove_dir_all(&dir).ok();
    }
}
