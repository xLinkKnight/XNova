//! Precursor lists from other programs, for the crosslink search's
//! `precursors` `"file"` ([`crate::crosslink::PrecursorSource::File`]): the
//! precursors they give each MS2 scan are searched as well as the
//! instrument's, as with XNova's own finder ([`crate::precursor_finder`]).
//!
//! Three kinds of list are read:
//!
//! - a table with a header and the columns `scan`, `mz` and `z` (or
//!   `charge`), tab- or comma-separated: PepPre's (`PepPreIsolated -f tsv`
//!   writes `<run>.precursor.tsv`). With a `file` column too (XNova's own
//!   lists), each row names its spectrum file, with or without the extension;
//! - an MS2 file (`.ms2`), whose `S` line opens each scan and whose `Z` lines
//!   give its precursors as charge and singly protonated mass: Crux
//!   Bullseye's `bullseye.pid.ms2`.
//!
//! A list without a `file` column belongs to the spectrum file its own name
//! starts with (`E5_BS3_DDA.precursor.tsv`, `E5_BS3_DDA.pid.ms2`), or else to
//! the one its folder is named after (`E5_BS3_DDA\bullseye.pid.ms2`). Scans
//! are matched by scan number (Thermo `.raw` and mzML).

use crate::mass::PROTON;
use crate::spectrum::{Precursor, RawSpectrum};
use std::collections::HashMap;

/// One precursor of a list
#[derive(Clone, Debug, PartialEq)]
pub struct Listed {
    /// The spectrum file, where the list names it
    pub file: Option<String>,
    pub scan: u32,
    pub mz: f32,
    pub charge: u8,
}

/// The kind of a precursor list
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ListKind {
    /// Columns `scan`, `mz`, `z`, and maybe `file` (PepPre, XNova)
    Table,
    /// `S` and `Z` lines (Crux Bullseye)
    Ms2,
}

impl ListKind {
    pub fn name(self) -> &'static str {
        match self {
            ListKind::Table => "table",
            ListKind::Ms2 => "MS2 file",
        }
    }
}

/// Read a precursor list from its text. Rows without a usable scan number,
/// m/z or charge (1 to 255) are left out.
pub fn parse(text: &str) -> Result<(ListKind, Vec<Listed>), String> {
    let mut lines = text.lines().filter(|l| !l.trim().is_empty());
    let first = lines.next().ok_or("it is empty")?;
    if first.starts_with("H\t") || first.starts_with("S\t") {
        return Ok((ListKind::Ms2, parse_ms2(text)));
    }
    let sep = if first.contains('\t') { '\t' } else { ',' };
    let header: Vec<String> = first.split(sep).map(|h| h.trim().trim_matches('"').to_ascii_lowercase()).collect();
    let col = |names: &[&str]| header.iter().position(|h| names.contains(&h.as_str()));
    let (Some(scan), Some(mz), Some(z)) = (col(&["scan"]), col(&["mz", "m/z"]), col(&["z", "charge"])) else {
        return Err(format!("its header has no `scan`, `mz` and `z` (or `charge`) columns: {}", first.trim()));
    };
    let file = col(&["file"]);
    let mut out = Vec::new();
    for line in lines {
        let f: Vec<&str> = line.split(sep).map(|x| x.trim().trim_matches('"')).collect();
        let get = |i: usize| f.get(i).copied().unwrap_or("");
        let (Ok(scan), Ok(mz), Ok(charge)) = (get(scan).parse::<u32>(), get(mz).parse::<f32>(), get(z).parse::<i64>())
        else {
            continue;
        };
        if mz.is_finite() && mz > 0.0 && (1..=255).contains(&charge) {
            out.push(Listed {
                file: file.map(|i| get(i).to_string()),
                scan,
                mz,
                charge: charge as u8,
            });
        }
    }
    Ok((ListKind::Table, out))
}

/// `S <scan> <scan> <m/z>` opens a scan, `Z <charge> <[M+H]+>` gives one of
/// its precursors
fn parse_ms2(text: &str) -> Vec<Listed> {
    let mut out = Vec::new();
    let mut scan: Option<u32> = None;
    for line in text.lines() {
        let mut f = line.split('\t').map(str::trim);
        match f.next() {
            Some("S") => scan = f.next().and_then(|s| s.parse().ok()),
            Some("Z") => {
                let z = f.next().and_then(|z| z.parse::<i64>().ok());
                let mh = f.next().and_then(|m| m.parse::<f64>().ok());
                if let (Some(scan), Some(z), Some(mh)) = (scan, z, mh) {
                    if (1..=255).contains(&z) && mh > PROTON as f64 {
                        let mz = (mh - PROTON as f64) / z as f64 + PROTON as f64;
                        out.push(Listed { file: None, scan, mz: mz as f32, charge: z as u8 });
                    }
                }
            }
            _ => {}
        }
    }
    out
}

/// A spectrum file's name without its extension (and without `.gz`)
pub fn stem(name: &str) -> &str {
    let lower = name.to_ascii_lowercase();
    let name = if lower.ends_with(".gz") { &name[..name.len() - 3] } else { name };
    name.rsplit_once('.').map_or(name, |(s, _)| s)
}

/// The spectrum file, of `stems` (names without extension), that a list
/// without a `file` column belongs to: the longest stem its own file name
/// starts with, followed by a dot, else the one its folder is named after.
/// Names are compared without regard to case, as Windows does.
pub fn file_of(path: &std::path::Path, stems: &[String]) -> Option<usize> {
    let name = path.file_name()?.to_string_lossy().to_ascii_lowercase();
    let by_name = stems
        .iter()
        .enumerate()
        .filter(|(_, s)| {
            let s = s.to_ascii_lowercase();
            !s.is_empty() && name.strip_prefix(&s).is_some_and(|rest| rest.starts_with('.'))
        })
        .max_by_key(|(_, s)| s.len())
        .map(|(i, _)| i);
    by_name.or_else(|| {
        let folder = path.parent()?.file_name()?.to_string_lossy().to_ascii_lowercase();
        stems.iter().position(|s| s.to_ascii_lowercase() == folder)
    })
}

/// The scan number in a spectrum id (`... scan=1234`, or a bare number)
fn scan_of(id: &str) -> Option<u32> {
    id.rsplit("scan=").next()?.trim().parse().ok()
}

/// The listed precursors of each MS2 scan, by spectrum file (its index in
/// the search's spectrum files) and scan number, in list order
#[derive(Clone, Debug, Default)]
pub struct PrecursorLists {
    by_scan: HashMap<(usize, u32), Vec<(f32, u8)>>,
}

impl PrecursorLists {
    /// Add a list's precursors: those naming a file to that file of `stems`,
    /// the others to `file` (the one the list belongs to, [`file_of`]).
    /// Returns how many were kept, and how many named no file of the search.
    pub fn add(&mut self, listed: Vec<Listed>, file: Option<usize>, stems: &[String]) -> (usize, usize) {
        let lowered: Vec<String> = stems.iter().map(|s| s.to_ascii_lowercase()).collect();
        let (mut kept, mut lost) = (0, 0);
        for p in listed {
            let to = match &p.file {
                Some(name) => {
                    let name = stem(name).to_ascii_lowercase();
                    lowered.iter().position(|s| *s == name)
                }
                None => file,
            };
            match to {
                Some(i) => {
                    self.by_scan.entry((i, p.scan)).or_default().push((p.mz, p.charge));
                    kept += 1;
                }
                None => lost += 1,
            }
        }
        (kept, lost)
    }

    /// Listed precursors
    pub fn len(&self) -> usize {
        self.by_scan.values().map(Vec::len).sum()
    }

    pub fn is_empty(&self) -> bool {
        self.by_scan.is_empty()
    }

    /// Does any list give precursors for the spectrum file `file`?
    pub fn covers(&self, file: usize) -> bool {
        self.by_scan.keys().any(|&(f, _)| f == file)
    }

    /// Give each MS2 spectrum its listed precursors after its own, those it
    /// does not have yet (the same charge and m/z within 10 ppm). Returns the
    /// spectra given any, and the precursors added.
    pub fn extend(&self, msn: &mut [RawSpectrum]) -> (usize, usize) {
        let (mut spectra, mut added) = (0, 0);
        for s in msn.iter_mut().filter(|s| s.ms_level == 2) {
            let Some(listed) = scan_of(&s.id).and_then(|scan| self.by_scan.get(&(s.file_id, scan))) else {
                continue;
            };
            let Some(first) = s.precursors.first().cloned() else {
                continue;
            };
            let before = s.precursors.len();
            for &(mz, charge) in listed {
                let known = s.precursors.iter().any(|p| p.charge == Some(charge) && (p.mz - mz).abs() <= mz * 1e-5);
                if !known {
                    s.precursors.push(Precursor {
                        mz,
                        charge: Some(charge),
                        intensity: None,
                        ..first.clone()
                    });
                }
            }
            let n = s.precursors.len() - before;
            spectra += (n > 0) as usize;
            added += n;
        }
        (spectra, added)
    }
}

#[cfg(test)]
mod test {
    use super::*;
    use std::path::Path;

    #[test]
    fn reads_peppre_tables() {
        let (kind, listed) = parse("scan\tmz\tz\n1137\t428.89116595821406\t5\n1351\t419.21348\t3\nx\t1\t2\n1352\t500.1\t0\n").unwrap();
        assert_eq!(kind, ListKind::Table);
        assert_eq!(listed.len(), 2, "a row without a scan number and one of charge 0 are left out");
        assert_eq!((listed[0].scan, listed[0].charge, listed[0].file.as_deref()), (1137, 5, None));
        assert!((listed[0].mz - 428.891166).abs() < 1e-4);
        // comma-separated, `charge`, a `file` column, quotes
        let (_, listed) = parse("\"file\",\"scan\",\"m/z\",\"charge\"\n\"E5_BS3_DDA.raw\",12,600.5,2\n").unwrap();
        assert_eq!(listed, vec![Listed { file: Some("E5_BS3_DDA.raw".into()), scan: 12, mz: 600.5, charge: 2 }]);
        assert!(parse("index\tmass\n1\t2\n").unwrap_err().contains("no `scan`"));
        assert!(parse("\n\n").is_err());
    }

    #[test]
    fn reads_bullseye_ms2_files() {
        let text = "H\tFileGenerator\tBullseye v1.30\nS\t1204\t1204\t470.5792\nI\tRTime\t5.3872\n\
                    Z\t2\t940.1514\nZ\t3\t1408.7137\n101.4733 662.3\nS\t1351\t1351\t419.2133\nZ\t2\t837.5184\n";
        let (kind, listed) = parse(text).unwrap();
        assert_eq!(kind, ListKind::Ms2);
        let got: Vec<(u32, u8)> = listed.iter().map(|p| (p.scan, p.charge)).collect();
        assert_eq!(got, vec![(1204, 2), (1204, 3), (1351, 2)]);
        // m/z from [M+H]+: (MH - proton) / z + proton
        assert!((listed[1].mz - ((1408.7137 - 1.0072764) / 3.0 + 1.0072764)).abs() < 1e-3);
    }

    #[test]
    fn lists_find_their_spectrum_files() {
        let stems = vec!["E5_BS3_DDA".to_string(), "E5".to_string(), "E6_BS3_DDA".to_string()];
        assert_eq!(file_of(Path::new("out/E5_BS3_DDA.precursor.tsv"), &stems), Some(0), "the longest name it starts with");
        assert_eq!(file_of(Path::new("out/e6_bs3_dda.pid.ms2"), &stems), Some(2), "case aside");
        assert_eq!(file_of(Path::new("out/E6_BS3_DDA/bullseye.pid.ms2"), &stems), Some(2), "its folder");
        assert_eq!(file_of(Path::new("out/E5x.tsv"), &stems), None, "a name must be followed by a dot");
        assert_eq!(stem("run.mzML.gz"), "run");
        assert_eq!(stem("2026.11.27_run.raw"), "2026.11.27_run");
        assert_eq!(stem("sample.d"), "sample");
    }

    fn ms2(file_id: usize, scan: u32, mz: f32, charge: u8) -> RawSpectrum {
        RawSpectrum {
            ms_level: 2,
            file_id,
            id: format!("controllerType=0 controllerNumber=1 scan={scan}"),
            precursors: vec![Precursor { mz, charge: Some(charge), intensity: Some(1e6), isolation_target: Some(mz + 0.4), ..Default::default() }],
            ..Default::default()
        }
    }

    #[test]
    fn listed_precursors_follow_the_instruments() {
        let stems = vec!["A".to_string(), "B".to_string()];
        let mut lists = PrecursorLists::default();
        // A's list: scan 7's own precursor again (5 ppm off), another charge, another m/z twice
        let listed = vec![
            Listed { file: None, scan: 7, mz: 500.0025, charge: 2 },
            Listed { file: None, scan: 7, mz: 500.0, charge: 3 },
            Listed { file: None, scan: 7, mz: 501.2, charge: 2 },
            Listed { file: None, scan: 7, mz: 501.2001, charge: 2 },
        ];
        assert_eq!(lists.add(listed, Some(0), &stems), (4, 0));
        // XNova's table: rows for B, and one for a file not searched
        let table = vec![
            Listed { file: Some("B.raw".into()), scan: 7, mz: 700.0, charge: 4 },
            Listed { file: Some("C".into()), scan: 7, mz: 700.0, charge: 4 },
        ];
        assert_eq!(lists.add(table, None, &stems), (1, 1));
        assert_eq!(lists.len(), 5);

        let mut msn = vec![ms2(0, 7, 500.0, 2), ms2(0, 8, 500.0, 2), ms2(1, 7, 650.0, 3)];
        assert_eq!(lists.extend(&mut msn), (2, 3));
        let got = |s: &RawSpectrum| s.precursors.iter().map(|p| (p.mz, p.charge.unwrap())).collect::<Vec<_>>();
        assert_eq!(got(&msn[0]), vec![(500.0, 2), (500.0, 3), (501.2, 2)], "the instrument's first, no repeats");
        assert_eq!(got(&msn[1]), vec![(500.0, 2)], "scan 8 lists nothing");
        assert_eq!(got(&msn[2]), vec![(650.0, 3), (700.0, 4)]);
        // an added precursor keeps the instrument's isolation window, without its intensity
        assert_eq!(msn[0].precursors[1].isolation_target, Some(500.4));
        assert_eq!(msn[0].precursors[1].intensity, None);
    }
}
