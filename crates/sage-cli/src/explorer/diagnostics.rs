//! The search's diagnostics for the results explorer's QC page, from its match
//! table (`results.sage.tsv`, else `crosslinks.sage.tsv`, read once): the
//! scores of the rank-1 targets and decoys, the precursor and fragment mass
//! errors of the targets at 1% (overall, per run, and against m/z), where they
//! fall in retention time x m/z, their charges, lengths and missed cleavages;
//! and the search's steps and their times from its log in the folder.

use super::tables::Tsv;
use serde::Serialize;
use std::collections::BTreeMap;
use std::path::Path;

/// The matches kept at this spectrum q-value
const Q: f64 = 0.01;
/// Bins of the histograms and of the density maps
const BINS: usize = 80;
const MAP_X: usize = 120;
const MAP_Y: usize = 72;
/// Beyond this many bytes of table, every k-th row (the same each time)
const FULL_BYTES: u64 = 1_500_000_000;

#[derive(Serialize, Debug)]
pub struct Histogram {
    pub lo: f64,
    pub hi: f64,
    pub target: Vec<u32>,
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub decoy: Vec<u32>,
}

#[derive(Serialize, Debug)]
pub struct Density {
    pub x: (f64, f64),
    pub y: (f64, f64),
    pub nx: usize,
    pub ny: usize,
    /// row-major, y by x
    pub counts: Vec<u32>,
}

#[derive(Serialize, Debug)]
pub struct RunErrors {
    pub file: String,
    pub n: u32,
    /// median and MAD (x 1.4826), ppm
    pub precursor: (f64, f64),
    #[serde(skip_serializing_if = "Option::is_none")]
    pub fragment: Option<(f64, f64)>,
}

#[derive(Serialize, Debug)]
pub struct Diagnostics {
    pub source: String,
    /// `PSMs` or `CSMs`
    pub unit: &'static str,
    /// the score column of the score histogram
    pub score: String,
    pub q: f64,
    /// every k-th row was read (a very large table), else 1
    pub stride: u64,
    pub targets: u32,
    pub decoys: u32,
    pub accepted: u32,
    pub scores: Histogram,
    pub precursor_ppm: Option<Histogram>,
    pub fragment_ppm: Option<Histogram>,
    pub runs: Vec<RunErrors>,
    pub charges: BTreeMap<i64, u32>,
    pub lengths: BTreeMap<i64, u32>,
    pub missed: BTreeMap<i64, u32>,
    pub rt_mz: Option<Density>,
    pub ppm_mz: Option<Density>,
    /// the search's steps and seconds (its log's `time:` line), and the total
    pub steps: Vec<(String, f64)>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub total_seconds: Option<f64>,
}

/// The matches' values the diagnostics use, per row kept
#[derive(Default)]
struct Columns {
    score: Vec<f32>,
    decoy: Vec<bool>,
    accepted: Vec<bool>,
    ppm: Vec<f32>,
    frag: Vec<f32>,
    rt: Vec<f32>,
    mz: Vec<f32>,
    file: Vec<u32>,
}

fn quantiles(mut v: Vec<f32>, lo: f64, hi: f64) -> Option<(f64, f64)> {
    v.retain(|x| x.is_finite());
    if v.len() < 2 {
        return None;
    }
    v.sort_by(f32::total_cmp);
    let at = |q: f64| v[((v.len() - 1) as f64 * q).round() as usize] as f64;
    let (a, b) = (at(lo), at(hi));
    (b > a).then_some((a, b))
}

fn histogram(values: impl Iterator<Item = (f32, bool)>, range: (f64, f64), with_decoys: bool) -> Histogram {
    let (lo, hi) = range;
    let (mut target, mut decoy) = (vec![0u32; BINS], if with_decoys { vec![0u32; BINS] } else { Vec::new() });
    for (x, is_decoy) in values {
        let x = x as f64;
        if !x.is_finite() || x < lo || x > hi {
            continue;
        }
        let b = (((x - lo) / (hi - lo)) * BINS as f64).floor().clamp(0.0, (BINS - 1) as f64) as usize;
        if is_decoy {
            if with_decoys {
                decoy[b] += 1;
            }
        } else {
            target[b] += 1;
        }
    }
    Histogram { lo, hi, target, decoy }
}

fn density(points: impl Iterator<Item = (f32, f32)> + Clone, nx: usize, ny: usize) -> Option<Density> {
    let x = quantiles(points.clone().map(|p| p.0).collect(), 0.001, 0.999)?;
    let y = quantiles(points.clone().map(|p| p.1).collect(), 0.001, 0.999)?;
    let mut counts = vec![0u32; nx * ny];
    for (a, b) in points {
        let (a, b) = (a as f64, b as f64);
        if !(a >= x.0 && a <= x.1 && b >= y.0 && b <= y.1) {
            continue;
        }
        let i = (((a - x.0) / (x.1 - x.0)) * nx as f64).floor().min((nx - 1) as f64) as usize;
        let j = (((b - y.0) / (y.1 - y.0)) * ny as f64).floor().min((ny - 1) as f64) as usize;
        counts[j * nx + i] += 1;
    }
    Some(Density { x, y, nx, ny, counts })
}

fn median_mad(mut v: Vec<f32>) -> Option<(f64, f64)> {
    v.retain(|x| x.is_finite());
    if v.is_empty() {
        return None;
    }
    v.sort_by(f32::total_cmp);
    let med = v[v.len() / 2] as f64;
    let mut dev: Vec<f64> = v.iter().map(|&x| (x as f64 - med).abs()).collect();
    dev.sort_by(f64::total_cmp);
    let round = |x: f64| (x * 1000.0).round() / 1000.0;
    Some((round(med), round(dev[dev.len() / 2] * 1.4826)))
}

/// A duration of the log (`1 min 07 s`, `33.0 s`, `2 h 05 min`) in seconds
fn seconds(text: &str) -> Option<f64> {
    let words: Vec<&str> = text.split_whitespace().collect();
    let mut total = 0.0;
    let mut any = false;
    for pair in words.chunks(2) {
        let [n, unit] = pair else { return None };
        let n: f64 = n.parse().ok()?;
        total += n * match *unit {
            "h" => 3600.0,
            "min" => 60.0,
            "s" => 1.0,
            "ms" => 0.001,
            _ => return None,
        };
        any = true;
    }
    any.then_some(total)
}

/// The steps of the log's `time: reading spectra 1 min 07 s, linear search
/// 33.0 s, everything else 27.6 s; total 2 min 08 s` line
fn steps_of(log: &str) -> (Vec<(String, f64)>, Option<f64>) {
    for line in log.lines().rev() {
        let Some(at) = line.find("time: ") else { continue };
        let text = &line[at + 6..];
        let (parts, total) = match text.split_once("; total ") {
            Some((p, t)) => (p, seconds(t.trim())),
            None => (text, None),
        };
        let mut steps = Vec::new();
        for part in parts.split(", ") {
            // the name: the words before the first number
            let words: Vec<&str> = part.split_whitespace().collect();
            let Some(k) = words.iter().position(|w| w.parse::<f64>().is_ok()) else { continue };
            if let Some(s) = seconds(&words[k..].join(" ")) {
                steps.push((words[..k].join(" "), s));
            }
        }
        if !steps.is_empty() {
            return (steps, total);
        }
    }
    (Vec::new(), None)
}

/// The search's log in the folder: sage-gui's newest `xnova_log_*.txt`, else `search.log`
fn read_log(dir: &Path) -> Option<String> {
    let mut logs: Vec<std::path::PathBuf> = std::fs::read_dir(dir)
        .ok()?
        .filter_map(|e| e.ok().map(|e| e.path()))
        .filter(|p| p.file_name().and_then(|n| n.to_str()).is_some_and(|n| n.starts_with("xnova_log_") && n.ends_with(".txt")))
        .collect();
    logs.sort();
    let path = logs.pop().unwrap_or_else(|| dir.join("search.log"));
    std::fs::read_to_string(path).ok()
}

pub fn collect(dir: &Path, files: &[String]) -> Option<Diagnostics> {
    let (source, unit) = if dir.join("results.sage.tsv").is_file() {
        ("results.sage.tsv", "PSMs")
    } else if dir.join("crosslinks.sage.tsv").is_file() {
        ("crosslinks.sage.tsv", "CSMs")
    } else {
        return None;
    };
    let path = dir.join(source);
    let bytes = std::fs::metadata(&path).map(|m| m.len()).unwrap_or(0);
    let stride = (bytes / FULL_BYTES).max(1);
    let mut tsv = Tsv::open(&path)?;
    let score_col = tsv.col_of(&["sage_discriminant_score", "hyperscore"]);
    let score_name = score_col.map(|c| tsv.headers()[c].clone()).unwrap_or_default();
    let (file, rank, label, q) = (tsv.col("filename"), tsv.col("rank"), tsv.col("label"), tsv.col("spectrum_q"));
    let (ppm, frag, rt) = (tsv.col("precursor_ppm"), tsv.col("fragment_ppm"), tsv.col("rt"));
    let (mz, expmass, charge) = (tsv.col("exp_mz"), tsv.col("expmass"), tsv.col("charge"));
    let (len, missed) = (tsv.col("peptide_len"), tsv.col("missed_cleavages"));
    let file_index: BTreeMap<&str, u32> = files.iter().enumerate().map(|(i, f)| (f.as_str(), i as u32)).collect();
    let mut c = Columns::default();
    let (mut charges, mut lengths, mut misses) = (BTreeMap::new(), BTreeMap::new(), BTreeMap::new());
    let (mut targets, mut decoys, mut accepted) = (0u32, 0u32, 0u32);
    let mut row_no = 0u64;
    while let Some(row) = tsv.next() {
        row_no += 1;
        if row_no % stride != 0 || row.num(rank).max(1.0) > 1.0 {
            continue;
        }
        let is_decoy = row.num(label) != 1.0;
        let ok = !is_decoy && row.num(q) <= Q;
        if is_decoy {
            decoys += 1;
        } else {
            targets += 1;
        }
        c.score.push(row.num(score_col) as f32);
        c.decoy.push(is_decoy);
        c.accepted.push(ok);
        if !ok {
            continue;
        }
        accepted += 1;
        let z = row.num(charge);
        let m = match row.num(mz) {
            x if x.is_finite() => x,
            _ => (row.num(expmass) + z * 1.007_276_466_812) / z.max(1.0),
        };
        c.ppm.push(row.num(ppm) as f32);
        c.frag.push(row.num(frag) as f32);
        c.rt.push(row.num(rt) as f32);
        c.mz.push(m as f32);
        c.file.push(file_index.get(row.text(file)).copied().unwrap_or(u32::MAX));
        for (map, v) in [(&mut charges, z), (&mut lengths, row.num(len)), (&mut misses, row.num(missed))] {
            if v.is_finite() {
                *map.entry(v as i64).or_insert(0u32) += 1;
            }
        }
    }
    let score_range = quantiles(c.score.clone(), 0.002, 0.998)?;
    let scores = histogram(c.score.iter().copied().zip(c.decoy.iter().copied()), score_range, true);
    let accepted_values = |v: &Vec<f32>| v.iter().map(|&x| (x, false)).collect::<Vec<_>>();
    let precursor_ppm =
        quantiles(c.ppm.clone(), 0.002, 0.998).map(|r| histogram(accepted_values(&c.ppm).into_iter(), r, false));
    let fragment_ppm =
        quantiles(c.frag.clone(), 0.002, 0.998).map(|r| histogram(accepted_values(&c.frag).into_iter(), r, false));
    let runs = files
        .iter()
        .enumerate()
        .filter_map(|(i, f)| {
            let pick = |v: &Vec<f32>| -> Vec<f32> { v.iter().zip(&c.file).filter(|(_, &k)| k == i as u32).map(|(&x, _)| x).collect() };
            let p = pick(&c.ppm);
            let n = p.len() as u32;
            Some(RunErrors { file: f.clone(), n, precursor: median_mad(p)?, fragment: median_mad(pick(&c.frag)) })
        })
        .collect();
    let rt_mz = density(c.rt.iter().copied().zip(c.mz.iter().copied()), MAP_X, MAP_Y);
    let ppm_mz = density(c.mz.iter().copied().zip(c.ppm.iter().copied()), MAP_X, MAP_Y);
    let (steps, total_seconds) = read_log(dir).map(|l| steps_of(&l)).unwrap_or_default();
    Some(Diagnostics {
        source: source.to_string(),
        unit,
        score: score_name,
        q: Q,
        stride,
        targets,
        decoys,
        accepted,
        scores,
        precursor_ppm,
        fragment_ppm,
        runs,
        charges,
        lengths,
        missed: misses,
        rt_mz,
        ppm_mz,
        steps,
        total_seconds,
    })
}

#[cfg(test)]
mod test {
    use super::*;

    #[test]
    fn the_logs_time_line() {
        let (steps, total) = steps_of(
            "[2026-12-17T18:26:09Z INFO  sage_cli::summary] time: reading spectra 1 min 07 s, linear search 33.0 s, everything else 27.6 s; total 2 min 08 s\nfinished in 128s",
        );
        assert_eq!(steps, vec![("reading spectra".to_string(), 67.0), ("linear search".to_string(), 33.0), ("everything else".to_string(), 27.6)]);
        assert_eq!(total, Some(128.0));
        assert_eq!(seconds("2 h 05 min"), Some(7500.0));
        assert_eq!(steps_of("no time here").0.len(), 0);
    }

    #[test]
    fn diagnostics_of_a_match_table() {
        let dir = std::env::temp_dir().join(format!("xnova-diagnostics-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let mut text = String::from("filename\trank\tlabel\tspectrum_q\thyperscore\tprecursor_ppm\tfragment_ppm\trt\texp_mz\tcharge\tpeptide_len\tmissed_cleavages\n");
        for i in 0..200 {
            let decoy = i % 10 == 0;
            let file = if i % 2 == 0 { "a.raw" } else { "b.raw" };
            let q = if decoy { 0.5 } else { 0.001 };
            text.push_str(&format!(
                "{file}\t1\t{}\t{q}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\n",
                if decoy { -1 } else { 1 },
                10 + i % 40,
                (i % 7) as f64 - 3.0 + if file == "b.raw" { 2.0 } else { 0.0 },
                (i % 5) as f64 - 2.0,
                10.0 + i as f64 * 0.1,
                400.0 + i as f64,
                2 + i % 2,
                7 + i % 10,
                i % 2
            ));
        }
        text.push_str("a.raw\t2\t1\t0.001\t99\t0\t0\t10\t500\t2\t8\t0\n");
        std::fs::write(dir.join("results.sage.tsv"), text).unwrap();
        std::fs::write(dir.join("xnova_log_2026-12-17_10-00-00.txt"), "x time: reading spectra 2.0 s, linear search 1.0 s; total 3.0 s\n").unwrap();
        let d = collect(&dir, &["a.raw".to_string(), "b.raw".to_string()]).unwrap();
        assert_eq!((d.targets, d.decoys, d.accepted), (180, 20, 180), "rank 1 only");
        assert!(d.scores.target.iter().sum::<u32>() + d.scores.decoy.iter().sum::<u32>() <= 200);
        assert_eq!(d.runs.len(), 2);
        assert!(d.runs[1].precursor.0 - d.runs[0].precursor.0 > 1.5, "b.raw's errors are 2 ppm higher: {:?}", d.runs);
        assert_eq!(d.charges.values().sum::<u32>(), 180);
        assert_eq!(d.steps.len(), 2);
        assert_eq!(d.total_seconds, Some(3.0));
        assert!(d.rt_mz.is_some() && d.ppm_mz.is_some());
        let _ = std::fs::remove_dir_all(&dir);
    }
}
