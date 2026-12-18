//! An XNova results folder in the raw-data viewer: its runs (found again
//! when they moved), its tables, the identifications drawn over the heat
//! maps, and the panels of one PSM or CSM in its raw data.

use super::envelope::averagine;
use super::run::{Level, Run, TraceRequest, NEUTRON, PROTON};
use super::table::Table;
use crate::viewer::mobiligram::{class_of, Class};
use crate::viewer::model::{annotate, Kind, Match, Model, Peaks, Results, Series};
use serde_json::{json, Value};
use std::collections::HashMap;
use std::path::{Path, PathBuf};
use std::sync::{Arc, Mutex, RwLock};

/// The tables the viewer offers, in this order, when the folder has them
pub const TABLE_FILES: [&str; 9] = [
    "crosslinks_FDRfiltered.sage.tsv",
    "crosslinks.sage.tsv",
    "crosslinks_unique.csv",
    "crosslinks_CSMs.csv",
    "results.sage.tsv",
    "peptides.sage.tsv",
    "proteins.sage.tsv",
    "lfq_long.tsv",
    "tmt_psms.tsv",
];

/// What the search's quantification took from its matches, for the evidence
/// lists: label-free, the rank-1 target matches at or below this q-value
/// (peptides: spectrum and peptide q; crosslinks: crosslink q) place their
/// run's peak; TMT, `tmt_psms.tsv` says of each PSM whether TMT-Integrator
/// used it, or why not
#[derive(Clone, Debug, Default)]
pub struct QuantRules {
    pub lfq_q: Option<f32>,
    pub tmt: bool,
}

impl QuantRules {
    fn of(results_json: &Path) -> QuantRules {
        let json: Value = std::fs::read_to_string(results_json).ok().and_then(|t| serde_json::from_str(&t).ok()).unwrap_or(Value::Null);
        let quant = &json["quant"];
        QuantRules {
            lfq_q: (quant["lfq"].as_bool() == Some(true))
                .then(|| quant["lfq_settings"]["peptide_q_value"].as_f64().unwrap_or(0.01) as f32),
            tmt: quant["tmt"].as_str().is_some_and(|t| !t.is_empty()),
        }
    }
}

/// One run of an identification's chromatograms across the runs
#[derive(Clone, Debug)]
pub struct XicRun {
    pub file: String,
    /// where it is now (none: not found)
    pub path: Option<PathBuf>,
    /// a run the viewer reads (`.d`, `.raw`)
    pub readable: bool,
    /// its label-free peak (`lfq_long.tsv`): intensity, MS2-confirmed or
    /// matched between runs, apex, start and end
    pub lfq: Option<Value>,
    /// the retention times of its matches in this run (minutes)
    pub ids: Vec<f64>,
}

/// An identification's chromatograms across the runs: its precursor (the
/// best match's charge and m/z, and 1/K0) over one window for every run
#[derive(Clone, Debug)]
pub struct XicPlan {
    pub kind: String,
    pub mz: f64,
    pub charge: u8,
    pub im: Option<f64>,
    /// minutes
    pub window: (f64, f64),
    pub runs: Vec<XicRun>,
    /// where the label-free peaks come from, if any
    pub source: Option<String>,
}

/// The chromatograms across runs share at most this long a window (minutes)
const XIC_MAX_WINDOW: f64 = 10.0;

/// A searched spectrum file and where it is now
#[derive(Clone, Debug)]
pub struct RunFile {
    pub name: String,
    /// where the search read it
    pub searched: String,
    /// where it is now (none: not found)
    pub path: Option<PathBuf>,
    /// a timsTOF `.d` run or a Thermo `.raw` file (the viewer reads no others)
    pub tims: bool,
}

pub struct Folder {
    pub id: u32,
    pub path: PathBuf,
    pub name: String,
    pub model: Arc<Results>,
    runs: RwLock<Vec<RunFile>>,
    pub table_files: Vec<String>,
    tables: Mutex<HashMap<String, Arc<Table>>>,
    /// (file, scan) -> matches (indices into `model.matches`)
    by_spectrum: HashMap<(String, String), Vec<usize>>,
    /// MS2 readers with the search's processing, per run
    ms2: Mutex<HashMap<String, Arc<sage_cloudpath::tdf::TdfSpectra>>>,
    /// what the quantification took from the matches
    pub quant: QuantRules,
    /// TMT: (file, scan) -> `tmt_psms.tsv`'s `used` (made on first use)
    tmt_used: std::sync::OnceLock<HashMap<(String, String), String>>,
}

/// How a match's panels are drawn
#[derive(Clone, Copy, Debug)]
pub struct PanelSettings {
    /// m/z window of each isotope, ppm either side
    pub ppm: f64,
    /// XIC: seconds either side of the match
    pub rt_window: f64,
    /// isotope peaks traced
    pub isotopes: usize,
    pub model: Model,
}

impl Default for PanelSettings {
    fn default() -> Self {
        PanelSettings { ppm: 15.0, rt_window: 90.0, isotopes: 4, model: Model::CidHcd }
    }
}

fn url_to_path(text: &str) -> Option<PathBuf> {
    match url::Url::parse(text) {
        Ok(u) if u.scheme() == "file" => u.to_file_path().ok(),
        Ok(_) => None,
        Err(_) => Some(PathBuf::from(text)),
    }
}

/// The run's id of a spectrum: a timsTOF precursor id, or a Thermo native
/// id's scan number
fn spectrum_number(scan: &str) -> Option<usize> {
    scan.parse::<usize>().ok().or_else(|| sage_cloudpath::thermoraw::scan_number(scan).map(|n| n as usize))
}

/// An evidence list gives at most this many matches (the best)
const EVIDENCE_MAX: usize = 2000;

/// What makes CSMs one unique crosslink, as `crosslinks_unique.csv` groups
/// them: a multivalent species, else the link type and both peptides with
/// their link sites, in either order
fn crosslink_key(table: &Table) -> impl Fn(usize) -> String + '_ {
    let col = |n: &str| table.column(n);
    let (species, kind) = (col("species"), col("link_type"));
    let (pa, la, pb, lb) = (col("peptide_a"), col("link_a"), col("peptide_b"), col("link_b"));
    move |r: usize| {
        let v = |c: Option<usize>| c.map(|c| table.columns[c].text(r)).unwrap_or_default();
        let s = v(species);
        if !s.is_empty() {
            return format!("species {s}");
        }
        let (a, b) = (format!("{}@{}", v(pa), v(la)), format!("{}@{}", v(pb), v(lb)));
        let (lo, hi) = if a <= b { (a, b) } else { (b, a) };
        format!("{} {lo} {hi}", v(kind))
    }
}

/// m/z of a neutral mass at a charge
fn mz_of(mass: f64, charge: u8) -> f64 {
    let z = charge.max(1) as f64;
    (mass + z * PROTON) / z
}

fn series_name(s: Series) -> String {
    match s {
        Series::Stub(j) => format!("stub{j}"),
        other => other.name().to_string(),
    }
}

impl Folder {
    /// Read a results folder: `results.json`, its matches and FASTA (as the
    /// Annotated spectra tab reads them)
    pub fn load(path: &Path, id: u32) -> Result<Folder, String> {
        let model = Results::load(path)?;
        let runs = model
            .spectrum_files()
            .into_iter()
            .map(|(name, searched)| {
                use sage_cloudpath::util::FileFormat;
                let tims = matches!(FileFormat::from(searched.as_str()), FileFormat::TDF | FileFormat::ThermoRaw);
                let path = url_to_path(&searched).filter(|p| p.exists());
                RunFile { name, searched, path, tims }
            })
            .collect();
        let mut by_spectrum: HashMap<(String, String), Vec<usize>> = HashMap::new();
        for (i, m) in model.matches.iter().enumerate() {
            by_spectrum.entry((m.file.clone(), m.scan.clone())).or_default().push(i);
        }
        let table_files = TABLE_FILES.iter().filter(|f| path.join(f).is_file()).map(|f| f.to_string()).collect();
        let name = path.file_name().map(|n| n.to_string_lossy().to_string()).unwrap_or_else(|| path.display().to_string());
        Ok(Folder {
            id,
            path: path.to_path_buf(),
            name,
            model: Arc::new(model),
            runs: RwLock::new(runs),
            table_files,
            tables: Mutex::new(HashMap::new()),
            by_spectrum,
            ms2: Mutex::new(HashMap::new()),
            quant: QuantRules::of(&path.join("results.json")),
            tmt_used: std::sync::OnceLock::new(),
        })
    }

    pub fn runs(&self) -> Vec<RunFile> {
        self.runs.read().map(|r| r.clone()).unwrap_or_default()
    }

    pub fn run_path(&self, name: &str) -> Option<PathBuf> {
        self.runs.read().ok()?.iter().find(|r| r.name == name).and_then(|r| r.path.clone())
    }

    /// Look for the runs that were not found in `dir` (and its subfolders, one
    /// level down); returns how many were found
    pub fn locate(&self, dir: &Path) -> usize {
        let mut found = 0;
        let Ok(mut runs) = self.runs.write() else { return 0 };
        let subfolders: Vec<PathBuf> = std::fs::read_dir(dir)
            .map(|d| d.filter_map(|e| e.ok()).map(|e| e.path()).filter(|p| p.is_dir()).collect())
            .unwrap_or_default();
        for run in runs.iter_mut().filter(|r| r.path.is_none()) {
            let candidates = std::iter::once(dir.join(&run.name))
                .chain(subfolders.iter().map(|s| s.join(&run.name)))
                .chain((dir.file_name().map(|n| n.to_string_lossy() == run.name.as_str()) == Some(true)).then(|| dir.to_path_buf()));
            if let Some(p) = candidates.into_iter().find(|p| p.exists()) {
                run.path = Some(p);
                found += 1;
            }
        }
        if found > 0 {
            if let Ok(mut ms2) = self.ms2.lock() {
                ms2.clear();
            }
        }
        found
    }

    /// A table of the folder, read on first use
    pub fn table(&self, file: &str) -> Result<Arc<Table>, String> {
        if !self.table_files.iter().any(|f| f == file) {
            return Err(format!("{file}: not a table of {}", self.name));
        }
        if let Some(t) = self.tables.lock().map_err(|e| e.to_string())?.get(file) {
            return Ok(t.clone());
        }
        // read without holding the lock (a large table takes seconds)
        let table = Arc::new(Table::read(&self.path.join(file))?);
        Ok(self.tables.lock().map_err(|e| e.to_string())?.entry(file.to_string()).or_insert(table).clone())
    }

    /// The best match of a spectrum: a crosslink (or a linear peptide), the
    /// named peptides when given, else targets first, then the lowest q-value
    pub fn find_match(&self, file: &str, scan: &str, crosslinks: bool, peptides: Option<(&str, &str)>) -> Option<&Match> {
        let candidates = self.by_spectrum.get(&(file.to_string(), scan.to_string()))?;
        let mut matches: Vec<&Match> = candidates
            .iter()
            .map(|&i| &self.model.matches[i])
            .filter(|m| (m.kind != Kind::Linear) == crosslinks)
            .collect();
        if let Some((a, b)) = peptides {
            let named: Vec<&Match> = matches
                .iter()
                .copied()
                .filter(|m| (m.peptide == a && m.partner == b) || (m.peptide == b && m.partner == a))
                .collect();
            if !named.is_empty() {
                matches = named;
            }
        }
        matches.sort_by(|x, y| y.target.cmp(&x.target).then(x.spectrum_q.total_cmp(&y.spectrum_q)).then(x.rank.cmp(&y.rank)));
        matches.first().copied()
    }

    /// The row of the main table (crosslinks or linear peptides) holding a
    /// spectrum's match
    pub fn find_row(&self, file: &str, scan: &str, crosslinks: bool) -> Option<(String, usize)> {
        let name = if crosslinks { "crosslinks.sage.tsv" } else { "results.sage.tsv" };
        let table = self.table(name).ok()?;
        let link = table.link.clone()?;
        let rows: Vec<usize> =
            (0..table.rows).filter(|&r| table.columns[link.file].text(r) == file && table.columns[link.scan].text(r) == scan).collect();
        // the target, best ranked
        let best = rows
            .iter()
            .copied()
            .min_by_key(|&r| (table.value(r, "label").as_deref() != Some("1"), table.number(r, "rank").unwrap_or(1.0) as i64))?;
        Some((name.to_string(), best))
    }

    /// The rows of an identification's matches (see [`Folder::evidence`]):
    /// its kind, the match table, and its rank-1 target rows, the lowest
    /// spectrum q-value first, then the best score
    fn evidence_rows(&self, request: &Value) -> Result<(String, Arc<Table>, Vec<usize>), String> {
        let text = |k: &str| request.get(k).and_then(Value::as_str).unwrap_or("").trim().to_string();
        let kind = text("kind");
        let (table, candidates) = match kind.as_str() {
            "peptide" => {
                let peptide = text("peptide");
                if peptide.is_empty() {
                    return Err("no peptide".into());
                }
                let table = self.table("results.sage.tsv")?;
                let col = table.column("peptide").ok_or("results.sage.tsv has no peptide column")?;
                let rows = table.rows_with_text(col, &peptide);
                (table, rows)
            }
            "crosslink" => {
                let (file, scan) = (text("file"), text("scan"));
                let table = self.table("crosslinks.sage.tsv")?;
                let link = table.link.clone().ok_or("crosslinks.sage.tsv has no spectrum columns")?;
                let first = |r: usize| (table.number(r, "label") != Some(1.0), table.number(r, "rank").unwrap_or(1.0) as i64);
                let seed = table
                    .rows_with_text(link.scan, &scan)
                    .into_iter()
                    .filter(|&r| table.columns[link.file].text(r) == file)
                    .min_by_key(|&r| first(r))
                    .ok_or_else(|| format!("{file} {scan}: not in crosslinks.sage.tsv"))?;
                let rows: Vec<usize> = {
                    let key = crosslink_key(&table);
                    let wanted = key(seed);
                    let (label, rank) = (table.column("label"), table.column("rank"));
                    let rank1_target = |r: usize| {
                        label.map(|c| table.columns[c].number(r)) == Some(1.0)
                            && rank.map(|c| table.columns[c].number(r)).unwrap_or(1.0) == 1.0
                    };
                    (0..table.rows).filter(|&r| rank1_target(r) && key(r) == wanted).collect()
                };
                (table, rows)
            }
            other => return Err(format!("{other}: not a kind of identification")),
        };
        let col = |n: &str| table.column(n);
        let num = |c: Option<usize>, r: usize| c.map(|c| table.columns[c].number(r)).filter(|v| v.is_finite());
        let (label, rank, sq, score) = (col("label"), col("rank"), col("spectrum_q"), col("hyperscore"));
        // rank-1 targets, the lowest spectrum q-value first, then the best score
        let mut rows: Vec<usize> =
            candidates.into_iter().filter(|&r| num(label, r) == Some(1.0) && num(rank, r).unwrap_or(1.0) == 1.0).collect();
        rows.sort_by(|&a, &b| {
            let (qa, qb) = (num(sq, a).unwrap_or(1.0), num(sq, b).unwrap_or(1.0));
            qa.total_cmp(&qb).then(num(score, b).unwrap_or(0.0).total_cmp(&num(score, a).unwrap_or(0.0)))
        });
        Ok((kind, table, rows))
    }

    /// The chromatograms of an identification (as [`Folder::evidence`] takes
    /// it) across every run: its best match's precursor, and each run's
    /// label-free peak of a peptide when the search quantified it
    pub fn xic_plan(&self, request: &Value) -> Result<XicPlan, String> {
        let (kind, table, rows) = self.evidence_rows(request)?;
        let best = *rows.first().ok_or("no match of it to trace")?;
        let link = table.link.clone().ok_or("this table's rows do not point at spectra")?;
        let charge = table.number(best, "charge").unwrap_or(2.0).clamp(1.0, 50.0) as u8;
        let mz = table
            .number(best, "calc_mz")
            .or_else(|| table.number(best, "calcmass").map(|m| mz_of(m, charge)))
            .ok_or("the match has no m/z")?;
        let im = table.number(best, "ion_mobility").filter(|v| *v > 0.0);
        let mut ids: HashMap<String, Vec<f64>> = HashMap::new();
        for &r in &rows {
            if let Some(rt) = table.number(r, "rt") {
                ids.entry(table.columns[link.file].text(r)).or_default().push(rt);
            }
        }
        // label-free: each run's peak, this precursor's (or the peptide's, every charge)
        let mut lfq: HashMap<String, Value> = HashMap::new();
        let mut source = None;
        if kind == "peptide" && self.table_files.iter().any(|f| f == "lfq_long.tsv") {
            let t = self.table("lfq_long.tsv")?;
            let peptide = request.get("peptide").and_then(Value::as_str).unwrap_or("").trim();
            if let (Some(pc), Some(fc)) = (t.column("peptide"), t.column("filename")) {
                for r in t.rows_with_text(pc, peptide) {
                    let z = t.number(r, "charge").unwrap_or(-1.0);
                    if z > 0.0 && z as u8 != charge {
                        continue;
                    }
                    let file = t.columns[fc].text(r);
                    if z > 0.0 || !lfq.contains_key(&file) {
                        lfq.insert(
                            file,
                            json!({
                                "intensity": t.number(r, "intensity"), "ms2": t.number(r, "ms2_confirmed") == Some(1.0),
                                "apex": t.number(r, "apex_rt"), "start": t.number(r, "rt_start"), "end": t.number(r, "rt_end"),
                                "q": t.number(r, "extraction_q"),
                            }),
                        );
                    }
                }
                source = Some("lfq_long.tsv".to_string());
            }
        }
        // one window for every run: around each run's peak, else its matches
        let median = |v: &mut Vec<f64>| {
            v.sort_by(f64::total_cmp);
            v.get(v.len() / 2).copied()
        };
        let mut centres: Vec<f64> = lfq.values().filter_map(|v| v["apex"].as_f64()).collect();
        centres.extend(ids.iter().filter(|(f, _)| !lfq.contains_key(*f)).filter_map(|(_, v)| median(&mut v.clone())));
        let edges: Vec<f64> = lfq.values().flat_map(|v| [v["start"].as_f64(), v["end"].as_f64()]).flatten().collect();
        let all = centres.iter().chain(&edges).copied();
        let (lo, hi) = all.fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), x| (a.min(x), b.max(x)));
        if !lo.is_finite() {
            return Err("no retention time to trace around".into());
        }
        let (mut lo, mut hi) = (lo - 1.0, hi + 1.0);
        if hi - lo > XIC_MAX_WINDOW {
            let mid = median(&mut centres).unwrap_or((lo + hi) / 2.0);
            (lo, hi) = (mid - XIC_MAX_WINDOW / 2.0, mid + XIC_MAX_WINDOW / 2.0);
        }
        let runs = self
            .runs()
            .into_iter()
            .map(|r| XicRun {
                lfq: lfq.get(&r.name).cloned(),
                ids: ids.get(&r.name).cloned().unwrap_or_default(),
                file: r.name,
                path: r.path,
                readable: r.tims,
            })
            .collect();
        Ok(XicPlan { kind, mz, charge, im, window: (lo.max(0.0), hi), runs, source })
    }

    /// One run's chromatogram of a plan: the precursor's first three
    /// isotopes, `ppm` either side (timsTOF: within 0.05 1/K0 of the best
    /// match's), over the plan's window
    pub fn xic_of(run: &Run, plan: &XicPlan, ppm: f64) -> Result<Value, String> {
        let z = plan.charge.max(1) as f64;
        let windows = (0..3)
            .map(|k| plan.mz + k as f64 * NEUTRON / z)
            .map(|c| (c - c * ppm * 1e-6, c + c * ppm * 1e-6))
            .collect();
        let request = TraceRequest {
            windows,
            level: Level::Ms1,
            rt: (plan.window.0 * 60.0, plan.window.1 * 60.0),
            frames: None,
            im: if run.mobility { plan.im.map(|v| (v - 0.05, v + 0.05)) } else { None },
            im_range: run.im_range,
            im_bins: 1,
            slice: None,
            floor: 0.0,
            precursor: None,
            window_group: None,
        };
        // a view of the same run asked for meanwhile supersedes a trace: again
        let traces = match run.traces(&request) {
            Err(e) if e == "superseded" => run.traces(&request),
            other => other,
        }?;
        let round = |v: f64| (v * 1e4).round() / 1e4;
        Ok(json!({
            "rt": traces.rt.iter().map(|s| round(s / 60.0)).collect::<Vec<_>>(),
            "series": traces.xic.iter().map(|w| w.iter().map(|v| v.round()).collect::<Vec<_>>()).collect::<Vec<_>>(),
        }))
    }

    /// The evidence of an identification of the results explorer, best first:
    /// the PSMs of a peptide (`{"kind": "peptide", "peptide": …}`, in Sage's
    /// notation), or the CSMs of a unique crosslink, found from its best CSM
    /// (`{"kind": "crosslink", "file": …, "scan": …}`: the CSMs of the same
    /// peptides and link sites, or of the same multivalent species, as
    /// `crosslinks_unique.csv` groups them). Rank-1 target matches at any
    /// q-value, as rows of their match table (what the panels take), and
    /// whether each run can be read
    pub fn evidence(&self, request: &Value) -> Result<Value, String> {
        let (kind, table, rows) = self.evidence_rows(request)?;
        let link = table.link.clone().ok_or("this table's rows do not point at spectra")?;
        let col = |n: &str| table.column(n);
        let num = |c: Option<usize>, r: usize| c.map(|c| table.columns[c].number(r)).filter(|v| v.is_finite());
        let (sq, score) = (col("spectrum_q"), col("hyperscore"));
        let q = col(if kind == "peptide" { "peptide_q" } else { "crosslink_q" });
        let (charge, rt, im, ppm) = (col("charge"), col("rt"), col("ion_mobility"), col("precursor_ppm"));
        let tmt = (kind == "peptide" && self.quant.tmt).then(|| self.tmt_used());
        // whether the quantification used the match, or why not (none: no quantification)
        let quant = |r: usize| -> Option<String> {
            if let Some(tmt) = &tmt {
                let key = (table.columns[link.file].text(r), table.columns[link.scan].text(r));
                return Some(tmt.get(&key).cloned().unwrap_or_else(|| "no reporter ions".to_string()));
            }
            // compared as the quantification does, in f32 (so a q of 0.01 is within a 0.01 cut)
            let cut = self.quant.lfq_q?;
            let within = |c: Option<usize>| num(c, r).is_some_and(|v| (v as f32) <= cut);
            // peptides: spectrum and peptide q; crosslinks: crosslink q
            let ok = if kind == "peptide" { within(sq) && within(q) } else { within(q) };
            Some(if ok { "used".to_string() } else { format!("q above the LFQ's cut ({cut})") })
        };
        let accepted = rows.iter().filter(|&&r| num(sq, r).is_some_and(|v| v <= 0.01)).count();
        let list: Vec<Value> = rows
            .iter()
            .take(EVIDENCE_MAX)
            .map(|&r| {
                json!({
                    "row": r, "file": table.columns[link.file].text(r), "scan": table.columns[link.scan].text(r),
                    "charge": num(charge, r), "rt": num(rt, r), "im": num(im, r), "score": num(score, r),
                    "spectrum_q": num(sq, r), "q": num(q, r), "ppm": num(ppm, r), "quant": quant(r),
                })
            })
            .collect();
        // whether the viewer can read each run: found, and a .d or .raw run
        let runs = self.runs();
        let files: std::collections::BTreeSet<&str> = list.iter().filter_map(|v| v["file"].as_str()).collect();
        let status: Vec<Value> = files
            .iter()
            .map(|f| {
                let run = runs.iter().find(|r| r.name == *f);
                json!({"name": f, "found": run.is_some_and(|r| r.path.is_some()), "readable": run.is_some_and(|r| r.tims)})
            })
            .collect();
        Ok(json!({"table": table.file, "kind": kind, "total": rows.len(), "accepted": accepted, "rows": list, "runs": status}))
    }

    /// TMT: whether TMT-Integrator used each PSM (`tmt_psms.tsv`'s `used`: `used`,
    /// or the reason it was left out), by (file, scan)
    fn tmt_used(&self) -> &HashMap<(String, String), String> {
        self.tmt_used.get_or_init(|| {
            let Ok(t) = self.table("tmt_psms.tsv") else { return HashMap::new() };
            let (Some(f), Some(s), Some(u)) = (t.column("file"), t.column("scan"), t.column("used")) else { return HashMap::new() };
            (0..t.rows).map(|r| ((t.columns[f].text(r), t.columns[s].text(r)), t.columns[u].text(r))).collect()
        })
    }

    /// The identifications of one run, for the heat maps: rank-1 matches at
    /// their precursor (RT in minutes, m/z, 1/K0), with what they were
    /// identified as at 1%
    pub fn ids(&self, run_name: &str) -> Value {
        let mut best: HashMap<&str, (Class, &Match)> = HashMap::new();
        for m in self.model.matches.iter().filter(|m| m.file == run_name && m.rank == 1) {
            let class = class_of(m);
            let better = match best.get(m.scan.as_str()) {
                None => true,
                Some((c, old)) => (class, std::cmp::Reverse(m.spectrum_q.to_bits())) > (*c, std::cmp::Reverse(old.spectrum_q.to_bits())),
            };
            if better {
                best.insert(&m.scan, (class, m));
            }
        }
        let mut points: Vec<(Class, &Match)> = best.into_values().collect();
        points.sort_by_key(|p| p.0);
        let (mut rt, mut mz, mut im, mut class, mut q, mut scan, mut charge, mut title) =
            (vec![], vec![], vec![], vec![], vec![], vec![], vec![], vec![]);
        for (c, m) in points {
            if m.expmass <= 0.0 || m.charge == 0 {
                continue;
            }
            rt.push(m.rt as f64);
            mz.push((mz_of(m.expmass as f64, m.charge) * 1e5).round() / 1e5);
            im.push(m.ion_mobility.map(|v| v as f64));
            class.push(Class::ALL.iter().position(|x| *x == c).unwrap_or(0));
            q.push(m.spectrum_q);
            scan.push(m.scan.clone());
            charge.push(m.charge);
            title.push(if c == Class::Unidentified { String::new() } else { m.title() });
        }
        json!({
            "classes": Class::ALL.iter().map(|c| c.label()).collect::<Vec<_>>(),
            "rt": rt, "mz": mz, "im": im, "class": class, "q": q, "scan": scan, "charge": charge, "title": title,
        })
    }

    /// MS2 spectrum of a precursor as the search read it (its processing)
    fn ms2_peaks(&self, run: &Run, file: &str, scan: &str) -> Result<Peaks, String> {
        let id = spectrum_number(scan).ok_or_else(|| format!("{file}: {scan} is not a spectrum id of this run"))?;
        // Thermo: read as the search reads it (no processing settings)
        if !run.mobility {
            let s = run.ms2_spectrum(id)?;
            let precursor = s.precursors.first();
            let peaks = Peaks {
                mz: s.mz.iter().map(|&x| x as f64).collect(),
                precursor_mz: precursor.map(|p| p.mz as f64),
                ion_mobility: None,
                intensity: s.intensity,
            };
            // with the mass errors the search took off this file, if any
            return Ok(self.model.recalibrate(file, peaks));
        }
        let reader = {
            let mut readers = self.ms2.lock().map_err(|e| e.to_string())?;
            match readers.get(file) {
                Some(r) => r.clone(),
                None => {
                    let r = Arc::new(
                        sage_cloudpath::tdf::TdfSpectra::open(&run.path, 0, self.model.bruker_config())
                            .map_err(|e| format!("{file}: {e}"))?,
                    );
                    readers.insert(file.to_string(), r.clone());
                    r
                }
            }
        };
        let s = reader.read(&[id]).into_iter().next().ok_or_else(|| format!("{file}: no spectrum {scan}"))?;
        let precursor = s.precursors.first();
        let peaks = Peaks {
            mz: s.mz.iter().map(|&x| x as f64).collect(),
            precursor_mz: precursor.map(|p| p.mz as f64),
            ion_mobility: precursor.and_then(|p| p.inverse_ion_mobility),
            intensity: s.intensity,
        };
        Ok(self.model.recalibrate(file, peaks))
    }

    /// A peptide traced by hand in a run: the XIC of its first three isotopes
    /// over the whole run (timsTOF: within 0.05 1/K0 of `im`, if given), its
    /// apex, and the MS2 spectra that isolated its m/z, nearest the apex first
    pub fn trace_run(run: &Run, mz: f64, charge: u8, ppm: f64, im: Option<f64>) -> Result<Value, String> {
        let z = charge.max(1) as f64;
        let windows = (0..3).map(|k| mz + k as f64 * NEUTRON / z).map(|c| (c - c * ppm * 1e-6, c + c * ppm * 1e-6)).collect();
        let request = TraceRequest {
            windows,
            level: Level::Ms1,
            rt: (0.0, f64::MAX),
            frames: None,
            im: if run.mobility { im.map(|v| (v - 0.05, v + 0.05)) } else { None },
            im_range: run.im_range,
            im_bins: 1,
            slice: None,
            floor: 0.0,
            precursor: None,
            window_group: None,
        };
        let t = match run.traces(&request) {
            Err(e) if e == "superseded" => run.traces(&request),
            other => other,
        }?;
        let sum: Vec<f64> = (0..t.rt.len()).map(|i| t.xic.iter().map(|w| w[i]).sum()).collect();
        let apex = sum.iter().enumerate().max_by(|a, b| a.1.total_cmp(b.1)).map(|(i, _)| i);
        let apex_rt = apex.map(|i| t.rt[i] / 60.0);
        // the MS2 spectra whose isolation window held the m/z
        let mut found: Vec<(usize, f64)> = run
            .windows
            .iter()
            .filter_map(|(&id, ws)| {
                let w = ws.iter().find(|w| (w.isolation_mz - mz).abs() <= w.isolation_width / 2.0 + 0.01)?;
                Some((id, run.frame(w.frame)?.rt / 60.0))
            })
            .collect();
        let isolated = found.len();
        if let Some(a) = apex_rt {
            found.sort_by(|x, y| (x.1 - a).abs().total_cmp(&(y.1 - a).abs()));
        }
        // a long run: every 2nd, 3rd ... point (at most 3,000)
        let step = (t.rt.len() / 3000).max(1);
        let round = |v: f64| (v * 1e4).round() / 1e4;
        Ok(json!({
            "rt": t.rt.iter().step_by(step).map(|s| round(s / 60.0)).collect::<Vec<_>>(),
            "series": t.xic.iter().map(|w| w.iter().step_by(step).map(|v| v.round()).collect::<Vec<_>>()).collect::<Vec<_>>(),
            "apex": apex_rt, "apex_intensity": apex.map(|i| sum[i]),
            "isolated": isolated,
            "candidates": found.iter().take(8).map(|(id, rt)| json!({"scan": id.to_string(), "rt": round(*rt)})).collect::<Vec<_>>(),
        }))
    }

    /// Diagnostic ions in every MS2 spectrum of a run (as the search read
    /// them): each ion's most intense peak within `ppm`, for the spectra that
    /// hold any (at most `max` spectra read, for a minute)
    pub fn diagnostic_scan(&self, run: &Run, file: &str, ions: &[f64], ppm: f64, max: usize) -> Result<Value, String> {
        let start = std::time::Instant::now();
        let mut ids: Vec<(usize, f64, f64)> = run
            .windows
            .iter()
            .filter_map(|(&id, ws)| { let w = ws.first()?; Some((id, run.frame(w.frame)?.rt / 60.0, w.isolation_mz)) })
            .collect();
        ids.sort_by(|a, b| a.1.total_cmp(&b.1));
        let total = ids.len();
        let mut rows = Vec::new();
        let mut read = 0usize;
        let mut stopped = false;
        for &(id, rt, prec) in &ids {
            if read >= max || start.elapsed().as_secs() >= 60 {
                stopped = true;
                break;
            }
            read += 1;
            let Ok(peaks) = self.ms2_peaks(run, file, &id.to_string()) else { continue };
            let tic: f64 = peaks.intensity.iter().map(|&v| v as f64).sum();
            let hits: Vec<f64> = ions
                .iter()
                .map(|&ion| {
                    let tol = ion * ppm * 1e-6;
                    let from = peaks.mz.partition_point(|&m| m < ion - tol);
                    peaks.mz[from..].iter().zip(&peaks.intensity[from..]).take_while(|(&m, _)| m <= ion + tol).map(|(_, &v)| v as f64).fold(0.0, f64::max)
                })
                .collect();
            if hits.iter().any(|&v| v > 0.0) {
                rows.push(json!([id.to_string(), (rt * 1e4).round() / 1e4, (prec * 1e4).round() / 1e4, tic.round(), hits]));
            }
        }
        Ok(json!({"file": file, "ions": ions, "ppm": ppm, "spectra": total, "read": read, "stopped": stopped, "seconds": start.elapsed().as_secs_f64(), "rows": rows}))
    }

    /// A spectrum of a run annotated with any peptide (ProForma) at a charge:
    /// what a match's panel would show for it (a peptide traced by hand)
    pub fn annotate_scan(&self, run: &Run, file: &str, scan: &str, proforma: &str, charge: u8, model: Model) -> Result<Value, String> {
        let peaks = self.ms2_peaks(run, file, scan)?;
        let a = annotate(&peaks, proforma, charge.max(1), model, self.model.fragment_tol, None)?;
        Ok(json!({
            "proforma": a.proforma,
            "precursor_mz": peaks.precursor_mz,
            "explained_peaks": a.explained_peaks,
            "explained_intensity": a.explained_intensity,
            "peaks": a.peaks.iter().map(|p| {
                let first = p.labels.first();
                json!([p.mz, p.intensity,
                       p.labels.iter().map(|l| l.text.clone()).collect::<Vec<_>>().join(", "),
                       first.map(|l| series_name(l.series)).unwrap_or_default(),
                       first.map(|l| l.peptide).unwrap_or(0)])
            }).collect::<Vec<_>>(),
            "coverage": a.coverage.iter().map(|c| json!({"residues": c.residues, "n": c.n_term, "c": c.c_term})).collect::<Vec<_>>(),
        }))
    }

    /// The panels of one PSM or CSM (a row of a table) in its raw data
    pub fn panel(&self, run: &Run, table: &Table, row: usize, settings: PanelSettings) -> Result<Value, String> {
        let (file, scan) = table.spectrum_of(row).ok_or("this table's rows do not point at spectra")?;
        let link = table.link.clone().ok_or("no spectrum columns")?;
        let peptides = link.peptide.map(|c| {
            let partner = link.partner.map(|p| table.columns[p].text(row)).unwrap_or_default();
            (table.columns[c].text(row), partner)
        });
        let m = self
            .find_match(&file, &scan, link.crosslinks, peptides.as_ref().map(|(a, b)| (a.as_str(), b.as_str())))
            .ok_or_else(|| format!("no match for {file} scan {scan} in the results"))?;
        // the peak along 1/K0, from the row (or the main table's)
        let number = |names: &[&str]| names.iter().find_map(|n| table.number(row, n));
        let im_start = number(&["ion_mobility_start", "Ion mobility start [1/K0]", "Best CSM ion mobility start [1/K0]"]);
        let im_end = number(&["ion_mobility_end", "Ion mobility end [1/K0]", "Best CSM ion mobility end [1/K0]"]);
        let im_fwhm = number(&["ion_mobility_fwhm", "Ion mobility FWHM [1/K0]", "Best CSM ion mobility FWHM [1/K0]"]);
        let ccs = number(&["ccs", "CCS [A^2]", "Best CSM CCS [A^2]"]);
        let rt_predicted = number(&["rt_predicted", "predicted_rt"]);

        let z = m.charge.max(1);
        let exp_mz = mz_of(m.expmass as f64, z);
        let calc_mz = mz_of(m.calcmass as f64, z);
        let instrument_mz = number(&["instrument_mz", "Instrument m/z", "Best CSM instrument m/z"]);
        let id = spectrum_number(&scan).ok_or_else(|| format!("{scan} is not a spectrum id of this run"))?;
        let precursor = run.precursor(id).cloned();
        let parent = precursor.as_ref().map(|p| p.parent);
        let apex_im = match (&precursor, m.ion_mobility) {
            (_, Some(v)) if v > 0.0 => v as f64,
            (Some(p), _) => run.one_over_k0(p.parent, p.scan),
            _ => f64::NAN,
        };
        let windows = run.windows.get(&id).cloned().unwrap_or_default();
        // the 1/K0 gate: the fitted peak, else the PASEF window, else +-0.02
        // (none without ion mobility: Thermo)
        let gate = if !run.mobility {
            None
        } else {
            Some(match (im_start, im_end) {
                (Some(a), Some(b)) if b > a => (a, b),
                _ => match windows.first() {
                    Some(w) => {
                        let (a, b) = (run.one_over_k0(w.frame, w.scan_end as f64), run.one_over_k0(w.frame, w.scan_begin as f64));
                        (a.min(b), a.max(b))
                    }
                    None => (apex_im - 0.02, apex_im + 0.02),
                },
            })
        };
        let gate_json = gate.map(|(a, b)| vec![a, b]);
        let rt_s = parent.and_then(|p| run.frame(p)).map(|f| f.rt).unwrap_or(m.rt as f64 * 60.0);
        let ppm = |mz: f64| mz * settings.ppm * 1e-6;
        let isotopes: Vec<f64> = (0..settings.isotopes.max(1)).map(|k| exp_mz + k as f64 * NEUTRON / z as f64).collect();

        // MS1: the parent frame within the gate, around the precursor
        let theory = averagine(m.calcmass as f64, settings.isotopes.max(1) + 2);
        let ms1 = match parent {
            Some(parent) => {
                let scans = gate.and_then(|g| run.scans_of(parent, g));
                let window = (exp_mz - 2.0, exp_mz + (settings.isotopes as f64 + 2.0) / z as f64 + 1.0);
                let (mzs, ints) = run.frame_spectrum(parent, scans, Some(window))?;
                let observed: Vec<f64> = (0..theory.len())
                    .map(|k| {
                        let c = exp_mz + k as f64 * NEUTRON / z as f64;
                        mzs.iter().zip(&ints).filter(|(&x, _)| (x - c).abs() <= ppm(c)).map(|(_, &v)| v as f64).fold(0.0, f64::max)
                    })
                    .collect();
                // the envelope scaled to the observed peaks (least squares)
                let (num, den) = observed.iter().zip(&theory).fold((0.0, 0.0), |(n, d), (&o, &t)| (n + o * t, d + t * t));
                let scale = if den > 0.0 { num / den } else { 0.0 };
                let isolation = windows.first().map(|w| (w.isolation_mz - w.isolation_width / 2.0, w.isolation_mz + w.isolation_width / 2.0));
                json!({
                    "frame": parent, "rt": rt_s / 60.0, "scans": scans, "gate": gate_json,
                    "mz": mzs, "intensity": ints,
                    "isotopes": theory.iter().enumerate().map(|(k, &t)| json!({
                        "mz": exp_mz + k as f64 * NEUTRON / z as f64, "theory": t * scale, "observed": observed[k],
                    })).collect::<Vec<_>>(),
                    "isolation": isolation.map(|(a, b)| vec![a, b]),
                })
            }
            None => json!({"error": format!("precursor {id} is not in {}", run.name)}),
        };

        // XIC: each isotope, gated to the peak along 1/K0
        let traces = run.traces(&TraceRequest {
            windows: isotopes.iter().map(|&c| (c - ppm(c), c + ppm(c))).collect(),
            level: Level::Ms1,
            rt: (rt_s - settings.rt_window, rt_s + settings.rt_window),
            frames: None,
            im: gate,
            im_range: run.im_range,
            im_bins: 1,
            slice: None,
            floor: 0.0,
            precursor: None,
            window_group: None,
        });
        let mut marks: Vec<Value> = windows
            .iter()
            .filter_map(|w| run.frame(w.frame))
            .map(|f| json!({"rt": f.rt / 60.0, "kind": "ms2", "label": "MS2 of this precursor"}))
            .collect();
        // the same peptide(s) identified elsewhere in this run
        let same = |o: &Match| {
            o.kind == m.kind && ((o.peptide == m.peptide && o.partner == m.partner) || (o.peptide == m.partner && o.partner == m.peptide))
        };
        let evidence: Vec<&Match> = {
            let mut e: Vec<&Match> = self.model.matches.iter().filter(|o| o.target && o.rank == 1 && same(o)).collect();
            e.sort_by(|a, b| a.spectrum_q.total_cmp(&b.spectrum_q));
            e
        };
        for o in evidence.iter().filter(|o| o.file == m.file && o.scan != m.scan && o.spectrum_q <= 0.05) {
            marks.push(json!({"rt": o.rt, "kind": "id", "label": format!("scan {} (q {:.3})", o.scan, o.spectrum_q), "scan": o.scan}));
        }
        let xic = match traces {
            Ok(t) => json!({
                "rt": t.rt.iter().map(|s| s / 60.0).collect::<Vec<_>>(),
                "series": t.xic,
                "labels": (0..isotopes.len()).map(|k| format!("M+{k}")).collect::<Vec<_>>(),
                "gate": gate_json,
                "marks": marks,
                "rt_predicted": rt_predicted,
                "rt_id": m.rt,
            }),
            Err(e) => json!({"error": e}),
        };

        // mobilogram: the parent frame, all isotopes, +-0.05 1/K0 around the apex
        let mobilogram = match parent.filter(|_| apex_im.is_finite() && run.mobility) {
            Some(parent) => {
                let range = (apex_im - 0.05, apex_im + 0.05);
                let bins = run.scans_of(parent, range).map(|(a, b)| b - a + 1).unwrap_or(100).max(20);
                let t = run.traces(&TraceRequest {
                    windows: isotopes.iter().map(|&c| (c - ppm(c), c + ppm(c))).collect(),
                    level: Level::Ms1,
                    rt: (f64::MIN, f64::MAX),
                    frames: Some(vec![parent]),
                    im: None,
                    im_range: range,
                    im_bins: bins,
                    slice: None,
                    floor: 0.0,
                    precursor: None,
                    window_group: None,
                });
                match t {
                    Ok(t) => {
                        let y: Vec<f64> = (0..t.im.len()).map(|b| t.mobilogram.iter().map(|w| w[b]).sum()).collect();
                        let gauss = match (im_start, im_end, im_fwhm) {
                            (Some(a), Some(b), Some(f)) if f > 0.0 => {
                                let (centre, sigma) = ((a + b) / 2.0, f / 2.354_820_045);
                                let g: Vec<f64> = t.im.iter().map(|x| (-(x - centre).powi(2) / (2.0 * sigma * sigma)).exp()).collect();
                                let (num, den) = y.iter().zip(&g).fold((0.0, 0.0), |(n, d), (&o, &v)| (n + o * v, d + v * v));
                                let amplitude = if den > 0.0 { num / den } else { 0.0 };
                                json!({"centre": centre, "sigma": sigma, "start": a, "end": b, "fwhm": f,
                                       "y": g.iter().map(|v| v * amplitude).collect::<Vec<_>>()})
                            }
                            _ => Value::Null,
                        };
                        json!({"im": t.im, "y": y, "apex": apex_im, "gauss": gauss, "frame": parent})
                    }
                    Err(e) => json!({"error": e}),
                }
            }
            None if !run.mobility => json!({"error": "No ion mobility: this run has none (Thermo)."}),
            None => json!({"error": "no parent frame"}),
        };

        // MS2, annotated as the Annotated spectra tab does
        let ms2 = match self.ms2_peaks(run, &file, &scan) {
            Ok(peaks) => {
                let proforma = self.model.proforma(m);
                let link = self.model.link(m);
                match annotate(&peaks, &proforma, m.charge, settings.model, self.model.fragment_tol, link.as_ref()) {
                    Ok(a) => json!({
                        "proforma": a.proforma,
                        "precursor_mz": peaks.precursor_mz,
                        "explained_peaks": a.explained_peaks,
                        "explained_intensity": a.explained_intensity,
                        "peaks": a.peaks.iter().map(|p| {
                            let first = p.labels.first();
                            json!([p.mz, p.intensity,
                                   p.labels.iter().map(|l| l.text.clone()).collect::<Vec<_>>().join(", "),
                                   first.map(|l| series_name(l.series)).unwrap_or_default(),
                                   first.map(|l| l.peptide).unwrap_or(0)])
                        }).collect::<Vec<_>>(),
                        "coverage": a.coverage.iter().map(|c| json!({"residues": c.residues, "n": c.n_term, "c": c.c_term})).collect::<Vec<_>>(),
                    }),
                    Err(e) => json!({
                        "error": format!("annotation: {e}"),
                        "precursor_mz": peaks.precursor_mz,
                        "peaks": peaks.mz.iter().zip(&peaks.intensity).map(|(&x, &y)| json!([x, y, "", "", 0])).collect::<Vec<_>>(),
                    }),
                }
            }
            Err(e) => json!({"error": e}),
        };

        let evidence: Vec<Value> = evidence
            .iter()
            .take(300)
            .map(|o| {
                json!({"file": o.file, "scan": o.scan, "rt": o.rt, "im": o.ion_mobility, "charge": o.charge,
                       "score": o.score, "spectrum_q": o.spectrum_q, "q": o.q, "this": o.file == m.file && o.scan == m.scan})
            })
            .collect();

        Ok(json!({
            "match": {
                "title": m.title(), "kind": format!("{:?}", m.kind), "class": class_of(m).label(),
                "peptide": m.peptide, "partner": m.partner, "proteins": m.proteins,
                "file": m.file, "scan": m.scan, "charge": m.charge, "rt": m.rt,
                "exp_mz": exp_mz, "calc_mz": calc_mz, "instrument_mz": instrument_mz,
                "ppm": (exp_mz - calc_mz) / calc_mz * 1e6,
                "im": m.ion_mobility, "im_start": im_start, "im_end": im_end, "im_fwhm": im_fwhm, "ccs": ccs,
                "score": m.score, "spectrum_q": m.spectrum_q, "q": m.q, "target": m.target,
                "table": table.file, "row": row, "run_found": true,
            },
            "precursor": precursor.as_ref().map(|p| json!({
                "id": p.id, "parent": p.parent, "apex_scan": p.scan, "apex_im": run.one_over_k0(p.parent, p.scan),
                "mono_mz": p.mono_mz, "largest_mz": p.largest_mz, "charge": p.charge, "intensity": p.intensity,
                "windows": windows.iter().map(|w| json!({
                    "frame": w.frame, "rt": run.frame(w.frame).map(|f| f.rt / 60.0),
                    "scan_begin": w.scan_begin, "scan_end": w.scan_end,
                    "isolation_mz": w.isolation_mz, "isolation_width": w.isolation_width, "ce": w.collision_energy,
                })).collect::<Vec<_>>(),
            })),
            "ms1": ms1,
            "xic": xic,
            "mobilogram": mobilogram,
            "ms2": ms2,
            "evidence": evidence,
        }))
    }
}

#[cfg(test)]
mod test {
    use super::*;
    use std::time::Instant;

    /// The chromatograms across runs of a peptide: its best match's charge
    /// and m/z, each run's label-free peak (MS2 or matched between runs), the
    /// runs' matches, one window around every peak
    #[test]
    fn chromatograms_across_runs_planned() {
        let dir = std::env::temp_dir().join(format!("xnova-xic-plan-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        std::fs::write(dir.join("results.json"), r#"{"mzml_paths": ["file:///C:/nowhere/a.raw", "file:///C:/nowhere/b.raw", "file:///C:/nowhere/c.raw"]}"#).unwrap();
        std::fs::write(
            dir.join("results.sage.tsv"),
            "filename\tscannr\trank\tlabel\tpeptide\tproteins\tcharge\tcalc_mz\trt\thyperscore\tspectrum_q\tpeptide_q\n\
             a.raw\t10\t1\t1\tPEPTIDEK\tP1\t3\t310.5\t20.0\t40\t0.001\t0.001\n\
             a.raw\t11\t1\t1\tPEPTIDEK\tP1\t2\t465.2\t20.2\t30\t0.002\t0.001\n\
             c.raw\t12\t1\t1\tPEPTIDEK\tP1\t2\t465.2\t21.5\t20\t0.003\t0.001\n",
        )
        .unwrap();
        std::fs::write(
            dir.join("lfq_long.tsv"),
            "peptide\tcharge\tproteins\tfilename\tintensity\tms2_confirmed\tapex_rt\trt_start\trt_end\textraction_q\n\
             PEPTIDEK\t-1\tP1\ta.raw\t1000\t1\t20.1\t19.8\t20.4\t0.001\n\
             PEPTIDEK\t-1\tP1\tb.raw\t800\t0\t20.6\t20.3\t20.9\t0.004\n\
             OTHERK\t-1\tP2\ta.raw\t5\t1\t50\t49\t51\t0.001\n",
        )
        .unwrap();
        let folder = Folder::load(&dir, 1).unwrap();
        let plan = folder.xic_plan(&json!({"kind": "peptide", "peptide": "PEPTIDEK"})).unwrap();
        assert_eq!((plan.charge, plan.mz), (3, 310.5), "the best match's charge and m/z");
        assert_eq!(plan.source.as_deref(), Some("lfq_long.tsv"));
        assert_eq!(plan.runs.len(), 3);
        let run = |f: &str| plan.runs.iter().find(|r| r.file == f).unwrap();
        assert_eq!(run("a.raw").lfq.as_ref().unwrap()["ms2"], true);
        assert_eq!(run("b.raw").lfq.as_ref().unwrap()["ms2"], false, "matched between runs");
        assert!(run("c.raw").lfq.is_none());
        assert_eq!((run("a.raw").ids.len(), run("b.raw").ids.len(), run("c.raw").ids.len()), (2, 0, 1));
        assert!(plan.window.0 <= 18.81 && plan.window.1 >= 22.49, "around every peak and match: {:?}", plan.window);
        assert!(!run("a.raw").readable || run("a.raw").path.is_none(), "not found here");
        let _ = std::fs::remove_dir_all(&dir);
    }

    /// The evidence of a peptide (its rank-1 target PSMs, the lowest
    /// spectrum q-value first) and of a crosslink (its CSMs with the same
    /// peptides and link sites, in either order; a loop-link's own)
    #[test]
    fn evidence_of_a_peptide_and_of_a_crosslink() {
        let dir = std::env::temp_dir().join(format!("xnova-evidence-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        std::fs::write(dir.join("results.json"), "{}").unwrap();
        std::fs::write(
            dir.join("results.sage.tsv"),
            "filename\tscannr\trank\tlabel\tpeptide\tproteins\tcharge\trt\thyperscore\tspectrum_q\tpeptide_q\tprecursor_ppm\n\
             a.raw\t10\t1\t1\tPEPTIDEK\tP1\t2\t10.5\t30\t0.002\t0.001\t1.5\n\
             a.raw\t11\t1\t1\tPEPTIDEK\tP1\t3\t10.6\t40\t0.001\t0.001\t-0.5\n\
             b.raw\t12\t1\t1\tPEPTIDEK\tP1\t2\t11.0\t20\t0.2\t0.001\t3\n\
             b.raw\t13\t2\t1\tPEPTIDEK\tP1\t2\t11.1\t50\t0.001\t0.001\t0\n\
             b.raw\t14\t1\t-1\tPEPTIDEK\trev_P1\t2\t11.2\t50\t0.5\t0.5\t0\n\
             b.raw\t15\t1\t1\tPEPTIDEKK\tP1\t2\t11.3\t50\t0.001\t0.001\t0\n",
        )
        .unwrap();
        std::fs::write(
            dir.join("crosslinks.sage.tsv"),
            "filename\tscannr\trank\tlabel\tlink_type\tpeptide_a\tpeptide_b\tlink_a\tlink_b\tproteins_a\tproteins_b\tspecies\tcharge\trt\thyperscore\tspectrum_q\tcrosslink_q\tprecursor_ppm\n\
             a.raw\t20\t1\t1\tcrosslink\tAKR\tBKR\t2\t2\tP1\tP2\t\t3\t20\t100\t0\t0\t1\n\
             a.raw\t21\t1\t1\tcrosslink\tBKR\tAKR\t2\t2\tP2\tP1\t\t4\t21\t90\t0\t0\t1\n\
             a.raw\t22\t1\t1\tcrosslink\tAKR\tBKR\t2\t1\tP1\tP2\t\t3\t22\t95\t0\t0\t1\n\
             a.raw\t23\t1\t1\tloop\tAKKR\t\t2\t3\tP1\t\t\t3\t23\t80\t0\t0\t1\n\
             a.raw\t24\t1\t-1\tcrosslink\tAKR\tBKR\t2\t2\tP1\trev_P2\t\t3\t24\t99\t0.3\t0.3\t1\n\
             a.raw\t25\t2\t1\tcrosslink\tAKR\tBKR\t2\t2\tP1\tP2\t\t3\t25\t98\t0\t0\t1\n",
        )
        .unwrap();
        let folder = Folder::load(&dir, 1).unwrap();
        let scans = |ev: &Value| -> Vec<String> {
            ev["rows"].as_array().unwrap().iter().map(|r| r["scan"].as_str().unwrap().to_string()).collect()
        };

        let ev = folder.evidence(&json!({"kind": "peptide", "peptide": "PEPTIDEK"})).unwrap();
        assert_eq!(scans(&ev), ["11", "10", "12"], "rank-1 targets of this peptide only, the lowest spectrum q first");
        assert_eq!((ev["total"].as_u64(), ev["accepted"].as_u64()), (Some(3), Some(2)));
        assert_eq!(ev["table"], "results.sage.tsv");
        let best = &ev["rows"][0];
        assert_eq!((best["row"].as_u64(), best["charge"].as_f64(), best["ppm"].as_f64()), (Some(1), Some(3.0), Some(-0.5)));
        assert_eq!(best["im"], Value::Null, "no ion mobility column");
        // the runs: not found (results.json names none), so not readable
        assert_eq!(ev["runs"].as_array().unwrap().len(), 2);
        assert_eq!(ev["runs"][0], json!({"name": "a.raw", "found": false, "readable": false}));

        // a crosslink from any of its CSMs: the same peptides and link sites, either way round
        for seed in ["20", "21"] {
            let ev = folder.evidence(&json!({"kind": "crosslink", "file": "a.raw", "scan": seed})).unwrap();
            assert_eq!(scans(&ev), ["20", "21"], "the best score first at equal q");
            assert_eq!(ev["table"], "crosslinks.sage.tsv");
        }
        let ev = folder.evidence(&json!({"kind": "crosslink", "file": "a.raw", "scan": "22"})).unwrap();
        assert_eq!(scans(&ev), ["22"], "another link site is another crosslink");
        let ev = folder.evidence(&json!({"kind": "crosslink", "file": "a.raw", "scan": "23"})).unwrap();
        assert_eq!(scans(&ev), ["23"], "a loop-link");

        assert!(folder.evidence(&json!({"kind": "crosslink", "file": "b.raw", "scan": "20"})).is_err());
        assert!(folder.evidence(&json!({"kind": "peptide", "peptide": ""})).is_err());
        assert!(folder.evidence(&json!({"kind": "protein", "protein": "P1"})).is_err());
        assert_eq!(folder.evidence(&json!({"kind": "peptide", "peptide": "NOTHERE"})).unwrap()["total"], 0);
        let _ = std::fs::remove_dir_all(&dir);
    }

    /// A real results folder (`XNOVA_RAWVIEW_RESULTS`, timsTOF or Thermo runs
    /// where the search read them): the panels of a CSM and of a linear PSM,
    /// its IDs
    #[test]
    #[ignore]
    fn real_results() {
        let Some(folder) = std::env::var_os("XNOVA_RAWVIEW_RESULTS") else { return };
        let t = Instant::now();
        let f = Folder::load(Path::new(&folder), 1).unwrap();
        println!("{}: {} matches, {} runs in {} ms", f.name, f.model.matches.len(), f.runs().len(), t.elapsed().as_millis());
        assert!(f.runs().iter().any(|r| r.path.is_some() && r.tims));
        for file in ["crosslinks_FDRfiltered.sage.tsv", "results.sage.tsv"] {
            if !f.table_files.iter().any(|t| t == file) {
                continue;
            }
            let table = f.table(file).unwrap();
            // the first target row whose run is here
            let row = (0..table.rows)
                .find(|&r| {
                    table.value(r, "label").as_deref() == Some("1")
                        && table.spectrum_of(r).and_then(|(name, _)| f.run_path(&name)).is_some()
                })
                .unwrap();
            let (name, scan) = table.spectrum_of(row).unwrap();
            let run = Run::open(&f.run_path(&name).unwrap()).unwrap();
            let t = Instant::now();
            let p = f.panel(&run, &table, row, PanelSettings::default()).unwrap();
            println!(
                "{file} row {row}: {} ({name} scan {scan}): {} ms, MS2 {} peaks, {} explained, {} other spectra",
                p["match"]["title"],
                t.elapsed().as_millis(),
                p["ms2"]["peaks"].as_array().map_or(0, |a| a.len()),
                p["ms2"]["explained_peaks"],
                p["evidence"].as_array().map_or(0, |a| a.len()),
            );
            for part in ["ms1", "xic", "mobilogram", "ms2"] {
                // Thermo: no mobilogram, and no 1/K0 gate
                if part == "mobilogram" && !run.mobility {
                    assert!(p[part]["error"].as_str().is_some_and(|e| e.starts_with("No ion mobility")), "{}", p[part]);
                    assert!(p["ms1"]["gate"].is_null() && p["xic"]["gate"].is_null());
                    continue;
                }
                assert!(p[part].get("error").is_none(), "{part}: {}", p[part]["error"]);
            }
            assert!(p["ms2"]["peaks"].as_array().unwrap().len() > 10);
            assert!(p["xic"]["series"][0].as_array().unwrap().iter().any(|v| v.as_f64().unwrap() > 0.0));
            if run.mobility {
                assert!(p["mobilogram"]["y"].as_array().unwrap().iter().any(|v| v.as_f64().unwrap() > 0.0));
            }
            assert_eq!(p["match"]["scan"], scan.as_str());
            // its spectrum's row in the main table, found back
            assert!(f.find_row(&name, &scan, file.starts_with("crosslinks")).is_some());
            // and the run's identifications
            let ids = f.ids(&name);
            assert!(ids["scan"].as_array().unwrap().iter().any(|s| s.as_str() == Some(scan.as_str())));
        }
    }
}
