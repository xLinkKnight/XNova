//! The results explorer: `explorer.html` in the results folder, one page
//! that holds a search's results and opens in any web browser, offline and
//! without a server. Written at the end of every search (`write_explorer`,
//! on by default) and by `sage --explorer <results folder>` for a folder
//! searched before.
//!
//! The page shows the experiment (runs, samples, conditions, the LC and MS
//! methods the spectrum files carry, the search settings), QC over each
//! run's acquisition time, the proteins, peptides and crosslinks, and the
//! quantification with statistics. The design can be changed on the page:
//! conditions renamed or reassigned, samples left out, comparisons chosen;
//! the page keeps those changes in the browser and exports them as a
//! `design.tsv` for XNova's Design tab.
//!
//! The data are gzip-compressed JSON (base64) inside the page; the page's
//! code is in `explorer/web/`. Everything is read back from the results
//! folder and the spectrum files' headers, so a folder of an earlier
//! version gets its explorer too.

use anyhow::Context;
use serde::Serialize;
use serde_json::Value;
use std::collections::{BTreeMap, HashMap, HashSet};
use std::io::Write;
use std::path::{Path, PathBuf};
use std::time::Instant;

mod diagnostics;
mod methods;
mod parquet;
mod properties;
mod runs;
mod tables;

/// The page's file name in the results folder
pub const FILE_NAME: &str = "explorer.html";
/// The data's layout; the page reads layouts up to its own
const SCHEMA: u32 = 1;
/// Up to this many quantities (rows x samples, every matrix) the page holds
/// its data; beyond, it reads the Parquet files in `explorer/`
const EMBED_VALUES: usize = 12_000_000;

/// The page and its code (concatenated in this order)
const PAGE: &str = include_str!("explorer/web/page.html");
const CSS: &str = include_str!("explorer/web/app.css");
const SCRIPTS: &[&str] = &[
    include_str!("explorer/web/core.js"),
    include_str!("explorer/web/stats.js"),
    include_str!("explorer/web/chart.js"),
    include_str!("explorer/web/table.js"),
    include_str!("explorer/web/layout.js"),
    include_str!("explorer/web/design.js"),
    include_str!("explorer/web/pages.js"),
    include_str!("explorer/web/analysis.js"),
    include_str!("explorer/web/derived.js"),
    include_str!("explorer/web/sequence.js"),
    include_str!("explorer/web/evidence.js"),
    include_str!("explorer/web/pathways.js"),
    include_str!("explorer/web/diagnostics.js"),
    include_str!("explorer/web/trace.js"),
    include_str!("explorer/web/help.js"),
    include_str!("explorer/web/parquet.js"),
    include_str!("explorer/web/background.js"),
    include_str!("explorer/web/main.js"),
];

/// Everything the page shows
#[derive(Serialize)]
struct Data {
    schema: u32,
    xnova: String,
    created: String,
    experiment: Experiment,
    /// `results.json` without its file lists and `qc` section
    settings: Value,
    /// `results.json`'s `qc` section (digestion, crosslink files, ...)
    qc: Value,
    runs: Vec<Run>,
    samples: Vec<Sample>,
    methods: Vec<methods::Method>,
    datasets: Vec<tables::Dataset>,
    #[serde(skip_serializing_if = "Option::is_none")]
    proteins: Option<tables::Table>,
    #[serde(skip_serializing_if = "Option::is_none")]
    peptides: Option<tables::Table>,
    #[serde(skip_serializing_if = "Option::is_none")]
    crosslinks: Option<tables::Table>,
    /// Localized modification sites (`sites.tsv` or `lfq_sites.tsv`)
    #[serde(skip_serializing_if = "Option::is_none")]
    sites: Option<tables::Table>,
    /// Protein id -> `[gene, description, organism, length, sequence]`
    protein_info: BTreeMap<String, tables::ProteinInfo>,
    /// The search's fixed and variable modifications and labels, named, as
    /// its peptides write them (for the page's legends and counts)
    modifications: Vec<properties::ModInfo>,
    /// What was left out of the page, and why
    notes: Vec<String>,
    /// The search's diagnostics (scores, mass errors, maps, steps)
    #[serde(skip_serializing_if = "Option::is_none")]
    diagnostics: Option<diagnostics::Diagnostics>,
}

#[derive(Serialize)]
struct Experiment {
    /// The results folder's name
    name: String,
    folder: String,
    /// `linear` or `crosslink`
    search: &'static str,
    /// `lfq`, `tmt`, `silac` ... (empty without quantification)
    quant: Vec<&'static str>,
}

/// A spectrum file
#[derive(Serialize)]
struct Run {
    file: String,
    path: String,
    #[serde(flatten)]
    meta: runs::RunMeta,
    /// Index into `methods`
    #[serde(skip_serializing_if = "Option::is_none")]
    method: Option<usize>,
    metrics: BTreeMap<&'static str, f64>,
}

/// A sample as the design names it: a column of the quantification
#[derive(Serialize, Clone, Debug, Default, PartialEq)]
pub(crate) struct Sample {
    pub name: String,
    pub condition: String,
    pub bio_rep: String,
    pub batch: String,
    /// `sample`, `qc`, `blank`, ... (the design's run type)
    pub kind: String,
    pub plex: String,
    pub channel: String,
    pub role: String,
    pub fraction: String,
    /// Indices into `runs`
    pub runs: Vec<usize>,
}

/// The file name in a spectrum path or URL (`.d` folders included)
fn file_name(path: &str) -> String {
    let trimmed = path.trim_end_matches(['/', '\\']);
    let name = trimmed.rsplit(['/', '\\']).next().unwrap_or(trimmed);
    percent_decode(name)
}

/// `%20` and the like in a `file://` URL's path
fn percent_decode(s: &str) -> String {
    let bytes = s.as_bytes();
    let mut out = Vec::with_capacity(bytes.len());
    let mut i = 0;
    while i < bytes.len() {
        if bytes[i] == b'%' && i + 2 < bytes.len() {
            let hex = std::str::from_utf8(&bytes[i + 1..i + 3]).unwrap_or("");
            if let Ok(v) = u8::from_str_radix(hex, 16) {
                out.push(v);
                i += 3;
                continue;
            }
        }
        out.push(bytes[i]);
        i += 1;
    }
    String::from_utf8_lossy(&out).into_owned()
}

/// A spectrum file's local path: `file://` URLs and plain paths; `None`
/// for cloud storage
fn local_path(path: &str) -> Option<PathBuf> {
    if let Ok(url) = url::Url::parse(path) {
        if url.scheme() == "file" {
            return url.to_file_path().ok();
        }
        // a Windows path such as `C:\x` parses as a URL with scheme `c`
        if url.scheme().len() > 1 {
            return None;
        }
    }
    Some(PathBuf::from(path))
}

/// The design's samples, from `design.tsv`; one sample per file without it
fn read_design(dir: &Path, files: &[String]) -> Vec<Sample> {
    let by_name: HashMap<&str, usize> = files.iter().enumerate().map(|(i, f)| (f.as_str(), i)).collect();
    let mut samples: Vec<Sample> = Vec::new();
    if let Some(mut tsv) = tables::Tsv::open(&dir.join("design.tsv")) {
        let col = |name: &str| tsv.col(name);
        let (file, kind, plex, fraction, batch, channel, role, sample, condition, bio_rep) = (
            col("file"),
            col("type"),
            col("plex"),
            col("fraction"),
            col("batch"),
            col("channel"),
            col("role"),
            col("sample"),
            col("condition"),
            col("bio_rep"),
        );
        let mut index: HashMap<String, usize> = HashMap::new();
        while let Some(row) = tsv.next() {
            let get = |c: Option<usize>| c.and_then(|c| row.get(c)).unwrap_or("").trim().to_string();
            let file_name_ = get(file);
            let name = match get(sample) {
                s if s.is_empty() => stem(&file_name_),
                s => s,
            };
            if name.is_empty() {
                continue;
            }
            let run = by_name.get(file_name_.as_str()).copied();
            let at = *index.entry(name.clone()).or_insert_with(|| {
                samples.push(Sample {
                    name: name.clone(),
                    condition: get(condition),
                    bio_rep: get(bio_rep),
                    batch: get(batch),
                    kind: match get(kind) {
                        k if k.is_empty() => "sample".into(),
                        k => k,
                    },
                    plex: get(plex),
                    channel: get(channel),
                    role: get(role),
                    fraction: get(fraction),
                    runs: Vec::new(),
                });
                samples.len() - 1
            });
            if let Some(run) = run {
                if !samples[at].runs.contains(&run) {
                    samples[at].runs.push(run);
                }
            }
        }
    }
    if samples.is_empty() {
        samples = files
            .iter()
            .enumerate()
            .map(|(i, f)| Sample {
                name: stem(f),
                condition: stem(f),
                kind: "sample".into(),
                runs: vec![i],
                ..Default::default()
            })
            .collect();
    }
    for s in samples.iter_mut() {
        if s.condition.is_empty() {
            s.condition = s.name.clone();
        }
    }
    samples
}

/// A file name without its extension (`.raw`, `.mzML`, `.mzML.gz`, `.d`)
fn stem(name: &str) -> String {
    let lower = name.to_ascii_lowercase();
    for ext in [".mzml.gz", ".mgf.gz", ".raw", ".mzml", ".mgf", ".d", ".mzxml"] {
        if lower.ends_with(ext) {
            return name[..name.len() - ext.len()].to_string();
        }
    }
    name.to_string()
}

/// UTC now, as `2026-12-13 15:04 UTC`
fn now_utc() -> String {
    let secs = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .map(|d| d.as_secs() as i64)
        .unwrap_or(0);
    let (days, rem) = (secs.div_euclid(86_400), secs.rem_euclid(86_400));
    let (year, month, day) = civil_from_days(days);
    format!("{year:04}-{month:02}-{day:02} {:02}:{:02} UTC", rem / 3600, rem % 3600 / 60)
}

/// The date of a day counted from 1970-01-01 (Howard Hinnant's algorithm)
pub(crate) fn civil_from_days(days: i64) -> (i64, i64, i64) {
    let z = days + 719_468;
    let era = z.div_euclid(146_097);
    let doe = z - era * 146_097;
    let yoe = (doe - doe / 1460 + doe / 36_524 - doe / 146_096) / 365;
    let doy = doe - (365 * yoe + yoe / 4 - yoe / 100);
    let mp = (5 * doy + 2) / 153;
    let day = doy - (153 * mp + 2) / 5 + 1;
    let month = if mp < 10 { mp + 3 } else { mp - 9 };
    (yoe + era * 400 + i64::from(month <= 2), month, day)
}

fn html_escape(s: &str) -> String {
    s.replace('&', "&amp;").replace('<', "&lt;").replace('>', "&gt;").replace('"', "&quot;")
}

/// The page with its code and `data` (gzip, base64) filled in; without
/// data it reads `explorer/` beside it
fn page(title: &str, data: Option<&[u8]>) -> anyhow::Result<String> {
    let (blob, mode) = match data {
        Some(data) => {
            let mut gz = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::new(6));
            gz.write_all(data)?;
            (base64::encode(gz.finish()?), "embedded")
        }
        None => ("FOLDER".to_string(), "folder"),
    };
    // the data first: the code is inserted after, so a token in it is never replaced
    let html = PAGE
        .replacen("XNOVA:DATA", &blob, 1)
        .replacen("<!--XNOVA:MODE-->", &format!("<meta name=\"xnova-data\" content=\"{mode}\">"), 1)
        .replace("<!--XNOVA:TITLE-->", &html_escape(title))
        .replacen("/*XNOVA:CSS*/", CSS, 1)
        .replacen("/*XNOVA:JS*/", &SCRIPTS.join("\n;\n"), 1);
    Ok(html)
}

/// Build the page's data from a results folder and its `results.json`
fn collect(dir: &Path, results: &Value) -> anyhow::Result<Data> {
    let mut notes = Vec::new();
    let paths: Vec<String> = results["mzml_paths"]
        .as_array()
        .map(|a| a.iter().filter_map(|v| v.as_str().map(str::to_string)).collect())
        .unwrap_or_default();
    let files: Vec<String> = paths.iter().map(|p| file_name(p)).collect();

    // the spectrum files' own records: acquisition time, instrument, scans, method
    let started = Instant::now();
    let local: Vec<Option<PathBuf>> = paths.iter().map(|p| local_path(p)).collect();
    let tic_points = match files.len() {
        0..=200 => 240,
        201..=1000 => 80,
        _ => 0,
    };
    let metas = runs::read_all(&local, tic_points);
    let methods = methods::collect(&local, &metas);
    let missing = local.iter().zip(&metas).filter(|(p, m)| p.is_some() && m.acquired.is_none()).count();
    if missing > 0 {
        notes.push(format!(
            "{missing} of {} spectrum files gave no acquisition time (moved, deleted, or a format without one); QC orders them by their place in the search",
            files.len()
        ));
    }
    log::info!("results explorer: read {} spectrum files' headers in {:.1} s", files.len(), started.elapsed().as_secs_f32());

    let samples = read_design(dir, &files);
    let mut metrics = tables::run_metrics(dir, &files, results);
    for (m, meta) in metrics.iter_mut().zip(&metas) {
        if let (Some(psms), Some(ms2)) = (m.get("psms").copied(), meta.ms2) {
            if ms2 > 0 {
                m.insert("id_rate", 100.0 * psms / ms2 as f64);
            }
        }
        if let (Some(csms), Some(ms2)) = (m.get("csms").copied(), meta.ms2) {
            if ms2 > 0 {
                m.insert("csm_rate", 100.0 * csms / ms2 as f64);
            }
        }
    }

    let method_of: HashMap<usize, usize> =
        methods.iter().enumerate().flat_map(|(m, method)| method.runs.iter().map(move |&r| (r, m))).collect();
    let runs: Vec<Run> = files
        .iter()
        .zip(paths.iter())
        .zip(metas)
        .zip(metrics)
        .enumerate()
        .map(|(i, (((file, path), meta), metrics))| Run {
            file: file.clone(),
            path: local_path(path).map(|p| p.display().to_string()).unwrap_or_else(|| path.clone()),
            meta,
            method: method_of.get(&i).copied(),
            metrics,
        })
        .collect();

    let started = Instant::now();
    let lookup = tables::SampleLookup::new(&samples, &files);
    let datasets = tables::datasets(dir, results, &lookup, &mut notes);
    let mut proteins = tables::proteins(dir, results);
    let mut peptides = tables::peptides(dir, results);
    let crosslinks = tables::crosslinks(dir);
    let sites = tables::sites(dir);
    // the proteins' names, genes, organisms and lengths from the FASTA, and
    // the sequences of the groups' first proteins for their coverage
    let ids = tables::protein_ids(&datasets, &[proteins.as_ref(), peptides.as_ref(), crosslinks.as_ref(), sites.as_ref()]);
    let mut leads: HashSet<String> = HashSet::new();
    for table in [proteins.as_ref(), peptides.as_ref()].into_iter().flatten() {
        if let Some(groups) = table.text("group") {
            for g in groups {
                leads.extend(g.split(';').filter(|g| !g.is_empty()).map(|g| tables::lead(g).to_string()));
            }
        }
    }
    let fasta = tables::Fasta::read(results, &ids, &leads);
    if let (Some(p), Some(pep)) = (proteins.as_mut(), peptides.as_mut()) {
        tables::coverage(p, pep, &fasta);
    }
    // the groups' weights, isoelectric points and theoretical peptides; the
    // peptides' lengths and modifications, by the search's own settings
    if let Some(p) = proteins.as_mut() {
        properties::protein_properties(p, &fasta, results);
    }
    let catalog = properties::Catalog::of(results);
    if let Some(pep) = peptides.as_mut() {
        properties::peptide_properties(pep, catalog.as_ref());
    }
    log::info!("results explorer: read the results tables in {:.1} s", started.elapsed().as_secs_f32());
    let started = Instant::now();
    let diagnostics = diagnostics::collect(dir, &files);
    log::info!("results explorer: the search's diagnostics in {:.1} s", started.elapsed().as_secs_f32());

    let mut quant = Vec::new();
    for d in &datasets {
        let kind = d.quant;
        if !quant.contains(&kind) {
            quant.push(kind);
        }
    }
    let mut settings = results.clone();
    if let Some(obj) = settings.as_object_mut() {
        obj.remove("qc");
        obj.remove("output_paths");
        obj.remove("mzml_paths");
    }
    Ok(Data {
        schema: SCHEMA,
        xnova: results["version"].as_str().unwrap_or("").to_string(),
        created: now_utc(),
        experiment: Experiment {
            name: dir.file_name().map(|n| n.to_string_lossy().into_owned()).unwrap_or_default(),
            folder: dir.display().to_string(),
            search: if results["crosslink"].is_object() { "crosslink" } else { "linear" },
            quant,
        },
        settings,
        qc: results.get("qc").cloned().unwrap_or(Value::Null),
        runs,
        samples,
        methods,
        datasets,
        proteins,
        peptides,
        crosslinks,
        sites,
        protein_info: fasta.info,
        modifications: catalog.map(|c| c.mods).unwrap_or_default(),
        notes,
        diagnostics,
    })
}

/// Write `explorer.html` into the results folder `dir`, whose search
/// settings and files are `results` (`results.json`)
pub fn write(dir: &Path, results: &Value) -> anyhow::Result<PathBuf> {
    let started = Instant::now();
    let data = collect(dir, results)?;
    // every table as Parquet (Delta Lake tables), for other tools and large experiments
    let folder = dir.join("explorer");
    let files = parquet::write_all(&folder, &data).with_context(|| format!("writing {}", folder.display()))?;
    let values: usize = data.datasets.iter().map(|d| d.ids.len() * d.samples.len()).sum();
    let title = format!("{} - XNova results explorer", data.experiment.name);
    let (html, embedded) = if values <= EMBED_VALUES {
        let json = serde_json::to_vec(&data)?;
        (page(&title, Some(&json))?, Some(json.len()))
    } else {
        (page(&title, None)?, None)
    };
    let path = dir.join(FILE_NAME);
    std::fs::write(&path, html.as_bytes()).with_context(|| format!("writing {}", path.display()))?;
    match embedded {
        Some(json) => log::info!(
            "results explorer: {} ({:.1} MB; data {:.1} MB before compression) and {files} Parquet tables in {} in {:.1} s",
            path.display(),
            html.len() as f64 / 1e6,
            json as f64 / 1e6,
            folder.display(),
            started.elapsed().as_secs_f32()
        ),
        None => log::info!(
            "results explorer: {} reads its {} quantities from {files} Parquet tables in {} (open it from XNova, or choose that folder in the page) in {:.1} s",
            path.display(),
            values,
            folder.display(),
            started.elapsed().as_secs_f32()
        ),
    }
    for note in &data.notes {
        log::info!("results explorer: {note}");
    }
    Ok(path)
}

/// `sage --explorer <folder>`: the explorer of a folder searched before
pub fn rebuild(dir: &Path) -> anyhow::Result<PathBuf> {
    // the folder's full path: the page names it, and keeps its changes under it
    let dir = &std::path::absolute(dir).unwrap_or_else(|_| dir.to_path_buf());
    let json = dir.join("results.json");
    let bytes = std::fs::read(&json).with_context(|| format!("reading {}", json.display()))?;
    let results: Value = serde_json::from_slice(&bytes).with_context(|| format!("parsing {}", json.display()))?;
    write(dir, &results)
}

/// At the end of a search: the explorer of its results folder. A failure is
/// a warning; it never fails the search. Results in cloud storage get none.
pub fn after_search(search: &crate::input::Search) {
    let Ok(dir) = search.output_directory.to_file_path() else {
        log::info!("results explorer: not written for results outside this computer ({})", search.output_directory);
        return;
    };
    let results = match serde_json::to_value(search) {
        Ok(v) => v,
        Err(e) => {
            log::warn!("results explorer: not written ({e})");
            return;
        }
    };
    if let Err(e) = write(&dir, &results) {
        log::warn!("results explorer: not written ({e:#})");
    }
}

#[cfg(test)]
mod test {
    use super::*;

    #[test]
    fn file_names_and_paths() {
        assert_eq!(file_name("file:///E:/Claude%20Projects/x/a11849_human.raw"), "a11849_human.raw");
        assert_eq!(file_name("C:\\data\\run1.d\\"), "run1.d");
        assert_eq!(stem("run1.mzML.gz"), "run1");
        assert_eq!(stem("A.raw"), "A");
        assert_eq!(
            local_path("file:///E:/Claude%20Projects/x/a.raw").unwrap(),
            PathBuf::from("E:/Claude Projects/x/a.raw")
        );
        assert_eq!(local_path("C:\\x\\a.raw").unwrap(), PathBuf::from("C:\\x\\a.raw"));
        assert!(local_path("s3://bucket/a.mzML").is_none());
    }

    #[test]
    fn utc_time_reads_as_a_date() {
        let t = now_utc();
        assert_eq!(t.len(), "2026-12-13 15:04 UTC".len(), "{t}");
        assert!(t.starts_with("20"), "{t}");
    }

    /// The page carries the data as gzip + base64, and its code once
    #[test]
    fn the_page_holds_the_data() {
        let folder = page("t", None).unwrap();
        assert!(folder.contains(r#"<meta name="xnova-data" content="folder">"#) && folder.contains(">FOLDER</script>"));
        let html = page("<b>exp</b>", Some(br#"{"schema":1}"#)).unwrap();
        assert!(html.contains(r#"<meta name="xnova-data" content="embedded">"#));
        assert!(html.contains("&lt;b&gt;exp&lt;/b&gt;"));
        assert!(!html.contains("XNOVA:DATA") && !html.contains("/*XNOVA:JS*/") && !html.contains("/*XNOVA:CSS*/"));
        let start = html.find("id=\"xnova-data\"").unwrap();
        let open = start + html[start..].find('>').unwrap() + 1;
        let close = open + html[open..].find('<').unwrap();
        let bytes = base64::decode(html[open..close].trim()).unwrap();
        let mut text = String::new();
        std::io::Read::read_to_string(&mut flate2::read::GzDecoder::new(&bytes[..]), &mut text).unwrap();
        assert_eq!(text, r#"{"schema":1}"#);
    }

    #[test]
    fn a_design_without_a_table_is_one_sample_per_file() {
        let dir = std::env::temp_dir().join(format!("xnova-explorer-design-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let _ = std::fs::remove_file(dir.join("design.tsv"));
        let files = vec!["a.raw".to_string(), "b.raw".to_string()];
        let samples = read_design(&dir, &files);
        assert_eq!(samples.iter().map(|s| s.name.as_str()).collect::<Vec<_>>(), ["a", "b"]);
        assert_eq!(samples[1].runs, [1]);

        std::fs::write(
            dir.join("design.tsv"),
            "file\ttype\tplex\tfraction\ttech_rep\tbatch\tchannel\trole\tsample\tcondition\tbio_rep\n\
             a.raw\tsample\t\t1\t\t\t\t\tS1\tctrl\t1\n\
             b.raw\tsample\t\t2\t\t\t\t\tS1\tctrl\t1\n\
             c.raw\tqc\t\t\t\t\t\t\tQC1\t\t\n",
        )
        .unwrap();
        let files = vec!["a.raw".to_string(), "b.raw".to_string(), "c.raw".to_string()];
        let samples = read_design(&dir, &files);
        assert_eq!(samples.len(), 2, "two fractions of one sample");
        assert_eq!(samples[0].runs, [0, 1]);
        assert_eq!(samples[0].condition, "ctrl");
        assert_eq!(samples[1].kind, "qc");
        assert_eq!(samples[1].condition, "QC1", "no condition: the sample's name");
        std::fs::remove_dir_all(&dir).ok();
    }
}
