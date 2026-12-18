//! The results folder's tables as the page needs them: each run's QC
//! metrics, the quantification matrices (label-free, TMT, SILAC, crosslink
//! pairs), the protein, peptide and crosslink tables, and the proteins'
//! names, genes, organisms and lengths from the FASTA.

use super::Sample;
use serde::{Serialize, Serializer};
use serde_json::Value;
use std::collections::{BTreeMap, HashMap, HashSet};
use std::hash::{Hash, Hasher};
use std::io::BufRead;
use std::path::{Path, PathBuf};

/// A matrix above this many values (rows x samples) is left out: the page
/// could not hold it in a browser's memory
const MAX_VALUES: usize = 150_000_000;
/// Values kept per run for a median (a random sample of them beyond)
const SAMPLE: usize = 20_000;

/// A tab- or comma-separated table, read row by row
pub struct Tsv {
    reader: csv::Reader<std::fs::File>,
    headers: Vec<String>,
    record: csv::ByteRecord,
}

pub struct Row<'a>(&'a csv::ByteRecord);

impl<'a> Row<'a> {
    pub fn get(&self, i: usize) -> Option<&'a str> {
        self.0.get(i).and_then(|b| std::str::from_utf8(b).ok())
    }
    pub fn text(&self, c: Option<usize>) -> &'a str {
        c.and_then(|c| self.get(c)).unwrap_or("").trim()
    }
    pub fn num(&self, c: Option<usize>) -> f64 {
        c.and_then(|c| self.get(c)).and_then(|s| s.trim().parse().ok()).unwrap_or(f64::NAN)
    }
}

impl Tsv {
    pub fn open(path: &Path) -> Option<Self> {
        Self::with(path, b'\t', false)
    }
    pub fn open_csv(path: &Path) -> Option<Self> {
        Self::with(path, b',', true)
    }
    fn with(path: &Path, delimiter: u8, quoting: bool) -> Option<Self> {
        let mut reader = csv::ReaderBuilder::new()
            .delimiter(delimiter)
            .quoting(quoting)
            .flexible(true)
            .from_path(path)
            .ok()?;
        let headers = reader.headers().ok()?.iter().map(|h| h.trim_start_matches('\u{feff}').trim().to_string()).collect();
        Some(Self { reader, headers, record: csv::ByteRecord::new() })
    }
    pub fn col(&self, name: &str) -> Option<usize> {
        self.headers.iter().position(|h| h == name)
    }
    /// The first of `names` the table has
    pub fn col_of(&self, names: &[&str]) -> Option<usize> {
        names.iter().find_map(|n| self.col(n))
    }
    pub fn headers(&self) -> &[String] {
        &self.headers
    }
    #[allow(clippy::should_implement_trait)]
    pub fn next(&mut self) -> Option<Row<'_>> {
        match self.reader.read_byte_record(&mut self.record) {
            Ok(true) => Some(Row(&self.record)),
            _ => None,
        }
    }
}

/// `x` to `digits` significant digits (smaller JSON, same plots)
pub fn sig(x: f64, digits: i32) -> f64 {
    if !x.is_finite() || x == 0.0 {
        return x;
    }
    let scale = 10f64.powi(digits - 1 - x.abs().log10().floor() as i32);
    if !scale.is_finite() || scale == 0.0 {
        return x;
    }
    (x * scale).round() / scale
}

/// The first protein of a group: `a;b` and `sp|A|X/sp|B|Y` give `a`, `sp|A|X`
pub fn lead(group: &str) -> &str {
    let first = group.split(';').next().unwrap_or(group).trim();
    if let Some(i) = first.find('/') {
        if first[i + 1..].contains('|') {
            return &first[..i];
        }
    }
    first
}

fn hash<T: Hash + ?Sized>(t: &T) -> u64 {
    let mut h = std::collections::hash_map::DefaultHasher::new();
    t.hash(&mut h);
    h.finish()
}

/// Up to [`SAMPLE`] values, a uniform random sample beyond (reservoir sampling)
struct Reservoir {
    values: Vec<f32>,
    seen: u64,
    state: u64,
}

impl Reservoir {
    fn new(seed: u64) -> Self {
        Self { values: Vec::new(), seen: 0, state: seed.wrapping_mul(0x9E37_79B9_7F4A_7C15) | 1 }
    }
    fn push(&mut self, v: f32) {
        if !v.is_finite() {
            return;
        }
        self.seen += 1;
        if self.values.len() < SAMPLE {
            self.values.push(v);
            return;
        }
        // xorshift64
        self.state ^= self.state << 13;
        self.state ^= self.state >> 7;
        self.state ^= self.state << 17;
        let j = (self.state % self.seen) as usize;
        if j < SAMPLE {
            self.values[j] = v;
        }
    }
    /// The `q` quantile (0.5: the median)
    fn quantile(&mut self, q: f64) -> Option<f64> {
        if self.values.is_empty() {
            return None;
        }
        self.values.sort_by(f32::total_cmp);
        let at = ((self.values.len() - 1) as f64 * q).round() as usize;
        Some(self.values[at] as f64)
    }
}

/// Each run's QC metrics, by name: identifications at 1% FDR, mass errors,
/// retention-time shift, charges, missed cleavages, peak widths and
/// match-between-runs from the results tables
pub fn run_metrics(dir: &Path, files: &[String], results: &Value) -> Vec<BTreeMap<&'static str, f64>> {
    let mut out: Vec<BTreeMap<&'static str, f64>> = vec![BTreeMap::new(); files.len()];
    let index: HashMap<&str, usize> = files.iter().enumerate().map(|(i, f)| (f.as_str(), i)).collect();
    let n = files.len();

    if let Some(mut tsv) = Tsv::open(&dir.join("results.sage.tsv")) {
        let file = tsv.col("filename");
        let label = tsv.col("label");
        let spectrum_q = tsv.col("spectrum_q");
        let peptide_q = tsv.col("peptide_q");
        let protein_q = tsv.col_of(&["protein_group_q", "protein_q"]);
        let peptide = tsv.col("peptide");
        let proteins = tsv.col_of(&["protein_groups", "proteins"]);
        let ppm = tsv.col("precursor_ppm");
        let fragment = tsv.col("fragment_ppm");
        let rt = tsv.col("rt");
        let charge = tsv.col("charge");
        let mut psms = vec![0u64; n];
        let mut charges = vec![[0u64; 3]; n];
        let mut peptides: Vec<HashSet<u64>> = vec![HashSet::new(); n];
        let mut groups: Vec<HashSet<u64>> = vec![HashSet::new(); n];
        let mut ppms: Vec<Reservoir> = (0..n).map(|i| Reservoir::new(i as u64 + 1)).collect();
        let mut fragments: Vec<Reservoir> = (0..n).map(|i| Reservoir::new(i as u64 + 7)).collect();
        // retention times: each peptide's mean over the runs, and each run's
        // (peptide, time) pairs, to measure the run's shift from the mean
        let mut mean_rt: HashMap<u64, (f64, u32)> = HashMap::new();
        let mut run_rts: Vec<Vec<(u64, f32)>> = vec![Vec::new(); n];
        let mut seen_rts = vec![0u64; n];
        let mut state = 0x2545_F491_4F6C_DD1Du64;
        while let Some(row) = tsv.next() {
            let Some(&f) = index.get(row.text(file)) else { continue };
            if row.text(label) != "1" {
                continue;
            }
            if row.num(spectrum_q) <= 0.01 {
                psms[f] += 1;
                ppms[f].push(row.num(ppm) as f32);
                fragments[f].push(row.num(fragment) as f32);
                match row.num(charge) as i64 {
                    ..=2 => charges[f][0] += 1,
                    3 => charges[f][1] += 1,
                    _ => charges[f][2] += 1,
                }
            }
            if row.num(peptide_q) <= 0.01 {
                let p = hash(row.text(peptide));
                peptides[f].insert(p);
                let t = row.num(rt);
                if t.is_finite() {
                    let e = mean_rt.entry(p).or_insert((0.0, 0));
                    e.0 += t;
                    e.1 += 1;
                    seen_rts[f] += 1;
                    if run_rts[f].len() < SAMPLE {
                        run_rts[f].push((p, t as f32));
                    } else {
                        state ^= state << 13;
                        state ^= state >> 7;
                        state ^= state << 17;
                        let j = (state % seen_rts[f]) as usize;
                        if j < SAMPLE {
                            run_rts[f][j] = (p, t as f32);
                        }
                    }
                }
            }
            if row.num(protein_q) <= 0.01 {
                for g in row.text(proteins).split(';').filter(|g| !g.is_empty()) {
                    groups[f].insert(hash(g));
                }
            }
        }
        for f in 0..n {
            if psms[f] == 0 && peptides[f].is_empty() {
                continue;
            }
            let m = &mut out[f];
            m.insert("psms", psms[f] as f64);
            m.insert("peptides", peptides[f].len() as f64);
            m.insert("proteins", groups[f].len() as f64);
            if let (Some(lo), Some(mid), Some(hi)) = (ppms[f].quantile(0.25), ppms[f].quantile(0.5), ppms[f].quantile(0.75)) {
                m.insert("precursor_ppm", sig(mid, 4));
                m.insert("precursor_ppm_iqr", sig(hi - lo, 4));
            }
            if let Some(mid) = fragments[f].quantile(0.5) {
                m.insert("fragment_ppm", sig(mid, 4));
            }
            let total: u64 = charges[f].iter().sum();
            if total > 0 {
                m.insert("charge_2", sig(100.0 * charges[f][0] as f64 / total as f64, 4));
                m.insert("charge_3", sig(100.0 * charges[f][1] as f64 / total as f64, 4));
                m.insert("charge_4plus", sig(100.0 * charges[f][2] as f64 / total as f64, 4));
            }
            // the shift from each peptide's mean time, over peptides seen in more than one run
            let mut shifts: Vec<f64> = run_rts[f]
                .iter()
                .filter_map(|(p, t)| mean_rt.get(p).filter(|e| e.1 > 1).map(|e| *t as f64 - e.0 / e.1 as f64))
                .collect();
            if shifts.len() >= 20 {
                shifts.sort_by(f64::total_cmp);
                m.insert("rt_shift", sig(shifts[shifts.len() / 2], 4));
            }
        }
    }

    if let Some(mut tsv) = Tsv::open(&dir.join("lfq_long.tsv")) {
        let file = tsv.col("filename");
        let intensity = tsv.col("intensity");
        let confirmed = tsv.col("ms2_confirmed");
        let fwhm = tsv.col("fwhm");
        let mut quantified = vec![0u64; n];
        let mut transferred = vec![0u64; n];
        let mut widths: Vec<Reservoir> = (0..n).map(|i| Reservoir::new(i as u64 + 11)).collect();
        while let Some(row) = tsv.next() {
            let Some(&f) = index.get(row.text(file)) else { continue };
            if !(row.num(intensity) > 0.0) {
                continue;
            }
            quantified[f] += 1;
            if row.text(confirmed) == "0" {
                transferred[f] += 1;
            }
            widths[f].push((row.num(fwhm) * 60.0) as f32);
        }
        for f in 0..n {
            if quantified[f] == 0 {
                continue;
            }
            out[f].insert("precursors", quantified[f] as f64);
            out[f].insert("mbr", sig(100.0 * transferred[f] as f64 / quantified[f] as f64, 4));
            if let Some(w) = widths[f].quantile(0.5) {
                out[f].insert("fwhm", sig(w, 4));
            }
        }
    }

    if let Some(mut tsv) = Tsv::open(&dir.join("crosslinks.sage.tsv")) {
        let file = tsv.col("filename");
        let label = tsv.col("label");
        let spectrum_q = tsv.col("spectrum_q");
        let crosslink_q = tsv.col("crosslink_q");
        let (pa, pb, la, lb) = (tsv.col("peptide_a"), tsv.col("peptide_b"), tsv.col("link_a"), tsv.col("link_b"));
        let ppm = tsv.col("precursor_ppm");
        let mut csms = vec![0u64; n];
        let mut unique: Vec<HashSet<u64>> = vec![HashSet::new(); n];
        let mut ppms: Vec<Reservoir> = (0..n).map(|i| Reservoir::new(i as u64 + 13)).collect();
        while let Some(row) = tsv.next() {
            let Some(&f) = index.get(row.text(file)) else { continue };
            if row.text(label) != "1" {
                continue;
            }
            if row.num(spectrum_q) <= 0.01 {
                csms[f] += 1;
                ppms[f].push(row.num(ppm) as f32);
            }
            if row.num(crosslink_q) <= 0.01 {
                unique[f].insert(hash(&(row.text(pa), row.text(pb), row.text(la), row.text(lb))));
            }
        }
        for f in 0..n {
            if csms[f] == 0 && unique[f].is_empty() {
                continue;
            }
            out[f].insert("csms", csms[f] as f64);
            out[f].insert("crosslinks", unique[f].len() as f64);
            if let Some(mid) = ppms[f].quantile(0.5) {
                out[f].insert("csm_ppm", sig(mid, 4));
            }
        }
    }

    if let Some(rows) = results["qc"]["digestion"].as_array() {
        for row in rows {
            let (Some(file), Some(pct)) = (row["file"].as_str(), row["missed_cleavage_pct"].as_f64()) else { continue };
            if let Some(&f) = index.get(file) {
                out[f].insert("missed_cleavages", sig(pct, 4));
            }
        }
    }
    out
}

/// A table column: text or numbers (`null` for none)
pub enum Values {
    Text(Vec<String>),
    Num(Vec<f64>),
}

impl Serialize for Values {
    fn serialize<S: Serializer>(&self, s: S) -> Result<S::Ok, S::Error> {
        match self {
            Values::Text(v) => v.serialize(s),
            Values::Num(v) => v.serialize(s),
        }
    }
}

#[derive(Serialize)]
pub struct Column {
    pub name: &'static str,
    pub values: Values,
}

#[derive(Serialize, Default)]
pub struct Table {
    pub columns: Vec<Column>,
}

impl Table {
    pub fn len(&self) -> usize {
        self.columns.first().map_or(0, |c| match &c.values {
            Values::Text(v) => v.len(),
            Values::Num(v) => v.len(),
        })
    }
    pub fn text(&self, name: &str) -> Option<&Vec<String>> {
        self.columns.iter().find(|c| c.name == name).and_then(|c| match &c.values {
            Values::Text(v) => Some(v),
            _ => None,
        })
    }
}

/// Columns read from a table: `(name in the page, column in the file, numeric)`
fn read_table(
    tsv: &mut Tsv,
    columns: &[(&'static str, &[&str], bool)],
    mut keep: impl FnMut(&Row) -> bool,
) -> Table {
    let cols: Vec<Option<usize>> = columns.iter().map(|(_, names, _)| tsv.col_of(names)).collect();
    let mut values: Vec<Values> = columns
        .iter()
        .map(|(_, _, numeric)| if *numeric { Values::Num(Vec::new()) } else { Values::Text(Vec::new()) })
        .collect();
    while let Some(row) = tsv.next() {
        if !keep(&row) {
            continue;
        }
        for (v, c) in values.iter_mut().zip(&cols) {
            match v {
                Values::Num(v) => v.push(sig(row.num(*c), 6)),
                Values::Text(v) => v.push(row.text(*c).to_string()),
            }
        }
    }
    Table {
        columns: columns
            .iter()
            .zip(values)
            .zip(cols)
            .filter(|(_, c)| c.is_some())
            .map(|(((name, _, _), values), _)| Column { name, values })
            .collect(),
    }
}

/// Whether every protein of a group is a decoy
fn decoy(group: &str, tag: &str) -> bool {
    !tag.is_empty() && group.split(';').filter(|p| !p.is_empty()).all(|p| p.trim().starts_with(tag))
}

fn decoy_tag(results: &Value) -> String {
    results["database"]["decoy_tag"].as_str().unwrap_or("rev_").to_string()
}

/// The protein groups at 1% FDR (`proteins.sage.tsv`)
pub fn proteins(dir: &Path, results: &Value) -> Option<Table> {
    let mut tsv = Tsv::open(&dir.join("proteins.sage.tsv"))?;
    let tag = decoy_tag(results);
    let group = tsv.col("protein_group");
    let q = tsv.col("protein_group_q");
    let mut table = read_table(
        &mut tsv,
        &[
            ("group", &["protein_group"], false),
            ("members", &["num_proteins"], true),
            ("q", &["protein_group_q"], true),
            ("peptides", &["peptides"], true),
            ("unique_peptides", &["unique_peptides"], true),
            ("psms", &["psms"], true),
        ],
        |row| row.num(q) <= 0.01 && !decoy(row.text(group), &tag),
    );
    if table.len() == 0 {
        return None;
    }
    let leads: Vec<String> = table.text("group")?.iter().map(|g| lead(g).to_string()).collect();
    table.columns.insert(0, Column { name: "protein", values: Values::Text(leads) });
    Some(table)
}

/// The peptides at 1% FDR (`peptides.sage.tsv`)
pub fn peptides(dir: &Path, results: &Value) -> Option<Table> {
    let mut tsv = Tsv::open(&dir.join("peptides.sage.tsv"))?;
    let tag = decoy_tag(results);
    let proteins = tsv.col("proteins");
    let q = tsv.col("peptide_q");
    // a peptide's abundance: the mean of its intensities in the runs that measured it
    let intensities: Vec<usize> =
        tsv.headers().iter().enumerate().filter(|(_, h)| h.starts_with("intensity:")).map(|(i, _)| i).collect();
    let mut abundance = Vec::new();
    let mut table = read_table(
        &mut tsv,
        &[
            ("peptide", &["peptide"], false),
            ("sequence", &["sequence"], false),
            ("proteins", &["proteins"], false),
            ("group", &["protein_groups"], false),
            ("charges", &["charges"], false),
            ("missed_cleavages", &["missed_cleavages"], true),
            ("psms", &["psms"], true),
            ("q", &["peptide_q"], true),
            ("protein_q", &["protein_group_q", "protein_q"], true),
            ("score", &["hyperscore"], true),
            ("rt", &["rt"], true),
            ("mz", &["calc_mz"], true),
            ("proteins_n", &["num_proteins"], true),
            ("groups_n", &["num_protein_groups"], true),
        ],
        |row| {
            let keep = row.num(q) <= 0.01 && !decoy(row.text(proteins), &tag);
            if keep {
                let v: Vec<f64> = intensities.iter().map(|&c| row.num(Some(c))).filter(|x| *x > 0.0).collect();
                abundance.push(if v.is_empty() { f64::NAN } else { sig(v.iter().sum::<f64>() / v.len() as f64, 5) });
            }
            keep
        },
    );
    if table.len() == 0 {
        return None;
    }
    if abundance.iter().any(|a| a.is_finite()) {
        table.columns.push(Column { name: "abundance", values: Values::Num(abundance) });
    }
    let leads: Vec<String> = table.text("proteins")?.iter().map(|g| lead(g).to_string()).collect();
    table.columns.insert(2, Column { name: "protein", values: Values::Text(leads) });
    // the proteins each peptide's quantity counts for (empty: none)
    if let (Some(quant), Some(seqs)) = (peptide_quant(dir, results), table.text("sequence")) {
        let values = seqs.iter().map(|s| quant.get(s).cloned().unwrap_or_default()).collect();
        table.columns.push(Column { name: "quant", values: Values::Text(values) });
    }
    Some(table)
}

/// The proteins each peptide sequence's quantity counts for, `;`-separated:
/// label-free, as the protein quantities chose their peptides
/// (`lfq_settings.proteins.uniqueness`: its razor protein, only a unique
/// peptide's protein, or every protein it maps to), when it has an intensity
/// in a sample (`combined_peptide.tsv`); TMT, the proteins of its PSMs that
/// TMT-Integrator used (`tmt_psms.tsv`). None without either table
pub fn peptide_quant(dir: &Path, results: &Value) -> Option<HashMap<String, String>> {
    let mut out: HashMap<String, String> = HashMap::new();
    let mut found = false;
    if let Some(mut tsv) = Tsv::open(&dir.join("combined_peptide.tsv")) {
        found = true;
        let uniqueness = results["quant"]["lfq_settings"]["proteins"]["uniqueness"].as_str().unwrap_or("unique_razor").to_string();
        let (seq, protein, mapped) = (tsv.col("Peptide Sequence"), tsv.col("Protein"), tsv.col("Mapped Proteins"));
        let intensities: Vec<usize> = tsv
            .headers()
            .iter()
            .enumerate()
            .filter(|(_, h)| h.ends_with(" Intensity") && !h.ends_with("MaxLFQ Intensity"))
            .map(|(i, _)| i)
            .collect();
        while let Some(row) = tsv.next() {
            if !intensities.iter().any(|&c| row.num(Some(c)) > 0.0) {
                continue;
            }
            let others: Vec<&str> = row.text(mapped).split([',', ';']).map(str::trim).filter(|p| !p.is_empty()).collect();
            let razor = row.text(protein);
            let proteins: Vec<&str> = match uniqueness.as_str() {
                "unique" if !others.is_empty() => Vec::new(),
                "all" => std::iter::once(razor).chain(others).collect(),
                _ => vec![razor],
            };
            let proteins: Vec<&str> = proteins.into_iter().filter(|p| !p.is_empty()).collect();
            if !proteins.is_empty() {
                out.insert(row.text(seq).to_string(), proteins.join(";"));
            }
        }
    }
    if let Some(mut tsv) = Tsv::open(&dir.join("tmt_psms.tsv")) {
        found = true;
        let (seq, protein, used) = (tsv.col("peptide"), tsv.col("protein"), tsv.col("used"));
        while let Some(row) = tsv.next() {
            if row.text(used) != "used" {
                continue;
            }
            let entry = out.entry(row.text(seq).to_string()).or_default();
            let p = row.text(protein);
            if !p.is_empty() && !entry.split(';').any(|x| x == p) {
                if !entry.is_empty() {
                    entry.push(';');
                }
                entry.push_str(p);
            }
        }
    }
    found.then_some(out)
}

/// Localized modification sites: `sites.tsv` (localization), else the
/// label-free site report `lfq_sites.tsv`
pub fn sites(dir: &Path) -> Option<Table> {
    let (mut tsv, source) = match Tsv::open(&dir.join("sites.tsv")) {
        Some(t) => (t, "sites.tsv"),
        None => (Tsv::open(&dir.join("lfq_sites.tsv"))?, "lfq_sites.tsv"),
    };
    let table = read_table(
        &mut tsv,
        &[
            ("protein", &["protein"], false),
            ("position", &["position"], true),
            ("residue", &["residue"], false),
            ("modification", &["modification"], false),
            ("probability", &["probability"], true),
            ("localization_q", &["localization_q"], true),
            ("site_q", &["site_q"], true),
            ("psms", &["psms"], true),
            ("peptides", &["peptides"], true),
        ],
        |_| true,
    );
    log::debug!("results explorer: {} sites from {source}", table.len());
    (table.len() > 0).then_some(table)
}

/// The unique crosslinks (`crosslinks_unique.csv`)
pub fn crosslinks(dir: &Path) -> Option<Table> {
    let mut csv = Tsv::open_csv(&dir.join("crosslinks_unique.csv"))?;
    let mut table = read_table(
        &mut csv,
        &[
            ("confidence", &["Confidence"], false),
            ("q", &["Crosslink q-value"], true),
            ("csms", &["CSMs at 1% FDR"], true),
            ("csms_5", &["CSMs at 5% FDR"], true),
            ("type", &["Crosslink type"], false),
            ("topology", &["Topology"], false),
            ("sequence", &["Sequence"], false),
            ("sites", &["Crosslinks"], false),
            ("score", &["Best score"], true),
            ("charges", &["Charges"], false),
            ("files", &["Spectrum files"], true),
            ("linker", &["Crosslinker"], false),
            ("peptide_a", &["Peptide A"], false),
            ("proteins_a", &["Proteins A"], false),
            ("site_a", &["Protein link sites A"], false),
            ("peptide_b", &["Peptide B"], false),
            ("proteins_b", &["Proteins B"], false),
            ("site_b", &["Protein link sites B"], false),
            ("best_file", &["Best CSM spectrum file"], false),
            ("best_scan", &["Best CSM scan"], false),
        ],
        |_| true,
    );
    if table.len() == 0 {
        return None;
    }
    for (from, to) in [("proteins_a", "protein_a"), ("proteins_b", "protein_b")] {
        if let Some(leads) = table.text(from).map(|v| v.iter().map(|g| lead(g).to_string()).collect::<Vec<_>>()) {
            table.columns.push(Column { name: to, values: Values::Text(leads) });
        }
    }
    Some(table)
}

/// Sample names from the names a table's columns use: the design's sample
/// names, file names, or file names without their extension
pub struct SampleLookup {
    names: HashSet<String>,
    by_file: HashMap<String, String>,
}

impl SampleLookup {
    pub fn new(samples: &[Sample], files: &[String]) -> Self {
        let mut by_file = HashMap::new();
        for s in samples {
            for &r in &s.runs {
                if let Some(f) = files.get(r) {
                    by_file.entry(f.clone()).or_insert_with(|| s.name.clone());
                    by_file.entry(super::stem(f)).or_insert_with(|| s.name.clone());
                }
            }
        }
        Self { names: samples.iter().map(|s| s.name.clone()).collect(), by_file }
    }
    pub fn resolve(&self, name: &str) -> Option<String> {
        let name = name.trim();
        if self.names.contains(name) {
            return Some(name.to_string());
        }
        self.by_file.get(name).cloned()
    }
}

/// A quantification matrix: rows (proteins, peptides, crosslink pairs) by samples
#[derive(Serialize)]
pub struct Dataset {
    pub id: String,
    pub label: String,
    /// `protein`, `gene`, `peptide`, `site`, `residue_pair`, `protein_pair`
    pub level: &'static str,
    /// `intensity` (linear), `log2` or `log2ratio`
    pub scale: &'static str,
    /// `lfq`, `tmt`, `silac`
    pub quant: &'static str,
    pub source: String,
    pub samples: Vec<String>,
    pub ids: Vec<String>,
    /// Each row's protein (the first of its group)
    pub protein: Vec<String>,
    /// More per-row text: the other protein of a crosslink pair, link type ...
    #[serde(skip_serializing_if = "BTreeMap::is_empty")]
    pub extra: BTreeMap<&'static str, Vec<String>>,
    /// Rows x samples, row by row; `null` where missing
    pub values: Vec<f32>,
}

/// Value columns found in a header: `(sample, column)` for headers
/// `<sample><suffix>` whose sample the design knows
fn sample_columns(headers: &[String], suffix: &str, lookup: &SampleLookup) -> Vec<(String, usize)> {
    let mut out: Vec<(String, usize)> = Vec::new();
    for (i, h) in headers.iter().enumerate() {
        let Some(name) = h.strip_suffix(suffix) else { continue };
        if let Some(sample) = lookup.resolve(name) {
            if !out.iter().any(|(s, _)| *s == sample) {
                out.push((sample, i));
            }
        }
    }
    out
}

struct Matrix {
    ids: Vec<String>,
    protein: Vec<String>,
    extra: BTreeMap<&'static str, Vec<String>>,
    values: Vec<f32>,
}

/// Read a matrix: `id(row)`, `protein(row)`, extra text columns, and the
/// value columns (`transform` turns a cell into the stored value; a sample
/// with several columns sums them)
fn read_matrix(
    tsv: &mut Tsv,
    columns: &[(String, usize)],
    samples: &[String],
    id: impl Fn(&Row) -> String,
    protein: impl Fn(&Row) -> String,
    extra: &[(&'static str, Option<usize>)],
    transform: impl Fn(f64) -> f64,
) -> Matrix {
    let at: Vec<usize> = columns.iter().map(|(s, _)| samples.iter().position(|x| x == s).unwrap()).collect();
    let mut m = Matrix { ids: Vec::new(), protein: Vec::new(), extra: BTreeMap::new(), values: Vec::new() };
    let mut row_values = vec![f64::NAN; samples.len()];
    while let Some(row) = tsv.next() {
        row_values.iter_mut().for_each(|v| *v = f64::NAN);
        for ((_, c), &s) in columns.iter().zip(&at) {
            let v = transform(row.num(Some(*c)));
            if v.is_finite() {
                row_values[s] = if row_values[s].is_finite() { row_values[s] + v } else { v };
            }
        }
        if row_values.iter().all(|v| !v.is_finite()) {
            continue;
        }
        m.ids.push(id(&row));
        m.protein.push(protein(&row));
        for (name, c) in extra {
            m.extra.entry(name).or_default().push(row.text(*c).to_string());
        }
        m.values.extend(row_values.iter().map(|&v| sig(v, 6) as f32));
    }
    m
}

fn positive(v: f64) -> f64 {
    if v > 0.0 && v.is_finite() {
        v
    } else {
        f64::NAN
    }
}

/// The distinct samples of `columns`, in order
fn samples_of(columns: &[(String, usize)]) -> Vec<String> {
    let mut out: Vec<String> = Vec::new();
    for (s, _) in columns {
        if !out.contains(s) {
            out.push(s.clone());
        }
    }
    out
}

/// The cells of `columns` that hold a positive number (in the first 200,000 rows)
fn positives(path: &Path, columns: &[(String, usize)]) -> usize {
    let Some(mut tsv) = Tsv::open(path) else { return 0 };
    let (mut rows, mut n) = (0, 0);
    while let Some(row) = tsv.next() {
        n += columns.iter().filter(|(_, c)| row.num(Some(*c)) > 0.0).count();
        rows += 1;
        if rows > 200_000 {
            break;
        }
    }
    n
}

/// Of two sets of value columns, the one with more values
fn fuller(path: &Path, a: Vec<(String, usize)>, b: Vec<(String, usize)>) -> (Vec<(String, usize)>, bool) {
    if a.is_empty() {
        return (b, false);
    }
    if b.is_empty() || positives(path, &a) >= positives(path, &b) {
        (a, true)
    } else {
        (b, false)
    }
}

fn push(out: &mut Vec<Dataset>, notes: &mut Vec<String>, d: Dataset) {
    if d.ids.is_empty() {
        return;
    }
    let values = d.ids.len() * d.samples.len();
    if values > MAX_VALUES {
        notes.push(format!(
            "{} ({} rows x {} samples) is too large for a web browser's memory and was left out",
            d.label,
            d.ids.len(),
            d.samples.len()
        ));
        return;
    }
    out.push(d);
}

/// Every quantification matrix of the results folder
pub fn datasets(dir: &Path, results: &Value, lookup: &SampleLookup, notes: &mut Vec<String>) -> Vec<Dataset> {
    let mut out = Vec::new();

    // label-free proteins: MaxLFQ where it was computed, and summed intensities
    let path = dir.join("lfq_proteins.tsv");
    let mut kinds = Vec::new();
    if let Some(tsv) = Tsv::open(&path) {
        let maxlfq = sample_columns(tsv.headers(), " maxlfq_intensity", lookup);
        if !maxlfq.is_empty() && positives(&path, &maxlfq) > 0 {
            kinds.push((maxlfq, "lfq_proteins", "Proteins (MaxLFQ)"));
        }
        let summed = sample_columns(tsv.headers(), " intensity", lookup);
        if !summed.is_empty() {
            kinds.push((summed, "lfq_proteins_sum", "Proteins (summed intensity)"));
        }
    }
    for (columns, id, label) in kinds {
        let Some(mut tsv) = Tsv::open(&path) else { break };
        {
            let samples = samples_of(&columns);
            let (p, gene, description) = (tsv.col("protein"), tsv.col("gene"), tsv.col("description"));
            let m = read_matrix(
                &mut tsv,
                &columns,
                &samples,
                |r| r.text(p).to_string(),
                |r| lead(r.text(p)).to_string(),
                &[("gene", gene), ("description", description)],
                positive,
            );
            push(
                &mut out,
                notes,
                Dataset {
                    id: id.into(),
                    label: label.into(),
                    level: "protein",
                    scale: "intensity",
                    quant: "lfq",
                    source: "lfq_proteins.tsv".into(),
                    samples,
                    ids: m.ids,
                    protein: m.protein,
                    extra: m.extra,
                    values: m.values,
                },
            );
        }
    }

    // label-free modification sites (lfq_sites.tsv): MaxLFQ where it was computed, else summed
    let path = dir.join("lfq_sites.tsv");
    if let Some(mut tsv) = Tsv::open(&path) {
        let maxlfq = sample_columns(tsv.headers(), " maxlfq_intensity", lookup);
        let summed = sample_columns(tsv.headers(), " intensity", lookup);
        let (columns, label) = match fuller(&path, maxlfq, summed) {
            (c, true) => (c, "Modification sites (MaxLFQ)"),
            (c, false) => (c, "Modification sites (intensity)"),
        };
        if !columns.is_empty() {
            let samples = samples_of(&columns);
            let (p, residue, position, modification, gene) =
                (tsv.col("protein"), tsv.col("residue"), tsv.col("position"), tsv.col("modification"), tsv.col("gene"));
            let m = read_matrix(
                &mut tsv,
                &columns,
                &samples,
                |r| format!("{}:{}{} {}", lead(r.text(p)), r.text(residue), r.text(position), r.text(modification)),
                |r| lead(r.text(p)).to_string(),
                &[("gene", gene)],
                positive,
            );
            push(
                &mut out,
                notes,
                Dataset {
                    id: "lfq_sites".into(),
                    label: label.into(),
                    level: "site",
                    scale: "intensity",
                    quant: "lfq",
                    source: "lfq_sites.tsv".into(),
                    samples,
                    ids: m.ids,
                    protein: m.protein,
                    extra: m.extra,
                    values: m.values,
                },
            );
        }
    }

    // label-free peptides: the modified peptides' table, else the precursors by file
    let path = dir.join("combined_modified_peptide.tsv");
    let mut peptides_done = false;
    if let Some(mut tsv) = Tsv::open(&path) {
        let maxlfq = sample_columns(tsv.headers(), " MaxLFQ Intensity", lookup);
        let summed = sample_columns(tsv.headers(), " Intensity", lookup);
        let (columns, label) = match fuller(&path, maxlfq, summed) {
            (c, true) => (c, "Modified peptides (MaxLFQ)"),
            (c, false) => (c, "Modified peptides (intensity)"),
        };
        if !columns.is_empty() {
            let samples = samples_of(&columns);
            let (seq, protein) = (tsv.col("Modified Sequence"), tsv.col("Protein"));
            let m = read_matrix(
                &mut tsv,
                &columns,
                &samples,
                |r| r.text(seq).to_string(),
                |r| lead(r.text(protein)).to_string(),
                &[],
                positive,
            );
            peptides_done = !m.ids.is_empty();
            push(
                &mut out,
                notes,
                Dataset {
                    id: "lfq_peptides".into(),
                    label: label.into(),
                    level: "peptide",
                    scale: "intensity",
                    quant: "lfq",
                    source: "combined_modified_peptide.tsv".into(),
                    samples,
                    ids: m.ids,
                    protein: m.protein,
                    extra: m.extra,
                    values: m.values,
                },
            );
        }
    }
    if !peptides_done {
        if let Some(mut tsv) = Tsv::open(&dir.join("lfq.tsv")) {
            // the columns after `spectral_angle` are the files
            let first = tsv.col("spectral_angle").map_or(usize::MAX, |c| c + 1);
            let columns: Vec<(String, usize)> = tsv
                .headers()
                .iter()
                .enumerate()
                .filter(|(i, _)| *i >= first)
                .filter_map(|(i, h)| lookup.resolve(h).map(|s| (s, i)))
                .collect();
            if !columns.is_empty() {
                let samples = samples_of(&columns);
                let (pep, charge, proteins) = (tsv.col("peptide"), tsv.col("charge"), tsv.col("proteins"));
                let m = read_matrix(
                    &mut tsv,
                    &columns,
                    &samples,
                    |r| match r.text(charge) {
                        "" | "-1" | "0" => r.text(pep).to_string(),
                        z => format!("{}/{z}", r.text(pep)),
                    },
                    |r| lead(r.text(proteins)).to_string(),
                    &[],
                    positive,
                );
                push(
                    &mut out,
                    notes,
                    Dataset {
                        id: "lfq_precursors".into(),
                        label: "Peptides (intensity)".into(),
                        level: "peptide",
                        scale: "intensity",
                        quant: "lfq",
                        source: "lfq.tsv".into(),
                        samples,
                        ids: m.ids,
                        protein: m.protein,
                        extra: m.extra,
                        values: m.values,
                    },
                );
            }
        }
    }

    // TMT: TMT-Integrator's log2 abundances, by the normalization the search used
    let report = dir.join("tmt-report");
    if report.is_dir() {
        let mut norms: Vec<String> = results["quant"]["tmt_settings"]["normalization"]
            .as_array()
            .map(|a| a.iter().filter_map(|v| v.as_str().map(str::to_string)).collect())
            .unwrap_or_default();
        norms.extend(["MD", "GN", "None"].iter().map(|s| s.to_string()));
        for (level, file_level, label) in [("protein", "protein", "Proteins (TMT)"), ("gene", "gene", "Genes (TMT)")] {
            let Some((path, norm)) = norms.iter().find_map(|n| {
                let p = report.join(format!("abundance_{file_level}_{n}.tsv"));
                p.is_file().then(|| (p, n.clone()))
            }) else {
                continue;
            };
            let Some(mut tsv) = Tsv::open(&path) else { continue };
            let columns: Vec<(String, usize)> = tsv
                .headers()
                .iter()
                .enumerate()
                .filter_map(|(i, h)| lookup.resolve(h).map(|s| (s, i)))
                .collect();
            if columns.is_empty() {
                continue;
            }
            let samples = samples_of(&columns);
            let (index, protein) = (tsv.col("Index"), tsv.col("Protein"));
            let m = read_matrix(
                &mut tsv,
                &columns,
                &samples,
                |r| r.text(index).to_string(),
                |r| lead(r.text(protein)).to_string(),
                &[],
                |v| v,
            );
            push(
                &mut out,
                notes,
                Dataset {
                    id: format!("tmt_{level}"),
                    label: format!("{label}, {norm}"),
                    level,
                    scale: "log2",
                    quant: "tmt",
                    source: format!("tmt-report/{}", path.file_name().unwrap().to_string_lossy()),
                    samples,
                    ids: m.ids,
                    protein: m.protein,
                    extra: m.extra,
                    values: m.values,
                },
            );
        }
    }

    // SILAC: each ratio (heavy/light ...) as log2, per sample
    if let Some(tsv) = Tsv::open(&dir.join("silac_proteins.sage.tsv")) {
        let mut kinds: BTreeMap<String, Vec<(String, usize)>> = BTreeMap::new();
        for (i, h) in tsv.headers().iter().enumerate() {
            let Some((sample, ratio)) = h.rsplit_once(' ') else { continue };
            if !ratio.contains('/') {
                continue;
            }
            if let Some(sample) = lookup.resolve(sample) {
                let list = kinds.entry(ratio.to_string()).or_default();
                if !list.iter().any(|(s, _)| *s == sample) {
                    list.push((sample, i));
                }
            }
        }
        drop(tsv);
        for (n, (ratio, columns)) in kinds.into_iter().enumerate() {
            let Some(mut tsv) = Tsv::open(&dir.join("silac_proteins.sage.tsv")) else { break };
            let samples = samples_of(&columns);
            let p = tsv.col("protein");
            let m = read_matrix(
                &mut tsv,
                &columns,
                &samples,
                |r| r.text(p).to_string(),
                |r| lead(r.text(p)).to_string(),
                &[],
                |v| if v > 0.0 { v.log2() } else { f64::NAN },
            );
            push(
                &mut out,
                notes,
                Dataset {
                    id: format!("silac_{n}"),
                    label: format!("Proteins (SILAC {ratio})"),
                    level: "protein",
                    scale: "log2ratio",
                    quant: "silac",
                    source: "silac_proteins.sage.tsv".into(),
                    samples,
                    ids: m.ids,
                    protein: m.protein,
                    extra: m.extra,
                    values: m.values,
                },
            );
        }
    }

    // crosslinks quantified label-free: residue pairs and protein pairs
    for (file, id, level, label) in [
        ("crosslinks_lfq_residue_pairs.tsv", "xl_residue_pairs", "residue_pair", "Crosslink residue pairs"),
        ("crosslinks_lfq_protein_pairs.tsv", "xl_protein_pairs", "protein_pair", "Crosslink protein pairs"),
    ] {
        let path = dir.join(file);
        let Some(mut tsv) = Tsv::open(&path) else { continue };
        let maxlfq = sample_columns(tsv.headers(), " maxlfq_intensity", lookup);
        let summed = sample_columns(tsv.headers(), " intensity", lookup);
        let (columns, how) = match fuller(&path, maxlfq, summed) {
            (c, true) => (c, "MaxLFQ"),
            (c, false) => (c, "summed intensity"),
        };
        if columns.is_empty() {
            continue;
        }
        let samples = samples_of(&columns);
        let (a, pos_a, b, pos_b) = (tsv.col("proteins_a"), tsv.col("abs_pos_a"), tsv.col("proteins_b"), tsv.col("abs_pos_b"));
        let (link, q) = (tsv.col("link_type"), tsv.col("crosslink_q"));
        let residue = level == "residue_pair";
        let m = read_matrix(
            &mut tsv,
            &columns,
            &samples,
            |r| {
                if residue {
                    format!("{}:{} - {}:{}", lead(r.text(a)), r.text(pos_a), lead(r.text(b)), r.text(pos_b))
                } else {
                    format!("{} - {}", lead(r.text(a)), lead(r.text(b)))
                }
            },
            |r| lead(r.text(a)).to_string(),
            &[("protein_b", b), ("link_type", link), ("q", q)],
            positive,
        );
        let mut extra = m.extra;
        if let Some(bs) = extra.get_mut("protein_b") {
            bs.iter_mut().for_each(|g| *g = lead(g).to_string());
        }
        push(
            &mut out,
            notes,
            Dataset {
                id: id.into(),
                label: format!("{label} ({how})"),
                level,
                scale: "intensity",
                quant: "lfq",
                source: file.into(),
                samples,
                ids: m.ids,
                protein: m.protein,
                extra,
                values: m.values,
            },
        );
    }
    out
}

/// A protein's name, gene, organism and length
#[derive(Clone, Debug, Default, PartialEq)]
pub struct ProteinInfo {
    pub gene: String,
    pub description: String,
    pub organism: String,
    pub length: u32,
    /// The protein's sequence, for the page's sequence view
    pub sequence: String,
}

impl Serialize for ProteinInfo {
    fn serialize<S: Serializer>(&self, s: S) -> Result<S::Ok, S::Error> {
        (&self.gene, &self.description, &self.organism, self.length, &self.sequence).serialize(s)
    }
}

/// The organism code of a UniProt entry name: `sp|P1|NAME_HUMAN` -> `HUMAN`
fn species_code(id: &str) -> String {
    let parts: Vec<&str> = id.split('|').collect();
    if parts.len() < 3 {
        return String::new();
    }
    match parts[2].rsplit_once('_') {
        Some((_, code))
            if code.chars().any(|c| c.is_ascii_uppercase())
                && code.chars().all(|c| c.is_ascii_uppercase() || c.is_ascii_digit()) =>
        {
            code.to_string()
        }
        _ => String::new(),
    }
}

/// A FASTA header's description, organism (`OS=`) and gene (`GN=`)
fn parse_header(rest: &str) -> (String, String, String) {
    let field = |key: &str| -> String {
        let Some(at) = rest.find(key) else { return String::new() };
        let value = &rest[at + key.len()..];
        // up to the next ` XX=`
        let end = value
            .match_indices(' ')
            .find(|(i, _)| {
                let after = &value[i + 1..];
                after.len() > 3 && after.as_bytes()[2] == b'=' && after.as_bytes()[..2].iter().all(u8::is_ascii_uppercase)
            })
            .map(|(i, _)| i)
            .unwrap_or(value.len());
        value[..end].trim().to_string()
    };
    let description = match rest.find(" OS=") {
        Some(i) => rest[..i].trim().to_string(),
        None => rest.trim().to_string(),
    };
    (description, field("OS="), field("GN="))
}

/// The proteins' information from the search's FASTA files, and the
/// sequences of the proteins in `sequences_for`
pub struct Fasta {
    pub info: BTreeMap<String, ProteinInfo>,
    pub sequences: HashMap<String, String>,
    /// Residues of sequences kept for the page
    kept: usize,
}

/// The most residues of protein sequences the page carries
const SEQUENCE_BUDGET: usize = 60_000_000;

impl Fasta {
    pub fn read(results: &Value, wanted: &HashSet<String>, sequences_for: &HashSet<String>) -> Fasta {
        let mut fasta = Fasta { info: BTreeMap::new(), sequences: HashMap::new(), kept: 0 };
        let mut paths: Vec<String> = Vec::new();
        match &results["database"]["fasta"] {
            Value::String(s) => paths.push(s.clone()),
            Value::Array(a) => paths.extend(a.iter().filter_map(|v| v.as_str().map(str::to_string))),
            _ => {}
        }
        for path in paths {
            let Some(path) = super::local_path(&path) else { continue };
            fasta.read_file(&path, wanted, sequences_for);
        }
        // proteins the FASTA did not name: the organism from the entry name
        for id in wanted {
            fasta.info.entry(id.clone()).or_insert_with(|| ProteinInfo { organism: species_code(id), ..Default::default() });
        }
        fasta
    }

    fn read_file(&mut self, path: &PathBuf, wanted: &HashSet<String>, sequences_for: &HashSet<String>) {
        let Ok(file) = std::fs::File::open(path) else { return };
        let reader: Box<dyn BufRead> = if path.to_string_lossy().to_ascii_lowercase().ends_with(".gz") {
            Box::new(std::io::BufReader::new(flate2::read::GzDecoder::new(file)))
        } else {
            Box::new(std::io::BufReader::new(file))
        };
        let mut current: Option<(String, bool)> = None;
        let mut sequence = String::new();
        let finish = |current: &mut Option<(String, bool)>, sequence: &mut String, me: &mut Self| {
            if let Some((id, keep)) = current.take() {
                if let Some(info) = me.info.get_mut(&id) {
                    info.length = sequence.len() as u32;
                    // every named protein's sequence, up to 60 MB of them
                    if me.kept + sequence.len() <= SEQUENCE_BUDGET {
                        me.kept += sequence.len();
                        info.sequence = sequence.clone();
                    }
                }
                if keep {
                    me.sequences.insert(id, std::mem::take(sequence));
                }
            }
            sequence.clear();
        };
        for line in reader.lines() {
            let Ok(line) = line else { break };
            if let Some(header) = line.strip_prefix('>') {
                finish(&mut current, &mut sequence, self);
                let (id, rest) = header.split_once(char::is_whitespace).unwrap_or((header, ""));
                if wanted.contains(id) {
                    let (description, organism, gene) = parse_header(rest);
                    let organism = if organism.is_empty() { species_code(id) } else { organism };
                    self.info.insert(id.to_string(), ProteinInfo { gene, description, organism, length: 0, sequence: String::new() });
                    current = Some((id.to_string(), sequences_for.contains(id)));
                }
            } else if current.is_some() {
                sequence.push_str(line.trim());
            }
        }
        finish(&mut current, &mut sequence, self);
    }
}

/// Every protein the page names
pub fn protein_ids(datasets: &[Dataset], tables: &[Option<&Table>]) -> HashSet<String> {
    let mut ids: HashSet<String> = HashSet::new();
    for d in datasets {
        ids.extend(d.protein.iter().filter(|p| !p.is_empty()).cloned());
        if let Some(b) = d.extra.get("protein_b") {
            ids.extend(b.iter().filter(|p| !p.is_empty()).cloned());
        }
    }
    for table in tables.iter().flatten() {
        for name in ["protein", "protein_a", "protein_b"] {
            if let Some(v) = table.text(name) {
                ids.extend(v.iter().filter(|p| !p.is_empty()).cloned());
            }
        }
    }
    ids
}

/// Each peptide's start in its protein, and each protein group's sequence
/// coverage by its peptides at 1% FDR
pub fn coverage(proteins: &mut Table, peptides: &mut Table, fasta: &Fasta) {
    let (Some(groups), Some(pep_groups), Some(sequences)) =
        (proteins.text("group"), peptides.text("group"), peptides.text("sequence"))
    else {
        return;
    };
    let mut intervals: HashMap<&str, Vec<(usize, usize)>> = HashMap::new();
    let mut starts: Vec<f64> = Vec::with_capacity(sequences.len());
    for (seq, gs) in sequences.iter().zip(pep_groups) {
        let mut start = f64::NAN;
        for g in gs.split(';').filter(|g| !g.is_empty()) {
            let lead_id = lead(g);
            let Some(protein) = fasta.sequences.get(lead_id) else { continue };
            if let Some(at) = protein.find(seq.as_str()) {
                if start.is_nan() {
                    start = (at + 1) as f64;
                }
                intervals.entry(g).or_default().push((at, at + seq.len()));
            }
        }
        starts.push(start);
    }
    let mut cover = Vec::with_capacity(groups.len());
    for g in groups {
        let length = fasta.sequences.get(lead(g)).map_or(0, |s| s.len());
        let pct = match intervals.get_mut(g.as_str()) {
            Some(list) if length > 0 => {
                list.sort_unstable();
                let (mut covered, mut end) = (0usize, 0usize);
                for &(a, b) in list.iter() {
                    let a = a.max(end);
                    if b > a {
                        covered += b - a;
                        end = b;
                    }
                }
                sig(100.0 * covered as f64 / length as f64, 4)
            }
            _ => f64::NAN,
        };
        cover.push(pct);
    }
    proteins.columns.push(Column { name: "coverage", values: Values::Num(cover) });
    peptides.columns.push(Column { name: "start", values: Values::Num(starts) });
}

#[cfg(test)]
mod test {
    use super::*;

    #[test]
    fn leads_and_species() {
        assert_eq!(lead("sp|P1|A_HUMAN;sp|P2|B_HUMAN"), "sp|P1|A_HUMAN");
        assert_eq!(lead("sp|A0A024RBG1|NUD4B_HUMAN/sp|Q8NFP7|NUD10_HUMAN"), "sp|A0A024RBG1|NUD4B_HUMAN");
        assert_eq!(lead("ENSP0001/2"), "ENSP0001/2");
        assert_eq!(species_code("sp|P1|COR1C_HUMAN"), "HUMAN");
        assert_eq!(species_code("contaminant_1"), "");
    }

    #[test]
    fn uniprot_headers() {
        let (d, os, gn) = parse_header("Coronin-1C OS=Homo sapiens OX=9606 GN=CORO1C PE=1 SV=1");
        assert_eq!((d.as_str(), os.as_str(), gn.as_str()), ("Coronin-1C", "Homo sapiens", "CORO1C"));
        let (d, os, gn) = parse_header("my protein");
        assert_eq!((d.as_str(), os.as_str(), gn.as_str()), ("my protein", "", ""));
    }

    #[test]
    fn significant_digits() {
        assert_eq!(sig(58.68544864223961, 5), 58.685);
        assert_eq!(sig(0.0000366663, 3), 0.0000367);
        assert!(sig(f64::NAN, 3).is_nan());
        assert_eq!(sig(0.0, 3), 0.0);
    }

    #[test]
    fn a_reservoir_keeps_the_median() {
        let mut r = Reservoir::new(1);
        for i in 0..100_000 {
            r.push((i % 1000) as f32);
        }
        assert_eq!(r.values.len(), SAMPLE);
        let m = r.quantile(0.5).unwrap();
        assert!((m - 500.0).abs() < 30.0, "{m}");
    }

    /// A results folder with label-free proteins, per-run PSMs and peptides
    #[test]
    fn a_small_results_folder() {
        let dir = std::env::temp_dir().join(format!("xnova-explorer-tables-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        std::fs::write(
            dir.join("lfq_proteins.tsv"),
            "protein\tproteins\tgene\tdescription\tpeptides\tunique_peptides\tA intensity\tA maxlfq_intensity\tA spectral_count\tB intensity\tB maxlfq_intensity\tB spectral_count\n\
             sp|P1|X_HUMAN\tsp|P1|X_HUMAN\tX\tProt X\t3\t3\t100\t90\t2\t200\t180\t3\n\
             sp|P2|Y_YEAST\tsp|P2|Y_YEAST\tY\tProt Y\t2\t2\t0\t0\t0\t50\t40\t1\n",
        )
        .unwrap();
        std::fs::write(
            dir.join("results.sage.tsv"),
            "psm_id\tpeptide\tproteins\tprotein_groups\tfilename\tlabel\tcharge\tprecursor_ppm\tfragment_ppm\trt\tspectrum_q\tpeptide_q\tprotein_group_q\n\
             1\tPEPTIDEK\tsp|P1|X_HUMAN\tsp|P1|X_HUMAN\ta.raw\t1\t2\t1.5\t2.0\t10.0\t0.001\t0.001\t0.001\n\
             2\tPEPTIDEK\tsp|P1|X_HUMAN\tsp|P1|X_HUMAN\tb.raw\t1\t3\t-0.5\t1.0\t12.0\t0.001\t0.001\t0.001\n\
             3\tDECOYK\trev_sp|P1|X_HUMAN\trev_sp|P1|X_HUMAN\tb.raw\t-1\t2\t9\t9\t5\t0.5\t0.5\t0.5\n",
        )
        .unwrap();
        let samples = vec![
            Sample { name: "A".into(), condition: "c1".into(), runs: vec![0], ..Default::default() },
            Sample { name: "B".into(), condition: "c2".into(), runs: vec![1], ..Default::default() },
        ];
        let files = vec!["a.raw".to_string(), "b.raw".to_string()];
        let lookup = SampleLookup::new(&samples, &files);
        let mut notes = Vec::new();
        let results = serde_json::json!({"quant": {}, "database": {"decoy_tag": "rev_"}});
        let sets = datasets(&dir, &results, &lookup, &mut notes);
        assert_eq!(sets.len(), 2, "MaxLFQ and summed intensities");
        assert_eq!(sets[1].values[..2], [100.0, 200.0]);
        let d = &sets[0];
        assert_eq!(d.label, "Proteins (MaxLFQ)");
        assert_eq!(d.samples, ["A", "B"]);
        assert_eq!(d.ids, ["sp|P1|X_HUMAN", "sp|P2|Y_YEAST"]);
        assert_eq!(d.values[..2], [90.0, 180.0]);
        assert!(d.values[2].is_nan(), "zero is missing");
        assert_eq!(d.extra["gene"], ["X", "Y"]);

        let metrics = run_metrics(&dir, &files, &results);
        assert_eq!(metrics[0]["psms"], 1.0);
        assert_eq!(metrics[1]["psms"], 1.0, "the decoy is not counted");
        assert_eq!(metrics[1]["charge_3"], 100.0);
        assert_eq!(metrics[0]["precursor_ppm"], 1.5);
        std::fs::remove_dir_all(&dir).ok();
    }

    #[test]
    fn coverage_of_a_group() {
        let mut proteins = Table {
            columns: vec![Column { name: "group", values: Values::Text(vec!["P1".into()]) }],
        };
        let mut peptides = Table {
            columns: vec![
                Column { name: "sequence", values: Values::Text(vec!["ABCD".into(), "CDEF".into(), "XYZ".into()]) },
                Column { name: "group", values: Values::Text(vec!["P1".into(), "P1".into(), "P1".into()]) },
            ],
        };
        let fasta = Fasta {
            info: BTreeMap::new(),
            sequences: [("P1".to_string(), "ABCDEFGHIJ".to_string())].into_iter().collect(),
            kept: 0,
        };
        coverage(&mut proteins, &mut peptides, &fasta);
        match &proteins.columns.last().unwrap().values {
            Values::Num(v) => assert_eq!(v, &[60.0]),
            _ => panic!(),
        }
        match &peptides.columns.last().unwrap().values {
            Values::Num(v) => {
                assert_eq!(v[..2], [1.0, 3.0]);
                assert!(v[2].is_nan());
            }
            _ => panic!(),
        }
    }
}
