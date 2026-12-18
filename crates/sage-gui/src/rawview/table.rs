//! The result tables of a results folder, held by column for the raw-data
//! viewer's table: every column typed (numbers, text, or a choice of a few
//! values), filters, sorting, pages, histograms and export.
//!
//! The page only ever receives the rows in view, so tables of millions of
//! rows stay usable: filtering and sorting happen here, once per query, and
//! the result is kept while the page scrolls through it.

use serde::Deserialize;
use std::collections::{HashMap, VecDeque};
use std::path::Path;
use std::sync::{Arc, Mutex};

/// A column with at most this many different values is a choice
const MAX_CHOICES: usize = 40;
/// Filtered and sorted row lists kept per table
const QUERIES_KEPT: usize = 8;

pub enum Data {
    /// NaN where the file has nothing
    Num(Vec<f64>),
    /// Each row's value as an index into `dict`
    Text { codes: Vec<u32>, dict: Vec<String> },
}

pub struct Column {
    pub name: String,
    pub data: Data,
    /// A column with few values: each value and its count, by value
    pub choices: Option<Vec<(String, usize)>>,
}

impl Column {
    pub fn is_number(&self) -> bool {
        matches!(self.data, Data::Num(_))
    }

    /// The value of a row as text
    pub fn text(&self, row: usize) -> String {
        match &self.data {
            Data::Num(v) => format_number(v[row]),
            Data::Text { codes, dict } => dict[codes[row] as usize].clone(),
        }
    }

    pub fn number(&self, row: usize) -> f64 {
        match &self.data {
            Data::Num(v) => v[row],
            Data::Text { codes, dict } => dict[codes[row] as usize].trim().parse().unwrap_or(f64::NAN),
        }
    }
}

/// How rows of a table point at a spectrum (its file and scan columns)
#[derive(Clone, Debug)]
pub struct Link {
    pub file: usize,
    pub scan: usize,
    /// crosslink tables (else linear peptides)
    pub crosslinks: bool,
    /// the peptide columns that name the match (Sage notation)
    pub peptide: Option<usize>,
    pub partner: Option<usize>,
}

pub struct Table {
    /// file name in the results folder
    pub file: String,
    pub columns: Vec<Column>,
    pub rows: usize,
    pub link: Option<Link>,
    queries: Mutex<VecDeque<(String, Arc<Vec<u32>>)>>,
}

/// Shortest text that reads back as the same number (no exponent)
pub fn format_number(v: f64) -> String {
    if v.is_nan() {
        String::new()
    } else if v.fract() == 0.0 && v.abs() < 1e15 {
        format!("{}", v as i64)
    } else {
        format!("{v}")
    }
}

/// A column being read: numbers while every value is one, then text
enum Builder {
    Num(Vec<f64>),
    Text(Vec<u32>, Vec<String>, HashMap<String, u32>),
}

impl Builder {
    fn push(&mut self, value: &str) {
        if let Builder::Num(values) = self {
            let trimmed = value.trim();
            if trimmed.is_empty() {
                values.push(f64::NAN);
                return;
            }
            match trimmed.parse::<f64>() {
                Ok(v) if v.is_finite() || trimmed.eq_ignore_ascii_case("nan") => {
                    values.push(v);
                    return;
                }
                _ => {
                    // not a number: the column is text from here on
                    let mut dict = Vec::new();
                    let mut index = HashMap::new();
                    let codes = values
                        .iter()
                        .map(|&v| {
                            let text = format_number(v);
                            *index.entry(text.clone()).or_insert_with(|| {
                                dict.push(text);
                                (dict.len() - 1) as u32
                            })
                        })
                        .collect();
                    *self = Builder::Text(codes, dict, index);
                }
            }
        }
        if let Builder::Text(codes, dict, index) = self {
            let code = match index.get(value) {
                Some(&c) => c,
                None => {
                    dict.push(value.to_string());
                    index.insert(value.to_string(), (dict.len() - 1) as u32);
                    (dict.len() - 1) as u32
                }
            };
            codes.push(code);
        }
    }

    fn finish(self, name: String) -> Column {
        let (data, choices) = match self {
            Builder::Num(values) => {
                let mut counts: HashMap<u64, usize> = HashMap::new();
                for v in &values {
                    *counts.entry(v.to_bits()).or_default() += 1;
                    if counts.len() > MAX_CHOICES {
                        break;
                    }
                }
                let choices = (counts.len() <= MAX_CHOICES && !values.is_empty()).then(|| {
                    let mut c: Vec<(f64, usize)> = counts.into_iter().map(|(b, n)| (f64::from_bits(b), n)).collect();
                    c.sort_by(|a, b| a.0.total_cmp(&b.0));
                    c.into_iter().map(|(v, n)| (format_number(v), n)).collect()
                });
                (Data::Num(values), choices)
            }
            Builder::Text(codes, dict, _) => {
                let choices = (dict.len() <= MAX_CHOICES).then(|| {
                    let mut counts = vec![0usize; dict.len()];
                    for &c in &codes {
                        counts[c as usize] += 1;
                    }
                    let mut c: Vec<(String, usize)> = dict.iter().cloned().zip(counts).collect();
                    c.sort_by(|a, b| a.0.cmp(&b.0));
                    c
                });
                (Data::Text { codes, dict }, choices)
            }
        };
        Column { name, data, choices }
    }
}

/// What the page asks of a table
#[derive(Clone, Debug, Default, Deserialize)]
pub struct Query {
    #[serde(default)]
    pub filters: Vec<Filter>,
    #[serde(default)]
    pub search: String,
    #[serde(default)]
    pub sort: Option<Sort>,
    #[serde(default)]
    pub offset: usize,
    #[serde(default)]
    pub limit: Option<usize>,
    /// export: these columns, in this order (none: all)
    #[serde(default)]
    pub columns: Vec<String>,
}

#[derive(Clone, Debug, Deserialize)]
pub struct Sort {
    pub col: String,
    #[serde(default)]
    pub desc: bool,
}

#[derive(Clone, Debug, Deserialize)]
#[serde(tag = "op", rename_all = "snake_case")]
pub enum Filter {
    /// numbers within [min, max] (either open)
    Range { col: String, min: Option<f64>, max: Option<f64> },
    /// one of these values (choices)
    In { col: String, values: Vec<String> },
    /// holds this text (case ignored)
    Contains { col: String, value: String },
    /// matches this regular expression
    Regex { col: String, value: String },
    /// holds any of these (proteins, peptides pasted as a list; case ignored)
    List { col: String, values: Vec<String> },
}

impl Filter {
    fn col(&self) -> &str {
        match self {
            Filter::Range { col, .. }
            | Filter::In { col, .. }
            | Filter::Contains { col, .. }
            | Filter::Regex { col, .. }
            | Filter::List { col, .. } => col,
        }
    }
}

/// A test of a value as text
type TextTest = Box<dyn Fn(&str) -> bool + Send + Sync>;

/// A test on a row (built once per query)
enum Test {
    Range(usize, f64, f64),
    /// text columns: which dictionary entries pass
    Codes(usize, Vec<bool>),
    /// number columns: which values pass (choices)
    Values(usize, Vec<u64>),
    /// number columns tested as text
    NumText(usize, TextTest),
}

impl Table {
    /// Read a TSV (or `.csv`) table
    pub fn read(path: &Path) -> Result<Table, String> {
        let file = path.file_name().map(|n| n.to_string_lossy().to_string()).unwrap_or_default();
        let delimiter = if file.to_ascii_lowercase().ends_with(".csv") { b',' } else { b'\t' };
        let mut reader = csv::ReaderBuilder::new()
            .delimiter(delimiter)
            .flexible(true)
            .from_path(path)
            .map_err(|e| format!("{}: {e}", path.display()))?;
        let headers: Vec<String> =
            reader.headers().map_err(|e| format!("{}: {e}", path.display()))?.iter().map(String::from).collect();
        let mut builders: Vec<Builder> = headers.iter().map(|_| Builder::Num(Vec::new())).collect();
        let mut record = csv::StringRecord::new();
        let mut rows = 0;
        loop {
            match reader.read_record(&mut record) {
                Ok(true) => {
                    for (i, b) in builders.iter_mut().enumerate() {
                        b.push(record.get(i).unwrap_or(""));
                    }
                    rows += 1;
                }
                Ok(false) => break,
                Err(e) => return Err(format!("{}: row {}: {e}", path.display(), rows + 2)),
            }
        }
        let columns: Vec<Column> = builders.into_iter().zip(headers).map(|(b, name)| b.finish(name)).collect();
        let find = |names: &[&str]| names.iter().find_map(|n| columns.iter().position(|c| c.name == *n));
        let link = match (find(&["filename", "Spectrum file", "Best CSM spectrum file"]), find(&["scannr", "Scan", "Best CSM scan"])) {
            (Some(file_col), Some(scan_col)) => {
                let crosslinks = find(&["peptide_a", "Peptide A"]).is_some();
                Some(Link {
                    file: file_col,
                    scan: scan_col,
                    crosslinks,
                    peptide: if crosslinks { find(&["peptide_a"]) } else { find(&["peptide"]) },
                    partner: find(&["peptide_b"]),
                })
            }
            _ => None,
        };
        Ok(Table { file, columns, rows, link, queries: Mutex::new(VecDeque::new()) })
    }

    pub fn column(&self, name: &str) -> Option<usize> {
        self.columns.iter().position(|c| c.name == name)
    }

    /// The rows whose column holds exactly this text (a text column: by its
    /// codes, without reading the rows as text)
    pub fn rows_with_text(&self, col: usize, value: &str) -> Vec<usize> {
        let column = &self.columns[col];
        match &column.data {
            Data::Text { codes, dict } => {
                let hit: Vec<bool> = dict.iter().map(|d| d == value).collect();
                if !hit.contains(&true) {
                    return Vec::new();
                }
                codes.iter().enumerate().filter(|(_, &c)| hit[c as usize]).map(|(r, _)| r).collect()
            }
            Data::Num(_) => (0..self.rows).filter(|&r| column.text(r) == value).collect(),
        }
    }

    fn test(&self, filter: &Filter) -> Result<Option<Test>, String> {
        let Some(c) = self.column(filter.col()) else { return Ok(None) };
        let column = &self.columns[c];
        let text_test: Option<TextTest> = match filter {
            Filter::Range { min, max, .. } => {
                return Ok(Some(Test::Range(c, min.unwrap_or(f64::NEG_INFINITY), max.unwrap_or(f64::INFINITY))))
            }
            Filter::In { values, .. } => {
                if let Data::Num(_) = column.data {
                    let bits = values.iter().filter_map(|v| v.trim().parse::<f64>().ok()).map(f64::to_bits).collect();
                    // empty cells are NaN
                    let mut bits: Vec<u64> = bits;
                    if values.iter().any(|v| v.trim().is_empty()) {
                        bits.push(f64::NAN.to_bits());
                    }
                    return Ok(Some(Test::Values(c, bits)));
                }
                let values = values.clone();
                Some(Box::new(move |t: &str| values.iter().any(|v| v == t)))
            }
            Filter::Contains { value, .. } => {
                let needle = value.to_lowercase();
                Some(Box::new(move |t: &str| t.to_lowercase().contains(&needle)))
            }
            Filter::Regex { value, .. } => {
                let re = regex::RegexBuilder::new(value)
                    .case_insensitive(true)
                    .size_limit(1 << 22)
                    .build()
                    .map_err(|e| format!("{}: {e}", column.name))?;
                Some(Box::new(move |t: &str| re.is_match(t)))
            }
            Filter::List { values, .. } => {
                let needles: Vec<String> =
                    values.iter().map(|v| v.trim().to_lowercase()).filter(|v| !v.is_empty()).collect();
                Some(Box::new(move |t: &str| {
                    let t = t.to_lowercase();
                    needles.iter().any(|n| t.contains(n.as_str()))
                }))
            }
        };
        let Some(f) = text_test else { return Ok(None) };
        Ok(Some(match &column.data {
            Data::Text { dict, .. } => Test::Codes(c, dict.iter().map(|t| f(t)).collect()),
            Data::Num(_) => Test::NumText(c, f),
        }))
    }

    fn passes(&self, test: &Test, row: usize) -> bool {
        match test {
            Test::Range(c, lo, hi) => {
                let v = self.columns[*c].number(row);
                v >= *lo && v <= *hi
            }
            Test::Codes(c, pass) => match &self.columns[*c].data {
                Data::Text { codes, .. } => pass[codes[row] as usize],
                Data::Num(_) => false,
            },
            Test::Values(c, bits) => match &self.columns[*c].data {
                Data::Num(v) => bits.contains(&v[row].to_bits()),
                Data::Text { .. } => false,
            },
            Test::NumText(c, f) => f(&self.columns[*c].text(row)),
        }
    }

    /// The rows passing a query's filters and search, in its order (kept
    /// for the next pages)
    pub fn rows_of(&self, query: &Query) -> Result<Arc<Vec<u32>>, String> {
        let key = format!("{:?}|{}|{:?}", query.filters, query.search, query.sort);
        if let Ok(mut kept) = self.queries.lock() {
            if let Some(at) = kept.iter().position(|(k, _)| *k == key) {
                let entry = kept.remove(at).expect("present");
                let rows = entry.1.clone();
                kept.push_front(entry);
                return Ok(rows);
            }
        }
        let mut tests = Vec::new();
        for f in &query.filters {
            if let Some(t) = self.test(f)? {
                tests.push(t);
            }
        }
        // the search: any text column holds it
        let needle = query.search.trim().to_lowercase();
        let search: Vec<(usize, Vec<bool>)> = if needle.is_empty() {
            Vec::new()
        } else {
            self.columns
                .iter()
                .enumerate()
                .filter_map(|(i, c)| match &c.data {
                    Data::Text { dict, .. } => Some((i, dict.iter().map(|t| t.to_lowercase().contains(&needle)).collect())),
                    Data::Num(_) => None,
                })
                .collect()
        };
        let mut rows: Vec<u32> = (0..self.rows)
            .filter(|&r| tests.iter().all(|t| self.passes(t, r)))
            .filter(|&r| {
                search.is_empty()
                    || search.iter().any(|(c, pass)| match &self.columns[*c].data {
                        Data::Text { codes, .. } => pass[codes[r] as usize],
                        Data::Num(_) => false,
                    })
            })
            .map(|r| r as u32)
            .collect();
        if let Some(sort) = &query.sort {
            if let Some(c) = self.column(&sort.col) {
                let column = &self.columns[c];
                match &column.data {
                    Data::Num(v) => rows.sort_by(|&a, &b| {
                        let (x, y) = (v[a as usize], v[b as usize]);
                        // empty cells last either way
                        match (x.is_nan(), y.is_nan()) {
                            (true, true) => std::cmp::Ordering::Equal,
                            (true, false) => std::cmp::Ordering::Greater,
                            (false, true) => std::cmp::Ordering::Less,
                            _ if sort.desc => y.total_cmp(&x),
                            _ => x.total_cmp(&y),
                        }
                    }),
                    Data::Text { codes, dict } => {
                        let mut order: Vec<u32> = (0..dict.len() as u32).collect();
                        order.sort_by(|&a, &b| dict[a as usize].cmp(&dict[b as usize]));
                        let mut rank = vec![0u32; dict.len()];
                        for (r, &code) in order.iter().enumerate() {
                            rank[code as usize] = r as u32;
                        }
                        rows.sort_by(|&a, &b| {
                            let (x, y) = (rank[codes[a as usize] as usize], rank[codes[b as usize] as usize]);
                            if sort.desc {
                                y.cmp(&x)
                            } else {
                                x.cmp(&y)
                            }
                        });
                    }
                }
            }
        }
        let rows = Arc::new(rows);
        if let Ok(mut kept) = self.queries.lock() {
            kept.push_front((key, rows.clone()));
            kept.truncate(QUERIES_KEPT);
        }
        Ok(rows)
    }

    /// A row's values, as text
    pub fn row(&self, row: usize) -> Vec<String> {
        self.columns.iter().map(|c| c.text(row)).collect()
    }

    /// Counts of a column over the rows passing a query: bins of numbers
    /// (`[lo, hi, count]`), or the most common values (text)
    pub fn histogram(&self, query: &Query, col: &str, bins: usize) -> Result<serde_json::Value, String> {
        use serde_json::json;
        let c = self.column(col).ok_or_else(|| format!("no column {col}"))?;
        let rows = self.rows_of(query)?;
        let column = &self.columns[c];
        match &column.data {
            Data::Num(v) => {
                let values: Vec<f64> = rows.iter().map(|&r| v[r as usize]).filter(|x| x.is_finite()).collect();
                let (lo, hi) = values.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), &x| (a.min(x), b.max(x)));
                if values.is_empty() {
                    return Ok(json!({"column": col, "kind": "number", "bins": [], "empty": rows.len()}));
                }
                let n = bins.clamp(1, 400);
                let width = if hi > lo { (hi - lo) / n as f64 } else { 1.0 };
                let mut counts = vec![0usize; n];
                for x in &values {
                    counts[(((x - lo) / width) as usize).min(n - 1)] += 1;
                }
                let out: Vec<serde_json::Value> = counts
                    .iter()
                    .enumerate()
                    .map(|(i, &k)| json!([lo + i as f64 * width, lo + (i + 1) as f64 * width, k]))
                    .collect();
                Ok(json!({"column": col, "kind": "number", "bins": out, "empty": rows.len() - values.len()}))
            }
            Data::Text { codes, dict } => {
                let mut counts = vec![0usize; dict.len()];
                for &r in rows.iter() {
                    counts[codes[r as usize] as usize] += 1;
                }
                let mut top: Vec<(usize, usize)> = counts.iter().copied().enumerate().filter(|(_, k)| *k > 0).collect();
                top.sort_by_key(|&(_, k)| std::cmp::Reverse(k));
                let others: usize = top.iter().skip(30).map(|(_, k)| k).sum();
                let out: Vec<serde_json::Value> = top.iter().take(30).map(|&(i, k)| json!([dict[i], k])).collect();
                Ok(json!({"column": col, "kind": "text", "values": out, "others": others}))
            }
        }
    }

    /// The rows passing a query as TSV (its columns, else all)
    pub fn export(&self, query: &Query) -> Result<String, String> {
        let rows = self.rows_of(query)?;
        let chosen: Vec<usize> = if query.columns.is_empty() {
            (0..self.columns.len()).collect()
        } else {
            query.columns.iter().filter_map(|n| self.column(n)).collect()
        };
        let clean = |t: String| t.replace(['\t', '\n', '\r'], " ");
        let mut out = String::new();
        out.push_str(&chosen.iter().map(|&c| clean(self.columns[c].name.clone())).collect::<Vec<_>>().join("\t"));
        out.push('\n');
        for &r in rows.iter() {
            out.push_str(&chosen.iter().map(|&c| clean(self.columns[c].text(r as usize))).collect::<Vec<_>>().join("\t"));
            out.push('\n');
        }
        Ok(out)
    }

    /// The spectrum a row points at: (file, scan)
    pub fn spectrum_of(&self, row: usize) -> Option<(String, String)> {
        let link = self.link.as_ref()?;
        (row < self.rows).then(|| (self.columns[link.file].text(row), self.columns[link.scan].text(row)))
    }

    /// A row's value by column name
    pub fn value(&self, row: usize, name: &str) -> Option<String> {
        let c = self.column(name)?;
        (row < self.rows).then(|| self.columns[c].text(row)).filter(|t| !t.is_empty())
    }

    pub fn number(&self, row: usize, name: &str) -> Option<f64> {
        let c = self.column(name)?;
        (row < self.rows).then(|| self.columns[c].number(row)).filter(|v| v.is_finite())
    }
}

#[cfg(test)]
mod test {
    use super::*;

    fn table(text: &str, name: &str) -> Table {
        let dir = std::env::temp_dir().join(format!("xnova-table-{}-{name}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join(name);
        std::fs::write(&path, text).unwrap();
        let t = Table::read(&path).unwrap();
        let _ = std::fs::remove_dir_all(&dir);
        t
    }

    /// The rows holding exactly a text: by its codes in a text column, as
    /// written in a number column
    #[test]
    fn rows_with_a_text() {
        let t = table(
            "filename\tscannr\tpeptide\n\
             a.raw\t10\tPEPTIDEK\n\
             a.raw\t11\tPEPTIDEKK\n\
             b.raw\t12\tPEPTIDEK\n",
            "text.sage.tsv",
        );
        let pep = t.column("peptide").unwrap();
        assert_eq!(t.rows_with_text(pep, "PEPTIDEK"), vec![0, 2], "the whole text, not a part");
        assert!(t.rows_with_text(pep, "PEPTIDE").is_empty());
        let scan = t.column("scannr").unwrap();
        assert!(t.columns[scan].is_number());
        assert_eq!(t.rows_with_text(scan, "11"), vec![1]);
    }

    #[test]
    fn types_filters_sorting() {
        let t = table(
            "psm_id\tfilename\tscannr\tpeptide\tlabel\tspectrum_q\toverlap\tproteins\n\
             1\ta.d\t10\tPEPTIDEK\t1\t0.001\t\tsp|P1|A;sp|P2|B\n\
             2\ta.d\t11\tKPEPTIDE\t-1\t0.2\tidentical\tsp|P3|C\n\
             3\tb.d\t12\tPEPKIDE\t1\t\t\tsp|P2|B\n",
            "results.sage.tsv",
        );
        assert_eq!(t.rows, 3);
        assert!(t.columns[0].is_number());
        assert!(!t.columns[1].is_number());
        // numbers, then text: earlier rows keep their text
        assert!(!t.columns[6].is_number());
        assert_eq!(t.columns[6].text(1), "identical");
        assert_eq!(t.columns[6].text(0), "");
        assert_eq!(t.columns[5].text(2), "");
        assert_eq!(t.columns[4].choices.as_ref().unwrap(), &vec![("-1".to_string(), 1), ("1".to_string(), 2)]);
        let link = t.link.clone().unwrap();
        assert!(!link.crosslinks);
        assert_eq!(t.spectrum_of(1), Some(("a.d".to_string(), "11".to_string())));

        let q = |filters: Vec<Filter>, search: &str, sort: Option<Sort>| Query {
            filters,
            search: search.into(),
            sort,
            ..Default::default()
        };
        let rows = t.rows_of(&q(vec![Filter::Range { col: "spectrum_q".into(), min: None, max: Some(0.01) }], "", None)).unwrap();
        assert_eq!(*rows, vec![0]);
        let rows = t.rows_of(&q(vec![Filter::In { col: "label".into(), values: vec!["1".into()] }], "", None)).unwrap();
        assert_eq!(*rows, vec![0, 2]);
        let rows = t.rows_of(&q(vec![Filter::List { col: "proteins".into(), values: vec!["p3".into(), "P1".into()] }], "", None)).unwrap();
        assert_eq!(*rows, vec![0, 1]);
        let rows = t.rows_of(&q(vec![Filter::Regex { col: "peptide".into(), value: "^K".into() }], "", None)).unwrap();
        assert_eq!(*rows, vec![1]);
        let rows = t.rows_of(&q(Vec::new(), "pepk", None)).unwrap();
        assert_eq!(*rows, vec![2]);
        // empty values last, either way
        let up = t.rows_of(&q(Vec::new(), "", Some(Sort { col: "spectrum_q".into(), desc: false }))).unwrap();
        assert_eq!(*up, vec![0, 1, 2]);
        let down = t.rows_of(&q(Vec::new(), "", Some(Sort { col: "spectrum_q".into(), desc: true }))).unwrap();
        assert_eq!(*down, vec![1, 0, 2]);
        let text = t.rows_of(&q(Vec::new(), "", Some(Sort { col: "peptide".into(), desc: false }))).unwrap();
        assert_eq!(*text, vec![1, 2, 0]);
        assert!(t.rows_of(&q(vec![Filter::Regex { col: "peptide".into(), value: "(".into() }], "", None)).is_err());

        let h = t.histogram(&Query::default(), "spectrum_q", 2).unwrap();
        assert_eq!(h["bins"].as_array().unwrap().len(), 2);
        assert_eq!(h["empty"], 1);
        let export = t.export(&Query { columns: vec!["scannr".into(), "peptide".into()], ..Default::default() }).unwrap();
        assert_eq!(export, "scannr\tpeptide\n10\tPEPTIDEK\n11\tKPEPTIDE\n12\tPEPKIDE\n");
    }

    #[test]
    fn csv_reports_link_to_their_best_csm() {
        let t = table(
            "Confidence,Best CSM spectrum file,Best CSM scan,Peptide A,Proteins A\n\
             0.99,a.d,10,\"PEP,K\",P1\n",
            "crosslinks_unique.csv",
        );
        assert_eq!(t.columns[3].text(0), "PEP,K");
        let link = t.link.clone().unwrap();
        assert!(link.crosslinks);
        assert_eq!(t.spectrum_of(0), Some(("a.d".to_string(), "10".to_string())));
        assert_eq!(format_number(0.25), "0.25");
        assert_eq!(format_number(3.0), "3");
    }
}
