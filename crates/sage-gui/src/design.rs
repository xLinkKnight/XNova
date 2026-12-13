//! The experiment design of the Design tab (sage-gui): each run's type,
//! condition, biological and technical replicate, fraction, batch and plex
//! (sage.exe's `quant.experiments`), and what makes hundreds of runs quick
//! to describe: tokens of file names, regular expressions, replicate
//! numbering, sample sheets in and out (CSV, TSV, the clipboard, FragPipe
//! manifests, MSstats and MSstatsTMT annotations), and a balanced plex
//! layout with bridges for isobaric labels.

use crate::isobaric::{ChannelAnnotation, ChannelRole, PlexAnnotation};
pub use sage_core::ms1quant::proteins::{file_stem, RunDesign, RunType};
use serde_json::{json, Map, Value};
use std::collections::{BTreeMap, BTreeSet, HashMap};

/// A spectrum file's name: its path's last part
pub fn file_name(path: &str) -> &str {
    path.rsplit(['/', '\\']).next().unwrap_or(path)
}

/// The name of the folder a spectrum file is in
pub fn folder_name(path: &str) -> &str {
    let mut parts = path.rsplit(['/', '\\']);
    parts.next();
    parts.next().unwrap_or("")
}

/// What a run is for, as the Design tab names it
pub fn type_label(t: RunType, crosslinking: bool) -> &'static str {
    match t {
        RunType::Sample if crosslinking => "crosslinked",
        RunType::Sample => "sample",
        RunType::Linear => "linear control",
        RunType::Identify => "identify only",
        RunType::Exclude => "excluded",
    }
}

/// A run type from a sheet or a typed name
pub fn parse_type(text: &str) -> Option<RunType> {
    let n: String = text.to_ascii_lowercase().chars().filter(|c| c.is_ascii_alphanumeric()).collect();
    Some(match n.as_str() {
        "sample" | "crosslinked" | "crosslink" | "xl" | "quantified" | "quantify" | "quant" => RunType::Sample,
        "linear" | "linearcontrol" | "linearonly" | "proteome" => RunType::Linear,
        "identify" | "identifyonly" | "identification" | "library" | "qc" | "id" => RunType::Identify,
        "exclude" | "excluded" | "skip" | "skipped" => RunType::Exclude,
        _ => return None,
    })
}

/// A column of the design
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum Field {
    Condition,
    BioRep,
    TechRep,
    Fraction,
    Batch,
    Plex,
    Type,
}

impl Field {
    pub const ALL: [Field; 7] = [Field::Condition, Field::BioRep, Field::TechRep, Field::Fraction, Field::Batch, Field::Plex, Field::Type];

    pub fn label(self) -> &'static str {
        match self {
            Field::Condition => "Condition",
            Field::BioRep => "Bio rep",
            Field::TechRep => "Tech rep",
            Field::Fraction => "Fraction",
            Field::Batch => "Batch",
            Field::Plex => "Plex",
            Field::Type => "Type",
        }
    }

    /// The field a sheet's column or a regular expression's group names
    pub fn from_name(name: &str) -> Option<Field> {
        let n: String = name.to_ascii_lowercase().chars().filter(|c| c.is_ascii_alphanumeric()).collect();
        Some(match n.as_str() {
            "condition" | "cond" | "experiment" | "group" | "treatment" | "samplegroup" | "class" => Field::Condition,
            "biorep" | "bioreplicate" | "biologicalreplicate" | "replicate" | "rep" | "bio" => Field::BioRep,
            "techrep" | "techreplicate" | "technicalreplicate" | "techrepmixture" | "tech" | "injection" | "inj" => {
                Field::TechRep
            }
            "fraction" | "frac" | "fr" => Field::Fraction,
            "batch" | "date" | "day" | "acquisitiondate" => Field::Batch,
            "plex" | "mixture" | "set" | "tmtplex" | "multiplex" => Field::Plex,
            "type" | "runtype" => Field::Type,
            _ => return None,
        })
    }
}

/// A number in a token: all of it, else its last digits (`rep2` 2, `F03` 3)
pub fn parse_number(text: &str) -> Option<u32> {
    let t = text.trim();
    if let Ok(n) = t.parse::<u32>() {
        return Some(n);
    }
    let digits: Vec<char> = t.chars().rev().skip_while(|c| !c.is_ascii_digit()).take_while(|c| c.is_ascii_digit()).collect();
    digits.into_iter().rev().collect::<String>().parse().ok()
}

/// One run's place in the design
#[derive(Clone, Debug, Default, PartialEq)]
pub struct RunRow {
    /// The file's name (the Files tab's path without its folders)
    pub file: String,
    pub run_type: RunType,
    pub condition: String,
    pub bio_rep: Option<u32>,
    pub tech_rep: Option<u32>,
    pub fraction: Option<u32>,
    pub batch: String,
    pub plex: String,
    /// MS1 labelling: the condition each label carries in the run (label
    /// swaps), `quant.experiments[].labels`
    pub labels: BTreeMap<String, String>,
}

impl RunRow {
    pub fn new(file: &str) -> Self {
        Self { file: file.to_string(), ..Default::default() }
    }

    /// Nothing said about the run
    pub fn is_default(&self) -> bool {
        *self == RunRow::new(&self.file)
    }

    pub fn get(&self, field: Field) -> String {
        let num = |x: Option<u32>| x.map_or(String::new(), |x| x.to_string());
        match field {
            Field::Condition => self.condition.clone(),
            Field::BioRep => num(self.bio_rep),
            Field::TechRep => num(self.tech_rep),
            Field::Fraction => num(self.fraction),
            Field::Batch => self.batch.clone(),
            Field::Plex => self.plex.clone(),
            Field::Type => serde_json::to_value(self.run_type).ok().and_then(|v| v.as_str().map(str::to_string)).unwrap_or_default(),
        }
    }

    /// Set `field` from text (empty clears it); false when a number or a
    /// type was wanted and the text holds none
    pub fn set(&mut self, field: Field, text: &str) -> bool {
        let text = text.trim();
        let number = |x: &mut Option<u32>| -> bool {
            if text.is_empty() {
                *x = None;
                return true;
            }
            match parse_number(text) {
                Some(n) => {
                    *x = Some(n);
                    true
                }
                None => false,
            }
        };
        match field {
            Field::Condition => self.condition = text.to_string(),
            Field::BioRep => return number(&mut self.bio_rep),
            Field::TechRep => return number(&mut self.tech_rep),
            Field::Fraction => return number(&mut self.fraction),
            Field::Batch => self.batch = text.to_string(),
            Field::Plex => self.plex = text.to_string(),
            Field::Type => match (text.is_empty(), parse_type(text)) {
                (true, _) => self.run_type = RunType::Sample,
                (false, Some(t)) => self.run_type = t,
                (false, None) => return false,
            },
        }
        true
    }
}

/// The experiment design: a row per run with anything said about it
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Design {
    pub runs: Vec<RunRow>,
}

impl Design {
    pub fn row(&self, file: &str) -> Option<&RunRow> {
        self.runs.iter().find(|r| r.file == file)
    }

    /// The run's row (all unset when none)
    pub fn get(&self, file: &str) -> RunRow {
        self.row(file).cloned().unwrap_or_else(|| RunRow::new(file))
    }

    pub fn row_mut(&mut self, file: &str) -> &mut RunRow {
        match self.runs.iter().position(|r| r.file == file) {
            Some(at) => &mut self.runs[at],
            None => {
                self.runs.push(RunRow::new(file));
                self.runs.last_mut().expect("just pushed")
            }
        }
    }

    /// Drop the rows with nothing said
    pub fn prune(&mut self) {
        self.runs.retain(|r| !r.is_default());
    }

    /// The conditions of the runs `files`, in order of their first run, with
    /// their numbers of runs
    pub fn conditions(&self, files: &[String]) -> Vec<(String, usize)> {
        let mut out: Vec<(String, usize)> = Vec::new();
        for f in files {
            let Some(r) = self.row(f).filter(|r| !r.condition.trim().is_empty()) else { continue };
            match out.iter_mut().find(|(c, _)| *c == r.condition) {
                Some((_, n)) => *n += 1,
                None => out.push((r.condition.clone(), 1)),
            }
        }
        out
    }

    /// The plexes of the runs `files`, in order of their first run
    pub fn plexes(&self, files: &[String]) -> Vec<String> {
        let mut out: Vec<String> = Vec::new();
        for f in files {
            if let Some(r) = self.row(f) {
                let p = r.plex.trim();
                if !p.is_empty() && r.run_type.quantified() && !out.iter().any(|x| x == p) {
                    out.push(p.to_string());
                }
            }
        }
        out
    }

    /// sage.exe's `quant.experiments`: the runs `files` (file names) first,
    /// then any other run the design names; the experiment is the
    /// condition, or with isobaric labels the plex, as XNova 2.6 had it
    pub fn to_json(&self, files: &[String], isobaric: bool) -> Vec<Value> {
        let mut seen = BTreeSet::new();
        files
            .iter()
            .chain(self.runs.iter().map(|r| &r.file))
            .filter(|f| seen.insert(f.as_str()))
            .filter_map(|f| self.row(f))
            .filter(|r| !r.is_default())
            .map(|r| {
                let mut m = Map::new();
                m.insert("file".into(), json!(r.file));
                let experiment = if isobaric { r.plex.trim() } else { r.condition.trim() };
                if !experiment.is_empty() {
                    m.insert("experiment".into(), json!(experiment));
                }
                if let (false, Some(x)) = (isobaric, r.bio_rep) {
                    m.insert("replicate".into(), json!(x));
                }
                if let Some(x) = r.tech_rep {
                    m.insert("tech_rep".into(), json!(x));
                }
                if let Some(x) = r.fraction {
                    m.insert("fraction".into(), json!(x));
                }
                if !r.batch.trim().is_empty() {
                    m.insert("batch".into(), json!(r.batch.trim()));
                }
                if !r.plex.trim().is_empty() {
                    m.insert("plex".into(), json!(r.plex.trim()));
                }
                if r.run_type != RunType::Sample {
                    m.insert("type".into(), serde_json::to_value(r.run_type).unwrap_or(Value::Null));
                }
                if !r.labels.is_empty() {
                    m.insert("labels".into(), json!(r.labels));
                }
                Value::Object(m)
            })
            .collect()
    }

    /// Read `quant.experiments` back. With isobaric labels a run's
    /// experiment is its plex (XNova 2.6's TMT designs have no `plex`).
    pub fn from_json(rows: &[Value], isobaric: bool) -> Self {
        let mut d = Design::default();
        for v in rows {
            let Ok(x) = serde_json::from_value::<RunDesign>(v.clone()) else { continue };
            let mut r = RunRow::new(file_name(&x.file));
            let experiment = x.experiment.trim().to_string();
            r.plex = x.plex.trim().to_string();
            if isobaric {
                if r.plex.is_empty() {
                    r.plex = experiment;
                } else if experiment != r.plex {
                    r.condition = experiment;
                }
            } else {
                r.condition = experiment;
                r.bio_rep = x.replicate;
            }
            r.tech_rep = x.tech_rep;
            r.fraction = x.fraction;
            r.batch = x.batch;
            r.run_type = x.run_type;
            r.labels = x
                .labels
                .into_iter()
                .map(|(l, c)| (l.trim().to_string(), c.trim().to_string()))
                .filter(|(l, c)| !l.is_empty() && !c.is_empty())
                .collect();
            if !r.is_default() && d.row(&r.file).is_none() {
                d.runs.push(r);
            }
        }
        d
    }

    /// MS1 labelling: the runs `files` carry these conditions in these
    /// labels (label -> condition; an empty condition: none)
    pub fn set_labels(&mut self, files: &[String], labels: &BTreeMap<String, String>) {
        let given: BTreeMap<String, String> = labels
            .iter()
            .map(|(l, c)| (l.trim().to_string(), c.trim().to_string()))
            .filter(|(l, c)| !l.is_empty() && !c.is_empty())
            .collect();
        for f in files {
            self.row_mut(f).labels = given.clone();
        }
        self.prune();
    }

    /// Label swaps: labels `a` and `b` exchange their conditions in the runs
    /// `files`
    pub fn swap_labels(&mut self, files: &[String], a: &str, b: &str) {
        for f in files {
            let labels = &mut self.row_mut(f).labels;
            let (x, y) = (labels.remove(a), labels.remove(b));
            if let Some(y) = y {
                labels.insert(a.to_string(), y);
            }
            if let Some(x) = x {
                labels.insert(b.to_string(), x);
            }
        }
        self.prune();
    }

    /// The conditions the runs' labels carry, in order of their first run
    pub fn label_conditions(&self, files: &[String]) -> Vec<String> {
        let mut out: Vec<String> = Vec::new();
        for f in files {
            if let Some(r) = self.row(f) {
                for c in r.labels.values() {
                    if !out.contains(c) {
                        out.push(c.clone());
                    }
                }
            }
        }
        out
    }

    /// Set `field` of the runs `files` from text; the runs whose text was
    /// not a number (or a type) are returned
    pub fn set_field(&mut self, files: &[String], field: Field, text: &str) -> Vec<String> {
        if field == Field::Condition {
            self.set_condition(files, text);
            return Vec::new();
        }
        let mut refused = Vec::new();
        for f in files {
            if !self.row_mut(f).set(field, text) {
                refused.push(f.clone());
            }
        }
        self.prune();
        refused
    }

    /// Give the runs `files` (in this order) the condition `condition`, each
    /// the condition's next free biological replicate number; a run whose
    /// fraction follows the previous run's continues that run's sample.
    /// Empty: no condition, no replicate.
    pub fn set_condition(&mut self, files: &[String], condition: &str) {
        let condition = condition.trim();
        if condition.is_empty() {
            for f in files {
                let r = self.row_mut(f);
                r.condition.clear();
                r.bio_rep = None;
            }
            self.prune();
            return;
        }
        let changing: BTreeSet<&str> = files.iter().map(String::as_str).collect();
        let mut used: BTreeSet<u32> = self
            .runs
            .iter()
            .filter(|r| r.condition == condition && !changing.contains(r.file.as_str()))
            .filter_map(|r| r.bio_rep)
            .collect();
        let mut current: Option<u32> = None;
        let mut last_fraction: Option<u32> = None;
        for f in files {
            let fraction = self.row(f).and_then(|r| r.fraction);
            let rep = match (fraction, last_fraction, current) {
                (Some(a), Some(b), Some(rep)) if a > b => rep,
                _ => {
                    let mut n = 1;
                    while used.contains(&n) {
                        n += 1;
                    }
                    used.insert(n);
                    n
                }
            };
            current = Some(rep);
            last_fraction = fraction;
            let r = self.row_mut(f);
            r.condition = condition.to_string();
            r.bio_rep = Some(rep);
        }
    }

    /// Number the biological replicates of `conditions` 1, 2, ... in the
    /// order of `order` (all runs as shown): runs that shared a number
    /// share the new one
    pub fn renumber(&mut self, order: &[String], conditions: &BTreeSet<String>) {
        for c in conditions {
            let mut map: HashMap<u32, u32> = HashMap::new();
            let mut next = 1;
            for f in order {
                let Some(r) = self.runs.iter_mut().find(|r| r.file == *f && r.condition == *c) else { continue };
                let new = match r.bio_rep {
                    Some(old) => *map.entry(old).or_insert_with(|| {
                        next += 1;
                        next - 1
                    }),
                    None => {
                        next += 1;
                        next - 1
                    }
                };
                r.bio_rep = Some(new);
            }
        }
    }

    /// Number `field` of the runs `files` 1, 2, ... in this order
    pub fn number(&mut self, files: &[String], field: Field) {
        for (i, f) in files.iter().enumerate() {
            let n = Some(i as u32 + 1);
            let r = self.row_mut(f);
            match field {
                Field::BioRep => r.bio_rep = n,
                Field::TechRep => r.tech_rep = n,
                Field::Fraction => r.fraction = n,
                _ => {}
            }
        }
    }

    /// The runs `files` are injections of one sample: the first run's
    /// condition and replicate, technical replicates 1, 2, ...
    pub fn injections(&mut self, files: &[String]) {
        let Some(first) = files.first() else { return };
        let (condition, bio_rep) = {
            let r = self.get(first);
            (r.condition, r.bio_rep)
        };
        for (i, f) in files.iter().enumerate() {
            let r = self.row_mut(f);
            r.condition = condition.clone();
            r.bio_rep = bio_rep;
            r.tech_rep = Some(i as u32 + 1);
        }
    }

    /// The runs `files` (in this order) are the fractions of one sample: the
    /// condition `condition` (else the first run's), the first run's
    /// biological and technical replicate when it has that condition (else
    /// the condition's next free replicate), and fractions 1, 2, ... in this
    /// order unless every run has a fraction already. Returns the condition
    /// and replicate; `Err` when there is no run or no condition.
    pub fn fractions(&mut self, files: &[String], condition: &str) -> Result<(String, u32), String> {
        let Some(first) = files.first() else { return Err("Select the sample's runs first".into()) };
        let first_row = self.get(first);
        let condition = if condition.trim().is_empty() { first_row.condition.clone() } else { condition.trim().to_string() };
        if condition.is_empty() {
            return Err("Type the sample's condition first".into());
        }
        let changing: BTreeSet<&str> = files.iter().map(String::as_str).collect();
        let bio_rep = match (first_row.condition == condition, first_row.bio_rep) {
            (true, Some(r)) => r,
            _ => {
                let used: BTreeSet<u32> = self
                    .runs
                    .iter()
                    .filter(|r| r.condition == condition && !changing.contains(r.file.as_str()))
                    .filter_map(|r| r.bio_rep)
                    .collect();
                let mut n = 1;
                while used.contains(&n) {
                    n += 1;
                }
                n
            }
        };
        let numbered = files.iter().all(|f| self.get(f).fraction.is_some());
        for (i, f) in files.iter().enumerate() {
            let r = self.row_mut(f);
            r.condition = condition.clone();
            r.bio_rep = Some(bio_rep);
            r.tech_rep = first_row.tech_rep;
            if !numbered {
                r.fraction = Some(i as u32 + 1);
            }
        }
        Ok((condition, bio_rep))
    }

    /// A condition's samples (biological and technical replicate) and the
    /// most runs (fractions) one of them has
    pub fn samples_of(&self, files: &[String], condition: &str) -> (usize, usize) {
        let mut runs: BTreeMap<(Option<u32>, Option<u32>), usize> = BTreeMap::new();
        for f in files {
            if let Some(r) = self.row(f).filter(|r| r.condition == condition && r.run_type.quantified()) {
                *runs.entry((r.bio_rep, r.tech_rep)).or_default() += 1;
            }
        }
        (runs.len(), runs.values().copied().max().unwrap_or(0))
    }

    /// Forget all but the files of the runs `files`
    pub fn clear(&mut self, files: &[String]) {
        let gone: BTreeSet<&str> = files.iter().map(String::as_str).collect();
        self.runs.retain(|r| !gone.contains(r.file.as_str()));
    }

    /// Rename (or merge into another) a condition
    pub fn rename_condition(&mut self, from: &str, to: &str) {
        let to = to.trim();
        if to.is_empty() || from == to {
            return;
        }
        let merging = self.runs.iter().any(|r| r.condition == to);
        let mut used: BTreeSet<u32> = self.runs.iter().filter(|r| r.condition == to).filter_map(|r| r.bio_rep).collect();
        let mut renamed: HashMap<u32, u32> = HashMap::new();
        for r in self.runs.iter_mut().filter(|r| r.condition == from) {
            r.condition = to.to_string();
            // merged: replicates numbered on after the condition's own
            if let (true, Some(old)) = (merging, r.bio_rep) {
                let new = *renamed.entry(old).or_insert_with(|| {
                    let mut n = 1;
                    while used.contains(&n) {
                        n += 1;
                    }
                    used.insert(n);
                    n
                });
                r.bio_rep = Some(new);
            }
        }
    }
}

/// How file names are split into tokens
#[derive(Clone, Debug, PartialEq)]
pub struct Splitter {
    /// Each character splits
    pub delimiters: String,
    /// Letters and digits apart (`Ctrl3`: `Ctrl`, `3`)
    pub split_alnum: bool,
    /// Positions counted from the end
    pub from_end: bool,
    /// The folder's name is the first token
    pub with_folder: bool,
}

impl Default for Splitter {
    fn default() -> Self {
        Self { delimiters: "_- ".into(), split_alnum: false, from_end: false, with_folder: false }
    }
}

impl Splitter {
    /// The byte ranges of the tokens of a file name's stem (the folder not
    /// counted)
    pub fn spans(&self, name: &str) -> Vec<(usize, usize)> {
        let stem_len = file_stem(name).len();
        let stem = &name[..stem_len.min(name.len())];
        let mut out = Vec::new();
        let mut start = None;
        let mut digit: Option<bool> = None;
        for (i, c) in stem.char_indices() {
            if self.delimiters.contains(c) {
                if let Some(s) = start.take() {
                    out.push((s, i));
                }
                digit = None;
                continue;
            }
            let d = c.is_ascii_digit();
            match start {
                None => start = Some(i),
                Some(s) if self.split_alnum && digit.is_some_and(|x| x != d) => {
                    out.push((s, i));
                    start = Some(i);
                }
                _ => {}
            }
            digit = Some(d);
        }
        if let Some(s) = start {
            out.push((s, stem.len()));
        }
        out
    }

    /// The tokens of a run: its folder's name (`with_folder`), then its file
    /// name's
    pub fn tokens(&self, path: &str) -> Vec<String> {
        let name = file_name(path);
        let mut out = Vec::new();
        if self.with_folder {
            let f = folder_name(path);
            if !f.is_empty() {
                out.push(f.to_string());
            }
        }
        out.extend(self.spans(name).into_iter().map(|(a, b)| name[a..b].to_string()));
        out
    }

    /// The position (as `from_end` counts) of token `i` of `n`
    pub fn position_of(&self, n: usize, i: usize) -> usize {
        if self.from_end {
            n.saturating_sub(i + 1)
        } else {
            i
        }
    }

    /// The index in a run's tokens of position `position`
    pub fn index_of(&self, n: usize, position: usize) -> Option<usize> {
        if self.from_end {
            n.checked_sub(position + 1)
        } else {
            (position < n).then_some(position)
        }
    }

    pub fn token(&self, path: &str, position: usize) -> Option<String> {
        let t = self.tokens(path);
        self.index_of(t.len(), position).map(|i| t[i].clone())
    }

    /// The tokens at `positions`, joined by `joiner` (none if one is missing)
    pub fn pick(&self, path: &str, positions: &[usize], joiner: &str) -> Option<String> {
        if positions.is_empty() {
            return None;
        }
        let parts: Option<Vec<String>> = positions.iter().map(|&p| self.token(path, p)).collect();
        parts.map(|p| p.join(joiner))
    }
}

/// What a token position seems to hold
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Guess {
    /// The same in every run: nothing to tell runs apart
    Same,
    /// A date (`20261212`): a batch
    Date,
    /// Different in every run: a run number
    RunId,
    Condition,
    BioRep,
    TechRep,
    Fraction,
    Plex,
    Other,
}

impl Guess {
    /// The field it fills
    pub fn field(self) -> Option<Field> {
        match self {
            Guess::Date => Some(Field::Batch),
            Guess::Condition => Some(Field::Condition),
            Guess::BioRep => Some(Field::BioRep),
            Guess::TechRep => Some(Field::TechRep),
            Guess::Fraction => Some(Field::Fraction),
            Guess::Plex => Some(Field::Plex),
            Guess::Same | Guess::RunId | Guess::Other => None,
        }
    }

    pub fn describe(self) -> &'static str {
        match self {
            Guess::Same => "the same in every run",
            Guess::Date => "a date",
            Guess::RunId => "different in every run",
            Guess::Condition => "a few values, each repeated",
            Guess::BioRep => "replicate numbers",
            Guess::TechRep => "injections",
            Guess::Fraction => "fractions",
            Guess::Plex => "plexes",
            Guess::Other => "text",
        }
    }
}

/// One token position's values and what they seem to be
#[derive(Clone, Debug, PartialEq)]
pub struct Suggestion {
    pub position: usize,
    pub guess: Guess,
    /// Its values, in order of their first run
    pub values: Vec<String>,
}

fn is_date(v: &str) -> bool {
    if !v.chars().all(|c| c.is_ascii_digit()) {
        return false;
    }
    let n = |s: &str| s.parse::<u32>().unwrap_or(0);
    match v.len() {
        8 => (1990..=2100).contains(&n(&v[..4])) && (1..=12).contains(&n(&v[4..6])) && (1..=31).contains(&n(&v[6..])),
        6 => (1..=12).contains(&n(&v[2..4])) && (1..=31).contains(&n(&v[4..])),
        _ => false,
    }
}

fn classify(values: &[String]) -> Guess {
    let n = values.len();
    let distinct: BTreeSet<&str> = values.iter().map(String::as_str).collect();
    if distinct.len() == 1 {
        return Guess::Same;
    }
    if values.iter().all(|v| is_date(v)) {
        return Guess::Date;
    }
    let prefixed = |prefixes: &[&str]| {
        values.iter().all(|v| {
            let l = v.to_ascii_lowercase();
            prefixes.iter().any(|p| l.strip_prefix(p).is_some_and(|rest| !rest.is_empty() && rest.chars().all(|c| c.is_ascii_digit())))
        })
    };
    if prefixed(&["fraction", "frac", "fr", "f"]) {
        return Guess::Fraction;
    }
    if prefixed(&["plex", "tmt", "mixture", "mix", "set"]) {
        return Guess::Plex;
    }
    if prefixed(&["injection", "inj", "techrep", "tech", "tr"]) {
        return Guess::TechRep;
    }
    if prefixed(&["biorep", "rep", "br", "bio", "r"]) {
        return Guess::BioRep;
    }
    if distinct.len() == n && n > 2 {
        return Guess::RunId;
    }
    let numeric = values.iter().all(|v| !v.is_empty() && v.chars().all(|c| c.is_ascii_digit()));
    if numeric {
        return if values.iter().all(|v| v.len() <= 2) { Guess::BioRep } else { Guess::Other };
    }
    if distinct.len() < n {
        Guess::Condition
    } else {
        Guess::Other
    }
}

/// What each token position of the runs `paths` seems to hold; `Err` with
/// the fewest and most tokens when the runs split into different numbers
/// of tokens (and positions count from the start)
pub fn suggest(splitter: &Splitter, paths: &[String]) -> Result<Vec<Suggestion>, (usize, usize)> {
    let counts: Vec<usize> = paths.iter().map(|p| splitter.tokens(p).len()).collect();
    let (lo, hi) = (counts.iter().copied().min().unwrap_or(0), counts.iter().copied().max().unwrap_or(0));
    if lo != hi && !splitter.from_end {
        return Err((lo, hi));
    }
    let mut out = Vec::new();
    for position in 0..lo {
        let values: Vec<String> = paths.iter().filter_map(|p| splitter.token(p, position)).collect();
        let mut distinct: Vec<String> = Vec::new();
        for v in &values {
            if !distinct.contains(v) {
                distinct.push(v.clone());
            }
        }
        out.push(Suggestion { position, guess: classify(&values), values: distinct });
    }
    Ok(out)
}

/// A regular expression's named groups and the fields they fill
pub fn regex_groups(re: &regex::Regex) -> Vec<(String, Option<Field>)> {
    re.capture_names().flatten().map(|g| (g.to_string(), Field::from_name(g))).collect()
}

/// The fields a regular expression's named groups take from a run's file
/// name without its extension (none: it does not match)
pub fn regex_values(re: &regex::Regex, path: &str) -> Option<Vec<(Field, String)>> {
    let stem = file_stem(file_name(path));
    let caps = re.captures(&stem)?;
    Some(
        re.capture_names()
            .flatten()
            .filter_map(|g| Some((Field::from_name(g)?, caps.name(g)?.as_str().to_string())))
            .collect(),
    )
}

/// A sample sheet's kind
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SheetKind {
    /// A table with a header row
    Table,
    /// FragPipe's `.fp-manifest`: path, experiment, bioreplicate, data type
    Manifest,
    /// MSstatsTMT's annotation: Run, Fraction, TechRepMixture, Channel,
    /// Condition, BioReplicate, Mixture
    MsstatsTmt,
    /// One column without a header: values for the selected runs, in order
    Values,
}

/// What a sheet's column fills
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Target {
    Ignore,
    /// The run (file, path or run name)
    File,
    Field(Field),
    /// Isobaric: the channel
    Channel,
    /// Isobaric: the channel's sample
    Sample,
}

impl Target {
    pub fn label(self) -> &'static str {
        match self {
            Target::Ignore => "ignored",
            Target::File => "Run (file)",
            Target::Field(f) => f.label(),
            Target::Channel => "Channel",
            Target::Sample => "Channel's sample",
        }
    }

    pub const CHOICES: [Target; 11] = [
        Target::Ignore,
        Target::File,
        Target::Field(Field::Condition),
        Target::Field(Field::BioRep),
        Target::Field(Field::TechRep),
        Target::Field(Field::Fraction),
        Target::Field(Field::Batch),
        Target::Field(Field::Plex),
        Target::Field(Field::Type),
        Target::Channel,
        Target::Sample,
    ];
}

/// A sample sheet read from a file or the clipboard
#[derive(Clone, Debug, PartialEq)]
pub struct Sheet {
    pub kind: SheetKind,
    pub header: Vec<String>,
    pub rows: Vec<Vec<String>>,
    pub targets: Vec<Target>,
}

fn looks_like_run(v: &str) -> bool {
    let l = v.trim().trim_end_matches(['/', '\\']).to_ascii_lowercase();
    [".raw", ".d", ".mzml", ".mzml.gz", ".mgf", ".mzxml"].iter().any(|e| l.ends_with(e))
}

/// Read a sample sheet: tab-, comma- or semicolon-separated, with a header
/// (a FragPipe manifest has none; one column without a header is a list of
/// values)
pub fn parse_sheet(text: &str, file: Option<&str>) -> Result<Sheet, String> {
    let text = text.trim_start_matches('\u{feff}');
    let Some(first) = text.lines().find(|l| !l.trim().is_empty()) else { return Err("the sheet is empty".into()) };
    let delimiter = [b'\t', b',', b';'].into_iter().max_by_key(|&d| first.matches(d as char).count()).unwrap_or(b'\t');
    let mut reader = csv::ReaderBuilder::new().delimiter(delimiter).has_headers(false).flexible(true).from_reader(text.as_bytes());
    let mut rows: Vec<Vec<String>> = Vec::new();
    for r in reader.records() {
        let r = r.map_err(|e| e.to_string())?;
        let row: Vec<String> = r.iter().map(|x| x.trim().to_string()).collect();
        if row.iter().any(|x| !x.is_empty()) {
            rows.push(row);
        }
    }
    let width = rows.iter().map(Vec::len).max().unwrap_or(0);
    if rows.is_empty() {
        return Err("the sheet is empty".into());
    }
    let manifest = file.is_some_and(|f| f.to_ascii_lowercase().ends_with(".fp-manifest"))
        || (width >= 2 && looks_like_run(&rows[0][0]) && rows[0].iter().skip(1).all(|x| Field::from_name(x).is_none()));
    if manifest {
        let header: Vec<String> =
            ["path", "experiment", "bioreplicate", "data type"].iter().take(width.max(2)).map(|s| s.to_string()).collect();
        let targets = [Target::File, Target::Field(Field::Condition), Target::Field(Field::BioRep), Target::Ignore]
            .into_iter()
            .take(header.len())
            .collect();
        return Ok(Sheet { kind: SheetKind::Manifest, header, rows, targets });
    }
    if width == 1 {
        return Ok(Sheet { kind: SheetKind::Values, header: vec!["value".into()], rows, targets: vec![Target::Ignore] });
    }
    let header = rows.remove(0);
    let lower: Vec<String> = header.iter().map(|h| h.to_ascii_lowercase()).collect();
    let tmt = lower.iter().any(|h| h == "channel") && lower.iter().any(|h| h == "mixture");
    let targets = header.iter().map(|h| guess_target(h, tmt)).collect();
    Ok(Sheet { kind: if tmt { SheetKind::MsstatsTmt } else { SheetKind::Table }, header, rows, targets })
}

/// The column a header names
fn guess_target(header: &str, tmt: bool) -> Target {
    let n: String = header.to_ascii_lowercase().chars().filter(|c| c.is_ascii_alphanumeric()).collect();
    match n.as_str() {
        "file" | "path" | "run" | "rawfile" | "filename" | "spectrumfile" | "datafile" | "msfile" | "runname" | "rawfilename" => {
            Target::File
        }
        "channel" => Target::Channel,
        // MSstatsTMT: a channel's BioReplicate is its sample
        "bioreplicate" if tmt => Target::Sample,
        "sample" | "samplename" if tmt => Target::Sample,
        _ => Field::from_name(header).map_or(Target::Ignore, Target::Field),
    }
}

/// What importing a sheet did
#[derive(Clone, Debug, Default, PartialEq)]
pub struct ImportReport {
    /// Runs given a value
    pub runs: usize,
    /// Channels annotated
    pub channels: usize,
    /// The sheet's rows naming no run
    pub unmatched: Vec<String>,
    /// Values a numeric field could not take
    pub refused: usize,
}

impl ImportReport {
    pub fn text(&self) -> String {
        let mut parts = vec![format!("{} run(s) set", self.runs)];
        if self.channels > 0 {
            parts.push(format!("{} channel(s) annotated", self.channels));
        }
        if !self.unmatched.is_empty() {
            let shown: Vec<&str> = self.unmatched.iter().take(5).map(String::as_str).collect();
            parts.push(format!(
                "{} row(s) name no run ({}{})",
                self.unmatched.len(),
                shown.join(", "),
                if self.unmatched.len() > 5 { ", ..." } else { "" }
            ));
        }
        if self.refused > 0 {
            parts.push(format!("{} value(s) were not numbers or run types", self.refused));
        }
        parts.join("; ")
    }
}

/// The run (of `paths`) a sheet's value names: by file name, then by name
/// without its extension, then the one run whose name contains it
pub fn match_run<'a>(value: &str, paths: &'a [String]) -> Option<&'a String> {
    let v = value.trim().trim_end_matches(['/', '\\']);
    if v.is_empty() {
        return None;
    }
    let name = file_name(v);
    let stem = file_stem(name).to_ascii_lowercase();
    paths
        .iter()
        .find(|p| file_name(p).eq_ignore_ascii_case(name))
        .or_else(|| paths.iter().find(|p| file_stem(file_name(p)).to_ascii_lowercase() == stem))
        .or_else(|| {
            let hits: Vec<&String> = paths.iter().filter(|p| file_stem(file_name(p)).to_ascii_lowercase().contains(&stem)).collect();
            (hits.len() == 1).then(|| hits[0])
        })
}

/// Apply a sheet to the runs `paths` and, for isobaric labels, to the
/// plexes' channels (`channels`: the label type's)
pub fn apply_sheet(
    design: &mut Design,
    plexes: &mut Vec<PlexAnnotation>,
    sheet: &Sheet,
    paths: &[String],
    isobaric: bool,
    channels: &[String],
) -> ImportReport {
    let mut report = ImportReport::default();
    let Some(file_col) = sheet.targets.iter().position(|t| *t == Target::File) else {
        report.unmatched = sheet.rows.iter().map(|r| r.join(" ")).collect();
        return report;
    };
    let channel_col = sheet.targets.iter().position(|t| *t == Target::Channel);
    let sample_col = sheet.targets.iter().position(|t| *t == Target::Sample);
    let condition_col = sheet.targets.iter().position(|t| *t == Target::Field(Field::Condition));
    let replicate_col = sheet.targets.iter().position(|t| *t == Target::Field(Field::BioRep));
    let mut runs_set: BTreeSet<String> = BTreeSet::new();
    // isobaric: (plex, channel) -> annotation
    let mut annotated: BTreeMap<(String, String), ChannelAnnotation> = BTreeMap::new();
    for row in &sheet.rows {
        let cell = |i: usize| row.get(i).map_or("", |x| x.trim());
        let Some(path) = match_run(cell(file_col), paths) else {
            if !cell(file_col).is_empty() {
                report.unmatched.push(cell(file_col).to_string());
            }
            continue;
        };
        let name = file_name(path).to_string();
        for (i, t) in sheet.targets.iter().enumerate() {
            let Target::Field(f) = *t else { continue };
            // a manifest's experiment is a TMT plex
            let f = if sheet.kind == SheetKind::Manifest && f == Field::Condition && isobaric { Field::Plex } else { f };
            // a channel row's condition and replicate are the channel's
            if channel_col.is_some() && matches!(f, Field::Condition | Field::BioRep) {
                continue;
            }
            let v = cell(i);
            if v.is_empty() {
                continue;
            }
            if !design.row_mut(&name).set(f, v) {
                report.refused += 1;
            }
        }
        runs_set.insert(name.clone());
        if let (true, Some(cc)) = (isobaric, channel_col) {
            let channel = cell(cc).to_string();
            if !channels.contains(&channel) {
                continue;
            }
            let plex = design.get(&name).plex;
            let plex = if plex.is_empty() { "plex1".to_string() } else { plex };
            let condition = condition_col.map_or("", |i| cell(i));
            let replicate = replicate_col.map_or("", |i| cell(i));
            let sample = sample_col.map_or("", |i| cell(i));
            let role = match condition.to_ascii_lowercase().as_str() {
                "norm" => ChannelRole::Bridge,
                "empty" => ChannelRole::Empty,
                _ if sample.eq_ignore_ascii_case("NA") => ChannelRole::Empty,
                _ => ChannelRole::Sample,
            };
            let a = match role {
                ChannelRole::Sample => ChannelAnnotation {
                    channel: channel.clone(),
                    sample: if sample.is_empty() { format!("{condition}_{replicate}") } else { sample.to_string() },
                    condition: condition.to_string(),
                    replicate: replicate.to_string(),
                    role,
                },
                ChannelRole::Bridge => {
                    ChannelAnnotation { channel: channel.clone(), sample: format!("Bridge_{plex}"), role, ..Default::default() }
                }
                ChannelRole::Empty => ChannelAnnotation { channel: channel.clone(), sample: "NA".into(), role, ..Default::default() },
            };
            annotated.insert((plex, channel), a);
        }
    }
    report.runs = runs_set.len();
    report.channels = annotated.len();
    // each plex's channels, the ones not in the sheet as they were
    let mut by_plex: BTreeMap<String, Vec<ChannelAnnotation>> = BTreeMap::new();
    for ((plex, _), a) in annotated {
        by_plex.entry(plex).or_default().push(a);
    }
    for (plex, given) in by_plex {
        let mut iso = crate::isobaric::IsoSettings { plexes: std::mem::take(plexes), ..Default::default() };
        let mut rows = iso.channels_of(&plex, channels);
        for a in given {
            if let Some(r) = rows.iter_mut().find(|r| r.channel == a.channel) {
                *r = a;
            }
        }
        iso.set_channels(&plex, rows);
        *plexes = iso.plexes;
    }
    design.prune();
    report
}

/// The runs `paths` as XNova's design table (sage.exe writes the same
/// columns to design.tsv): a row per run, or per run and channel with
/// isobaric labels (the label type's channels, the plexes' annotation and,
/// hyperplexed, the SILAC labels: a row per channel and label,
/// `<channel>_<label>`)
pub fn design_tsv(design: &Design, paths: &[String], isobaric: Option<(&[String], &crate::isobaric::IsoSettings, &[String])>) -> String {
    let mut out = String::from("file\ttype\tplex\tfraction\ttech_rep\tbatch\tchannel\trole\tsample\tcondition\tbio_rep\n");
    let num = |x: Option<u32>| x.map_or(String::new(), |x| x.to_string());
    for p in paths {
        let r = design.get(file_name(p));
        let kind = r.get(Field::Type);
        match isobaric {
            Some((channels, iso, labels)) if r.run_type.quantified() => {
                let plex = if r.plex.is_empty() { "plex1".to_string() } else { r.plex.clone() };
                for (label, rows) in iso.lanes_of(&plex, labels, channels) {
                for a in rows {
                    let channel = label.as_ref().map_or(a.channel.clone(), |l| format!("{}_{l}", a.channel));
                    let role = if a.role == ChannelRole::Bridge {
                        "bridge"
                    } else if a.left_out() {
                        "empty"
                    } else {
                        "sample"
                    };
                    let sample = if role == "empty" { "" } else { a.sample.as_str() };
                    let (condition, replicate) = if role == "sample" { (a.condition.as_str(), a.replicate.as_str()) } else { ("", "") };
                    out += &[
                        r.file.as_str(),
                        &kind,
                        &plex,
                        &num(r.fraction),
                        &num(r.tech_rep),
                        &r.batch,
                        &channel,
                        role,
                        sample,
                        condition,
                        replicate,
                    ]
                    .join("\t");
                    out.push('\n');
                }
                }
            }
            _ => {
                let sample = match (&r.condition, r.bio_rep) {
                    (c, _) if c.is_empty() => file_stem(&r.file),
                    (c, Some(b)) => format!("{c}_{b}"),
                    (c, None) => c.clone(),
                };
                let sample = if r.run_type.quantified() { sample } else { String::new() };
                out += &[
                    r.file.as_str(),
                    &kind,
                    &r.plex,
                    &num(r.fraction),
                    &num(r.tech_rep),
                    &r.batch,
                    "",
                    "",
                    &sample,
                    &r.condition,
                    &num(r.bio_rep),
                ]
                .join("\t");
                out.push('\n');
            }
        }
    }
    out
}

/// FragPipe's manifest (`.fp-manifest`): path, experiment (the condition, or
/// the plex), bioreplicate, data type
pub fn fragpipe_manifest(design: &Design, paths: &[String], isobaric: bool) -> String {
    let mut out = String::new();
    for p in paths {
        let r = design.get(file_name(p));
        if r.run_type == RunType::Exclude {
            continue;
        }
        let experiment = if isobaric { r.plex.clone() } else { r.condition.clone() };
        let bio = if isobaric { String::new() } else { r.bio_rep.map_or(String::new(), |b| b.to_string()) };
        out += &format!("{p}\t{experiment}\t{bio}\tDDA\n");
    }
    out
}

fn csv_field(x: &str) -> String {
    if x.contains([',', '"', '\n']) {
        format!("\"{}\"", x.replace('"', "\"\""))
    } else {
        x.to_string()
    }
}

/// MSstats' annotation: Run, Condition, BioReplicate, Fraction,
/// TechReplicate
pub fn msstats_annotation(design: &Design, paths: &[String]) -> String {
    let mut out = String::from("Run,Condition,BioReplicate,Fraction,TechReplicate\n");
    for p in paths {
        let r = design.get(file_name(p));
        if !r.run_type.quantified() {
            continue;
        }
        let condition = if r.condition.is_empty() { file_stem(&r.file) } else { r.condition.clone() };
        let bio = match r.bio_rep {
            Some(b) => format!("{condition}_{b}"),
            None => condition.clone(),
        };
        out += &format!(
            "{},{},{},{},{}\n",
            csv_field(&r.file),
            csv_field(&condition),
            csv_field(&bio),
            r.fraction.unwrap_or(1),
            r.tech_rep.unwrap_or(1)
        );
    }
    out
}

/// MSstatsTMT's annotation: Run, Fraction, TechRepMixture, Channel,
/// Condition (`Norm`: the bridge, `Empty`), BioReplicate, Mixture; with
/// hyperplexing (the SILAC labels) a channel per label, `<channel>_<label>`
pub fn msstats_tmt_annotation(
    design: &Design,
    paths: &[String],
    channels: &[String],
    iso: &crate::isobaric::IsoSettings,
    labels: &[String],
) -> String {
    let mut out = String::from("Run,Fraction,TechRepMixture,Channel,Condition,BioReplicate,Mixture\n");
    let mut fraction_of: HashMap<String, u32> = HashMap::new();
    for p in paths {
        let r = design.get(file_name(p));
        if !r.run_type.quantified() {
            continue;
        }
        let plex = if r.plex.is_empty() { "plex1".to_string() } else { r.plex.clone() };
        let n = fraction_of.entry(plex.clone()).or_insert(0);
        *n += 1;
        let fraction = r.fraction.unwrap_or(*n);
        for (label, rows) in iso.lanes_of(&plex, labels, channels) {
        for a in rows {
            let channel = label.as_ref().map_or(a.channel.clone(), |l| format!("{}_{l}", a.channel));
            let (condition, bio) = if a.role == ChannelRole::Bridge {
                ("Norm".to_string(), "Norm".to_string())
            } else if a.left_out() {
                ("Empty".to_string(), "Empty".to_string())
            } else {
                let c = if a.condition.is_empty() { a.sample.clone() } else { a.condition.clone() };
                (c, a.sample.clone())
            };
            out += &format!(
                "{},{},{},{},{},{},{}\n",
                csv_field(&r.file),
                fraction,
                r.tech_rep.unwrap_or(1),
                csv_field(&channel),
                csv_field(&condition),
                csv_field(&bio),
                csv_field(&plex)
            );
        }
        }
    }
    out
}

/// What the plex layout planner is asked
#[derive(Clone, Debug, PartialEq)]
pub struct PlanInput {
    /// Each condition and its number of samples (biological replicates)
    pub conditions: Vec<(String, u32)>,
    /// The label type's channels
    pub channels: Vec<String>,
    /// The bridge's channel in every plex (none: no bridge)
    pub bridge: Option<usize>,
    /// Channels left empty (a carrier, or channels kept free)
    pub reserved: BTreeSet<usize>,
    /// Plexes are named `<prefix>1`, `<prefix>2`, ...
    pub prefix: String,
}

/// A layout of samples over plexes: as few plexes as the samples need, each
/// condition spread over them as evenly as can be, its channels changing
/// from plex to plex (no condition stays on the same channels), and the
/// bridge in the same channel of every plex
pub fn plan_layout(input: &PlanInput) -> Result<Vec<PlexAnnotation>, String> {
    let usable: Vec<usize> =
        (0..input.channels.len()).filter(|c| Some(*c) != input.bridge && !input.reserved.contains(c)).collect();
    if usable.is_empty() {
        return Err("no channel is left for samples".into());
    }
    let conditions: Vec<(String, u32)> = input
        .conditions
        .iter()
        .filter(|(n, r)| !n.trim().is_empty() && *r > 0)
        .map(|(n, r)| (n.trim().to_string(), *r))
        .collect();
    if conditions.is_empty() {
        return Err("add a condition with at least one sample".into());
    }
    let total: u32 = conditions.iter().map(|(_, r)| r).sum();
    let k = usable.len();
    let n_plexes = (total as usize).div_ceil(k);
    // replicate 1 of every condition, then replicate 2, ...: each to the
    // plex with the fewest of its condition, then the fewest samples
    let max_r = conditions.iter().map(|(_, r)| *r).max().unwrap_or(0);
    let mut members: Vec<Vec<(usize, u32)>> = vec![Vec::new(); n_plexes];
    for rep in 1..=max_r {
        for (ci, (_, r)) in conditions.iter().enumerate() {
            if rep > *r {
                continue;
            }
            let best = (0..n_plexes)
                .filter(|&p| members[p].len() < k)
                .min_by_key(|&p| (members[p].iter().filter(|m| m.0 == ci).count(), members[p].len(), p))
                .ok_or("the plexes are full")?;
            members[best].push((ci, rep));
        }
    }
    let nc = conditions.len();
    // replicates numbered plex by plex: Ctrl_1 to Ctrl_5 in the first plex
    let mut next = vec![0u32; nc];
    for m in members.iter_mut() {
        m.sort_by_key(|&(ci, rep)| (ci, rep));
        for x in m.iter_mut() {
            next[x.0] += 1;
            x.1 = next[x.0];
        }
    }
    let mut out = Vec::with_capacity(n_plexes);
    for (p, m) in members.iter_mut().enumerate() {
        // conditions take turns at the first channels, plex by plex
        m.sort_by_key(|&(ci, rep)| ((ci + nc - p % nc) % nc, rep));
        let plex = format!("{}{}", input.prefix, p + 1);
        let mut channels: Vec<ChannelAnnotation> = input
            .channels
            .iter()
            .map(|c| ChannelAnnotation { channel: c.clone(), sample: "NA".into(), role: ChannelRole::Empty, ..Default::default() })
            .collect();
        if let Some(b) = input.bridge.filter(|&b| b < channels.len()) {
            channels[b] = ChannelAnnotation {
                channel: input.channels[b].clone(),
                sample: format!("Bridge_{plex}"),
                role: ChannelRole::Bridge,
                ..Default::default()
            };
        }
        for (&slot, &(ci, rep)) in usable.iter().zip(m.iter()) {
            let name = &conditions[ci].0;
            channels[slot] = ChannelAnnotation {
                channel: input.channels[slot].clone(),
                sample: format!("{name}_{rep}"),
                condition: name.clone(),
                replicate: rep.to_string(),
                role: ChannelRole::Sample,
            };
        }
        out.push(PlexAnnotation { plex, channels, annotation: None, label: None });
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn names(v: &[&str]) -> Vec<String> {
        v.iter().map(|s| s.to_string()).collect()
    }

    #[test]
    fn tokens_split_on_the_delimiters() {
        let s = Splitter::default();
        assert_eq!(s.tokens("C:\\data\\20261212_timsTOF_Control_4584409.d"), ["20261212", "timsTOF", "Control", "4584409"]);
        // KO-A splits on -; without it, it stays one token
        assert_eq!(s.tokens("20261212_timsTOF_KO-A_4584410.d"), ["20261212", "timsTOF", "KO", "A", "4584410"]);
        let no_dash = Splitter { delimiters: "_ ".into(), ..Default::default() };
        assert_eq!(no_dash.tokens("20261212_timsTOF_KO-A_4584410.d"), ["20261212", "timsTOF", "KO-A", "4584410"]);
        // from the end: the run number is position 0, the condition 1
        let end = Splitter { from_end: true, ..Default::default() };
        assert_eq!(end.token("20261212_timsTOF_KO-A_4584410.d", 0).as_deref(), Some("4584410"));
        assert_eq!(end.token("x_Control_3.raw", 1).as_deref(), Some("Control"));
        let alnum = Splitter { split_alnum: true, ..Default::default() };
        assert_eq!(alnum.tokens("Ctrl3_F03.mzML"), ["Ctrl", "3", "F", "03"]);
        let folder = Splitter { with_folder: true, ..Default::default() };
        assert_eq!(folder.tokens("D:/plex2/F01.raw"), ["plex2", "F01"]);
        assert_eq!(s.pick("a_b_c.raw", &[0, 2], "-").as_deref(), Some("a-c"));
        assert_eq!(s.pick("a_b.raw", &[0, 5], "-"), None);
        assert_eq!(s.spans("a_bc-d.raw"), [(0, 1), (2, 4), (5, 6)]);
    }

    #[test]
    fn suggestions_name_dates_conditions_and_run_numbers() {
        let paths = names(&[
            "20261212_timsTOF_Control_4584409.d",
            "20261212_timsTOF_KO_4584410.d",
            "20261213_timsTOF_Control_4584415.d",
            "20261213_timsTOF_KO_4584416.d",
        ]);
        let s = suggest(&Splitter::default(), &paths).unwrap();
        let guesses: Vec<Guess> = s.iter().map(|x| x.guess).collect();
        assert_eq!(guesses, [Guess::Date, Guess::Same, Guess::Condition, Guess::RunId]);
        assert_eq!(s[2].values, ["Control", "KO"]);
        // different numbers of tokens: an error, unless counted from the end
        let mixed = names(&["a_KO-A_1.raw", "a_WT_2.raw"]);
        assert_eq!(suggest(&Splitter::default(), &mixed), Err((3, 4)));
        assert!(suggest(&Splitter { from_end: true, ..Default::default() }, &mixed).is_ok());
        let fr = names(&["s_F01.raw", "s_F02.raw", "t_F01.raw"]);
        assert_eq!(suggest(&Splitter::default(), &fr).unwrap()[1].guess, Guess::Fraction);
    }

    #[test]
    fn conditions_number_their_replicates() {
        let mut d = Design::default();
        d.set_condition(&names(&["a.raw", "b.raw"]), "Control");
        d.set_condition(&names(&["c.raw"]), "KO");
        d.set_condition(&names(&["e.raw", "f.raw"]), "Control");
        let reps: Vec<(String, Option<u32>)> = d.runs.iter().map(|r| (r.condition.clone(), r.bio_rep)).collect();
        assert_eq!(
            reps,
            [
                ("Control".into(), Some(1)),
                ("Control".into(), Some(2)),
                ("KO".into(), Some(1)),
                ("Control".into(), Some(3)),
                ("Control".into(), Some(4))
            ]
        );
        // a gap fills first
        d.clear(&names(&["b.raw"]));
        d.set_condition(&names(&["g.raw"]), "Control");
        assert_eq!(d.get("g.raw").bio_rep, Some(2));
        // renumbered in the order shown
        d.renumber(&names(&["g.raw", "f.raw", "a.raw", "e.raw"]), &["Control".to_string()].into());
        assert_eq!(
            [d.get("g.raw").bio_rep, d.get("f.raw").bio_rep, d.get("a.raw").bio_rep, d.get("e.raw").bio_rep],
            [Some(1), Some(2), Some(3), Some(4)]
        );
        // fractions that follow each other are one sample
        let mut f = Design::default();
        let runs = names(&["s1f1", "s1f2", "s1f3", "s2f1", "s2f2"]);
        for (r, n) in runs.iter().zip([1, 2, 3, 1, 2]) {
            f.row_mut(r).fraction = Some(n);
        }
        f.set_condition(&runs, "A");
        let reps: Vec<Option<u32>> = runs.iter().map(|r| f.get(r).bio_rep).collect();
        assert_eq!(reps, [Some(1), Some(1), Some(1), Some(2), Some(2)]);
        // injections of one sample
        let mut t = Design::default();
        t.set_condition(&names(&["i1", "i2"]), "B");
        t.injections(&names(&["i1", "i2"]));
        assert_eq!((t.get("i2").bio_rep, t.get("i2").tech_rep, t.get("i1").tech_rep), (Some(1), Some(2), Some(1)));
        // renaming into another condition numbers on
        t.set_condition(&names(&["k1"]), "C");
        t.rename_condition("C", "B");
        assert_eq!((t.get("k1").condition.as_str(), t.get("k1").bio_rep), ("B", Some(2)));
    }

    #[test]
    fn fractions_make_one_sample() {
        let mut d = Design::default();
        let a = names(&["A_F01", "A_F02", "A_F03"]);
        let b = names(&["B_F01", "B_F02", "B_F03"]);
        // a condition set first numbers each run as a sample of its own
        d.set_condition(&a, "Ctrl");
        assert_eq!(d.samples_of(&a, "Ctrl"), (3, 1));
        assert_eq!(d.fractions(&a, ""), Ok(("Ctrl".to_string(), 1)));
        let rows: Vec<(Option<u32>, Option<u32>)> = a.iter().map(|f| (d.get(f).bio_rep, d.get(f).fraction)).collect();
        assert_eq!(rows, [(Some(1), Some(1)), (Some(1), Some(2)), (Some(1), Some(3))]);
        assert_eq!(d.samples_of(&a, "Ctrl"), (1, 3));
        // the next sample of the condition: its next replicate
        assert_eq!(d.fractions(&b, "Ctrl"), Ok(("Ctrl".to_string(), 2)));
        assert_eq!(d.samples_of(&[a.clone(), b.clone()].concat(), "Ctrl"), (2, 3));
        // fractions given already are kept
        let mut e = Design::default();
        let c = names(&["C_F07", "C_F09"]);
        e.row_mut(&c[0]).fraction = Some(7);
        e.row_mut(&c[1]).fraction = Some(9);
        e.fractions(&c, "KO").unwrap();
        assert_eq!((e.get(&c[0]).fraction, e.get(&c[1]).fraction), (Some(7), Some(9)));
        // no condition: nothing done
        assert!(Design::default().fractions(&c, "").is_err());
        // sage.exe sums them as one sample
        let files: Vec<String> = a.iter().map(|f| format!("{f}.raw")).collect();
        let mut g = Design::default();
        g.fractions(&files, "Ctrl").unwrap();
        let rows: Vec<RunDesign> = serde_json::from_value(Value::Array(g.to_json(&files, false))).unwrap();
        let samples = sage_core::ms1quant::proteins::design(&files, &rows);
        assert_eq!(samples.samples.len(), 1);
        assert_eq!(samples.samples[0].runs, [0, 1, 2]);
    }

    #[test]
    fn the_design_round_trips_through_sage_exe_keys() {
        let mut d = Design::default();
        d.set_condition(&names(&["a.raw"]), "A");
        let r = d.row_mut("a.raw");
        r.tech_rep = Some(2);
        r.batch = "20261212".into();
        d.row_mut("lib.raw").run_type = RunType::Identify;
        let files = names(&["a.raw", "lib.raw", "other.raw"]);
        let v = d.to_json(&files, false);
        assert_eq!(v[0], json!({"file": "a.raw", "experiment": "A", "replicate": 1, "tech_rep": 2, "batch": "20261212"}));
        assert_eq!(v[1], json!({"file": "lib.raw", "type": "identify"}));
        assert_eq!(v.len(), 2);
        assert_eq!(Design::from_json(&v, false), d);
        // sage.exe reads them
        let back: Vec<RunDesign> = serde_json::from_value(Value::Array(v)).unwrap();
        assert_eq!(back[0].tech_rep, Some(2));
        // isobaric: the plex is the experiment; XNova 2.6's TMT designs read so
        let mut t = Design::default();
        t.row_mut("f1.raw").plex = "P1".into();
        let v = t.to_json(&names(&["f1.raw"]), true);
        assert_eq!(v[0], json!({"file": "f1.raw", "experiment": "P1", "plex": "P1"}));
        assert_eq!(Design::from_json(&v, true), t);
        let old = Design::from_json(&[json!({"file": "f1.raw", "experiment": "P1"})], true);
        assert_eq!(old.get("f1.raw").plex, "P1");
        assert!(old.get("f1.raw").condition.is_empty());
    }

    #[test]
    fn sheets_are_read_and_matched_to_runs() {
        let paths = names(&["C:/d/ctl_1.raw", "C:/d/ctl_2.raw", "C:/d/ko_1.raw", "C:/d/lib.raw"]);
        let text = "Raw file\tCondition\tReplicate\tType\nctl_1.raw\tControl\t1\t\nctl_2\tControl\t2\t\nko_1.raw\tKO\trep1\t\nlib.raw\t\t\tlibrary\nnope.raw\tX\t1\t\n";
        let sheet = parse_sheet(text, None).unwrap();
        assert_eq!(sheet.kind, SheetKind::Table);
        assert_eq!(sheet.targets, [Target::File, Target::Field(Field::Condition), Target::Field(Field::BioRep), Target::Field(Field::Type)]);
        let mut d = Design::default();
        let mut plexes = Vec::new();
        let report = apply_sheet(&mut d, &mut plexes, &sheet, &paths, false, &[]);
        assert_eq!(report.runs, 4);
        assert_eq!(report.unmatched, ["nope.raw"]);
        assert_eq!((d.get("ko_1.raw").condition.as_str(), d.get("ko_1.raw").bio_rep), ("KO", Some(1)));
        assert_eq!(d.get("lib.raw").run_type, RunType::Identify);
        // a FragPipe manifest has no header
        let m = parse_sheet("C:/d/ctl_1.raw\tControl\t1\tDDA\nC:/d/ko_1.raw\tKO\t1\tDDA\n", Some("x.fp-manifest")).unwrap();
        assert_eq!(m.kind, SheetKind::Manifest);
        let mut d2 = Design::default();
        apply_sheet(&mut d2, &mut plexes, &m, &paths, false, &[]);
        assert_eq!(d2.get("ko_1.raw").condition, "KO");
        // round trip through our own manifest
        let back = parse_sheet(&fragpipe_manifest(&d2, &paths, false), Some("a.fp-manifest")).unwrap();
        let mut d3 = Design::default();
        apply_sheet(&mut d3, &mut plexes, &back, &paths, false, &[]);
        assert_eq!(d3.get("ctl_1.raw").condition, "Control");
        // one column: values
        assert_eq!(parse_sheet("A\nB\n", None).unwrap().kind, SheetKind::Values);
    }

    #[test]
    fn msstats_tmt_annotations_set_plexes_and_channels() {
        let paths = names(&["p1_f1.raw", "p1_f2.raw"]);
        let channels = names(&["126", "127N", "127C"]);
        let text = "Run,Fraction,TechRepMixture,Channel,Condition,BioReplicate,Mixture\n\
                    p1_f1.raw,1,1,126,Norm,Norm,M1\np1_f1.raw,1,1,127N,Ctrl,Ctrl_1,M1\np1_f1.raw,1,1,127C,Empty,Empty,M1\n\
                    p1_f2.raw,2,1,126,Norm,Norm,M1\n";
        let sheet = parse_sheet(text, None).unwrap();
        assert_eq!(sheet.kind, SheetKind::MsstatsTmt);
        let mut d = Design::default();
        let mut plexes = Vec::new();
        let report = apply_sheet(&mut d, &mut plexes, &sheet, &paths, true, &channels);
        assert_eq!(report.runs, 2);
        assert_eq!((d.get("p1_f2.raw").plex.as_str(), d.get("p1_f2.raw").fraction), ("M1", Some(2)));
        let iso = crate::isobaric::IsoSettings { plexes: plexes.clone(), ..Default::default() };
        let a = iso.channels_of("M1", &channels);
        assert_eq!(a[0].role, ChannelRole::Bridge);
        assert_eq!((a[1].sample.as_str(), a[1].condition.as_str()), ("Ctrl_1", "Ctrl"));
        assert_eq!(a[2].role, ChannelRole::Empty);
        // and back out
        let out = msstats_tmt_annotation(&d, &paths, &channels, &iso, &[]);
        assert!(out.contains("p1_f1.raw,1,1,126,Norm,Norm,M1"), "{out}");
        assert!(out.contains("p1_f1.raw,1,1,127N,Ctrl,Ctrl_1,M1"), "{out}");
        assert!(out.contains("127C,Empty,Empty,M1"), "{out}");
        // hyperplexed: a channel per label; a lane of its own its samples,
        // the plex's shared ones `<condition>_<label>`
        let mut iso = iso;
        let labels = names(&["light", "heavy"]);
        let mut heavy = iso.lane_of("M1", Some("heavy"), &channels);
        heavy[1] = ChannelAnnotation { channel: "127N".into(), sample: "KO_1".into(), condition: "KO".into(), replicate: "1".into(), ..Default::default() };
        iso.set_lane("M1", Some("heavy"), heavy);
        let out = msstats_tmt_annotation(&d, &paths, &channels, &iso, &labels);
        assert!(out.contains("p1_f1.raw,1,1,127N_light,Ctrl_light,Ctrl_1_light,M1"), "{out}");
        assert!(out.contains("p1_f1.raw,1,1,127N_heavy,KO,KO_1,M1"), "{out}");
        assert!(out.contains("p1_f2.raw,2,1,126_heavy,Norm,Norm,M1"), "{out}");
        let table = design_tsv(&d, &paths, Some((&channels, &iso, &labels)));
        assert!(table.lines().any(|l| l.starts_with("p1_f1.raw\t") && l.contains("\t127N_heavy\tsample\tKO_1\tKO\t1")), "{table}");
    }

    #[test]
    fn the_planner_balances_conditions_over_plexes() {
        let channels: Vec<String> = (0..11).map(|i| format!("c{i}")).collect();
        let input = PlanInput {
            conditions: vec![("Ctrl".into(), 8), ("KO".into(), 8), ("Drug".into(), 4)],
            channels: channels.clone(),
            bridge: Some(10),
            reserved: BTreeSet::new(),
            prefix: "P".into(),
        };
        let plan = plan_layout(&input).unwrap();
        // 20 samples, 10 sample channels per plex: two plexes
        assert_eq!(plan.len(), 2);
        for p in &plan {
            assert_eq!(p.channels[10].role, ChannelRole::Bridge);
            let count = |c: &str| p.channels.iter().filter(|a| a.condition == c).count();
            assert_eq!((count("Ctrl"), count("KO"), count("Drug")), (4, 4, 2), "{p:?}");
        }
        // the first channel changes condition from plex to plex
        assert_ne!(plan[0].channels[0].condition, plan[1].channels[0].condition);
        // replicates plex by plex
        assert_eq!(plan[0].channels[0].sample, "Ctrl_1");
        assert!(plan[1].channels.iter().any(|a| a.sample == "Ctrl_5"));
        // every sample once
        let samples: BTreeSet<String> =
            plan.iter().flat_map(|p| p.channels.iter().map(|a| a.sample.clone())).filter(|s| !s.starts_with("Bridge")).collect();
        assert_eq!(samples.len(), 20);
        // leftovers are empty
        let small = PlanInput { conditions: vec![("A".into(), 3)], ..input.clone() };
        let plan = plan_layout(&small).unwrap();
        assert_eq!(plan[0].channels.iter().filter(|a| a.role == ChannelRole::Empty).count(), 7);
        assert!(plan_layout(&PlanInput { conditions: vec![], ..input }).is_err());
    }

    #[test]
    fn numbers_come_from_tokens() {
        assert_eq!(parse_number("12"), Some(12));
        assert_eq!(parse_number("rep2"), Some(2));
        assert_eq!(parse_number("F03"), Some(3));
        assert_eq!(parse_number("Control"), None);
        let mut r = RunRow::new("a.raw");
        assert!(!r.set(Field::BioRep, "Control"));
        assert!(r.set(Field::Type, "library"));
        assert_eq!(r.run_type, RunType::Identify);
        assert_eq!(r.get(Field::Type), "identify");
        let re = regex::Regex::new(r"^(?<date>\d{8})_[^_]+_(?<condition>[^_]+)_(?<rep>\d+)$").unwrap();
        assert_eq!(
            regex_values(&re, "C:/x/20261212_tims_KO-A_3.d").unwrap(),
            [(Field::Batch, "20261212".into()), (Field::Condition, "KO-A".into()), (Field::BioRep, "3".into())]
        );
        assert!(regex_values(&re, "other.raw").is_none());
    }
}
