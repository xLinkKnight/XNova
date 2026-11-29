//! Follows a running search through its log: the stage it is in, how many
//! files have been searched, the metrics Sage reports, warnings and errors,
//! and, when it fails, what probably went wrong and how to fix it.

use std::path::{Path, PathBuf};
use std::time::{Duration, Instant};

/// Phases of a search, in the order they happen
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Stage {
    Convert,
    Start,
    Database,
    Linear,
    Search,
    /// `linear_proteins`: the crosslink database of the linear search's proteins
    XlDatabase,
    /// `linear_proteins`: the crosslink search, after the linear one
    XlSearch,
    Rescore,
    Proteins,
    Quant,
    Results,
}

impl Stage {
    pub fn label(self) -> &'static str {
        match self {
            Stage::Convert => "Convert Thermo .raw files to mzML",
            Stage::Start => "Start sage.exe and check settings",
            Stage::Database => "Digest proteins and build the fragment index",
            Stage::Linear => "Linear peptide results (results.sage.tsv)",
            Stage::Search => "Search spectrum files",
            Stage::XlDatabase => "Crosslink database of the linear search's proteins",
            Stage::XlSearch => "Crosslink search of the spectrum files",
            Stage::Rescore => "Align retention times and rescore matches",
            Stage::Proteins => "Infer proteins",
            Stage::Quant => "Quantify",
            Stage::Results => "Estimate FDR and write results",
        }
    }

    /// Share of the progress bar (relative)
    fn weight(self) -> f32 {
        match self {
            Stage::Convert => 3.0,
            Stage::Start => 0.2,
            Stage::Database => 0.8,
            Stage::Linear => 1.0,
            Stage::Search => 6.0,
            Stage::XlDatabase => 0.3,
            Stage::XlSearch => 6.0,
            Stage::Rescore => 0.8,
            Stage::Proteins => 0.3,
            Stage::Quant => 1.0,
            Stage::Results => 0.5,
        }
    }
}

/// What the search is set up to do, to know its stages in advance
#[derive(Clone, Debug)]
pub struct Plan {
    pub files: usize,
    pub raw_files: usize,
    pub crosslink: bool,
    /// Crosslink searches: a linear peptide search runs first
    pub linear: bool,
    /// ...and the crosslink search only searches the proteins it found,
    /// reading the files again after the linear results
    pub linear_proteins: bool,
    /// ...or (also) leaves out the spectra it explained: the crosslink
    /// search, too, reads the files again after the linear results
    pub linear_spectra: bool,
    pub quant: bool,
    pub gpu_backend: bool,
    pub output_dir: PathBuf,
}

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum State {
    Running,
    Finished,
    Failed,
    Cancelled,
}

/// Explanation of a failed search
#[derive(Clone, Debug, PartialEq)]
pub struct Diagnosis {
    pub title: String,
    pub cause: String,
    pub fixes: Vec<String>,
    /// The log lines that show the error
    pub evidence: Vec<String>,
}

pub struct Tracker {
    pub plan: Plan,
    pub stages: Vec<Stage>,
    /// Index into `stages` of the stage in progress (or last reached)
    pub current: usize,
    /// Start of each stage, and how long finished ones took
    started: Vec<Option<Instant>>,
    pub took: Vec<Option<Duration>>,
    /// Log lines (by `Job::total` count) already read
    seen: usize,
    pub converted: usize,
    /// A conversion is in progress (its header was seen)
    converting: bool,
    /// Files searched, counted as each file's last spectrum is searched
    /// (`- x.raw: searched for crosslinks (2 of 3 files done)`), or at the end
    /// of each batch from a sage.exe that does not say
    pub files_done: usize,
    /// One past the last file of the batch being searched, and its first
    pub files_started: usize,
    batch_from: usize,
    /// The batch of files being searched: the share of its spectra searched,
    /// from sage.exe's `progress:` lines
    batch_share: Option<f32>,
    /// `linear_proteins`: the files the linear pass searched, kept when the
    /// crosslink pass counts them again
    pub linear_files_done: Option<usize>,
    /// A crosslink search with the linear search: the crosslink search's
    /// own results have begun (the linear search's come first)
    crosslink_results: bool,
    /// The part of the crosslink results under way: (part, of parts, what,
    /// share of it done)
    pub results_part: Option<(usize, usize, String, Option<f32>)>,
    /// Metrics in the order Sage reports them: (label, value)
    pub metrics: Vec<(String, String)>,
    search_ms: u64,
    io_ms: u64,
    spectra: u64,
    candidates: u64,
    pub warnings: Vec<String>,
    pub errors: Vec<String>,
    /// The highest polymer share of any file's MS1 signal: (percent, text)
    polymer_max: Option<(f64, String)>,
    /// Each diagnostic ion's highest share of any file's MS2 spectra
    diagnostic_max: Vec<(String, f64)>,
    pub start: Instant,
    pub end: Option<Duration>,
    pub state: State,
    pub diagnosis: Option<Diagnosis>,
    /// Output files listed in results.json
    pub outputs: Vec<(PathBuf, u64)>,
}

/// The message of a Sage log line `[time LEVEL module] message`, and its level
fn parse_log(line: &str) -> Option<(&str, &str)> {
    let rest = line.strip_prefix('[')?;
    let (head, msg) = rest.split_once("] ")?;
    let level = head.split_whitespace().nth(1)?;
    Some((level, msg))
}

/// `4 of 9: crosslinks.mzid for xiVIEW and PRIDE (108,693 matches)` (after
/// "crosslink results "): the part, the number of parts and what it does
fn results_part(rest: &str) -> Option<(usize, usize, String)> {
    let (i, rest) = rest.split_once(" of ")?;
    let (n, what) = rest.split_once(": ")?;
    // what it does, without its size or its progress counts
    let what = what.split(" (").next().unwrap_or(what);
    let what = what.split(": ").next().unwrap_or(what);
    Some((i.trim().parse().ok()?, n.trim().parse().ok()?, what.trim().to_string()))
}

/// The share done of a `progress:` line: `... (41%) ...` is 0.41
/// `- cas9_b.raw: searched for crosslinks (2 of 3 files done)`: whether the
/// search is the crosslink one, and its files done
fn file_searched(msg: &str) -> Option<(bool, usize)> {
    let rest = msg.strip_prefix("- ")?.strip_suffix(" files done)")?;
    let (head, counts) = rest.rsplit_once(" (")?;
    let crosslinks = if head.ends_with(": searched for crosslinks") {
        true
    } else if head.ends_with(": searched for linear peptides") {
        false
    } else {
        return None;
    };
    let (done, _) = counts.split_once(" of ")?;
    Some((crosslinks, done.trim().parse().ok()?))
}

fn percent_of(line: &str) -> Option<f32> {
    let (head, _) = line.split_once("%)")?;
    let (_, pct) = head.rsplit_once('(')?;
    pct.trim().parse::<f32>().ok().map(|p| (p / 100.0).clamp(0.0, 1.0))
}

fn number(text: &str) -> Option<u64> {
    text.trim().split_whitespace().next()?.parse().ok()
}

/// Friendly names for Sage's "discovered N <what> at X% FDR" lines
fn result_label(what: &str) -> String {
    let what = what.trim();
    let name = match what {
        "target peptide-spectrum matches" => "Peptide-spectrum matches (PSMs)",
        "target peptides" => "Peptides",
        "target proteins (supported by proteotypic peptides only)" => "Proteins (proteotypic peptides)",
        "target protein groups (supported by proteotypic peptides only)" => "Protein groups (proteotypic peptides)",
        "target MS1 peaks" => "Quantified precursors (LFQ)",
        "target crosslink-spectrum matches" => "Crosslink-spectrum matches (CSMs)",
        "unique target crosslinks" => "Unique crosslinks",
        "unique target two-peptide crosslinks" => "- two-peptide crosslinks",
        "unique target inter-protein crosslinks" => "- of them inter-protein",
        "unique target loop-links" => "- loop-links",
        "unique target multivalent species" => "- multivalent species",
        "target crosslink MS1 peaks" => "Quantified crosslinks (LFQ)",
        other => other,
    };
    name.to_string()
}

fn format_ms(ms: u64) -> String {
    if ms >= 60_000 {
        format!("{}m {:02}s", ms / 60_000, (ms % 60_000) / 1000)
    } else if ms >= 1000 {
        format!("{:.1} s", ms as f64 / 1000.0)
    } else {
        format!("{ms} ms")
    }
}

/// Rust's `{:?}` of a Duration ("5.5147ms", "1.234567s") rounded for people
fn tidy_duration(text: &str) -> String {
    let split = text.find(|c: char| !(c.is_ascii_digit() || c == '.')).unwrap_or(text.len());
    let (value, unit) = text.split_at(split);
    let Ok(value) = value.parse::<f64>() else { return text.to_string() };
    let ms = match unit {
        "s" => value * 1000.0,
        "ms" => value,
        "µs" | "us" => value / 1000.0,
        "ns" => value / 1e6,
        _ => return text.to_string(),
    };
    if ms < 1.0 {
        "< 1 ms".into()
    } else {
        format_ms(ms.round() as u64)
    }
}

pub fn format_duration(d: Duration) -> String {
    format_ms(d.as_millis() as u64)
}

impl Tracker {
    pub fn new(plan: Plan) -> Self {
        let mut stages = Vec::new();
        if plan.raw_files > 0 {
            stages.push(Stage::Convert);
        }
        stages.extend([Stage::Start, Stage::Database, Stage::Search]);
        if plan.crosslink && plan.linear {
            // both searches run on each batch of files; the linear results come first
            stages.push(Stage::Linear);
            // the linear search alone first; then the crosslink search, of its
            // proteins and/or of the spectra it did not explain
            if plan.linear_proteins {
                stages.push(Stage::XlDatabase);
            }
            if plan.linear_proteins || plan.linear_spectra {
                stages.push(Stage::XlSearch);
            }
        }
        if plan.crosslink {
            // crosslinks: FDR right after the search, then quantification
            stages.push(Stage::Results);
            if plan.quant {
                stages.push(Stage::Quant);
            }
        } else {
            stages.extend([Stage::Rescore, Stage::Proteins]);
            if plan.quant {
                stages.push(Stage::Quant);
            }
            stages.push(Stage::Results);
        }
        let n = stages.len();
        let mut t = Tracker {
            plan,
            stages,
            current: 0,
            started: vec![None; n],
            took: vec![None; n],
            seen: 0,
            converted: 0,
            converting: false,
            files_done: 0,
            files_started: 0,
            batch_from: 0,
            batch_share: None,
            linear_files_done: None,
            crosslink_results: false,
            results_part: None,
            metrics: Vec::new(),
            search_ms: 0,
            io_ms: 0,
            spectra: 0,
            candidates: 0,
            warnings: Vec::new(),
            errors: Vec::new(),
            polymer_max: None,
            diagnostic_max: Vec::new(),
            start: Instant::now(),
            end: None,
            state: State::Running,
            diagnosis: None,
            outputs: Vec::new(),
        };
        t.started[0] = Some(t.start);
        t
    }

    pub fn stage(&self) -> Stage {
        self.stages[self.current]
    }

    pub fn elapsed(&self) -> Duration {
        self.end.unwrap_or_else(|| self.start.elapsed())
    }

    /// Move forward to `stage` (never back); stages in between count as done
    fn reach(&mut self, stage: Stage) {
        let Some(i) = self.stages.iter().position(|&s| s == stage) else { return };
        if i <= self.current {
            return;
        }
        let now = Instant::now();
        for k in self.current..i {
            if self.took[k].is_none() {
                self.took[k] = Some(self.started[k].map_or(Duration::ZERO, |s| now - s));
            }
        }
        self.current = i;
        self.started[i] = Some(now);
    }

    /// The quality-control summary lines: digestion, MS1 polymers, diagnostic
    /// ions. True when `msg` was one.
    fn quality_control(&mut self, msg: &str) -> bool {
        let percent = |text: &str| text.trim().trim_end_matches('%').parse::<f64>().ok();
        if let Some(rest) = msg.strip_prefix("peak memory use: ") {
            self.set_metric("Peak memory", rest.trim().to_string());
            return true;
        }
        if let Some(rest) = msg.strip_prefix("- digestion of ") {
            // "- digestion of 812 peptides at 1% FDR: 12.3% with missed cleavages, 1.0% semi-enzymatic (N 0.5%, C 0.5%), 0.0% non-enzymatic"
            if let Some((_, tail)) = rest.split_once(": ") {
                let parts: Vec<&str> = tail.split(", ").collect();
                if let Some(v) = parts.first().and_then(|p| p.split_once('%')).and_then(|(v, _)| percent(v)) {
                    self.set_metric("Missed cleavages", format!("{v:.1}% of peptides"));
                }
                if let Some(v) = parts.get(1).and_then(|p| p.split_once('%')).and_then(|(v, _)| percent(v)) {
                    self.set_metric("Semi-enzymatic peptides", format!("{v:.1}%"));
                }
            }
            return true;
        }
        if let Some(rest) = msg.strip_prefix("- MS1 polymer signal in ") {
            // "- MS1 polymer signal in run1.raw: PEG 0.40%, PPG 0.00%, polysiloxane 1.20% of the MS1 ion current (1234 spectra)"
            if let Some((file, tail)) = rest.split_once(": ") {
                let tail = tail.split(" of the MS1").next().unwrap_or(tail);
                for part in tail.split(", ") {
                    if let Some((name, value)) = part.rsplit_once(' ') {
                        if let Some(v) = percent(value) {
                            if self.polymer_max.as_ref().is_none_or(|(max, _)| v > *max) {
                                self.polymer_max = Some((v, format!("{name} {v:.2}% of MS1 signal ({file})")));
                            }
                        }
                    }
                }
                if let Some((_, text)) = self.polymer_max.clone() {
                    self.set_metric("Most polymer in MS1", text);
                }
            }
            return true;
        }
        if let Some(rest) = msg.strip_prefix("- diagnostic ions in ") {
            // "- diagnostic ions in run1.raw (share of 900 MS2 spectra): HexNAc 1.2%, Hex 0.0%"
            if let Some((_, tail)) = rest.split_once("): ") {
                for part in tail.split(", ") {
                    if let Some((name, value)) = part.rsplit_once(' ') {
                        if let Some(v) = percent(value) {
                            match self.diagnostic_max.iter_mut().find(|(n, _)| n == name) {
                                Some(slot) => slot.1 = slot.1.max(v),
                                None => self.diagnostic_max.push((name.to_string(), v)),
                            }
                        }
                    }
                }
                let found: Vec<String> = self
                    .diagnostic_max
                    .iter()
                    .filter(|(_, v)| *v > 0.0)
                    .map(|(n, v)| format!("{n} {v:.1}%"))
                    .collect();
                let text = if found.is_empty() { "none found".to_string() } else { found.join(", ") };
                self.set_metric("Diagnostic ions (MS2 share)", text);
            }
            return true;
        }
        false
    }

    fn set_metric(&mut self, label: &str, value: String) {
        match self.metrics.iter_mut().find(|(l, _)| l == label) {
            Some(slot) => slot.1 = value,
            None => self.metrics.push((label.to_string(), value)),
        }
    }

    /// Read the lines added to the job's log since the last call.
    /// `total` is the number of lines ever written (`Job::total`).
    pub fn update(&mut self, log: &[String], total: usize) {
        let new = total.saturating_sub(self.seen).min(log.len());
        for line in &log[log.len() - new..] {
            self.line(line);
        }
        self.seen = total;
    }

    fn line(&mut self, line: &str) {
        // Lines from the GUI's runner
        if let Some(rest) = line.strip_prefix("--- Convert ") {
            self.reach(Stage::Convert);
            // a new header means the previous conversion finished
            if self.converting {
                self.converted += 1;
            }
            self.converting = !rest.contains("already exists, skipped");
            if !self.converting {
                self.converted += 1;
            }
            return;
        }
        if line.starts_with("--- Sage search ---") {
            if self.stage() == Stage::Convert {
                self.converted = self.plan.raw_files;
                self.converting = false;
            }
            self.reach(Stage::Start);
            return;
        }
        if line.starts_with("RAM limit: ") {
            self.set_metric("RAM limit", line["RAM limit: ".len()..].to_string());
            return;
        }
        if line.starts_with("=== ") || line.starts_with(crate::runner::NOTE) {
            return;
        }

        let Some((level, msg)) = parse_log(line) else {
            // Not a log line: errors sage prints on exit ("Error: ...",
            // "Caused by:", panics, allocation failures)
            let t = line.trim();
            if t.starts_with("Error:") || t.contains("panicked at") || t.starts_with("memory allocation of") {
                self.errors.push(t.to_string());
            } else if !self.errors.is_empty() && !t.is_empty() && !t.starts_with(['{', '}', '[', ']', '"']) {
                // continuation of an error message ("Caused by:", its lines)
                if self.errors.len() < 30 {
                    self.errors.push(t.to_string());
                }
            }
            return;
        };
        // sage.exe's word on a long step (every 15 s): not a stage of its own.
        // A part of the crosslink results gives its share done.
        if let Some(rest) = msg.strip_prefix("progress: crosslink results ") {
            if let (Some((i, n, what)), Some(share)) = (results_part(rest), percent_of(rest)) {
                self.results_part = Some((i, n, what, Some(share)));
            }
            return;
        }
        // the crosslink search of a batch: most of its time; the linear one's
        // when it is the batch's only search
        if msg.starts_with("progress: crosslink search, files ")
            || (msg.starts_with("progress: linear search, files ") && !self.both_per_batch())
        {
            self.batch_share = percent_of(msg);
            return;
        }
        if msg.starts_with("progress:") {
            return;
        }
        match level {
            "WARN" => self.warnings.push(msg.to_string()),
            "ERROR" => self.errors.push(msg.to_string()),
            _ => {}
        }
        if self.quality_control(msg) {
            return;
        }

        // the crosslink results, part by part:
        // "crosslink results 4 of 9: crosslinks.mzid for xiVIEW and PRIDE (108,693 matches)"
        if let Some((i, n, what)) = msg.strip_prefix("crosslink results ").and_then(results_part) {
            self.crosslink_results = true;
            self.reach(Stage::Results);
            self.results_part = Some((i, n, what, None));
            return;
        }
        // the crosslink search after the linear one: of its proteins, and/or
        // of the spectra it did not explain
        if self.plan.linear_proteins || self.plan.linear_spectra {
            if let Some(rest) = msg.strip_prefix("spectra for crosslinks: the ") {
                if let Some((n, _)) = rest.split_once(' ') {
                    self.set_metric("Spectra left out (linear match)", n.to_string());
                }
                return;
            }
            if msg.starts_with("=== crosslink database") {
                self.reach(Stage::XlDatabase);
                return;
            }
            if let Some(rest) = msg.strip_prefix("crosslink database: ") {
                if let Some((kept, tail)) = rest.split_once(" of the ") {
                    if let Some((total, _)) = tail.split_once(" proteins") {
                        self.set_metric("Proteins for crosslinks", format!("{kept} of {total}"));
                    }
                } else if let Some((peptides, _)) = rest.split_once(" peptides") {
                    self.set_metric("Crosslink database peptides", peptides.to_string());
                }
                return;
            }
            if msg.starts_with("=== searching the spectrum files: crosslink search") {
                self.reach(Stage::XlSearch);
                self.linear_files_done = Some(self.files_done);
                self.files_started = 0;
                self.batch_from = 0;
                self.files_done = 0;
                self.batch_share = None;
                return;
            }
        }
        // a file searched to its last spectrum: the counter of the search
        // shown (with both searches on each batch, the crosslink search's)
        if let Some((crosslinks, done)) = file_searched(msg) {
            if crosslinks || !self.both_per_batch() {
                self.files_done = self.files_done.max(done);
            }
            return;
        }
        if msg.starts_with("linear peptide search (results.sage.tsv)") {
            // "... and crosslink search, reading each spectrum file once": the
            // plan has the stages already
            return;
        }
        if self.plan.crosslink && self.plan.linear && !self.crosslink_results {
            // Both searches run on each batch of files (the search stage); then
            // the linear search's results, its rescoring, proteins and
            // quantification included, until the crosslink search's begin
            let crosslinks = msg.starts_with("precursor mass window")
                || (msg.starts_with("discovered ") && msg.contains("crosslink"));
            let linear = msg.starts_with("aligning file")
                || msg.starts_with("aligned retention times")
                || msg.contains("model")
                || msg.contains("discriminant")
                || msg.starts_with("Protein grouping")
                || msg.starts_with("Grouped and inferred")
                || msg.starts_with("tracing MS1")
                || msg.starts_with("integrating MS1")
                || msg.starts_with("discovered ");
            if crosslinks {
                self.crosslink_results = true;
            } else if linear {
                self.reach(Stage::Linear);
                if let Some(rest) = msg.strip_prefix("discovered ") {
                    if let Some((count, what)) = rest.split_once(' ') {
                        if let Some((what, fdr)) = what.rsplit_once(" at ") {
                            self.set_metric(&format!("{} at {}", result_label(what), fdr), count.to_string());
                        }
                    }
                }
                return;
            }
        }

        if let Some(rest) = msg.strip_prefix("using ").filter(|r| r.contains("CPU thread")) {
            self.reach(Stage::Database);
            if let Some(n) = number(rest) {
                self.set_metric("CPU threads", n.to_string());
            }
        } else if let Some(rest) = msg.strip_prefix("generated ") {
            // "generated 5500 fragments, 168 peptides in 2.4083ms"
            self.reach(Stage::Database);
            let mut parts = rest.split(", ");
            if let (Some(frag), Some(pep)) = (parts.next(), parts.next()) {
                if let Some(n) = number(pep) {
                    self.set_metric("Peptides in database", n.to_string());
                }
                if let Some(n) = number(frag) {
                    self.set_metric("Fragments indexed", n.to_string());
                }
                if let Some((_, t)) = pep.split_once(" in ") {
                    self.set_metric("Database build time", tidy_duration(t.trim()));
                }
            }
        } else if let Some(rest) = msg.strip_prefix("processing files ") {
            // "processing files 0 .. 4 " (a batch searched in parallel)
            self.reach(Stage::Search);
            self.batch_share = None;
            if let Some((start, end)) = rest.split_once("..") {
                if let Some(n) = number(end) {
                    self.files_started = n as usize;
                }
                self.batch_from = number(start).map_or(self.files_done, |n| n as usize);
            }
        } else if let Some(rest) = msg.strip_prefix("- file IO:") {
            self.io_ms += number(rest).unwrap_or(0);
        } else if let Some(rest) = msg.strip_prefix("- search:") {
            // "- search:  1234 ms (1000 spectra/s)": the linear search of a
            // batch, its files done unless the crosslink search follows
            self.search_ms += number(rest).unwrap_or(0);
            if !self.both_per_batch() {
                self.files_done = self.files_done.max(self.files_started);
            }
        } else if let Some(rest) = msg.strip_prefix("- crosslink search:") {
            // "- crosslink search:  12 ms (1 spectra, 0 candidate matches)"
            self.search_ms += number(rest).unwrap_or(0);
            if let Some((_, inner)) = rest.split_once('(') {
                let mut parts = inner.split(", ");
                self.spectra += parts.next().and_then(number).unwrap_or(0);
                self.candidates += parts.next().and_then(number).unwrap_or(0);
            }
            self.files_done = self.files_done.max(self.files_started);
        } else if let Some(rest) = msg.strip_prefix("crosslink chain scoring backend: ") {
            self.set_metric("Crosslink backend", rest.to_string());
        } else if msg.starts_with("aligning file") || msg.starts_with("aligned retention times")
            || msg.contains("model") || msg.contains("discriminant")
        {
            self.reach(Stage::Rescore);
        } else if msg.starts_with("Protein grouping") || msg.starts_with("Grouped and inferred") {
            self.reach(Stage::Proteins);
        } else if msg.starts_with("tracing MS1") || msg.starts_with("integrating MS1") || msg.starts_with("isobaric reporter") {
            self.reach(Stage::Quant);
            if let Some(rest) = msg.strip_prefix("isobaric reporter ions found for ") {
                self.set_metric("TMT-quantified CSMs", rest.replace(" crosslink-spectrum matches", ""));
            }
        } else if let Some(rest) = msg.strip_prefix("discovered ") {
            // "discovered 1234 target peptides at 1% FDR"
            let quant = rest.contains("MS1 peaks");
            self.reach(if quant { Stage::Quant } else { Stage::Results });
            if let Some((count, what)) = rest.split_once(' ') {
                if let Some((what, fdr)) = what.rsplit_once(" at ") {
                    self.set_metric(&format!("{} at {}", result_label(what), fdr), count.to_string());
                }
            }
        } else if let Some(rest) = msg.strip_prefix("finished in ") {
            self.set_metric("Sage run time", rest.to_string());
        }
    }

    /// The linear and the crosslink search both run on each batch of files
    /// (the search stage covers both; a file is done after the crosslink search)
    fn both_per_batch(&self) -> bool {
        self.plan.crosslink && self.plan.linear && !self.plan.linear_proteins && !self.plan.linear_spectra
    }

    /// 0..1, from the stage and, while searching, the files done
    pub fn fraction(&self) -> f32 {
        if self.state == State::Finished {
            return 1.0;
        }
        let total: f32 = self.stages.iter().map(|s| s.weight()).sum();
        let done: f32 = self.stages[..self.current].iter().map(|s| s.weight()).sum();
        let within = match self.stage() {
            Stage::Search | Stage::XlSearch if self.plan.files > 0 => {
                // the batch in progress: its share searched (else half of what
                // is left of it), and never less than the files done
                let from = self.batch_from.min(self.files_started);
                let batch = match self.batch_share {
                    Some(share) => from as f32 + share * (self.files_started - from) as f32,
                    None => {
                        let done = self.files_done.clamp(from, self.files_started);
                        done as f32 + 0.5 * (self.files_started - done) as f32
                    }
                };
                batch.max(self.files_done as f32) / self.plan.files as f32
            }
            Stage::Convert if self.plan.raw_files > 0 => self.converted as f32 / self.plan.raw_files as f32,
            Stage::Results => match &self.results_part {
                Some((i, n, _, share)) => (i.saturating_sub(1) as f32 + share.unwrap_or(0.0)) / (*n).max(1) as f32,
                None => 0.1,
            },
            _ => 0.3,
        };
        ((done + self.stage().weight() * within.clamp(0.0, 1.0)) / total).clamp(0.0, 0.99)
    }

    /// One line on what is happening now
    pub fn activity(&self) -> String {
        match self.stage() {
            Stage::Convert => format!(
                "Converting Thermo .raw file {} of {}",
                (self.converted + 1).min(self.plan.raw_files),
                self.plan.raw_files
            ),
            Stage::Search if self.files_started == self.files_done + 1 => {
                format!("Searching file {} of {}", self.files_started, self.plan.files)
            }
            Stage::Search if self.files_started > self.files_done => format!(
                "Searching files {}–{} of {}",
                self.files_done + 1,
                self.files_started,
                self.plan.files
            ),
            Stage::Search => format!("Searched {} of {} files", self.files_done, self.plan.files),
            Stage::Linear => "Linear peptide search: FDR and results".into(),
            Stage::XlSearch if self.files_started == self.files_done + 1 => {
                format!("Crosslink search: file {} of {}", self.files_started, self.plan.files)
            }
            Stage::XlSearch if self.files_started > self.files_done => format!(
                "Crosslink search: files {}\u{2013}{} of {}",
                self.files_done + 1,
                self.files_started,
                self.plan.files
            ),
            Stage::Results => match &self.results_part {
                Some((i, n, what, share)) => {
                    let share = share.map(|s| format!(", {:.0}%", s * 100.0)).unwrap_or_default();
                    format!("Results, part {i} of {n}: {what}{share}")
                }
                None => Stage::Results.label().to_string(),
            },
            s => s.label().to_string(),
        }
    }

    /// The job ended: record how, finish the metrics, explain a failure
    pub fn finish(&mut self, state: State, failure: Option<&str>, log: &[String]) {
        if self.state != State::Running {
            return;
        }
        self.state = state;
        let end = self.start.elapsed();
        self.end = Some(end);
        let now = Instant::now();
        if state == State::Finished {
            let last = self.stages.len() - 1;
            self.reach(self.stages[last]);
            self.took[last] = Some(self.started[last].map_or(Duration::ZERO, |s| now - s));
        }
        self.set_metric("Spectrum files", self.plan.files.to_string());
        if self.spectra > 0 {
            self.set_metric("Spectra searched", self.spectra.to_string());
        }
        if self.candidates > 0 {
            self.set_metric("Candidate crosslink matches", self.candidates.to_string());
        }
        if self.search_ms > 0 {
            self.set_metric("Search time", format_ms(self.search_ms));
        }
        if self.io_ms > 0 {
            self.set_metric("File reading time", format_ms(self.io_ms));
        }
        self.set_metric("Total time", format_duration(end));
        if state == State::Finished {
            self.outputs = read_outputs(&self.plan.output_dir);
        }
        if state == State::Failed {
            self.diagnosis = Some(diagnose(failure.unwrap_or(""), &self.errors, log, &self.plan, self.stage()));
        }
    }

    /// Result files a finished crosslink search was expected to write but did
    /// not, with the reason (e.g. no ProXL file when nothing was found)
    pub fn missing_exports(&self) -> Vec<String> {
        if !self.plan.crosslink || self.state != State::Finished {
            return Vec::new();
        }
        let written = |name: &str| self.outputs.iter().any(|(p, _)| p.file_name().is_some_and(|n| n == name));
        let mut notes = Vec::new();
        if !written("crosslinks_proXL.xml") {
            let why = if self.warnings.iter().any(|w| w.contains("crosslinks_proXL.xml was not written")) {
                "no target crosslinks were found, and ProXL rejects a file without any"
            } else {
                "this sage.exe may be older than the ProXL export; rebuild it"
            };
            notes.push(format!("crosslinks_proXL.xml was not written: {why}."));
        }
        if !written("crosslinks_xiView.csv") {
            notes.push("crosslinks_xiView.csv was not written: this sage.exe may be older than the xiVIEW export; rebuild it.".into());
        }
        if !written("crosslinks.mzid") {
            let why = if self.warnings.iter().any(|w| w.contains("crosslinks.mzid was not written")) {
                "no crosslinks were found, and mzIdentML requires at least one identification"
            } else {
                "this sage.exe may be older than the mzIdentML export; rebuild it"
            };
            notes.push(format!("crosslinks.mzid was not written: {why}."));
        }
        notes
    }

    /// Main identification count, if Sage reported it
    pub fn identifications(&self) -> Option<u64> {
        let key = if self.plan.crosslink { "Crosslink-spectrum matches (CSMs)" } else { "Peptide-spectrum matches (PSMs)" };
        self.metrics.iter().find(|(l, _)| l.starts_with(key)).and_then(|(_, v)| v.parse().ok())
    }
}

/// Output files listed in `results.json`, with their sizes
fn read_outputs(dir: &Path) -> Vec<(PathBuf, u64)> {
    let Ok(text) = std::fs::read_to_string(dir.join("results.json")) else {
        return Vec::new();
    };
    let Ok(json) = serde_json::from_str::<serde_json::Value>(&text) else {
        return Vec::new();
    };
    let mut out: Vec<(PathBuf, u64)> = json
        .get("output_paths")
        .and_then(|v| v.as_array())
        .into_iter()
        .flatten()
        .filter_map(|v| v.as_str())
        .map(|p| {
            let path = output_path(p);
            let size = std::fs::metadata(&path).map(|m| m.len()).unwrap_or(0);
            (path, size)
        })
        .collect();
    out.dedup_by(|a, b| a.0 == b.0);
    out
}

/// A path of `results.json`: sage.exe writes `file:///` URLs, which spell a
/// space `%20` (a results folder such as `HEK293 BS3 and DSSO Data` was
/// listed with every size 0 B when only the `file:///` was taken off), and a
/// network share `file://server/share/...`
fn output_path(p: &str) -> PathBuf {
    if p.starts_with("file:") {
        if let Some(path) = url::Url::parse(p).ok().and_then(|u| u.to_file_path().ok()) {
            return path;
        }
    }
    PathBuf::from(p.strip_prefix("file:///").unwrap_or(p))
}

/// Explain a failure from the runner's message, Sage's error lines and the log
fn diagnose(failure: &str, errors: &[String], log: &[String], plan: &Plan, stage: Stage) -> Diagnosis {
    let tail: Vec<&String> = log.iter().rev().take(40).collect();
    let text = std::iter::once(failure.to_string())
        .chain(errors.iter().cloned())
        .chain(tail.iter().rev().map(|s| s.to_string()))
        .collect::<Vec<_>>()
        .join("\n");
    let lower = text.to_ascii_lowercase();
    let has = |needles: &[&str]| needles.iter().any(|n| lower.contains(&n.to_ascii_lowercase()));
    let mut evidence: Vec<String> = errors.iter().take(12).cloned().collect();
    if evidence.is_empty() && !failure.is_empty() {
        evidence.push(failure.to_string());
    }
    let d = |title: &str, cause: &str, fixes: &[&str]| Diagnosis {
        title: title.into(),
        cause: cause.into(),
        fixes: fixes.iter().map(|f| f.to_string()).collect(),
        evidence: Vec::new(),
    };

    let mut found = if has(&["ran out of memory: it needed more than", "(max_memory_gb / --max-memory)"]) {
        d("Out of memory (RAM limit reached)",
          "sage.exe needed more memory than the Max RAM limit set under Files > Resources, so Windows stopped it.",
          &["Raise Max RAM under Files > Resources, or set it to 0 to allow all available memory.",
            "Search fewer files at once: fewer CPU threads also means fewer files are loaded together.",
            "Reduce the search space: fewer variable modifications, fewer missed cleavages, or a smaller FASTA."])
    } else if has(&["memory allocation of", "out of memory"]) {
        d("Out of memory",
          "The computer ran out of memory during the search.",
          &["Close other programs and run again.",
            "Use fewer CPU threads under Files > Resources: fewer files are then searched at the same time.",
            "Reduce the search space: fewer variable modifications, fewer missed cleavages, a narrower precursor tolerance or a smaller FASTA.",
            "For crosslink searches, an MS-cleavable reagent (DSSO, DSBU) needs far less memory than a non-cleavable one."])
    } else if has(&["could not start"]) {
        d("A program could not be started",
          "The GUI could not run one of the programs it needs.",
          &["Check the paths under Files > Programs (sage.exe and the RAW converter).",
            "If antivirus software quarantined sage.exe, restore it or allow it."])
    } else if stage == Stage::Convert || failure.starts_with("Convert ") {
        d("Converting a Thermo .raw file failed",
          "The RAW converter (msconvert or ThermoRawFileParser) stopped with an error, so the search did not start.",
          &["Check that the .raw file opens in Thermo FreeStyle or Xcalibur, and is not still being copied or acquired.",
            "Use a current ProteoWizard (msconvert) installation; the Thermo vendor reader needs the 64-bit version.",
            "Try the other converter: ThermoRawFileParser instead of msconvert, or the reverse (Files > Programs).",
            "Delete any half-written .mzML in <output>\\converted_mzML and run again."])
    } else if has(&["unexpected argument", "unrecognized"]) {
        d("sage.exe does not understand the GUI's options",
          "This sage.exe is older than the GUI and does not know an option it passes (such as --threads).",
          &["Rebuild sage.exe from this repository (cargo build --release -p sage-cli) or select the matching sage.exe under Files > Programs."])
    } else if has(&["crosslink backend `gpu`", "requires building sage with", "no gpu adapter", "could not open gpu device", "only a software adapter"]) {
        d("The GPU crosslink backend is not available",
          "The crosslink search was set to the gpu backend, but sage.exe could not use a GPU.",
          &["Choose cpu or auto as the backend on the Crosslinking tab (auto falls back to the CPU).",
            "Check Files > Resources > GPU support: it needs a sage.exe with GPU support (the default build) and a DirectX 12 capable graphics driver.",
            "Update the graphics driver."])
    } else if has(&["0xc0000005", "access_violation", "3221225477"]) {
        if plan.gpu_backend {
            d("sage.exe crashed (graphics driver)",
              "sage.exe stopped abruptly while the GPU crosslink backend was selected; this usually comes from the graphics driver.",
              &["Choose the cpu backend on the Crosslinking tab and run again.",
                "Update the graphics driver.",
                "If it happens with the cpu backend too, report it with the log (Copy log)."])
        } else {
            d("sage.exe crashed",
              "sage.exe stopped abruptly (an access violation).",
              &["Run again: if it happens once, it may have been a transient problem.",
                "Check that the spectrum files are complete and not damaged.",
                "If it keeps happening, report it to the Sage developers with the log (Copy log)."])
        }
    } else if has(&["failed to read parameters", "missing field", "unknown field", "invalid type", "invalid value"]) {
        d("Sage rejected the search settings",
          "sage_search.json contains a setting this sage.exe does not accept.",
          &["Read the error below: it names the setting.",
            "Use 'Show JSON' to look at the configuration, and 'Reset to defaults' if a loaded file contains old settings.",
            "Make sure sage.exe was built from the same version as the GUI (Files > Programs)."])
    } else if has(&["os error 112", "not enough space", "no space left", "disk full"]) {
        d("The disk is full",
          "There was not enough free disk space to write the results.",
          &["Free up space on the output drive, or choose an output folder on another drive (Files > Results)."])
    } else if has(&["os error 32", "being used by another process"]) {
        d("A file is in use by another program",
          "Sage could not write a result file because another program has it open.",
          &["Close result files that are open in Excel or another program, then run again.",
            "Or choose a new output folder (Files > Results)."])
    } else if has(&["os error 5", "access is denied", "permission denied"]) {
        d("Access denied",
          "Sage was not allowed to read an input file or write to the output folder.",
          &["Choose an output folder you can write to, such as one in Documents (Files > Results).",
            "Close result files that are open in Excel.",
            "Check that the FASTA and spectrum files are readable (not on a disconnected network drive)."])
    } else if has(&["os error 2", "os error 3", "no such file", "cannot find the file", "cannot find the path", "system cannot find"]) {
        d("A file or folder was not found",
          "Sage could not find a file it needs.",
          &["Check that the FASTA file and every spectrum file still exist at the paths on the Files tab.",
            "Network drives must be connected; paths with special characters can fail on some systems.",
            "Bruker data must be added as the .d folder, not a file inside it."])
    } else if has(&["fasta"]) && has(&["error", "failed", "invalid"]) {
        d("The FASTA database could not be read",
          "Sage could not read the protein database.",
          &["Check that the FASTA file is plain text with '>' header lines (not compressed or a Word document).",
            "Download the database again if it may be incomplete."])
    } else if has(&["mzml", "xml", "mgf", "tdf"]) && has(&["error", "failed", "invalid", "unexpected"]) {
        d("A spectrum file could not be read",
          "Sage could not read one of the spectrum files.",
          &["Check that the file is complete (not still being copied or converted).",
            "Convert it again with peak picking (centroiding) turned on.",
            "Remove the file from the list to see whether the others search fine."])
    } else if has(&["panicked at"]) {
        d("Sage hit an internal error",
          "sage.exe stopped because of an unexpected condition inside Sage.",
          &["Run again with the same settings to see whether it is reproducible.",
            "Try a different combination of settings near the one that failed.",
            "Report it to the Sage developers with the log (Copy log) and the settings (Show JSON)."])
    } else {
        d("The search stopped with an error",
          "sage.exe exited with an error that the GUI does not recognise.",
          &["Read the error lines below and the end of the log.",
            "Check the settings for unusual values (Show JSON), and that all input files are readable.",
            "If the problem persists, report it with the log (Copy log)."])
    };
    if evidence.is_empty() {
        evidence = tail.iter().rev().filter(|l| !l.trim().is_empty()).rev().take(8).map(|s| s.to_string()).collect();
    }
    found.evidence = evidence;
    found
}

#[cfg(test)]
mod test {
    use super::*;

    fn plan(crosslink: bool, quant: bool) -> Plan {
        Plan {
            files: 4,
            raw_files: 0,
            crosslink,
            linear: false,
            linear_proteins: false,
            linear_spectra: false,
            quant,
            gpu_backend: false,
            output_dir: PathBuf::new(),
        }
    }

    fn feed(t: &mut Tracker, lines: &[&str]) -> Vec<String> {
        let log: Vec<String> = lines.iter().map(|s| s.to_string()).collect();
        t.update(&log, log.len());
        log
    }

    /// Lines as sage.exe prints them (from a real run)
    const LINEAR: &[&str] = &[
        "--- Sage search ---",
        "[2026-11-02T17:38:49Z INFO  sage] using 16 CPU thread(s)",
        "[2026-11-02T17:38:49Z INFO  sage_cli::runner] generated 5500 fragments, 168 peptides in 2.4083ms",
        "[2026-11-02T17:38:49Z INFO  sage_cli::runner] processing files 0 .. 2 ",
        "[2026-11-02T17:38:49Z INFO  sage_cli::runner] - file IO:        3 ms",
        "[2026-11-02T17:38:49Z INFO  sage_cli::runner] - search:        10 ms (1000 spectra/s)",
        "[2026-11-02T17:38:49Z INFO  sage_cli::runner] processing files 2 .. 4 ",
    ];

    #[test]
    fn follows_a_linear_search() {
        let mut t = Tracker::new(plan(false, true));
        feed(&mut t, LINEAR);
        assert_eq!(t.stage(), Stage::Search);
        assert_eq!((t.files_done, t.files_started), (2, 4));
        assert_eq!(t.activity(), "Searching files 3–4 of 4");
        let mid = t.fraction();
        assert!(mid > 0.1 && mid < 0.9, "{mid}");

        let mut all: Vec<&str> = LINEAR.to_vec();
        all.extend([
            "[2026-11-02T17:38:49Z INFO  sage_cli::runner] - search:        12 ms (1000 spectra/s)",
            "[2026-11-02T17:38:49Z INFO  sage_core::ml::retention_alignment] aligning file #0: y = 1.0000x + 0.0000",
            "[2026-11-02T17:38:49Z WARN  sage_cli::runner] linear model fitting failed, falling back to heuristic discriminant score",
            "[2026-11-02T17:38:49Z INFO  sage_core::protein_grouping] Protein grouping: 0 unique peptides (threshold=0.01) in 0ms",
            "[2026-11-02T17:38:49Z INFO  sage_core::lfq] tracing MS1 features",
            "[2026-11-02T17:38:49Z INFO  sage_cli::runner] discovered 7 target MS1 peaks at 5% FDR",
            "[2026-11-02T17:38:49Z INFO  sage_cli::runner] discovered 1234 target peptide-spectrum matches at 1% FDR",
            "[2026-11-02T17:38:49Z INFO  sage_cli::runner] discovered 456 target peptides at 1% FDR",
            "[2026-11-02T17:38:49Z INFO  sage_cli::runner] finished in 3s",
            "=== Search finished ===",
        ]);
        let mut t = Tracker::new(plan(false, true));
        let log = feed(&mut t, &all);
        assert_eq!(t.stage(), Stage::Results);
        t.finish(State::Finished, None, &log);
        assert_eq!(t.fraction(), 1.0);
        assert!(t.took.iter().all(Option::is_some), "{:?}", t.took);
        let m = |k: &str| t.metrics.iter().find(|(l, _)| l == k).map(|(_, v)| v.clone());
        assert_eq!(m("Peptides in database").as_deref(), Some("168"));
        assert_eq!(m("Peptide-spectrum matches (PSMs) at 1% FDR").as_deref(), Some("1234"));
        assert_eq!(m("Quantified precursors (LFQ) at 5% FDR").as_deref(), Some("7"));
        assert_eq!(m("Search time").as_deref(), Some("22 ms"));
        assert_eq!(t.identifications(), Some(1234));
        assert_eq!(t.warnings.len(), 1);
    }

        /// The quality-control lines (digestion, MS1 polymers, diagnostic ions)
    /// become metrics, in a linear search as in a crosslink search
    #[test]
    fn quality_control_lines_become_metrics() {
        let mut t = Tracker::new(Plan { linear: true, ..plan(true, false) });
        let line = |m: &str| format!("[2026-11-09T22:00:07Z INFO  sage_cli::runner::qc] {m}");
        let log: Vec<String> = [
            "linear peptide search (results.sage.tsv), then the crosslink search",
            "- MS1 polymer signal in a.raw: PEG 0.40%, PPG 0.00%, polysiloxane 1.20% of the MS1 ion current (1234 spectra)",
            "- MS1 polymer signal in b.raw: PEG 6.10%, PPG 0.00%, polysiloxane 0.20% of the MS1 ion current (1200 spectra)",
            "- diagnostic ions in a.raw (share of 900 MS2 spectra): HexNAc 1.2%, Hex 0.0%",
            "- diagnostic ions in b.raw (share of 800 MS2 spectra): HexNAc 0.5%, Hex 0.0%",
            "- digestion of 812 peptides at 1% FDR: 12.3% with missed cleavages, 1.0% semi-enzymatic (N 0.5%, C 0.5%), 0.0% non-enzymatic",
            "peak memory use: 6.21 GB",
        ]
        .iter()
        .map(|m| line(m))
        .collect();
        t.update(&log, log.len());
        let m = |k: &str| t.metrics.iter().find(|(l, _)| l == k).map(|(_, v)| v.clone());
        assert_eq!(m("Missed cleavages").as_deref(), Some("12.3% of peptides"));
        assert_eq!(m("Semi-enzymatic peptides").as_deref(), Some("1.0%"));
        assert_eq!(m("Most polymer in MS1").as_deref(), Some("PEG 6.10% of MS1 signal (b.raw)"));
        assert_eq!(m("Diagnostic ions (MS2 share)").as_deref(), Some("HexNAc 1.2%"));
        assert_eq!(m("Peak memory").as_deref(), Some("6.21 GB"));
    }

    /// The linear and the crosslink search run on each batch of files as it
    /// is read; the linear results come next, then the crosslinks'
    #[test]
    fn follows_a_linear_search_with_the_crosslinks() {
        let mut t = Tracker::new(Plan { linear: true, ..plan(true, false) });
        assert_eq!(t.stages, [Stage::Start, Stage::Database, Stage::Search, Stage::Linear, Stage::Results]);
        let mut log: Vec<String> = Vec::new();
        let mut step = |t: &mut Tracker, msgs: &[&str]| {
            log.extend(msgs.iter().map(|m| format!("[2026-11-02T22:00:07Z INFO  sage_cli::runner] {m}")));
            t.update(&log, log.len());
        };
        step(&mut t, &["using 16 CPU thread(s)",
            "linear peptide search (results.sage.tsv) and crosslink search, reading each spectrum file once",
            "processing files 0 .. 2 "]);
        assert_eq!(t.stage(), Stage::Search);
        assert_eq!(t.activity(), "Searching files 1\u{2013}2 of 4");
        step(&mut t, &["- file IO:        4 ms", "- search:         1 ms (500 spectra/s)",
            "- crosslink search:        1 ms (1 spectra, 0 candidate matches)", "processing files 2 .. 4 "]);
        assert_eq!(t.stage(), Stage::Search);
        assert_eq!((t.files_started, t.files_done), (4, 2));
        step(&mut t, &["- file IO:        4 ms", "- search:         1 ms (500 spectra/s)",
            "- crosslink search:        1 ms (2 spectra, 1 candidate matches)",
            "aligning file #0: y = 1.0000x + 0.0000", "Protein grouping: 0 unique peptides (threshold=0.01) in 0ms",
            "discovered 12 target peptide-spectrum matches at 1% FDR",
            "discovered 10 target peptides at 1% FDR"]);
        // rescoring and protein inference belong to the linear results
        assert_eq!(t.stage(), Stage::Linear);
        assert_eq!((t.files_started, t.files_done, t.spectra, t.candidates), (4, 4, 3, 1));
        step(&mut t, &["precursor mass window of a.raw: -3.0 to +4.0 ppm (5 matches outside, left out)",
            "discovered 3 target crosslink-spectrum matches at 1% FDR"]);
        assert_eq!(t.stage(), Stage::Results);
        let m = |k: &str| t.metrics.iter().find(|(l, _)| l == k).map(|(_, v)| v.clone());
        assert_eq!(m("Peptide-spectrum matches (PSMs) at 1% FDR").as_deref(), Some("12"));
        assert_eq!(t.identifications(), Some(3));
    }

    /// The crosslink search of the linear search's proteins: the linear
    /// search of every file, its results, the new database, then the
    /// crosslink search of every file; then the crosslink results part by part
    #[test]
    fn follows_the_crosslink_search_of_the_linear_proteins() {
        let mut t = Tracker::new(Plan { linear: true, linear_proteins: true, ..plan(true, false) });
        assert_eq!(
            t.stages,
            [Stage::Start, Stage::Database, Stage::Search, Stage::Linear, Stage::XlDatabase, Stage::XlSearch, Stage::Results]
        );
        let mut log: Vec<String> = Vec::new();
        let mut step = |t: &mut Tracker, msgs: &[&str]| {
            log.extend(msgs.iter().map(|m| format!("[2026-11-22T18:00:07Z INFO  sage_cli::runner] {m}")));
            t.update(&log, log.len());
        };
        step(&mut t, &["using 16 CPU thread(s)",
            "linear peptide search (results.sage.tsv) of every file first; the proteins it finds make the crosslink search's database",
            "=== searching the spectrum files: linear search ===",
            "processing files 0 .. 2 ", "- file IO:        4 ms", "- search:         1 ms (500 spectra/s)",
            "processing files 2 .. 4 ", "- file IO:        4 ms", "- search:         1 ms (500 spectra/s)"]);
        assert_eq!(t.stage(), Stage::Search);
        assert_eq!((t.files_started, t.files_done), (4, 4));
        step(&mut t, &["=== linear peptide results (results.sage.tsv) ===", "aligning file #0: robust affine y = 1.0000x + 0.0000, nonlinear knots = 0",
            "discovered 1207 target peptides at 1% FDR"]);
        assert_eq!(t.stage(), Stage::Linear);
        step(&mut t, &["=== crosslink database: the proteins of the linear search ===",
            "crosslink database: 15 of the 130 proteins have a peptide at 1% FDR in the linear search; written to LinearProteins.fasta",
            "crosslink database: 22,147 peptides, 912,000 fragments, built in 25 ms"]);
        assert_eq!(t.stage(), Stage::XlDatabase);
        step(&mut t, &["=== searching the spectrum files: crosslink search ===", "processing files 0 .. 2 "]);
        assert_eq!(t.stage(), Stage::XlSearch);
        assert_eq!(t.activity(), "Crosslink search: files 1\u{2013}2 of 4");
        step(&mut t, &["- crosslink search:       12 ms (100 spectra, 5 candidate matches)", "processing files 2 .. 4 "]);
        assert_eq!(t.activity(), "Crosslink search: files 3\u{2013}4 of 4");
        assert_eq!(t.linear_files_done, Some(4));
        let half = t.fraction();
        step(&mut t, &["progress: crosslink search, files 3-4 of 4: 900 of 1,000 spectra (90%), 26/s, about 3.8 s left (35.0 s so far)"]);
        assert!(t.fraction() > half, "the batch's share moves the bar");
        step(&mut t, &["- crosslink search:       12 ms (100 spectra, 5 candidate matches)",
            "=== crosslink results ===",
            "crosslink results 1 of 8: crosslink FDR (1,000 matches)",
            "precursor mass window of a.d: -3.0 to +4.0 ppm (5 matches outside, left out)",
            "discovered 300 target crosslink-spectrum matches at 1% FDR",
            "discovered 120 unique target crosslinks at 1% FDR",
            "discovered 70 unique target two-peptide crosslinks at 1% FDR",
            "discovered 4 unique target inter-protein crosslinks at 1% FDR",
            "discovered 50 unique target loop-links at 1% FDR"]);
        assert_eq!(t.stage(), Stage::Results);
        assert_eq!(t.activity(), "Results, part 1 of 8: crosslink FDR");
        {
            // the unique crosslinks split by kind, in the log's order, below their total
            let labels: Vec<&str> = t.metrics.iter().map(|(l, _)| l.as_str()).collect();
            let at = |k: &str| labels.iter().position(|l| *l == k);
            let (total, pairs) = (at("Unique crosslinks at 1% FDR"), at("- two-peptide crosslinks at 1% FDR"));
            assert!(matches!((total, pairs), (Some(x), Some(y)) if x < y), "{labels:?}");
            assert!(at("- of them inter-protein at 1% FDR").is_some() && at("- loop-links at 1% FDR").is_some(), "{labels:?}");
            assert_eq!(t.identifications(), Some(300));
        }
        let at_part_one = t.fraction();
        step(&mut t, &["- crosslink FDR: 118 ms, 8,474 matches/s",
            "crosslink results 7 of 8: crosslinks.mzid for xiVIEW and PRIDE (1,000 matches)",
            "progress: crosslink results 7 of 8: crosslinks.mzid for xiVIEW and PRIDE: 400 of 1,000 matches (40%), 26/s, about 23.1 s left (15.2 s so far)"]);
        assert_eq!(t.activity(), "Results, part 7 of 8: crosslinks.mzid for xiVIEW and PRIDE, 40%");
        assert!(t.fraction() > at_part_one);
        let m = |k: &str| t.metrics.iter().find(|(l, _)| l == k).map(|(_, v)| v.clone());
        assert_eq!(m("Proteins for crosslinks").as_deref(), Some("15 of 130"));
        assert_eq!(m("Crosslink database peptides").as_deref(), Some("22,147"));
    }

    /// Leaving out the spectra the linear search explained, without
    /// narrowing the proteins: the crosslink search after the linear results,
    /// no database stage
    #[test]
    fn follows_the_crosslink_search_of_the_unexplained_spectra() {
        let mut t = Tracker::new(Plan { linear: true, linear_spectra: true, ..plan(true, false) });
        assert_eq!(t.stages, [Stage::Start, Stage::Database, Stage::Search, Stage::Linear, Stage::XlSearch, Stage::Results]);
        let mut log: Vec<String> = Vec::new();
        let mut step = |t: &mut Tracker, msgs: &[&str]| {
            log.extend(msgs.iter().map(|m| format!("[2026-11-22T18:00:07Z INFO  sage_cli::runner] {m}")));
            t.update(&log, log.len());
        };
        step(&mut t, &["using 16 CPU thread(s)", "processing files 0 .. 4 ", "- file IO:        4 ms", "- search:         1 ms (500 spectra/s)",
            "=== linear peptide results (results.sage.tsv) ===", "discovered 1207 target peptides at 1% FDR",
            "spectra for crosslinks: the 17,455 MS2 spectra with a linear peptide match at 1% FDR are left out of the crosslink search",
            "=== searching the spectrum files: crosslink search ===", "processing files 0 .. 4 "]);
        assert_eq!(t.stage(), Stage::XlSearch);
        assert_eq!(t.activity(), "Crosslink search: files 1\u{2013}4 of 4");
        step(&mut t, &["- crosslink search:       12 ms (100 spectra, 5 candidate matches, 40 with a linear match left out)"]);
        let m = |k: &str| t.metrics.iter().find(|(l, _)| l == k).map(|(_, v)| v.clone());
        assert_eq!(m("Spectra left out (linear match)").as_deref(), Some("17,455"));
        // the spectra left out do not count as searched
        assert_eq!((t.spectra, t.candidates), (100, 5));
    }

    #[test]
    fn follows_a_crosslink_search_and_reads_new_lines_only() {
        let mut t = Tracker::new(plan(true, false));
        assert_eq!(t.stages, [Stage::Start, Stage::Database, Stage::Search, Stage::Results]);
        let mut log: Vec<String> = Vec::new();
        for (i, line) in [
            "--- Sage search ---",
            "[2026-11-02T17:38:50Z INFO  sage_cli::runner] processing files 0 .. 4 ",
            "[2026-11-02T17:38:50Z INFO  sage_cli::runner::crosslink_runner] - crosslink search:        5 ms (120 spectra, 9 candidate matches)",
            "[2026-11-02T17:38:50Z INFO  sage_cli::runner::crosslink_runner] discovered 3 target crosslink-spectrum matches at 1% FDR",
        ]
        .iter()
        .enumerate()
        {
            log.push(line.to_string());
            // reading after every line must not count any twice
            t.update(&log, i + 1);
            t.update(&log, i + 1);
        }
        t.finish(State::Finished, None, &log);
        let m = |k: &str| t.metrics.iter().find(|(l, _)| l == k).map(|(_, v)| v.clone());
        assert_eq!(m("Spectra searched").as_deref(), Some("120"));
        assert_eq!(m("Candidate crosslink matches").as_deref(), Some("9"));
        assert_eq!(t.identifications(), Some(3));
    }

    #[test]
    fn notes_skipped_viewer_exports() {
        let mut t = Tracker::new(plan(true, false));
        let log = feed(&mut t, &[
            "--- Sage search ---",
            "[2026-11-02T19:27:00Z WARN  sage_cli::runner::crosslink_runner] no target crosslink matches: crosslinks_proXL.xml was not written (ProXL needs at least one)",
        ]);
        t.finish(State::Finished, None, &log);
        // read_outputs found no results.json here, so both look missing
        t.outputs = vec![
            (PathBuf::from("out/crosslinks_xiView.csv"), 10),
            (PathBuf::from("out/crosslinks.mzid"), 10),
        ];
        let notes = t.missing_exports();
        assert_eq!(notes.len(), 1, "{notes:?}");
        assert!(notes[0].contains("no target crosslinks were found"));

        t.outputs.push((PathBuf::from("out/crosslinks_proXL.xml"), 10));
        assert!(t.missing_exports().is_empty());
        // linear searches have no viewer exports
        let mut linear = Tracker::new(plan(false, false));
        linear.finish(State::Finished, None, &[]);
        assert!(linear.missing_exports().is_empty());
    }

    #[test]
    fn durations_read_well() {
        assert_eq!(tidy_duration("5.5147ms"), "6 ms");
        assert_eq!(tidy_duration("2.5s"), "2.5 s");
        assert_eq!(tidy_duration("310µs"), "< 1 ms");
        assert_eq!(format_ms(125_000), "2m 05s");
    }

    #[test]
    fn diagnoses_common_failures() {
        let p = plan(false, false);
        let cases = [
            ("Sage search ran out of memory: it needed more than the 4.0 GB RAM limit (Files > Resources); raise the limit", "RAM limit"),
            ("memory allocation of 1073741824 bytes failed", "Out of memory"),
            ("[2026-11-09T22:00:07Z ERROR sage_cli::memory] sage.exe uses 3.20 GB of memory, its limit is 3.00 GB (max_memory_gb / --max-memory): the search is stopped.", "RAM limit"),
            ("Error: Failed to read parameters from `x.json`\nCaused by:\n    missing field `precursor_tol`", "rejected the search settings"),
            ("Error: The system cannot find the file specified. (os error 2)", "not found"),
            ("Error: The process cannot access the file because it is being used by another process. (os error 32)", "in use"),
            ("Error: crosslink backend `gpu` requires building Sage with `--features gpu`", "GPU crosslink backend"),
            ("error: unexpected argument '--threads' found", "does not understand"),
            ("thread 'main' panicked at src/lib.rs:1:1", "internal error"),
            ("something odd", "stopped with an error"),
        ];
        for (text, title) in cases {
            let errors: Vec<String> = text.lines().map(String::from).collect();
            let d = diagnose("Sage search exited with exit code: 1", &errors, &errors, &p, Stage::Search);
            assert!(d.title.contains(title), "{text}: {}", d.title);
            assert!(!d.fixes.is_empty() && !d.evidence.is_empty());
        }
        let d = diagnose("Convert a.raw exited with exit code: 1", &[], &[], &p, Stage::Convert);
        assert!(d.title.contains("Thermo"));
    }

    #[test]
    fn sage_errors_after_the_log_are_collected() {
        let mut t = Tracker::new(plan(false, false));
        let log = feed(&mut t, &[
            "--- Sage search ---",
            "Error: Failed to read parameters from `C:\\x\\sage_search.json`",
            "",
            "Caused by:",
            "    missing field `precursor_tol` at line 1 column 474",
            "=== Failed: Sage search exited with exit code: 1 ===",
        ]);
        t.finish(State::Failed, Some("Sage search exited with exit code: 1"), &log);
        let d = t.diagnosis.as_ref().unwrap();
        assert!(d.title.contains("settings"), "{}", d.title);
        assert!(d.evidence.iter().any(|l| l.contains("missing field")), "{:?}", d.evidence);
    }

    /// The file counters move as each file's last spectrum is searched: in a
    /// crosslink search; with both searches on each batch (the crosslink
    /// search's count); and with the linear search first (each pass its own)
    #[test]
    fn files_are_counted_as_they_are_searched() {
        let log_of = |log: &mut Vec<String>, msgs: &[&str]| {
            log.extend(msgs.iter().map(|m| format!("[2026-11-26T18:00:07Z INFO  sage_cli::runner] {m}")));
        };
        assert_eq!(file_searched("- cas9_b.raw: searched for crosslinks (2 of 3 files done)"), Some((true, 2)));
        assert_eq!(file_searched("- a (1).d: searched for linear peptides (10 of 40 files done)"), Some((false, 10)));
        assert_eq!(file_searched("- file 2 of 3: a.raw read in 1.2 s: 36,563 MS2 spectra"), None);

        // crosslinks only: 4 files, two batches of 2
        let mut t = Tracker::new(plan(true, false));
        let mut log = Vec::new();
        log_of(&mut log, &["using 16 CPU thread(s)", "processing files 0 .. 2 "]);
        t.update(&log, log.len());
        assert_eq!((t.stage(), t.files_done), (Stage::Search, 0));
        let before = t.fraction();
        log_of(&mut log, &["- a.raw: searched for crosslinks (1 of 4 files done)"]);
        t.update(&log, log.len());
        assert_eq!(t.files_done, 1);
        assert!(t.fraction() > before, "a file done moves the bar");
        assert_eq!(t.activity(), "Searching file 2 of 4");
        log_of(&mut log, &["- b.raw: searched for crosslinks (2 of 4 files done)",
            "- crosslink search:       12 ms (100 spectra, 5 candidate matches)", "processing files 2 .. 4 ",
            "- c.raw: searched for crosslinks (3 of 4 files done)"]);
        t.update(&log, log.len());
        assert_eq!((t.files_started, t.files_done), (4, 3));
        assert_eq!(t.activity(), "Searching file 4 of 4");

        // both searches on each batch: the linear search's files do not count
        let mut both = plan(true, false);
        both.linear = true;
        let mut t = Tracker::new(both);
        let mut log = Vec::new();
        log_of(&mut log, &["using 16 CPU thread(s)", "processing files 0 .. 2 ",
            "- a.raw: searched for linear peptides (1 of 4 files done)",
            "- b.raw: searched for linear peptides (2 of 4 files done)", "- search:         1 ms (500 spectra/s)"]);
        t.update(&log, log.len());
        assert_eq!(t.files_done, 0, "the batch's crosslink search is still to come");
        log_of(&mut log, &["- a.raw: searched for crosslinks (1 of 4 files done)"]);
        t.update(&log, log.len());
        assert_eq!(t.files_done, 1);

        // the linear search first: its files, then the crosslink search's from 0
        let mut first = plan(true, false);
        first.linear = true;
        first.linear_proteins = true;
        let mut t = Tracker::new(first);
        let mut log = Vec::new();
        log_of(&mut log, &["using 16 CPU thread(s)", "=== searching the spectrum files: linear search ===",
            "processing files 0 .. 4 ", "- a.raw: searched for linear peptides (1 of 4 files done)",
            "- b.raw: searched for linear peptides (2 of 4 files done)"]);
        t.update(&log, log.len());
        assert_eq!((t.stage(), t.files_done), (Stage::Search, 2));
        log_of(&mut log, &["- c.raw: searched for linear peptides (3 of 4 files done)",
            "- d.raw: searched for linear peptides (4 of 4 files done)", "- search:         1 ms (500 spectra/s)",
            "=== linear peptide results (results.sage.tsv) ===", "discovered 1207 target peptides at 1% FDR",
            "=== crosslink database: the proteins of the linear search ===",
            "=== searching the spectrum files: crosslink search ===", "processing files 0 .. 4 ",
            "- a.raw: searched for crosslinks (1 of 4 files done)"]);
        t.update(&log, log.len());
        assert_eq!((t.stage(), t.files_done, t.linear_files_done), (Stage::XlSearch, 1, Some(4)));
        assert_eq!(t.activity(), "Crosslink search: files 2\u{2013}4 of 4");
    }

    /// Output paths as sage.exe writes them in results.json: URLs with the
    /// spaces of a folder name as %20, a network share, or plain paths
    #[cfg(windows)]
    #[test]
    fn output_paths_with_spaces_are_found() {
        assert_eq!(
            output_path("file:///D:/StorMS/UserSpace/HEK293%20BS3%20and%20DSSO%20Data/BS3%20Search/results.sage.tsv"),
            PathBuf::from(r"D:\StorMS\UserSpace\HEK293 BS3 and DSSO Data\BS3 Search\results.sage.tsv")
        );
        assert_eq!(output_path("file://server/share/out/crosslinks.mzid"), PathBuf::from(r"\\server\share\out\crosslinks.mzid"));
        assert_eq!(output_path(r"C:\results\peptides.sage.tsv"), PathBuf::from(r"C:\results\peptides.sage.tsv"));

        // a real folder with spaces: results.json read back with true sizes
        let dir = std::env::temp_dir().join(format!("xnova outputs {}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let file = dir.join("results.sage.tsv");
        std::fs::write(&file, vec![b'x'; 1234]).unwrap();
        let url = url::Url::from_file_path(&file).unwrap().to_string();
        assert!(url.contains("%20"), "{url}");
        std::fs::write(dir.join("results.json"), format!("{{\"output_paths\": [\"{url}\"]}}")).unwrap();
        let outputs = read_outputs(&dir);
        let _ = std::fs::remove_dir_all(&dir);
        assert_eq!(outputs, vec![(file, 1234)]);
    }
}
