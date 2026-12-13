//! Samples, and the intensities of peptides and proteins from their ions:
//! the experiment design (runs of one experiment, replicate and technical
//! replicate are fractions of one sample, summed; technical replicates are
//! samples of their own; runs only identified or excluded are no sample's),
//! unique / razor / all peptides of a
//! protein group, IonQuant's protein intensity (the top N ions found often
//! enough) and MaxLFQ (Cox et al., Mol Cell Proteomics 2014;
//! reimplemented from the paper).

use serde::{Deserialize, Serialize};
use std::collections::{BTreeSet, HashMap};

/// What a run is for (`quant.experiments[].type`)
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum RunType {
    /// Searched and quantified; a crosslink search searches it for
    /// crosslinks (and linear peptides, when it runs the linear search)
    #[default]
    Sample,
    /// A crosslink search's linear control (no crosslinker, e.g. the same
    /// samples' proteome): the linear search only
    Linear,
    /// Searched, but no quantification's sample (a library or QC run)
    Identify,
    /// Not searched
    Exclude,
}

impl RunType {
    pub const ALL: [RunType; 4] = [RunType::Sample, RunType::Linear, RunType::Identify, RunType::Exclude];

    pub fn is_sample(&self) -> bool {
        *self == RunType::Sample
    }

    /// Quantified (a sample's run)
    pub fn quantified(self) -> bool {
        matches!(self, RunType::Sample | RunType::Linear)
    }
}

/// One run's place in the experiment (`quant.experiments`)
#[derive(Clone, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct RunDesign {
    /// The run's file name, as results name it (`a1.raw`, `b.d`)
    pub file: String,
    /// The condition or sample group (empty: a sample of its own, named by
    /// its file)
    #[serde(default)]
    pub experiment: String,
    /// The biological replicate (none: the experiment is one sample)
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub replicate: Option<u32>,
    /// The technical replicate (injection): a sample of its own, its column
    /// `<experiment>_<replicate>_TR<n>` when the replicate has several
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub tech_rep: Option<u32>,
    /// The fraction (runs of one sample and technical replicate are summed
    /// whatever their fraction; isobaric reports number a plex's fractions)
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub fraction: Option<u32>,
    /// The batch (acquisition day, column, ...): for the statistics
    #[serde(default, skip_serializing_if = "String::is_empty")]
    pub batch: String,
    /// The isobaric plex (TMT); unset, a run's experiment is its plex
    #[serde(default, skip_serializing_if = "String::is_empty")]
    pub plex: String,
    #[serde(default, rename = "type", skip_serializing_if = "RunType::is_sample")]
    pub run_type: RunType,
}

/// A file name without its folders and its spectrum file extension
pub fn file_stem(name: &str) -> String {
    let base = name.rsplit(['/', '\\']).next().unwrap_or(name);
    let lower = base.to_ascii_lowercase();
    for ext in [".mzml.gz", ".mzml", ".mgf.gz", ".mgf", ".raw", ".d", ".mzxml"] {
        if lower.ends_with(ext) {
            return base[..base.len() - ext.len()].to_string();
        }
    }
    base.to_string()
}

/// The design's entry of the run `file` (a path, URL or file name): by file
/// name, else by file name without its extension
pub fn find_run<'a>(experiments: &'a [RunDesign], file: &str) -> Option<&'a RunDesign> {
    let base = file.rsplit(['/', '\\']).next().unwrap_or(file);
    experiments
        .iter()
        .find(|d| d.file == *file || d.file == base)
        .or_else(|| experiments.iter().find(|d| file_stem(&d.file) == file_stem(file)))
}

/// The type of the run `file` (not listed: a sample)
pub fn run_type(experiments: &[RunDesign], file: &str) -> RunType {
    find_run(experiments, file).map_or(RunType::Sample, |d| d.run_type)
}

/// The runs of one experiment, replicate and technical replicate
#[derive(Clone, Debug, PartialEq)]
pub struct Sample {
    /// `experiment_replicate`, or the experiment without replicates; with
    /// several technical replicates, `_TR<n>` after it
    pub name: String,
    pub experiment: String,
    pub replicate: Option<u32>,
    pub tech_rep: Option<u32>,
    /// The biological sample: `name` without its technical replicate
    pub bio_name: String,
    pub runs: Vec<usize>,
}

#[derive(Clone, Debug, PartialEq)]
pub struct Design {
    pub samples: Vec<Sample>,
    /// Each run's sample (none: a run only identified, excluded, or left
    /// out of this level)
    pub run_sample: Vec<Option<usize>>,
    /// Each sample's experiment, as an index into `experiments`
    pub experiments: Vec<String>,
    pub sample_experiment: Vec<usize>,
}

/// The samples of the runs `filenames`: as `experiments` lists them (by
/// file name, or by file name without its extension); a run not listed is
/// an experiment of its own, named by its file. Runs only identified or
/// excluded are no sample's.
pub fn design(filenames: &[String], experiments: &[RunDesign]) -> Design {
    design_of(filenames, experiments, RunType::quantified)
}

/// The samples of the crosslinked runs (linear controls left out)
pub fn crosslink_design(filenames: &[String], experiments: &[RunDesign]) -> Design {
    design_of(filenames, experiments, |t| t == RunType::Sample)
}

/// Each run's sample and fraction for label-free quantification: the
/// fractions of one sample are normalized together and match-between-runs
/// keeps to the same or adjacent fractions ([`super::RunGroups`]); the runs
/// whose type `include` leaves out are no sample's
pub fn run_groups(filenames: &[String], experiments: &[RunDesign], include: impl Fn(RunType) -> bool) -> super::RunGroups {
    let d = design_of(filenames, experiments, include);
    super::RunGroups {
        sample: d.run_sample,
        fraction: filenames.iter().map(|f| find_run(experiments, f).and_then(|r| r.fraction)).collect(),
    }
}

/// The isobaric plexes of the runs and each run's plex: a run's `plex`, or
/// (no run has one) its experiment, as XNova 2.6 and earlier had it; a run
/// with neither is a plex of its own, named by its file. With neither in
/// the whole design, every run is one plex, `plex1`. Runs only identified
/// or excluded are no plex's.
pub fn plexes(filenames: &[String], experiments: &[RunDesign]) -> (Vec<String>, Vec<Option<usize>>) {
    let by_plex = experiments.iter().any(|d| !d.plex.trim().is_empty());
    let named = by_plex || experiments.iter().any(|d| !d.experiment.trim().is_empty());
    let mut names: Vec<String> = Vec::new();
    let mut run_plex = Vec::with_capacity(filenames.len());
    for file in filenames {
        let entry = find_run(experiments, file);
        if !entry.map_or(RunType::Sample, |d| d.run_type).quantified() {
            run_plex.push(None);
            continue;
        }
        let name = if !named {
            "plex1".to_string()
        } else {
            entry
                .map(|d| if by_plex { d.plex.trim() } else { d.experiment.trim() })
                .filter(|s| !s.is_empty())
                .map_or_else(|| file_stem(file), str::to_string)
        };
        let at = match names.iter().position(|n| *n == name) {
            Some(at) => at,
            None => {
                names.push(name);
                names.len() - 1
            }
        };
        run_plex.push(Some(at));
    }
    if names.is_empty() {
        names.push("plex1".to_string());
    }
    (names, run_plex)
}

/// The samples of the runs whose type `include` takes
pub fn design_of(filenames: &[String], experiments: &[RunDesign], include: impl Fn(RunType) -> bool) -> Design {
    // (experiment, replicate, technical replicate) of each sample, in order
    // of their first run
    let mut keys: Vec<(String, Option<u32>, u32)> = Vec::new();
    let mut runs_of: Vec<Vec<usize>> = Vec::new();
    let mut tech_given: Vec<bool> = Vec::new();
    let mut run_sample = Vec::with_capacity(filenames.len());
    for (run, file) in filenames.iter().enumerate() {
        let entry = find_run(experiments, file);
        if !include(entry.map_or(RunType::Sample, |d| d.run_type)) {
            run_sample.push(None);
            continue;
        }
        let (experiment, replicate, tech_rep) = match entry {
            Some(d) if !d.experiment.trim().is_empty() => (d.experiment.trim().to_string(), d.replicate, d.tech_rep),
            _ => (file_stem(file), None, None),
        };
        let key = (experiment, replicate, tech_rep.unwrap_or(1));
        let at = match keys.iter().position(|k| *k == key) {
            Some(at) => at,
            None => {
                keys.push(key);
                runs_of.push(Vec::new());
                tech_given.push(false);
                keys.len() - 1
            }
        };
        tech_given[at] |= tech_rep.is_some();
        runs_of[at].push(run);
        run_sample.push(Some(at));
    }
    let mut samples: Vec<Sample> = Vec::with_capacity(keys.len());
    for (k, (experiment, replicate, tech)) in keys.iter().enumerate() {
        let bio_name = match replicate {
            Some(r) => format!("{experiment}_{r}"),
            None => experiment.clone(),
        };
        // a column per technical replicate when the biological sample has several
        let several = keys.iter().filter(|(e, r, _)| e == experiment && r == replicate).count() > 1;
        let name = if several { format!("{bio_name}_TR{tech}") } else { bio_name.clone() };
        samples.push(Sample {
            name,
            experiment: experiment.clone(),
            replicate: *replicate,
            tech_rep: (several || tech_given[k]).then_some(*tech),
            bio_name,
            runs: runs_of[k].clone(),
        });
    }
    let mut experiments: Vec<String> = Vec::new();
    let mut sample_experiment = Vec::new();
    for s in &samples {
        let at = match experiments.iter().position(|e| *e == s.experiment) {
            Some(at) => at,
            None => {
                experiments.push(s.experiment.clone());
                experiments.len() - 1
            }
        };
        sample_experiment.push(at);
    }
    Design { samples, run_sample, experiments, sample_experiment }
}

/// MaxLFQ: for every pair of samples the median log-ratio of the ions both
/// quantify (at least `min_ions`), then the samples' log intensities that
/// best fit those ratios (least squares, each connected set of samples on
/// its own), scaled so that each set keeps its summed intensity. A sample
/// with no ratio to another gets 0. `matrix[ion][sample]`, 0: missing.
pub fn maxlfq(matrix: &[Vec<f64>], n_samples: usize, min_ions: usize) -> Vec<f64> {
    let mut out = vec![0.0; n_samples];
    if n_samples == 0 || matrix.is_empty() {
        return out;
    }
    // pairwise median log-ratios
    let mut ratio: HashMap<(usize, usize), f64> = HashMap::new();
    for j in 0..n_samples {
        for k in j + 1..n_samples {
            let mut r: Vec<f64> = matrix
                .iter()
                .filter(|row| row[j] > 0.0 && row[k] > 0.0)
                .map(|row| row[j].ln() - row[k].ln())
                .collect();
            if r.len() >= min_ions.max(1) {
                ratio.insert((j, k), median(&mut r));
            }
        }
    }
    // connected sets of samples
    let mut component = vec![usize::MAX; n_samples];
    let mut components: Vec<Vec<usize>> = Vec::new();
    for start in 0..n_samples {
        if component[start] != usize::MAX {
            continue;
        }
        let c = components.len();
        let mut members = vec![start];
        component[start] = c;
        let mut k = 0;
        while k < members.len() {
            let j = members[k];
            for other in 0..n_samples {
                let key = (j.min(other), j.max(other));
                if component[other] == usize::MAX && ratio.contains_key(&key) {
                    component[other] = c;
                    members.push(other);
                }
            }
            k += 1;
        }
        components.push(members);
    }
    for members in components {
        if members.len() < 2 {
            continue;
        }
        let n = members.len();
        let at: HashMap<usize, usize> = members.iter().enumerate().map(|(i, &j)| (j, i)).collect();
        // normal equations of sum over pairs (y_j - y_k - r_jk)^2, plus sum y = 0
        let mut a = vec![vec![0.0; n]; n];
        let mut b = vec![0.0; n];
        for (&(j, k), &r) in &ratio {
            let (Some(&x), Some(&y)) = (at.get(&j), at.get(&k)) else { continue };
            a[x][x] += 1.0;
            a[y][y] += 1.0;
            a[x][y] -= 1.0;
            a[y][x] -= 1.0;
            b[x] += r;
            b[y] -= r;
        }
        for i in 0..n {
            a[0][i] += 1.0;
        }
        let Some(y) = solve(a, b) else { continue };
        let total: f64 = members.iter().map(|&j| matrix.iter().map(|row| row[j]).sum::<f64>()).sum();
        let raw: f64 = y.iter().map(|v| v.exp()).sum();
        if raw <= 0.0 {
            continue;
        }
        for (i, &j) in members.iter().enumerate() {
            out[j] = y[i].exp() / raw * total;
        }
    }
    out
}

/// IonQuant's protein (or peptide) intensity: the sum, in each sample, of
/// the `top_n` ions (0: all) found in at least `min_freq` of the samples and
/// `min_experiments` experiments, the ions found most often first, then the
/// most intense
pub fn summed(matrix: &[Vec<f64>], sample_experiment: &[usize], top_n: usize, min_freq: f32, min_experiments: usize) -> Vec<f64> {
    let n_samples = sample_experiment.len();
    let mut ranked: Vec<(usize, f64, usize)> = matrix
        .iter()
        .enumerate()
        .filter_map(|(i, row)| {
            let found = row.iter().filter(|&&x| x > 0.0).count();
            let experiments: BTreeSet<usize> = row.iter().zip(sample_experiment).filter(|(x, _)| **x > 0.0).map(|(_, &e)| e).collect();
            let freq_ok = n_samples == 0 || found as f32 >= min_freq * n_samples as f32;
            (found > 0 && freq_ok && experiments.len() >= min_experiments.max(1)).then(|| {
                let mut present: Vec<f64> = row.iter().copied().filter(|&x| x > 0.0).collect();
                (i, median(&mut present), found)
            })
        })
        .collect();
    ranked.sort_by(|a, b| b.2.cmp(&a.2).then(b.1.total_cmp(&a.1)).then(a.0.cmp(&b.0)));
    if top_n > 0 {
        ranked.truncate(top_n);
    }
    let mut out = vec![0.0; n_samples];
    for (i, _, _) in ranked {
        for (j, x) in matrix[i].iter().enumerate() {
            out[j] += x;
        }
    }
    out
}

/// The peptides of each protein group: `groups[peptide]` lists the groups a
/// peptide maps to. Unique: in one group only. Razor: unique ones plus each
/// shared one for the group with the most peptides (ties: the first group
/// by name). All: every peptide of the group.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct ProteinSets {
    pub groups: Vec<String>,
    pub unique: Vec<Vec<usize>>,
    pub razor: Vec<Vec<usize>>,
    pub all: Vec<Vec<usize>>,
}

pub fn protein_sets(groups_of_peptide: &[Vec<String>]) -> ProteinSets {
    let mut names: BTreeSet<&str> = BTreeSet::new();
    for groups in groups_of_peptide {
        names.extend(groups.iter().map(String::as_str));
    }
    let groups: Vec<String> = names.iter().map(|s| s.to_string()).collect();
    let index: HashMap<&str, usize> = groups.iter().enumerate().map(|(i, g)| (g.as_str(), i)).collect();
    let mut sets = ProteinSets {
        unique: vec![Vec::new(); groups.len()],
        razor: vec![Vec::new(); groups.len()],
        all: vec![Vec::new(); groups.len()],
        groups: Vec::new(),
    };
    for (p, gs) in groups_of_peptide.iter().enumerate() {
        let mut ids: Vec<usize> = gs.iter().map(|g| index[g.as_str()]).collect();
        ids.sort_unstable();
        ids.dedup();
        for &g in &ids {
            sets.all[g].push(p);
        }
        if ids.len() == 1 {
            sets.unique[ids[0]].push(p);
        }
    }
    for (p, gs) in groups_of_peptide.iter().enumerate() {
        let mut ids: Vec<usize> = gs.iter().map(|g| index[g.as_str()]).collect();
        ids.sort_unstable();
        ids.dedup();
        if let Some(&best) = ids.iter().max_by(|&&a, &&b| sets.all[a].len().cmp(&sets.all[b].len()).then(b.cmp(&a))) {
            sets.razor[best].push(p);
        }
    }
    sets.groups = groups;
    sets
}

fn median(x: &mut [f64]) -> f64 {
    if x.is_empty() {
        return 0.0;
    }
    x.sort_by(f64::total_cmp);
    let n = x.len();
    if n % 2 == 1 {
        x[n / 2]
    } else {
        (x[n / 2 - 1] + x[n / 2]) / 2.0
    }
}

/// Solve `a x = b` (Gaussian elimination, partial pivoting)
pub(crate) fn solve(mut a: Vec<Vec<f64>>, mut b: Vec<f64>) -> Option<Vec<f64>> {
    let n = b.len();
    for col in 0..n {
        let pivot = (col..n).max_by(|&i, &j| a[i][col].abs().total_cmp(&a[j][col].abs()))?;
        if a[pivot][col].abs() < 1e-12 {
            return None;
        }
        a.swap(col, pivot);
        b.swap(col, pivot);
        for row in col + 1..n {
            let f = a[row][col] / a[col][col];
            for k in col..n {
                a[row][k] -= f * a[col][k];
            }
            b[row] -= f * b[col];
        }
    }
    let mut x = vec![0.0; n];
    for row in (0..n).rev() {
        let s: f64 = (row + 1..n).map(|k| a[row][k] * x[k]).sum();
        x[row] = (b[row] - s) / a[row][row];
    }
    Some(x)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn runs_of_one_experiment_and_replicate_are_one_sample() {
        let files: Vec<String> = ["a1.raw", "a2.raw", "b1.raw", "c.mzML"].iter().map(|s| s.to_string()).collect();
        let d = design(
            &files,
            &[
                RunDesign { file: "a1.raw".into(), experiment: "A".into(), replicate: Some(1), ..Default::default() },
                RunDesign { file: "a2".into(), experiment: "A".into(), replicate: Some(1), ..Default::default() },
                RunDesign { file: "b1.raw".into(), experiment: "B".into(), replicate: Some(1), ..Default::default() },
            ],
        );
        let names: Vec<&str> = d.samples.iter().map(|s| s.name.as_str()).collect();
        assert_eq!(names, ["A_1", "B_1", "c"]);
        assert_eq!(d.run_sample, [Some(0), Some(0), Some(1), Some(2)]);
        assert_eq!(d.samples[0].runs, [0, 1]);
        assert_eq!(d.experiments, ["A", "B", "c"]);
    }

    #[test]
    fn technical_replicates_are_samples_of_their_own() {
        let files: Vec<String> = ["a1.raw", "a1b.raw", "a2.raw", "b1.raw"].iter().map(|s| s.to_string()).collect();
        let run = |file: &str, e: &str, r: u32, t: Option<u32>| RunDesign {
            file: file.into(),
            experiment: e.into(),
            replicate: Some(r),
            tech_rep: t,
            ..Default::default()
        };
        let d = design(&files, &[run("a1.raw", "A", 1, Some(1)), run("a1b.raw", "A", 1, Some(2)), run("a2.raw", "A", 2, None), run("b1.raw", "B", 1, Some(1))]);
        let names: Vec<&str> = d.samples.iter().map(|s| s.name.as_str()).collect();
        // A_1 has two injections: a column each; A_2 and B_1 one
        assert_eq!(names, ["A_1_TR1", "A_1_TR2", "A_2", "B_1"]);
        let bio: Vec<&str> = d.samples.iter().map(|s| s.bio_name.as_str()).collect();
        assert_eq!(bio, ["A_1", "A_1", "A_2", "B_1"]);
        assert_eq!(d.samples[1].tech_rep, Some(2));
        assert_eq!(d.samples[2].tech_rep, None);
        assert_eq!(d.samples[3].tech_rep, Some(1));
        assert_eq!(d.experiments, ["A", "B"]);
        assert_eq!(d.sample_experiment, [0, 0, 0, 1]);
    }

    #[test]
    fn identified_and_excluded_runs_are_no_sample() {
        let files: Vec<String> = ["lib.raw", "a.raw", "skip.raw", "ctl.raw"].iter().map(|s| s.to_string()).collect();
        let typed = |file: &str, t: RunType| RunDesign { file: file.into(), run_type: t, ..Default::default() };
        let rows = [typed("lib.raw", RunType::Identify), typed("skip", RunType::Exclude), typed("ctl.raw", RunType::Linear)];
        let d = design(&files, &rows);
        assert_eq!(d.run_sample, [None, Some(0), None, Some(1)]);
        let names: Vec<&str> = d.samples.iter().map(|s| s.name.as_str()).collect();
        assert_eq!(names, ["a", "ctl"]);
        // crosslink tables: the linear control left out too
        let x = crosslink_design(&files, &rows);
        assert_eq!(x.run_sample, [None, Some(0), None, None]);
        assert_eq!(run_type(&rows, "C:/data/skip.raw"), RunType::Exclude);
        assert_eq!(run_type(&rows, "a.raw"), RunType::Sample);
    }

    #[test]
    fn plexes_come_from_the_plex_else_the_experiment() {
        let files: Vec<String> = ["f1.raw", "f2.raw", "g1.raw", "lib.raw"].iter().map(|s| s.to_string()).collect();
        // no design: one plex
        assert_eq!(plexes(&files, &[]), (vec!["plex1".to_string()], vec![Some(0); 4]));
        // XNova 2.6: the experiment is the plex
        let old = |f: &str, e: &str| RunDesign { file: f.into(), experiment: e.into(), ..Default::default() };
        let (names, runs) = plexes(&files, &[old("f1.raw", "P1"), old("f2.raw", "P1"), old("g1.raw", "P2")]);
        assert_eq!(names, ["P1", "P2", "lib"]);
        assert_eq!(runs, [Some(0), Some(0), Some(1), Some(2)]);
        // the plex field wins; an identify-only run is no plex's
        let new = |f: &str, p: &str, t: RunType| RunDesign { file: f.into(), plex: p.into(), run_type: t, ..Default::default() };
        let (names, runs) = plexes(
            &files,
            &[new("f1.raw", "A", RunType::Sample), new("f2.raw", "A", RunType::Sample), new("g1.raw", "B", RunType::Sample), new("lib.raw", "", RunType::Identify)],
        );
        assert_eq!(names, ["A", "B"]);
        assert_eq!(runs, [Some(0), Some(0), Some(1), None]);
        // only run types: still one plex
        let (names, runs) = plexes(&files, &[new("lib.raw", "", RunType::Identify)]);
        assert_eq!(names, ["plex1"]);
        assert_eq!(runs, [Some(0), Some(0), Some(0), None]);
    }

    #[test]
    fn old_designs_still_read() {
        let rows: Vec<RunDesign> =
            serde_json::from_str(r#"[{"file": "a.raw", "experiment": "A", "replicate": 2}, {"file": "b.raw", "type": "identify"}]"#).unwrap();
        assert_eq!(rows[0], RunDesign { file: "a.raw".into(), experiment: "A".into(), replicate: Some(2), ..Default::default() });
        assert_eq!(rows[1].run_type, RunType::Identify);
        // defaults are not written
        assert_eq!(serde_json::to_string(&rows[0]).unwrap(), r#"{"file":"a.raw","experiment":"A","replicate":2}"#);
    }

    #[test]
    fn maxlfq_recovers_ratios_from_incomplete_ions() {
        // three samples at 1 : 2 : 4; each ion misses one sample; ions differ in response
        let truth = [1.0, 2.0, 4.0];
        let response = [100.0, 1000.0, 50.0, 7.0];
        let mut matrix = Vec::new();
        for (i, r) in response.iter().enumerate() {
            let row: Vec<f64> = (0..3).map(|j| if j == i % 3 { 0.0 } else { r * truth[j] }).collect();
            matrix.push(row);
        }
        let lfq = maxlfq(&matrix, 3, 1);
        assert!((lfq[1] / lfq[0] - 2.0).abs() < 1e-9, "{lfq:?}");
        assert!((lfq[2] / lfq[0] - 4.0).abs() < 1e-9, "{lfq:?}");
        // the set keeps its summed intensity
        let total: f64 = matrix.iter().flatten().sum();
        assert!((lfq.iter().sum::<f64>() / total - 1.0).abs() < 1e-9);
        // a sample sharing no ion gets no MaxLFQ intensity
        let mut lonely = matrix.clone();
        lonely.iter_mut().for_each(|row| row.push(0.0));
        lonely.push(vec![0.0, 0.0, 0.0, 5.0]);
        assert_eq!(maxlfq(&lonely, 4, 1)[3], 0.0);
        // min_ions: one shared ion is not enough for 2
        let two = vec![vec![1.0, 2.0]];
        assert_eq!(maxlfq(&two, 2, 2), vec![0.0, 0.0]);
    }

    #[test]
    fn summed_takes_the_top_ions_found_often_enough() {
        let matrix = vec![vec![10.0, 10.0, 10.0], vec![100.0, 0.0, 0.0], vec![5.0, 5.0, 0.0]];
        let experiments = [0, 1, 2];
        assert_eq!(summed(&matrix, &experiments, 0, 0.0, 1), vec![115.0, 15.0, 10.0]);
        // top 1: the ion found in all three samples
        assert_eq!(summed(&matrix, &experiments, 1, 0.0, 1), vec![10.0, 10.0, 10.0]);
        // found in at least half of the samples
        assert_eq!(summed(&matrix, &experiments, 0, 0.5, 1), vec![15.0, 15.0, 10.0]);
        // in at least two experiments
        assert_eq!(summed(&matrix, &experiments, 0, 0.0, 2), vec![15.0, 15.0, 10.0]);
    }

    #[test]
    fn razor_peptides_go_to_the_group_with_most_peptides() {
        let s = |v: &[&str]| v.iter().map(|x| x.to_string()).collect::<Vec<_>>();
        let peptides = vec![s(&["P1"]), s(&["P1"]), s(&["P2"]), s(&["P1", "P2"]), s(&["P3", "P2"])];
        let sets = protein_sets(&peptides);
        assert_eq!(sets.groups, ["P1", "P2", "P3"]);
        assert_eq!(sets.unique, vec![vec![0, 1], vec![2], vec![]]);
        assert_eq!(sets.all, vec![vec![0, 1, 3], vec![2, 3, 4], vec![4]]);
        // peptide 3: P1 and P2 both have three; ties go to the first by name
        assert_eq!(sets.razor, vec![vec![0, 1, 3], vec![2, 4], vec![]]);
    }
}
