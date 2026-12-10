//! Samples, and the intensities of peptides and proteins from their ions:
//! the experiment design (runs of one experiment and replicate are
//! fractions of one sample, summed), unique / razor / all peptides of a
//! protein group, IonQuant's protein intensity (the top N ions found often
//! enough) and MaxLFQ (Cox et al., Mol Cell Proteomics 2014;
//! reimplemented from the paper).

use serde::{Deserialize, Serialize};
use std::collections::{BTreeSet, HashMap};

/// One run's place in the experiment (`quant.experiments`)
#[derive(Clone, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct RunDesign {
    /// The run's file name, as results name it (`a1.raw`, `b.d`)
    pub file: String,
    /// The condition or sample group
    pub experiment: String,
    /// The biological replicate (none: the experiment is one sample)
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub replicate: Option<u32>,
}

/// The runs of one experiment and replicate
#[derive(Clone, Debug, PartialEq)]
pub struct Sample {
    /// `experiment_replicate`, or the experiment without replicates
    pub name: String,
    pub experiment: String,
    pub replicate: Option<u32>,
    pub runs: Vec<usize>,
}

#[derive(Clone, Debug, PartialEq)]
pub struct Design {
    pub samples: Vec<Sample>,
    /// Each run's sample
    pub run_sample: Vec<usize>,
    /// Each sample's experiment, as an index into `experiments`
    pub experiments: Vec<String>,
    pub sample_experiment: Vec<usize>,
}

/// The samples of the runs `filenames`: as `experiments` lists them (by
/// file name, or by file name without its extension); a run not listed is
/// an experiment of its own, named by its file
pub fn design(filenames: &[String], experiments: &[RunDesign]) -> Design {
    let stem = |name: &str| {
        let base = name.rsplit(['/', '\\']).next().unwrap_or(name);
        let lower = base.to_ascii_lowercase();
        for ext in [".mzml.gz", ".mzml", ".mgf.gz", ".mgf", ".raw", ".d", ".mzxml"] {
            if lower.ends_with(ext) {
                return base[..base.len() - ext.len()].to_string();
            }
        }
        base.to_string()
    };
    let mut samples: Vec<Sample> = Vec::new();
    let mut run_sample = Vec::with_capacity(filenames.len());
    for (run, file) in filenames.iter().enumerate() {
        let base = file.rsplit(['/', '\\']).next().unwrap_or(file);
        let entry = experiments
            .iter()
            .find(|d| d.file == *file || d.file == base)
            .or_else(|| experiments.iter().find(|d| stem(&d.file) == stem(file)));
        let (experiment, replicate) = match entry {
            Some(d) if !d.experiment.trim().is_empty() => (d.experiment.trim().to_string(), d.replicate),
            _ => (stem(file), None),
        };
        let name = match replicate {
            Some(r) => format!("{experiment}_{r}"),
            None => experiment.clone(),
        };
        let at = match samples.iter().position(|s| s.name == name) {
            Some(at) => at,
            None => {
                samples.push(Sample { name, experiment, replicate, runs: Vec::new() });
                samples.len() - 1
            }
        };
        samples[at].runs.push(run);
        run_sample.push(at);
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
fn solve(mut a: Vec<Vec<f64>>, mut b: Vec<f64>) -> Option<Vec<f64>> {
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
                RunDesign { file: "a1.raw".into(), experiment: "A".into(), replicate: Some(1) },
                RunDesign { file: "a2".into(), experiment: "A".into(), replicate: Some(1) },
                RunDesign { file: "b1.raw".into(), experiment: "B".into(), replicate: Some(1) },
            ],
        );
        let names: Vec<&str> = d.samples.iter().map(|s| s.name.as_str()).collect();
        assert_eq!(names, ["A_1", "B_1", "c"]);
        assert_eq!(d.run_sample, [0, 0, 1, 2]);
        assert_eq!(d.samples[0].runs, [0, 1]);
        assert_eq!(d.experiments, ["A", "B", "c"]);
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
