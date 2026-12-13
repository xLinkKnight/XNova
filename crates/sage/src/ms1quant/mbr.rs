//! Match-between-runs with a controlled FDR, after IonQuant (Yu, Haynes &
//! Nesvizhskii, Mol Cell Proteomics 2021; reimplemented from the paper):
//!
//! 1. Donors: for each acceptor run, the other runs ranked by how well they
//!    agree on the ions both detect (Spearman correlation of apex times, of
//!    log intensities and of 1/K0, each weighted by the share of ions they
//!    have in common); the `top_runs` best above `min_correlation`.
//! 2. Transfers: an ion the acceptor did not identify is looked for at the
//!    time its best donor saw it, shifted by the median shift of the ions
//!    both runs detect within `rt_tolerance` of it, in a window of twice
//!    their spread (likewise in 1/K0); with FAIMS, in the acceptor's MS1
//!    scans at the ion's compensation voltage only.
//! 3. Decoys: every transfer is also looked for at the same time and
//!    mobility but at an m/z 11 x 1.0005 higher, stepping down by 1.0005 to
//!    no less than 4 x 1.0005 until a peak is found.
//! 4. Scores: log intensity, the isotope envelope's KL divergence, the mass
//!    error, the time error and (with ion mobility) the mobility error,
//!    combined by an LDA trained on the acceptor's own identified ions put
//!    through the same transfer, against their decoys.
//! 5. Probability: a two-component mixture fitted by EM to the transfers'
//!    scores, the null component taken from their decoys; the ion-level FDR
//!    at a score is the mean (1 - p) of the transfers scoring higher. Then
//!    the peptide- and protein-level FDRs from each group's best transfer.

use super::trace::{Detected, Ms1Source, Query};
use super::{Analyte, Ion, Origin, RunFeature};
use crate::lfq::LfqSettings;
use crate::ml::retention_alignment::Alignment;
use rayon::prelude::*;
use std::collections::{BTreeMap, HashMap};

/// Ions two runs must share for their agreement to count
const MIN_SHARED: usize = 10;
/// Neighbours for a local alignment (fewer: the runs' global alignment)
const MIN_NEIGHBOURS: usize = 3;
/// Shared ions kept per pair of runs for local alignments
const MAX_SHARED: usize = 20_000;
/// The acceptor's own identifications put through a transfer, per run, to train the LDA
const MAX_TRAINING: usize = 5_000;
/// Smallest half-width of a transfer's time window (minutes) and mobility window (1/K0)
const MIN_HALF_RT: f32 = 0.05;
const MIN_HALF_MOBILITY: f32 = 0.01;
/// The m/z step of decoys, and how many steps above the ion they start and stop
const DECOY_STEP: f32 = 1.0005;
const DECOY_FIRST: u32 = 11;
const DECOY_LAST: u32 = 4;

/// What match-between-runs did
#[derive(Clone, Debug, Default)]
pub struct MbrSummary {
    /// Runs with at least one donor
    pub acceptors: usize,
    /// Transfers looked for, found (a peak in the window), and accepted
    pub tried: usize,
    pub found: usize,
    pub accepted: usize,
    /// Decoys found, and training pairs (identified ions put through a transfer)
    pub decoys: usize,
    pub training: usize,
    /// The mixture's share of right transfers among those found
    pub right_share: f32,
    /// LDA weights on the standardized scores
    pub weights: Vec<f64>,
}

/// One ion's peak in one run, as match-between-runs sees it
#[derive(Clone, Copy)]
struct Seen {
    rt: f32,
    log_intensity: f64,
    mobility: f32,
}

/// A transfer (or a training one) to look for
#[derive(Clone, Copy)]
struct Candidate {
    ion: usize,
    acceptor: usize,
    /// Expected apex time and its window; expected mobility and its window
    rt: f32,
    half_rt: f32,
    mobility: Option<(f32, f32)>,
    training: bool,
}

/// A candidate's peak and its decoy's
struct Traced {
    candidate: Candidate,
    target: Option<Detected>,
    decoy: Option<Detected>,
}

/// Match-between-runs for `ions`, each at its FAIMS voltage in `voltages`
/// (`None` without FAIMS)
#[allow(clippy::too_many_arguments)]
pub fn transfer(
    source: &Ms1Source,
    analytes: &[Analyte],
    ions: &mut [Ion],
    voltages: &[Option<f32>],
    n_files: usize,
    alignments: &[Alignment],
    settings: &LfqSettings,
    area: bool,
    groups: &super::RunGroups,
) -> MbrSummary {
    let mbr = &settings.mbr;
    let mut summary = MbrSummary::default();

    // every run's MS2 peaks
    let seen: Vec<Vec<Option<Seen>>> = (0..n_files)
        .map(|run| {
            ions.iter()
                .map(|ion| {
                    ion.runs[run].as_ref().filter(|f| f.origin == Origin::Ms2).map(|f| Seen {
                        rt: f.peak.apex_rt,
                        log_intensity: f.intensity.max(1.0).ln(),
                        mobility: f.peak.mobility,
                    })
                })
                .collect()
        })
        .collect();

    // donors of every acceptor, best first
    let pairs: Vec<(usize, usize)> = (0..n_files).flat_map(|a| (0..n_files).filter(move |&d| d != a).map(move |d| (a, d))).collect();
    let scores: HashMap<(usize, usize), f64> =
        pairs.par_iter().filter(|(a, d)| a < d).map(|&(a, d)| ((a, d), agreement(&seen[a], &seen[d]))).collect();
    let score = |a: usize, d: usize| scores.get(&(a.min(d), a.max(d))).copied().unwrap_or(0.0);
    let donors: Vec<Vec<usize>> = (0..n_files)
        .map(|a| {
            // fractions: only the same or adjacent ones (MaxQuant's rule)
            let mut ds: Vec<usize> = (0..n_files)
                .filter(|&d| d != a && groups.may_donate(a, d) && score(a, d) > 0.0 && score(a, d) >= mbr.min_correlation as f64)
                .collect();
            ds.sort_by(|&x, &y| score(a, y).total_cmp(&score(a, x)).then(x.cmp(&y)));
            ds.truncate(mbr.top_runs);
            ds
        })
        .collect();
    summary.acceptors = donors.iter().filter(|d| !d.is_empty()).count();

    // the ions each acceptor shares with each of its donors, by donor time
    let shared: HashMap<(usize, usize), Vec<(f32, f32, f32, f32, u32)>> = donors
        .iter()
        .enumerate()
        .flat_map(|(a, ds)| ds.iter().map(move |&d| (a, d)))
        .collect::<Vec<_>>()
        .into_par_iter()
        .map(|(a, d)| {
            let mut list: Vec<(f32, f32, f32, f32, u32)> = (0..ions.len())
                .filter_map(|i| match (seen[d][i], seen[a][i]) {
                    (Some(x), Some(y)) => Some((x.rt, y.rt, x.mobility, y.mobility, i as u32)),
                    _ => None,
                })
                .collect();
            list.sort_by(|x, y| x.0.total_cmp(&y.0));
            if list.len() > MAX_SHARED {
                let step = list.len().div_ceil(MAX_SHARED);
                list = list.into_iter().step_by(step).collect();
            }
            ((a, d), list)
        })
        .collect();

    // candidates: ions to transfer, and identified ones to train on
    let mut candidates: Vec<Candidate> = Vec::new();
    for (a, ds) in donors.iter().enumerate() {
        if ds.is_empty() {
            continue;
        }
        let mut training = Vec::new();
        for (i, ion) in ions.iter().enumerate() {
            let own = seen[a][i].is_some();
            if ion.identified[a] && !own {
                // identified here, but no peak: nothing to transfer
                continue;
            }
            let Some(&d) = ds.iter().find(|&&d| seen[d][i].is_some()) else { continue };
            let donor = seen[d][i].unwrap();
            let list = &shared[&(a, d)];
            let (rt, half_rt, mobility) = place(list, donor, i as u32, a, d, alignments, settings);
            let c = Candidate { ion: i, acceptor: a, rt, half_rt, mobility, training: own };
            if own {
                training.push(c);
            } else {
                candidates.push(c);
            }
        }
        if training.len() > MAX_TRAINING {
            let step = training.len().div_ceil(MAX_TRAINING);
            training = training.into_iter().step_by(step).collect();
        }
        candidates.extend(training);
    }

    // trace every candidate and its decoy (the first m/z step, from the
    // highest, with a peak), one acceptor run at a time: a raw run is read in
    // one pass for all its candidates and decoys
    let steps: Vec<u32> = (DECOY_LAST..=DECOY_FIRST).rev().collect();
    let per = 1 + steps.len();
    let mut by_acceptor: BTreeMap<usize, Vec<Candidate>> = BTreeMap::new();
    for c in &candidates {
        by_acceptor.entry(c.acceptor).or_default().push(*c);
    }
    let mut traced: Vec<Traced> = Vec::with_capacity(candidates.len());
    for cs in by_acceptor.values() {
        let queries: Vec<Query> = cs
            .iter()
            .flat_map(|c| {
                let ion = &ions[c.ion];
                let analyte = &analytes[ion.analyte];
                let q = Query {
                    file: c.acceptor,
                    mass: analyte.mass,
                    charge: ion.charge,
                    envelope: analyte.envelope,
                    apex_lo: c.rt - c.half_rt,
                    apex_hi: c.rt + c.half_rt,
                    margin: 1.0,
                    mobility: c.mobility,
                    anchor: None,
                    faims_cv: voltages[c.ion],
                };
                // an m/z shift of `step` x 1.0005, as a neutral mass
                std::iter::once(q).chain(
                    steps.iter().map(move |&step| Query { mass: analyte.mass + step as f32 * DECOY_STEP * ion.charge as f32, ..q }),
                )
            })
            .collect();
        let found = source.detect(&queries, settings);
        for (k, c) in cs.iter().enumerate() {
            let block = &found[k * per..(k + 1) * per];
            traced.push(Traced { candidate: *c, target: block[0], decoy: block[1..].iter().find_map(|d| *d) });
        }
    }

    let mobility = traced.iter().any(|t| t.candidate.mobility.is_some());
    let pick = |d: &Detected| if area { d.area } else { d.apex };
    let features = |c: &Candidate, d: &Detected| -> Vec<f64> {
        let mut x = vec![
            pick(d).max(1.0).log10(),
            d.kl.max(1e-9).log10().abs().sqrt(),
            (d.ppm.abs() as f64).sqrt(),
            ((d.apex_rt - c.rt).abs() as f64).sqrt(),
        ];
        if mobility {
            let expected = c.mobility.map_or(d.mobility, |(lo, hi)| (lo + hi) / 2.0);
            x.push(((d.mobility - expected).abs() as f64).sqrt());
        }
        x
    };

    // the LDA, trained on identified ions against their decoys
    let mut positives = Vec::new();
    let mut negatives = Vec::new();
    for t in traced.iter().filter(|t| t.candidate.training) {
        if let Some(d) = &t.target {
            positives.push(features(&t.candidate, d));
        }
        if let Some(d) = &t.decoy {
            negatives.push(features(&t.candidate, d));
        }
    }
    summary.training = positives.len();
    let lda = Lda::fit(&positives, &negatives);
    summary.weights = lda.weights.clone();

    // the transfers' scores and their decoys'
    let transfers: Vec<(&Traced, f64)> = traced
        .iter()
        .filter(|t| !t.candidate.training)
        .filter_map(|t| t.target.as_ref().map(|d| (t, lda.score(&features(&t.candidate, d)))))
        .collect();
    let decoys: Vec<f64> = traced
        .iter()
        .filter(|t| !t.candidate.training)
        .filter_map(|t| t.decoy.as_ref().map(|d| lda.score(&features(&t.candidate, d))))
        .collect();
    let trained: Vec<f64> = positives.iter().map(|x| lda.score(x)).collect();
    summary.tried = traced.iter().filter(|t| !t.candidate.training).count();
    summary.found = transfers.len();
    summary.decoys = decoys.len();

    let target_scores: Vec<f64> = transfers.iter().map(|(_, s)| *s).collect();
    let (probabilities, right_share) = mixture(&target_scores, &decoys, &trained);
    summary.right_share = right_share;
    let q = ion_fdr(&target_scores, &probabilities);

    // peptide- and protein-level FDR: each group's best transfer per acceptor run
    let mut keep: Vec<bool> = q.iter().map(|&q| q <= mbr.ion_fdr).collect();
    for (limit, group_of) in [
        (mbr.peptide_fdr, &(|i: usize| analytes[ions[i].analyte].peptide_group) as &dyn Fn(usize) -> u32),
        (mbr.protein_fdr, &(|i: usize| analytes[ions[i].analyte].protein_group) as &dyn Fn(usize) -> u32),
    ] {
        if limit >= 1.0 {
            continue;
        }
        let mut best: HashMap<(usize, u32), f32> = HashMap::new();
        for (k, (t, _)) in transfers.iter().enumerate().filter(|(k, _)| keep[*k]) {
            let key = (t.candidate.acceptor, group_of(t.candidate.ion));
            let p = probabilities[k];
            best.entry(key).and_modify(|b| *b = b.max(p)).or_insert(p);
        }
        let mut groups: Vec<((usize, u32), f32)> = best.into_iter().collect();
        groups.sort_by(|x, y| y.1.total_cmp(&x.1).then(x.0.cmp(&y.0)));
        let ps: Vec<f32> = groups.iter().map(|g| g.1).collect();
        let gq = ion_fdr(&ps.iter().map(|&p| p as f64).collect::<Vec<_>>(), &ps);
        let passing: std::collections::HashSet<(usize, u32)> =
            groups.iter().zip(&gq).filter(|(_, &q)| q <= limit).map(|(g, _)| g.0).collect();
        for (k, (t, _)) in transfers.iter().enumerate() {
            if keep[k] && !passing.contains(&(t.candidate.acceptor, group_of(t.candidate.ion))) {
                keep[k] = false;
            }
        }
    }

    for (k, (t, _)) in transfers.iter().enumerate() {
        if !keep[k] {
            continue;
        }
        let d = t.target.unwrap();
        let intensity = pick(&d);
        ions[t.candidate.ion].runs[t.candidate.acceptor] = Some(RunFeature {
            origin: Origin::Mbr,
            intensity,
            normalized: intensity,
            peak: d,
            probability: probabilities[k],
            q: q[k],
        });
        summary.accepted += 1;
    }
    summary
}

/// How well two runs agree on the ions both detect: the mean of the
/// Spearman correlations of apex times, log intensities and (when both
/// carry it) 1/K0, each weighted by the shared ions' share of all ions
fn agreement(a: &[Option<Seen>], d: &[Option<Seen>]) -> f64 {
    let mut both = Vec::new();
    let mut union = 0usize;
    for (x, y) in a.iter().zip(d) {
        match (x, y) {
            (Some(x), Some(y)) => {
                both.push((*x, *y));
                union += 1;
            }
            (Some(_), None) | (None, Some(_)) => union += 1,
            _ => {}
        }
    }
    if both.len() < MIN_SHARED || union == 0 {
        return 0.0;
    }
    let overlap = both.len() as f64 / union as f64;
    let rt = spearman(&both.iter().map(|(x, _)| x.rt as f64).collect::<Vec<_>>(), &both.iter().map(|(_, y)| y.rt as f64).collect::<Vec<_>>());
    let intensity = spearman(
        &both.iter().map(|(x, _)| x.log_intensity).collect::<Vec<_>>(),
        &both.iter().map(|(_, y)| y.log_intensity).collect::<Vec<_>>(),
    );
    let mut parts = vec![overlap * rt, overlap * intensity];
    if both.iter().all(|(x, y)| x.mobility > 0.0 && y.mobility > 0.0) {
        let im = spearman(
            &both.iter().map(|(x, _)| x.mobility as f64).collect::<Vec<_>>(),
            &both.iter().map(|(_, y)| y.mobility as f64).collect::<Vec<_>>(),
        );
        parts.push(overlap * im);
    }
    parts.iter().sum::<f64>() / parts.len() as f64
}

/// Where a donor's ion should be in the acceptor: the median shift of the
/// shared ions within `rt_tolerance` of it (the ion itself left out), in a
/// window of twice their spread; the runs' global alignment with fewer
/// neighbours. Likewise in ion mobility, with the shared ions within
/// `mobility_tolerance` of it.
fn place(
    shared: &[(f32, f32, f32, f32, u32)],
    donor: Seen,
    ion: u32,
    acceptor: usize,
    donor_run: usize,
    alignments: &[Alignment],
    settings: &LfqSettings,
) -> (f32, f32, Option<(f32, f32)>) {
    let tau = settings.mbr.rt_tolerance;
    let lo = shared.partition_point(|x| x.0 < donor.rt - tau);
    let hi = shared.partition_point(|x| x.0 <= donor.rt + tau);
    let neighbours: Vec<&(f32, f32, f32, f32, u32)> = shared[lo..hi].iter().filter(|x| x.4 != ion).collect();

    let (rt, half_rt) = if neighbours.len() >= MIN_NEIGHBOURS {
        let mut shifts: Vec<f32> = neighbours.iter().map(|x| x.1 - x.0).collect();
        let (m, spread) = median_spread(&mut shifts);
        (donor.rt + m, (2.0 * spread).clamp(MIN_HALF_RT, tau.max(MIN_HALF_RT)))
    } else {
        let aligned = alignments.get(donor_run).map(|a| a.transform(donor.rt));
        let rt = match (aligned, alignments.get(acceptor)) {
            (Some(x), Some(a)) => a.inverse(x),
            _ => donor.rt,
        };
        (rt, (tau / 2.0).max(MIN_HALF_RT))
    };

    let mobility = (donor.mobility > 0.0).then(|| {
        let im_tol = settings.mbr.mobility_tolerance;
        let mut shifts: Vec<f32> = neighbours
            .iter()
            .filter(|x| x.2 > 0.0 && x.3 > 0.0 && (x.2 - donor.mobility).abs() <= im_tol)
            .map(|x| x.3 - x.2)
            .collect();
        let (m, half) = if shifts.len() >= MIN_NEIGHBOURS {
            let (m, spread) = median_spread(&mut shifts);
            (m, (2.0 * spread).clamp(MIN_HALF_MOBILITY, im_tol.max(MIN_HALF_MOBILITY)))
        } else {
            (0.0, (im_tol / 2.0).max(MIN_HALF_MOBILITY))
        };
        (donor.mobility + m - half, donor.mobility + m + half)
    });
    (rt, half_rt, mobility)
}

/// Median, and the median absolute deviation scaled to a standard deviation
fn median_spread(x: &mut [f32]) -> (f32, f32) {
    let m = median(x);
    let mut dev: Vec<f32> = x.iter().map(|v| (v - m).abs()).collect();
    (m, 1.4826 * median(&mut dev))
}

fn median(x: &mut [f32]) -> f32 {
    if x.is_empty() {
        return 0.0;
    }
    x.sort_by(f32::total_cmp);
    let n = x.len();
    if n % 2 == 1 {
        x[n / 2]
    } else {
        (x[n / 2 - 1] + x[n / 2]) / 2.0
    }
}

/// Spearman rank correlation (average ranks for ties); 0 when undefined
pub fn spearman(x: &[f64], y: &[f64]) -> f64 {
    super::trace::pearson(&ranks(x), &ranks(y)).unwrap_or(0.0)
}

fn ranks(x: &[f64]) -> Vec<f64> {
    let mut order: Vec<usize> = (0..x.len()).collect();
    order.sort_by(|&a, &b| x[a].total_cmp(&x[b]));
    let mut r = vec![0.0; x.len()];
    let mut i = 0;
    while i < order.len() {
        let mut j = i;
        while j + 1 < order.len() && x[order[j + 1]] == x[order[i]] {
            j += 1;
        }
        let rank = (i + j) as f64 / 2.0 + 1.0;
        for k in i..=j {
            r[order[k]] = rank;
        }
        i = j + 1;
    }
    r
}

/// Fisher's linear discriminant on standardized scores
pub struct Lda {
    mean: Vec<f64>,
    scale: Vec<f64>,
    pub weights: Vec<f64>,
}

impl Lda {
    /// Fit on positives against negatives; with too few of either, fixed
    /// weights: more intensity, a closer envelope, smaller errors
    pub fn fit(positives: &[Vec<f64>], negatives: &[Vec<f64>]) -> Self {
        let dims = positives.first().or(negatives.first()).map_or(0, Vec::len);
        let all: Vec<&Vec<f64>> = positives.iter().chain(negatives).collect();
        let n = all.len().max(1) as f64;
        let mean: Vec<f64> = (0..dims).map(|k| all.iter().map(|x| x[k]).sum::<f64>() / n).collect();
        let scale: Vec<f64> = (0..dims)
            .map(|k| {
                let var = all.iter().map(|x| (x[k] - mean[k]).powi(2)).sum::<f64>() / n;
                if var > 1e-12 {
                    var.sqrt()
                } else {
                    1.0
                }
            })
            .collect();
        let fixed = |dims: usize| (0..dims).map(|k| if k < 2 { 1.0 } else { -1.0 }).collect::<Vec<f64>>();
        if positives.len() < 30 || negatives.len() < 30 {
            return Self { mean, scale, weights: fixed(dims) };
        }
        let standard = |x: &Vec<f64>| -> Vec<f64> { (0..dims).map(|k| (x[k] - mean[k]) / scale[k]).collect() };
        let p: Vec<Vec<f64>> = positives.iter().map(standard).collect();
        let q: Vec<Vec<f64>> = negatives.iter().map(standard).collect();
        let centre = |v: &[Vec<f64>]| -> Vec<f64> { (0..dims).map(|k| v.iter().map(|x| x[k]).sum::<f64>() / v.len() as f64).collect() };
        let (mp, mq) = (centre(&p), centre(&q));
        // pooled within-class covariance, with a small ridge
        let mut cov = vec![vec![0.0; dims]; dims];
        for (v, m) in [(&p, &mp), (&q, &mq)] {
            for x in v.iter() {
                for i in 0..dims {
                    for j in 0..dims {
                        cov[i][j] += (x[i] - m[i]) * (x[j] - m[j]);
                    }
                }
            }
        }
        let total = (p.len() + q.len()) as f64;
        for (i, row) in cov.iter_mut().enumerate() {
            for value in row.iter_mut() {
                *value /= total;
            }
            row[i] += 1e-3;
        }
        let diff: Vec<f64> = (0..dims).map(|k| mp[k] - mq[k]).collect();
        let weights = solve(cov, diff).unwrap_or_else(|| fixed(dims));
        Self { mean, scale, weights }
    }

    pub fn score(&self, x: &[f64]) -> f64 {
        x.iter().enumerate().map(|(k, v)| (v - self.mean[k]) / self.scale[k] * self.weights[k]).sum()
    }
}

/// Solve `a x = b` by Gaussian elimination with partial pivoting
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

/// Each transfer's probability of being right, from a two-component mixture
/// of its score: the null is a normal fitted to the decoys, the right
/// transfers a normal fitted by EM (starting from the identified ions put
/// through a transfer, `trained`). Probabilities rise with the score
/// (pool-adjacent-violators). Returns them and the right transfers' share.
/// With fewer than 30 decoys or transfers: target-decoy counting instead.
pub fn mixture(targets: &[f64], decoys: &[f64], trained: &[f64]) -> (Vec<f32>, f32) {
    if targets.is_empty() {
        return (Vec::new(), 0.0);
    }
    if decoys.len() < 30 || targets.len() < 30 {
        return counting(targets, decoys);
    }
    let (m0, s0) = mean_sd(decoys);
    let (mut m1, mut s1) = if trained.len() >= 30 { mean_sd(trained) } else { (m0 + 2.0 * s0, s0) };
    let floor = (0.05 * s0).max(1e-6);
    s1 = s1.max(floor);
    let mut share = 0.5;
    let mut r = vec![0.0; targets.len()];
    for _ in 0..200 {
        for (i, &x) in targets.iter().enumerate() {
            let f1 = share * normal(x, m1, s1);
            let f0 = (1.0 - share) * normal(x, m0, s0);
            r[i] = if f1 + f0 > 0.0 { f1 / (f1 + f0) } else if x > m0 { 1.0 } else { 0.0 };
        }
        let w: f64 = r.iter().sum();
        if w <= 1e-9 {
            break;
        }
        let new_share = w / targets.len() as f64;
        let new_m1 = r.iter().zip(targets).map(|(r, x)| r * x).sum::<f64>() / w;
        let new_s1 = (r.iter().zip(targets).map(|(r, x)| r * (x - new_m1).powi(2)).sum::<f64>() / w).sqrt().max(floor);
        let converged = (new_share - share).abs() < 1e-6 && (new_m1 - m1).abs() < 1e-6 && (new_s1 - s1).abs() < 1e-6;
        share = new_share;
        m1 = new_m1;
        s1 = new_s1;
        if converged {
            break;
        }
    }
    // the right component must sit above the null; otherwise nothing is right
    if m1 <= m0 {
        return (vec![0.0; targets.len()], 0.0);
    }
    (monotone(targets, &r), share as f32)
}

/// Target-decoy counting: (decoys at or above + 1) / targets at or above, as 1 - p
fn counting(targets: &[f64], decoys: &[f64]) -> (Vec<f32>, f32) {
    let mut sorted_decoys = decoys.to_vec();
    sorted_decoys.sort_by(f64::total_cmp);
    let mut sorted_targets = targets.to_vec();
    sorted_targets.sort_by(f64::total_cmp);
    let p: Vec<f64> = targets
        .iter()
        .map(|&x| {
            let d = sorted_decoys.len() - sorted_decoys.partition_point(|&y| y < x);
            let t = sorted_targets.len() - sorted_targets.partition_point(|&y| y < x);
            1.0 - ((d as f64 + 1.0) / t.max(1) as f64).min(1.0)
        })
        .collect();
    let share = p.iter().sum::<f64>() / p.len() as f64;
    (monotone(targets, &p), share as f32)
}

/// Probabilities made non-decreasing in the score (pool adjacent violators)
fn monotone(scores: &[f64], p: &[f64]) -> Vec<f32> {
    let mut order: Vec<usize> = (0..scores.len()).collect();
    order.sort_by(|&a, &b| scores[a].total_cmp(&scores[b]));
    // blocks of (sum, count)
    let mut blocks: Vec<(f64, usize)> = Vec::new();
    for &i in &order {
        blocks.push((p[i], 1));
        while blocks.len() > 1 {
            let (s2, n2) = blocks[blocks.len() - 1];
            let (s1, n1) = blocks[blocks.len() - 2];
            if s1 / n1 as f64 > s2 / n2 as f64 {
                blocks.pop();
                blocks.pop();
                blocks.push((s1 + s2, n1 + n2));
            } else {
                break;
            }
        }
    }
    let mut out = vec![0.0f32; scores.len()];
    let mut k = 0;
    for (sum, count) in blocks {
        let value = (sum / count as f64) as f32;
        for _ in 0..count {
            out[order[k]] = value;
            k += 1;
        }
    }
    out
}

/// The FDR of each item when everything scoring as high or higher is
/// accepted: the mean (1 - p) of those, made monotone (a q-value)
pub fn ion_fdr(scores: &[f64], probabilities: &[f32]) -> Vec<f32> {
    let mut order: Vec<usize> = (0..scores.len()).collect();
    order.sort_by(|&a, &b| scores[b].total_cmp(&scores[a]));
    let mut fdr = vec![1.0f32; scores.len()];
    let mut errors = 0.0f64;
    for (k, &i) in order.iter().enumerate() {
        errors += 1.0 - probabilities[i] as f64;
        fdr[i] = (errors / (k + 1) as f64) as f32;
    }
    // q-value: the lowest FDR at this score or below it
    let mut best = 1.0f32;
    for &i in order.iter().rev() {
        best = best.min(fdr[i]);
        fdr[i] = best;
    }
    fdr
}

fn mean_sd(x: &[f64]) -> (f64, f64) {
    let n = x.len() as f64;
    let m = x.iter().sum::<f64>() / n;
    let v = x.iter().map(|v| (v - m).powi(2)).sum::<f64>() / n;
    (m, v.sqrt().max(1e-6))
}

fn normal(x: f64, m: f64, s: f64) -> f64 {
    (-(x - m).powi(2) / (2.0 * s * s)).exp() / (s * (2.0 * std::f64::consts::PI).sqrt())
}

#[cfg(test)]
mod tests {
    use super::super::trace::tests::ms1;
    use super::super::trace::ISOTOPES;
    use super::super::{quantify, Analyte, Identification, Origin};
    use super::*;
    use crate::mass::{NEUTRON, PROTON};

    const ENVELOPE: [f32; ISOTOPES] = [1.0, 0.6, 0.25];

    #[test]
    fn spearman_and_ranks() {
        assert!((spearman(&[1.0, 2.0, 3.0, 4.0], &[10.0, 20.0, 30.0, 40.0]) - 1.0).abs() < 1e-12);
        assert!((spearman(&[1.0, 2.0, 3.0, 4.0], &[4.0, 3.0, 2.0, 1.0]) + 1.0).abs() < 1e-12);
        assert_eq!(ranks(&[5.0, 1.0, 5.0]), vec![2.5, 1.0, 2.5]);
    }

    #[test]
    fn lda_separates_shifted_classes() {
        let positives: Vec<Vec<f64>> = (0..100).map(|i| vec![2.0 + (i % 7) as f64 * 0.1, (i % 5) as f64 * 0.1]).collect();
        let negatives: Vec<Vec<f64>> = (0..100).map(|i| vec![(i % 7) as f64 * 0.1, (i % 5) as f64 * 0.1]).collect();
        let lda = Lda::fit(&positives, &negatives);
        let p = positives.iter().map(|x| lda.score(x)).fold(f64::INFINITY, f64::min);
        let q = negatives.iter().map(|x| lda.score(x)).fold(f64::NEG_INFINITY, f64::max);
        assert!(p > q, "{p} {q}");
    }

    #[test]
    fn mixture_gives_high_probabilities_to_high_scores() {
        // decoys around 0, half the targets right (around 5), half wrong (around 0)
        let decoys: Vec<f64> = (0..200).map(|i| (i % 20) as f64 / 10.0 - 1.0).collect();
        let mut targets: Vec<f64> = (0..100).map(|i| 5.0 + (i % 20) as f64 / 10.0 - 1.0).collect();
        targets.extend((0..100).map(|i| (i % 20) as f64 / 10.0 - 1.0));
        let (p, share) = mixture(&targets, &decoys, &targets[..100]);
        assert!((share - 0.5).abs() < 0.1, "{share}");
        assert!(p[..100].iter().all(|&p| p > 0.9), "{:?}", &p[..5]);
        assert!(p[100..].iter().all(|&p| p < 0.1), "{:?}", &p[100..105]);
        let q = ion_fdr(&targets, &p);
        assert!(q[..100].iter().all(|&q| q < 0.05));
        // monotone: a lower score never has a lower q-value
        let mut pairs: Vec<(f64, f32)> = targets.iter().copied().zip(q.iter().copied()).collect();
        pairs.sort_by(|a, b| b.0.total_cmp(&a.0));
        assert!(pairs.windows(2).all(|w| w[0].1 <= w[1].1 + 1e-6));
    }

    #[test]
    fn counting_fallback_and_monotone_probabilities() {
        let (p, _) = mixture(&[3.0, 2.0, 1.0], &[0.5], &[]);
        assert!(p[0] >= p[1] && p[1] >= p[2]);
        assert_eq!(monotone(&[1.0, 2.0, 3.0], &[0.9, 0.1, 0.5]), vec![0.5, 0.5, 0.5]);
    }

    /// Two runs of 120 ions, run 1 eluting 0.3 min later and identifying
    /// only the even ones; every fifth odd ion is absent from run 1. Each ion
    /// has an interfering peak 7 x 1.0005 Th above it with another isotope
    /// pattern, which the decoys find. Match-between-runs transfers the odd
    /// ions present in run 1, at their shifted times, and none of the absent.
    #[test]
    fn missing_identifications_are_transferred_and_absent_ions_are_not() {
        let n_ions = 120;
        let mass = |i: usize| 800.0 + i as f32 * 7.31;
        let apex = |i: usize| 0.5 + i as f32 * 0.075;
        let absent = |i: usize| i % 10 == 1;
        let mut spectra = Vec::new();
        for (file, shift) in [(0usize, 0.0f32), (1, 0.3)] {
            for k in 0..500 {
                let rt = k as f32 * 0.02;
                let mut peaks = vec![(250.0 + k as f32 * 0.001, 1000.0)];
                for i in 0..n_ions {
                    let g = (-(rt - apex(i) - shift).powi(2) / (2.0 * 0.05f32.powi(2))).exp();
                    if g < 1e-3 {
                        continue;
                    }
                    let mz = mass(i) / 2.0 + PROTON;
                    if !(file == 1 && absent(i)) {
                        for (iso, &e) in ENVELOPE.iter().enumerate() {
                            peaks.push((mz + iso as f32 * NEUTRON / 2.0, 1e6 * g * e));
                        }
                    }
                    // the interference: another charge-2 pattern, 7 x 1.0005 Th higher
                    for (iso, &e) in [1.0f32, 0.15, 0.02].iter().enumerate() {
                        peaks.push((mz + 7.0 * 1.0005 + iso as f32 * NEUTRON / 2.0, 3e5 * g * e));
                    }
                }
                spectra.push(ms1(file, rt, &peaks));
            }
        }
        let analytes: Vec<Analyte> =
            (0..n_ions).map(|i| Analyte { mass: mass(i), envelope: ENVELOPE, peptide_group: i as u32, protein_group: 0 }).collect();
        let mut ids = Vec::new();
        for i in 0..n_ions {
            ids.push(Identification { analyte: i, charge: 2, file_id: 0, rt: apex(i), mobility: 0.0, faims_cv: None });
            if i % 2 == 0 {
                ids.push(Identification { analyte: i, charge: 2, file_id: 1, rt: apex(i) + 0.3, mobility: 0.0, faims_cv: None });
            }
        }
        let alignments = [Alignment::identity(0, 10.0), Alignment::identity(1, 10.0)];
        let settings = LfqSettings { ppm_tolerance: 10.0, normalize: false, ..Default::default() };
        let q = quantify(&analytes, &ids, &super::super::Ms1Source::new(&spectra, 2), 2, &alignments, &settings, &super::super::RunGroups::none(2));
        let mbr = q.summary.mbr.as_ref().unwrap();
        assert_eq!(mbr.acceptors, 2);
        assert!(mbr.decoys >= 30 && mbr.training >= 30, "{mbr:?}");
        let by_analyte = |a: usize| q.ions.iter().find(|ion| ion.analyte == a).unwrap();
        let mut transferred = 0;
        for i in (1..n_ions).step_by(2) {
            let run1 = &by_analyte(i).runs[1];
            if absent(i) {
                assert!(run1.is_none(), "ion {i} is not in run 1: {run1:?}");
            } else if let Some(f) = run1 {
                assert_eq!(f.origin, Origin::Mbr);
                assert!((f.peak.apex_rt - (apex(i) + 0.3)).abs() < 0.03, "ion {i}: {:?}", f.peak);
                assert!(f.q <= 0.01 && f.probability > 0.5);
                transferred += 1;
            }
        }
        // nearly all of the 48 present odd ions
        assert!(transferred >= 44, "{transferred} transferred; {mbr:?}");
        // run 0 identified everything: nothing is transferred into it
        assert!(q.ions.iter().all(|ion| ion.runs[0].as_ref().is_none_or(|f| f.origin == Origin::Ms2)));
    }

    /// The runs of the test above on a FAIMS instrument: MS1 scans alternate
    /// between -40 and -60 V, every ion passes at -40 V and is identified
    /// there, but in run 1 every fifth odd ion passes at -60 V instead. The
    /// odd ions are transferred into run 1 at -40 V; those at -60 V there
    /// are not, though their m/z and time are right
    #[test]
    fn faims_transfers_stay_within_a_voltage() {
        let n_ions = 120;
        let mass = |i: usize| 800.0 + i as f32 * 7.31;
        let apex = |i: usize| 0.5 + i as f32 * 0.075;
        let elsewhere = |i: usize| i % 10 == 1;
        let mut spectra = Vec::new();
        for (file, shift) in [(0usize, 0.0f32), (1, 0.3)] {
            for k in 0..1000 {
                let rt = k as f32 * 0.01;
                let cv = if k % 2 == 0 { -40.0 } else { -60.0 };
                let mut peaks = vec![(250.0 + k as f32 * 0.001, 1000.0)];
                for i in 0..n_ions {
                    let g = (-(rt - apex(i) - shift).powi(2) / (2.0 * 0.05f32.powi(2))).exp();
                    if g < 1e-3 {
                        continue;
                    }
                    let mz = mass(i) / 2.0 + PROTON;
                    let passes = if file == 1 && elsewhere(i) { -60.0 } else { -40.0 };
                    if cv == passes {
                        for (iso, &e) in ENVELOPE.iter().enumerate() {
                            peaks.push((mz + iso as f32 * NEUTRON / 2.0, 1e6 * g * e));
                        }
                    }
                    // the interference of the test above, at both voltages
                    for (iso, &e) in [1.0f32, 0.15, 0.02].iter().enumerate() {
                        peaks.push((mz + 7.0 * 1.0005 + iso as f32 * NEUTRON / 2.0, 3e5 * g * e));
                    }
                }
                let mut s = ms1(file, rt, &peaks);
                s.faims_cv = Some(cv);
                spectra.push(s);
            }
        }
        let analytes: Vec<Analyte> =
            (0..n_ions).map(|i| Analyte { mass: mass(i), envelope: ENVELOPE, peptide_group: i as u32, protein_group: 0 }).collect();
        let mut ids = Vec::new();
        for i in 0..n_ions {
            ids.push(Identification { analyte: i, charge: 2, file_id: 0, rt: apex(i), mobility: 0.0, faims_cv: Some(-40.0) });
            if i % 2 == 0 {
                ids.push(Identification { analyte: i, charge: 2, file_id: 1, rt: apex(i) + 0.3, mobility: 0.0, faims_cv: Some(-40.0) });
            }
        }
        let alignments = [Alignment::identity(0, 10.0), Alignment::identity(1, 10.0)];
        let settings = LfqSettings { ppm_tolerance: 10.0, normalize: false, ..Default::default() };
        let q = quantify(&analytes, &ids, &super::super::Ms1Source::new(&spectra, 2), 2, &alignments, &settings, &super::super::RunGroups::none(2));
        let mbr = q.summary.mbr.as_ref().unwrap();
        assert!(mbr.decoys >= 30 && mbr.training >= 30, "{mbr:?}");
        let by_analyte = |a: usize| q.ions.iter().find(|ion| ion.analyte == a).unwrap();
        let mut transferred = 0;
        for i in (1..n_ions).step_by(2) {
            let run1 = &by_analyte(i).runs[1];
            if elsewhere(i) {
                assert!(run1.is_none(), "ion {i} is at -60 V in run 1: {run1:?}");
            } else if let Some(f) = run1 {
                assert_eq!(f.origin, Origin::Mbr);
                assert!((f.peak.apex_rt - (apex(i) + 0.3)).abs() < 0.03, "ion {i}: {:?}", f.peak);
                transferred += 1;
            }
        }
        assert!(transferred >= 44, "{transferred} transferred; {mbr:?}");
        assert_eq!(q.summary.faims.as_ref().unwrap().voltages, vec![-60.0, -40.0]);
    }
}
