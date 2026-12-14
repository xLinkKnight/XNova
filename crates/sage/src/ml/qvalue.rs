use crate::scoring::Feature;

/// Assign q_values in place to a set of PSMs, returning the number of target
/// PSMs with q <= 0.01: the rows of `results.sage.tsv` with `label` 1 and
/// `spectrum_q` <= 0.01. The decoys at q <= 0.01 keep their q-values but are
/// not counted (up to v2.8.0 they were, so the log's "discovered N target
/// peptide-spectrum matches" was the table's targets plus those decoys).
///
/// # Invariants
/// * `scores` must be sorted in descending order (e.g. best PSM is first)
pub fn spectrum_q_value(scores: &mut [Feature]) -> usize {
    // FDR Calculation:
    // * Sort by score, descending
    // * Estimate FDR
    // * Calculate q-value

    let mut decoy = 1;
    let mut target = 0;

    for score in scores.iter_mut() {
        match score.label == -1 {
            true => decoy += 1,
            false => target += 1,
        }
        score.spectrum_q = decoy as f32 / target as f32;
    }

    // Reverse slice, and calculate the cumulative minimum
    let mut q_min = 1.0f32;
    let mut passing = 0;
    for score in scores.iter_mut().rev() {
        q_min = q_min.min(score.spectrum_q);
        score.spectrum_q = q_min;
        // a target as the estimate above counts them: any label but -1
        if q_min <= 0.01 && score.label != -1 {
            passing += 1;
        }
    }
    passing
}

#[cfg(test)]
mod tests {
    use super::*;

    fn psms(labels: &[(i32, usize)]) -> Vec<Feature> {
        labels
            .iter()
            .flat_map(|&(label, n)| std::iter::repeat(label).take(n))
            .map(|label| Feature { label, rank: 1, ..Default::default() })
            .collect()
    }

    /// The count is of the targets at q <= 0.01, as the results table holds
    /// them; the decoys that pass keep their q-values but are not counted
    #[test]
    fn counts_targets_only() {
        // best first: 200 targets, a decoy, 200 targets, a decoy, 50 targets,
        // 10 decoys, 20 targets
        let mut f = psms(&[(1, 200), (-1, 1), (1, 200), (-1, 1), (1, 50), (-1, 10), (1, 20)]);
        let passing = spectrum_q_value(&mut f);

        // the q-values, as before: (decoys + 1) / targets, then the minimum
        // of everything worse
        let close = |a: f32, b: f32| (a - b).abs() < 1e-6;
        assert!(close(f[0].spectrum_q, 1.0 / 200.0), "{}", f[0].spectrum_q);
        assert!(close(f[200].spectrum_q, 1.0 / 200.0), "decoy 1 takes the targets' 2/400 after it");
        assert!(close(f[401].spectrum_q, 3.0 / 450.0), "decoy 2");
        assert!(close(f[452].spectrum_q, 4.0 / 450.0), "the first of the 10 decoys passes");
        assert!(close(f[453].spectrum_q, 5.0 / 450.0), "the second does not");
        assert!(close(f[481].spectrum_q, 13.0 / 470.0), "the last target");

        // three decoys pass with the first 450 targets; the count is the targets
        let decoys = f.iter().filter(|x| x.label == -1 && x.spectrum_q <= 0.01).count();
        let targets = f.iter().filter(|x| x.label == 1 && x.spectrum_q <= 0.01).count();
        assert_eq!((targets, decoys), (450, 3));
        assert_eq!(passing, 450, "up to v2.8.0: 453, the targets and decoys together");
    }

    /// A decoy first (q = 2 / 0) and nothing passing
    #[test]
    fn nothing_passes() {
        let mut f = psms(&[(-1, 1), (1, 10), (-1, 5)]);
        assert_eq!(spectrum_q_value(&mut f), 0);
        assert!(f.iter().all(|x| x.spectrum_q > 0.01 && x.spectrum_q <= 1.0));
    }
}
