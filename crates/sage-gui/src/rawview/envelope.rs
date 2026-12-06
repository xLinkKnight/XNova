//! The theoretical isotope envelope of a precursor from its mass alone
//! (averagine: Senko et al., J Am Soc Mass Spectrom 1995): drawn over the
//! precursor's MS1 peaks, so isotope errors and co-isolated ions show.

/// Averagine: mass of the average residue and its atoms
const AVERAGINE_MASS: f64 = 111.1254;
const AVERAGINE: [(f64, &[f64]); 5] = [
    // C, H, N, O, S: atoms per residue and isotope abundances (+0, +1, +2, ...)
    (4.9384, &[0.9893, 0.0107]),
    (7.7583, &[0.999_885, 0.000_115]),
    (1.3577, &[0.996_36, 0.003_64]),
    (1.4773, &[0.997_57, 0.000_38, 0.002_05]),
    (0.0417, &[0.9499, 0.0075, 0.0425, 0.0, 0.0001]),
];

fn multiply(a: &[f64], b: &[f64], n: usize) -> Vec<f64> {
    let mut out = vec![0.0; n];
    for (i, &x) in a.iter().enumerate().take(n) {
        for (j, &y) in b.iter().enumerate() {
            if i + j < n {
                out[i + j] += x * y;
            }
        }
    }
    out
}

fn power(base: &[f64], mut exponent: u64, n: usize) -> Vec<f64> {
    let mut result = vec![0.0; n];
    result[0] = 1.0;
    let mut square = base.to_vec();
    square.resize(n, 0.0);
    while exponent > 0 {
        if exponent & 1 == 1 {
            result = multiply(&result, &square, n);
        }
        square = multiply(&square, &square, n);
        exponent >>= 1;
    }
    result
}

/// Relative abundances of M+0 .. M+(n-1) of a peptide of `mass` (Da), the
/// largest 1
pub fn averagine(mass: f64, n: usize) -> Vec<f64> {
    let n = n.max(1);
    let residues = (mass / AVERAGINE_MASS).max(0.0);
    let mut out = vec![0.0; n];
    out[0] = 1.0;
    for (atoms, abundances) in AVERAGINE {
        let count = (atoms * residues).round() as u64;
        out = multiply(&out, &power(abundances, count, n), n);
    }
    let top = out.iter().cloned().fold(0.0, f64::max);
    if top > 0.0 {
        out.iter_mut().for_each(|v| *v /= top);
    }
    out
}

#[cfg(test)]
mod test {
    use super::*;

    #[test]
    fn known_shapes() {
        // 1 kDa: M+1 is about half of M+0; 2.5 kDa: M+1 the largest;
        // 5 kDa: M+2 and M+3 about equal, M+0 about a quarter
        let small = averagine(1000.0, 6);
        assert_eq!(small[0], 1.0);
        assert!((small[1] - 0.55).abs() < 0.05, "{small:?}");
        let mid = averagine(2500.0, 6);
        assert_eq!(mid[1], 1.0, "{mid:?}");
        assert!(mid[0] > 0.7 && mid[0] < 0.85, "{mid:?}");
        let big = averagine(5000.0, 8);
        assert!(big[2] > 0.95 && big[3] > 0.95, "{big:?}");
        assert!((big[0] - 0.26).abs() < 0.03, "{big:?}");
        assert_eq!(averagine(0.0, 3), vec![1.0, 0.0, 0.0]);
    }
}
