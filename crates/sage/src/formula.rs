//! Elemental formulas, their masses and their isotope envelopes, written as
//! IonQuant's `--formula` writes them (`C(2)H(2)O;HO(3)P;2H(4)C(2)`) or as
//! Unimod does (`H(2) C(2) O`, `C(-6) 13C(6) N(-2) 15N(2)`, `Hex HexNAc(2)`):
//! elements, labelled isotopes (`2H`, `13C`, `15N`, `18O`) and Unimod's
//! bricks (`Hex`, `HexNAc`, `NeuAc`...), each with its count in parentheses
//! unless it is 1.
//!
//! For label-free quantification every peptide's isotope envelope comes from
//! its residues and modifications ([`ModFormulas`]). A modification takes the
//! formula closest to its mass, within [`MATCH_DA`]: first among the formulas
//! given (`lfq_settings.formula`, IonQuant's Formula), then those sage-gui
//! writes from Unimod for the search's modifications
//! (`lfq_settings.unimod_formulas`), then XNova's common modifications
//! ([`COMMON`]); without one, averagine of its mass.
//!
//! Envelopes are exact for whole atom counts: the product over elements of
//! `(1 + R(x))^n`, `R` an element's heavier isotopes relative to its
//! monoisotopic one (IUPAC abundances), computed as `exp(sum n ln(1 + R(x)))`
//! up to the last isotope wanted; averagine's fractional counts take the same
//! series. Labelled isotopes add mass but no isotope peaks. For an element
//! whose monoisotopic mass in Unimod is not its lightest isotope (Se, Fe,
//! Mo...), the envelope starts at that isotope and the lighter ones are left
//! out.

use crate::modification::{ModId, Modifications};
use crate::peptide::Peptide;
use std::fmt;
use std::sync::OnceLock;

/// A formula matches a modification within this many Da of its mass
pub const MATCH_DA: f64 = 0.01;

/// An element or labelled isotope
struct Atom {
    symbol: &'static str,
    /// Monoisotopic mass (Unimod's)
    mono: f64,
    /// Heavier isotopes: (nominal mass difference, abundance relative to the
    /// monoisotopic isotope's)
    heavier: &'static [(usize, f64)],
}

/// Unimod's elements and labelled isotopes
const ATOMS: [Atom; 40] = [
    Atom { symbol: "H", mono: 1.007825035, heavier: &[(1, 1.15013e-4)] },
    Atom { symbol: "2H", mono: 2.014101779, heavier: &[] },
    Atom { symbol: "Li", mono: 7.016003, heavier: &[] },
    Atom { symbol: "B", mono: 11.0093055, heavier: &[] },
    Atom { symbol: "C", mono: 12.0, heavier: &[(1, 0.010815728)] },
    Atom { symbol: "13C", mono: 13.00335483, heavier: &[] },
    Atom { symbol: "N", mono: 14.003074, heavier: &[(1, 0.003653298)] },
    Atom { symbol: "15N", mono: 15.00010897, heavier: &[] },
    Atom { symbol: "O", mono: 15.99491463, heavier: &[(1, 3.80926e-4), (2, 0.002054994)] },
    Atom { symbol: "18O", mono: 17.9991603, heavier: &[] },
    Atom { symbol: "F", mono: 18.99840322, heavier: &[] },
    Atom { symbol: "Na", mono: 22.9897677, heavier: &[] },
    Atom { symbol: "Mg", mono: 23.9850423, heavier: &[(1, 0.126598), (2, 0.139385)] },
    Atom { symbol: "Al", mono: 26.9815386, heavier: &[] },
    Atom { symbol: "Si", mono: 27.9769271, heavier: &[(1, 0.050801), (2, 0.033527)] },
    Atom { symbol: "P", mono: 30.973762, heavier: &[] },
    Atom { symbol: "S", mono: 31.9720707, heavier: &[(1, 0.0078956), (2, 0.0447416), (4, 1.05274e-4)] },
    Atom { symbol: "Cl", mono: 34.96885272, heavier: &[(2, 0.319958)] },
    Atom { symbol: "K", mono: 38.9637074, heavier: &[(1, 1.25458e-4), (2, 0.0721675)] },
    Atom { symbol: "Ca", mono: 39.9625906, heavier: &[(2, 0.00667416), (3, 0.0013926), (4, 0.0215182)] },
    Atom { symbol: "Cr", mono: 51.9405098, heavier: &[(1, 0.113392), (2, 0.0282256)] },
    Atom { symbol: "Mn", mono: 54.9380471, heavier: &[] },
    Atom { symbol: "Fe", mono: 55.9349393, heavier: &[(1, 0.0230943), (2, 0.00307344)] },
    Atom { symbol: "Co", mono: 58.9331976, heavier: &[] },
    Atom { symbol: "Ni", mono: 57.9353462, heavier: &[(2, 0.385196), (3, 0.0167443), (4, 0.0533896)] },
    Atom { symbol: "Cu", mono: 62.9295989, heavier: &[(2, 0.446132)] },
    Atom { symbol: "Zn", mono: 63.9291448, heavier: &[(2, 0.563962), (3, 0.0821639), (4, 0.375229)] },
    Atom { symbol: "As", mono: 74.9215942, heavier: &[] },
    Atom { symbol: "Se", mono: 79.9165196, heavier: &[(2, 0.175973)] },
    Atom { symbol: "Br", mono: 78.9183361, heavier: &[(2, 0.972776)] },
    Atom { symbol: "Mo", mono: 97.9054073, heavier: &[(2, 0.402624)] },
    Atom { symbol: "Ru", mono: 101.9043485, heavier: &[(2, 0.590174)] },
    Atom { symbol: "Pd", mono: 105.903478, heavier: &[(2, 0.968167), (4, 0.428833)] },
    Atom { symbol: "Ag", mono: 106.905092, heavier: &[(2, 0.92905)] },
    Atom { symbol: "Cd", mono: 113.903357, heavier: &[(2, 0.260703)] },
    Atom { symbol: "I", mono: 126.904473, heavier: &[] },
    Atom { symbol: "Pt", mono: 194.964766, heavier: &[(1, 0.7463), (3, 0.217762)] },
    Atom { symbol: "Au", mono: 196.966543, heavier: &[] },
    Atom { symbol: "Hg", mono: 201.970617, heavier: &[(2, 0.230074)] },
    Atom { symbol: "e", mono: 0.000549, heavier: &[] },
];
const N_ATOMS: usize = ATOMS.len();
// positions in ATOMS of the atoms of residues and averagine
const H: usize = 0;
const C: usize = 4;
const N: usize = 6;
const O: usize = 8;
const S: usize = 16;
const SE: usize = 28;

/// Unimod's bricks (`<umod:mod_bricks>`) that its compositions use
const BRICKS: [(&str, &[(usize, i32)]); 16] = [
    ("Hex", &[(C, 6), (H, 10), (O, 5)]),
    ("HexNAc", &[(C, 8), (H, 13), (N, 1), (O, 5)]),
    ("HexN", &[(C, 6), (H, 11), (N, 1), (O, 4)]),
    ("HexA", &[(C, 6), (H, 8), (O, 6)]),
    ("dHex", &[(C, 6), (H, 10), (O, 4)]),
    ("Hep", &[(C, 7), (H, 12), (O, 6)]),
    ("Pent", &[(C, 5), (H, 8), (O, 4)]),
    ("NeuAc", &[(C, 11), (H, 17), (N, 1), (O, 8)]),
    ("NeuGc", &[(C, 11), (H, 17), (N, 1), (O, 9)]),
    ("Kdn", &[(C, 9), (H, 14), (O, 8)]),
    ("Kdo", &[(C, 8), (H, 12), (O, 7)]),
    ("Ac", &[(C, 2), (H, 2), (O, 1)]),
    ("Me", &[(C, 1), (H, 2)]),
    ("Water", &[(H, 2), (O, 1)]),
    ("Phos", &[(H, 1), (P_INDEX, 1), (O, 3)]),
    ("Sulf", &[(S, 1), (O, 3)]),
];
const P_INDEX: usize = 15;

/// XNova's common modifications (name as in Unimod, Unimod's composition):
/// their formulas for searches that give none
pub const COMMON: [(&str, &str); 36] = [
    ("Carbamidomethyl", "H(3) C(2) N O"),
    ("Oxidation", "O"),
    ("Dioxidation", "O(2)"),
    ("Trioxidation", "O(3)"),
    ("Phospho", "H O(3) P"),
    ("Sulfo", "O(3) S"),
    ("Acetyl", "H(2) C(2) O"),
    ("Deamidated", "H(-1) N(-1) O"),
    ("Gln->pyro-Glu", "H(-3) N(-1)"),
    ("Glu->pyro-Glu", "H(-2) O(-1)"),
    ("Amidated", "H N O(-1)"),
    ("Methyl", "H(2) C"),
    ("Dimethyl", "H(4) C(2)"),
    ("Trimethyl", "H(6) C(3)"),
    ("GG", "H(6) C(4) N(2) O(2)"),
    ("Carbamyl", "H C N O"),
    ("Formyl", "C O"),
    ("Propionamide", "H(5) C(3) N O"),
    ("Nethylmaleimide", "H(7) C(6) N O(2)"),
    ("Nitro", "H(-1) N O(2)"),
    ("Succinyl", "H(4) C(4) O(3)"),
    ("Malonyl", "H(2) C(3) O(3)"),
    ("Crotonyl", "H(4) C(4) O"),
    ("HexNAc", "HexNAc"),
    ("Hex", "Hex"),
    ("TMT", "H(20) C(12) N(2) O(2)"),
    ("TMT6plex", "H(20) C(8) 13C(4) N 15N O(2)"),
    ("TMTpro", "H(25) C(8) 13C(7) N 15N(2) O(3)"),
    ("iTRAQ4plex", "H(12) C(4) 13C(3) N 15N O"),
    ("iTRAQ8plex", "H(24) C(7) 13C(7) N(3) 15N O(3)"),
    ("Label:13C(6)", "C(-6) 13C(6)"),
    ("Label:13C(6)15N(2)", "C(-6) 13C(6) N(-2) 15N(2)"),
    ("Label:13C(6)15N(4)", "C(-6) 13C(6) N(-4) 15N(4)"),
    ("Label:2H(4)", "H(-4) 2H(4)"),
    ("Dimethyl:2H(4)", "2H(4) C(2)"),
    ("Dimethyl:2H(6)13C(2)", "H(-2) 2H(6) 13C(2)"),
];

/// Atoms per element, labelled isotope or brick; fractional for averagine
#[derive(Clone, Debug, PartialEq)]
pub struct Formula {
    atoms: [f64; N_ATOMS],
}

impl Default for Formula {
    fn default() -> Self {
        Formula { atoms: [0.0; N_ATOMS] }
    }
}

/// Every symbol a formula may hold: atoms, then bricks
fn symbols() -> impl Iterator<Item = (&'static str, Option<usize>)> {
    ATOMS.iter().enumerate().map(|(i, a)| (a.symbol, Some(i))).chain(BRICKS.iter().map(|b| (b.0, None)))
}

impl Formula {
    /// One formula, in IonQuant's or Unimod's notation
    pub fn parse(text: &str) -> Result<Formula, String> {
        let mut out = Formula::default();
        let mut rest = text.trim_start();
        if rest.is_empty() {
            return Err("an empty formula".into());
        }
        while !rest.is_empty() {
            // the longest symbol here (`HexNAc` before `Hex` before `H`)
            let Some((symbol, atom)) = symbols().filter(|(s, _)| rest.starts_with(s)).max_by_key(|(s, _)| s.len()) else {
                return Err(format!("'{text}': unknown element at '{rest}' (counts go in parentheses: C(2)H(3)NO)"));
            };
            rest = &rest[symbol.len()..];
            let mut count = 1i32;
            if let Some(inner) = rest.strip_prefix('(') {
                let Some(end) = inner.find(')') else {
                    return Err(format!("'{text}': no ')' after {symbol}("));
                };
                count = inner[..end]
                    .trim()
                    .parse()
                    .map_err(|_| format!("'{text}': {symbol}({}) is not a whole number of atoms", &inner[..end]))?;
                rest = &inner[end + 1..];
            }
            match atom {
                Some(i) => out.atoms[i] += count as f64,
                None => {
                    let (_, atoms) = BRICKS.iter().find(|b| b.0 == symbol).expect("a brick");
                    for &(i, n) in atoms.iter() {
                        out.atoms[i] += (n * count) as f64;
                    }
                }
            }
            rest = rest.trim_start();
        }
        Ok(out)
    }

    /// Monoisotopic mass
    pub fn mass(&self) -> f64 {
        self.atoms.iter().zip(ATOMS.iter()).map(|(n, a)| n * a.mono).sum()
    }

    pub fn add(&mut self, other: &Formula) {
        for (a, b) in self.atoms.iter_mut().zip(other.atoms.iter()) {
            *a += b;
        }
    }

    /// Atoms of an element, labelled isotope or brick name's element
    pub fn count(&self, symbol: &str) -> f64 {
        ATOMS.iter().position(|a| a.symbol == symbol).map_or(0.0, |i| self.atoms[i])
    }

    /// Averagine of a mass (Senko et al., J Am Soc Mass Spectrom 1995):
    /// fractional atoms; a negative mass takes them away
    pub fn averagine(mass: f64) -> Formula {
        let residues = mass / 111.1254;
        let mut out = Formula::default();
        for (i, per) in [(C, 4.9384), (H, 7.7583), (N, 1.3577), (O, 1.4773), (S, 0.0417)] {
            out.atoms[i] = per * residues;
        }
        out
    }

    /// Water, which a peptide's residues lack
    pub fn water() -> Formula {
        let mut out = Formula::default();
        out.atoms[H] = 2.0;
        out.atoms[O] = 1.0;
        out
    }

    /// Add one residue (amino acid less water); letters without a known
    /// composition (B, J, X, Z) add nothing
    pub fn add_residue(&mut self, aa: u8) {
        let (c, h, n, o, s, se) = match aa {
            b'G' => (2, 3, 1, 1, 0, 0),
            b'A' => (3, 5, 1, 1, 0, 0),
            b'S' => (3, 5, 1, 2, 0, 0),
            b'P' => (5, 7, 1, 1, 0, 0),
            b'V' => (5, 9, 1, 1, 0, 0),
            b'T' => (4, 7, 1, 2, 0, 0),
            b'C' => (3, 5, 1, 1, 1, 0),
            b'L' | b'I' => (6, 11, 1, 1, 0, 0),
            b'N' => (4, 6, 2, 2, 0, 0),
            b'D' => (4, 5, 1, 3, 0, 0),
            b'Q' => (5, 8, 2, 2, 0, 0),
            b'K' => (6, 12, 2, 1, 0, 0),
            b'E' => (5, 7, 1, 3, 0, 0),
            b'M' => (5, 9, 1, 1, 1, 0),
            b'H' => (6, 7, 3, 1, 0, 0),
            b'F' => (9, 9, 1, 1, 0, 0),
            b'R' => (6, 12, 4, 1, 0, 0),
            b'Y' => (9, 9, 1, 2, 0, 0),
            b'W' => (11, 10, 2, 1, 0, 0),
            b'U' => (3, 5, 1, 1, 0, 1),
            b'O' => (12, 19, 3, 2, 0, 0),
            _ => return,
        };
        for (i, n) in [(C, c), (H, h), (N, n), (O, o), (S, s), (SE, se)] {
            self.atoms[i] += n as f64;
        }
    }

    /// The first `K` isotope peaks, relative to the highest of them; an
    /// element whose atoms add up below zero counts as none
    pub fn envelope<const K: usize>(&self) -> [f32; K] {
        let mut out = [0.0f32; K];
        if K == 0 {
            return out;
        }
        // S(x) = sum over elements of n ln(1 + R(x)), to x^(K-1)
        let mut series = vec![0.0f64; K];
        for (atom, &n) in ATOMS.iter().zip(self.atoms.iter()) {
            if n <= 0.0 || atom.heavier.is_empty() {
                continue;
            }
            for (d, x) in ln_one_plus(atom.heavier, K).into_iter().enumerate() {
                series[d] += n * x;
            }
        }
        // exp(S): k a_k = sum_j j s_j a_(k-j)
        let mut a = vec![0.0f64; K];
        a[0] = 1.0;
        for k in 1..K {
            a[k] = (1..=k).map(|j| j as f64 * series[j] * a[k - j]).sum::<f64>() / k as f64;
        }
        let top = a.iter().copied().fold(0.0, f64::max);
        for (o, x) in out.iter_mut().zip(&a) {
            *o = (x / top) as f32;
        }
        out
    }
}

/// `ln(1 + R(x))` to `x^(k-1)`, `R` the heavier isotopes (no constant term):
/// `sum_j (-1)^(j+1) R^j / j`
fn ln_one_plus(heavier: &[(usize, f64)], k: usize) -> Vec<f64> {
    let mut r = vec![0.0f64; k];
    for &(d, x) in heavier {
        if d < k {
            r[d] += x;
        }
    }
    let mut out = vec![0.0f64; k];
    let mut power = r.clone();
    for j in 1..k {
        let sign = if j % 2 == 1 { 1.0 } else { -1.0 };
        for (o, p) in out.iter_mut().zip(&power) {
            *o += sign * p / j as f64;
        }
        let mut next = vec![0.0f64; k];
        for (i, &p) in power.iter().enumerate().filter(|(_, p)| **p != 0.0) {
            for (d, &x) in r.iter().enumerate().filter(|(_, x)| **x != 0.0) {
                if i + d < k {
                    next[i + d] += p * x;
                }
            }
        }
        power = next;
    }
    out
}

impl fmt::Display for Formula {
    /// IonQuant's notation, carbon and hydrogen first (`C(2)H(3)NO`)
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let rank = |i: usize| match ATOMS[i].symbol {
            "C" => (0, 0),
            "13C" => (0, 1),
            "H" => (1, 0),
            "2H" => (1, 1),
            _ => (2, i),
        };
        let mut order: Vec<usize> = (0..N_ATOMS).filter(|&i| self.atoms[i] != 0.0).collect();
        order.sort_by_key(|&i| rank(i));
        for i in order {
            let n = self.atoms[i];
            f.write_str(ATOMS[i].symbol)?;
            if n.fract() != 0.0 {
                write!(f, "({n:.3})")?;
            } else if n != 1.0 {
                write!(f, "({})", n as i64)?;
            }
        }
        Ok(())
    }
}

/// IonQuant's `--formula`: formulas separated by `;` (empty entries skipped)
pub fn parse_list(text: &str) -> Result<Vec<Formula>, String> {
    text.split(';').map(str::trim).filter(|t| !t.is_empty()).map(Formula::parse).collect()
}

fn common() -> &'static [(f64, Formula)] {
    static COMMON_FORMULAS: OnceLock<Vec<(f64, Formula)>> = OnceLock::new();
    COMMON_FORMULAS.get_or_init(|| {
        COMMON
            .iter()
            .map(|(_, text)| {
                let f = Formula::parse(text).expect("a common formula");
                (f.mass(), f)
            })
            .collect()
    })
}

/// Where a modification's formula came from
#[derive(Copy, Clone, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub enum FormulaSource {
    /// `lfq_settings.formula`
    Given,
    /// `lfq_settings.unimod_formulas` (sage-gui, from Unimod)
    Unimod,
    /// [`COMMON`]
    Common,
    /// Averagine of its mass
    Averagine,
}

/// Each modification's formula, for peptides' isotope envelopes
#[derive(Clone, Debug, Default)]
pub struct ModFormulas {
    given: Vec<(f64, Formula)>,
    unimod: Vec<(f64, Formula)>,
    /// By modification id
    formulas: Vec<(Formula, FormulaSource)>,
}

impl ModFormulas {
    /// The search's modifications with the formulas `given` (IonQuant's
    /// Formula) and `unimod` (sage-gui's): `;`-separated lists. A list that
    /// does not parse is left out with a warning (sage.exe checks both when it
    /// reads its settings).
    pub fn new(mods: &Modifications, given: &str, unimod: &str) -> ModFormulas {
        let list = |text: &str, key: &str| -> Vec<(f64, Formula)> {
            match parse_list(text) {
                Ok(v) => v.into_iter().map(|f| (f.mass(), f)).collect(),
                Err(e) => {
                    log::warn!("lfq_settings.{key} left out: {e}");
                    Vec::new()
                }
            }
        };
        let mut out = ModFormulas { given: list(given, "formula"), unimod: list(unimod, "unimod_formulas"), formulas: Vec::new() };
        out.formulas = mods.iter().map(|m| out.resolve(m.mass as f64)).collect();
        out
    }

    /// The formula for a mass delta: the closest within [`MATCH_DA`] in the
    /// given formulas, Unimod's, the common ones, or else averagine
    pub fn resolve(&self, mass: f64) -> (Formula, FormulaSource) {
        let closest = |list: &[(f64, Formula)]| {
            list.iter()
                .filter(|(m, _)| (m - mass).abs() <= MATCH_DA)
                .min_by(|a, b| (a.0 - mass).abs().total_cmp(&(b.0 - mass).abs()))
                .map(|(_, f)| f.clone())
        };
        if let Some(f) = closest(&self.given) {
            return (f, FormulaSource::Given);
        }
        if let Some(f) = closest(&self.unimod) {
            return (f, FormulaSource::Unimod);
        }
        if let Some(f) = closest(common()) {
            return (f, FormulaSource::Common);
        }
        (Formula::averagine(mass), FormulaSource::Averagine)
    }

    pub fn of(&self, id: ModId) -> &Formula {
        &self.formulas[id.index()].0
    }

    /// Each modification's formula and where it came from, in id order
    pub fn sources(&self) -> impl Iterator<Item = (&Formula, FormulaSource)> {
        self.formulas.iter().map(|(f, s)| (f, *s))
    }

    /// A peptide: its residues, water and modifications
    pub fn peptide(&self, p: &Peptide) -> Formula {
        let mut out = Formula::water();
        for &r in p.sequence.iter() {
            out.add_residue(r);
        }
        for id in p.modifications.iter().flatten().chain(p.nterm.iter()).chain(p.cterm.iter()) {
            out.add(self.of(*id));
        }
        out
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::mass::{monoisotopic, VALID_AA};

    fn close(a: f64, b: f64, tol: f64) -> bool {
        (a - b).abs() <= tol
    }

    #[test]
    fn atoms_sit_where_the_constants_say() {
        for (i, s) in [(H, "H"), (C, "C"), (N, "N"), (O, "O"), (S, "S"), (SE, "Se"), (P_INDEX, "P")] {
            assert_eq!(ATOMS[i].symbol, s);
        }
    }

    #[test]
    fn both_notations_parse_alike() {
        let ionquant = parse_list("C(2)H(2)O;HO(3)P;2H(4)C(2)").unwrap();
        let unimod = ["H(2) C(2) O", "H O(3) P", "2H(4) C(2)"].map(|t| Formula::parse(t).unwrap());
        assert_eq!(ionquant, unimod.to_vec());
        assert!(close(ionquant[0].mass(), 42.010565, 1e-5));
        assert!(close(ionquant[1].mass(), 79.966331, 1e-5));
        assert!(close(ionquant[2].mass(), 32.056407, 1e-5));
        // labels take natural atoms away; bricks expand
        let silac = Formula::parse("C(-6) 13C(6) N(-2) 15N(2)").unwrap();
        assert!(close(silac.mass(), 8.014199, 1e-5));
        assert_eq!((silac.count("C"), silac.count("13C")), (-6.0, 6.0));
        let glycan = Formula::parse("Hex HexNAc(2)").unwrap();
        assert!(close(glycan.mass(), 162.052824 + 2.0 * 203.079373, 1e-4));
        assert_eq!(glycan.count("N"), 2.0);
        // case matters: Co is cobalt, CO carbon and oxygen
        assert_eq!(Formula::parse("CO").unwrap().count("O"), 1.0);
        assert_eq!(Formula::parse("Co").unwrap().count("Co"), 1.0);
    }

    #[test]
    fn bad_formulas_say_why() {
        assert!(Formula::parse("").is_err());
        assert!(Formula::parse("C2H3NO").unwrap_err().contains("parentheses"), "Hill counts without parentheses");
        assert!(Formula::parse("C(2").is_err());
        assert!(Formula::parse("C(x)").is_err());
        assert!(Formula::parse("Xx").is_err());
        assert!(parse_list("O;;  ;HO(3)P;").unwrap().len() == 2);
    }

    #[test]
    fn formulas_print_in_ionquants_notation() {
        assert_eq!(Formula::parse("H(3) C(2) N O").unwrap().to_string(), "C(2)H(3)NO");
        assert_eq!(Formula::parse("H O(3) P").unwrap().to_string(), "HO(3)P");
        let label = Formula::parse("C(-6) 13C(6) N(-2) 15N(2)").unwrap();
        assert_eq!(label.to_string(), "C(-6)13C(6)N(-2)15N(2)");
        assert_eq!(Formula::parse(&label.to_string()).unwrap(), label);
    }

    #[test]
    fn residues_weigh_what_sage_says() {
        for aa in VALID_AA {
            let mut f = Formula::default();
            f.add_residue(aa);
            assert!(close(f.mass(), monoisotopic(aa) as f64, 2e-4), "{}: {} vs {}", aa as char, f.mass(), monoisotopic(aa));
        }
    }

    #[test]
    fn common_formulas_have_their_masses() {
        let masses = [
            57.021464, 15.994915, 31.989829, 47.984744, 79.966331, 79.956815, 42.010565, 0.984016, -17.026549,
            -18.010565, -0.984016, 14.01565, 28.0313, 42.04695, 114.042927, 43.005814, 27.994915, 71.037114,
            125.047679, 44.985078, 100.016044, 86.000394, 68.026215, 203.079373, 162.052824, 224.152478, 229.162932,
            304.207146, 144.102063, 304.20536, 6.020129, 8.014199, 10.008269, 4.025107, 32.056407, 36.07567,
        ];
        for ((name, text), mass) in COMMON.iter().zip(masses) {
            let f = Formula::parse(text).unwrap();
            assert!(close(f.mass(), mass, 1e-4), "{name}: {} vs {mass}", f.mass());
        }
    }

    #[test]
    fn envelopes_match_exact_isotope_patterns() {
        // C60: binomial, 13C 1.07%
        let mut c = Formula::default();
        c.atoms[C] = 60.0;
        let e = c.envelope::<3>();
        let r = 0.0107 / 0.9893;
        assert!(close(e[1] as f64, 60.0 * r, 1e-6));
        assert!(close(e[2] as f64, 1770.0 * r * r, 1e-6));
        // one bromine: 81Br at +2, nothing at +1 (with a carbon: its 13C)
        let br = Formula::parse("C Br").unwrap().envelope::<3>();
        assert!(close(br[1] as f64, r, 1e-6) && close(br[2] as f64, 0.972776, 1e-6));
        let only_br = Formula::parse("Br").unwrap().envelope::<3>();
        assert!(close(only_br[1] as f64, 0.0, 1e-9) && close(only_br[2] as f64, 0.972776, 1e-6));
        // one platinum: 196Pt at +1, nothing at +2 (Poisson would put 0.28 there)
        let pt = Formula::parse("Pt").unwrap().envelope::<3>();
        assert!(close(pt[1] as f64, 0.7463, 1e-6) && close(pt[2] as f64, 0.0, 1e-9));
        // labelled atoms add no peaks: 13C6 narrows the envelope
        let light = Formula::parse("C(30) H(50) N(8) O(9)").unwrap();
        let mut heavy = light.clone();
        heavy.add(&Formula::parse("C(-6) 13C(6)").unwrap());
        assert!(heavy.envelope::<3>()[1] < light.envelope::<3>()[1]);
        // the largest of the first peaks is 1
        let big = Formula::averagine(5000.0).envelope::<3>();
        assert!(big.iter().any(|x| *x == 1.0) && big[0] < 1.0);
    }

    #[test]
    fn peptide_envelopes_agree_with_the_carbon_and_sulfur_model() {
        // the model sage used: carbon and sulfur only (smoke test values)
        let old = crate::isotopes::peptide_isotopes(60, 5);
        let mut f = Formula::default();
        f.atoms[C] = 60.0;
        f.atoms[S] = 5.0;
        let new = f.envelope::<3>();
        for (a, b) in old.iter().zip(new) {
            assert!((a - b).abs() < 0.02, "{old:?} {new:?}");
        }
        // nitrogen, oxygen and hydrogen raise the heavier peaks
        f.atoms[N] = 16.0;
        f.atoms[O] = 18.0;
        f.atoms[H] = 95.0;
        let full = f.envelope::<3>();
        assert!(full[1] > new[1] && full[2] > new[2]);
    }

    #[test]
    fn averagine_takes_a_masss_atoms() {
        let f = Formula::averagine(1000.0);
        assert!(close(f.mass(), 1000.0, 2.0));
        let neg = Formula::averagine(-50.0);
        assert!(neg.count("C") < 0.0);
        // atoms below zero count as none
        assert_eq!(neg.envelope::<3>(), [1.0, 0.0, 0.0]);
    }
}
