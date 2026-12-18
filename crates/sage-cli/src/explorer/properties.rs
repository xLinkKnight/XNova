//! What the page shows beyond the search's own tables: each protein group's
//! molecular weight, isoelectric point and theoretical peptides (of its first
//! protein's sequence), and each peptide's length and how many variable and
//! fixed modifications it carries, with the search's modifications named for
//! the page's legends.

use std::sync::Arc;

use sage_core::database::{Builder, EnzymeBuilder, Parameters};
use sage_core::enzyme::EnzymeParameters;
use sage_core::modification::{Modification, ModificationSpecificity};
use serde::Serialize;
use serde_json::Value;

use super::tables::{lead, Column, Fasta, Table, Values};

/// The average mass of an amino acid residue, Da (ExPASy's Compute pI/Mw);
/// B, Z and J as the mean of the two they stand for
fn residue_mass(aa: u8) -> Option<f64> {
    Some(match aa {
        b'A' => 71.0788,
        b'R' => 156.1875,
        b'N' => 114.1038,
        b'D' => 115.0886,
        b'C' => 103.1388,
        b'E' => 129.1155,
        b'Q' => 128.1307,
        b'G' => 57.0519,
        b'H' => 137.1411,
        b'I' | b'L' | b'J' => 113.1594,
        b'K' => 128.1741,
        b'M' => 131.1926,
        b'F' => 147.1766,
        b'P' => 97.1167,
        b'S' => 87.0782,
        b'T' => 101.1051,
        b'W' => 186.2132,
        b'Y' => 163.1760,
        b'V' => 99.1326,
        b'U' => 150.0388,
        b'O' => 237.3018,
        b'B' => (114.1038 + 115.0886) / 2.0,
        b'Z' => (128.1307 + 129.1155) / 2.0,
        _ => return None,
    })
}

/// Water, average mass
const WATER: f64 = 18.01524;

/// A protein's molecular weight in kDa: its residues' average masses and a
/// water, without modifications (as UniProt and ExPASy give it); residues
/// other than amino acid letters (X, *) add nothing
pub fn molecular_weight(sequence: &str) -> f64 {
    let residues: f64 = sequence.bytes().filter_map(|b| residue_mass(b.to_ascii_uppercase())).sum();
    if residues == 0.0 {
        return f64::NAN;
    }
    (residues + WATER) / 1000.0
}

/// A protein's net charge at `ph`, by Bjellqvist's pK values (as ExPASy's
/// Compute pI/Mw and Biopython use them): the termini by their residue
fn net_charge(counts: &[usize; 26], first: u8, last: u8, ph: f64) -> f64 {
    let positive = |pk: f64| 1.0 / (10f64.powf(ph - pk) + 1.0);
    let negative = |pk: f64| 1.0 / (10f64.powf(pk - ph) + 1.0);
    let n = |aa: u8| counts[(aa - b'A') as usize] as f64;
    let nterm = match first {
        b'A' => 7.59,
        b'M' => 7.0,
        b'S' => 6.93,
        b'P' => 8.36,
        b'T' => 6.82,
        b'V' => 7.44,
        b'E' => 7.7,
        _ => 7.5,
    };
    let cterm = match last {
        b'D' => 4.55,
        b'E' => 4.75,
        _ => 3.55,
    };
    positive(nterm) + n(b'K') * positive(10.0) + n(b'R') * positive(12.0) + n(b'H') * positive(5.98)
        - negative(cterm)
        - n(b'D') * negative(4.05)
        - n(b'E') * negative(4.45)
        - n(b'C') * negative(9.0)
        - n(b'Y') * negative(10.0)
}

/// A protein's isoelectric point: the pH at which it carries no net charge
/// (bisection to 0.000001; the charge falls as the pH rises)
pub fn isoelectric_point(sequence: &str) -> f64 {
    let residues: Vec<u8> = sequence.bytes().map(|b| b.to_ascii_uppercase()).filter(u8::is_ascii_uppercase).collect();
    let (Some(&first), Some(&last)) = (residues.first(), residues.last()) else {
        return f64::NAN;
    };
    let mut counts = [0usize; 26];
    for &r in &residues {
        counts[(r - b'A') as usize] += 1;
    }
    let (mut lo, mut hi) = (0.0f64, 14.0f64);
    while hi - lo > 1e-6 {
        let mid = (lo + hi) / 2.0;
        if net_charge(&counts, first, last, mid) > 0.0 {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    (lo + hi) / 2.0
}

/// The search's enzyme, cleaving fully (no missed cleavage, not
/// semi-specific) at the search's peptide lengths, to count a protein's
/// theoretical peptides; `None` for a non-specific search
pub fn full_cleavage(results: &Value) -> Option<EnzymeParameters> {
    let mut enzyme: EnzymeBuilder = match &results["database"]["enzyme"] {
        Value::Null => EnzymeBuilder::default(),
        v => serde_json::from_value(v.clone()).ok()?,
    };
    enzyme.validate().ok()?;
    enzyme.missed_cleavages = Some(0);
    enzyme.semi_enzymatic = Some(false);
    let valid = |s: &Option<String>| s.as_deref().unwrap_or("").bytes().all(|b| b.is_ascii_uppercase() || b == b'$');
    if !valid(&enzyme.cleave_at) || !valid(&enzyme.restrict) {
        return None;
    }
    let parameters = EnzymeParameters::from(enzyme);
    parameters.enzyme.as_ref()?;
    Some(parameters)
}

/// Each protein group's molecular weight (kDa), isoelectric point and
/// theoretical peptides, from its first protein's sequence: columns `mw`,
/// `pi` and `theoretical_peptides` (none where the FASTA lacks it)
pub fn protein_properties(proteins: &mut Table, fasta: &Fasta, results: &Value) {
    let Some(groups) = proteins.text("group") else { return };
    let enzyme = full_cleavage(results);
    let none: Arc<str> = Arc::from("");
    let (mut mw, mut pi, mut theoretical) = (Vec::new(), Vec::new(), Vec::new());
    for g in groups {
        match fasta.sequences.get(lead(g)).filter(|s| !s.is_empty()) {
            Some(seq) => {
                mw.push((molecular_weight(seq) * 1000.0).round() / 1000.0);
                pi.push((isoelectric_point(seq) * 100.0).round() / 100.0);
                theoretical.push(enzyme.as_ref().map_or(f64::NAN, |e| e.digest(seq, none.clone()).len() as f64));
            }
            None => {
                mw.push(f64::NAN);
                pi.push(f64::NAN);
                theoretical.push(f64::NAN);
            }
        }
    }
    proteins.columns.push(Column { name: "mw", values: Values::Num(mw) });
    proteins.columns.push(Column { name: "pi", values: Values::Num(pi) });
    proteins.columns.push(Column { name: "theoretical_peptides", values: Values::Num(theoretical) });
}

/// One modification of the search, for the page: as its peptides write it,
/// named, and whether it is fixed, variable or a label
#[derive(Serialize, Clone, Debug, PartialEq)]
pub struct ModInfo {
    /// As the peptides write it, inside brackets: `+15.994915`, or the
    /// configured name (`UNIMOD:35`)
    pub tag: String,
    /// `Oxidation (M)` for a common one; else its configured name or mass
    pub name: String,
    /// `fixed`, `variable` or `label` (SILAC channels, labelled proteins)
    pub kind: &'static str,
    /// The residues it sits on; `^` / `$` for a peptide's N- / C-terminus
    pub sites: String,
    /// Where, in words: `C`, `M`, `protein N-term`, `N-term Q`
    pub site: String,
    pub mass: f64,
}

/// The search's modifications
pub struct Catalog {
    pub mods: Vec<ModInfo>,
}

/// The residue (or `^` / `$`) a specificity puts its modification on, and
/// that in words
fn site_of(spec: ModificationSpecificity) -> (u8, String) {
    use ModificationSpecificity::*;
    let at = |r: Option<u8>, end: u8, words: &str| match r {
        Some(r) => (r, format!("{words} {}", r as char)),
        None => (end, words.to_string()),
    };
    match spec {
        Residue(r) => (r, (r as char).to_string()),
        PeptideN(r) => at(r, b'^', "N-term"),
        ProteinN(r) => at(r, b'^', "protein N-term"),
        PeptideC(r) => at(r, b'$', "C-term"),
        ProteinC(r) => at(r, b'$', "protein C-term"),
    }
}

/// The search's database parameters, rebuilt from `results.json` for their
/// modifications (the FASTA is not read)
fn parameters(results: &Value) -> Option<Parameters> {
    let mut database = results.get("database")?.clone();
    database.as_object_mut()?.insert("fasta".into(), Value::String("-".into()));
    let builder: Builder = serde_json::from_value(database).ok()?;
    // settings a finished search ran with are valid; a panic here must not
    // cost the page
    std::panic::catch_unwind(move || builder.make_parameters().ok()).ok().flatten()
}

impl Catalog {
    /// The search's fixed and variable modifications and labels, each once
    /// (its sites together); `None` when the settings cannot be read back
    pub fn of(results: &Value) -> Option<Catalog> {
        let p = parameters(results)?;
        let registry = &p.modifications.registry;
        // the light channel's labels (dimethyl) are static modifications too
        let light: Vec<ModificationSpecificity> =
            p.silac.as_ref().map(|s| s.light_static_mods().into_iter().map(|(spec, _)| spec).collect()).unwrap_or_default();
        let mut catalog = Catalog { mods: Vec::new() };
        for &(spec, id) in &p.modifications.static_mods {
            catalog.add(registry.get(id), Some(spec), if light.contains(&spec) { "label" } else { "fixed" });
        }
        for &(spec, id, _) in &p.modifications.variable_mods {
            catalog.add(registry.get(id), Some(spec), "variable");
        }
        for (spec, id, _) in &p.modifications.offset_mods {
            catalog.add(registry.get(*id), Some(*spec), "variable");
        }
        if let Some(labels) = &p.protein_labels {
            for (residue, id) in labels.label_ids() {
                catalog.add(registry.get(id), Some(ModificationSpecificity::Residue(residue)), "label");
            }
        }
        if let Some(labels) = &p.labels {
            for id in labels.label_ids() {
                catalog.add(registry.get(id), None, "label");
            }
        }
        Some(catalog)
    }

    fn add(&mut self, m: &Modification, spec: Option<ModificationSpecificity>, kind: &'static str) {
        let tag = m.to_string();
        let (residue, words) = spec.map(site_of).unwrap_or((0, String::new()));
        if let Some(known) = self.mods.iter_mut().find(|x| x.tag == tag && x.kind == kind) {
            if residue != 0 && !known.sites.as_bytes().contains(&residue) {
                known.sites.push(residue as char);
                known.site = if known.site.is_empty() { words } else { format!("{}, {words}", known.site) };
            }
            return;
        }
        // a label's residue is not known here: K, R or an N-terminus
        let tries: &[u8] = if residue != 0 { &[residue][..] } else { b"KR^" };
        let name = tries
            .iter()
            .find_map(|&r| sage_core::spectral_library::common_name(m, r))
            .map(str::to_string)
            .or_else(|| m.name.as_ref().map(|n| n.to_string()))
            .unwrap_or_else(|| tag.clone());
        let sites = if residue != 0 { (residue as char).to_string() } else { String::new() };
        self.mods.push(ModInfo { tag, name, kind, sites, site: words, mass: m.mass as f64 });
    }

    fn is(&self, kind: &str, site: u8, tag: &str) -> bool {
        self.mods.iter().any(|m| m.kind == kind && m.tag == tag && (m.sites.is_empty() || m.sites.as_bytes().contains(&site)))
    }

    /// A modified peptide's variable and fixed modifications; labels are
    /// neither, and one the settings do not name (a crosslinker's monolink)
    /// counts as variable
    pub fn count(&self, peptide: &str) -> (usize, usize) {
        let (mut variable, mut fixed) = (0, 0);
        for (site, tag) in tags(peptide) {
            if self.is("fixed", site, tag) {
                fixed += 1;
            } else if !self.is("label", site, tag) {
                variable += 1;
            }
        }
        (variable, fixed)
    }
}

/// A modified peptide's modifications, as written: where (its residue, or
/// `^` / `$` for the N- / C-terminus) and the tag inside the brackets.
/// `[Acetyl]-PEPC[+57.021465]TIDE-[Amidated]`
pub fn tags(peptide: &str) -> Vec<(u8, &str)> {
    let b = peptide.as_bytes();
    let mut out = Vec::new();
    let (mut last, mut after_dash) = (None::<u8>, false);
    let mut i = 0;
    while i < b.len() {
        let c = b[i];
        if c == b'[' || c == b'(' {
            let close = if c == b'[' { b']' } else { b')' };
            let (mut depth, mut j) = (0i32, i);
            while j < b.len() {
                if b[j] == c {
                    depth += 1;
                } else if b[j] == close {
                    depth -= 1;
                    if depth == 0 {
                        break;
                    }
                }
                j += 1;
            }
            let tag = &peptide[i + 1..j.min(b.len())];
            let site = match last {
                None => b'^',
                Some(_) if after_dash => b'$',
                Some(r) => r,
            };
            out.push((site, tag));
            i = j + 1;
            continue;
        }
        if c == b'-' {
            after_dash = last.is_some();
        } else if c.is_ascii_alphabetic() {
            last = Some(c.to_ascii_uppercase());
            after_dash = false;
        }
        i += 1;
    }
    out
}

/// Each peptide's length and its variable and fixed modifications: columns
/// `length`, `variable_mods` and `fixed_mods` (the counts only where the
/// search's modifications could be read back)
pub fn peptide_properties(peptides: &mut Table, catalog: Option<&Catalog>) {
    let (length, counts) = {
        let (Some(pep), Some(seq)) = (peptides.text("peptide"), peptides.text("sequence")) else { return };
        let length: Vec<f64> = seq.iter().map(|s| s.bytes().filter(u8::is_ascii_alphabetic).count() as f64).collect();
        let counts: Option<(Vec<f64>, Vec<f64>)> =
            catalog.map(|c| pep.iter().map(|p| c.count(p)).map(|(v, f)| (v as f64, f as f64)).unzip());
        (length, counts)
    };
    peptides.columns.push(Column { name: "length", values: Values::Num(length) });
    if let Some((variable, fixed)) = counts {
        peptides.columns.push(Column { name: "variable_mods", values: Values::Num(variable) });
        peptides.columns.push(Column { name: "fixed_mods", values: Values::Num(fixed) });
    }
}

#[cfg(test)]
mod test {
    use super::*;
    use serde_json::json;

    /// Ubiquitin (76 residues): 8,564.84 Da average and pI 6.56, as ExPASy's
    /// Compute pI/Mw gives them; calmodulin (P0DP23, 149): 16,838 Da
    /// (UniProt) and pI 4.09
    #[test]
    fn weight_and_charge_of_known_proteins() {
        let ubiquitin = "MQIFVKTLTGKTITLEVEPSDTIENVKAKIQDKEGIPPDQQRLIFAGKQLEDGRTLSDYNIQKESTLHLVLRLRGG";
        assert!((molecular_weight(ubiquitin) * 1000.0 - 8564.84).abs() < 0.01, "{}", molecular_weight(ubiquitin) * 1000.0);
        assert!((isoelectric_point(ubiquitin) - 6.56).abs() < 0.005, "{}", isoelectric_point(ubiquitin));
        let calmodulin = "MADQLTEEQIAEFKEAFSLFDKDGDGTITTKELGTVMRSLGQNPTEAELQDMINEVDADGNGTIDFPEFLTMMARKMKDTDSEEEIREAFRVFDKDGNGYISAAELRHVMTNLGEKLTDEEVDEMIREADIDGDGQVNYEEFVQMMTAK";
        assert_eq!(calmodulin.len(), 149);
        assert!((molecular_weight(calmodulin) * 1000.0 - 16838.0).abs() < 1.0, "{}", molecular_weight(calmodulin) * 1000.0);
        assert!((isoelectric_point(calmodulin) - 4.09).abs() < 0.005, "{}", isoelectric_point(calmodulin));
        assert!(molecular_weight("").is_nan() && isoelectric_point("").is_nan());
        // only basic residues: high; only acidic: low
        assert!(isoelectric_point("KKKKRRRR") > 11.0);
        assert!(isoelectric_point("DDDDEEEE") < 3.5);
    }

    #[test]
    fn theoretical_peptides_by_the_search_enzyme() {
        // trypsin, no missed cleavage, 2 to 50 residues: AAK | CCR | KPEPK (not before P) | DDK
        let results = json!({"database": {"enzyme": {"missed_cleavages": 2, "min_len": 2, "max_len": 50, "cleave_at": "KR", "restrict": "P"}}});
        let e = full_cleavage(&results).unwrap();
        let mut peptides: Vec<String> = e.digest("AAKCCRKPEPKDDK", Arc::from("")).into_iter().map(|d| d.sequence).collect();
        peptides.sort();
        assert_eq!(peptides, vec!["AAK", "CCR", "DDK", "KPEPK"]);
        // a non-specific search: none
        assert!(full_cleavage(&json!({"database": {"enzyme": {"cleave_at": ""}}})).is_none());
        // named enzymes
        let named = full_cleavage(&json!({"database": {"enzyme": {"min_len": 2, "max_len": 50, "enzymes": ["trypsin"]}}})).unwrap();
        assert_eq!(named.digest("AAKCCRKPEPKDDK", Arc::from("")).len(), 4);
    }

    #[test]
    fn modifications_as_peptides_write_them() {
        assert_eq!(tags("PEPTIDE"), vec![]);
        assert_eq!(tags("[+42.010567]-MC[+57.021465]PEM[+15.994915]K"), vec![(b'^', "+42.010567"), (b'C', "+57.021465"), (b'M', "+15.994915")]);
        assert_eq!(tags("PEPK[Label:13C(6)15N(2)]-[Amidated]"), vec![(b'K', "Label:13C(6)15N(2)"), (b'$', "Amidated")]);
    }

    /// Fixed and variable as the search configured them, by mass or by name
    #[test]
    fn fixed_and_variable_modifications() {
        let masses = json!({"database": {"fasta": "x.fasta", "static_mods": {"C": 57.021465},
            "variable_mods": {"[": [42.010567], "M": [15.994915]}}});
        let c = Catalog::of(&masses).unwrap();
        let named: Vec<(&str, &str, &str)> = c.mods.iter().map(|m| (m.name.as_str(), m.kind, m.site.as_str())).collect();
        assert_eq!(named, vec![("Carbamidomethyl (C)", "fixed", "C"), ("Acetyl (Protein N-term)", "variable", "protein N-term"), ("Oxidation (M)", "variable", "M")]);
        assert_eq!(c.count("[+42.010567]-MC[+57.021465]PEM[+15.994915]KC[+57.021465]"), (2, 2));
        assert_eq!(c.count("PEPTIDE"), (0, 0));
        assert_eq!(c.count("PEPK[+176.0143]"), (1, 0), "a crosslinker's monolink: variable");

        let names = json!({"database": {"fasta": ["a.fasta", "b.fasta"], "static_mods": {"C": {"mass": 57.021465, "name": "UNIMOD:4"}},
            "variable_mods": {"M": [{"mass": 15.994915, "max_count": 2, "name": "UNIMOD:35"}]}}});
        let c = Catalog::of(&names).unwrap();
        assert_eq!(c.mods.iter().map(|m| (m.tag.as_str(), m.name.as_str())).collect::<Vec<_>>(), vec![("UNIMOD:4", "Carbamidomethyl (C)"), ("UNIMOD:35", "Oxidation (M)")]);
        assert_eq!(c.count("C[UNIMOD:4]M[UNIMOD:35]K"), (1, 1));

        // one modification on several residues, once
        let phospho = json!({"database": {"fasta": "x", "variable_mods": {"S": [79.966331], "T": [79.966331], "Y": [79.966331]}}});
        let c = Catalog::of(&phospho).unwrap();
        assert_eq!(c.mods.len(), 1);
        assert_eq!((c.mods[0].name.as_str(), c.mods[0].sites.len()), ("Phospho (STY)", 3));
    }

    #[test]
    fn length_and_counts_as_columns() {
        let mut peptides = Table {
            columns: vec![
                Column { name: "peptide", values: Values::Text(vec!["PEPC[+57.021465]M[+15.994915]K".into(), "AAAK".into()]) },
                Column { name: "sequence", values: Values::Text(vec!["PEPCMK".into(), "AAAK".into()]) },
            ],
        };
        let c = Catalog::of(&json!({"database": {"fasta": "x", "static_mods": {"C": 57.021465}, "variable_mods": {"M": [15.994915]}}})).unwrap();
        peptide_properties(&mut peptides, Some(&c));
        let num = |n: &str| match &peptides.columns.iter().find(|c| c.name == n).unwrap().values {
            Values::Num(v) => v.clone(),
            _ => vec![],
        };
        assert_eq!((num("length"), num("variable_mods"), num("fixed_mods")), (vec![6.0, 4.0], vec![1.0, 0.0], vec![1.0, 0.0]));
    }
}
