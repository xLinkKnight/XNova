//! What each crosslink output holds, by kind of crosslink, so the files can be
//! compared: the "Crosslinks in each output" table at the end of the log and
//! the `crosslink_files` rows of `results.json`'s `qc` section.
//!
//! Each row counts with the rule its file was written by: the 1% rows
//! (`crosslinks_FDRfiltered.sage.tsv`, the High rows of the reports, the
//! xiVIEW, ProXL and Annotator files, what passes in `crosslinks.mzid`) are
//! the matches accepted at 1% ([`CrosslinkMatch::accepted`]: target-target,
//! both q-values), so they agree wherever a format can hold a kind.

use super::crosslink_export::Q_CUTOFF;
use super::crosslink_report::MEDIUM;
use sage_core::crosslink::{link_key, CrosslinkMatch, LinkKind, Overlap, PairClass};
use serde::Serialize;
use std::collections::HashSet;

/// The crosslinks one output holds, by kind. A kind the format cannot hold
/// is `None` (`-` in the log).
#[derive(Serialize, Clone, Debug, Default, PartialEq)]
pub struct CrosslinkFileRow {
    pub file: String,
    /// What is counted: CSMs or unique crosslinks, and at which FDR
    pub counts: String,
    pub total: usize,
    /// Two peptides of different proteins
    pub inter: Option<usize>,
    /// Two different peptides of one protein
    pub intra: Option<usize>,
    /// Two copies of one peptide sequence (the reports' `Homomeric`)
    pub homomeric: Option<usize>,
    pub loops: Option<usize>,
    pub multivalent: Option<usize>,
    /// Matches with a decoy peptide
    pub decoys: Option<usize>,
}

/// The kinds an output can hold
#[derive(Clone, Copy)]
struct Holds {
    loops: bool,
    multivalent: bool,
    decoys: bool,
}

const EVERY_KIND: Holds = Holds { loops: true, multivalent: true, decoys: false };
const PAIRS_AND_LOOPS: Holds = Holds { loops: true, multivalent: false, decoys: false };

/// A row of `matches`, each counting `weight(m)` (a multivalent species in
/// xiVIEW: one per link)
fn row<'a>(
    file: &str,
    counts: &str,
    holds: Holds,
    matches: impl IntoIterator<Item = &'a CrosslinkMatch>,
    weight: impl Fn(&CrosslinkMatch) -> usize,
) -> CrosslinkFileRow {
    let some = |on: bool| on.then_some(0);
    let mut r = CrosslinkFileRow {
        file: file.into(),
        counts: counts.into(),
        total: 0,
        inter: Some(0),
        intra: Some(0),
        homomeric: Some(0),
        loops: some(holds.loops),
        multivalent: some(holds.multivalent),
        decoys: some(holds.decoys),
    };
    for m in matches {
        let n = weight(m);
        // the reports' `Crosslink type`
        let column = if m.class != PairClass::TT {
            &mut r.decoys
        } else {
            match m.kind {
                LinkKind::Inter if m.overlap == Overlap::Identical => &mut r.homomeric,
                LinkKind::Inter if m.intra_protein => &mut r.intra,
                LinkKind::Inter => &mut r.inter,
                LinkKind::Loop => &mut r.loops,
                LinkKind::Multi => &mut r.multivalent,
            }
        };
        if let Some(c) = column {
            *c += n;
            r.total += n;
        }
    }
    r
}

/// One match per unique crosslink ([`link_key`]), the first of each
fn unique<'a>(matches: impl IntoIterator<Item = &'a CrosslinkMatch>) -> Vec<&'a CrosslinkMatch> {
    let mut seen = HashSet::new();
    matches.into_iter().filter(|m| seen.insert(link_key(m))).collect()
}

/// A row per crosslink output in `written` (file names), in the order they
/// are written, and xiVIEW in sage-gui (it serves the 1% matches)
pub fn rows(matches: &[CrosslinkMatch], written: &HashSet<String>) -> Vec<CrosslinkFileRow> {
    let one = |_: &CrosslinkMatch| 1;
    let high: Vec<&CrosslinkMatch> = matches.iter().filter(|m| m.accepted(Q_CUTOFF)).collect();
    let medium: Vec<&CrosslinkMatch> = matches.iter().filter(|m| m.accepted(MEDIUM) && !m.accepted(Q_CUTOFF)).collect();
    let high_keys: HashSet<_> = high.iter().map(|m| link_key(m)).collect();
    let pairs = |m: &&&CrosslinkMatch| m.kind == LinkKind::Inter;
    let pairs_loops = |m: &&&CrosslinkMatch| m.kind != LinkKind::Multi;
    let has = |name: &str| written.contains(name);
    let mut out = Vec::new();
    if has("crosslinks.sage.tsv") {
        out.push(row("crosslinks.sage.tsv", "matches, any q-value", Holds { decoys: true, ..EVERY_KIND }, matches, one));
    }
    if has("crosslinks_FDRfiltered.sage.tsv") {
        out.push(row("crosslinks_FDRfiltered.sage.tsv", "CSMs at 1%", EVERY_KIND, high.iter().copied(), one));
    }
    if has("crosslinks_CSMs.csv") {
        out.push(row("crosslinks_CSMs.csv High", "CSMs at 1%", EVERY_KIND, high.iter().copied(), one));
        out.push(row("crosslinks_CSMs.csv Medium", "more CSMs at 5%", EVERY_KIND, medium.iter().copied(), one));
    }
    if has("crosslinks_unique.csv") {
        out.push(row("crosslinks_unique.csv High", "crosslinks at 1%", EVERY_KIND, unique(high.iter().copied()), one));
        let more = unique(medium.iter().copied().filter(|m| !high_keys.contains(&link_key(m))));
        out.push(row("crosslinks_unique.csv Medium", "more crosslinks at 5%", EVERY_KIND, more, one));
    }
    if has("crosslinks_xiView.csv") {
        let holds = Holds { loops: false, multivalent: false, decoys: false };
        out.push(row("crosslinks_xiView.csv", "CSMs at 1%", holds, high.iter().filter(pairs).copied(), one));
    }
    if has("crosslinks_FDRfiltered.sage.tsv") {
        // what sage-gui's Open in xiVIEW serves: a multivalent species once per link
        let links = |m: &CrosslinkMatch| m.species.as_ref().map_or(1, |s| s.links.len().max(1));
        out.push(row("xiVIEW in sage-gui", "matches at 1%", EVERY_KIND, high.iter().copied(), links));
    }
    if has("crosslinks_proXL.xml") {
        out.push(row("crosslinks_proXL.xml", "CSMs, default filter", PAIRS_AND_LOOPS, high.iter().filter(pairs_loops).copied(), one));
    }
    if has("crosslinks.mzid") {
        // passing: the 1% matches; the decoys are in the file, none passing
        let mut r = row("crosslinks.mzid", "CSMs passing", PAIRS_AND_LOOPS, high.iter().filter(pairs_loops).copied(), one);
        r.decoys = Some(matches.iter().filter(|m| m.kind != LinkKind::Multi && m.class != PairClass::TT).count());
        out.push(r);
    }
    if has("crosslinks.annotator.csv") {
        out.push(row("crosslinks.annotator.csv", "CSMs at 1%", EVERY_KIND, high.iter().copied(), one));
    }
    out
}

#[cfg(test)]
mod test {
    use super::super::crosslink_export::test::{csm, find, fixture};
    use super::*;

    /// Every output counted by its own rule: kinds a format cannot hold are
    /// `None`, decoys only where the file has them
    #[test]
    fn counts_each_output_by_kind() {
        let (db, ..) = fixture();
        let a = find(&db, "MAGLEKVSTAAM[+15.9949]QR", false);
        let b = find(&db, "C[+57.021465]DKEFR", false);
        let decoy = find(&db, "C[+57.021465]FEKDR", true);
        let loop_pep = find(&db, "STKPLEK", false);
        let matches = vec![
            // an inter-protein crosslink seen twice, an intra-protein one, another at 3% (Medium)
            csm(a, Some(b), (5, 2), PairClass::TT, 1, 0.001),
            csm(a, Some(b), (5, 2), PairClass::TT, 1, 0.001),
            CrosslinkMatch { intra_protein: true, ..csm(a, Some(b), (4, 2), PairClass::TT, 1, 0.001) },
            CrosslinkMatch { spectrum_q: 0.03, ..csm(a, Some(b), (5, 1), PairClass::TT, 1, 0.03) },
            csm(a, Some(decoy), (5, 3), PairClass::TD, 1, 0.2),
            csm(loop_pep, None, (2, 6), PairClass::TT, 1, 0.004),
            // one peptide twice: the reports' Homomeric, not Intra-protein
            CrosslinkMatch { overlap: Overlap::Identical, intra_protein: true, ..csm(a, Some(a), (5, 5), PairClass::TT, 1, 0.001) },
        ];
        let written: HashSet<String> = ["crosslinks.sage.tsv", "crosslinks_FDRfiltered.sage.tsv", "crosslinks_CSMs.csv", "crosslinks_unique.csv", "crosslinks_xiView.csv", "crosslinks.mzid"]
            .map(String::from)
            .into();
        let rows = rows(&matches, &written);
        let get = |file: &str| rows.iter().find(|r| r.file == file).unwrap_or_else(|| panic!("{file}: {rows:?}"));
        let all = get("crosslinks.sage.tsv");
        assert_eq!((all.total, all.inter, all.intra, all.homomeric, all.loops, all.decoys), (7, Some(3), Some(1), Some(1), Some(1), Some(1)));
        let filtered = get("crosslinks_FDRfiltered.sage.tsv");
        assert_eq!((filtered.total, filtered.inter, filtered.intra, filtered.loops, filtered.decoys), (5, Some(2), Some(1), Some(1), None));
        assert_eq!(get("crosslinks_CSMs.csv Medium").total, 1);
        // the two CSMs of one crosslink are one crosslink
        let unique_high = get("crosslinks_unique.csv High");
        assert_eq!((unique_high.total, unique_high.inter, unique_high.intra, unique_high.homomeric, unique_high.loops), (4, Some(1), Some(1), Some(1), Some(1)));
        assert_eq!(get("crosslinks_unique.csv Medium").total, 1);
        let xi = get("crosslinks_xiView.csv");
        assert_eq!((xi.total, xi.loops, xi.multivalent), (4, None, None), "two peptides only");
        let mzid = get("crosslinks.mzid");
        assert_eq!((mzid.total, mzid.decoys, mzid.multivalent), (5, Some(1), None));
        assert_eq!(get("xiVIEW in sage-gui").total, 5);
        assert!(rows.iter().all(|r| r.file != "crosslinks_proXL.xml"), "not written, no row");
    }
}
