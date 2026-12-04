//! The crosslink results as tables to read, in the manner of MS Annika's and
//! xiSEARCH's CSM tables:
//!
//! - `crosslinks_CSMs.csv`: one row per accepted target crosslink-spectrum
//!   match (CSM), best first;
//! - `crosslinks_unique.csv`: one row per unique crosslink, with how many
//!   CSMs it has and its best one.
//!
//! Both hold the target results accepted at 5% FDR or better, with their
//! confidence: `High` at 1% (CSM and crosslink q-values both at most 1%, as
//! `crosslinks_FDRfiltered.sage.tsv` and the counts in the log and sage-gui),
//! `Medium` at 5%. Each peptide of a match has columns of its own: A and B for
//! a pair, A for a loop-link, and A, B, C, ... for a multivalent species, as
//! many as the largest species in the file needs. Each crosslink is also given
//! in its proteins (`ONE_HUMAN:K12-TWO_HUMAN:K3`), from the protein sequences
//! of the FASTA.

use super::crosslink_export::{ccs, mz_text, recorded_mz, ExportContext};
use sage_core::crosslink::{link_key, rank_score, CrosslinkMatch, LinkKind, Overlap};
use sage_core::database::PeptideIx;

/// The CSM report's file name, in the results folder
pub const FILE: &str = "crosslinks_CSMs.csv";
/// The unique-crosslink report's file name, in the results folder
pub const UNIQUE_FILE: &str = "crosslinks_unique.csv";
/// FDR levels of the confidence classes (CSM and crosslink q-values both at
/// or below them): High 1%, Medium 5%
pub const HIGH: f32 = 0.01;
pub const MEDIUM: f32 = 0.05;

/// The peptides of a match, each with its 0-based link residues: one peptide
/// with both residues for a loop-link, two for a pair, and every peptide of a
/// multivalent species in its order (copies of one peptide separately)
pub fn members(m: &CrosslinkMatch) -> Vec<(PeptideIx, Vec<u16>)> {
    match (&m.species, m.beta) {
        (Some(s), _) => {
            let mut out: Vec<(PeptideIx, Vec<u16>)> = s.peptides.iter().map(|&p| (p, Vec::new())).collect();
            for &(a, sa, b, sb) in &s.links {
                if let Some(x) = out.get_mut(a as usize) {
                    x.1.push(sa);
                }
                if let Some(x) = out.get_mut(b as usize) {
                    x.1.push(sb);
                }
            }
            for (_, sites) in &mut out {
                sites.sort_unstable();
                sites.dedup();
            }
            out
        }
        (None, Some(b)) => vec![(m.alpha, vec![m.alpha_site]), (b, vec![m.beta_site])],
        (None, None) => {
            let mut sites = vec![m.alpha_site, m.beta_site];
            sites.sort_unstable();
            vec![(m.alpha, sites)]
        }
    }
}

/// The links of a match as `(peptide, residue, peptide, residue)`, indices
/// into [`members`] and 0-based residues
fn links(m: &CrosslinkMatch) -> Vec<(usize, u16, usize, u16)> {
    match (&m.species, m.beta) {
        (Some(s), _) => s.links.iter().map(|&(a, sa, b, sb)| (a as usize, sa, b as usize, sb)).collect(),
        (None, Some(_)) => vec![(0, m.alpha_site, 1, m.beta_site)],
        (None, None) => vec![(0, m.alpha_site.min(m.beta_site), 0, m.alpha_site.max(m.beta_site))],
    }
}

/// Each peptide's own score and matched fragment ions
fn peptide_scores(m: &CrosslinkMatch) -> Vec<(Option<f64>, u16)> {
    match (&m.species, m.beta) {
        (Some(s), _) => (0..s.peptides.len()).map(|i| (s.scores.get(i).copied(), s.matched.get(i).copied().unwrap_or(0))).collect(),
        (None, Some(_)) => vec![(Some(m.alpha_score), m.alpha_matched), (Some(m.beta_score), m.beta_matched)],
        (None, None) => vec![(Some(m.hyperscore), m.alpha_matched)],
    }
}

/// `Crosslink type` column; `Homomeric`: two copies of one peptide sequence
/// (I = L, modified alike or not), the pairs with an FDR group of their own
fn crosslink_type(m: &CrosslinkMatch) -> &'static str {
    match m.kind {
        LinkKind::Loop => "Loop-link",
        LinkKind::Multi => "Multivalent",
        LinkKind::Inter if m.overlap == Overlap::Identical => "Homomeric",
        LinkKind::Inter if m.intra_protein => "Intra-protein",
        LinkKind::Inter => "Inter-protein",
    }
}

/// `Topology` column, as `crosslinks.sage.tsv`'s
fn topology(m: &CrosslinkMatch) -> String {
    match (m.kind, &m.species, m.beta) {
        (LinkKind::Multi, Some(s), _) => s.topology(),
        (LinkKind::Loop, ..) => "loop".into(),
        (_, _, Some(b)) if b == m.alpha => "a1a".into(),
        _ => "a1b".into(),
    }
}

/// The reagent's name, or the custom linker's mass
fn crosslinker(ctx: &ExportContext) -> String {
    match ctx.settings.reagent {
        Some(reagent) => reagent.name().into(),
        None => format!("custom ({:.4} Da)", ctx.settings.linker_mass()),
    }
}

/// A protein's short name: the entry name of a UniProt header
/// (`sp|P04050|RPB1_YEAST` → `RPB1_YEAST`), else the accession as it is
pub fn short_name(accession: &str) -> &str {
    let parts: Vec<&str> = accession.split('|').collect();
    match parts.as_slice() {
        [db, _, entry, ..] if matches!(*db, "sp" | "tr") && !entry.is_empty() => entry,
        _ => accession,
    }
}

fn fixed(x: f64, digits: usize) -> String {
    if x.is_finite() {
        format!("{x:.digits$}")
    } else {
        String::new()
    }
}

/// The CSM report's ion mobility columns, after `RT [min]`: only for spectra
/// with ion mobility (timsTOF, [`ExportContext::ion_mobility`])
const MOBILITY_HEADERS: [&str; 5] =
    ["Ion mobility [1/K0]", "CCS [A^2]", "Ion mobility start [1/K0]", "Ion mobility end [1/K0]", "Ion mobility FWHM [1/K0]"];

/// The unique report's best-CSM ion mobility columns (as [`MOBILITY_HEADERS`])
const BEST_MOBILITY_HEADERS: [&str; 5] = [
    "Best CSM ion mobility [1/K0]",
    "Best CSM CCS [A^2]",
    "Best CSM ion mobility start [1/K0]",
    "Best CSM ion mobility end [1/K0]",
    "Best CSM ion mobility FWHM [1/K0]",
];

/// A match's ion mobility columns: 1/K0, CCS, and its peak's start, end and
/// FWHM in 1/K0 (each empty where unknown)
fn mobility_columns(m: &CrosslinkMatch) -> [String; 5] {
    let peak = |f: fn(&sage_core::spectrum::MobilityPeak) -> f32| m.ims_peak.map(|p| fixed(f(&p) as f64, 4)).unwrap_or_default();
    [
        if m.ims > 0.0 { fixed(m.ims as f64, 4) } else { String::new() },
        ccs(m.ims, m.expmass, m.charge).map(|v| fixed(v, 2)).unwrap_or_default(),
        peak(|p| p.start),
        peak(|p| p.end),
        peak(|p| p.fwhm),
    ]
}

/// The median of `value` over the matches at each of `charges`, in their
/// order and `;`-separated (an empty slot for a charge without one); empty
/// when no match has one
fn per_charge(
    group: &[&CrosslinkMatch],
    charges: &std::collections::BTreeSet<u8>,
    digits: usize,
    value: impl Fn(&CrosslinkMatch) -> Option<f64>,
) -> String {
    let cells: Vec<Option<f64>> = charges
        .iter()
        .map(|&z| {
            let mut v: Vec<f64> = group.iter().filter(|m| m.charge == z).filter_map(|m| value(m)).collect();
            v.sort_by(f64::total_cmp);
            match v.len() {
                0 => None,
                n if n % 2 == 1 => Some(v[n / 2]),
                n => Some(0.5 * (v[n / 2 - 1] + v[n / 2])),
            }
        })
        .collect();
    if cells.iter().all(Option::is_none) {
        return String::new();
    }
    cells.iter().map(|c| c.map(|v| fixed(v, digits)).unwrap_or_default()).collect::<Vec<_>>().join(";")
}

/// Report order: High before Medium, then by CSM q-value, score, hyperscore
/// and id
fn report_order(a: &CrosslinkMatch, b: &CrosslinkMatch) -> std::cmp::Ordering {
    b.accepted(HIGH)
        .cmp(&a.accepted(HIGH))
        .then(a.spectrum_q.total_cmp(&b.spectrum_q))
        .then(rank_score(b).total_cmp(&rank_score(a)))
        .then(b.hyperscore.total_cmp(&a.hyperscore))
        .then(a.psm_id.cmp(&b.psm_id))
}

/// The columns both reports give a match's crosslink: `Crosslink type`,
/// `Topology`, `Peptides`, `Sequence` and `Crosslinks`
fn crosslink_columns(ctx: &ExportContext, m: &CrosslinkMatch) -> Vec<String> {
    let db = ctx.db;
    let peptides = members(m);
    let starts: Vec<_> = peptides.iter().map(|(ix, _)| ctx.starts_of(*ix)).collect();
    let residue = |p: usize, site: u16| db[peptides[p].0].sequence.get(site as usize).map_or('?', |&c| c as char);
    // a link residue in the first protein of its peptide
    let in_protein = |p: usize, site: u16| match starts[p].first() {
        Some((name, Some(start))) => format!("{}:{}{}", short_name(name), residue(p, site), start + site as usize),
        Some((name, None)) => format!("{}:{}?", short_name(name), residue(p, site)),
        None => format!("?:{}?", residue(p, site)),
    };
    let crosslinks = links(m)
        .iter()
        .map(|&(a, sa, b, sb)| format!("{}-{}", in_protein(a, sa), in_protein(b, sb)))
        .collect::<Vec<_>>()
        .join("; ");
    let sequence = peptides
        .iter()
        .map(|(ix, _)| String::from_utf8_lossy(&db[*ix].sequence).to_string())
        .collect::<Vec<_>>()
        .join("-");
    vec![crosslink_type(m).to_string(), topology(m), peptides.len().to_string(), sequence, crosslinks]
}

/// The headers of [`peptide_columns`]
fn peptide_headers(blocks: usize, scored: bool) -> Vec<String> {
    let names: &[&str] = if scored {
        &["Peptide", "Modified peptide", "Link sites", "Proteins", "Peptide start", "Protein link sites", "Score", "Matched ions"]
    } else {
        &["Peptide", "Modified peptide", "Link sites", "Proteins", "Peptide start", "Protein link sites"]
    };
    (0..blocks)
        .flat_map(|i| {
            let x = (b'A' + i as u8) as char;
            names.iter().map(move |name| format!("{name} {x}"))
        })
        .collect()
}

/// Each peptide's columns, for `blocks` peptides (empty past the match's
/// own): `Peptide`, `Modified peptide`, `Link sites`, `Proteins`, `Peptide
/// start`, `Protein link sites`, and with `scored` its `Score` and `Matched
/// ions`
fn peptide_columns(ctx: &ExportContext, m: &CrosslinkMatch, blocks: usize, scored: bool) -> Vec<String> {
    let db = ctx.db;
    let peptides = members(m);
    let scores = peptide_scores(m);
    let width = if scored { 8 } else { 6 };
    let mut out = Vec::with_capacity(blocks * width);
    for i in 0..blocks {
        let Some((ix, sites)) = peptides.get(i) else {
            out.extend(std::iter::repeat_n(String::new(), width));
            continue;
        };
        let p = &db[*ix];
        let starts = ctx.starts_of(*ix);
        let residue = |site: u16| p.sequence.get(site as usize).map_or('?', |&c| c as char);
        let site_text = |offset: Option<usize>| {
            sites
                .iter()
                .map(|&s| format!("{}{}", residue(s), offset.map_or("?".to_string(), |o| (o + s as usize).to_string())))
                .collect::<Vec<_>>()
                .join(",")
        };
        out.push(String::from_utf8_lossy(&p.sequence).to_string());
        out.push(p.display(&db.modifications).to_string());
        out.push(site_text(Some(1)));
        out.push(starts.iter().map(|(name, _)| name.as_str()).collect::<Vec<_>>().join(";"));
        out.push(starts.iter().map(|(_, s)| s.map_or("?".to_string(), |s| s.to_string())).collect::<Vec<_>>().join(";"));
        out.push(starts.iter().map(|(_, s)| site_text(*s)).collect::<Vec<_>>().join(";"));
        if scored {
            let (score, matched) = scores.get(i).copied().unwrap_or((None, 0));
            out.push(score.map(|s| fixed(s, 2)).unwrap_or_default());
            out.push(matched.to_string());
        }
    }
    out
}

/// The CSM report, and how many CSMs it holds at each confidence: `(bytes,
/// high, medium)`. `high` is the CSM count of the log and sage-gui at 1% FDR,
/// and the rows of `crosslinks_FDRfiltered.sage.tsv`.
pub fn csm_report(ctx: &ExportContext, matches: &[CrosslinkMatch], filenames: &[String]) -> anyhow::Result<(Vec<u8>, usize, usize)> {
    let mut rows: Vec<&CrosslinkMatch> = matches.iter().filter(|m| m.accepted(MEDIUM)).collect();
    rows.sort_by(|a, b| report_order(a, b));
    let blocks = rows.iter().map(|m| members(m).len()).max().unwrap_or(2).max(2);
    let linker = crosslinker(ctx);

    let mut wtr = csv::WriterBuilder::new().from_writer(vec![]);
    let mut header: Vec<String> = [
        "CSM ID",
        "Confidence",
        "CSM q-value",
        "Crosslink q-value",
        "Crosslink type",
        "Topology",
        "Peptides",
        "Sequence",
        "Crosslinks",
        "Score",
        "Hyperscore",
        "Stub peaks",
        "Topology peaks",
        "Diagnostic ions",
        "Crosslinker",
        "Spectrum file",
        "Scan",
        "RT [min]",
    ]
    .iter()
    .map(|s| s.to_string())
    .collect();
    if ctx.ion_mobility {
        header.extend(MOBILITY_HEADERS.map(String::from));
    }
    header.extend(
        ["Charge", "Precursor m/z", "Calculated m/z", "Instrument m/z", "Experimental mass [Da]", "Calculated mass [Da]", "Mass error [ppm]"]
            .map(String::from),
    );
    header.extend(peptide_headers(blocks, true));
    wtr.write_record(&header)?;

    let linker_ions = ctx.settings.linker_ions();
    let (mut high, mut medium) = (0, 0);
    for m in rows {
        ctx.progress.add(1);
        let is_high = m.accepted(HIGH);
        if is_high {
            high += 1;
        } else {
            medium += 1;
        }
        let file = filenames.get(m.file_id).cloned().unwrap_or_else(|| m.file_id.to_string());
        let mut record = vec![
            m.psm_id.to_string(),
            (if is_high { "High" } else { "Medium" }).to_string(),
            m.spectrum_q.to_string(),
            m.crosslink_q.to_string(),
        ];
        record.extend(crosslink_columns(ctx, m));
        record.extend([
            fixed(rank_score(m), 2),
            fixed(m.hyperscore, 2),
            if ctx.settings.is_cleavable() { m.stub_peaks.to_string() } else { String::new() },
            m.species.as_deref().map(|s| s.topology_peaks.to_string()).unwrap_or_default(),
            super::crosslink_runner::diagnostic_names(&linker_ions, m.diagnostic).replace(';', ", "),
            linker.clone(),
            file,
            m.spec_id.clone(),
            fixed(m.rt as f64, 3),
        ]);
        // 1/K0, CCS, and the precursor's peak along 1/K0 (timsTOF)
        if ctx.ion_mobility {
            record.extend(mobility_columns(m));
        }
        record.extend([
            m.charge.to_string(),
            // the m/z of the precursor the match was made against (XNova's own from
            // the MS1 scans when `precursor` > 0), its calculated m/z, and the m/z
            // the spectrum's file records
            mz_text(m.expmass, m.charge),
            mz_text(m.calcmass, m.charge),
            recorded_mz(m.instrument_mz),
            fixed(m.expmass as f64, 4),
            fixed(m.calcmass as f64, 4),
            fixed(m.precursor_ppm as f64, 2),
        ]);
        record.extend(peptide_columns(ctx, m, blocks, true));
        wtr.write_record(&record)?;
    }
    wtr.flush()?;
    Ok((wtr.into_inner()?, high, medium))
}

/// The unique crosslinks of the CSMs accepted at 5%: their best CSM first, by
/// link (peptide pair, loop-link or multivalent species with its link sites,
/// modified forms apart, as `crosslink_q` counts them)
pub fn unique_crosslinks(matches: &[CrosslinkMatch]) -> Vec<Vec<&CrosslinkMatch>> {
    let mut groups: std::collections::HashMap<(u32, u16, u32, u16, u64), Vec<&CrosslinkMatch>> = Default::default();
    for m in matches.iter().filter(|m| m.accepted(MEDIUM)) {
        groups.entry(link_key(m)).or_default().push(m);
    }
    let mut rows: Vec<Vec<&CrosslinkMatch>> = groups.into_values().collect();
    for g in &mut rows {
        g.sort_by(|a, b| report_order(a, b));
    }
    // High before Medium, then by the crosslink q-value and the best CSM
    rows.sort_by(|a, b| {
        b[0].accepted(HIGH)
            .cmp(&a[0].accepted(HIGH))
            .then(a[0].crosslink_q.total_cmp(&b[0].crosslink_q))
            .then(report_order(a[0], b[0]))
    });
    rows
}

/// The unique-crosslink report: one row per crosslink of
/// [`unique_crosslinks`], and how many it holds at each confidence: `(bytes,
/// high, medium)`. `High`: one of its CSMs is accepted at 1% FDR, so `high` is
/// the count of unique crosslinks in the log and sage-gui. The scores, the
/// spectrum and the peptides' columns are those of its best CSM.
pub fn unique_report(ctx: &ExportContext, matches: &[CrosslinkMatch], filenames: &[String]) -> anyhow::Result<(Vec<u8>, usize, usize)> {
    let rows = unique_crosslinks(matches);
    let blocks = rows.iter().map(|g| members(g[0]).len()).max().unwrap_or(2).max(2);
    let linker = crosslinker(ctx);

    let mut wtr = csv::WriterBuilder::new().from_writer(vec![]);
    let mut header: Vec<String> = [
        "Confidence",
        "Crosslink q-value",
        "Best CSM q-value",
        "CSMs at 1% FDR",
        "CSMs at 5% FDR",
        "Crosslink type",
        "Topology",
        "Peptides",
        "Sequence",
        "Crosslinks",
        "Best score",
        "Best hyperscore",
        "Charges",
        "Calculated mass [Da]",
        "Calculated m/z",
    ]
    .iter()
    .map(|s| s.to_string())
    .collect();
    if ctx.ion_mobility {
        header.extend(["Ion mobility [1/K0]", "CCS [A^2]"].map(String::from));
    }
    header.extend(
        [
            "Spectrum files",
            "Crosslinker",
            "Best CSM ID",
            "Best CSM spectrum file",
            "Best CSM scan",
            "Best CSM charge",
            "Best CSM precursor m/z",
            "Best CSM calculated m/z",
            "Best CSM instrument m/z",
            "Best CSM mass error [ppm]",
        ]
        .map(String::from),
    );
    if ctx.ion_mobility {
        header.extend(BEST_MOBILITY_HEADERS.map(String::from));
    }
    header.extend(peptide_headers(blocks, false));
    wtr.write_record(&header)?;

    let (mut high, mut medium) = (0, 0);
    for g in rows {
        ctx.progress.add(1);
        let best = g[0];
        let is_high = best.accepted(HIGH);
        if is_high {
            high += 1;
        } else {
            medium += 1;
        }
        let charges: std::collections::BTreeSet<u8> = g.iter().map(|m| m.charge).collect();
        let files: std::collections::BTreeSet<usize> = g.iter().map(|m| m.file_id).collect();
        let file = filenames.get(best.file_id).cloned().unwrap_or_else(|| best.file_id.to_string());
        let mut record = vec![
            (if is_high { "High" } else { "Medium" }).to_string(),
            best.crosslink_q.to_string(),
            best.spectrum_q.to_string(),
            g.iter().filter(|m| m.accepted(HIGH)).count().to_string(),
            g.len().to_string(),
        ];
        record.extend(crosslink_columns(ctx, best));
        record.extend([
            fixed(rank_score(best), 2),
            fixed(best.hyperscore, 2),
            charges.iter().map(|z| z.to_string()).collect::<Vec<_>>().join(";"),
            // one calculated mass per crosslink (its peptides and links), at each
            // of its charges in the order of `Charges`
            fixed(best.calcmass as f64, 4),
            charges.iter().map(|&z| mz_text(best.calcmass, z)).collect::<Vec<_>>().join(";"),
        ]);
        if ctx.ion_mobility {
            // its ion mobility and CCS at each charge: the medians of its CSMs there
            record.extend([
                per_charge(&g, &charges, 4, |m| (m.ims > 0.0).then_some(m.ims as f64)),
                per_charge(&g, &charges, 2, |m| ccs(m.ims, m.expmass, m.charge)),
            ]);
        }
        record.extend([
            files.len().to_string(),
            linker.clone(),
            best.psm_id.to_string(),
            file,
            best.spec_id.clone(),
            best.charge.to_string(),
            mz_text(best.expmass, best.charge),
            mz_text(best.calcmass, best.charge),
            recorded_mz(best.instrument_mz),
            fixed(best.precursor_ppm as f64, 2),
        ]);
        if ctx.ion_mobility {
            record.extend(mobility_columns(best));
        }
        record.extend(peptide_columns(ctx, best, blocks, false));
        wtr.write_record(&record)?;
    }
    wtr.flush()?;
    Ok((wtr.into_inner()?, high, medium))
}

#[cfg(test)]
mod test {
    use super::super::crosslink_export::test::{csm, find, fixture};
    use super::super::crosslink_export::SpectrumFile;
    use super::*;
    use sage_core::crosslink::{CrosslinkSettings, PairClass, Reagent, Species};
    use sage_core::ion_series::Kind;
    use sage_core::mass::Tolerance;

    fn read(bytes: Vec<u8>) -> Vec<std::collections::HashMap<String, String>> {
        let mut rdr = csv::Reader::from_reader(bytes.as_slice());
        let header: Vec<String> = rdr.headers().unwrap().iter().map(String::from).collect();
        rdr.records()
            .map(|r| header.iter().cloned().zip(r.unwrap().iter().map(String::from)).collect())
            .collect()
    }

    #[test]
    fn report_of_pairs_loops_and_species() {
        let (db, statics, variables, proteins) = fixture();
        let settings = CrosslinkSettings { reagent: Some(Reagent::Dsso), ..Default::default() };
        let files = vec![SpectrumFile::from_name("run01.d")];
        let ctx = ExportContext {
            db: &db,
            settings: &settings,
            files: &files,
            proteins: &proteins,
            fasta_name: "test.fasta",
            fragment_tol: Tolerance::Ppm(-10.0, 10.0),
            ion_kinds: &[Kind::B, Kind::Y],
            static_mods: &statics,
            variable_mods: &variables,
            precursor_tol: Tolerance::Ppm(-10.0, 10.0),
            version: "test",
            progress: Default::default(),
            starts: Default::default(),
            ion_mobility: true,
        };
        // MAGLEK... starts at residue 1 of P11111 (ONE), CDKEFR at 5 of P22222 (TWO), STKPLEK at 16 of TWO
        let a = find(&db, "MAGLEKVSTAAM[+15.9949]QR", false);
        let b = find(&db, "C[+57.021465]DKEFR", false);
        let c = find(&db, "STKPLEK", false);
        let decoy = find(&db, "C[+57.021465]FEKDR", true);
        let mut pair = csm(a, Some(b), (5, 2), PairClass::TT, 1, 0.002);
        pair.spectrum_q = 0.004;
        let mut looped = csm(c, None, (6, 2), PairClass::TT, 1, 0.003);
        looped.spectrum_q = 0.002;
        looped.hyperscore = 33.0;
        looped.ims = 1.0123;
        // a1b1c: MAGLEK...'s K6 to CDKEFR's K3, and STKPLEK's K3 to MAGLEK...'s S8
        let mut chain = csm(a, Some(b), (5, 2), PairClass::TT, 1, 0.03);
        chain.kind = LinkKind::Multi;
        chain.spectrum_q = 0.03;
        chain.species = Some(Box::new(Species {
            peptides: vec![a, b, c],
            links: vec![(0, 5, 1, 2), (2, 2, 0, 7)],
            matched: vec![9, 6, 4],
            scores: vec![30.0, 20.0, 12.5],
            ..Default::default()
        }));
        let mut weak = csm(a, Some(b), (5, 2), PairClass::TT, 1, 0.2);
        weak.spectrum_q = 0.2;
        let mut false_pair = csm(a, Some(decoy), (5, 3), PairClass::TD, 1, 0.001);
        false_pair.spectrum_q = 0.001;
        let matches = vec![weak, chain, false_pair, pair, looped];
        let (bytes, high, medium) = csm_report(&ctx, &matches, &["run01.d".to_string()]).unwrap();
        let text = String::from_utf8(bytes.clone()).unwrap();
        let rows = read(bytes);
        assert_eq!((rows.len(), high, medium), (3, 2, 1), "targets at 5%, no decoys: {text}");
        // three peptide blocks: the species has three
        assert!(text.lines().next().unwrap().ends_with("Peptide C,Modified peptide C,Link sites C,Proteins C,Peptide start C,Protein link sites C,Score C,Matched ions C"));

        // best first: the loop-link (q 0.002), the pair (0.004), the species (0.03)
        let looped = &rows[0];
        assert_eq!(looped["Crosslink type"], "Loop-link");
        assert_eq!(looped["Confidence"], "High");
        assert_eq!(looped["Peptides"], "1");
        assert_eq!(looped["Link sites A"], "K3,K7");
        assert_eq!(looped["Peptide start A"], "16");
        assert_eq!(looped["Protein link sites A"], "K18,K22");
        assert_eq!(looped["Crosslinks"], "TWO_HUMAN:K18-TWO_HUMAN:K22");
        assert_eq!(looped["Score"], "33.00");
        assert_eq!(looped["Ion mobility [1/K0]"], "1.0123");
        assert_eq!(looped["Peptide B"], "");

        let pair = &rows[1];
        assert_eq!(pair["Crosslink type"], "Inter-protein");
        assert_eq!(pair["Topology"], "a1b");
        assert_eq!(pair["Sequence"], "MAGLEKVSTAAMQR-CDKEFR");
        assert_eq!(pair["Modified peptide A"], "MAGLEKVSTAAM[+15.9949]QR");
        assert_eq!(pair["Crosslinks"], "ONE_HUMAN:K6-TWO_HUMAN:K7");
        assert_eq!(pair["Proteins A"], "sp|P11111|ONE_HUMAN");
        assert_eq!((pair["Link sites A"].as_str(), pair["Protein link sites B"].as_str()), ("K6", "K7"));
        assert_eq!(pair["Score"], "20.00", "the weaker peptide's");
        assert_eq!((pair["Score A"].as_str(), pair["Score B"].as_str(), pair["Matched ions B"].as_str()), ("30.00", "20.00", "6"));
        assert_eq!(pair["Crosslinker"], "DSSO");
        assert_eq!(pair["Spectrum file"], "run01.d");
        assert_eq!(pair["Peptide C"], "");

        let chain = &rows[2];
        assert_eq!(chain["Confidence"], "Medium");
        assert_eq!(chain["Crosslink type"], "Multivalent");
        assert_eq!(chain["Topology"], "a1b1c");
        assert_eq!(chain["Peptides"], "3");
        assert_eq!(chain["Sequence"], "MAGLEKVSTAAMQR-CDKEFR-STKPLEK");
        assert_eq!(chain["Crosslinks"], "ONE_HUMAN:K6-TWO_HUMAN:K7; TWO_HUMAN:K18-ONE_HUMAN:S8");
        assert_eq!((chain["Peptide C"].as_str(), chain["Link sites C"].as_str(), chain["Protein link sites C"].as_str()), ("STKPLEK", "K3", "K18"));
        assert_eq!((chain["Score C"].as_str(), chain["Matched ions C"].as_str()), ("12.50", "4"));
        assert_eq!((chain["Link sites A"].as_str(), chain["Protein link sites A"].as_str()), ("K6,S8", "K6,S8"), "a peptide with two links");

        // nothing at 5%: a header with two peptide blocks
        let (bytes, high, medium) = csm_report(&ctx, &[], &[]).unwrap();
        assert_eq!((high, medium), (0, 0));
        let text = String::from_utf8(bytes).unwrap();
        assert_eq!(text.lines().count(), 1);
        assert!(text.contains("Matched ions B") && !text.contains("Peptide C"));
        assert_eq!(short_name("sp|P04050|RPB1_YEAST"), "RPB1_YEAST");
        assert_eq!(short_name("custom_protein"), "custom_protein");
    }

    /// The confidence needs both q-values, and the unique-crosslink report
    /// has one row per crosslink, with the counts the log gives
    #[test]
    fn confidence_takes_both_q_values_and_unique_crosslinks_are_counted_once() {
        let (db, statics, variables, proteins) = fixture();
        let settings = CrosslinkSettings::default();
        let files = vec![SpectrumFile::from_name("run01.raw"), SpectrumFile::from_name("run02.raw")];
        let ctx = ExportContext {
            db: &db,
            settings: &settings,
            files: &files,
            proteins: &proteins,
            fasta_name: "test.fasta",
            fragment_tol: Tolerance::Ppm(-10.0, 10.0),
            ion_kinds: &[Kind::B, Kind::Y],
            static_mods: &statics,
            variable_mods: &variables,
            precursor_tol: Tolerance::Ppm(-10.0, 10.0),
            version: "test",
            progress: Default::default(),
            starts: Default::default(),
            ion_mobility: true,
        };
        let a = find(&db, "MAGLEKVSTAAM[+15.9949]QR", false);
        let b = find(&db, "C[+57.021465]DKEFR", false);
        let c = find(&db, "STKPLEK", false);
        let names = ["run01.raw".to_string(), "run02.raw".to_string()];
        // one pair seen three times: at 1%, at 5% only (CSM q 3%), and in the second file at 1%
        let mut pair1 = csm(a, Some(b), (5, 2), PairClass::TT, 1, 0.002);
        pair1.psm_id = 11;
        pair1.hyperscore = 50.0;
        let mut pair2 = pair1.clone();
        pair2.psm_id = 12;
        pair2.spectrum_q = 0.03;
        pair2.charge = 3;
        let mut pair3 = pair1.clone();
        pair3.psm_id = 13;
        pair3.file_id = 1;
        pair3.spectrum_q = 0.004;
        // a loop-link whose CSM is at 1% but whose crosslink is at 2%: Medium, not High
        let mut looped = csm(c, None, (6, 2), PairClass::TT, 1, 0.02);
        looped.psm_id = 21;
        looped.spectrum_q = 0.004;
        // a CSM at 2% whose crosslink is at 20%: in neither report
        let mut weak = csm(c, None, (2, 6), PairClass::TT, 1, 0.2);
        weak.psm_id = 31;
        weak.spectrum_q = 0.02;
        let matches = vec![weak, looped, pair2, pair1, pair3];

        let (bytes, high, medium) = csm_report(&ctx, &matches, &names).unwrap();
        let rows = read(bytes);
        assert_eq!((rows.len(), high, medium), (4, 2, 2), "both q-values at 5%; High: both at 1%");
        let confidence = |id: &str| rows.iter().find(|r| r["CSM ID"] == id).map(|r| r["Confidence"].clone());
        assert_eq!(confidence("11").as_deref(), Some("High"));
        assert_eq!(confidence("13").as_deref(), Some("High"));
        assert_eq!(confidence("12").as_deref(), Some("Medium"), "the CSM's own q-value at 3%");
        assert_eq!(confidence("21").as_deref(), Some("Medium"), "the crosslink's q-value at 2%");
        assert_eq!(confidence("31"), None);
        assert_eq!(rows.iter().take(2).map(|r| r["Confidence"].as_str()).collect::<Vec<_>>(), ["High", "High"]);

        let (bytes, high, medium) = unique_report(&ctx, &matches, &names).unwrap();
        let rows = read(bytes);
        assert_eq!((rows.len(), high, medium), (2, 1, 1), "one row per crosslink");
        let pair = &rows[0];
        assert_eq!(pair["Confidence"], "High");
        assert_eq!(pair["Crosslink type"], "Inter-protein");
        assert_eq!((pair["CSMs at 1% FDR"].as_str(), pair["CSMs at 5% FDR"].as_str()), ("2", "3"));
        assert_eq!(pair["Charges"], "3;4");
        assert_eq!(pair["Spectrum files"], "2");
        assert_eq!(pair["Best CSM ID"], "11", "the best: High, lowest CSM q-value");
        assert_eq!(pair["Best CSM spectrum file"], "run01.raw");
        assert_eq!(pair["Crosslinks"], "ONE_HUMAN:K6-TWO_HUMAN:K7");
        assert_eq!(pair["Link sites B"], "K3");
        assert!(!pair.contains_key("Score A"), "no per-peptide scores");
        let looped = &rows[1];
        assert_eq!((looped["Confidence"].as_str(), looped["Crosslink type"].as_str()), ("Medium", "Loop-link"));
        assert_eq!((looped["CSMs at 1% FDR"].as_str(), looped["CSMs at 5% FDR"].as_str()), ("0", "1"));
        assert_eq!(unique_crosslinks(&matches).len(), 2);
    }

    /// Both reports give the m/z of the precursor a match was made against,
    /// the calculated m/z and the m/z the spectrum's file records; Thermo
    /// data has no ion mobility, and the reports no ion mobility columns
    #[test]
    fn reports_give_the_precursor_calculated_and_instrument_mz() {
        let (db, statics, variables, proteins) = fixture();
        let settings = CrosslinkSettings::default();
        let files = vec![SpectrumFile::from_name("run01.raw")];
        let ctx = ExportContext {
            db: &db,
            settings: &settings,
            files: &files,
            proteins: &proteins,
            fasta_name: "test.fasta",
            fragment_tol: Tolerance::Ppm(-10.0, 10.0),
            ion_kinds: &[Kind::B, Kind::Y],
            static_mods: &statics,
            variable_mods: &variables,
            precursor_tol: Tolerance::Ppm(-10.0, 10.0),
            version: "test",
            progress: Default::default(),
            starts: Default::default(),
            ion_mobility: false,
        };
        let no_mobility = |row: &std::collections::HashMap<String, String>| {
            !row.keys().any(|k| k.contains("mobility") || k.contains("CCS") || k.contains("1/K0"))
        };
        let a = find(&db, "MAGLEKVSTAAM[+15.9949]QR", false);
        let b = find(&db, "C[+57.021465]DKEFR", false);
        let names = ["run01.raw".to_string()];
        // 2500 Da at 4+, a precursor XNova found in the MS1 scans: the instrument
        // recorded the second isotope peak, a quarter of a neutron higher
        let mut best = csm(a, Some(b), (5, 2), PairClass::TT, 1, 0.002);
        best.psm_id = 11;
        best.hyperscore = 50.0;
        best.precursor = 1;
        best.instrument_mz = 626.25812;
        // the same crosslink at 3+, the instrument's precursor
        let mut other = best.clone();
        other.psm_id = 12;
        other.spectrum_q = 0.004;
        other.hyperscore = 40.0;
        other.charge = 3;
        other.precursor = 0;
        other.instrument_mz = 834.34061;
        let matches = vec![other, best];

        let (bytes, ..) = csm_report(&ctx, &matches, &names).unwrap();
        let rows = read(bytes);
        assert!(no_mobility(&rows[0]), "{:?}", rows[0].keys());
        let row = rows.iter().find(|r| r["CSM ID"] == "11").unwrap();
        // (2500 + 4 x 1.0072764) / 4 and (2500.001 + 4 x 1.0072764) / 4
        assert_eq!(
            [&row["Charge"], &row["Precursor m/z"], &row["Calculated m/z"], &row["Instrument m/z"]],
            ["4", "626.00728", "626.00752", "626.25812"]
        );
        assert_eq!((row["Experimental mass [Da]"].as_str(), row["Calculated mass [Da]"].as_str()), ("2500.0000", "2500.0010"));
        let row = rows.iter().find(|r| r["CSM ID"] == "12").unwrap();
        assert_eq!([&row["Precursor m/z"], &row["Calculated m/z"]], ["834.34061", "834.34094"]);

        let (bytes, ..) = unique_report(&ctx, &matches, &names).unwrap();
        let rows = read(bytes);
        assert_eq!(rows.len(), 1);
        assert!(no_mobility(&rows[0]), "{:?}", rows[0].keys());
        let row = &rows[0];
        assert_eq!(row["Charges"], "3;4");
        assert_eq!((row["Calculated mass [Da]"].as_str(), row["Calculated m/z"].as_str()), ("2500.0010", "834.34094;626.00752"));
        assert_eq!(row["Best CSM ID"], "11");
        assert_eq!(
            [
                &row["Best CSM charge"],
                &row["Best CSM precursor m/z"],
                &row["Best CSM calculated m/z"],
                &row["Best CSM instrument m/z"],
                &row["Best CSM mass error [ppm]"],
            ],
            ["4", "626.00728", "626.00752", "626.25812", "0.40"]
        );
    }

    /// Both reports give each match's 1/K0, CCS and peak along 1/K0; the
    /// unique report gives a crosslink's 1/K0 and CCS at each of its charges
    /// (the medians of its CSMs there) and its best CSM's
    #[test]
    fn reports_give_ion_mobility_ccs_and_the_peak() {
        let (db, statics, variables, proteins) = fixture();
        let settings = CrosslinkSettings::default();
        let files = vec![SpectrumFile::from_name("run01.d")];
        let ctx = ExportContext {
            db: &db,
            settings: &settings,
            files: &files,
            proteins: &proteins,
            fasta_name: "test.fasta",
            fragment_tol: Tolerance::Ppm(-10.0, 10.0),
            ion_kinds: &[Kind::B, Kind::Y],
            static_mods: &statics,
            variable_mods: &variables,
            precursor_tol: Tolerance::Ppm(-10.0, 10.0),
            version: "test",
            progress: Default::default(),
            starts: Default::default(),
            ion_mobility: true,
        };
        let a = find(&db, "MAGLEKVSTAAM[+15.9949]QR", false);
        let b = find(&db, "C[+57.021465]DKEFR", false);
        let names = ["run01.d".to_string()];
        let peak = sage_core::spectrum::MobilityPeak { start: 0.9505, end: 0.9721, fwhm: 0.0127 };
        let mut best = csm(a, Some(b), (5, 2), PairClass::TT, 1, 0.002);
        (best.psm_id, best.hyperscore, best.ims, best.ims_peak) = (11, 50.0, 0.9612, Some(peak));
        // the same crosslink at 3+ twice (no peak measured), and at 4+ without an ion mobility
        let mut three = best.clone();
        (three.psm_id, three.hyperscore, three.charge, three.ims, three.ims_peak) = (12, 40.0, 3, 1.0315, None);
        let mut three_again = three.clone();
        (three_again.psm_id, three_again.hyperscore, three_again.ims) = (13, 39.0, 1.0401);
        let mut no_ims = best.clone();
        (no_ims.psm_id, no_ims.hyperscore, no_ims.ims, no_ims.ims_peak) = (14, 30.0, 0.0, None);
        // another crosslink, without any ion mobility (e.g. Orbitrap data)
        let mut looped = csm(a, None, (5, 7), PairClass::TT, 1, 0.003);
        (looped.psm_id, looped.hyperscore) = (15, 20.0);
        let matches = vec![three, best, three_again, no_ims, looped];
        let ccs = |ims: f32, z: u8| sage_core::spectrum::ccs(ims as f64, sage_core::spectral_library::precursor_mz(2500.0, z), z);

        let (bytes, ..) = csm_report(&ctx, &matches, &names).unwrap();
        let rows = read(bytes);
        let row = |id: &str| rows.iter().find(|r| r["CSM ID"] == id).unwrap();
        let columns = ["Ion mobility [1/K0]", "CCS [A^2]", "Ion mobility start [1/K0]", "Ion mobility end [1/K0]", "Ion mobility FWHM [1/K0]"];
        let im = |id: &str| columns.iter().map(|c| row(id)[*c].clone()).collect::<Vec<_>>();
        assert_eq!(im("11"), ["0.9612", &format!("{:.2}", ccs(0.9612, 4)), "0.9505", "0.9721", "0.0127"]);
        assert_eq!(im("12"), ["1.0315", &format!("{:.2}", ccs(1.0315, 3)), "", "", ""]);
        assert_eq!(im("14"), ["", "", "", "", ""]);
        // a CSM of 2500 Da at 4+ (m/z 626.0073) and 0.9612: 774.2 A^2
        assert!((ccs(0.9612, 4) - 774.22).abs() < 0.01, "{}", ccs(0.9612, 4));

        let (bytes, ..) = unique_report(&ctx, &matches, &names).unwrap();
        let rows = read(bytes);
        let pair = rows.iter().find(|r| r["Best CSM ID"] == "11").unwrap();
        assert_eq!(pair["Charges"], "3;4");
        // 3+: the median of 1.0315 and 1.0401; 4+: 0.9612 (the CSM without one left out)
        assert_eq!(pair["Ion mobility [1/K0]"], "1.0358;0.9612");
        let ccs3 = 0.5 * (ccs(1.0315, 3) + ccs(1.0401, 3));
        assert_eq!(pair["CCS [A^2]"], format!("{ccs3:.2};{:.2}", ccs(0.9612, 4)));
        let best_columns = [
            "Best CSM ion mobility [1/K0]",
            "Best CSM CCS [A^2]",
            "Best CSM ion mobility start [1/K0]",
            "Best CSM ion mobility end [1/K0]",
            "Best CSM ion mobility FWHM [1/K0]",
        ];
        assert_eq!(
            best_columns.iter().map(|c| pair[*c].clone()).collect::<Vec<_>>(),
            ["0.9612", &format!("{:.2}", ccs(0.9612, 4)), "0.9505", "0.9721", "0.0127"]
        );
        let looped = rows.iter().find(|r| r["Best CSM ID"] == "15").unwrap();
        assert_eq!([&looped["Ion mobility [1/K0]"], &looped["CCS [A^2]"], &looped["Best CSM CCS [A^2]"]], ["", "", ""]);
    }
}
