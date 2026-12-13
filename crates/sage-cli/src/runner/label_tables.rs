//! FragPipe's label tables (IonQuant's, for SILAC, dimethyl and other MS1
//! labels), per sample of the experiment design, with the columns FragPipe's
//! documentation gives them ("Guide to FragPipe results"); reimplemented from
//! the documentation and IonQuant's changelog, no IonQuant code:
//!
//! - `ion_label_quant.tsv`: one row per peptide ion (light form and charge)
//!   the sample identified in any channel: each channel's modified peptide
//!   (blank where that channel was not identified), intensity, traced MS1
//!   scans, isotopes, apex retention time (seconds), log10 Kullback-Leibler
//!   divergence of its isotope envelope and best PSM probability (1 - PEP);
//!   the log2 ratios ML, HL, HM and the Pearson correlations LM, LH, MH of
//!   the channels' traces;
//! - `peptide_label_quant.tsv`: per modified peptide, the log2 ratios of its
//!   ions' summed intensities, over the ions that have both channels of the
//!   ratio; best correlations and probabilities;
//! - `protein_label_quant.tsv`: per protein group, the number of ion ratios
//!   and their median, the ions' peptides picked by Peptide-protein
//!   uniqueness (unique+razor, unique or all, as the label-free tables).
//!
//! With `normalize` (on by default) every level's log2 ratios are centred as
//! IonQuant's are (its changelog, 1.5.5): on the median of the ratios within
//! 1.5-fold ([`sage_core::silac::centre`]). Light, medium and heavy are
//! `Light`, `Medium`, `Heavy` (L, M, H); other channel names keep their own.
//! A sample's intensities are summed over its runs (fractions).

use super::lfq_tables::ProteinInfo;
use super::silac_tables::Groups;
use sage_core::database::IndexedDatabase;
use sage_core::ms1quant::proteins::Design;
use sage_core::ms1quant::Uniqueness;
use sage_core::peptide::Peptide;
use sage_core::silac::{self, pair_index, Labels, SilacQuant};
use std::collections::{BTreeMap, BTreeSet, HashMap};

/// A linear PSM to quantify
#[derive(Clone, Debug)]
pub(super) struct LinearPsm {
    /// Its light form, as `results.sage.tsv` writes peptides
    pub name: String,
    pub light: Peptide,
    pub channel: u8,
    pub charge: u8,
    pub file_id: usize,
    pub rt: f32,
    pub ims: f32,
    pub score: f32,
    /// 1 - posterior error probability
    pub probability: f32,
    /// The peptide's proteins (`;`-separated)
    pub proteins: String,
    /// Its protein groups (`/` within a group)
    pub groups: Vec<String>,
    /// Its MS2 scan's FAIMS compensation voltage (`None` without FAIMS)
    pub faims_cv: Option<f32>,
}

/// What the tables are made from
pub(super) struct Context<'a> {
    pub db: &'a IndexedDatabase,
    pub labels: &'a Labels,
    pub psms: &'a [LinearPsm],
    /// Per peptide ion, with details; `identifications` index `psms`
    pub quants: &'a [SilacQuant],
    pub design: &'a Design,
    pub groups: &'a Groups,
    /// FASTA header fields by accession
    pub info: &'a HashMap<String, ProteinInfo>,
    pub uniqueness: Uniqueness,
    pub normalize: bool,
}

/// One sample's three tables and their row counts
pub(super) struct Tables {
    pub ion: Vec<u8>,
    pub peptide: Vec<u8>,
    pub protein: Vec<u8>,
    pub rows: (usize, usize, usize),
}

/// Channel names as the tables' headers give them (`Light`, `Medium`,
/// `Heavy`), and their letters in ratio and correlation columns (`L`, `M`,
/// `H`; the whole names if two share a first letter)
pub(super) fn channel_names(names: &[String]) -> (Vec<String>, Vec<String>) {
    let capital = |s: &str| {
        let mut c = s.chars();
        match c.next() {
            Some(f) => f.to_uppercase().chain(c).collect::<String>(),
            None => String::new(),
        }
    };
    let shown: Vec<String> = names.iter().map(|n| capital(n)).collect();
    let letters: Vec<String> = shown.iter().map(|n| n.chars().next().map(String::from).unwrap_or_default()).collect();
    let distinct = letters.iter().collect::<BTreeSet<_>>().len() == letters.len();
    let letters = if distinct { letters } else { shown.clone() };
    (shown, letters)
}

/// A sample's name as a folder name
pub(super) fn folder_name(sample: &str) -> String {
    let name: String = sample
        .chars()
        .map(|c| if c.is_ascii_alphanumeric() || matches!(c, '-' | '_' | '.') { c } else { '_' })
        .collect();
    match name.trim_matches('.') {
        "" => "sample".to_string(),
        n => n.to_string(),
    }
}

fn float(x: f64) -> String {
    if x == 0.0 {
        "0".to_string()
    } else {
        ryu::Buffer::new().format(x).to_string()
    }
}

fn fixed(x: Option<f64>) -> String {
    x.map(|x| format!("{x:.4}")).unwrap_or_default()
}

/// Median of finite values
fn median(values: &mut [f64]) -> Option<f64> {
    if values.is_empty() {
        return None;
    }
    values.sort_by(f64::total_cmp);
    let n = values.len();
    Some(if n % 2 == 1 { values[n / 2] } else { (values[n / 2 - 1] + values[n / 2]) / 2.0 })
}

/// One peptide ion of the sample
struct Ion {
    /// Its first (best) PSM
    psm: usize,
    /// Its peptide sequence's index in the groups
    sequence: usize,
    intensity: Vec<f64>,
    /// Per ratio pair
    log2: Vec<Option<f64>>,
    /// Per correlation pair
    correlation: Vec<Option<f64>>,
    scans: Vec<u32>,
    isotopes: Vec<u8>,
    /// Seconds
    apex: Vec<Option<f64>>,
    log10_kl: Vec<Option<f64>>,
    probability: Vec<Option<f32>>,
    /// The channels' modified peptides, blank where not identified
    states: Vec<String>,
}

/// The tables of sample `sample`
pub(super) fn tables(ctx: &Context, sample: usize) -> anyhow::Result<Tables> {
    let db = ctx.db;
    let n_ch = ctx.labels.len();
    let (names, letters) = channel_names(&ctx.labels.names);
    // FragPipe's order: ML, HL, HM (numerator, then denominator); LM, LH, MH
    let ratio_pairs: Vec<(usize, usize)> = (1..n_ch).flat_map(|i| (0..i).map(move |j| (i, j))).collect();
    let correlation_pairs: Vec<(usize, usize)> = (0..n_ch).flat_map(|a| (a + 1..n_ch).map(move |b| (a, b))).collect();
    let runs = &ctx.design.samples[sample].runs;
    let sequence_of = |psm: &LinearPsm| ctx.groups.index.get(&String::from_utf8_lossy(&psm.light.sequence).into_owned()).copied();

    let mut ions: Vec<Ion> = Vec::new();
    for q in ctx.quants {
        let own: Vec<usize> =
            q.identifications.iter().copied().filter(|&i| ctx.design.run_sample.get(ctx.psms[i].file_id) == Some(&Some(sample))).collect();
        let (Some(&best), Some(sequence)) = (own.first(), sequence_of(&ctx.psms[q.identifications[0]])) else { continue };
        let light = &ctx.psms[best].light;
        let mut intensity = vec![0.0f64; n_ch];
        for &r in runs {
            for (c, x) in intensity.iter_mut().enumerate() {
                *x += q.areas.get(r).map_or(0.0, |a| a[c]);
            }
        }
        let mut probability: Vec<Option<f32>> = vec![None; n_ch];
        for &i in &own {
            let p = &ctx.psms[i];
            let slot = &mut probability[p.channel as usize];
            *slot = Some(slot.map_or(p.probability, |x| x.max(p.probability)));
        }
        let states = (0..n_ch)
            .map(|c| match probability[c] {
                Some(_) => ctx.labels.state(light, c as u8).map(|p| p.display(&db.modifications).to_string()).unwrap_or_default(),
                None => String::new(),
            })
            .collect();
        let log2 = ratio_pairs
            .iter()
            .map(|&(i, j)| (intensity[i] > 0.0 && intensity[j] > 0.0).then(|| (intensity[i] / intensity[j]).log2()))
            .collect();
        let area = |r: usize, c: usize| q.areas.get(r).map_or(0.0, |a| a[c]);
        // a pair's correlation: in the sample's run with the most of both
        let correlation = correlation_pairs
            .iter()
            .map(|&(a, b)| {
                let run = runs
                    .iter()
                    .copied()
                    .filter(|&r| area(r, a) > 0.0 && area(r, b) > 0.0)
                    .max_by(|&x, &y| (area(x, a) + area(x, b)).total_cmp(&(area(y, a) + area(y, b))))?;
                let r = *q.correlations.get(run)?.get(pair_index(a, b, n_ch))?;
                r.is_finite().then_some(r as f64)
            })
            .collect();
        let mut ion = Ion {
            psm: best,
            sequence,
            intensity,
            log2,
            correlation,
            scans: vec![0; n_ch],
            isotopes: vec![0; n_ch],
            apex: vec![None; n_ch],
            log10_kl: vec![None; n_ch],
            probability,
            states,
        };
        for c in 0..n_ch {
            ion.scans[c] = runs.iter().filter_map(|&r| q.channels.get(r).map(|x| x[c].scans)).sum();
            ion.isotopes[c] = runs.iter().filter_map(|&r| q.channels.get(r).map(|x| x[c].isotopes)).max().unwrap_or(0);
            // apex and envelope of the run with the most of this channel
            let run = runs.iter().copied().filter(|&r| area(r, c) > 0.0).max_by(|&x, &y| area(x, c).total_cmp(&area(y, c)));
            if let Some(peak) = run.and_then(|r| q.channels.get(r)).map(|x| &x[c]) {
                ion.apex[c] = Some(peak.apex_rt as f64 * 60.0).filter(|x| x.is_finite());
                ion.log10_kl[c] = Some(peak.kl).filter(|x| x.is_finite()).map(|x| x.max(1e-9).log10());
            }
        }
        ions.push(ion);
    }
    let centre = |values: &mut Vec<Vec<Option<f64>>>| {
        if !ctx.normalize {
            return;
        }
        let pairs = values.first().map_or(0, Vec::len);
        for k in 0..pairs {
            let shift = silac::centre(&values.iter().filter_map(|v| v[k]).collect::<Vec<_>>());
            for v in values.iter_mut() {
                if let Some(x) = &mut v[k] {
                    *x -= shift;
                }
            }
        }
    };
    let mut ion_ratios: Vec<Vec<Option<f64>>> = ions.iter().map(|i| i.log2.clone()).collect();
    centre(&mut ion_ratios);
    for (ion, ratios) in ions.iter_mut().zip(ion_ratios) {
        ion.log2 = ratios;
    }

    // the protein columns of a peptide: its razor protein, and the others
    let protein_info = |acc: &str| ctx.info.get(acc).cloned().unwrap_or_else(|| ProteinInfo { protein_id: acc.to_string(), ..Default::default() });
    let first = |group: &str| group.split('/').next().unwrap_or(group).to_string();
    let protein_columns = |representative: &str, others: &BTreeSet<String>| -> Vec<String> {
        let p = protein_info(representative);
        let mut mapped = others.clone();
        mapped.remove(representative);
        let genes: BTreeSet<String> = mapped.iter().map(|a| protein_info(a).gene).filter(|g| !g.is_empty() && *g != p.gene).collect();
        vec![
            representative.to_string(),
            p.protein_id,
            p.entry_name,
            p.gene,
            p.description,
            genes.into_iter().collect::<Vec<_>>().join(", "),
            mapped.into_iter().collect::<Vec<_>>().join(", "),
        ]
    };
    let peptide_proteins = |sequence: usize| -> Vec<String> {
        let representative = ctx.groups.razor[sequence].map(|g| first(&ctx.groups.sets.groups[g])).unwrap_or_default();
        protein_columns(&representative, &ctx.groups.proteins[sequence])
    };
    let protein_tail = ["Protein", "Protein ID", "Entry Name", "Gene", "Protein Description", "Mapped Genes", "Mapped Proteins"];

    // ion_label_quant.tsv
    let mut order: Vec<usize> = (0..ions.len()).collect();
    let key = |i: usize| {
        let p = &ctx.psms[ions[i].psm];
        (String::from_utf8_lossy(&p.light.sequence).into_owned(), p.name.clone(), p.charge)
    };
    order.sort_by_key(|&i| key(i));
    let mut w = csv::WriterBuilder::new().delimiter(b'\t').from_writer(vec![]);
    let mut header: Vec<String> = ["Peptide Sequence", "Modified Peptide", "Peptide Length", "Charge", "Label Count"].map(String::from).to_vec();
    header.extend(names.iter().map(|n| format!("{n} Modified Peptide")));
    header.extend(names.iter().map(|n| format!("{n} Intensity")));
    header.extend(ratio_pairs.iter().map(|&(i, j)| format!("Log2 Ratio {}{}", letters[i], letters[j])));
    header.extend(correlation_pairs.iter().map(|&(a, b)| format!("Pearson Correlation {}{}", letters[a], letters[b])));
    for column in ["Traced Scans", "Isotopes", "Apex Retention Time", "Log10 KL", "PeptideProphet Probability"] {
        header.extend(names.iter().map(|n| format!("{n} {column}")));
    }
    header.extend(protein_tail.map(String::from));
    w.write_record(&header)?;
    for &i in &order {
        let ion = &ions[i];
        let p = &ctx.psms[ion.psm];
        let sequence = String::from_utf8_lossy(&p.light.sequence).into_owned();
        let mut record = vec![
            sequence.clone(),
            p.name.clone(),
            sequence.len().to_string(),
            p.charge.to_string(),
            ctx.labels.label_count(&p.light).to_string(),
        ];
        record.extend(ion.states.iter().cloned());
        record.extend(ion.intensity.iter().map(|&x| float(x)));
        record.extend(ion.log2.iter().map(|&x| fixed(x)));
        record.extend(ion.correlation.iter().map(|&x| fixed(x)));
        record.extend(ion.scans.iter().map(u32::to_string));
        record.extend(ion.isotopes.iter().map(u8::to_string));
        record.extend(ion.apex.iter().map(|x| x.map(|x| format!("{x:.2}")).unwrap_or_default()));
        record.extend(ion.log10_kl.iter().map(|&x| fixed(x)));
        record.extend(ion.probability.iter().map(|x| x.map(|x| format!("{x:.4}")).unwrap_or_default()));
        record.extend(peptide_proteins(ion.sequence));
        w.write_record(&record)?;
    }
    let ion_bytes = w.into_inner()?;

    // peptide_label_quant.tsv: the ions of each modified peptide
    let mut peptides: BTreeMap<(String, String), Vec<usize>> = BTreeMap::new();
    for &i in &order {
        let (sequence, name, _) = key(i);
        peptides.entry((sequence, name)).or_default().push(i);
    }
    let mut peptide_ratios: Vec<Vec<Option<f64>>> = peptides
        .values()
        .map(|members| {
            // both channels from the same ions: an ion missing one of them
            // would pair one charge state's light with another's heavy
            ratio_pairs
                .iter()
                .map(|&(i, j)| {
                    let (a, b) = members
                        .iter()
                        .map(|&m| (ions[m].intensity[i], ions[m].intensity[j]))
                        .filter(|&(a, b)| a > 0.0 && b > 0.0)
                        .fold((0.0, 0.0), |(x, y), (a, b)| (x + a, y + b));
                    (a > 0.0 && b > 0.0).then(|| (a / b).log2())
                })
                .collect()
        })
        .collect();
    centre(&mut peptide_ratios);
    let mut w = csv::WriterBuilder::new().delimiter(b'\t').from_writer(vec![]);
    let mut header: Vec<String> = ["Peptide Sequence", "Modified Peptide", "Peptide Length", "Charges", "Label Count"].map(String::from).to_vec();
    header.extend(names.iter().map(|n| format!("{n} Modified Peptide")));
    header.extend(ratio_pairs.iter().map(|&(i, j)| format!("Log2 Ratio {}{}", letters[i], letters[j])));
    header.extend(correlation_pairs.iter().map(|&(a, b)| format!("Best Pearson Correlation {}{}", letters[a], letters[b])));
    header.extend(names.iter().map(|n| format!("Best {n} PeptideProphet Probability")));
    header.extend(protein_tail.map(String::from));
    w.write_record(&header)?;
    for (((sequence, name), members), ratios) in peptides.iter().zip(&peptide_ratios) {
        let p = &ctx.psms[ions[members[0]].psm];
        let charges: BTreeSet<u8> = members.iter().map(|&i| ctx.psms[ions[i].psm].charge).collect();
        let mut record = vec![
            sequence.clone(),
            name.clone(),
            sequence.len().to_string(),
            charges.iter().map(u8::to_string).collect::<Vec<_>>().join(", "),
            ctx.labels.label_count(&p.light).to_string(),
        ];
        for c in 0..n_ch {
            record.push(members.iter().map(|&i| ions[i].states[c].clone()).find(|s| !s.is_empty()).unwrap_or_default());
        }
        record.extend(ratios.iter().map(|&x| fixed(x)));
        for k in 0..correlation_pairs.len() {
            let best = members.iter().filter_map(|&i| ions[i].correlation[k]).fold(None, |a: Option<f64>, x| Some(a.map_or(x, |a| a.max(x))));
            record.push(fixed(best));
        }
        for c in 0..n_ch {
            let best = members.iter().filter_map(|&i| ions[i].probability[c]).fold(None, |a: Option<f32>, x| Some(a.map_or(x, |a| a.max(x))));
            record.push(best.map(|x| format!("{x:.4}")).unwrap_or_default());
        }
        record.extend(peptide_proteins(ions[members[0]].sequence));
        w.write_record(&record)?;
    }
    let peptide_bytes = w.into_inner()?;

    // protein_label_quant.tsv: the ion ratios of each group's peptides
    let mut by_group: BTreeMap<String, (usize, Vec<usize>)> = BTreeMap::new();
    for (i, ion) in ions.iter().enumerate() {
        for g in ctx.groups.counted(ion.sequence, ctx.uniqueness) {
            let group = &ctx.groups.sets.groups[g];
            if group.is_empty() || group.starts_with(&db.decoy_tag) {
                continue;
            }
            by_group.entry(group.clone()).or_insert_with(|| (g, Vec::new())).1.push(i);
        }
    }
    let mut medians: Vec<Vec<Option<f64>>> = Vec::new();
    let mut counts: Vec<Vec<usize>> = Vec::new();
    for (_, members) in by_group.values() {
        let mut row = Vec::new();
        let mut n = Vec::new();
        for k in 0..ratio_pairs.len() {
            let mut values: Vec<f64> = members.iter().filter_map(|&i| ions[i].log2[k]).collect();
            n.push(values.len());
            row.push(median(&mut values));
        }
        medians.push(row);
        counts.push(n);
    }
    centre(&mut medians);
    let mut w = csv::WriterBuilder::new().delimiter(b'\t').from_writer(vec![]);
    let mut header: Vec<String> = protein_tail.map(String::from).to_vec();
    header.extend(ratio_pairs.iter().map(|&(i, j)| format!("Ratios {}{}", letters[i], letters[j])));
    header.extend(ratio_pairs.iter().map(|&(i, j)| format!("Median Log2 Ratios {}{}", letters[i], letters[j])));
    w.write_record(&header)?;
    for (((group, (g, members)), row), n) in by_group.iter().zip(&medians).zip(&counts) {
        let mut others: BTreeSet<String> = ctx.groups.sets.groups[*g].split('/').map(str::to_string).collect();
        for &i in members {
            others.extend(ctx.groups.proteins[ions[i].sequence].iter().cloned());
        }
        let mut record = protein_columns(&first(group), &others);
        record.extend(n.iter().map(usize::to_string));
        record.extend(row.iter().map(|&x| fixed(x)));
        w.write_record(&record)?;
    }
    let protein_bytes = w.into_inner()?;

    Ok(Tables { ion: ion_bytes, peptide: peptide_bytes, protein: protein_bytes, rows: (ions.len(), peptides.len(), by_group.len()) })
}

#[cfg(test)]
mod test {
    use super::*;
    use sage_core::database::Builder;
    use sage_core::fasta::Fasta;
    use sage_core::silac::ChannelPeak;

    const FASTA: &str = ">sp|P1|ONE_HUMAN Protein one OS=Homo sapiens OX=9606 GN=ONE PE=1 SV=1\nMAGEFGHRDEPTIDEK\n\
        >sp|P2|TWO_HUMAN Protein two OS=Homo sapiens OX=9606 GN=TWO PE=1 SV=1\nLLLLRDEPTIDEK\n";

    /// A SILAC triplex database, and the PSMs: DEPTIDEK (shared by P1 and
    /// P2) light and heavy, MAGEFGHR light
    fn setup() -> (IndexedDatabase, Vec<LinearPsm>) {
        let builder: Builder = serde_json::from_value(serde_json::json!({
            "fasta": "test.fasta",
            "enzyme": {"missed_cleavages": 0, "min_len": 4, "max_len": 30},
            "peptide_min_mass": 300.0,
            "silac": {"light": "K0;R0", "medium": "K4.025107;R6.020129", "heavy": "K8.014199;R10.008269"}
        }))
        .unwrap();
        let db = builder.make_parameters().unwrap().build(Fasta::parse(FASTA.into(), "rev_", true));
        let light = |shown: &str| {
            db.peptides.iter().find(|p| !p.decoy && p.display(&db.modifications).to_string() == shown).unwrap().clone()
        };
        let psm = |shown: &str, channel: u8, probability: f32, groups: &[&str]| LinearPsm {
            name: shown.into(),
            light: light(shown),
            channel,
            charge: 2,
            file_id: 0,
            rt: 10.0,
            ims: 0.0,
            score: 20.0,
            probability,
            proteins: groups.join(";"),
            groups: groups.iter().map(|g| g.to_string()).collect(),
            faims_cv: None,
        };
        let both = ["sp|P1|ONE_HUMAN", "sp|P2|TWO_HUMAN"];
        let psms = vec![
            psm("DEPTIDEK", 0, 0.99, &both),
            psm("DEPTIDEK", 2, 0.95, &both),
            psm("MAGEFGHR", 0, 0.9, &both[..1]),
        ];
        (db, psms)
    }

    fn quant(identifications: Vec<usize>, areas: Vec<f64>) -> SilacQuant {
        let peak = |area: f64| ChannelPeak {
            scans: if area > 0.0 { 7 } else { 0 },
            isotopes: if area > 0.0 { 3 } else { 0 },
            apex_rt: 10.5,
            kl: 0.01,
            spectral_angle: 0.95,
        };
        SilacQuant {
            identifications,
            peak: Default::default(),
            channels: vec![areas.iter().map(|&a| peak(a)).collect()],
            areas: vec![areas],
            correlations: vec![vec![0.9, 0.8, 0.95]],
        }
    }

    /// The three tables have FragPipe's columns, in its order, and their values
    #[test]
    fn fragpipe_columns_and_values() {
        let (db, psms) = setup();
        let labels = db.silac.clone().unwrap();
        let quants = vec![quant(vec![0, 1], vec![100.0, 200.0, 400.0]), quant(vec![2], vec![50.0, 0.0, 25.0])];
        let design = sage_core::ms1quant::proteins::design(&["a.raw".to_string()], &[]);
        let groups = Groups::new(psms.iter().map(|p| (&p.light.sequence[..], &p.groups[..])));
        let mut info = HashMap::new();
        crate::runner::lfq_tables::fasta_info(FASTA, &mut info);
        let mut ctx = Context {
            db: &db,
            labels: &labels,
            psms: &psms,
            quants: &quants,
            design: &design,
            groups: &groups,
            info: &info,
            uniqueness: Uniqueness::UniqueRazor,
            normalize: false,
        };
        let t = tables(&ctx, 0).unwrap();
        assert_eq!(t.rows, (2, 2, 1));
        let ion = String::from_utf8(t.ion).unwrap();
        let lines: Vec<&str> = ion.lines().collect();
        assert_eq!(
            lines[0],
            "Peptide Sequence\tModified Peptide\tPeptide Length\tCharge\tLabel Count\t\
             Light Modified Peptide\tMedium Modified Peptide\tHeavy Modified Peptide\t\
             Light Intensity\tMedium Intensity\tHeavy Intensity\t\
             Log2 Ratio ML\tLog2 Ratio HL\tLog2 Ratio HM\t\
             Pearson Correlation LM\tPearson Correlation LH\tPearson Correlation MH\t\
             Light Traced Scans\tMedium Traced Scans\tHeavy Traced Scans\t\
             Light Isotopes\tMedium Isotopes\tHeavy Isotopes\t\
             Light Apex Retention Time\tMedium Apex Retention Time\tHeavy Apex Retention Time\t\
             Light Log10 KL\tMedium Log10 KL\tHeavy Log10 KL\t\
             Light PeptideProphet Probability\tMedium PeptideProphet Probability\tHeavy PeptideProphet Probability\t\
             Protein\tProtein ID\tEntry Name\tGene\tProtein Description\tMapped Genes\tMapped Proteins"
        );
        // DEPTIDEK: identified light and heavy (medium blank), 1 : 2 : 4;
        // razor protein P1 (two peptides), P2 mapped
        assert_eq!(
            lines[1],
            "DEPTIDEK\tDEPTIDEK\t8\t2\t1\tDEPTIDEK\t\tDEPTIDEK[UNIMOD:259]\t100.0\t200.0\t400.0\t\
             1.0000\t2.0000\t1.0000\t0.9000\t0.8000\t0.9500\t7\t7\t7\t3\t3\t3\t630.00\t630.00\t630.00\t\
             -2.0000\t-2.0000\t-2.0000\t0.9900\t\t0.9500\t\
             sp|P1|ONE_HUMAN\tP1\tONE_HUMAN\tONE\tProtein one\tTWO\tsp|P2|TWO_HUMAN"
        );
        // MAGEFGHR: no medium signal, so no ratios with medium
        let magef: Vec<&str> = lines[2].split('\t').collect();
        assert_eq!(&magef[..5], ["MAGEFGHR", "MAGEFGHR", "8", "2", "1"]);
        assert_eq!(&magef[11..14], ["", "-1.0000", ""]);
        let peptide = String::from_utf8(t.peptide).unwrap();
        let lines: Vec<&str> = peptide.lines().collect();
        assert_eq!(
            lines[0],
            "Peptide Sequence\tModified Peptide\tPeptide Length\tCharges\tLabel Count\t\
             Light Modified Peptide\tMedium Modified Peptide\tHeavy Modified Peptide\t\
             Log2 Ratio ML\tLog2 Ratio HL\tLog2 Ratio HM\t\
             Best Pearson Correlation LM\tBest Pearson Correlation LH\tBest Pearson Correlation MH\t\
             Best Light PeptideProphet Probability\tBest Medium PeptideProphet Probability\tBest Heavy PeptideProphet Probability\t\
             Protein\tProtein ID\tEntry Name\tGene\tProtein Description\tMapped Genes\tMapped Proteins"
        );
        assert!(lines[1].starts_with("DEPTIDEK\tDEPTIDEK\t8\t2\t1\tDEPTIDEK\t\tDEPTIDEK[UNIMOD:259]\t1.0000\t2.0000\t1.0000\t"), "{}", lines[1]);
        let protein = String::from_utf8(t.protein).unwrap();
        let lines: Vec<&str> = protein.lines().collect();
        assert_eq!(
            lines[0],
            "Protein\tProtein ID\tEntry Name\tGene\tProtein Description\tMapped Genes\tMapped Proteins\t\
             Ratios ML\tRatios HL\tRatios HM\tMedian Log2 Ratios ML\tMedian Log2 Ratios HL\tMedian Log2 Ratios HM"
        );
        // P1: DEPTIDEK (razor) and MAGEFGHR; HL ratios 2 and -1
        assert_eq!(
            lines[1],
            "sp|P1|ONE_HUMAN\tP1\tONE_HUMAN\tONE\tProtein one\tTWO\tsp|P2|TWO_HUMAN\t1\t2\t1\t1.0000\t0.5000\t1.0000"
        );
        // all peptides: P2 gets DEPTIDEK too; unique: P1 only MAGEFGHR
        ctx.uniqueness = Uniqueness::All;
        let all = String::from_utf8(tables(&ctx, 0).unwrap().protein).unwrap();
        assert_eq!(all.lines().count(), 3);
        assert!(all.lines().nth(2).unwrap().starts_with("sp|P2|TWO_HUMAN\tP2\tTWO_HUMAN\tTWO\t"), "{all}");
        ctx.uniqueness = Uniqueness::Unique;
        let unique = String::from_utf8(tables(&ctx, 0).unwrap().protein).unwrap();
        assert!(unique.lines().nth(1).unwrap().ends_with("\t0\t1\t0\t\t-1.0000\t"), "{unique}");
        // normalization: centred on the ratios within 1.5-fold
        ctx.uniqueness = Uniqueness::UniqueRazor;
        ctx.normalize = true;
        let quants = vec![quant(vec![0, 1], vec![100.0, 110.0, 120.0]), quant(vec![2], vec![50.0, 0.0, 25.0])];
        ctx.quants = &quants;
        let centred = String::from_utf8(tables(&ctx, 0).unwrap().ion).unwrap();
        let fields: Vec<&str> = centred.lines().nth(1).unwrap().split('\t').collect();
        assert_eq!(&fields[11..14], ["0.0000", "0.0000", "0.0000"], "the only ratios inside 1.5-fold centre on 0");
    }

    #[test]
    fn channel_headers() {
        let three: Vec<String> = ["light", "medium", "heavy"].map(String::from).to_vec();
        let (names, letters) = channel_names(&three);
        assert_eq!(names, ["Light", "Medium", "Heavy"]);
        assert_eq!(letters, ["L", "M", "H"]);
        let clash: Vec<String> = ["light", "heavy", "heavy2"].map(String::from).to_vec();
        assert_eq!(channel_names(&clash).1, ["Light", "Heavy", "Heavy2"]);
        assert_eq!(folder_name("HeLa 70/30"), "HeLa_70_30");
        assert_eq!(folder_name(".."), "sample");
        assert_eq!(median(&mut [3.0, 1.0, 2.0, 10.0]), Some(2.5));
        assert_eq!(median(&mut []), None);
    }
}
