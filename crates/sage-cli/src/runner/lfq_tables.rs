//! The tables of label-free quantification with each run's own peaks
//! (`peak_detection: "features"`), per sample (the experiment design's runs
//! of one experiment and replicate summed), from normalized intensities:
//!
//! * `lfq_proteins.tsv`: XNova's protein table: each protein group's
//!   intensity (as `proteins.uniqueness` chooses its peptides), MaxLFQ
//!   intensity and spectral count per sample;
//! * FragPipe's `combined_ion.tsv`, `combined_modified_peptide.tsv`,
//!   `combined_peptide.tsv`, `combined_protein.tsv` and
//!   `experiment_annotation.tsv`, with FragPipe's columns, so that
//!   FragPipe-Analyst reads XNova's results (`fragpipe_tables`, on by
//!   default);
//! * `MSstats.csv` (`msstats`): every ion in every run, for MSstats;
//! * `lfq_sites.tsv` (`site_reports`, on by default): each modification
//!   site's intensity per sample (`lfq_sites`).
//!
//! Protein groups are XNova's (parsimony, `protein_groups` of the PSMs);
//! gene names, descriptions, organisms and sequences come from the FASTA
//! headers (UniProt style). Probabilities are 1 - PEP of the best PSM and
//! 1 - the protein group q-value.

use super::Runner;
use sage_cloudpath::Url;
use sage_core::database::{IndexedDatabase, PeptideIx};
use sage_core::ms1quant::linear::LinearInputs;
use sage_core::ms1quant::proteins::{design, maxlfq, protein_sets, summed, Design};
use sage_core::ms1quant::{Quantified, Uniqueness};
use sage_core::scoring::Feature;
use std::collections::{BTreeMap, BTreeSet, HashMap};

/// What a FASTA header says about a protein
#[derive(Clone, Debug, Default, PartialEq)]
pub struct ProteinInfo {
    pub protein_id: String,
    pub entry_name: String,
    pub gene: String,
    pub description: String,
    pub organism: String,
    pub existence: String,
    pub sequence: String,
}

/// UniProt's header fields: `sp|P12345|ENTRY_HUMAN Description OS=... OX=... GN=... PE=1 SV=1`
pub fn header_info(header: &str) -> ProteinInfo {
    let (accession, rest) = header.split_once(char::is_whitespace).unwrap_or((header, ""));
    let parts: Vec<&str> = accession.split('|').collect();
    let (protein_id, entry_name) = match parts.as_slice() {
        [_, id, entry, ..] => (id.to_string(), entry.to_string()),
        [_, id] => (id.to_string(), String::new()),
        _ => (accession.to_string(), String::new()),
    };
    // KEY=value, the value running to the next " XX=" key
    let field = |key: &str| -> String {
        let pattern = format!("{key}=");
        let Some(at) = rest.find(&pattern) else { return String::new() };
        let value = &rest[at + pattern.len()..];
        let bytes = value.as_bytes();
        let mut end = value.len();
        for i in 0..bytes.len().saturating_sub(3) {
            if bytes[i] == b' ' && bytes[i + 1].is_ascii_uppercase() && bytes[i + 2].is_ascii_uppercase() && bytes[i + 3] == b'=' {
                end = i;
                break;
            }
        }
        value[..end].trim().to_string()
    };
    let description = match rest.find(" OS=").or_else(|| rest.starts_with("OS=").then_some(0)) {
        Some(at) => rest[..at].trim().to_string(),
        None => rest.trim().to_string(),
    };
    let existence = match field("PE").as_str() {
        "1" => "1:Experimental evidence at protein level".to_string(),
        "2" => "2:Experimental evidence at transcript level".to_string(),
        "3" => "3:Protein inferred from homology".to_string(),
        "4" => "4:Protein predicted".to_string(),
        "5" => "5:Protein uncertain".to_string(),
        other => other.to_string(),
    };
    ProteinInfo { protein_id, entry_name, gene: field("GN"), description, organism: field("OS"), existence, sequence: String::new() }
}

/// Every protein of a FASTA text, by accession (the header's first word)
pub fn fasta_info(text: &str, out: &mut HashMap<String, ProteinInfo>) {
    let mut current: Option<(String, ProteinInfo)> = None;
    for line in text.lines() {
        let line = line.trim();
        if let Some(header) = line.strip_prefix('>') {
            if let Some((acc, info)) = current.take() {
                out.entry(acc).or_insert(info);
            }
            let accession = header.split_whitespace().next().unwrap_or("").to_string();
            current = Some((accession, header_info(header)));
        } else if let Some((_, info)) = current.as_mut() {
            info.sequence.push_str(line);
        }
    }
    if let Some((acc, info)) = current {
        out.entry(acc).or_insert(info);
    }
}

/// Excluded modifications, IonQuant's `<residues><mass>;...` (`n`: the
/// peptide N-terminus, `c`: its C-terminus)
pub fn parse_excluded(text: &str) -> Vec<(String, f32)> {
    text.split([';', ','])
        .filter_map(|entry| {
            let entry = entry.trim();
            let split = entry.find(|c: char| c.is_ascii_digit() || c == '-' || c == '+' || c == '.')?;
            let (residues, mass) = entry.split_at(split);
            let mass: f32 = mass.parse().ok()?;
            (!residues.is_empty()).then(|| (residues.to_string(), mass))
        })
        .collect()
}

/// Does the peptide carry an excluded modification?
fn excluded(db: &IndexedDatabase, peptide: PeptideIx, excluded: &[(String, f32)]) -> bool {
    if excluded.is_empty() {
        return false;
    }
    let p = &db[peptide];
    let hits = |site: char, id: Option<sage_core::modification::ModId>| {
        id.is_some() && {
            let mass = db.modifications.mass(id);
            excluded.iter().any(|(residues, m)| residues.contains(site) && (mass - m).abs() < 0.01)
        }
    };
    p.modifications.iter().zip(p.sequence.iter()).any(|(id, &r)| hits(r as char, *id)) || hits('n', p.nterm) || hits('c', p.cterm)
}

/// FragPipe's `Assigned Modifications`: `5M(15.9949), N-term(42.0106)`
fn assigned(db: &IndexedDatabase, peptide: PeptideIx) -> String {
    let p = &db[peptide];
    let mut out = Vec::new();
    if p.nterm.is_some() {
        out.push(format!("N-term({:.4})", db.modifications.mass(p.nterm)));
    }
    for (i, (id, &r)) in p.modifications.iter().zip(p.sequence.iter()).enumerate() {
        if id.is_some() {
            out.push(format!("{}{}({:.4})", i + 1, r as char, db.modifications.mass(*id)));
        }
    }
    if p.cterm.is_some() {
        out.push(format!("C-term({:.4})", db.modifications.mass(p.cterm)));
    }
    out.join(", ")
}

/// A peptide's place in its protein: (prev AA, next AA, start, end), 1-based
fn place(sequence: &str, protein: &str) -> (String, String, String, String) {
    match protein.find(sequence) {
        Some(at) => {
            let prev = if at == 0 { "-".to_string() } else { protein[at - 1..at].to_string() };
            let end = at + sequence.len();
            let next = protein.get(end..end + 1).unwrap_or("-").to_string();
            (prev, next, (at + 1).to_string(), end.to_string())
        }
        None => ("-".into(), "-".into(), String::new(), String::new()),
    }
}

/// Each sample's replicate in FragPipe-Analyst's annotation: its
/// biological replicate (1 without one). FragPipe-Analyst needs one
/// replicate number per column, so with technical replicates (a column
/// each) the samples of a condition are numbered 1, 2, ... in order:
/// MSstats.csv and design.tsv keep them technical replicates.
pub(super) fn analyst_replicates(design: &Design) -> Vec<u32> {
    if design.samples.iter().all(|s| s.name == s.bio_name) {
        return design.samples.iter().map(|s| s.replicate.unwrap_or(1)).collect();
    }
    let mut next: HashMap<&str, u32> = HashMap::new();
    design
        .samples
        .iter()
        .map(|s| {
            let n = next.entry(s.experiment.as_str()).or_insert(0);
            *n += 1;
            *n
        })
        .collect()
}

fn float(x: f64) -> String {
    if x == 0.0 {
        "0".to_string()
    } else {
        ryu::Buffer::new().format(x).to_string()
    }
}

/// One protein group's rows: its intensities per sample, three ways
struct ProteinRow {
    index: usize,
    group: String,
    intensity: [Vec<f64>; 3],
    maxlfq: [Vec<f64>; 3],
    counts: [Vec<u32>; 3],
    sequences: [usize; 3],
}

impl Runner {
    /// The tables of `features` quantification; returns the files written
    pub(super) fn write_lfq_tables(
        &self,
        quantified: &Quantified,
        inputs: &LinearInputs,
        features: &[Feature],
        filenames: &[String],
    ) -> anyhow::Result<Vec<Url>> {
        let lfq = &self.parameters.quant.lfq_settings;
        let db = &self.database;
        let design: Design = design(filenames, &self.parameters.quant.experiments);
        let n_samples = design.samples.len();
        let cutoff = lfq.peptide_q_value;
        let settings = lfq.proteins;

        // each ion's normalized intensity per sample (fractions summed)
        let ion_matrix: Vec<Vec<f64>> = quantified
            .ions
            .iter()
            .map(|ion| {
                let mut row = vec![0.0; n_samples];
                for (run, f) in ion.runs.iter().enumerate() {
                    // a run only identified is no sample's
                    if let (Some(f), Some(sample)) = (f, design.run_sample[run]) {
                        row[sample] += f.normalized;
                    }
                }
                row
            })
            .collect();
        let excluded_mods = parse_excluded(&self.parameters.quant.exclude_mods);
        let kept: Vec<bool> =
            quantified.ions.iter().map(|ion| !excluded(db, inputs.peptides[ion.analyte], &excluded_mods)).collect();

        // PSMs at the cutoff: spectral counts, protein groups, probabilities
        let mut counts: HashMap<(PeptideIx, u8), Vec<u32>> = HashMap::new();
        let mut peptide_counts: HashMap<PeptideIx, Vec<u32>> = HashMap::new();
        let mut groups_of: HashMap<PeptideIx, Vec<String>> = HashMap::new();
        let mut probability: HashMap<PeptideIx, f32> = HashMap::new();
        let mut group_q: HashMap<String, f32> = HashMap::new();
        for f in features.iter().filter(|f| f.label == 1 && f.rank == 1 && f.spectrum_q <= cutoff && f.peptide_q <= cutoff) {
            let ion_counts = counts.entry((f.peptide_idx, f.charge)).or_insert_with(|| vec![0; n_samples]);
            if let Some(sample) = design.run_sample[f.file_id] {
                ion_counts[sample] += 1;
            }
            let pep_counts = peptide_counts.entry(f.peptide_idx).or_insert_with(|| vec![0; n_samples]);
            if let Some(sample) = design.run_sample[f.file_id] {
                pep_counts[sample] += 1;
            }
            let groups = groups_of.entry(f.peptide_idx).or_insert_with(|| {
                f.protein_groups
                    .clone()
                    .unwrap_or_else(|| db[f.peptide_idx].proteins(&db.decoy_tag, db.generate_decoys))
                    .split(';')
                    .filter(|g| !g.is_empty())
                    .map(str::to_string)
                    .collect()
            });
            for g in groups.iter() {
                let q = group_q.entry(g.clone()).or_insert(1.0);
                *q = q.min(f.protein_group_q);
            }
            let p = 1.0 - 10f32.powf(f.posterior_error);
            let e = probability.entry(f.peptide_idx).or_insert(0.0);
            *e = e.max(p);
        }

        // peptide sequences, their analytes and their protein groups
        let sequence_of: Vec<String> =
            inputs.peptides.iter().map(|&p| String::from_utf8_lossy(&db[p].sequence).into_owned()).collect();
        let mut sequences: BTreeMap<String, usize> = BTreeMap::new();
        for s in &sequence_of {
            let n = sequences.len();
            sequences.entry(s.clone()).or_insert(n);
        }
        let mut sequence_names = vec![String::new(); sequences.len()];
        for (s, &i) in &sequences {
            sequence_names[i] = s.clone();
        }
        let mut sequence_groups: Vec<BTreeSet<String>> = vec![BTreeSet::new(); sequences.len()];
        for (a, &p) in inputs.peptides.iter().enumerate() {
            let s = sequences[&sequence_of[a]];
            if let Some(gs) = groups_of.get(&p) {
                sequence_groups[s].extend(gs.iter().cloned());
            }
        }
        let sets = protein_sets(&sequence_groups.iter().map(|g| g.iter().cloned().collect()).collect::<Vec<Vec<String>>>());

        // the ions of each sequence and of each analyte
        let mut ions_of_sequence: Vec<Vec<usize>> = vec![Vec::new(); sequences.len()];
        let mut ions_of_analyte: Vec<Vec<usize>> = vec![Vec::new(); inputs.peptides.len()];
        for (i, ion) in quantified.ions.iter().enumerate() {
            ions_of_analyte[ion.analyte].push(i);
            if kept[i] {
                ions_of_sequence[sequences[&sequence_of[ion.analyte]]].push(i);
            }
        }
        let rows_of = |ions: &[usize]| -> Vec<Vec<f64>> { ions.iter().map(|&i| ion_matrix[i].clone()).collect() };
        let count_of = |p: PeptideIx, charge: Option<u8>| -> Vec<u32> {
            let found = match charge {
                Some(z) => counts.get(&(p, z)),
                None => peptide_counts.get(&p),
            };
            found.cloned().unwrap_or_else(|| vec![0; n_samples])
        };
        let analytes_of_sequence: Vec<Vec<usize>> = {
            let mut v = vec![Vec::new(); sequences.len()];
            for (a, s) in sequence_of.iter().enumerate() {
                v[sequences[s]].push(a);
            }
            v
        };
        let sequence_counts: Vec<Vec<u32>> = analytes_of_sequence
            .iter()
            .map(|analytes| {
                let mut out = vec![0u32; n_samples];
                for &a in analytes {
                    for (o, x) in out.iter_mut().zip(count_of(inputs.peptides[a], None)) {
                        *o += x;
                    }
                }
                out
            })
            .collect();

        // protein groups: unique, razor and all peptides
        let variant = |u: Uniqueness| match u {
            Uniqueness::Unique => 0,
            Uniqueness::UniqueRazor => 1,
            Uniqueness::All => 2,
        };
        let chosen = variant(settings.uniqueness);
        let protein_rows: Vec<ProteinRow> = (0..sets.groups.len())
            .map(|g| {
                let members = [&sets.unique[g], &sets.razor[g], &sets.all[g]];
                let mut intensity: [Vec<f64>; 3] = Default::default();
                let mut lfq_values: [Vec<f64>; 3] = Default::default();
                let mut count_values: [Vec<u32>; 3] = Default::default();
                let mut sizes = [0usize; 3];
                for (v, seqs) in members.iter().enumerate() {
                    let ions: Vec<usize> = seqs.iter().flat_map(|&s| ions_of_sequence[s].iter().copied()).collect();
                    let matrix = rows_of(&ions);
                    intensity[v] =
                        summed(&matrix, &design.sample_experiment, settings.top_n, settings.min_freq, settings.min_experiments);
                    lfq_values[v] = if settings.maxlfq { maxlfq(&matrix, n_samples, settings.min_ions) } else { vec![0.0; n_samples] };
                    let mut c = vec![0u32; n_samples];
                    for &s in seqs.iter() {
                        for (o, x) in c.iter_mut().zip(&sequence_counts[s]) {
                            *o += x;
                        }
                    }
                    count_values[v] = c;
                    sizes[v] = seqs.len();
                }
                ProteinRow { index: g, group: sets.groups[g].clone(), intensity, maxlfq: lfq_values, counts: count_values, sequences: sizes }
            })
            .filter(|row| row.sequences[2] > 0)
            .collect();

        // the FASTA headers
        let mut info: HashMap<String, ProteinInfo> = HashMap::new();
        for path in self.parameters.database.fasta_files() {
            let text = sage_cloudpath::util::read_text(&sage_cloudpath::to_url(path)?)?;
            fasta_info(&text, &mut info);
        }
        let first = |group: &str| group.split('/').next().unwrap_or(group).to_string();
        let protein_info = |acc: &str| info.get(acc).cloned().unwrap_or_else(|| ProteinInfo { protein_id: acc.to_string(), ..Default::default() });
        let mut razor_group: Vec<Option<String>> = vec![None; sequences.len()];
        for (g, members) in sets.razor.iter().enumerate() {
            for &s in members {
                razor_group[s] = Some(sets.groups[g].clone());
            }
        }

        let mut paths = Vec::new();
        let tsv = || csv::WriterBuilder::new().delimiter(b'\t').from_writer(vec![]);

        // XNova's protein table
        {
            let mut w = tsv();
            let mut header = vec!["protein".to_string(), "proteins".into(), "gene".into(), "description".into(), "peptides".into(), "unique_peptides".into()];
            for s in &design.samples {
                header.push(format!("{} intensity", s.name));
                header.push(format!("{} maxlfq_intensity", s.name));
                header.push(format!("{} spectral_count", s.name));
                if settings.ibaq {
                    header.push(format!("{} ibaq", s.name));
                }
            }
            w.write_record(&header)?;
            for row in &protein_rows {
                let rep = first(&row.group);
                let p = protein_info(&rep);
                let mut record = vec![
                    rep.clone(),
                    row.group.clone(),
                    p.gene.clone(),
                    p.description.clone(),
                    row.sequences[chosen].to_string(),
                    row.sequences[0].to_string(),
                ];
                for j in 0..n_samples {
                    record.push(float(row.intensity[chosen][j]));
                    record.push(float(row.maxlfq[chosen][j]));
                    record.push(row.counts[chosen][j].to_string());
                    if settings.ibaq {
                        let length = p.sequence.len().max(1) as f64;
                        record.push(float(row.intensity[chosen][j] / length));
                    }
                }
                w.write_record(&record)?;
            }
            let path = self.make_path("lfq_proteins.tsv");
            sage_cloudpath::write_bytes_sync(&path, w.into_inner()?)?;
            paths.push(path);
        }

        if lfq.fragpipe_tables {
            // combined_ion.tsv
            let mut w = tsv();
            let mut header: Vec<String> = [
                "Peptide Sequence", "Modified Sequence", "Prev AA", "Next AA", "Start", "End", "Peptide Length", "M/Z",
                "Charge", "Assigned Modifications", "Protein", "Protein ID", "Entry Name", "Gene", "Protein Description",
            ]
            .iter()
            .map(|s| s.to_string())
            .collect();
            for s in &design.samples {
                header.push(format!("{} Spectral Count", s.name));
            }
            for s in &design.samples {
                header.push(format!("{} Intensity", s.name));
            }
            w.write_record(&header)?;
            let mut order: Vec<usize> = (0..quantified.ions.len()).collect();
            order.sort_by(|&a, &b| {
                let (x, y) = (&quantified.ions[a], &quantified.ions[b]);
                sequence_of[x.analyte].cmp(&sequence_of[y.analyte]).then(x.analyte.cmp(&y.analyte)).then(x.charge.cmp(&y.charge))
            });
            for i in order {
                let ion = &quantified.ions[i];
                let pep = inputs.peptides[ion.analyte];
                let seq = &sequence_of[ion.analyte];
                let group = razor_group[sequences[seq]].clone().unwrap_or_default();
                let rep = first(&group);
                let p = protein_info(&rep);
                let (prev, next, start, end) = place(seq, &p.sequence);
                let mz = (db[pep].monoisotopic + ion.charge as f32 * sage_core::mass::PROTON) / ion.charge as f32;
                let mut record = vec![
                    seq.clone(),
                    db[pep].display(&db.modifications).to_string(),
                    prev,
                    next,
                    start,
                    end,
                    seq.len().to_string(),
                    format!("{mz:.4}"),
                    ion.charge.to_string(),
                    assigned(db, pep),
                    rep.clone(),
                    p.protein_id.clone(),
                    p.entry_name.clone(),
                    p.gene.clone(),
                    p.description.clone(),
                ];
                record.extend(count_of(pep, Some(ion.charge)).iter().map(|c| c.to_string()));
                record.extend(ion_matrix[i].iter().map(|&x| float(x)));
                w.write_record(&record)?;
            }
            let path = self.make_path("combined_ion.tsv");
            sage_cloudpath::write_bytes_sync(&path, w.into_inner()?)?;
            paths.push(path);

            // the peptide tables' shared columns: proteins and genes beyond the representative
            let mapped = |seq_index: usize, rep: &str| -> (String, String) {
                let mut proteins: BTreeSet<String> = BTreeSet::new();
                for g in &sequence_groups[seq_index] {
                    proteins.extend(g.split('/').map(str::to_string));
                }
                proteins.remove(rep);
                let genes: BTreeSet<String> = proteins.iter().map(|a| protein_info(a).gene).filter(|g| !g.is_empty()).collect();
                (genes.into_iter().collect::<Vec<_>>().join(", "), proteins.into_iter().collect::<Vec<_>>().join(", "))
            };
            let charges_of = |ions: &[usize]| -> String {
                let z: BTreeSet<u8> = ions.iter().map(|&i| quantified.ions[i].charge).collect();
                z.iter().map(u8::to_string).collect::<Vec<_>>().join(", ")
            };

            // combined_modified_peptide.tsv
            let mut w = tsv();
            let mut header: Vec<String> = [
                "Peptide Sequence", "Modified Sequence", "Prev AA", "Next AA", "Start", "End", "Peptide Length", "Charges",
                "Assigned Modifications", "Protein", "Protein ID", "Entry Name", "Gene", "Protein Description", "Mapped Genes",
                "Mapped Proteins",
            ]
            .iter()
            .map(|s| s.to_string())
            .collect();
            for s in &design.samples {
                header.push(format!("{} Spectral Count", s.name));
            }
            for s in &design.samples {
                header.push(format!("{} Intensity", s.name));
            }
            if settings.maxlfq {
                for s in &design.samples {
                    header.push(format!("{} MaxLFQ Intensity", s.name));
                }
            }
            w.write_record(&header)?;
            let mut analytes: Vec<usize> = (0..inputs.peptides.len()).collect();
            analytes.sort_by(|&a, &b| sequence_of[a].cmp(&sequence_of[b]).then(a.cmp(&b)));
            for a in analytes {
                let pep = inputs.peptides[a];
                let seq = &sequence_of[a];
                let s_index = sequences[seq];
                let group = razor_group[s_index].clone().unwrap_or_default();
                let rep = first(&group);
                let p = protein_info(&rep);
                let (prev, next, start, end) = place(seq, &p.sequence);
                let (genes, proteins) = mapped(s_index, &rep);
                let matrix = rows_of(&ions_of_analyte[a]);
                let intensity = summed(&matrix, &design.sample_experiment, 0, 0.0, 1);
                let mut record = vec![
                    seq.clone(),
                    db[pep].display(&db.modifications).to_string(),
                    prev,
                    next,
                    start,
                    end,
                    seq.len().to_string(),
                    charges_of(&ions_of_analyte[a]),
                    assigned(db, pep),
                    rep.clone(),
                    p.protein_id.clone(),
                    p.entry_name.clone(),
                    p.gene.clone(),
                    p.description.clone(),
                    genes,
                    proteins,
                ];
                record.extend(count_of(pep, None).iter().map(|c| c.to_string()));
                record.extend(intensity.iter().map(|&x| float(x)));
                if settings.maxlfq {
                    record.extend(maxlfq(&matrix, n_samples, settings.min_ions).iter().map(|&x| float(x)));
                }
                w.write_record(&record)?;
            }
            let path = self.make_path("combined_modified_peptide.tsv");
            sage_cloudpath::write_bytes_sync(&path, w.into_inner()?)?;
            paths.push(path);

            // combined_peptide.tsv: each sequence's top three ions
            let mut w = tsv();
            let mut header: Vec<String> = [
                "Peptide Sequence", "Prev AA", "Next AA", "Start", "End", "Peptide Length", "Charges", "Protein", "Protein ID",
                "Entry Name", "Gene", "Protein Description", "Mapped Genes", "Mapped Proteins",
            ]
            .iter()
            .map(|s| s.to_string())
            .collect();
            for s in &design.samples {
                header.push(format!("{} Spectral Count", s.name));
            }
            for s in &design.samples {
                header.push(format!("{} Intensity", s.name));
            }
            if settings.maxlfq {
                for s in &design.samples {
                    header.push(format!("{} MaxLFQ Intensity", s.name));
                }
            }
            w.write_record(&header)?;
            for (s_index, seq) in sequence_names.iter().enumerate() {
                let group = razor_group[s_index].clone().unwrap_or_default();
                let rep = first(&group);
                let p = protein_info(&rep);
                let (prev, next, start, end) = place(seq, &p.sequence);
                let (genes, proteins) = mapped(s_index, &rep);
                let matrix = rows_of(&ions_of_sequence[s_index]);
                let intensity = summed(&matrix, &design.sample_experiment, 3, 0.0, 1);
                let mut record = vec![
                    seq.clone(),
                    prev,
                    next,
                    start,
                    end,
                    seq.len().to_string(),
                    charges_of(&ions_of_sequence[s_index]),
                    rep.clone(),
                    p.protein_id.clone(),
                    p.entry_name.clone(),
                    p.gene.clone(),
                    p.description.clone(),
                    genes,
                    proteins,
                ];
                record.extend(sequence_counts[s_index].iter().map(|c| c.to_string()));
                record.extend(intensity.iter().map(|&x| float(x)));
                if settings.maxlfq {
                    record.extend(maxlfq(&matrix, n_samples, settings.min_ions).iter().map(|&x| float(x)));
                }
                w.write_record(&record)?;
            }
            let path = self.make_path("combined_peptide.tsv");
            sage_cloudpath::write_bytes_sync(&path, w.into_inner()?)?;
            paths.push(path);

            // combined_protein.tsv
            let mut w = tsv();
            let mut header: Vec<String> = [
                "Protein", "Protein ID", "Entry Name", "Gene", "Protein Length", "Coverage", "Organism", "Protein Existence",
                "Description", "Protein Probability", "Top Peptide Probability", "Combined Total Peptides",
                "Combined Spectral Count", "Combined Unique Spectral Count", "Combined Total Spectral Count",
            ]
            .iter()
            .map(|s| s.to_string())
            .collect();
            for s in &design.samples {
                for what in ["Spectral Count", "Unique Spectral Count", "Total Spectral Count", "Intensity", "Unique Intensity", "Total Intensity"] {
                    header.push(format!("{} {what}", s.name));
                }
                if settings.maxlfq {
                    for what in ["MaxLFQ Intensity", "MaxLFQ Unique Intensity", "MaxLFQ Total Intensity"] {
                        header.push(format!("{} {what}", s.name));
                    }
                }
            }
            header.push("Indistinguishable Proteins".into());
            w.write_record(&header)?;
            for row in &protein_rows {
                let rep = first(&row.group);
                let p = protein_info(&rep);
                let all_sequences = &sets.all[row.index];
                // coverage: residues of the representative covered by the group's peptides
                let mut covered = vec![false; p.sequence.len()];
                for &s in all_sequences {
                    let seq = &sequence_names[s];
                    let mut from = 0;
                    while let Some(at) = p.sequence[from..].find(seq.as_str()) {
                        let start = from + at;
                        covered[start..start + seq.len()].iter_mut().for_each(|c| *c = true);
                        from = start + 1;
                    }
                }
                let coverage = if p.sequence.is_empty() { 0.0 } else { 100.0 * covered.iter().filter(|&&c| c).count() as f64 / p.sequence.len() as f64 };
                let top_probability = all_sequences
                    .iter()
                    .flat_map(|&s| analytes_of_sequence[s].iter())
                    .filter_map(|&a| probability.get(&inputs.peptides[a]))
                    .fold(0.0f32, |m, &p| m.max(p));
                let protein_probability = 1.0 - group_q.get(&row.group).copied().unwrap_or(1.0);
                let total = |v: usize| row.counts[v].iter().sum::<u32>();
                let mut record = vec![
                    rep.clone(),
                    p.protein_id.clone(),
                    p.entry_name.clone(),
                    p.gene.clone(),
                    p.sequence.len().to_string(),
                    format!("{coverage:.2}"),
                    p.organism.clone(),
                    p.existence.clone(),
                    p.description.clone(),
                    format!("{protein_probability:.4}"),
                    format!("{top_probability:.4}"),
                    row.sequences[2].to_string(),
                    total(chosen).to_string(),
                    total(0).to_string(),
                    total(2).to_string(),
                ];
                for j in 0..n_samples {
                    record.push(row.counts[chosen][j].to_string());
                    record.push(row.counts[0][j].to_string());
                    record.push(row.counts[2][j].to_string());
                    record.push(float(row.intensity[chosen][j]));
                    record.push(float(row.intensity[0][j]));
                    record.push(float(row.intensity[2][j]));
                    if settings.maxlfq {
                        record.push(float(row.maxlfq[chosen][j]));
                        record.push(float(row.maxlfq[0][j]));
                        record.push(float(row.maxlfq[2][j]));
                    }
                }
                record.push(row.group.split('/').skip(1).collect::<Vec<_>>().join(", "));
                w.write_record(&record)?;
            }
            let path = self.make_path("combined_protein.tsv");
            sage_cloudpath::write_bytes_sync(&path, w.into_inner()?)?;
            paths.push(path);

            // experiment_annotation.tsv, as FragPipe-Analyst reads it: every
            // cell filled, `sample` naming the samples' intensity columns, and
            // the file as a path, as FragPipe writes it
            let mut w = tsv();
            w.write_record(["file", "sample", "sample_name", "condition", "replicate"])?;
            let replicates = analyst_replicates(&design);
            for (run, url) in self.parameters.mzml_paths.iter().enumerate() {
                let Some(sample) = design.run_sample[run] else { continue };
                let s = &design.samples[sample];
                let file = url.to_file_path().map_or_else(|_| url.to_string(), |p| p.display().to_string());
                w.write_record([file.as_str(), &s.name, &s.name, &s.experiment, &replicates[sample].to_string()])?;
            }
            let path = self.make_path("experiment_annotation.tsv");
            sage_cloudpath::write_bytes_sync(&path, w.into_inner()?)?;
            paths.push(path);
        }

        if lfq.msstats {
            let mut w = csv::WriterBuilder::new().from_writer(vec![]);
            w.write_record([
                "ProteinName", "PeptideSequence", "PrecursorCharge", "FragmentIon", "ProductCharge", "IsotopeLabelType",
                "Condition", "BioReplicate", "Run", "Intensity",
            ])?;
            for (i, ion) in quantified.ions.iter().enumerate() {
                if !kept[i] {
                    continue;
                }
                let pep = inputs.peptides[ion.analyte];
                let group = razor_group[sequences[&sequence_of[ion.analyte]]].clone().unwrap_or_default();
                let modified = db[pep].display(&db.modifications).to_string();
                for (run, file) in filenames.iter().enumerate() {
                    let Some(sample) = design.run_sample[run] else { continue };
                    let s = &design.samples[sample];
                    let intensity = ion.runs[run].as_ref().map_or("NA".to_string(), |f| float(f.intensity));
                    w.write_record([
                        group.as_str(),
                        &modified,
                        &ion.charge.to_string(),
                        "NA",
                        "NA",
                        "L",
                        &s.experiment,
                        // technical replicates: one biological replicate
                        &s.bio_name,
                        file,
                        &intensity,
                    ])?;
                }
            }
            let path = self.make_path("MSstats.csv");
            sage_cloudpath::write_bytes_sync(&path, w.into_inner()?)?;
            paths.push(path);
        }

        if lfq.site_reports {
            let sites = super::lfq_sites::SiteInputs {
                quantified,
                inputs,
                features,
                design: &design,
                ion_matrix: &ion_matrix,
                ions_of_analyte: &ions_of_analyte,
                peptide_counts: &peptide_counts,
                info: &info,
            };
            if let Some(path) = self.write_lfq_sites(sites)? {
                paths.push(path);
            }
        }
        Ok(paths)
    }
}

#[cfg(test)]
mod test {
    use super::*;

    #[test]
    fn uniprot_headers() {
        let p = header_info("sp|Q99536|VAT1_HUMAN Synaptic vesicle membrane protein VAT-1 homolog OS=Homo sapiens OX=9606 GN=VAT1 PE=1 SV=2");
        assert_eq!(p.protein_id, "Q99536");
        assert_eq!(p.entry_name, "VAT1_HUMAN");
        assert_eq!(p.gene, "VAT1");
        assert_eq!(p.description, "Synaptic vesicle membrane protein VAT-1 homolog");
        assert_eq!(p.organism, "Homo sapiens");
        assert_eq!(p.existence, "1:Experimental evidence at protein level");
        let plain = header_info("PROT1 some protein");
        assert_eq!((plain.protein_id.as_str(), plain.description.as_str(), plain.gene.as_str()), ("PROT1", "some protein", ""));
        let mut info = HashMap::new();
        fasta_info(">sp|P1|A_HUMAN First OS=Homo sapiens GN=ONE PE=2\nMKT\nAYI\n>P2\nKKK\n", &mut info);
        assert_eq!(info["sp|P1|A_HUMAN"].sequence, "MKTAYI");
        assert_eq!(info["sp|P1|A_HUMAN"].gene, "ONE");
        assert_eq!(info["P2"].sequence, "KKK");
    }

    #[test]
    fn excluded_modifications_and_places() {
        assert_eq!(parse_excluded("M15.9949;STY79.96633"), vec![("M".to_string(), 15.9949), ("STY".to_string(), 79.96633)]);
        assert_eq!(parse_excluded(""), vec![]);
        assert_eq!(place("TAY", "MKTAYI"), ("K".into(), "I".into(), "3".into(), "5".into()));
        assert_eq!(place("MKT", "MKTAYI"), ("-".into(), "A".into(), "1".into(), "3".into()));
        assert_eq!(place("XX", "MKTAYI").2, "");
    }
}
