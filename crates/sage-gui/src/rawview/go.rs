//! Gene Ontology term sets for the explorer's enrichment, read from GO's own
//! files in the gene sets folder: the ontology (an OBO file, such as
//! go-basic.obo) and annotation files (GAF 2.x, plain or gzipped, as the GO
//! Consortium and UniProt-GOA publish them for each organism). XNova's
//! release ships GO's files for the organisms most studied by mass
//! spectrometry in `genesets/go` (trimmed to what is read here).
//!
//! A term's genes are those annotated to it or to any term below it: the
//! annotations climb the ontology's is_a and part_of edges (the "true path
//! rule"). Annotations qualified NOT are left out, as are the three root
//! terms (every annotated gene). Each term keeps its aspect (biological
//! process, molecular function, cellular component), so that the page tests
//! each aspect against its own genes.
//!
//! The page's proteins meet the annotations by their accession (GAF column
//! 2, UniProt's for GO's `<CODE>-uniprot` files), else by their gene name
//! (column 3): each term's genes come back as the page names them.

use std::collections::{HashMap, HashSet};
use std::io::{BufRead, BufReader, Read};
use std::path::{Path, PathBuf};
use std::sync::{Arc, Mutex, OnceLock};
use std::time::SystemTime;

use serde_json::{json, Value};

/// A term of the ontology
pub struct Term {
    pub id: String,
    pub name: String,
    /// `P` biological process, `F` molecular function, `C` cellular component
    pub aspect: u8,
    parents: Vec<u32>,
}

/// The ontology: its current terms and the edges annotations climb
pub struct Ontology {
    pub terms: Vec<Term>,
    /// a term by its id or one of its former ids (alt_id)
    index: HashMap<String, u32>,
    /// the ontology's own version (its `data-version`, e.g. `releases/2026-07-26`)
    pub version: String,
    /// the date of the GO Consortium release that carries it, when the file
    /// names it (XNova's trimmed copy does, in its remark; GO's own files
    /// do not): e.g. `2026-08-05`
    pub release: String,
}

/// The GO release a header `remark` names: `... GO Consortium release
/// 2026-08-05 ...` -> `2026-08-05`
fn release_of(remark: &str) -> Option<String> {
    let at = remark.find("GO Consortium release ")? + "GO Consortium release ".len();
    let date = remark.get(at..at + 10)?;
    let b = date.as_bytes();
    let shape = b.iter().enumerate().all(|(i, c)| if i == 4 || i == 7 { *c == b'-' } else { c.is_ascii_digit() });
    shape.then(|| date.to_string())
}

fn aspect_of(namespace: &str) -> Option<u8> {
    match namespace.trim() {
        "biological_process" => Some(b'P'),
        "molecular_function" => Some(b'F'),
        "cellular_component" => Some(b'C'),
        _ => None,
    }
}

pub fn aspect_name(aspect: u8) -> &'static str {
    match aspect {
        b'P' => "BP",
        b'F' => "MF",
        _ => "CC",
    }
}

impl Ontology {
    /// An OBO file's terms: obsolete ones left out; parents by is_a and
    /// part_of, within the term's own aspect
    pub fn parse(text: &str) -> Ontology {
        struct Raw {
            id: String,
            name: String,
            aspect: Option<u8>,
            alt: Vec<String>,
            parents: Vec<String>,
            obsolete: bool,
        }
        let mut raws: Vec<Raw> = Vec::new();
        let mut version = String::new();
        let mut release = String::new();
        let mut in_term = false;
        for line in text.lines() {
            let line = line.trim_end();
            if line.starts_with('[') {
                in_term = line == "[Term]";
                if in_term {
                    raws.push(Raw { id: String::new(), name: String::new(), aspect: None, alt: vec![], parents: vec![], obsolete: false });
                }
                continue;
            }
            let Some((key, value)) = line.split_once(": ") else { continue };
            if !in_term {
                if key == "data-version" && raws.is_empty() {
                    version = value.trim().to_string();
                }
                if key == "remark" && raws.is_empty() && release.is_empty() {
                    release = release_of(value).unwrap_or_default();
                }
                continue;
            }
            let Some(raw) = raws.last_mut() else { continue };
            // a value's trailing comment ("! name") and qualifiers ({...}) dropped
            let bare = |v: &str| v.split(" !").next().unwrap_or("").split(" {").next().unwrap_or("").trim().to_string();
            match key {
                "id" => raw.id = value.trim().to_string(),
                "name" => raw.name = value.trim().to_string(),
                "namespace" => raw.aspect = aspect_of(value),
                "alt_id" => raw.alt.push(bare(value)),
                "is_a" => raw.parents.push(bare(value)),
                "relationship" => {
                    let rel = bare(value);
                    if let Some(parent) = rel.strip_prefix("part_of ") {
                        raw.parents.push(parent.trim().to_string());
                    }
                }
                "is_obsolete" => raw.obsolete = value.trim() == "true",
                _ => {}
            }
        }
        raws.retain(|r| !r.obsolete && !r.id.is_empty() && r.aspect.is_some());
        let mut index = HashMap::new();
        for (i, r) in raws.iter().enumerate() {
            index.insert(r.id.clone(), i as u32);
        }
        for (i, r) in raws.iter().enumerate() {
            for a in &r.alt {
                index.entry(a.clone()).or_insert(i as u32);
            }
        }
        let terms = raws
            .iter()
            .map(|r| {
                let mut parents: Vec<u32> = r
                    .parents
                    .iter()
                    .filter_map(|p| index.get(p).copied())
                    .filter(|&p| raws[p as usize].aspect == r.aspect && raws[p as usize].id != r.id)
                    .collect();
                parents.sort_unstable();
                parents.dedup();
                Term { id: r.id.clone(), name: r.name.clone(), aspect: r.aspect.unwrap_or(b'P'), parents }
            })
            .collect();
        Ontology { terms, index, version, release }
    }

    pub fn find(&self, id: &str) -> Option<u32> {
        self.index.get(id.trim()).copied()
    }

    /// Each term with every term above it (itself included), sorted
    fn ancestors(&self) -> Vec<Vec<u32>> {
        let n = self.terms.len();
        let mut memo: Vec<Option<Vec<u32>>> = vec![None; n];
        // 0 new, 1 on the way (a cycle back to it is cut), 2 done
        let mut state = vec![0u8; n];
        for start in 0..n {
            if state[start] == 2 {
                continue;
            }
            let mut stack = vec![(start as u32, false)];
            while let Some((t, expanded)) = stack.pop() {
                let ti = t as usize;
                if state[ti] == 2 {
                    continue;
                }
                if !expanded {
                    if state[ti] == 1 {
                        continue;
                    }
                    state[ti] = 1;
                    stack.push((t, true));
                    for &p in &self.terms[ti].parents {
                        if state[p as usize] == 0 {
                            stack.push((p, false));
                        }
                    }
                } else {
                    let mut set = vec![t];
                    for &p in &self.terms[ti].parents {
                        if let Some(above) = &memo[p as usize] {
                            set.extend_from_slice(above);
                        }
                    }
                    set.sort_unstable();
                    set.dedup();
                    memo[ti] = Some(set);
                    state[ti] = 2;
                }
            }
        }
        memo.into_iter().map(|m| m.unwrap_or_default()).collect()
    }
}

/// A term's genes
pub struct GoSet {
    pub term: u32,
    /// indices into `Annotations::genes`, sorted
    pub genes: Vec<u32>,
}

/// An annotation file's term sets
pub struct Annotations {
    pub ontology: Arc<Ontology>,
    /// gene symbols, upper case (as the page names genes)
    pub genes: Vec<String>,
    /// each annotated object's id (column 2, upper case: a UniProt accession
    /// in GO's `-uniprot` files) and its gene
    pub ids: HashMap<String, u32>,
    pub sets: Vec<GoSet>,
    /// the file's `date-generated`, if it says
    pub date: String,
    /// annotations read (NOT ones and unknown terms left out)
    pub annotations: usize,
    /// the taxon most of its annotations name (column 13), such as `9606`
    pub taxon: String,
}

/// The page's genes and proteins, for naming each term's genes as the page
/// does: its gene names (upper case), and each protein's accession with the
/// gene name the page gives it
#[derive(Default)]
pub struct PageGenes {
    pub genes: HashSet<String>,
    pub proteins: HashMap<String, String>,
}

impl PageGenes {
    /// From the page's request: `{"genes": [...], "proteins": [[accession, gene], ...]}`;
    /// an isoform (`P12345-2`) also stands for its entry (`P12345`) unless the
    /// page names that one itself
    pub fn from_json(body: &Value) -> Option<PageGenes> {
        let genes: HashSet<String> = body["genes"].as_array()?.iter().filter_map(|g| g.as_str()).map(|g| g.trim().to_uppercase()).filter(|g| !g.is_empty()).collect();
        let mut proteins = HashMap::new();
        let mut isoforms = Vec::new();
        for p in body["proteins"].as_array().into_iter().flatten() {
            let (Some(acc), Some(gene)) = (p[0].as_str(), p[1].as_str()) else { continue };
            let (acc, gene) = (acc.trim().to_uppercase(), gene.trim().to_uppercase());
            if acc.is_empty() || gene.is_empty() {
                continue;
            }
            if let Some((entry, n)) = acc.rsplit_once('-') {
                if !n.is_empty() && n.bytes().all(|b| b.is_ascii_digit()) {
                    isoforms.push((entry.to_string(), gene.clone()));
                }
            }
            proteins.insert(acc, gene);
        }
        for (entry, gene) in isoforms {
            proteins.entry(entry).or_insert(gene);
        }
        Some(PageGenes { genes, proteins })
    }
}

/// The organisms GO publishes annotation files for that XNova knows by name:
/// UniProt's species code (GO's file names: `HUMAN-uniprot.gaf.gz`), the
/// taxon, the scientific and the common name. The first 25 are the ones its
/// release ships.
pub const ORGANISMS: &[(&str, &str, &str, &str)] = &[
    ("HUMAN", "9606", "Homo sapiens", "Human"),
    ("MOUSE", "10090", "Mus musculus", "Mouse"),
    ("YEAST", "559292", "Saccharomyces cerevisiae", "Baker's yeast"),
    ("ARATH", "3702", "Arabidopsis thaliana", "Thale cress"),
    ("RAT", "10116", "Rattus norvegicus", "Rat"),
    ("ECOLI", "83333", "Escherichia coli", "E. coli K-12"),
    ("BOVIN", "9913", "Bos taurus", "Cattle"),
    ("DROME", "7227", "Drosophila melanogaster", "Fruit fly"),
    ("PIG", "9823", "Sus scrofa", "Pig"),
    ("CAEEL", "6239", "Caenorhabditis elegans", "Nematode"),
    ("STAA8", "93061", "Staphylococcus aureus", "S. aureus NCTC 8325"),
    ("TRYB2", "185431", "Trypanosoma brucei", "T. brucei 927/4"),
    ("PLAF7", "36329", "Plasmodium falciparum", "Malaria parasite 3D7"),
    ("ORYSJ", "39947", "Oryza sativa", "Rice"),
    ("CHICK", "9031", "Gallus gallus", "Chicken"),
    ("DANRE", "7955", "Danio rerio", "Zebrafish"),
    ("WHEAT", "4565", "Triticum aestivum", "Wheat"),
    ("MAIZE", "4577", "Zea mays", "Maize"),
    ("XENLA", "8355", "Xenopus laevis", "African clawed frog"),
    ("HORSE", "9796", "Equus caballus", "Horse"),
    ("CANAL", "237561", "Candida albicans", "Candida"),
    ("CHLRE", "3055", "Chlamydomonas reinhardtii", "Green alga"),
    ("SOYBN", "3847", "Glycine max", "Soybean"),
    ("CANLF", "9615", "Canis lupus familiaris", "Dog"),
    ("MYCTU", "83332", "Mycobacterium tuberculosis", "M. tuberculosis H37Rv"),
    ("SCHPO", "284812", "Schizosaccharomyces pombe", "Fission yeast"),
    ("DICDI", "44689", "Dictyostelium discoideum", "Social amoeba"),
    ("XENTR", "8364", "Xenopus tropicalis", "Western clawed frog"),
];

/// A GO annotation file's organism: by GO's file name (`<CODE>-uniprot.gaf.gz`,
/// `<CODE>-mod.gaf`), else by the taxon its first annotation names
pub fn organism_of(name: &str, taxon: Option<&str>) -> Option<&'static (&'static str, &'static str, &'static str, &'static str)> {
    let file = name.rsplit('/').next().unwrap_or(name);
    let code = file.split_once('-').map(|(c, _)| c).filter(|c| c.len() >= 3 && c.bytes().all(|b| b.is_ascii_uppercase() || b.is_ascii_digit()));
    code.and_then(|c| ORGANISMS.iter().find(|o| o.0 == c)).or_else(|| taxon.and_then(|t| ORGANISMS.iter().find(|o| o.1 == t)))
}

/// The first taxon a GAF names (column 13 of its first annotation), from its
/// first lines only
pub fn first_taxon(path: &Path) -> Option<String> {
    let reader = open_text(path).ok()?;
    let line = reader.lines().take(200).filter_map(|l| l.ok()).find(|l| !l.starts_with('!') && l.split('\t').count() >= 13)?;
    let cell = line.split('\t').nth(12)?;
    taxon_of(cell)
}

/// `taxon:9606|taxon:11676` -> `9606`
fn taxon_of(cell: &str) -> Option<String> {
    let t = cell.split('|').next()?.trim();
    let t = t.strip_prefix("taxon:").unwrap_or(t);
    (!t.is_empty() && t.bytes().all(|b| b.is_ascii_digit())).then(|| t.to_string())
}

/// A GAF file's annotations climbed up the ontology. A gene is named by its
/// symbol (column 3), else by the annotated object's id (column 2).
pub fn read_gaf(reader: impl BufRead, ontology: Arc<Ontology>) -> std::io::Result<Annotations> {
    let mut genes: Vec<String> = Vec::new();
    let mut gene_index: HashMap<String, u32> = HashMap::new();
    let mut ids: HashMap<String, u32> = HashMap::new();
    let mut taxa: HashMap<String, usize> = HashMap::new();
    let mut direct: Vec<(u32, u32)> = Vec::new();
    let mut date = String::new();
    let mut annotations = 0;
    for line in reader.lines() {
        let line = line?;
        if let Some(header) = line.strip_prefix('!') {
            if let Some(d) = header.trim().strip_prefix("date-generated:") {
                date = d.trim().to_string();
            }
            continue;
        }
        let f: Vec<&str> = line.split('\t').collect();
        if f.len() < 9 {
            continue;
        }
        if f[3].split('|').any(|q| q.trim().eq_ignore_ascii_case("NOT")) {
            continue;
        }
        let Some(term) = ontology.find(f[4]) else { continue };
        let name = if f[2].trim().is_empty() { f[1] } else { f[2] }.trim().to_uppercase();
        if name.is_empty() {
            continue;
        }
        let g = *gene_index.entry(name.clone()).or_insert_with(|| {
            genes.push(name);
            (genes.len() - 1) as u32
        });
        let id = f[1].trim();
        if !id.is_empty() {
            ids.entry(id.to_uppercase()).or_insert(g);
        }
        if let Some(t) = f.get(12).and_then(|c| taxon_of(c)) {
            *taxa.entry(t).or_default() += 1;
        }
        direct.push((g, term));
        annotations += 1;
    }
    let taxon = taxa.into_iter().max_by_key(|(t, n)| (*n, std::cmp::Reverse(t.clone()))).map(|(t, _)| t).unwrap_or_default();
    direct.sort_unstable();
    direct.dedup();
    // each gene's terms with every term above them, gathered per term
    let above = ontology.ancestors();
    let mut members: Vec<Vec<u32>> = vec![Vec::new(); ontology.terms.len()];
    let mut i = 0;
    let mut seen: HashSet<u32> = HashSet::new();
    while i < direct.len() {
        let g = direct[i].0;
        seen.clear();
        while i < direct.len() && direct[i].0 == g {
            seen.extend(above[direct[i].1 as usize].iter().copied());
            i += 1;
        }
        for &t in &seen {
            members[t as usize].push(g);
        }
    }
    let sets = members
        .into_iter()
        .enumerate()
        // the roots (no parent) hold every annotated gene of their aspect
        .filter(|(t, m)| !m.is_empty() && !ontology.terms[*t].parents.is_empty())
        .map(|(t, mut m)| {
            m.sort_unstable();
            GoSet { term: t as u32, genes: m }
        })
        .collect();
    Ok(Annotations { ontology, genes, ids, sets, date, annotations, taxon })
}

impl Annotations {
    /// The term sets as the page reads them. Without `page`, every gene by
    /// its symbol; with it, only the page's: a gene is named as the page
    /// names the protein whose accession it was annotated under, else by its
    /// symbol when the page has a gene of that name (the terms holding none
    /// left out)
    pub fn to_json(&self, file: &str, page: Option<&PageGenes>) -> Value {
        // each gene's names on the page
        let mut names: Vec<Vec<&str>> = vec![Vec::new(); self.genes.len()];
        let (mut by_id, mut by_name) = (HashSet::new(), HashSet::new());
        match page {
            None => {
                for (g, n) in names.iter_mut().enumerate() {
                    n.push(self.genes[g].as_str());
                }
            }
            Some(p) => {
                for (id, &g) in &self.ids {
                    if let Some(name) = p.proteins.get(id) {
                        names[g as usize].push(name.as_str());
                        by_id.insert(name.as_str());
                    }
                }
                for (g, n) in names.iter_mut().enumerate() {
                    let symbol = self.genes[g].as_str();
                    if p.genes.contains(symbol) {
                        n.push(symbol);
                        by_name.insert(symbol);
                    }
                    n.sort_unstable();
                    n.dedup();
                }
            }
        }
        let mut members: Vec<&str> = Vec::new();
        let sets: Vec<Value> = self
            .sets
            .iter()
            .filter_map(|s| {
                members.clear();
                members.extend(s.genes.iter().flat_map(|&g| names[g as usize].iter().copied()));
                if members.is_empty() {
                    return None;
                }
                members.sort_unstable();
                members.dedup();
                let t = &self.ontology.terms[s.term as usize];
                Some(json!({"id": t.id, "name": t.name, "aspect": aspect_name(t.aspect), "genes": members}))
            })
            .collect();
        let organism = organism_of(file, Some(&self.taxon));
        json!({
            "kind": "go",
            "file": file,
            "ontology": self.ontology.version,
            "release": (!self.ontology.release.is_empty()).then_some(&self.ontology.release),
            "date": self.date,
            "genes": self.genes.len(),
            "annotations": self.annotations,
            "taxon": self.taxon,
            "organism": organism.map(|o| o.2),
            "code": organism.map(|o| o.0),
            // the page's genes found: by a protein's accession, and by name alone
            "matched": page.map(|_| by_id.union(&by_name).count()),
            "matched_by_accession": page.map(|_| by_id.len()),
            "sets": sets,
        })
    }
}

/// Whether a file name is a GO annotation file (GAF, plain or gzipped)
pub fn is_gaf(name: &str) -> bool {
    let n = name.to_ascii_lowercase();
    n.ends_with(".gaf") || n.ends_with(".gaf.gz")
}

/// The folder's ontology: its first OBO file by name, plain or gzipped
/// (go-basic.obo first)
pub fn ontology_file(dir: &Path) -> Option<PathBuf> {
    let name = |p: &PathBuf| p.file_name().map(|n| n.to_string_lossy().to_ascii_lowercase()).unwrap_or_default();
    let mut obo: Vec<PathBuf> = std::fs::read_dir(dir)
        .ok()?
        .filter_map(|e| e.ok().map(|e| e.path()))
        .filter(|p| {
            let n = name(p);
            p.is_file() && (n.ends_with(".obo") || n.ends_with(".obo.gz"))
        })
        .collect();
    obo.sort_by_key(|p| (!name(p).starts_with("go-basic.obo"), p.clone()));
    obo.into_iter().next()
}

/// The ontology an annotation file is read with: the one beside it, else the
/// gene sets folder's, else the one XNova ships (its `go` folder), so that an
/// organism's GAF can be added on its own
pub fn ontology_for(gaf: &Path, top: &Path) -> Option<PathBuf> {
    let own = gaf.parent().and_then(ontology_file);
    own.or_else(|| ontology_file(top)).or_else(|| ontology_file(&top.join("go")))
}

fn stamp(path: &Path) -> Option<(SystemTime, u64)> {
    let m = std::fs::metadata(path).ok()?;
    Some((m.modified().ok()?, m.len()))
}

fn open_text(path: &Path) -> std::io::Result<Box<dyn BufRead>> {
    let file = std::fs::File::open(path)?;
    let gz = path.extension().is_some_and(|x| x.eq_ignore_ascii_case("gz"));
    Ok(if gz {
        Box::new(BufReader::with_capacity(1 << 20, flate2::read::MultiGzDecoder::new(file)))
    } else {
        Box::new(BufReader::with_capacity(1 << 20, file))
    })
}

type Stamped<T> = (PathBuf, (SystemTime, u64), Arc<T>);

/// Annotation files kept read: the last few (a large organism's terms take
/// some tens of MB)
const KEEP_READ: usize = 4;

/// An annotation file's term sets with its ontology, read once (again when
/// either changes)
pub fn annotations(obo: &Path, gaf: &Path) -> Result<Arc<Annotations>, String> {
    static ONTOLOGIES: OnceLock<Mutex<Vec<Stamped<Ontology>>>> = OnceLock::new();
    static READ: OnceLock<Mutex<Vec<Stamped<Annotations>>>> = OnceLock::new();
    let shown = |p: &Path| p.file_name().map(|n| n.to_string_lossy().into_owned()).unwrap_or_default();
    let obo_stamp = stamp(obo).ok_or_else(|| format!("{}: cannot be read", obo.display()))?;
    let ontology = {
        let mut held = ONTOLOGIES.get_or_init(|| Mutex::new(Vec::new())).lock().map_err(|_| "the ontology could not be read")?;
        match held.iter().find(|(p, s, _)| p == obo && *s == obo_stamp) {
            Some((_, _, o)) => o.clone(),
            None => {
                let mut text = String::new();
                open_text(obo).and_then(|mut r| r.read_to_string(&mut text)).map_err(|e| format!("{}: {e}", obo.display()))?;
                let o = Arc::new(Ontology::parse(&text));
                if o.terms.is_empty() {
                    return Err(format!("{}: no GO terms in it", obo.display()));
                }
                held.retain(|(p, _, _)| p != obo);
                held.push((obo.to_path_buf(), obo_stamp, o.clone()));
                o
            }
        }
    };
    let gaf_stamp = stamp(gaf).ok_or_else(|| format!("{}: cannot be read", shown(gaf)))?;
    let mut read = READ.get_or_init(|| Mutex::new(Vec::new())).lock().map_err(|_| "the annotations could not be read")?;
    if let Some(i) = read.iter().position(|(p, s, a)| p == gaf && *s == gaf_stamp && Arc::ptr_eq(&a.ontology, &ontology)) {
        // the most recent last
        let hit = read.remove(i);
        let a = hit.2.clone();
        read.push(hit);
        return Ok(a);
    }
    let a = Arc::new(read_gaf(open_text(gaf).map_err(|e| format!("{}: {e}", shown(gaf)))?, ontology).map_err(|e| format!("{}: {e}", shown(gaf)))?);
    read.retain(|(p, _, _)| p != gaf);
    if read.len() >= KEEP_READ {
        read.remove(0);
    }
    read.push((gaf.to_path_buf(), gaf_stamp, a.clone()));
    Ok(a)
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;

    /// A small ontology: two processes under the root, one part of the
    /// other, an obsolete term, a former id; a function and a component
    pub const OBO: &str = "format-version: 1.2\ndata-version: releases/2026-01-01\n\n\
[Term]\nid: GO:0008150\nname: biological_process\nnamespace: biological_process\n\n\
[Term]\nid: GO:0000001\nname: process A\nnamespace: biological_process\nis_a: GO:0008150 ! biological_process\n\n\
[Term]\nid: GO:0000002\nname: process B\nnamespace: biological_process\nalt_id: GO:0000009\nis_a: GO:0008150 ! biological_process\nrelationship: part_of GO:0000001 ! process A\n\n\
[Term]\nid: GO:0000003\nname: process C\nnamespace: biological_process\nis_a: GO:0000002 ! process B\nrelationship: regulates GO:0000001 ! process A\n\n\
[Term]\nid: GO:0000004\nname: old process\nnamespace: biological_process\nis_obsolete: true\n\n\
[Term]\nid: GO:0003674\nname: molecular_function\nnamespace: molecular_function\n\n\
[Term]\nid: GO:0000005\nname: binding X\nnamespace: molecular_function\nis_a: GO:0003674 ! molecular_function\n\n\
[Term]\nid: GO:0005575\nname: cellular_component\nnamespace: cellular_component\n\n\
[Term]\nid: GO:0000006\nname: complex Y\nnamespace: cellular_component\nis_a: GO:0005575 ! cellular_component\n\n\
[Typedef]\nid: part_of\nname: part of\n";

    pub const GAF: &str = "!gaf-version: 2.2\n!date-generated: 2026-01-02\n\
UniProtKB\tP1\tgen1\tinvolved_in\tGO:0000003\tPMID:1\tIDA\t\tP\tGene 1\t\tprotein\ttaxon:9606\t20260101\tUniProt\n\
UniProtKB\tP2\tGEN2\tinvolved_in\tGO:0000009\tPMID:1\tIEA\t\tP\tGene 2\t\tprotein\ttaxon:9606\t20260101\tUniProt\n\
UniProtKB\tP3\tGEN3\tNOT|involved_in\tGO:0000001\tPMID:1\tIDA\t\tP\tGene 3\t\tprotein\ttaxon:9606\t20260101\tUniProt\n\
UniProtKB\tP3\tGEN3\tenables\tGO:0000005\tPMID:1\tIDA\t\tF\tGene 3\t\tprotein\ttaxon:9606\t20260101\tUniProt\n\
UniProtKB\tP4\tGEN4\tinvolved_in\tGO:0000004\tPMID:1\tIDA\t\tP\tGene 4\t\tprotein\ttaxon:9606\t20260101\tUniProt\n\
UniProtKB\tP5\t\tpart_of\tGO:0000006\tPMID:1\tIDA\t\tC\t\t\tprotein\ttaxon:9606\t20260101\tUniProt\n\
UniProtKB\tP1\tGEN1\tinvolved_in\tGO:0000001\tPMID:2\tTAS\t\tP\tGene 1\t\tprotein\ttaxon:9606\t20260101\tUniProt\n";

    fn sets_of(a: &Annotations) -> Vec<(String, &'static str, Vec<String>)> {
        let mut out: Vec<_> = a
            .sets
            .iter()
            .map(|s| {
                let t = &a.ontology.terms[s.term as usize];
                (t.id.clone(), aspect_name(t.aspect), s.genes.iter().map(|&g| a.genes[g as usize].clone()).collect())
            })
            .collect();
        out.sort();
        out
    }

    #[test]
    fn ontology_terms_and_edges() {
        let o = Ontology::parse(OBO);
        assert_eq!(o.version, "releases/2026-01-01");
        assert_eq!(o.terms.len(), 8, "the obsolete term left out");
        assert!(o.find("GO:0000004").is_none());
        assert_eq!(o.find("GO:0000009"), o.find("GO:0000002"), "a former id finds its term");
        let c = &o.terms[o.find("GO:0000003").unwrap() as usize];
        assert_eq!((c.name.as_str(), c.aspect), ("process C", b'P'));
        assert_eq!(c.parents, vec![o.find("GO:0000002").unwrap()], "regulates is no edge to climb");
        let above = o.ancestors();
        let ids = |t: &str| {
            let mut v: Vec<&str> = above[o.find(t).unwrap() as usize].iter().map(|&x| o.terms[x as usize].id.as_str()).collect();
            v.sort();
            v
        };
        assert_eq!(ids("GO:0000003"), vec!["GO:0000001", "GO:0000002", "GO:0000003", "GO:0008150"]);
        assert_eq!(ids("GO:0000005"), vec!["GO:0000005", "GO:0003674"]);
    }

    /// XNova's trimmed copy names the release that carries the ontology in
    /// its remark (make_go_bundle.py writes it); the page shows both dates
    #[test]
    fn release_named_by_the_remark() {
        let remark = "remark: XNova: a trimmed copy of go-basic.obo (releases/2026-07-26, GO Consortium release 2026-08-05, \
            doi:10.5281/zenodo.21844811, http://current.geneontology.org/ontology/go-basic.obo, CC BY 4.0): the current terms";
        let o = Ontology::parse(&OBO.replacen("\n\n", &format!("\n{remark}\n\n"), 1));
        assert_eq!((o.version.as_str(), o.release.as_str()), ("releases/2026-01-01", "2026-08-05"));
        let a = read_gaf(GAF.as_bytes(), Arc::new(o)).unwrap();
        let all = a.to_json("go/HUMAN-uniprot.gaf.gz", None);
        assert_eq!((all["ontology"].clone(), all["release"].clone(), all["date"].clone()), (json!("releases/2026-01-01"), json!("2026-08-05"), json!("2026-01-02")));
        assert_eq!(Ontology::parse(OBO).release, "", "no remark, no release");
        assert_eq!(release_of("GO Consortium release 2026-8-5, ..."), None, "only a whole date");
        assert_eq!(release_of("a remark of another kind"), None);
    }

    #[test]
    fn annotations_climb_the_ontology() {
        let o = Arc::new(Ontology::parse(OBO));
        let a = read_gaf(GAF.as_bytes(), o).unwrap();
        assert_eq!(a.date, "2026-01-02");
        // NOT and the obsolete term left out; a symbol named once, in upper case
        assert_eq!(a.annotations, 5);
        let s = |v: &[&str]| v.iter().map(|x| x.to_string()).collect::<Vec<_>>();
        assert_eq!(
            sets_of(&a),
            vec![
                ("GO:0000001".to_string(), "BP", s(&["GEN1", "GEN2"])),
                ("GO:0000002".to_string(), "BP", s(&["GEN1", "GEN2"])),
                ("GO:0000003".to_string(), "BP", s(&["GEN1"])),
                ("GO:0000005".to_string(), "MF", s(&["GEN3"])),
                ("GO:0000006".to_string(), "CC", s(&["P5"])),
            ],
            "roots left out; a gene without a symbol named by its id"
        );
        let all = a.to_json("test.gaf", None);
        assert_eq!(all["sets"].as_array().unwrap().len(), 5);
        assert_eq!(all["ontology"], "releases/2026-01-01");
        assert_eq!(all["release"], Value::Null, "GO's own files name no release date");
        let page = PageGenes::from_json(&json!({"genes": ["gen2"]})).unwrap();
        let some = a.to_json("test.gaf", Some(&page));
        assert_eq!(some["sets"], json!([
            {"id": "GO:0000001", "name": "process A", "aspect": "BP", "genes": ["GEN2"]},
            {"id": "GO:0000002", "name": "process B", "aspect": "BP", "genes": ["GEN2"]},
        ]));
        assert_eq!((some["matched"].clone(), some["matched_by_accession"].clone()), (json!(1), json!(0)));
        assert_eq!(a.taxon, "9606");
    }

    /// The page's proteins found by accession (an isoform by its entry), named
    /// as the page names them; by gene name where the accession is unknown
    #[test]
    fn proteins_by_accession_then_name() {
        let o = Arc::new(Ontology::parse(OBO));
        let a = read_gaf(GAF.as_bytes(), o).unwrap();
        // P1 is the page's ALIAS1 (another gene name), P3-2 an isoform of P3;
        // GEN2 by name; P9 and NOPE unknown
        let page = PageGenes::from_json(&json!({
            "genes": ["ALIAS1", "GEN2", "OTHER3", "NOPE"],
            "proteins": [["p1", "ALIAS1"], ["P3-2", "OTHER3"], ["P9", "NOPE"]],
        }))
        .unwrap();
        assert_eq!(page.proteins.get("P3").map(String::as_str), Some("OTHER3"), "an isoform stands for its entry");
        let j = a.to_json("HUMAN-uniprot.gaf", Some(&page));
        let genes = |id: &str| j["sets"].as_array().unwrap().iter().find(|s| s["id"] == id).map(|s| s["genes"].clone());
        assert_eq!(genes("GO:0000001"), Some(json!(["ALIAS1", "GEN2"])));
        assert_eq!(genes("GO:0000003"), Some(json!(["ALIAS1"])));
        assert_eq!(genes("GO:0000005"), Some(json!(["OTHER3"])));
        assert_eq!(genes("GO:0000006"), None, "P5: not on the page");
        assert_eq!((j["matched"].clone(), j["matched_by_accession"].clone()), (json!(3), json!(2)));
        assert_eq!((j["code"].clone(), j["organism"].clone(), j["taxon"].clone()), (json!("HUMAN"), json!("Homo sapiens"), json!("9606")));
    }

    #[test]
    fn organisms_by_file_name_or_taxon() {
        assert_eq!(organism_of("go/MOUSE-uniprot.gaf.gz", None).map(|o| o.2), Some("Mus musculus"));
        assert_eq!(organism_of("YEAST-mod.gaf", Some("9606")).map(|o| o.0), Some("YEAST"), "the name first");
        assert_eq!(organism_of("goa_human.gaf.gz", Some("9606")).map(|o| o.0), Some("HUMAN"));
        assert_eq!(organism_of("goa_human.gaf.gz", None), None);
        assert_eq!(organism_of("my-own.gaf", Some("1")), None);
        assert_eq!(taxon_of("taxon:9606|taxon:11676").as_deref(), Some("9606"));
        assert_eq!(taxon_of("").as_deref(), None);
    }

    /// Gzipped files, read once and again when changed
    #[test]
    fn gzipped_files_read_once() {
        use std::io::Write;
        let dir = std::env::temp_dir().join(format!("xnova-go-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let gz = |name: &str, text: &str| {
            let mut e = flate2::write::GzEncoder::new(std::fs::File::create(dir.join(name)).unwrap(), flate2::Compression::fast());
            e.write_all(text.as_bytes()).unwrap();
            e.finish().unwrap();
        };
        gz("go-basic.obo.gz", OBO);
        gz("test.gaf.gz", GAF);
        std::fs::write(dir.join("other.obo"), "format-version: 1.2\n").unwrap();
        let obo = ontology_file(&dir).unwrap();
        assert_eq!(obo.file_name().unwrap(), "go-basic.obo.gz", "go-basic first");
        assert_eq!(first_taxon(&dir.join("test.gaf.gz")).as_deref(), Some("9606"));
        let a = annotations(&obo, &dir.join("test.gaf.gz")).unwrap();
        assert_eq!(a.sets.len(), 5);
        assert!(Arc::ptr_eq(&a, &annotations(&obo, &dir.join("test.gaf.gz")).unwrap()), "read once");
        std::thread::sleep(std::time::Duration::from_millis(20));
        gz("test.gaf.gz", &GAF.replace("GO:0000005", "GO:0000006"));
        let b = annotations(&obo, &dir.join("test.gaf.gz")).unwrap();
        assert!(!Arc::ptr_eq(&a, &b), "read again once changed");
        assert_eq!(b.sets.len(), 4, "the function annotation now a component one");
        assert!(annotations(&obo, &dir.join("missing.gaf")).is_err());
        // a GAF in a folder of its own: the ontology beside it, else the top
        // folder's, else the go folder's
        let (sub, go) = (dir.join("mine"), dir.join("go"));
        std::fs::create_dir_all(&sub).unwrap();
        std::fs::create_dir_all(&go).unwrap();
        assert_eq!(ontology_for(&sub.join("x.gaf"), &dir), Some(obo.clone()), "the top folder's");
        std::fs::write(go.join("go-basic.obo"), OBO).unwrap();
        std::fs::write(sub.join("own.obo"), OBO).unwrap();
        assert_eq!(ontology_for(&sub.join("x.gaf"), &dir), Some(sub.join("own.obo")), "its own folder's first");
        let _ = std::fs::remove_dir_all(&dir);
        let only_go = std::env::temp_dir().join(format!("xnova-go-only-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&only_go);
        std::fs::create_dir_all(only_go.join("go")).unwrap();
        std::fs::write(only_go.join("go").join("go-basic.obo"), OBO).unwrap();
        assert_eq!(ontology_for(&only_go.join("human.gaf"), &only_go), Some(only_go.join("go").join("go-basic.obo")), "the one XNova ships");
        let _ = std::fs::remove_dir_all(&only_go);
    }

    #[test]
    fn a_cycle_ends() {
        let o = Ontology::parse("[Term]\nid: GO:1\nname: a\nnamespace: biological_process\nis_a: GO:2\n\n[Term]\nid: GO:2\nname: b\nnamespace: biological_process\nis_a: GO:1\n");
        let above = o.ancestors();
        assert!(above.iter().all(|a| !a.is_empty() && a.len() <= 2));
    }
}
