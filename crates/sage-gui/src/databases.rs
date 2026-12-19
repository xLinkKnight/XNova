//! Downloading a protein database (FASTA) from UniProt: the reference
//! proteome of an organism, with its reviewed entries (Swiss-Prot), their
//! isoforms, the unreviewed ones (TrEMBL), the Biognosys iRT peptides and
//! common contaminants as chosen. Opened by the Download… button beside
//! each FASTA field.
//!
//! The window lists the 30 organisms most studied by mass spectrometry (the
//! ten most used first, by their datasets in PRIDE), and finds any other
//! organism by name or taxon ID. Each organism's reference proteome, its
//! counts and its date are asked from UniProt when the window opens, so that
//! they are UniProt's current ones (a reference proteome can change: dog's
//! and Chinese hamster's did). XNova asks rest.uniprot.org only then and
//! when you download, and sends organism and proteome IDs only. UniProt's
//! data are CC BY 4.0.
//!
//! A download is written beside its final name, checked (as many sequences
//! as UniProt counts, every header UniProt's), and only then renamed; a
//! `.json` beside it records the UniProt release, the proteome, the query
//! and the counts.

use std::collections::HashSet;
use std::io::{BufRead, BufReader, Read, Write};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::mpsc::{channel, Receiver};
use std::sync::{Arc, Mutex};
use std::time::Duration;

use eframe::egui::{self, Color32, RichText};
use serde::{Deserialize, Serialize};
use serde_json::{json, Value};

const UNIPROT: &str = "https://rest.uniprot.org";

/// One of the organisms the window lists
pub struct Organism {
    pub common: &'static str,
    pub taxon: u32,
    /// PRIDE datasets naming it (2026-12-18): the list's order
    pub pride: u32,
}

/// The organisms most studied by mass spectrometry, by their PRIDE datasets
/// (the GO bundle's 25 and five more); the first [`TOP`] are listed first
pub const ORGANISMS: &[Organism] = &[
    Organism { common: "Human", taxon: 9606, pride: 20692 },
    Organism { common: "Mouse", taxon: 10090, pride: 9100 },
    Organism { common: "Baker's yeast", taxon: 559292, pride: 1517 },
    Organism { common: "Thale cress", taxon: 3702, pride: 1445 },
    Organism { common: "Rat", taxon: 10116, pride: 1278 },
    Organism { common: "E. coli K-12", taxon: 83333, pride: 1200 },
    Organism { common: "Cattle", taxon: 9913, pride: 694 },
    Organism { common: "Fruit fly", taxon: 7227, pride: 556 },
    Organism { common: "Pig", taxon: 9823, pride: 419 },
    Organism { common: "Nematode", taxon: 6239, pride: 312 },
    Organism { common: "Rice", taxon: 39947, pride: 246 },
    Organism { common: "S. aureus NCTC 8325", taxon: 93061, pride: 238 },
    Organism { common: "T. brucei", taxon: 185431, pride: 219 },
    Organism { common: "Malaria parasite 3D7", taxon: 36329, pride: 206 },
    Organism { common: "Chicken", taxon: 9031, pride: 195 },
    Organism { common: "Zebrafish", taxon: 7955, pride: 180 },
    Organism { common: "Wheat", taxon: 4565, pride: 156 },
    Organism { common: "Maize", taxon: 4577, pride: 146 },
    Organism { common: "African clawed frog", taxon: 8355, pride: 143 },
    Organism { common: "Horse", taxon: 9796, pride: 141 },
    Organism { common: "Candida", taxon: 237561, pride: 137 },
    Organism { common: "Green alga", taxon: 3055, pride: 126 },
    Organism { common: "Soybean", taxon: 3847, pride: 104 },
    Organism { common: "Dog", taxon: 9615, pride: 100 },
    Organism { common: "SARS-CoV-2", taxon: 2697049, pride: 66 },
    Organism { common: "Chinese hamster (CHO)", taxon: 10029, pride: 65 },
    Organism { common: "M. tuberculosis H37Rv", taxon: 83332, pride: 57 },
    Organism { common: "Fission yeast", taxon: 284812, pride: 56 },
    Organism { common: "Rhesus macaque", taxon: 9544, pride: 54 },
    Organism { common: "B. subtilis 168", taxon: 224308, pride: 46 },
];

/// How many of [`ORGANISMS`] are listed first: the most used in mass spectrometry
pub const TOP: usize = 10;

/// The Biognosys iRT kit's 11 peptides, in iRT order (Escher et al.,
/// Proteomics 2012, doi:10.1002/pmic.201100463, Table 1); each ends in K or
/// R and the next starts with no P, so trypsin releases each
pub const IRT_PEPTIDES: [&str; 11] = [
    "LGGNEQVTR",
    "GAGSSEPVTGLDAK",
    "VEATFGVDESNAK",
    "YILAGVENSK",
    "TPVISGGPYEYR",
    "TPVITGAPYEYR",
    "DGLDAASYYAPVR",
    "ADVTPADFSEWSK",
    "GTFIIDPGGVIR",
    "GTFIIDPAAVIR",
    "LFLQFGAQGSPFLK",
];

/// The iRT peptides as one FASTA entry
pub fn irt_entry() -> String {
    format!(
        ">iRT|Biognosys_iRT_peptides Biognosys iRT kit peptides, 11 joined in iRT order (Escher et al., Proteomics 2012, doi:10.1002/pmic.201100463)\n{}\n",
        IRT_PEPTIDES.concat()
    )
}

/// Common contaminants: the UniProt accessions of the GPM's cRAP (common
/// Repository of Adventitious Proteins, version 2012.01.01, thegpm.org/crap):
/// laboratory proteins, dust and contact proteins, molecular weight markers,
/// the Sigma-Aldrich Universal Protein Standard and a yeast virus. Two that
/// UniProt has since split are replaced: P04188 (Glu-C) by P0C1U8, P04745
/// (salivary amylase) by P0DUB6. Their sequences are taken from UniProt
pub const CONTAMINANTS: &[&str] = &[
    // laboratory proteins
    "P02769", "P00766", "P00767", "P00711", "Q7M135", "P00792", "P00791", "Q10735", "P30879", "P0C1U8", "P00760",
    "Q29463", "P00761", "P02662", "P02663", "P02666", "P02668", "P42212", "P81054",
    // dust and contact proteins
    "P0DUB6", "P13645", "P35527", "P04264", "P35908", "Q15323", "Q14532", "O76011", "Q92764", "O76013", "O76014",
    "O76015", "O76009", "Q14525", "Q14533", "Q9NSB4", "P78385", "Q9NSB2", "P78386", "O43790", "O77727", "P02534",
    "P25690", "P02539", "P15241", "P25691", "P02444", "P02445", "P02443", "P02441", "Q02958", "P02438", "P02439",
    "P02440", "P08131", "P26372", "O82803", "P15252",
    // molecular weight markers and standard proteins
    "P00004", "P00921", "P00330", "P00883", "P00698", "P68082", "P01012", "P00722", "P00366",
    // the Sigma-Aldrich Universal Protein Standard
    "P02768", "P01008", "P08758", "P61769", "P55957", "P00915", "P00918", "P04040", "P07339", "P08311", "P01031",
    "P02741", "P00167", "P99999", "P01133", "P05413", "P06396", "P08263", "P09211", "P69905", "P68871", "P01344",
    "P10145", "P06732", "P00709", "P41159", "P61626", "P02144", "Q15843", "P15559", "P16083", "P01127", "P62937",
    "Q06830", "P01112", "P02753", "P00441", "P63165", "P12081", "P10636", "P10599", "P01375", "P02787", "P02788",
    "P51965", "O00762", "P63279", "P62979",
    // a common viral contaminant
    "P32503",
];

/// What a contaminant's header starts with, so that results can be told apart
pub const CONTAMINANT_PREFIX: &str = "contam_";

/// An organism's reference proteome, as UniProt counts it
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct Proteome {
    pub upid: String,
    pub taxon: u32,
    pub scientific: String,
    /// The list's common name; UniProt's for an organism found by name
    pub common: String,
    pub reviewed: u64,
    pub unreviewed: u64,
    pub isoforms: u64,
    /// When UniProt last changed the proteome (YYYY-MM-DD)
    pub modified: String,
    /// Its place in [`ORGANISMS`]; none for one found by name or ID
    pub rank: Option<usize>,
}

/// The proteomes the window lists, and UniProt's release
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct Catalog {
    pub release: String,
    pub release_date: String,
    /// When it was asked (UTC, for the cached copy's note)
    pub fetched: String,
    pub proteomes: Vec<Proteome>,
}

/// What a download holds
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub struct Options {
    pub reviewed: bool,
    pub isoforms: bool,
    pub trembl: bool,
    pub irt: bool,
    pub contaminants: bool,
}

impl Default for Options {
    fn default() -> Self {
        Options { reviewed: true, isoforms: false, trembl: false, irt: false, contaminants: false }
    }
}

impl Options {
    /// The proteome's sequences these options take from UniProt (without
    /// the contaminants and iRT entry); isoforms are Swiss-Prot's
    pub fn proteome_count(&self, p: &Proteome) -> u64 {
        (if self.reviewed { p.reviewed } else { 0 })
            + (if self.reviewed && self.isoforms { p.isoforms } else { 0 })
            + (if self.trembl { p.unreviewed } else { 0 })
    }
    /// Everything in the file: contaminants counted all (those already in
    /// the proteome are left out when downloading)
    pub fn count(&self, p: &Proteome) -> u64 {
        self.proteome_count(p) + u64::from(self.irt) + if self.contaminants { CONTAMINANTS.len() as u64 } else { 0 }
    }
    /// UniProt's query for the proteome's part, and whether to ask for isoforms;
    /// `None` without reviewed or unreviewed entries
    pub fn query(&self, upid: &str) -> Option<(String, bool)> {
        let status = match (self.reviewed, self.trembl) {
            (true, true) => "",
            (true, false) => " AND reviewed:true",
            (false, true) => " AND reviewed:false",
            (false, false) => return None,
        };
        Some((format!("proteome:{upid}{status}"), self.reviewed && self.isoforms))
    }
    /// What the file name says of them: `reviewed-isoforms-trembl-iRT-contaminants`
    pub fn tag(&self) -> String {
        let mut parts = Vec::new();
        if self.reviewed {
            parts.push(if self.isoforms { "reviewed-isoforms" } else { "reviewed" });
        }
        if self.trembl {
            parts.push("trembl");
        }
        if self.irt {
            parts.push("iRT");
        }
        if self.contaminants {
            parts.push("contaminants");
        }
        parts.join("-")
    }
}

/// The file name offered: `Human_UP000005640_reviewed-iRT_UniProt-2026_04.fasta`
pub fn default_name(p: &Proteome, o: &Options, release: &str) -> String {
    let base = if p.common.is_empty() { &p.scientific } else { &p.common };
    let mut name = String::new();
    let mut gap = false;
    // the name without its parentheses, letters and digits joined by _
    let mut depth = 0;
    for c in base.chars() {
        match c {
            '(' => depth += 1,
            ')' => depth -= 1,
            c if depth == 0 && c.is_ascii_alphanumeric() => {
                if gap && !name.is_empty() {
                    name.push('_');
                }
                name.push(c);
                gap = false;
            }
            _ => gap = true,
        }
    }
    let release = if release.is_empty() { String::new() } else { format!("_UniProt-{release}") };
    format!("{name}_{}_{}{release}.fasta", p.upid, o.tag())
}

/// Where downloads go at first: `Databases` beside sage.exe (else beside sage-gui)
pub fn default_folder(sage_exe: &str) -> PathBuf {
    let beside = Path::new(sage_exe).parent().filter(|d| !d.as_os_str().is_empty() && d.is_dir()).map(Path::to_path_buf);
    let dir = beside.or_else(|| std::env::current_exe().ok().and_then(|e| e.parent().map(Path::to_path_buf)));
    dir.unwrap_or_else(|| PathBuf::from(".")).join("Databases")
}

/// A scientific name without its strain or isolate: `Escherichia coli (strain K12)` -> `Escherichia coli`
pub fn species(name: &str) -> &str {
    name.find(" (").map_or(name, |i| &name[..i])
}

/// A count with thousands separated: 20,414
pub fn thousands(n: u64) -> String {
    let s = n.to_string();
    let mut out = String::new();
    for (i, c) in s.chars().enumerate() {
        if i > 0 && (s.len() - i) % 3 == 0 {
            out.push(',');
        }
        out.push(c);
    }
    out
}

/// 2026-07-07 as 7 Jul 2026
pub fn day(date: &str) -> String {
    const MONTHS: [&str; 12] = ["Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec"];
    let p: Vec<&str> = date.split('-').collect();
    match (p.first(), p.get(1).and_then(|m| m.parse::<usize>().ok()), p.get(2).and_then(|d| d.parse::<u32>().ok())) {
        (Some(y), Some(m), Some(d)) if (1..=12).contains(&m) => format!("{d} {} {y}", MONTHS[m - 1]),
        _ => date.to_string(),
    }
}

/// About how large the file is, from its sequences (UniProt's FASTA: about 0.6 KB each)
pub fn megabytes(sequences: u64) -> String {
    let mb = sequences as f64 * 620.0 / 1048576.0;
    if mb < 1.0 {
        format!("{mb:.1} MB")
    } else {
        format!("{} MB", thousands(mb.round() as u64))
    }
}

// ---------------------------------------------------------------- UniProt

fn agent() -> ureq::Agent {
    ureq::AgentBuilder::new()
        .timeout_connect(Duration::from_secs(30))
        .timeout_read(Duration::from_secs(300))
        .try_proxy_from_env(true)
        .user_agent(concat!("XNova/", env!("CARGO_PKG_VERSION"), " (sage-gui)"))
        .build()
}

fn failed(e: ureq::Error) -> String {
    match e {
        ureq::Error::Status(code, response) => {
            let text: String = response.into_string().unwrap_or_default().chars().take(200).collect();
            format!("UniProt answered {code}: {text}")
        }
        e => format!("Could not reach UniProt (rest.uniprot.org): {e}"),
    }
}

/// An answer's reader with gzip undone, once or twice (UniProt can gzip its
/// answers twice when they are asked for gzip, and ureq undoes one layer)
fn plain(reader: impl Read + Send + 'static) -> std::io::Result<Box<dyn BufRead + Send>> {
    let mut r: Box<dyn BufRead + Send> = Box::new(BufReader::with_capacity(1 << 16, reader));
    for _ in 0..2 {
        if r.fill_buf()?.starts_with(&[0x1f, 0x8b]) {
            r = Box::new(BufReader::with_capacity(1 << 16, flate2::read::MultiGzDecoder::new(r)));
        } else {
            break;
        }
    }
    Ok(r)
}

fn json_of(response: ureq::Response) -> Result<Value, String> {
    let mut text = String::new();
    plain(response.into_reader()).and_then(|mut r| r.read_to_string(&mut text)).map_err(|e| format!("UniProt's answer could not be read: {e}"))?;
    serde_json::from_str(&text).map_err(|e| format!("UniProt's answer is not JSON: {e}"))
}

/// The reference proteomes among UniProt's proteome entries, one per
/// organism: the one with most reviewed entries, then most proteins (an
/// organism can have two, as Arabidopsis does)
pub fn reference_proteomes(entries: &[Value]) -> Vec<Proteome> {
    let mut best: Vec<(Proteome, u64)> = Vec::new();
    for e in entries {
        if e["proteomeType"].as_str() != Some("Reference proteome") {
            continue;
        }
        let stats = &e["proteomeStatistics"];
        let n = |k: &str| stats[k].as_u64().unwrap_or(0);
        let tax = &e["taxonomy"];
        let p = Proteome {
            upid: e["id"].as_str().unwrap_or_default().to_string(),
            taxon: tax["taxonId"].as_u64().unwrap_or(0) as u32,
            scientific: tax["scientificName"].as_str().unwrap_or_default().to_string(),
            common: tax["commonName"].as_str().unwrap_or_default().to_string(),
            reviewed: n("reviewedProteinCount"),
            unreviewed: n("unreviewedProteinCount"),
            isoforms: n("isoformProteinCount"),
            modified: e["modified"].as_str().unwrap_or_default().to_string(),
            rank: None,
        };
        let total = e["proteinCount"].as_u64().unwrap_or(p.reviewed + p.unreviewed);
        if p.upid.is_empty() {
            continue;
        }
        match best.iter_mut().find(|(b, _)| b.taxon == p.taxon) {
            Some(b) if (p.reviewed, total) > (b.0.reviewed, b.1) => *b = (p, total),
            Some(_) => {}
            None => best.push((p, total)),
        }
    }
    best.into_iter().map(|(p, _)| p).collect()
}

/// A `Link` header's next page: `<https://...>; rel="next"`
fn next_page(link: Option<&str>) -> Option<String> {
    let link = link?;
    let at = link.find("rel=\"next\"")?;
    let url = link[..at].rsplit_once('<')?.1.split_once('>')?.0;
    Some(url.to_string())
}

/// Proteome entries for a query (up to 2,500: five pages), and UniProt's release
fn proteome_search(agent: &ureq::Agent, query: &str) -> Result<(Vec<Value>, String, String), String> {
    let response =
        agent.get(&format!("{UNIPROT}/proteomes/search")).query("query", query).query("format", "json").query("size", "500").call().map_err(failed)?;
    let release = response.header("X-UniProt-Release").unwrap_or_default().to_string();
    let date = response.header("X-UniProt-Release-Date").unwrap_or_default().to_string();
    let mut next = next_page(response.header("Link"));
    let mut entries = json_of(response)?["results"].as_array().cloned().unwrap_or_default();
    for _ in 0..4 {
        let Some(url) = next.take() else { break };
        let response = agent.get(&url).call().map_err(failed)?;
        next = next_page(response.header("Link"));
        entries.extend(json_of(response)?["results"].as_array().cloned().unwrap_or_default());
    }
    Ok((entries, release, date))
}

/// The listed organisms' reference proteomes, in the list's order
pub fn fetch_catalog() -> Result<Catalog, String> {
    let query = ORGANISMS.iter().map(|o| format!("organism_id:{}", o.taxon)).collect::<Vec<_>>().join(" OR ");
    let (entries, release, release_date) = proteome_search(&agent(), &query)?;
    let found = reference_proteomes(&entries);
    let mut proteomes = Vec::new();
    for (rank, o) in ORGANISMS.iter().enumerate() {
        if let Some(p) = found.iter().find(|p| p.taxon == o.taxon) {
            proteomes.push(Proteome { common: o.common.to_string(), rank: Some(rank), ..p.clone() });
        }
    }
    if proteomes.is_empty() {
        return Err("UniProt listed none of the organisms' reference proteomes".into());
    }
    Ok(Catalog { release, release_date, fetched: now_utc(), proteomes })
}

/// Another organism's reference proteomes: by taxon ID, else by name
pub fn find(text: &str) -> Result<Vec<Proteome>, String> {
    let t = text.trim();
    if t.is_empty() {
        return Err("Enter an organism's name or taxon ID".into());
    }
    let query = if t.chars().all(|c| c.is_ascii_digit()) {
        format!("organism_id:{t}")
    } else {
        format!("organism_name:\"{}\"", t.replace('"', ""))
    };
    let (entries, _, _) = proteome_search(&agent(), &query)?;
    let mut found = reference_proteomes(&entries);
    if found.is_empty() {
        return Err(format!("UniProt has no reference proteome for \"{t}\""));
    }
    found.sort_by(|a, b| b.reviewed.cmp(&a.reviewed).then(b.unreviewed.cmp(&a.unreviewed)));
    found.truncate(25);
    Ok(found)
}

/// UniProt's count for a query (X-Total-Results)
fn count(agent: &ureq::Agent, query: &str, isoforms: bool) -> Result<u64, String> {
    let mut request = agent.get(&format!("{UNIPROT}/uniprotkb/search")).query("query", query).query("size", "0");
    if isoforms {
        request = request.query("includeIsoform", "true");
    }
    let response = request.call().map_err(failed)?;
    response.header("X-Total-Results").and_then(|n| n.trim().parse().ok()).ok_or_else(|| "UniProt gave no count".to_string())
}

fn now_utc() -> String {
    let secs = std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH).map(|d| d.as_secs()).unwrap_or(0);
    let (days, rest) = ((secs / 86400) as i64, secs % 86400);
    // civil date from days since 1970 (Howard Hinnant's algorithm)
    let z = days + 719468;
    let era = z.div_euclid(146097);
    let doe = z - era * 146097;
    let yoe = (doe - doe / 1460 + doe / 36524 - doe / 146096) / 365;
    let doy = doe - (365 * yoe + yoe / 4 - yoe / 100);
    let mp = (5 * doy + 2) / 153;
    let d = doy - (153 * mp + 2) / 5 + 1;
    let m = if mp < 10 { mp + 3 } else { mp - 9 };
    let y = yoe + era * 400 + i64::from(m <= 2);
    format!("{y:04}-{m:02}-{d:02}T{:02}:{:02}:{:02}Z", rest / 3600, rest % 3600 / 60, rest % 60)
}

// ---------------------------------------------------------------- the cache

fn cache_path() -> Option<PathBuf> {
    let base = std::env::var_os("APPDATA").or_else(|| std::env::var_os("HOME"))?;
    Some(PathBuf::from(base).join("sage-gui").join("uniprot-proteomes.json"))
}

/// The last catalog UniProt gave, for when it cannot be reached
pub fn load_cache() -> Option<Catalog> {
    serde_json::from_str(&std::fs::read_to_string(cache_path()?).ok()?).ok()
}

fn save_cache(c: &Catalog) {
    if let Some(path) = cache_path() {
        let _ = std::fs::create_dir_all(path.parent().unwrap_or(Path::new(".")));
        let _ = std::fs::write(path, serde_json::to_string_pretty(c).unwrap_or_default());
    }
}

/// A catalog for pictures: UniProt's now, else the cached one, else the list without counts
#[cfg(test)]
pub fn picture_catalog() -> Catalog {
    fetch_catalog().ok().or_else(load_cache).unwrap_or_else(|| Catalog {
        proteomes: ORGANISMS
            .iter()
            .enumerate()
            .map(|(i, o)| Proteome { common: o.common.into(), taxon: o.taxon, upid: format!("UP{i:09}"), rank: Some(i), ..Default::default() })
            .collect(),
        ..Default::default()
    })
}

// ---------------------------------------------------------------- downloading

/// How a download is going, for the window
#[derive(Clone, Debug, Default)]
pub struct Progress {
    pub stage: String,
    pub sequences: u64,
    pub expected: u64,
    pub done: Option<Result<Summary, String>>,
}

/// What a finished download wrote
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Summary {
    pub path: PathBuf,
    pub sequences: u64,
    pub contaminants_added: usize,
    pub contaminants_in_proteome: usize,
    pub contaminants_missing: Vec<String>,
    pub irt: bool,
}

/// One download: the proteome, the options and where it goes
#[derive(Clone, Debug)]
pub struct Request {
    pub proteome: Proteome,
    pub options: Options,
    pub path: PathBuf,
    pub release: String,
    pub release_date: String,
}

/// A FASTA header's accession: `>sp|P12345-2|NAME_HUMAN ...` -> `P12345-2`
pub fn accession_of(header: &str) -> Option<&str> {
    let rest = header.strip_prefix('>')?;
    let mut parts = rest.split('|');
    match (parts.next(), parts.next()) {
        (Some("sp" | "tr"), Some(acc)) if !acc.is_empty() => Some(acc),
        _ => None,
    }
}

/// Copy UniProt's FASTA from `input` to `out`: its sequences counted, each
/// header checked as UniProt's, its accessions (and their entries, without
/// an isoform's number) noted. `tick` hears the count now and then and says
/// whether to go on
pub fn copy_fasta(
    input: &mut dyn BufRead,
    out: &mut dyn Write,
    accessions: &mut HashSet<String>,
    tick: &mut dyn FnMut(u64) -> bool,
) -> Result<u64, String> {
    let mut line = String::new();
    let mut sequences = 0u64;
    loop {
        line.clear();
        let n = input.read_line(&mut line).map_err(|e| format!("the download broke off: {e}"))?;
        if n == 0 {
            break;
        }
        if line.starts_with('>') {
            let acc = accession_of(line.trim_end()).ok_or_else(|| format!("UniProt sent a header that is not UniProt's: {}", line.trim_end().chars().take(80).collect::<String>()))?;
            accessions.insert(acc.to_string());
            if let Some((entry, _)) = acc.split_once('-') {
                accessions.insert(entry.to_string());
            }
            sequences += 1;
            if sequences % 2000 == 0 && !tick(sequences) {
                return Err("Cancelled".into());
            }
        } else if sequences == 0 && !line.trim().is_empty() {
            return Err("UniProt's answer is not FASTA".into());
        }
        out.write_all(line.as_bytes()).map_err(|e| format!("the file could not be written: {e}"))?;
        if !line.ends_with('\n') {
            out.write_all(b"\n").map_err(|e| format!("the file could not be written: {e}"))?;
        }
    }
    Ok(sequences)
}

/// The contaminants not in the proteome already, their headers marked with
/// [`CONTAMINANT_PREFIX`]: (text to append, added, already there, missing from UniProt)
pub fn contaminant_entries(fasta: &str, present: &HashSet<String>) -> (String, usize, usize, Vec<String>) {
    let mut out = String::new();
    let (mut added, mut there) = (0, 0);
    let mut returned = HashSet::new();
    let mut keep = false;
    for line in fasta.lines() {
        if line.starts_with('>') {
            let acc = accession_of(line).unwrap_or_default().to_string();
            returned.insert(acc.clone());
            keep = !present.contains(&acc);
            if keep {
                added += 1;
                out.push('>');
                out.push_str(CONTAMINANT_PREFIX);
                out.push_str(&line[1..]);
                out.push('\n');
            } else {
                there += 1;
            }
        } else if keep && !line.trim().is_empty() {
            out.push_str(line.trim_end());
            out.push('\n');
        }
    }
    let missing = CONTAMINANTS.iter().filter(|a| !returned.contains(**a)).map(|a| a.to_string()).collect();
    (out, added, there, missing)
}

/// Download `req`, reporting to `progress`; `cancel` stops it
pub fn download(req: &Request, progress: &Mutex<Progress>, cancel: &AtomicBool) -> Result<Summary, String> {
    let set = |stage: &str, sequences: u64| {
        if let Ok(mut p) = progress.lock() {
            p.stage = stage.to_string();
            p.sequences = sequences;
        }
    };
    let (query, isoforms) = req.options.query(&req.proteome.upid).ok_or("Choose Reviewed, TrEMBL or both")?;
    let dir = req.path.parent().filter(|d| !d.as_os_str().is_empty()).unwrap_or(Path::new("."));
    std::fs::create_dir_all(dir).map_err(|e| format!("{} could not be made: {e}", dir.display()))?;
    let part = req.path.with_extension("fasta.part");
    let agent = agent();
    set("Asking UniProt how many sequences", 0);
    let expected = count(&agent, &query, isoforms)?;
    if let Ok(mut p) = progress.lock() {
        p.expected = expected;
    }
    let result = (|| -> Result<Summary, String> {
        let file = std::fs::File::create(&part).map_err(|e| format!("{} could not be written: {e}", part.display()))?;
        let mut out = std::io::BufWriter::with_capacity(1 << 20, file);
        set("Downloading from UniProt", 0);
        let mut request = agent.get(&format!("{UNIPROT}/uniprotkb/stream")).query("format", "fasta").query("query", &query);
        if isoforms {
            request = request.query("includeIsoform", "true");
        }
        let response = request.call().map_err(failed)?;
        let mut input = plain(response.into_reader()).map_err(|e| format!("the download broke off: {e}"))?;
        let mut present = HashSet::new();
        let sequences = copy_fasta(&mut *input, &mut out, &mut present, &mut |n| {
            set("Downloading from UniProt", n);
            !cancel.load(Ordering::Relaxed)
        })?;
        if sequences != expected {
            return Err(format!(
                "UniProt counted {} sequences but sent {}: its data may have changed meanwhile. Try again.",
                thousands(expected),
                thousands(sequences)
            ));
        }
        let mut summary = Summary { sequences, irt: req.options.irt, ..Default::default() };
        if req.options.contaminants {
            set("Adding common contaminants (cRAP)", sequences);
            let response = agent
                .get(&format!("{UNIPROT}/uniprotkb/accessions"))
                .query("accessions", &CONTAMINANTS.join(","))
                .query("format", "fasta")
                .call()
                .map_err(failed)?;
            let mut text = String::new();
            plain(response.into_reader()).and_then(|mut r| r.read_to_string(&mut text)).map_err(|e| format!("the contaminants broke off: {e}"))?;
            let (entries, added, there, missing) = contaminant_entries(&text, &present);
            out.write_all(entries.as_bytes()).map_err(|e| format!("the file could not be written: {e}"))?;
            summary.contaminants_added = added;
            summary.contaminants_in_proteome = there;
            summary.contaminants_missing = missing;
        }
        if req.options.irt {
            out.write_all(irt_entry().as_bytes()).map_err(|e| format!("the file could not be written: {e}"))?;
        }
        out.flush().map_err(|e| format!("the file could not be written: {e}"))?;
        drop(out);
        if cancel.load(Ordering::Relaxed) {
            return Err("Cancelled".into());
        }
        std::fs::rename(&part, &req.path).map_err(|e| format!("{} could not be written: {e}", req.path.display()))?;
        summary.path = req.path.clone();
        write_record(req, &query, isoforms, &summary);
        Ok(summary)
    })();
    if result.is_err() {
        let _ = std::fs::remove_file(&part);
    }
    result
}

/// The record beside the file: `<name>.json`
pub fn record_path(fasta: &Path) -> PathBuf {
    fasta.with_extension("json")
}

fn write_record(req: &Request, query: &str, isoforms: bool, s: &Summary) {
    let p = &req.proteome;
    let record = json!({
        "source": "UniProt (CC BY 4.0), rest.uniprot.org",
        "release": req.release,
        "release_date": req.release_date,
        "proteome": p.upid,
        "organism": p.scientific,
        "common_name": p.common,
        "taxon": p.taxon,
        "proteome_modified": p.modified,
        "query": query,
        "include_isoforms": isoforms,
        "options": req.options,
        "sequences_from_uniprot": s.sequences,
        "contaminants": if req.options.contaminants { json!({
            "list": "the GPM's cRAP (2012.01.01), as UniProt accessions; P04188 and P04745 replaced by P0C1U8 and P0DUB6",
            "header_prefix": CONTAMINANT_PREFIX,
            "added": s.contaminants_added,
            "already_in_proteome": s.contaminants_in_proteome,
            "not_in_uniprot": s.contaminants_missing,
        }) } else { Value::Null },
        "irt": if s.irt { json!("Biognosys iRT kit, 11 peptides as one entry (Escher et al., Proteomics 2012)") } else { Value::Null },
        "file": req.path.file_name().map(|n| n.to_string_lossy().into_owned()),
        "downloaded": now_utc(),
        "xnova": env!("CARGO_PKG_VERSION"),
    });
    let _ = std::fs::write(record_path(&req.path), serde_json::to_string_pretty(&record).unwrap_or_default());
}

// ---------------------------------------------------------------- the window

/// The FASTA field a download is for
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub enum Target {
    #[default]
    Fasta,
    Database1,
    Database2,
}

impl Target {
    fn use_label(self) -> &'static str {
        match self {
            Target::Fasta => "Use it as this search's FASTA file",
            Target::Database1 => "Use it as Database 1",
            Target::Database2 => "Use it as Database 2",
        }
    }
}

#[derive(Clone, Copy, Debug, Default, PartialEq)]
enum Step {
    #[default]
    Choose,
    Save,
    Download,
}

#[derive(Clone, Copy, Debug, PartialEq)]
enum Column {
    Common,
    Scientific,
    Taxon,
    Sequences,
    Updated,
}

const COLUMNS: [(Column, &str, f32); 5] = [
    (Column::Common, "Common name", 170.0),
    (Column::Scientific, "Scientific name", 215.0),
    (Column::Taxon, "Organism ID", 94.0),
    (Column::Sequences, "Sequences", 98.0),
    (Column::Updated, "Last updated", 92.0),
];

struct Job {
    progress: Arc<Mutex<Progress>>,
    cancel: Arc<AtomicBool>,
    /// Its file was given to its field
    delivered: bool,
}

/// The Download window
#[derive(Default)]
pub struct DownloadWindow {
    pub open: bool,
    target: Target,
    step: Step,
    catalog: Option<Catalog>,
    /// From the cache, while UniProt is asked (or when it cannot be reached)
    cached: bool,
    loading: Option<Receiver<Result<Catalog, String>>>,
    problem: Option<String>,
    filter: String,
    sort: Option<(Column, bool)>,
    common_last: bool,
    selected: Option<String>,
    pub options: Options,
    other: String,
    found: Vec<Proteome>,
    finding: Option<Receiver<Result<Vec<Proteome>, String>>>,
    find_problem: Option<String>,
    name: String,
    folder: String,
    use_it: bool,
    save_problem: Option<String>,
    job: Option<Job>,
}

impl DownloadWindow {
    /// Open for `target`, downloads going beside `sage_exe` at first
    pub fn open(&mut self, target: Target, sage_exe: &str, ctx: &egui::Context) {
        self.open = true;
        self.target = target;
        self.use_it = true;
        if self.job.as_ref().is_none_or(|j| j.progress.lock().map(|p| p.done.is_some()).unwrap_or(true)) {
            self.step = Step::Choose;
            self.job = None;
        }
        if self.folder.is_empty() {
            self.folder = default_folder(sage_exe).display().to_string();
        }
        if self.catalog.is_none() {
            if let Some(c) = load_cache() {
                self.catalog = Some(c);
                self.cached = true;
            }
        }
        // UniProt's current proteomes, each time the window opens
        if self.loading.is_none() {
            let (tx, rx) = channel();
            let ctx = ctx.clone();
            std::thread::spawn(move || {
                let _ = tx.send(fetch_catalog());
                ctx.request_repaint();
            });
            self.loading = Some(rx);
            self.problem = None;
        }
    }

    /// Open with `catalog` and no request (the guide's picture, tests)
    #[cfg(test)]
    pub fn open_with(&mut self, target: Target, folder: &str, catalog: Catalog) {
        self.open = true;
        self.target = target;
        self.use_it = true;
        self.folder = folder.to_string();
        self.catalog = Some(catalog);
        self.step = Step::Choose;
    }

    /// For pictures: `upid` chosen with `options`, and on to where it goes if `save`
    #[cfg(test)]
    pub fn preview(&mut self, upid: &str, options: Options, save: bool, by_sequences: bool) {
        self.selected = Some(upid.to_string());
        self.options = options;
        if by_sequences {
            self.sort = Some((Column::Sequences, false));
        }
        if save {
            self.next();
        }
    }

    fn rows(&self) -> Vec<Proteome> {
        let mut rows: Vec<Proteome> = self.found.clone();
        if let Some(c) = &self.catalog {
            rows.extend(c.proteomes.iter().filter(|p| !self.found.iter().any(|f| f.upid == p.upid)).cloned());
        }
        let f = self.filter.trim().to_lowercase();
        if !f.is_empty() {
            rows.retain(|p| format!("{} {} {} {}", p.common, p.scientific, p.taxon, p.upid).to_lowercase().contains(&f));
        }
        // found first, then the most used, then the others; sorted within each
        let group = |p: &Proteome| match p.rank {
            None => 0,
            Some(r) if r < TOP && !self.common_last => 1,
            Some(_) => 2,
        };
        let options = self.options;
        rows.sort_by(|a, b| {
            let g = group(a).cmp(&group(b));
            let by = match self.sort {
                None => a.rank.unwrap_or(0).cmp(&b.rank.unwrap_or(0)),
                Some((c, up)) => {
                    let o = match c {
                        Column::Common => a.common.to_lowercase().cmp(&b.common.to_lowercase()),
                        Column::Scientific => a.scientific.cmp(&b.scientific),
                        Column::Taxon => a.taxon.cmp(&b.taxon),
                        Column::Sequences => options.proteome_count(a).cmp(&options.proteome_count(b)),
                        Column::Updated => a.modified.cmp(&b.modified),
                    };
                    if up {
                        o
                    } else {
                        o.reverse()
                    }
                }
            };
            g.then(by)
        });
        rows
    }

    fn selection(&self) -> Option<Proteome> {
        let id = self.selected.as_ref()?;
        self.found.iter().chain(self.catalog.iter().flat_map(|c| c.proteomes.iter())).find(|p| &p.upid == id).cloned()
    }

    /// Draw the window; when a download that should fill its field is done,
    /// the field and the file
    pub fn show(&mut self, ctx: &egui::Context) -> Option<(Target, PathBuf)> {
        if !self.open {
            return None;
        }
        self.poll();
        let mut open = self.open;
        let mut result = None;
        egui::Window::new("Download a protein database")
            .open(&mut open)
            .collapsible(false)
            .resizable(true)
            .default_width(780.0)
            .min_width(640.0)
            .pivot(egui::Align2::CENTER_CENTER)
            .default_pos(ctx.screen_rect().center())
            .show(ctx, |ui| match self.step {
                Step::Choose => self.choose_ui(ui),
                Step::Save => self.save_ui(ui),
                Step::Download => result = self.download_ui(ui),
            });
        if !open {
            self.open = false;
            if let Some(job) = &self.job {
                job.cancel.store(true, Ordering::Relaxed);
            }
        }
        if self.loading.is_some() || self.finding.is_some() || self.job.is_some() {
            ctx.request_repaint_after(Duration::from_millis(150));
        }
        result
    }

    fn poll(&mut self) {
        if let Some(rx) = &self.loading {
            if let Ok(r) = rx.try_recv() {
                self.loading = None;
                match r {
                    Ok(c) => {
                        save_cache(&c);
                        self.catalog = Some(c);
                        self.cached = false;
                    }
                    Err(e) => self.problem = Some(e),
                }
            }
        }
        if let Some(rx) = &self.finding {
            if let Ok(r) = rx.try_recv() {
                self.finding = None;
                match r {
                    Ok(found) => {
                        self.selected = found.first().map(|p| p.upid.clone());
                        self.found = found;
                        self.find_problem = None;
                    }
                    Err(e) => self.find_problem = Some(e),
                }
            }
        }
        if self.selected.is_none() {
            self.selected = self.rows().first().map(|p| p.upid.clone());
        }
    }

    fn release(&self) -> (String, String) {
        self.catalog.as_ref().map(|c| (c.release.clone(), c.release_date.clone())).unwrap_or_default()
    }

    fn choose_ui(&mut self, ui: &mut egui::Ui) {
        let muted = ui.visuals().weak_text_color();
        let (release, date) = self.release();
        let source = if release.is_empty() {
            "UniProt reference proteomes".to_string()
        } else {
            format!("UniProt reference proteomes, release {release} ({}), CC BY 4.0", date.replace('-', " "))
        };
        ui.horizontal_wrapped(|ui| {
            ui.label(RichText::new(source).color(muted).small());
            if self.loading.is_some() {
                ui.spinner();
                ui.label(RichText::new("asking UniProt for the current counts…").color(muted).small());
            } else if let Some(p) = &self.problem {
                let when = self.catalog.as_ref().filter(|_| self.cached).map(|c| format!(" Counts from {}.", day(&c.fetched[..c.fetched.len().min(10)]))).unwrap_or_default();
                ui.label(RichText::new(format!("{p}.{when}")).color(Color32::from_rgb(230, 140, 40)).small());
            }
        });
        ui.add_space(4.0);
        let rows = self.rows();
        ui.horizontal(|ui| {
            ui.add(egui::TextEdit::singleline(&mut self.filter).hint_text("Filter: name, organism or taxon ID").desired_width(300.0));
            let mut first = !self.common_last;
            if ui
                .checkbox(&mut first, "The 10 most used in MS first")
                .on_hover_text("The ten organisms with most datasets in PRIDE above the others (sorted apart when you sort by a column); off: all sorted together")
                .changed()
            {
                self.common_last = !first;
            }
            ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                let total = self.catalog.as_ref().map_or(0, |c| c.proteomes.len()) + self.found.len();
                ui.label(RichText::new(format!("{} of {total}", rows.len())).color(muted).small());
            });
        });
        ui.add_space(4.0);
        if self.table(ui, &rows) {
            self.next();
        }
        ui.add_space(6.0);
        // other organisms
        let mut find_enter = false;
        ui.horizontal(|ui| {
            ui.label("Other organism");
            let r = ui.add(egui::TextEdit::singleline(&mut self.other).hint_text("name or taxon ID, e.g. Neurospora crassa").desired_width(320.0));
            find_enter = r.lost_focus() && ui.input(|i| i.key_pressed(egui::Key::Enter));
            let busy = self.finding.is_some();
            if (ui.add_enabled(!busy, egui::Button::new("Find")).clicked() || find_enter) && !busy {
                self.start_find(ui.ctx());
            }
            if busy {
                ui.spinner();
            }
            if !self.found.is_empty() && ui.small_button("clear").on_hover_text("Leave out the organisms found").clicked() {
                self.found.clear();
                self.selected = None;
            }
        });
        if let Some(p) = &self.find_problem {
            ui.label(RichText::new(p).color(Color32::from_rgb(230, 140, 40)).small());
        }
        ui.add_space(6.0);
        self.options_ui(ui);
        ui.separator();
        // the choice, and Next
        ui.horizontal(|ui| {
            match self.selection() {
                Some(p) => {
                    ui.label(RichText::new(&p.common).strong());
                    ui.label(RichText::new(&p.upid).color(muted));
                    ui.label(format!("· {}", self.contents(&p)));
                }
                None => {
                    ui.label(RichText::new("Choose an organism").color(muted));
                }
            }
            ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                if ui.button("Next").on_hover_text("Where the file goes (or press Enter)").clicked() {
                    self.next();
                }
                if ui.button("Cancel").clicked() {
                    self.open = false;
                }
                if let Some(p) = &self.save_problem {
                    ui.label(RichText::new(p).color(Color32::from_rgb(230, 90, 90)).small());
                }
            });
        });
        // Enter: next (unless it was the other organism's); arrows: the row above or below
        if !find_enter && ui.input(|i| i.key_pressed(egui::Key::Enter)) && self.finding.is_none() {
            self.next();
        }
        let (down, up) = ui.input(|i| (i.key_pressed(egui::Key::ArrowDown), i.key_pressed(egui::Key::ArrowUp)));
        if down || up {
            let i = rows.iter().position(|p| Some(&p.upid) == self.selected.as_ref()).unwrap_or(0);
            let j = if down { (i + 1).min(rows.len().saturating_sub(1)) } else { i.saturating_sub(1) };
            if let Some(p) = rows.get(j) {
                self.selected = Some(p.upid.clone());
            }
        }
    }

    fn start_find(&mut self, ctx: &egui::Context) {
        let text = self.other.clone();
        let (tx, rx) = channel();
        let ctx = ctx.clone();
        std::thread::spawn(move || {
            let _ = tx.send(find(&text));
            ctx.request_repaint();
        });
        self.finding = Some(rx);
        self.find_problem = None;
    }

    fn options_ui(&mut self, ui: &mut egui::Ui) {
        let muted = ui.visuals().weak_text_color();
        egui::Grid::new("fasta-download-options").num_columns(2).spacing([28.0, 6.0]).show(ui, |ui| {
            let item = |ui: &mut egui::Ui, value: &mut bool, enabled: bool, label: &str, note: &str, tip: &str| {
                ui.add_enabled_ui(enabled, |ui| {
                    ui.vertical(|ui| {
                        ui.set_min_width(300.0);
                        ui.checkbox(value, label).on_hover_text(tip);
                        ui.label(RichText::new(note).color(muted).small());
                    });
                });
            };
            item(ui, &mut self.options.reviewed, true, "Reviewed (Swiss-Prot)", "curated entries, one per protein", "UniProtKB/Swiss-Prot: manually reviewed entries of the reference proteome");
            let reviewed = self.options.reviewed;
            item(ui, &mut self.options.isoforms, reviewed, "Isoforms", "Swiss-Prot's other forms of each protein", "Swiss-Prot's alternative sequences (isoforms), each as an entry: P12345-2 and so on");
            ui.end_row();
            item(ui, &mut self.options.trembl, true, "TrEMBL (unreviewed)", "the proteome's predicted entries", "UniProtKB/TrEMBL: the reference proteome's unreviewed entries (many more sequences)");
            item(ui, &mut self.options.irt, true, "iRT peptides", "Biognosys iRT kit, one entry", "The Biognosys iRT kit's 11 retention-time peptides (Escher et al., Proteomics 2012) as one entry, for runs spiked with them");
            ui.end_row();
            item(
                ui,
                &mut self.options.contaminants,
                true,
                "Common contaminants",
                "the GPM's cRAP, 115 proteins",
                "Proteins that end up in samples: trypsin and other enzymes, keratins, BSA, caseins, standards (the GPM's cRAP list), \
                 their sequences from UniProt. Headers start with contam_; those already in the proteome are left out.",
            );
            ui.end_row();
        });
    }

    /// The organisms' table; true when a row was double-clicked
    fn table(&mut self, ui: &mut egui::Ui, rows: &[Proteome]) -> bool {
        let accent = crate::theme::accent(ui);
        let visuals = ui.visuals().clone();
        let font = egui::FontId::proportional(13.0);
        let row_h = 22.0;
        let width = COLUMNS.iter().map(|c| c.2).sum::<f32>() + 14.0;
        let mut activated = false;
        egui::Frame::new().stroke(visuals.widgets.noninteractive.bg_stroke).show(ui, |ui| {
            ui.set_width(width.max(ui.available_width()));
            // the titles, over their cells: a click sorts by the column, again the other way
            let (head, _) = ui.allocate_exact_size(egui::vec2(ui.available_width(), 24.0), egui::Sense::hover());
            let mut x = head.left() + 6.0;
            for (col, title, w) in COLUMNS {
                let arrow = match self.sort {
                    Some((c, true)) if c == col => " ⬆",
                    Some((c, false)) if c == col => " ⬇",
                    _ => "",
                };
                let numeric = matches!(col, Column::Taxon | Column::Sequences);
                let cell = egui::Rect::from_min_size(egui::pos2(x, head.top()), egui::vec2(w, head.height()));
                let r = ui.interact(cell, ui.id().with(("fasta-download-title", title)), egui::Sense::click());
                let color = if r.hovered() { visuals.text_color() } else { visuals.weak_text_color() };
                let galley = ui.painter().layout_no_wrap(format!("{title}{arrow}"), egui::FontId::proportional(13.0), color);
                let gx = if numeric { x + w - 8.0 - galley.size().x } else { x };
                ui.painter().galley(egui::pos2(gx, cell.center().y - galley.size().y / 2.0), galley, color);
                if r.on_hover_text("Sort by this column; again: the other way").clicked() {
                    self.sort = match self.sort {
                        Some((c, up)) if c == col => Some((col, !up)),
                        _ => Some((col, !numeric)),
                    };
                }
                x += w;
            }
            ui.painter().line_segment([head.left_bottom(), head.right_bottom()], visuals.widgets.noninteractive.bg_stroke);
            egui::ScrollArea::vertical().id_salt("fasta-download-table").max_height(300.0).min_scrolled_height(300.0).auto_shrink([false, true]).show_rows(
                ui,
                row_h,
                rows.len(),
                |ui, range| {
                    let options = self.options;
                    for i in range {
                        let p = &rows[i];
                        let (rect, r) = ui.allocate_exact_size(egui::vec2(ui.available_width(), row_h), egui::Sense::click());
                        let selected = self.selected.as_deref() == Some(p.upid.as_str());
                        let painter = ui.painter();
                        if selected {
                            painter.rect_filled(rect, 2.0, accent.gamma_multiply(0.28));
                        } else if r.hovered() {
                            painter.rect_filled(rect, 2.0, visuals.widgets.hovered.weak_bg_fill);
                        }
                        // a line under the most used, and a mark before what was found
                        let next_group = rows.get(i + 1).map(|q| (q.rank.is_none(), q.rank.is_some_and(|r| r < TOP)));
                        let this_group = (p.rank.is_none(), p.rank.is_some_and(|r| r < TOP));
                        if !self.common_last && next_group.is_some_and(|g| g != this_group) && self.filter.is_empty() {
                            painter.line_segment([rect.left_bottom(), rect.right_bottom()], egui::Stroke::new(1.0_f32, accent.gamma_multiply(0.6)));
                        }
                        let mut x = rect.left() + 6.0;
                        let count = options.proteome_count(p);
                        let cells = [
                            (if p.common.is_empty() { "–".to_string() } else { p.common.clone() }, false, false),
                            (species(&p.scientific).to_string(), false, true),
                            (p.taxon.to_string(), true, false),
                            (thousands(count), true, false),
                            (day(&p.modified), false, false),
                        ];
                        for ((text, right, italic), (_, _, w)) in cells.into_iter().zip(COLUMNS) {
                            let color = if p.rank.is_none() && !right && !italic { accent } else { visuals.text_color() };
                            let mut job = egui::text::LayoutJob::single_section(
                                text,
                                egui::TextFormat { font_id: font.clone(), color, italics: italic, ..Default::default() },
                            );
                            job.wrap = egui::text::TextWrapping { max_width: w - 8.0, max_rows: 1, break_anywhere: true, overflow_character: Some('…') };
                            let galley = ui.fonts(|f| f.layout_job(job));
                            let gx = if right { x + w - 8.0 - galley.size().x } else { x };
                            painter.galley(egui::pos2(gx, rect.center().y - galley.size().y / 2.0), galley, color);
                            x += w;
                        }
                        if r.clicked() {
                            self.selected = Some(p.upid.clone());
                        }
                        if r.double_clicked() {
                            self.selected = Some(p.upid.clone());
                            activated = true;
                        }
                        let how = match p.rank {
                            None => "found by your search; ".to_string(),
                            Some(r) if r < TOP => format!("among the 10 most used in MS ({} PRIDE datasets); ", thousands(u64::from(ORGANISMS[r].pride))),
                            Some(_) => String::new(),
                        };
                        r.on_hover_text(format!("{how}{}, {} · {} reviewed, {} isoforms, {} unreviewed", p.scientific, p.upid, thousands(p.reviewed), thousands(p.isoforms), thousands(p.unreviewed)));
                    }
                },
            );
        });
        activated
    }

    /// What the file will hold: `20,414 sequences + up to 115 contaminants + the iRT entry, about 12 MB`
    fn contents(&self, p: &Proteome) -> String {
        let mut text = format!("{} sequences", thousands(self.options.proteome_count(p)));
        if self.options.contaminants {
            text += &format!(" + up to {} contaminants", CONTAMINANTS.len());
        }
        if self.options.irt {
            text += " + the iRT entry";
        }
        format!("{text}, about {}", megabytes(self.options.count(p)))
    }

    fn next(&mut self) {
        let Some(p) = self.selection() else {
            self.save_problem = Some("Choose an organism".into());
            return;
        };
        if self.options.query(&p.upid).is_none() {
            self.save_problem = Some("Choose Reviewed, TrEMBL or both".into());
            return;
        }
        if self.options.proteome_count(&p) == 0 {
            self.save_problem = Some(format!("{} has no such sequences in UniProt", p.common));
            return;
        }
        self.save_problem = None;
        let (release, _) = self.release();
        self.name = default_name(&p, &self.options, &release);
        self.step = Step::Save;
    }

    fn target_path(&self) -> PathBuf {
        PathBuf::from(self.folder.trim()).join(self.name.trim())
    }

    fn save_ui(&mut self, ui: &mut egui::Ui) {
        let muted = ui.visuals().weak_text_color();
        let Some(p) = self.selection() else {
            self.step = Step::Choose;
            return;
        };
        ui.horizontal(|ui| {
            ui.label(RichText::new(&p.common).strong());
            ui.label(format!("({}, {}): {}", species(&p.scientific), p.upid, self.contents(&p)));
        });
        ui.add_space(8.0);
        let mut go = false;
        egui::Grid::new("fasta-download-save").num_columns(2).spacing([10.0, 8.0]).show(ui, |ui| {
            ui.label("File name");
            let r = ui.add(egui::TextEdit::singleline(&mut self.name).desired_width(520.0));
            go |= r.lost_focus() && ui.input(|i| i.key_pressed(egui::Key::Enter));
            ui.end_row();
            ui.label("Folder");
            ui.horizontal(|ui| {
                let r = ui.add(egui::TextEdit::singleline(&mut self.folder).desired_width(436.0));
                go |= r.lost_focus() && ui.input(|i| i.key_pressed(egui::Key::Enter));
                if ui.button("Browse…").clicked() {
                    let mut dialog = rfd::FileDialog::new();
                    if Path::new(self.folder.trim()).is_dir() {
                        dialog = dialog.set_directory(self.folder.trim());
                    }
                    if let Some(dir) = dialog.pick_folder() {
                        self.folder = dir.display().to_string();
                    }
                }
            });
            ui.end_row();
        });
        let path = self.target_path();
        ui.label(RichText::new(format!("Saved as {}", path.display())).color(muted).small());
        if path.exists() {
            ui.label(RichText::new("A file of that name is there: it will be replaced.").color(Color32::from_rgb(230, 140, 40)).small());
        }
        ui.add_space(6.0);
        ui.checkbox(&mut self.use_it, self.target.use_label());
        ui.label(RichText::new(format!("Beside it, {} records the UniProt release, the proteome, the query and the counts.", record_path(&path).file_name().map(|n| n.to_string_lossy().into_owned()).unwrap_or_default())).color(muted).small());
        if let Some(problem) = &self.save_problem {
            ui.label(RichText::new(problem).color(Color32::from_rgb(230, 90, 90)).small());
        }
        ui.separator();
        ui.horizontal(|ui| {
            ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                go |= ui.button("Download").on_hover_text("Download it (or press Enter)").clicked();
                if ui.button("Back").clicked() {
                    self.step = Step::Choose;
                    self.save_problem = None;
                }
            });
        });
        if go {
            self.start_download(p);
        }
    }

    fn start_download(&mut self, p: Proteome) {
        let name = self.name.trim();
        let lower = name.to_lowercase();
        if name.is_empty() {
            self.save_problem = Some("Enter a file name".into());
            return;
        }
        if !(lower.ends_with(".fasta") || lower.ends_with(".fa") || lower.ends_with(".fas") || lower.ends_with(".faa")) {
            self.save_problem = Some("End the name with .fasta".into());
            return;
        }
        if name.contains(['\\', '/', ':', '*', '?', '"', '<', '>', '|']) {
            self.save_problem = Some("A file name cannot hold \\ / : * ? \" < > |".into());
            return;
        }
        if self.folder.trim().is_empty() {
            self.save_problem = Some("Choose a folder".into());
            return;
        }
        let (release, release_date) = self.release();
        let req = Request { proteome: p, options: self.options, path: self.target_path(), release, release_date };
        let progress = Arc::new(Mutex::new(Progress { stage: "Starting".into(), ..Default::default() }));
        let cancel = Arc::new(AtomicBool::new(false));
        let (pr, ca) = (progress.clone(), cancel.clone());
        std::thread::spawn(move || {
            let done = download(&req, &pr, &ca);
            if let Ok(mut p) = pr.lock() {
                p.done = Some(done);
            }
        });
        self.job = Some(Job { progress, cancel, delivered: false });
        self.save_problem = None;
        self.step = Step::Download;
    }

    fn download_ui(&mut self, ui: &mut egui::Ui) -> Option<(Target, PathBuf)> {
        let muted = ui.visuals().weak_text_color();
        let progress = self.job.as_ref().and_then(|j| j.progress.lock().ok().map(|p| p.clone()))?;
        let mut result = None;
        match &progress.done {
            None => {
                ui.label(&progress.stage);
                let frac = if progress.expected > 0 { progress.sequences as f32 / progress.expected as f32 } else { 0.0 };
                ui.add(egui::ProgressBar::new(frac).animate(true).text(format!(
                    "{} of {} sequences",
                    thousands(progress.sequences),
                    thousands(progress.expected)
                )));
                ui.add_space(8.0);
                ui.horizontal(|ui| {
                    ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                        if ui.button("Cancel").clicked() {
                            if let Some(job) = &self.job {
                                job.cancel.store(true, Ordering::Relaxed);
                            }
                        }
                    });
                });
            }
            Some(Ok(s)) => {
                ui.label(RichText::new(format!("Done: {} sequences from UniProt, every header UniProt's", thousands(s.sequences))).strong());
                let mut extra = Vec::new();
                if self.options.contaminants {
                    let mut c = format!("{} contaminants added", s.contaminants_added);
                    if s.contaminants_in_proteome > 0 {
                        c += &format!(" ({} already in the proteome)", s.contaminants_in_proteome);
                    }
                    if !s.contaminants_missing.is_empty() {
                        c += &format!("; not in UniProt any more: {}", s.contaminants_missing.join(", "));
                    }
                    extra.push(c);
                }
                if s.irt {
                    extra.push("the iRT peptides as one entry".into());
                }
                if !extra.is_empty() {
                    ui.label(extra.join("; "));
                }
                ui.label(RichText::new(format!("Saved {}", s.path.display())).color(muted));
                ui.add_space(8.0);
                ui.horizontal(|ui| {
                    ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                        if ui.button("Close").clicked() {
                            self.open = false;
                            self.step = Step::Choose;
                            self.job = None;
                        }
                        if ui.button("Another").on_hover_text("Download another database").clicked() {
                            self.step = Step::Choose;
                            self.job = None;
                        }
                    });
                });
                if let Some(job) = self.job.as_mut().filter(|j| self.use_it && !j.delivered) {
                    job.delivered = true;
                    result = Some((self.target, s.path.clone()));
                }
            }
            Some(Err(e)) => {
                ui.label(RichText::new(if e == "Cancelled" { "Cancelled: nothing was written." } else { e.as_str() }).color(Color32::from_rgb(230, 90, 90)));
                ui.add_space(8.0);
                ui.horizontal(|ui| {
                    ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                        if ui.button("Back").clicked() {
                            self.step = Step::Save;
                            self.job = None;
                        }
                    });
                });
            }
        }
        result
    }

}

#[cfg(test)]
mod test {
    use super::*;

    fn human() -> Proteome {
        Proteome {
            upid: "UP000005640".into(),
            taxon: 9606,
            scientific: "Homo sapiens".into(),
            common: "Human".into(),
            reviewed: 20414,
            unreviewed: 243472,
            isoforms: 22131,
            modified: "2026-07-07".into(),
            rank: Some(0),
        }
    }

    #[test]
    fn counts_queries_and_names_follow_the_options() {
        let p = human();
        let mut o = Options::default();
        assert_eq!((o.proteome_count(&p), o.query("UP000005640")), (20414, Some(("proteome:UP000005640 AND reviewed:true".into(), false))));
        o.isoforms = true;
        // as UniProt's search counts it: 42,545
        assert_eq!((o.proteome_count(&p), o.query("UP1").unwrap().1), (42545, true));
        o.trembl = true;
        assert_eq!((o.proteome_count(&p), o.query("UP1").unwrap().0), (286017, "proteome:UP1".into()));
        o.reviewed = false;
        assert_eq!((o.proteome_count(&p), o.query("UP1")), (243472, Some(("proteome:UP1 AND reviewed:false".into(), false))));
        o.trembl = false;
        assert_eq!(o.query("UP1"), None);
        let all = Options { reviewed: true, isoforms: true, trembl: false, irt: true, contaminants: true };
        assert_eq!(all.count(&p), 42545 + 1 + CONTAMINANTS.len() as u64);
        assert_eq!(default_name(&p, &all, "2026_04"), "Human_UP000005640_reviewed-isoforms-iRT-contaminants_UniProt-2026_04.fasta");
        let cho = Proteome { common: "Chinese hamster (CHO)".into(), upid: "UP001108280".into(), ..p.clone() };
        assert_eq!(default_name(&cho, &Options::default(), ""), "Chinese_hamster_UP001108280_reviewed.fasta");
        let yeast = Proteome { common: "Baker's yeast".into(), upid: "UP000002311".into(), ..p };
        assert_eq!(default_name(&yeast, &Options::default(), "2026_04"), "Baker_s_yeast_UP000002311_reviewed_UniProt-2026_04.fasta");
        assert_eq!((thousands(0), thousands(999), thousands(1000), thousands(286017)), ("0".into(), "999".into(), "1,000".into(), "286,017".into()));
        assert_eq!((day("2026-07-07"), day("2026-12-31"), day("soon")), ("7 Jul 2026".into(), "31 Dec 2026".into(), "soon".into()));
    }

    #[test]
    fn the_reference_proteome_with_most_reviewed_entries() {
        let entry = |id: &str, taxon: u64, kind: &str, reviewed: u64, unreviewed: u64| {
            json!({"id": id, "proteomeType": kind, "proteinCount": reviewed + unreviewed, "modified": "2026-07-22",
                "taxonomy": {"taxonId": taxon, "scientificName": "Arabidopsis thaliana", "commonName": "Mouse-ear cress"},
                "proteomeStatistics": {"reviewedProteinCount": reviewed, "unreviewedProteinCount": unreviewed, "isoformProteinCount": 2324}})
        };
        let entries = [
            entry("UP000006548", 3702, "Reference proteome", 16217, 22927),
            entry("UP001984100", 3702, "Reference proteome", 16341, 17286),
            entry("UP000002254", 9615, "Non Reference proteome", 0, 0),
        ];
        let found = reference_proteomes(&entries);
        assert_eq!(found.len(), 1, "a non-reference proteome is left out");
        assert_eq!((found[0].upid.as_str(), found[0].reviewed, found[0].isoforms), ("UP001984100", 16341, 2324));
        assert_eq!(found[0].common, "Mouse-ear cress");
    }

    #[test]
    fn fasta_copied_counted_and_checked() {
        let text = ">sp|P1|A_HUMAN one\nMKVL\nAAK\n>sp|P1-2|A_HUMAN one, isoform 2\nMKV\n>tr|Q9|Q9_HUMAN two\nPEPTIDE";
        let mut out = Vec::new();
        let mut accessions = HashSet::new();
        let mut ticks = 0;
        let n = copy_fasta(&mut text.as_bytes(), &mut out, &mut accessions, &mut |_| {
            ticks += 1;
            true
        })
        .unwrap();
        assert_eq!(n, 3);
        assert_eq!(String::from_utf8(out).unwrap(), format!("{text}\n"), "copied as sent, the last line ended");
        let mut want: Vec<&str> = vec!["P1", "P1-2", "Q9"];
        let mut got: Vec<&str> = accessions.iter().map(String::as_str).collect();
        want.sort_unstable();
        got.sort_unstable();
        assert_eq!(got, want);
        let bad = ">gi|123|xyz\nMKV\n";
        let err = copy_fasta(&mut bad.as_bytes(), &mut Vec::new(), &mut HashSet::new(), &mut |_| true).unwrap_err();
        assert!(err.contains("not UniProt's"), "{err}");
        assert!(copy_fasta(&mut "<html>error</html>".as_bytes(), &mut Vec::new(), &mut HashSet::new(), &mut |_| true).is_err());
        assert_eq!((accession_of(">sp|P02769|ALBU_BOVIN x"), accession_of(">contam_sp|P1|X"), accession_of("sp|P1|X")), (Some("P02769"), None, None));
    }

    #[test]
    fn contaminants_marked_and_not_twice() {
        let fasta = ">sp|P02769|ALBU_BOVIN Albumin OS=Bos taurus\nMKWVTFISLL\nLLLFSSAYS\n>sp|P02768|ALBU_HUMAN Albumin OS=Homo sapiens\nMKWVTFISLLF\n";
        let present: HashSet<String> = ["P02768".to_string()].into();
        let (text, added, there, missing) = contaminant_entries(fasta, &present);
        assert_eq!(text, ">contam_sp|P02769|ALBU_BOVIN Albumin OS=Bos taurus\nMKWVTFISLL\nLLLFSSAYS\n");
        assert_eq!((added, there), (1, 1));
        assert_eq!(missing.len(), CONTAMINANTS.len() - 2, "the others were not returned");
        assert_eq!(CONTAMINANTS.len(), 115);
        assert_eq!(CONTAMINANTS.iter().collect::<HashSet<_>>().len(), 115, "each once");
    }

    #[test]
    fn irt_peptides_trypsin_releases_each() {
        let entry = irt_entry();
        let seq = entry.lines().nth(1).unwrap();
        assert_eq!(seq.len(), IRT_PEPTIDES.iter().map(|p| p.len()).sum::<usize>());
        for (i, p) in IRT_PEPTIDES.iter().enumerate() {
            assert!(p.ends_with('K') || p.ends_with('R'), "{p}");
            if let Some(next) = IRT_PEPTIDES.get(i + 1) {
                assert!(!next.starts_with('P'), "{next}");
            }
        }
        assert!(entry.starts_with(">iRT|Biognosys_iRT_peptides "));
    }

    #[test]
    fn the_next_page_of_an_answer() {
        let link = "<https://rest.uniprot.org/proteomes/search?query=x&cursor=abc&size=500>; rel=\"next\"";
        assert_eq!(next_page(Some(link)).as_deref(), Some("https://rest.uniprot.org/proteomes/search?query=x&cursor=abc&size=500"));
        assert_eq!(next_page(None), None);
        assert_eq!(next_page(Some("<https://x>; rel=\"prev\"")), None);
    }

    #[test]
    fn the_list_and_its_most_used() {
        assert_eq!(ORGANISMS.len(), 30);
        assert!(ORGANISMS.windows(2).all(|w| w[0].pride >= w[1].pride), "in PRIDE order");
        let top: Vec<&str> = ORGANISMS[..TOP].iter().map(|o| o.common).collect();
        assert_eq!(top, ["Human", "Mouse", "Baker's yeast", "Thale cress", "Rat", "E. coli K-12", "Cattle", "Fruit fly", "Pig", "Nematode"]);
        assert_eq!(ORGANISMS.iter().map(|o| o.taxon).collect::<HashSet<_>>().len(), 30);
        let folder = default_folder("C:\\nowhere\\sage.exe");
        assert!(folder.ends_with("Databases"));
    }

    /// The window's rows: the most used first, then the others; found ones on top
    #[test]
    fn rows_found_then_most_used_then_others() {
        let mut w = DownloadWindow::default();
        let mut catalog = Catalog { release: "2026_04".into(), ..Default::default() };
        for (rank, o) in ORGANISMS.iter().enumerate() {
            catalog.proteomes.push(Proteome { upid: format!("UP{rank:09}"), taxon: o.taxon, common: o.common.into(), reviewed: 100 - rank as u64, rank: Some(rank), ..Default::default() });
        }
        w.open_with(Target::Fasta, "C:\\db", catalog);
        let rows = w.rows();
        assert_eq!(rows[0].common, "Human");
        assert_eq!(rows[TOP].common, "Rice");
        // sorted by name: within each group
        w.sort = Some((Column::Common, true));
        let rows = w.rows();
        assert_eq!(rows[0].common, "Baker's yeast");
        assert!(rows[..TOP].iter().all(|p| p.rank.unwrap() < TOP));
        // the most used among the others
        w.common_last = true;
        assert_eq!(w.rows()[0].common, "African clawed frog");
        w.found = vec![Proteome { upid: "UP000001805".into(), common: "Neurospora crassa".into(), rank: None, ..Default::default() }];
        assert_eq!(w.rows()[0].upid, "UP000001805");
        w.filter = "rat".into();
        assert!(w.rows().iter().all(|p| format!("{} {}", p.common, p.scientific).to_lowercase().contains("rat")));
    }

    /// UniProt itself: the list's proteomes, and a small download with every
    /// option (`cargo test -p sage-gui fasta_download_live -- --ignored`)
    #[test]
    #[ignore]
    fn fasta_download_live() {
        let c = fetch_catalog().unwrap();
        println!("release {} ({}): {} proteomes", c.release, c.release_date, c.proteomes.len());
        assert!(c.proteomes.len() >= 28, "{}", c.proteomes.len());
        let human = c.proteomes.iter().find(|p| p.taxon == 9606).unwrap();
        assert!(human.reviewed > 20000 && human.isoforms > 20000, "{human:?}");
        let found = find("Neurospora crassa").unwrap();
        assert!(found.iter().any(|p| p.scientific.starts_with("Neurospora crassa")), "{found:?}");
        assert_eq!(find("10029").unwrap()[0].taxon, 10029);
        let sars = c.proteomes.iter().find(|p| p.taxon == 2697049).unwrap().clone();
        let dir = std::env::temp_dir().join(format!("xnova-fasta-{}", std::process::id()));
        let path = dir.join("sars2.fasta");
        let options = Options { reviewed: true, isoforms: true, trembl: true, irt: true, contaminants: true };
        let req = Request { proteome: sars.clone(), options, path: path.clone(), release: c.release.clone(), release_date: c.release_date.clone() };
        let s = download(&req, &Mutex::new(Progress::default()), &AtomicBool::new(false)).unwrap();
        let text = std::fs::read_to_string(&path).unwrap();
        let headers = text.lines().filter(|l| l.starts_with('>')).count() as u64;
        println!("{s:?}");
        assert_eq!(s.sequences, options.proteome_count(&sars));
        assert_eq!(headers, s.sequences + s.contaminants_added as u64 + 1);
        assert!(s.contaminants_added > 100 && s.contaminants_missing.is_empty(), "{s:?}");
        assert!(text.contains(">contam_sp|P00761|TRYP_PIG") && text.contains(">iRT|Biognosys_iRT_peptides"));
        let record: Value = serde_json::from_str(&std::fs::read_to_string(record_path(&path)).unwrap()).unwrap();
        assert_eq!(record["proteome"], sars.upid);
        assert!(!dir.join("sars2.fasta.part").exists());
        let _ = std::fs::remove_dir_all(dir);
    }
}
